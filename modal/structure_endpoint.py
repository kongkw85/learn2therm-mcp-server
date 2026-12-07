import modal
from pydantic import BaseModel
from typing import Optional

app = modal.App("protein-structure-endpoint")

image = (
    modal.Image.debian_slim()
    .pip_install(
        "fastapi[standard]",
        "torch",
        "transformers",
        "accelerate",
        "biopython==1.84",
        "numpy",
        "requests",
        "einops",
        "matplotlib",
    )
)

# The prediction API returns the URL of the current model file, so the endpoint keeps
# working when AlphaFold DB moves to a new model version (a fixed ..._v4.pdb URL 404s then).
ALPHAFOLD_API_URL = "https://alphafold.ebi.ac.uk/api/prediction/{id}"
ESMFOLD_MODEL = "facebook/esmfold_v1"

# Which atoms to keep in returned PDB text. Smaller output keeps MCP tool results under
# client size limits: per model, "backbone" is ~half and "ca" ~1/8 of the all-atom size.
ATOM_SETS = {"all": None, "backbone": {"N", "CA", "C", "O"}, "ca": {"CA"}}


class SoloStructureRequest(BaseModel):
    sequence: str
    alphafold_id: Optional[str] = None
    atoms: str = "all"  # "all" | "backbone" | "ca"


class AlignRequest(BaseModel):
    query_sequence: str
    query_alphafold_id: Optional[str] = None
    hit_sequence: str
    hit_alphafold_id: Optional[str] = None
    atoms: str = "all"  # atoms kept in combined_pdb: "all" | "backbone" | "ca"
    include_query_model: bool = True  # False: combined_pdb holds only the superposed hit
    fit_range: Optional[str] = None  # query residue numbers to fit on, e.g. "11-96" or "5-40,60-90"
    fit_min_plddt: Optional[float] = None  # fit only residues with pLDDT >= this (0-1 or 0-100) in both models


_model = None
_tokenizer = None
_device = None


def _get_esmfold():
    global _model, _tokenizer, _device
    if _model is None:
        import torch
        from transformers import AutoTokenizer, EsmForProteinFolding

        _tokenizer = AutoTokenizer.from_pretrained(ESMFOLD_MODEL)
        _model = EsmForProteinFolding.from_pretrained(ESMFOLD_MODEL, low_cpu_mem_usage=True)
        _device = "cuda"
        _model = _model.to(_device)
        _model.esm = _model.esm.half()
        _model.trunk.set_chunk_size(64)
        _model.eval()
    return _model, _tokenizer, _device


def _predict_structure(sequence: str) -> tuple[str, float]:
    import torch

    model, tokenizer, device = _get_esmfold()
    inputs = tokenizer([sequence], return_tensors="pt", add_special_tokens=False).to(device)

    with torch.no_grad():
        outputs = model(inputs["input_ids"])

    pdb_text = model.output_to_pdb(outputs)[0]

    # Mask to real residues and the CA channel only (atom37 layout: CA is index 1)
    plddt_tensor = outputs["plddt"]  # (1, L, 37)
    seq_len = len(sequence)
    ca_plddt = plddt_tensor[0, :seq_len, 1]
    mean_plddt = float(ca_plddt.mean())

    return pdb_text, mean_plddt


def _fetch_alphafold_pdb(alphafold_id: str) -> tuple[Optional[str], Optional[str]]:
    """Returns (pdb_text, error_reason). error_reason is None on success."""
    import requests

    try:
        meta = requests.get(ALPHAFOLD_API_URL.format(id=alphafold_id), timeout=30)
        if meta.status_code != 200:
            return None, f"AlphaFold DB API returned HTTP {meta.status_code} for {alphafold_id}"
        entries = meta.json()
        pdb_url = entries[0].get("pdbUrl") if entries else None
        if not pdb_url:
            return None, f"AlphaFold DB has no PDB model listed for {alphafold_id}"
        response = requests.get(pdb_url, timeout=30)
    except (requests.RequestException, ValueError) as error:
        return None, f"AlphaFold DB request error for {alphafold_id}: {error}"

    if response.status_code == 200:
        return response.text, None
    return None, f"AlphaFold DB returned HTTP {response.status_code} for {pdb_url}"


def _mean_plddt_from_pdb(pdb_text: str) -> Optional[float]:
    """Mean CA pLDDT from the B-factor column, on a 0-1 scale (AlphaFold DB stores 0-100)."""
    values = [float(l[60:66]) for l in pdb_text.splitlines()
              if l.startswith("ATOM") and l[12:16].strip() == "CA" and l[60:66].strip()]
    if not values:
        return None
    mean = sum(values) / len(values)
    return mean / 100.0 if mean > 1.0 else mean


def _check_atoms(atoms: str) -> str:
    if atoms not in ATOM_SETS:
        raise ValueError(f"atoms must be one of {sorted(ATOM_SETS)}, got {atoms!r}")
    return atoms


def _model_text(structure, atoms: str = "all") -> str:
    """One model as PDB ATOM/TER lines only (no MODEL/END records), filtered to `atoms`."""
    import io
    from Bio.PDB import PDBIO, Select

    keep = ATOM_SETS[_check_atoms(atoms)]

    class _Select(Select):
        def accept_atom(self, atom):
            return keep is None or atom.get_name() in keep

    writer = PDBIO()
    writer.set_structure(structure)
    buffer = io.StringIO()
    writer.save(buffer, select=_Select())
    lines = [l for l in buffer.getvalue().splitlines() if l.startswith(("ATOM", "HETATM", "TER"))]
    return "\n".join(lines)


def _filter_pdb_text(pdb_text: str, atoms: str) -> str:
    """Filter a full PDB text to `atoms`, keeping the B-factor (pLDDT) column."""
    if ATOM_SETS[_check_atoms(atoms)] is None:
        return pdb_text
    import io
    from Bio.PDB import PDBParser

    structure = PDBParser(QUIET=True).get_structure("s", io.StringIO(pdb_text))
    return _model_text(structure[0], atoms) + "\nEND"


def _parse_ranges(spec: Optional[str]) -> Optional[set]:
    """'11-96' or '5-40,60-90,101' -> set of residue numbers. None -> None (no restriction)."""
    if not spec:
        return None
    residues = set()
    for part in spec.replace(" ", "").split(","):
        if not part:
            continue
        if "-" in part:
            start, end = (int(x) for x in part.split("-", 1))
            residues.update(range(min(start, end), max(start, end) + 1))
        else:
            residues.add(int(part))
    return residues


def _plddt(residue) -> float:
    """pLDDT from the CA B-factor on a 0-1 scale (ESMFold writes 0-1, AlphaFold DB 0-100)."""
    b = residue["CA"].get_bfactor()
    return b / 100.0 if b > 1.0 else b


def _superpose(query_sequence, hit_sequence, query_structure, hit_structure,
               fit_range=None, fit_min_plddt=None) -> dict:
    """Sequence-align, superpose the hit onto the query in place, and report RMSDs.

    Fits on the aligned CA pairs selected by fit_range (query numbering) and fit_min_plddt,
    then reports the RMSD over the fitted pairs and over all aligned pairs, plus the
    per-residue CA deviation. Without a selection it fits all aligned pairs (old behaviour).
    """
    import numpy as np
    from Bio import Align
    from Bio.PDB import Superimposer

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    alignment = aligner.align(query_sequence, hit_sequence)[0]

    query_residues = [r for r in query_structure[0].get_residues() if "CA" in r]
    hit_residues = [r for r in hit_structure[0].get_residues() if "CA" in r]

    pairs = []
    for (q_start, q_end), (h_start, h_end) in zip(*alignment.aligned.tolist()):
        for offset in range(q_end - q_start):
            qi, hi = q_start + offset, h_start + offset
            if qi < len(query_residues) and hi < len(hit_residues):
                pairs.append((query_residues[qi], hit_residues[hi]))
    if len(pairs) < 3:
        raise RuntimeError("Not enough aligned residues to compute a structural superposition.")

    residue_set = _parse_ranges(fit_range)
    if fit_min_plddt is not None and fit_min_plddt > 1.0:
        fit_min_plddt = fit_min_plddt / 100.0
    fit_pairs = [
        (q, h) for q, h in pairs
        if (residue_set is None or q.id[1] in residue_set)
        and (fit_min_plddt is None or (_plddt(q) >= fit_min_plddt and _plddt(h) >= fit_min_plddt))
    ]
    warning = None
    if len(fit_pairs) < 3:
        warning = (f"Only {len(fit_pairs)} aligned residues matched the fit selection; "
                   "fitted on all aligned residues instead.")
        fit_pairs = pairs

    sup = Superimposer()
    sup.set_atoms([q["CA"] for q, _ in fit_pairs], [h["CA"] for _, h in fit_pairs])
    sup.apply(list(hit_structure[0].get_atoms()))

    distances = [float(np.linalg.norm(q["CA"].coord - h["CA"].coord)) for q, h in pairs]
    return {
        "rmsd_fit": float(sup.rms),
        "rmsd_all_aligned": float(np.sqrt(np.mean(np.square(distances)))),
        "n_fit_residues": len(fit_pairs),
        "n_aligned_residues": len(pairs),
        "fit_selection": {"fit_range": fit_range, "fit_min_plddt": fit_min_plddt},
        "fit_warning": warning,
        "per_residue_deviation": [
            {"query_resi": q.id[1], "hit_resi": h.id[1], "ca_distance": round(d, 2)}
            for (q, h), d in zip(pairs, distances)
        ],
    }


def _render_alignment_image(query_structure, hit_structure) -> str:
    import io
    import base64
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    query_coords = [atom.coord for atom in query_structure[0].get_atoms() if atom.get_name() == "CA"]
    hit_coords = [atom.coord for atom in hit_structure[0].get_atoms() if atom.get_name() == "CA"]

    fig = plt.figure(figsize=(6, 6))
    ax = fig.add_subplot(111, projection="3d")

    qx, qy, qz = zip(*query_coords)
    hx, hy, hz = zip(*hit_coords)

    ax.plot(qx, qy, qz, color="#2563EB", linewidth=2, label="Query")
    ax.plot(hx, hy, hz, color="#DC2626", linewidth=2, label="Hit (aligned)")
    ax.legend()
    ax.set_axis_off()
    fig.tight_layout()

    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=150)
    plt.close(fig)

    return base64.b64encode(buffer.getvalue()).decode("utf-8")


@app.function(image=image, gpu="A10G", memory=32768, timeout=900)
@modal.fastapi_endpoint(method="POST")
def get_structure(request: SoloStructureRequest):
    from fastapi import HTTPException

    try:
        _check_atoms(request.atoms)
        if request.alphafold_id:
            pdb_text, af_error = _fetch_alphafold_pdb(request.alphafold_id)
            if pdb_text:
                return {
                    "pdb": _filter_pdb_text(pdb_text, request.atoms),
                    "source": "alphafold_db",
                    "plddt_mean": _mean_plddt_from_pdb(pdb_text),
                    "alphafold_error": None,
                    "atoms": request.atoms,
                }
            pdb_text, plddt = _predict_structure(request.sequence)
            return {
                "pdb": _filter_pdb_text(pdb_text, request.atoms),
                "source": "esmfold",
                "plddt_mean": plddt,
                "alphafold_error": af_error,
                "atoms": request.atoms,
            }

        pdb_text, plddt = _predict_structure(request.sequence)
        return {
            "pdb": _filter_pdb_text(pdb_text, request.atoms),
            "source": "esmfold",
            "plddt_mean": plddt,
            "alphafold_error": None,
            "atoms": request.atoms,
        }

    except Exception as error:
        raise HTTPException(status_code=502, detail=f"Structure retrieval failed: {error}")


@app.function(image=image, gpu="A10G", memory=32768, timeout=900)
@modal.fastapi_endpoint(method="POST")
def align_structures(request: AlignRequest):
    import io
    from fastapi import HTTPException
    from Bio.PDB import PDBParser

    try:
        _check_atoms(request.atoms)

        def resolve(sequence, alphafold_id):
            """Returns (pdb_text, source_label, plddt_or_None, alphafold_error_or_None)."""
            if alphafold_id:
                pdb_text, af_error = _fetch_alphafold_pdb(alphafold_id)
                if pdb_text:
                    return pdb_text, "alphafold_db", _mean_plddt_from_pdb(pdb_text), None
                pdb_text, plddt = _predict_structure(sequence)
                return pdb_text, "esmfold", plddt, af_error
            pdb_text, plddt = _predict_structure(sequence)
            return pdb_text, "esmfold", plddt, None

        query_pdb, query_source, query_plddt, query_af_error = resolve(
            request.query_sequence, request.query_alphafold_id
        )
        hit_pdb, hit_source, hit_plddt, hit_af_error = resolve(
            request.hit_sequence, request.hit_alphafold_id
        )

        parser = PDBParser(QUIET=True)
        query_structure = parser.get_structure("query", io.StringIO(query_pdb))
        hit_structure = parser.get_structure("hit", io.StringIO(hit_pdb))

        fit = _superpose(
            request.query_sequence, request.hit_sequence, query_structure, hit_structure,
            fit_range=request.fit_range, fit_min_plddt=request.fit_min_plddt,
        )

        rendered_image = _render_alignment_image(query_structure, hit_structure)

        # Multi-model PDB: MODEL 1 = query, MODEL 2 = superposed hit (or MODEL 1 = hit only).
        # Both models are written through PDBIO so no END/PARENT record lands inside a MODEL.
        models = [hit_structure[0]]
        if request.include_query_model:
            models.insert(0, query_structure[0])
        combined_pdb_lines = []
        for number, model in enumerate(models, start=1):
            combined_pdb_lines += [f"MODEL     {number:>4}", _model_text(model, request.atoms), "ENDMDL"]
        combined_pdb_lines.append("END")
        combined_pdb_text = "\n".join(combined_pdb_lines)

        return {
            # Same as the old "rmsd" when no fit selection is given (then rmsd_fit == rmsd_all_aligned)
            "rmsd": fit["rmsd_all_aligned"],
            **fit,
            "atoms": request.atoms,
            "include_query_model": request.include_query_model,
            "query_structure_source": query_source,
            "query_plddt_mean": query_plddt,
            "query_alphafold_error": query_af_error,
            "hit_structure_source": hit_source,
            "hit_plddt_mean": hit_plddt,
            "hit_alphafold_error": hit_af_error,
            "rendered_image_base64": rendered_image,
            "combined_pdb": combined_pdb_text,
        }

    except Exception as error:
        raise HTTPException(status_code=502, detail=f"Structural alignment failed: {error}")
