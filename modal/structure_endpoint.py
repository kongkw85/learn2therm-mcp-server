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

ALPHAFOLD_PDB_URL = "https://alphafold.ebi.ac.uk/files/AF-{id}-F1-model_v4.pdb"
ESMFOLD_MODEL = "facebook/esmfold_v1"


class SoloStructureRequest(BaseModel):
    sequence: str
    alphafold_id: Optional[str] = None


class AlignRequest(BaseModel):
    query_sequence: str
    query_alphafold_id: Optional[str] = None
    hit_sequence: str
    hit_alphafold_id: Optional[str] = None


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
        response = requests.get(ALPHAFOLD_PDB_URL.format(id=alphafold_id), timeout=30)
    except requests.RequestException as error:
        return None, f"AlphaFold DB request error for {alphafold_id}: {error}"

    if response.status_code == 200:
        return response.text, None
    return None, f"AlphaFold DB returned HTTP {response.status_code} for {alphafold_id}"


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
        if request.alphafold_id:
            pdb_text, af_error = _fetch_alphafold_pdb(request.alphafold_id)
            if pdb_text:
                return {
                    "pdb": pdb_text,
                    "source": "alphafold_db",
                    "plddt_mean": None,
                    "alphafold_error": None,
                }
            pdb_text, plddt = _predict_structure(request.sequence)
            return {
                "pdb": pdb_text,
                "source": "esmfold",
                "plddt_mean": plddt,
                "alphafold_error": af_error,
            }

        pdb_text, plddt = _predict_structure(request.sequence)
        return {
            "pdb": pdb_text,
            "source": "esmfold",
            "plddt_mean": plddt,
            "alphafold_error": None,
        }

    except Exception as error:
        raise HTTPException(status_code=502, detail=f"Structure retrieval failed: {error}")


@app.function(image=image, gpu="A10G", memory=32768, timeout=900)
@modal.fastapi_endpoint(method="POST")
def align_structures(request: AlignRequest):
    import io
    from fastapi import HTTPException
    from Bio.PDB import PDBParser, Superimposer, PDBIO
    from Bio import Align

    try:
        def resolve(sequence, alphafold_id):
            """Returns (pdb_text, source_label, plddt_or_None, alphafold_error_or_None)."""
            if alphafold_id:
                pdb_text, af_error = _fetch_alphafold_pdb(alphafold_id)
                if pdb_text:
                    return pdb_text, "alphafold_db", None, None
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

        aligner = Align.PairwiseAligner()
        aligner.mode = "global"
        aligner.open_gap_score = -10
        aligner.extend_gap_score = -0.5
        aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")

        alignment = aligner.align(request.query_sequence, request.hit_sequence)[0]
        aligned_query_str = alignment[0]
        aligned_hit_str = alignment[1]

        parser = PDBParser(QUIET=True)
        query_structure = parser.get_structure("query", io.StringIO(query_pdb))
        hit_structure = parser.get_structure("hit", io.StringIO(hit_pdb))

        query_residues = [r for r in query_structure[0].get_residues() if "CA" in r]
        hit_residues = [r for r in hit_structure[0].get_residues() if "CA" in r]

        query_atoms, hit_atoms = [], []
        qi, hi = 0, 0
        for qc, hc in zip(aligned_query_str, aligned_hit_str):
            if qc != "-" and hc != "-":
                if qi < len(query_residues) and hi < len(hit_residues):
                    query_atoms.append(query_residues[qi]["CA"])
                    hit_atoms.append(hit_residues[hi]["CA"])
            if qc != "-":
                qi += 1
            if hc != "-":
                hi += 1

        if len(query_atoms) < 3:
            raise RuntimeError("Not enough aligned residues to compute a structural superposition.")

        sup = Superimposer()
        sup.set_atoms(query_atoms, hit_atoms)
        sup.apply(hit_structure[0].get_atoms())

        rendered_image = _render_alignment_image(query_structure, hit_structure)

        # Combine both structures into ONE multi-model PDB: MODEL 1 = query, MODEL 2 = hit (transformed)
        combined_pdb_lines = ["MODEL        1", query_pdb.strip(), "ENDMDL", "MODEL        2"]

        io_writer = PDBIO()
        io_writer.set_structure(hit_structure)
        hit_buffer = io.StringIO()
        io_writer.save(hit_buffer)
        combined_pdb_lines.append(hit_buffer.getvalue().strip())
        combined_pdb_lines.append("ENDMDL")
        combined_pdb_lines.append("END")

        combined_pdb_text = "\n".join(combined_pdb_lines)

        return {
            "rmsd": float(sup.rms),
            "n_aligned_residues": len(query_atoms),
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
