# learn2therm MCP server

An [MCP](https://modelcontextprotocol.io) server, running as a Cloudflare Worker, for searching a database of **mesophile–thermophile protein homolog pairs** from the learn2therm dataset.

Give it a protein sequence and it will:

- embed the sequence with **ESM-2 (650M)** and find the most similar **mesophilic** proteins, each returned with its **thermophilic homolog**, growth temperatures and alignment statistics;
- or search the **thermophilic** proteins instead (`target: "thermo"`);
- optionally align your query against each hit and its thermophilic partner (global alignment with EMBOSS Needle's settings, run on Modal);
- fetch or predict 3D structures (AlphaFold DB, or ESMFold as a fallback) and superimpose a query with a hit (RMSD plus an overlay image).

Live endpoint: `https://learn2therm1kmeso.kongkw85.workers.dev`

---

## How it works

```
MCP client (e.g. Claude)
        │  JSON-RPC over HTTP POST
        ▼
Cloudflare Worker  (this repo: src/index.js)
        │
        ├─► Modal: protein-embed-endpoint ─────► ESM-2 650M embedding (1280-d, L2-normalised)
        ├─► Supabase (pgvector) ───────────────► match_learn2therm_meso_1k() / match_learn2therm_thermo_1k(): cosine search
        ├─► Modal: align_sequences (CPU) ──────► pairwise global alignment (Biopython, EMBOSS Needle settings)
        └─► Modal: protein-structure-endpoint ─► AlphaFold DB / ESMFold structures, superposition, RMSD
```

The Worker itself has no model or database inside it. It checks the input, calls these services, and formats the results as MCP tool responses.

---

## Tools

| Tool | What it does | Inputs |
|---|---|---|
| `search_meso_hits` | Embeds the query and returns the *k* nearest **distinct** proteins of the searched kind, each with **all** its partners (one row per meso–thermo pair, so there can be more rows than `top_k`). `target: "meso"` (default) compares the query with the mesophilic proteins, `"thermo"` with the thermophilic ones; `cosine_similarity` is to the protein searched and each row has `search_target`. | `query_sequence` (required), `top_k` (1–50, default 10), `target` (`meso` / `thermo`) |
| `search_and_align` | Runs `search_meso_hits`, then aligns the query against **both** the meso and the thermo protein of every row, in one request to Modal: global Needleman–Wunsch with EMBOSS Needle's defaults (BLOSUM62, gap open 10, extend 0.5, end gaps free). Returns aligned sequences, % identity, % similarity, % gaps (of the alignment length) and mismatch regions (`start`/`end` = 0-based alignment columns, `query_start`/`query_end` = query residue numbers). | `query_sequence` (required), `top_k`, `target` |
| `get_structure` | Returns one structure as PDB text: AlphaFold DB if `alphafold_id` is given **and its model has exactly the given sequence**; otherwise predicted from the given sequence with ESMFold, with the reason in `alphafold_error`. pLDDT is kept in the B-factor column. Includes the source and mean pLDDT. | `sequence` (required), `alphafold_id`, `atoms` (`all` / `backbone` / `ca`, default `all`) |
| `align_structures` | Gets structures for a query and a hit (same AlphaFold DB / ESMFold rule as `get_structure`), superimposes them, and returns the RMSD over the fitted residues (`rmsd_fit`) and over all aligned residues (`rmsd_all_aligned`), per-residue CA deviations, pLDDT, a PNG overlay and a multi-model PDB (MODEL 1 = query, MODEL 2 = aligned hit). | `query_sequence`, `hit_sequence` (required), `query_alphafold_id`, `hit_alphafold_id`, `atoms` (default `all`), `include_query_model` (default `true`), `fit_range` (e.g. `11-96`), `fit_min_plddt` (e.g. `0.7`) |

**Keeping structure results small:** MCP clients cap the size of a tool result (Claude: about 25,000 tokens). An all-atom, two-model PDB for a ~120-residue protein is ~130 KB and gets cut off. For overlays and RMSD, `atoms: "ca"` (~18 KB for two models) or `include_query_model: false` is enough; the query never moves, so it can be fetched once with `get_structure`.

**Fitting on the core:** by default the superposition is fitted on every aligned residue, so flexible, low-confidence termini can inflate the RMSD. Use `fit_range` (query numbering) or `fit_min_plddt` to fit on the conserved or confident core; `rmsd_all_aligned` still reports the whole-chain value.

**Sequence rules:** one-letter amino-acid codes (`ARNDCQEGHILKMFPSTWYVXBOU`), at most **1024 residues**. Whitespace and a trailing `*` are removed automatically.

### Fields returned by a search

Each hit has: `pair_id`, `meso_pid` / `thermo_pid` (UniProt accessions), taxonomy IDs, `meso_temperature` / `thermo_temperature` (°C), both protein sequences and lengths, PDB / AlphaFold IDs, the homolog-pair statistics (`sequence_identity`, `meso_coverage`, `thermo_coverage`, `e_value`, `bit_score`, `homolog_cosine_similarity`), and `cosine_similarity` between your query and the meso protein.

---

## Repository contents

```
learn2therm-mcp-server/
├── README.md
├── wrangler.toml                     Cloudflare Worker config (name: learn2therm1kmeso)
├── src/
│   └── index.js                      The Worker: input checks, calls to each service, MCP JSON-RPC handling
├── modal/
│   ├── embed_endpoint.py             Modal web endpoint: ESM-2 650M embedding (Hugging Face, T4 GPU)
│   └── structure_endpoint.py         Modal web endpoints: get_structure / align_structures (A10G GPU)
├── supabase/
│   └── learn2therm_supabase_setup.sql  Table, permissions and vector-search function
└── notebooks/                        How the database was built, step by step (run on Modal)
    ├── 01_download_filter_embed_learn2therm.ipynb
    ├── 02_backend_modules_config_and_services.ipynb
    ├── 03_package_csv_for_supabase.ipynb
    ├── 04_upload_10k_subset_to_supabase.ipynb
    ├── 05_select_1000_meso_and_build_mcp_endpoints.ipynb
    └── 06_query_search_huggingface_fallback.ipynb
```

Data files (CSV, embeddings, the raw learn2therm archive) are **not** stored in this repository because of their size. They are kept in the Modal Volume `learn2therm-12072026`.

---

## Data pipeline: how the database was built

The notebooks were run in order on Modal, with the Volume `learn2therm-12072026` mounted at `/data`.

| Step | Notebook | What it does |
|---|---|---|
| 1 | `01_download_filter_embed_learn2therm.ipynb` | **Notebook 1:** downloads the learn2therm database (`database.tar.gz`, Figshare file [42123705](https://ndownloader.figshare.com/files/42123705)), extracts it and inspects the CSV tables.<br>**Notebook 2:** filters mesophile–thermophile homolog pairs with DuckDB to **90–100% sequence identity** and **≥80% coverage** of both query and subject.<br>**Notebook 3:** embeds every protein with NVIDIA's hosted ESM-2 650M (1280-d, mean-pooled, L2-normalised).<br>**Notebook 4:** builds FAISS cosine-search indices and a UMAP of the embedding space, with PID search, sequence search and interactive query plots. |
| 2 | `02_backend_modules_config_and_services.ipynb` | Develops and tests the reusable Python modules: `config.py`, `volume_repository.py` (reads the exported dataset from the Volume), `embedding_service.py`, `alignment_service.py` and `structure_service.py`. |
| 3 | `03_package_csv_for_supabase.ipynb` | **Notebook 5:** packages the results into Supabase-ready CSV files: `proteins_for_supabase.csv` (44,879 proteins), `homolog_relationships_for_supabase.csv` (74,730 pairs) and 23 `protein_embeddings_*.csv` chunks in pgvector format, then tests search against those CSVs. |
| 4 | `04_upload_10k_subset_to_supabase.ipynb` | *(Earlier version, not used by the current MCP.)* Uploads a 10,000-relationship subset into three normalised tables (`proteins`, `protein_embeddings`, `homolog_relationships`) with the Supabase Python client. |
| 5 | `05_select_1000_meso_and_build_mcp_endpoints.ipynb` | Selects the **first 1,000 unique mesophilic proteins** (in order of appearance in the homolog-relationship file), collects **all** their thermophilic homologs, and joins metadata and embeddings into one row per pair: `learn2therm_first_1000_meso_with_thermo_pairs.csv` (2,672 rows, 30 columns). This is the data in the `learn2therm_1k_meso` table. It also writes and deploys `embed_endpoint.py` and `structure_endpoint.py` (saved in `modal/`) and tests the Cloudflare Worker. |
| 6 | `06_query_search_huggingface_fallback.ipynb` | Searches with self-hosted Hugging Face ESM-2 after NVIDIA's endpoint was retired (2026-08-25), and records the caveat about comparing old and new embeddings. |

Notebook outputs are kept so results can be read without re-running. Credentials were removed. The notebooks read keys from Modal Secrets (`NVIDIA`, Supabase) at run time.

---

## Setup

### 1. Supabase (vector database)

The search uses a single table, `learn2therm_1k_meso`. It holds the first 1,000 mesophilic proteins and all their thermophilic homologs: **2,672 pairs**, with 1280-dimensional ESM-2 embeddings for both the meso and the thermo protein.

1. Create a Supabase project. Keep **Enable Data API** on.
2. In the SQL Editor, run **STEP A** of `supabase/learn2therm_supabase_setup.sql`. This enables pgvector, creates the table, enables RLS and grants access to `service_role` only.
3. Import the data with **Table Editor → Insert → Import data from CSV**. The dashboard importer accepts files up to 100 MB, so the CSV is split into two parts:
   - `learn2therm_1k_meso_part1.csv` (1,336 rows)
   - `learn2therm_1k_meso_part2.csv` (1,336 rows)

   Check the import with `select count(*) from learn2therm_1k_meso;`, which should return `2672`.
4. Run **STEP B** of `supabase/learn2therm_supabase_setup.sql`. This converts the embedding columns to `vector(1280)`, creates `match_learn2therm_meso_1k(query_embedding, match_count)` and reloads the API schema.
5. Run `supabase/update_distinct_and_thermo_search.sql`. This makes `match_count` count distinct proteins, adds `match_learn2therm_thermo_1k(query_embedding, match_count)` for the thermophilic search, and limits both functions to the secret key.

The source CSV (`learn2therm_first_1000_meso_with_thermo_pairs.csv`) is kept in the Modal Volume `learn2therm-12072026`, under `learn2therm_esm2/supabase_export/first_1000_meso/`.

### 2. Modal endpoints

The Worker calls three Modal web endpoints, set as constants at the top of `src/index.js`:

| Constant | Modal app | Purpose |
|---|---|---|
| `MODAL_EMBED_URL` | `protein-embed-endpoint` | ESM-2 650M embedding (`facebook/esm2_t33_650M_UR50D`), mean-pooled over residues, L2-normalised |
| `MODAL_GET_STRUCTURE_URL` | `protein-structure-endpoint` | Single structure (AlphaFold DB → ESMFold fallback) |
| `MODAL_STRUCTURE_ALIGN_URL` | `protein-structure-endpoint` | Structure superposition, RMSD and overlay image |
| `MODAL_ALIGN_SEQUENCES_URL` | `protein-structure-endpoint` | Pairwise sequence alignment for `search_and_align` (CPU only) |

The code for both apps is in `modal/`. To deploy from your own computer (no Modal notebook needed):

```bash
pip install modal
modal setup                      # log in once (on Windows: python -m modal setup)
modal deploy modal/embed_endpoint.py
modal deploy modal/structure_endpoint.py
```

If you redeploy them under a different Modal account or name, update the URLs in `src/index.js`.

### 3. Cloudflare Worker

The Worker needs two **secrets**:

| Secret | Value |
|---|---|
| `SUPABASE_URL` | Project URL, e.g. `https://xxxxxxxx.supabase.co` (no trailing `/`) |
| `SUPABASE_KEY` | Supabase **secret** key (`sb_secret_...`) or legacy `service_role` key. The table and function are not available to the publishable/anon key. |

**Using the Cloudflare dashboard:** go to Workers & Pages → `learn2therm1kmeso` → Settings → Variables and Secrets. Edit the values, then click **Deploy**. "Save version" stores the change without making it live.

**Using the Wrangler CLI:**

```bash
npm install -g wrangler
wrangler login
wrangler secret put SUPABASE_URL
wrangler secret put SUPABASE_KEY
wrangler deploy
```

Never commit keys to this repository.

---

## Testing

List the tools:

```bash
curl -X POST https://learn2therm1kmeso.kongkw85.workers.dev \
  -H "Content-Type: application/json" \
  -d '{"jsonrpc":"2.0","id":1,"method":"tools/list","params":{}}'
```

Run a search:

```bash
curl -X POST https://learn2therm1kmeso.kongkw85.workers.dev \
  -H "Content-Type: application/json" \
  -d '{"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"search_meso_hits","arguments":{"query_sequence":"MKANEIRELTTAEIEQKVKSLKEELFNLRFQLATGQLENTARIREVRKSIARMKTVARERELGVNN","top_k":3}}}'
```

This sequence is in the database, so the top hit should be `A0A024P9D1` with `cosine_similarity` ≈ 1.0.

---

## Troubleshooting

| Error | Likely cause | Fix |
|---|---|---|
| `Supabase RPC failed (404) ... PGRST202 ... Could not find the function public.match_learn2therm_meso_1k` | The Worker points to a project without the function, or the API schema cache is out of date | Check `SUPABASE_URL`; run STEP B; run `notify pgrst, 'reload schema';` |
| `Supabase RPC failed (401/403)` or `permission denied` | Wrong or old key, or the publishable key was used | Set `SUPABASE_KEY` to the project's secret key and click **Deploy** |
| Supabase does not respond / project paused | Free-plan projects pause after about a week without database activity | Resume it in the Supabase dashboard. Use it regularly or download backups. |
| `Embedding request failed (502)` | The Modal embedding endpoint is down, or is still the retired NVIDIA version | Redeploy `embed_endpoint.py` (Hugging Face ESM-2 version) |
| `Sequence alignment failed (404)` | `align_sequences` is not deployed yet | Redeploy `modal/structure_endpoint.py`; check the URL it prints matches `MODAL_ALIGN_SEQUENCES_URL` |
| `Supabase RPC failed (404) ... match_learn2therm_thermo_1k` | The update SQL has not been run | Run `supabase/update_distinct_and_thermo_search.sql` |

---

## Notes and limitations

- **Embedding model change:** the database embeddings were created with NVIDIA's hosted ESM-2 650M API, which was retired on 2026-08-25. Query embeddings now come from the Hugging Face copy of the same model running on Modal. Rankings should be very close, but cosine values may differ slightly from the original pipeline, so treat borderline hits with care.
- **Scope:** the search covers the 1,000-meso subset (2,672 homolog pairs), not the full learn2therm dataset.
- **No authentication:** anyone with the Worker URL can call it. Supabase access is limited by the secret key held in the Worker, but Modal usage triggered through the Worker is not limited.
- **Tool errors** (bad input, a service down) come back as normal results with `isError: true` and the reason as text, so the client can see what went wrong.

---

## Credits

- Dataset: learn2therm mesophile–thermophile protein pairs
- Embeddings: ESM-2 (Meta AI, `facebook/esm2_t33_650M_UR50D`)
- Structures: AlphaFold Protein Structure Database (EMBL-EBI / Google DeepMind) and ESMFold
- Alignments: Biopython `PairwiseAligner`, with the default settings of EMBOSS Needle
