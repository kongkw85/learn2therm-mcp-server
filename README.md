learn2therm MCP server
An MCP server, running as a Cloudflare Worker, for searching a database of mesophile–thermophile protein homolog pairs from the learn2therm dataset.
Give it a protein sequence and it will:
embed the sequence with ESM-2 (650M) and find the most similar mesophilic proteins, each returned with its thermophilic homolog, growth temperatures and alignment statistics;
optionally align your query against each hit and its thermophilic partner (EMBOSS Needle);
fetch or predict 3D structures (AlphaFold DB, or ESMFold as a fallback) and superimpose a query with a hit (RMSD plus an overlay image).
Live endpoint: `https://learn2therm1kmeso.kongkw85.workers.dev`
---
How it works
```
MCP client (e.g. Claude)
        │  JSON-RPC over HTTP POST
        ▼
Cloudflare Worker  (this repo: src/index.js)
        │
        ├─► Modal: protein-embed-endpoint ─────► ESM-2 650M embedding (1280-d, L2-normalised)
        ├─► Supabase (pgvector) ───────────────► match_learn2therm_meso_1k(): cosine search over meso embeddings
        ├─► EBI EMBOSS Needle ─────────────────► pairwise sequence alignment
        └─► Modal: protein-structure-endpoint ─► AlphaFold DB / ESMFold structures, superposition, RMSD
```
The Worker itself has no model or database inside it. It checks the input, calls these services, and formats the results as MCP tool responses.
---
Tools
Tool	What it does	Inputs
`search_meso_hits`	Embeds the query and returns the top-k nearest meso proteins, each paired with its thermo homolog (one row per meso–thermo pair).	`query_sequence` (required), `top_k` (default 10)
`search_and_align`	Runs `search_meso_hits`, then aligns the query against both the meso hit and its thermo homolog for every result: % identity, % similarity, % gaps, aligned sequences and mismatch regions.	`query_sequence` (required), `top_k` (default 10), `concurrency` (default 4)
`get_structure`	Returns one structure as PDB text: AlphaFold DB if `alphafold_id` is given and available, otherwise predicted with ESMFold. Includes the source and mean pLDDT.	`sequence` (required), `alphafold_id`
`align_structures`	Gets structures for a query and a hit, superimposes them, and returns RMSD, the number of aligned residues, pLDDT, a PNG overlay and a combined two-model PDB (MODEL 1 = query, MODEL 2 = aligned hit).	`query_sequence`, `hit_sequence` (required), `query_alphafold_id`, `hit_alphafold_id`
Sequence rules: one-letter amino-acid codes (`ARNDCQEGHILKMFPSTWYVXBOU`), at most 1024 residues. Whitespace and a trailing `*` are removed automatically.
Fields returned by a search
Each hit has: `pair_id`, `meso_pid` / `thermo_pid` (UniProt accessions), taxonomy IDs, `meso_temperature` / `thermo_temperature` (°C), both protein sequences and lengths, PDB / AlphaFold IDs, the homolog-pair statistics (`sequence_identity`, `meso_coverage`, `thermo_coverage`, `e_value`, `bit_score`, `homolog_cosine_similarity`), and `cosine_similarity` between your query and the meso protein.
---
Repository contents
```
src/index.js     The Worker: input checks, calls to each service, MCP JSON-RPC handling
wrangler.toml    Cloudflare Worker config (name: learn2therm1kmeso)
```
---
Setup
1. Supabase (vector database)
The search uses a single table, `learn2therm_1k_meso`. It holds the first 1,000 mesophilic proteins and all their thermophilic homologs: 2,672 pairs, with 1280-dimensional ESM-2 embeddings for both the meso and the thermo protein.
Create a Supabase project. Keep Enable Data API on.
In the SQL Editor, run STEP A of `learn2therm_supabase_setup.sql`. This enables pgvector, creates the table, enables RLS and grants access to `service_role` only.
Import the data with Table Editor → Insert → Import data from CSV. The dashboard importer accepts files up to 100 MB, so the CSV is split into two parts:
`learn2therm_1k_meso_part1.csv` (1,336 rows)
`learn2therm_1k_meso_part2.csv` (1,336 rows)
Check the import with `select count(*) from learn2therm_1k_meso;`, which should return `2672`.
Run STEP B of `learn2therm_supabase_setup.sql`. This converts the embedding columns to `vector(1280)`, creates `match_learn2therm_meso_1k(query_embedding, match_count)` and reloads the API schema.
The source CSV (`learn2therm_first_1000_meso_with_thermo_pairs.csv`) is kept in the Modal Volume `learn2therm-12072026`, under `learn2therm_esm2/supabase_export/first_1000_meso/`.
2. Modal endpoints
The Worker calls three Modal web endpoints, set as constants at the top of `src/index.js`:
Constant	Modal app	Purpose
`MODAL_EMBED_URL`	`protein-embed-endpoint`	ESM-2 650M embedding (`facebook/esm2_t33_650M_UR50D`), mean-pooled over residues, L2-normalised
`MODAL_GET_STRUCTURE_URL`	`protein-structure-endpoint`	Single structure (AlphaFold DB → ESMFold fallback)
`MODAL_STRUCTURE_ALIGN_URL`	`protein-structure-endpoint`	Structure superposition, RMSD and overlay image
These apps are deployed separately with `modal deploy embed_endpoint.py` and `modal deploy structure_endpoint.py`. If you redeploy them under a different Modal account or name, update the URLs in `src/index.js`.
3. Cloudflare Worker
The Worker needs two secrets:
Secret	Value
`SUPABASE_URL`	Project URL, e.g. `https://xxxxxxxx.supabase.co` (no trailing `/`)
`SUPABASE_KEY`	Supabase secret key (`sb_secret_...`) or legacy `service_role` key. The table and function are not available to the publishable/anon key.
Using the Cloudflare dashboard: go to Workers & Pages → `learn2therm1kmeso` → Settings → Variables and Secrets. Edit the values, then click Deploy. "Save version" stores the change without making it live.
Using the Wrangler CLI:
```bash
npm install -g wrangler
wrangler login
wrangler secret put SUPABASE_URL
wrangler secret put SUPABASE_KEY
wrangler deploy
```
Never commit keys to this repository.
---
Testing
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
Troubleshooting
Error	Likely cause	Fix
`Supabase RPC failed (404) ... PGRST202 ... Could not find the function public.match_learn2therm_meso_1k`	The Worker points to a project without the function, or the API schema cache is out of date	Check `SUPABASE_URL`; run STEP B; run `notify pgrst, 'reload schema';`
`Supabase RPC failed (401/403)` or `permission denied`	Wrong or old key, or the publishable key was used	Set `SUPABASE_KEY` to the project's secret key and click Deploy
Supabase does not respond / project paused	Free-plan projects pause after about a week without database activity	Resume it in the Supabase dashboard. Use it regularly or download backups.
`Embedding request failed (502)`	The Modal embedding endpoint is down, or is still the retired NVIDIA version	Redeploy `embed_endpoint.py` (Hugging Face ESM-2 version)
`EBI alignment job timed out`	The EBI service is slow or busy	Retry, or lower `top_k` / `concurrency`
---
Notes and limitations
Embedding model change: the database embeddings were created with NVIDIA's hosted ESM-2 650M API, which was retired on 2026-08-25. Query embeddings now come from the Hugging Face copy of the same model running on Modal. Rankings should be very close, but cosine values may differ slightly from the original pipeline, so treat borderline hits with care.
Scope: the search covers the 1,000-meso subset (2,672 homolog pairs), not the full learn2therm dataset.
No authentication: anyone with the Worker URL can call it. Supabase access is limited by the secret key held in the Worker, but Modal and EBI usage triggered through the Worker is not limited.
EBI contact email: EMBOSS Needle requires an email address for each job. It is hard-coded in `alignSequences()` in `src/index.js`, so change it if someone else maintains this server.
`search_and_align` sends two EBI jobs per hit and polls for up to about 60 seconds per job, so large `top_k` values are slow.
---
Credits
Dataset: learn2therm mesophile–thermophile protein pairs
Embeddings: ESM-2 (Meta AI, `facebook/esm2_t33_650M_UR50D`)
Structures: AlphaFold Protein Structure Database (EMBL-EBI / Google DeepMind) and ESMFold
Alignments: EMBOSS Needle via EMBL-EBI Job Dispatcher
