-- ============================================================
-- STEP A: run this BEFORE importing the CSV files
-- ============================================================

create extension if not exists vector;

create table public.learn2therm_1k_meso (
  pair_id bigint primary key,
  meso_pid text,
  thermo_pid text,
  meso_taxid bigint,
  thermo_taxid bigint,
  sequence_identity double precision,
  meso_coverage double precision,
  thermo_coverage double precision,
  e_value double precision,
  bit_score double precision,
  homolog_cosine_similarity double precision,
  meso_temperature double precision,
  meso_protein_sequence text,
  meso_sequence_length integer,
  meso_embedding text,
  meso_pdb_id text,
  meso_alphafold_id text,
  meso_proteome text,
  meso_umap_x double precision,
  meso_umap_y double precision,
  meso_homolog_relationship_count integer,
  thermo_temperature double precision,
  thermo_protein_sequence text,
  thermo_sequence_length integer,
  thermo_embedding text,
  thermo_pdb_id text,
  thermo_alphafold_id text,
  thermo_proteome text,
  thermo_umap_x double precision,
  thermo_umap_y double precision
);

-- Lock the table down, then let only the secret (service_role) key read and write it
alter table public.learn2therm_1k_meso enable row level security;
grant select, insert, update on public.learn2therm_1k_meso to service_role;


-- ============================================================
-- STEP B: run this AFTER importing both CSV files
-- (check first: select count(*) from learn2therm_1k_meso;  -> should be 2672)
-- ============================================================

alter table public.learn2therm_1k_meso
  alter column meso_embedding type vector(1280) using meso_embedding::vector,
  alter column thermo_embedding type vector(1280) using thermo_embedding::vector;

create or replace function public.match_learn2therm_meso_1k(
  query_embedding vector(1280),
  match_count int default 10
)
returns table (
  pair_id bigint,
  meso_pid text,
  thermo_pid text,
  meso_taxid bigint,
  thermo_taxid bigint,
  sequence_identity double precision,
  meso_coverage double precision,
  thermo_coverage double precision,
  e_value double precision,
  bit_score double precision,
  homolog_cosine_similarity double precision,
  meso_temperature double precision,
  meso_protein_sequence text,
  meso_sequence_length integer,
  meso_pdb_id text,
  meso_alphafold_id text,
  thermo_temperature double precision,
  thermo_protein_sequence text,
  thermo_sequence_length integer,
  thermo_pdb_id text,
  thermo_alphafold_id text,
  cosine_similarity double precision
)
language sql stable
as $$
  select t.pair_id, t.meso_pid, t.thermo_pid, t.meso_taxid, t.thermo_taxid,
         t.sequence_identity, t.meso_coverage, t.thermo_coverage,
         t.e_value, t.bit_score, t.homolog_cosine_similarity,
         t.meso_temperature, t.meso_protein_sequence, t.meso_sequence_length,
         t.meso_pdb_id, t.meso_alphafold_id,
         t.thermo_temperature, t.thermo_protein_sequence, t.thermo_sequence_length,
         t.thermo_pdb_id, t.thermo_alphafold_id,
         1 - (t.meso_embedding <=> query_embedding) as cosine_similarity
  from public.learn2therm_1k_meso t
  order by t.meso_embedding <=> query_embedding
  limit match_count;
$$;

-- Only the secret (service_role) key may call the search function
revoke execute on function public.match_learn2therm_meso_1k(vector, int) from public, anon, authenticated;
grant execute on function public.match_learn2therm_meso_1k(vector, int) to service_role;

notify pgrst, 'reload schema';
