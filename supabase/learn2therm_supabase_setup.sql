-- ============================================================
-- UPDATE (run once in the Supabase SQL Editor, after STEP A and STEP B)
--
-- 1. match_learn2therm_meso_1k: match_count now counts DISTINCT mesophilic proteins.
--    Each of the nearest match_count meso proteins is returned with ALL its thermo
--    partners (one row per pair), so a protein with 4 partners no longer uses up
--    4 of the requested hits.
-- 2. match_learn2therm_thermo_1k (new): the same search against the THERMOPHILIC
--    embeddings. match_count counts distinct thermophilic proteins; each is returned
--    with all its meso partners. cosine_similarity is query vs the thermo protein.
-- ============================================================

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
  with nearest as (
    -- every row of one meso protein carries the same embedding, so min() is that distance
    select t.meso_pid, min(t.meso_embedding <=> query_embedding) as dist
    from public.learn2therm_1k_meso t
    group by t.meso_pid
    order by dist
    limit match_count
  )
  select t.pair_id, t.meso_pid, t.thermo_pid, t.meso_taxid, t.thermo_taxid,
         t.sequence_identity, t.meso_coverage, t.thermo_coverage,
         t.e_value, t.bit_score, t.homolog_cosine_similarity,
         t.meso_temperature, t.meso_protein_sequence, t.meso_sequence_length,
         t.meso_pdb_id, t.meso_alphafold_id,
         t.thermo_temperature, t.thermo_protein_sequence, t.thermo_sequence_length,
         t.thermo_pdb_id, t.thermo_alphafold_id,
         1 - n.dist as cosine_similarity
  from nearest n
  join public.learn2therm_1k_meso t on t.meso_pid = n.meso_pid
  order by n.dist, t.meso_pid, t.pair_id;
$$;


create or replace function public.match_learn2therm_thermo_1k(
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
  with nearest as (
    select t.thermo_pid, min(t.thermo_embedding <=> query_embedding) as dist
    from public.learn2therm_1k_meso t
    group by t.thermo_pid
    order by dist
    limit match_count
  )
  select t.pair_id, t.meso_pid, t.thermo_pid, t.meso_taxid, t.thermo_taxid,
         t.sequence_identity, t.meso_coverage, t.thermo_coverage,
         t.e_value, t.bit_score, t.homolog_cosine_similarity,
         t.meso_temperature, t.meso_protein_sequence, t.meso_sequence_length,
         t.meso_pdb_id, t.meso_alphafold_id,
         t.thermo_temperature, t.thermo_protein_sequence, t.thermo_sequence_length,
         t.thermo_pdb_id, t.thermo_alphafold_id,
         1 - n.dist as cosine_similarity
  from nearest n
  join public.learn2therm_1k_meso t on t.thermo_pid = n.thermo_pid
  order by n.dist, t.thermo_pid, t.pair_id;
$$;

-- Only the secret (service_role) key may call the search functions
revoke execute on function public.match_learn2therm_meso_1k(vector, int) from public, anon, authenticated;
grant execute on function public.match_learn2therm_meso_1k(vector, int) to service_role;
revoke execute on function public.match_learn2therm_thermo_1k(vector, int) from public, anon, authenticated;
grant execute on function public.match_learn2therm_thermo_1k(vector, int) to service_role;

notify pgrst, 'reload schema';
