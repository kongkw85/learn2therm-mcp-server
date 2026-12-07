const MODAL_EMBED_URL = "https://kongkw85--protein-embed-endpoint-embed.modal.run";
const MODAL_STRUCTURE_ALIGN_URL = "https://kongkw85--protein-structure-endpoint-align-structures.modal.run";
const MODAL_GET_STRUCTURE_URL = "https://kongkw85--protein-structure-endpoint-get-structure.modal.run";
const MODAL_ALIGN_SEQUENCES_URL = "https://kongkw85--protein-structure-endpoint-align-sequences.us-east.modal.run";

function cleanSequence(sequence) {
  const cleaned = sequence.replace(/\s+/g, "").toUpperCase().replace(/\*+$/, "");
  if (!cleaned) throw new Error("The query sequence is empty.");
  if (cleaned.length > 1024) throw new Error("Sequences must be 1024 residues or fewer.");
  const allowed = new Set("ARNDCQEGHILKMFPSTWYVXBOU".split(""));
  const invalid = [...new Set(cleaned)].filter((c) => !allowed.has(c));
  if (invalid.length) throw new Error(`Unsupported residues: ${invalid.join(", ")}`);
  return cleaned;
}

async function embedSequence(sequence) {
  const response = await fetch(MODAL_EMBED_URL, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ sequence }),
  });
  if (!response.ok) {
    const text = await response.text();
    throw new Error(`Embedding request failed (${response.status}): ${text}`);
  }
  const data = await response.json();
  return data.embedding;
}

// Which embedding to compare the query with. top_k counts distinct proteins of that kind;
// each is returned with all its partners (one row per meso-thermo pair).
const SEARCH_FUNCTIONS = {
  meso: "match_learn2therm_meso_1k",
  thermo: "match_learn2therm_thermo_1k",
};

function checkTarget(target) {
  const value = (target || "meso").toString().trim().toLowerCase();
  if (!SEARCH_FUNCTIONS[value]) {
    throw new Error(`target must be one of ${Object.keys(SEARCH_FUNCTIONS).join(", ")}`);
  }
  return value;
}

function checkTopK(topK) {
  const value = topK === undefined || topK === null || topK === "" ? 10 : Number(topK);
  if (!Number.isInteger(value) || value < 1 || value > 50) {
    throw new Error("top_k must be a whole number between 1 and 50");
  }
  return value;
}

async function searchSupabase(env, vector, topK, target = "meso") {
  const response = await fetch(`${env.SUPABASE_URL}/rest/v1/rpc/${SEARCH_FUNCTIONS[target]}`, {
    method: "POST",
    headers: {
      "Content-Type": "application/json",
      apikey: env.SUPABASE_KEY,
      Authorization: `Bearer ${env.SUPABASE_KEY}`,
    },
    body: JSON.stringify({ query_embedding: vector, match_count: topK }),
  });
  if (!response.ok) {
    const text = await response.text();
    throw new Error(`Supabase RPC failed (${response.status}): ${text}`);
  }
  const rows = await response.json();
  return rows.map((row) => ({ search_target: target, ...row }));
}

async function searchHits(env, querySequence, topK, target) {
  const cleaned = cleanSequence(querySequence);
  const vector = await embedSequence(cleaned);
  return { cleaned, hits: await searchSupabase(env, vector, checkTopK(topK), checkTarget(target)) };
}

// ============================================================
// Sequence alignment (Modal, Biopython: same settings and statistics as EMBOSS Needle)
// ============================================================

// Aligns the query against every target in one request. Returns one result per target,
// in order: aligned sequences, % identity / similarity / gaps, mismatch regions.
async function alignSequencesBatch(querySequence, targets) {
  const response = await fetch(MODAL_ALIGN_SEQUENCES_URL, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ query_sequence: querySequence, targets }),
  });
  if (!response.ok) {
    const text = await response.text();
    throw new Error(`Sequence alignment failed (${response.status}): ${text}`);
  }
  return (await response.json()).alignments;
}

// ============================================================
// Structural tools (Modal: AlphaFold DB / ESMFold + RMSD + combined PDB)
// ============================================================

const ATOM_OPTIONS = ["all", "backbone", "ca"];

function checkAtoms(atoms) {
  const value = atoms || "all";
  if (!ATOM_OPTIONS.includes(value)) {
    throw new Error(`atoms must be one of ${ATOM_OPTIONS.join(", ")}`);
  }
  return value;
}

// Tool arguments can arrive as strings ("false", "0.7") depending on the client, so coerce them.
function parseBool(value, fallback) {
  if (value === undefined || value === null || value === "") return fallback;
  if (typeof value === "string") return !["false", "0", "no", "off"].includes(value.trim().toLowerCase());
  return Boolean(value);
}

function parseNumber(value) {
  if (value === undefined || value === null || value === "") return null;
  const number = Number(value);
  if (!Number.isFinite(number)) throw new Error(`Expected a number, got ${value}`);
  return number;
}

async function alignStructures(querySequence, queryAlphafoldId, hitSequence, hitAlphafoldId, options = {}) {
  const response = await fetch(MODAL_STRUCTURE_ALIGN_URL, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({
      query_sequence: querySequence,
      query_alphafold_id: queryAlphafoldId || null,
      hit_sequence: hitSequence,
      hit_alphafold_id: hitAlphafoldId || null,
      atoms: checkAtoms(options.atoms),
      include_query_model: parseBool(options.include_query_model, true),
      fit_range: options.fit_range || null,
      fit_min_plddt: parseNumber(options.fit_min_plddt),
    }),
  });
  if (!response.ok) {
    const text = await response.text();
    throw new Error(`Structural alignment failed (${response.status}): ${text}`);
  }
  return response.json();
}

async function getStructure(sequence, alphafoldId, atoms) {
  const response = await fetch(MODAL_GET_STRUCTURE_URL, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ sequence, alphafold_id: alphafoldId || null, atoms: checkAtoms(atoms) }),
  });
  if (!response.ok) {
    const text = await response.text();
    throw new Error(`Structure retrieval failed (${response.status}): ${text}`);
  }
  return response.json();
}

// ============================================================
// Combined search + sequence-align pipeline
// ============================================================

async function searchAndAlign(env, querySequence, topK, target) {
  const { cleaned, hits } = await searchHits(env, querySequence, topK, target);

  // A protein can appear in several pairs, so align each distinct sequence once.
  const unique = [...new Set(
    hits.flatMap((hit) => [hit.meso_protein_sequence, hit.thermo_protein_sequence]).filter(Boolean)
  )];
  const alignments = unique.length ? await alignSequencesBatch(cleaned, unique) : [];
  const bySequence = new Map(unique.map((sequence, i) => [sequence, alignments[i]]));

  return hits.map((hit) => ({
    ...hit,
    query_vs_meso_alignment: bySequence.get(hit.meso_protein_sequence) || null,
    query_vs_thermo_alignment: bySequence.get(hit.thermo_protein_sequence) || null,
  }));
}

// ============================================================
// Tool registry
// ============================================================

const TOOLS = [
  {
    name: "search_meso_hits",
    description: "Embed a protein sequence (ESM-2) and find its nearest neighbours in the learn2therm meso-thermo homolog database (1,000 mesophilic proteins, 2,672 pairs). By default the query is compared with the mesophilic proteins; set target='thermo' to compare it with the thermophilic proteins instead. top_k counts distinct proteins of the searched kind; each is returned with all its partners (one row per meso-thermo pair), so there can be more rows than top_k. cosine_similarity is between the query and the protein searched.",
    inputSchema: {
      type: "object",
      properties: {
        query_sequence: { type: "string", description: "Raw protein sequence, one-letter amino acid codes" },
        top_k: { type: "integer", description: "Number of distinct proteins to return (1-50)", default: 10 },
        target: { type: "string", enum: Object.keys(SEARCH_FUNCTIONS), default: "meso", description: "Which proteins to search: meso (mesophilic) or thermo (thermophilic)" },
      },
      required: ["query_sequence"],
    },
  },
  {
    name: "search_and_align",
    description: "Run search_meso_hits (same top_k and target), then globally align the query against both the meso and the thermo protein of every returned pair (Needleman-Wunsch, BLOSUM62, gap open 10, extend 0.5, end gaps free: the EMBOSS Needle defaults). Each alignment gives the aligned sequences, % identity, % similarity and % gaps of the alignment length, and mismatch_regions (start/end = 0-based alignment columns, query_start/query_end = query residue numbers).",
    inputSchema: {
      type: "object",
      properties: {
        query_sequence: { type: "string", description: "Raw protein sequence, one-letter amino acid codes" },
        top_k: { type: "integer", description: "Number of distinct proteins to return and align (1-50)", default: 10 },
        target: { type: "string", enum: Object.keys(SEARCH_FUNCTIONS), default: "meso", description: "Which proteins to search: meso (mesophilic) or thermo (thermophilic)" },
      },
      required: ["query_sequence"],
    },
  },
  {
    name: "align_structures",
    description: "Predict/fetch 3D structures for a query and a hit sequence (AlphaFold Database when an alphafold_id is given and its model has exactly the given sequence; otherwise predicted from the given sequence with ESMFold, with the reason in *_alphafold_error), superimpose them, and return RMSD (over the fitted residues and over all aligned residues), per-residue CA deviations, a rendered overlay image, and a multi-model PDB (MODEL 1 = query, MODEL 2 = aligned hit) as text. All-atom PDB text for two models of ~120 residues is ~130 KB; use atoms='ca' or 'backbone' and/or include_query_model=false to keep the result small. Use fit_range or fit_min_plddt to fit on the conserved or confident core so floppy termini do not inflate the RMSD.",
    inputSchema: {
      type: "object",
      properties: {
        query_sequence: { type: "string", description: "Query protein sequence" },
        query_alphafold_id: { type: "string", description: "Optional AlphaFold/UniProt ID for the query, if known" },
        hit_sequence: { type: "string", description: "Hit protein sequence" },
        hit_alphafold_id: { type: "string", description: "Optional AlphaFold/UniProt ID for the hit" },
        atoms: { type: "string", enum: ATOM_OPTIONS, default: "all", description: "Atoms kept in the returned PDB: all, backbone (N, CA, C, O) or ca (CA only, ~1/8 the size)" },
        include_query_model: { type: "boolean", default: true, description: "Include the query as MODEL 1. Set false to return only the superposed hit (the query does not move)." },
        fit_range: { type: "string", description: "Query residue numbers to fit the superposition on, e.g. '11-96' or '5-40,60-90'. Default: all aligned residues." },
        fit_min_plddt: { type: "number", description: "Fit only on residues whose pLDDT is at least this value in both models (0-1 or 0-100), e.g. 0.7." },
      },
      required: ["query_sequence", "hit_sequence"],
    },
  },
  {
    name: "get_structure",
    description: "Fetch (from AlphaFold Database, if an alphafold_id is given and its model has exactly the given sequence) or otherwise predict (via ESMFold, from the given sequence) the 3D structure for a single protein sequence, returning it as PDB text. The pLDDT is kept in the B-factor column. Use atoms='ca' or 'backbone' for a smaller result.",
    inputSchema: {
      type: "object",
      properties: {
        sequence: { type: "string", description: "Protein sequence" },
        alphafold_id: { type: "string", description: "Optional AlphaFold/UniProt ID, if known" },
        atoms: { type: "string", enum: ATOM_OPTIONS, default: "all", description: "Atoms kept in the returned PDB: all, backbone (N, CA, C, O) or ca (CA only)" },
      },
      required: ["sequence"],
    },
  },
];

async function handleToolCall(env, name, args) {
  if (name === "search_meso_hits") {
    return (await searchHits(env, args.query_sequence, args.top_k, args.target)).hits;
  }

  if (name === "search_and_align") {
    return await searchAndAlign(env, args.query_sequence, args.top_k, args.target);
  }

  if (name === "align_structures") {
    const result = await alignStructures(
      args.query_sequence, args.query_alphafold_id, args.hit_sequence, args.hit_alphafold_id,
      {
        atoms: args.atoms,
        include_query_model: args.include_query_model,
        fit_range: args.fit_range,
        fit_min_plddt: args.fit_min_plddt,
      }
    );

    return {
      isImageResult: true,
      summary: {
        rmsd: result.rmsd,
        rmsd_fit: result.rmsd_fit,
        rmsd_all_aligned: result.rmsd_all_aligned,
        n_fit_residues: result.n_fit_residues,
        n_aligned_residues: result.n_aligned_residues,
        fit_selection: result.fit_selection,
        fit_warning: result.fit_warning,
        query_structure_source: result.query_structure_source,
        query_plddt_mean: result.query_plddt_mean,
        query_alphafold_error: result.query_alphafold_error,
        hit_structure_source: result.hit_structure_source,
        hit_plddt_mean: result.hit_plddt_mean,
        hit_alphafold_error: result.hit_alphafold_error,
        pdb_atoms: result.atoms,
        pdb_models: result.include_query_model ? "MODEL 1 = query, MODEL 2 = superposed hit" : "MODEL 1 = superposed hit",
        per_residue_deviation: result.per_residue_deviation,
      },
      imageBase64: result.rendered_image_base64,
      combinedPdb: result.combined_pdb,
    };
  }

  if (name === "get_structure") {
    const result = await getStructure(args.sequence, args.alphafold_id, args.atoms);
    return {
      isTextFileResult: true,
      summary: {
        source: result.source,
        plddt_mean: result.plddt_mean,
        alphafold_error: result.alphafold_error,
        atoms: result.atoms,
      },
      pdbText: result.pdb,
    };
  }

  throw new Error(`Unknown tool: ${name}`);
}

// ============================================================
// MCP JSON-RPC handling
// ============================================================

function jsonRpcResult(id, result) {
  return new Response(JSON.stringify({ jsonrpc: "2.0", id, result }), {
    headers: { "Content-Type": "application/json" },
  });
}

function jsonRpcError(id, message) {
  return new Response(
    JSON.stringify({ jsonrpc: "2.0", id, error: { code: -32000, message } }),
    { status: 400, headers: { "Content-Type": "application/json" } }
  );
}

export default {
  async fetch(request, env) {
    if (request.method !== "POST") {
      return new Response("MCP server is running. POST JSON-RPC requests to this URL.", { status: 200 });
    }

    let body;
    try {
      body = await request.json();
    } catch {
      return jsonRpcError(null, "Invalid JSON body.");
    }

    const { id, method, params } = body;

    try {
      if (method === "initialize") {
        return jsonRpcResult(id, {
          protocolVersion: "2024-11-05",
          capabilities: { tools: {} },
          serverInfo: { name: "protein-search-mcp", version: "1.1.0" },
        });
      }

      if (method === "notifications/initialized") {
        return new Response(null, { status: 202 });
      }

      if (method === "tools/list") {
        return jsonRpcResult(id, { tools: TOOLS });
      }

      if (method === "tools/call") {
        if (!TOOLS.some((tool) => tool.name === params?.name)) {
          return jsonRpcError(id, `Unknown tool: ${params?.name}`);
        }
        let result;
        try {
          result = await handleToolCall(env, params.name, params.arguments || {});
        } catch (error) {
          // A failed tool run is a normal result with isError, so the client sees the reason.
          return jsonRpcResult(id, {
            content: [{ type: "text", text: `Error: ${error.message}` }],
            isError: true,
          });
        }

        if (result && result.isImageResult) {
          return jsonRpcResult(id, {
            content: [
              { type: "text", text: JSON.stringify(result.summary, null, 2) },
              { type: "image", data: result.imageBase64, mimeType: "image/png" },
              { type: "text", text: `COMBINED_PDB:\n${result.combinedPdb}` },
            ],
          });
        }

        if (result && result.isTextFileResult) {
          return jsonRpcResult(id, {
            content: [
              { type: "text", text: JSON.stringify(result.summary, null, 2) },
              { type: "text", text: `STRUCTURE_PDB:\n${result.pdbText}` },
            ],
          });
        }

        return jsonRpcResult(id, {
          content: [{ type: "text", text: JSON.stringify(result, null, 2) }],
        });
      }

      return jsonRpcError(id, `Unknown method: ${method}`);
    } catch (error) {
      return jsonRpcError(id, error.message);
    }
  },
};
