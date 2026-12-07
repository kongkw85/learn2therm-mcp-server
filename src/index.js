const MODAL_EMBED_URL = "https://kongkw85--protein-embed-endpoint-embed.modal.run";
const MODAL_STRUCTURE_ALIGN_URL = "https://kongkw85--protein-structure-endpoint-align-structures.modal.run";
const MODAL_GET_STRUCTURE_URL = "https://kongkw85--protein-structure-endpoint-get-structure.modal.run";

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

async function searchSupabase(env, vector, topK) {
  const response = await fetch(`${env.SUPABASE_URL}/rest/v1/rpc/match_learn2therm_meso_1k`, {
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
  return response.json();
}

// ============================================================
// Sequence alignment via EBI EMBOSS Needle
// ============================================================

const EBI_NEEDLE_BASE = "https://www.ebi.ac.uk/Tools/services/rest/emboss_needle";

async function sleep(ms) {
  return new Promise((resolve) => setTimeout(resolve, ms));
}

async function submitNeedleJob(sequenceA, sequenceB, email) {
  const body = new URLSearchParams({
    email,
    stype: "protein",
    asequence: `>query\n${sequenceA}`,
    bsequence: `>hit\n${sequenceB}`,
  });

  const response = await fetch(`${EBI_NEEDLE_BASE}/run`, {
    method: "POST",
    headers: { "Content-Type": "application/x-www-form-urlencoded" },
    body: body.toString(),
  });

  if (!response.ok) {
    throw new Error(`EBI job submission failed (${response.status}): ${await response.text()}`);
  }

  return (await response.text()).trim();
}

async function pollNeedleJob(jobId, maxAttempts = 10, delayMs = 5000) {
  await sleep(8000);

  for (let attempt = 0; attempt < maxAttempts; attempt++) {
    const response = await fetch(`${EBI_NEEDLE_BASE}/status/${jobId}`);
    const status = (await response.text()).trim();

    if (status === "FINISHED") return;
    if (status === "ERROR" || status === "FAILURE" || status === "NOT_FOUND") {
      throw new Error(`EBI alignment job failed with status: ${status}`);
    }

    await sleep(delayMs);
  }
  throw new Error("EBI alignment job timed out waiting for completion.");
}

async function fetchNeedleResult(jobId) {
  const response = await fetch(`${EBI_NEEDLE_BASE}/result/${jobId}/out`);
  if (!response.ok) {
    throw new Error(`Fetching EBI alignment result failed (${response.status}): ${await response.text()}`);
  }
  return response.text();
}

function parseMismatchRegions(alignedA, alignedB) {
  const regions = [];
  let currentStart = null;

  for (let i = 0; i < alignedA.length; i++) {
    const isMismatch = alignedA[i] !== alignedB[i];
    if (isMismatch && currentStart === null) {
      currentStart = i;
    }
    if (!isMismatch && currentStart !== null) {
      regions.push({ start: currentStart, end: i - 1 });
      currentStart = null;
    }
  }
  if (currentStart !== null) {
    regions.push({ start: currentStart, end: alignedA.length - 1 });
  }
  return regions;
}

function parseAlignmentBlocks(outText, nameA, nameB) {
  const lineRegex = /^(\S+)\s+(\d+)\s+([A-Za-z\-]+)\s+\d+\s*$/;
  const chunksA = [];
  const chunksB = [];

  for (const line of outText.split("\n")) {
    const match = line.match(lineRegex);
    if (!match) continue;
    const [, name, , chunk] = match;
    if (name === nameA) chunksA.push(chunk);
    else if (name === nameB) chunksB.push(chunk);
  }

  return {
    alignedA: chunksA.join(""),
    alignedB: chunksB.join(""),
  };
}

async function alignSequences(sequenceA, sequenceB) {
  const jobId = await submitNeedleJob(sequenceA, sequenceB, "kongkw85@gmail.com");
  await pollNeedleJob(jobId);
  const outText = await fetchNeedleResult(jobId);

  const { alignedA, alignedB } = parseAlignmentBlocks(outText, "query", "hit");

  if (!alignedA || !alignedB) {
    throw new Error("Could not parse aligned sequences from EBI output.");
  }

  const mismatchRegions = parseMismatchRegions(alignedA, alignedB);

  const identityMatch = outText.match(/Identity:\s+\d+\/\d+\s+\(([\d.]+)%\)/);
  const similarityMatch = outText.match(/Similarity:\s+\d+\/\d+\s+\(([\d.]+)%\)/);
  const gapsMatch = outText.match(/Gaps:\s+\d+\/\d+\s+\(([\d.]+)%\)/);

  return {
    aligned_query: alignedA,
    aligned_hit: alignedB,
    percent_identity: identityMatch ? parseFloat(identityMatch[1]) : null,
    percent_similarity: similarityMatch ? parseFloat(similarityMatch[1]) : null,
    percent_gaps: gapsMatch ? parseFloat(gapsMatch[1]) : null,
    mismatch_regions: mismatchRegions,
  };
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

async function runWithConcurrencyLimit(tasks, limit) {
  const results = new Array(tasks.length);
  let nextIndex = 0;

  async function worker() {
    while (nextIndex < tasks.length) {
      const currentIndex = nextIndex++;
      try {
        results[currentIndex] = await tasks[currentIndex]();
      } catch (error) {
        results[currentIndex] = { error: error.message };
      }
    }
  }

  const workers = Array.from({ length: Math.min(limit, tasks.length) }, worker);
  await Promise.all(workers);
  return results;
}

async function searchAndAlign(env, querySequence, topK, concurrency = 4) {
  const cleaned = cleanSequence(querySequence);
  const vector = await embedSequence(cleaned);
  const hits = await searchSupabase(env, vector, topK);

  const alignmentTasks = hits.map((hit) => async () => {
    const [mesoAlignment, thermoAlignment] = await Promise.all([
      hit.meso_protein_sequence
        ? alignSequences(cleaned, hit.meso_protein_sequence)
        : Promise.resolve(null),
      hit.thermo_protein_sequence
        ? alignSequences(cleaned, hit.thermo_protein_sequence)
        : Promise.resolve(null),
    ]);

    return {
      ...hit,
      query_vs_meso_alignment: mesoAlignment,
      query_vs_thermo_alignment: thermoAlignment,
    };
  });

  return runWithConcurrencyLimit(alignmentTasks, concurrency);
}

// ============================================================
// Tool registry
// ============================================================

const TOOLS = [
  {
    name: "search_meso_hits",
    description: "Embed a protein sequence and search for its nearest neighbors in the learn2therm meso database.",
    inputSchema: {
      type: "object",
      properties: {
        query_sequence: { type: "string", description: "Raw protein sequence, one-letter amino acid codes" },
        top_k: { type: "integer", description: "Number of hits to return", default: 10 },
      },
      required: ["query_sequence"],
    },
  },
  {
    name: "search_and_align",
    description: "Search for the top nearest-neighbor proteins to a query sequence, then align the query against both the meso hit and its thermo homolog for each result.",
    inputSchema: {
      type: "object",
      properties: {
        query_sequence: { type: "string", description: "Raw protein sequence, one-letter amino acid codes" },
        top_k: { type: "integer", description: "Number of hits to return and align", default: 10 },
        concurrency: { type: "integer", description: "How many alignment jobs to run at once", default: 4 },
      },
      required: ["query_sequence"],
    },
  },
  {
    name: "align_structures",
    description: "Predict/fetch 3D structures for a query and a hit sequence (AlphaFold Database when an alphafold_id is available, otherwise ESMFold), superimpose them, and return RMSD (over the fitted residues and over all aligned residues), per-residue CA deviations, a rendered overlay image, and a multi-model PDB (MODEL 1 = query, MODEL 2 = aligned hit) as text. All-atom PDB text for two models of ~120 residues is ~130 KB; use atoms='ca' or 'backbone' and/or include_query_model=false to keep the result small. Use fit_range or fit_min_plddt to fit on the conserved or confident core so floppy termini do not inflate the RMSD.",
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
    description: "Fetch (from AlphaFold Database, if an alphafold_id is provided and available) or predict (via ESMFold) the 3D structure for a single protein sequence, returning it as PDB text. The pLDDT is kept in the B-factor column. Use atoms='ca' or 'backbone' for a smaller result.",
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
    const cleaned = cleanSequence(args.query_sequence);
    const vector = await embedSequence(cleaned);
    return await searchSupabase(env, vector, args.top_k || 10);
  }

  if (name === "search_and_align") {
    return await searchAndAlign(env, args.query_sequence, args.top_k || 10, args.concurrency || 4);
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
          serverInfo: { name: "protein-search-mcp", version: "1.0.0" },
        });
      }

      if (method === "notifications/initialized") {
        return new Response(null, { status: 202 });
      }

      if (method === "tools/list") {
        return jsonRpcResult(id, { tools: TOOLS });
      }

      if (method === "tools/call") {
        const result = await handleToolCall(env, params.name, params.arguments || {});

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
