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

async function alignStructures(querySequence, queryAlphafoldId, hitSequence, hitAlphafoldId) {
  const response = await fetch(MODAL_STRUCTURE_ALIGN_URL, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({
      query_sequence: querySequence,
      query_alphafold_id: queryAlphafoldId || null,
      hit_sequence: hitSequence,
      hit_alphafold_id: hitAlphafoldId || null,
    }),
  });
  if (!response.ok) {
    const text = await response.text();
    throw new Error(`Structural alignment failed (${response.status}): ${text}`);
  }
  return response.json();
}

async function getStructure(sequence, alphafoldId) {
  const response = await fetch(MODAL_GET_STRUCTURE_URL, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ sequence, alphafold_id: alphafoldId || null }),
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
    name: "align_sequences",
    description: "Perform global pairwise sequence alignment (EMBOSS Needle via EBI) between two protein sequences, returning aligned sequences, percent identity/similarity, and mismatch regions.",
    inputSchema: {
      type: "object",
      properties: {
        sequence_a: { type: "string", description: "First protein sequence (e.g. query)" },
        sequence_b: { type: "string", description: "Second protein sequence (e.g. a hit)" },
      },
      required: ["sequence_a", "sequence_b"],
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
    description: "Predict/fetch 3D structures for a query and a hit sequence (AlphaFold Database when an alphafold_id is available, otherwise ESMFold), superimpose them, and return RMSD, a rendered overlay image, and a combined multi-model PDB (MODEL 1 = query, MODEL 2 = aligned hit) as text.",
    inputSchema: {
      type: "object",
      properties: {
        query_sequence: { type: "string", description: "Query protein sequence" },
        query_alphafold_id: { type: "string", description: "Optional AlphaFold/UniProt ID for the query, if known" },
        hit_sequence: { type: "string", description: "Hit protein sequence" },
        hit_alphafold_id: { type: "string", description: "Optional AlphaFold/UniProt ID for the hit" },
      },
      required: ["query_sequence", "hit_sequence"],
    },
  },
  {
    name: "get_structure",
    description: "Fetch (from AlphaFold Database, if an alphafold_id is provided and available) or predict (via ESMFold) the 3D structure for a single protein sequence, returning it as PDB text.",
    inputSchema: {
      type: "object",
      properties: {
        sequence: { type: "string", description: "Protein sequence" },
        alphafold_id: { type: "string", description: "Optional AlphaFold/UniProt ID, if known" },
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

  if (name === "align_sequences") {
    return await alignSequences(args.sequence_a, args.sequence_b);
  }

  if (name === "search_and_align") {
    return await searchAndAlign(env, args.query_sequence, args.top_k || 10, args.concurrency || 4);
  }

  if (name === "align_structures") {
    const result = await alignStructures(
      args.query_sequence, args.query_alphafold_id, args.hit_sequence, args.hit_alphafold_id
    );

    return {
      isImageResult: true,
      summary: {
        rmsd: result.rmsd,
        n_aligned_residues: result.n_aligned_residues,
        query_structure_source: result.query_structure_source,
        query_plddt_mean: result.query_plddt_mean,
        hit_structure_source: result.hit_structure_source,
        hit_plddt_mean: result.hit_plddt_mean,
      },
      imageBase64: result.rendered_image_base64,
      combinedPdb: result.combined_pdb,
    };
  }

  if (name === "get_structure") {
    const result = await getStructure(args.sequence, args.alphafold_id);
    return {
      isTextFileResult: true,
      summary: {
        source: result.source,
        plddt_mean: result.plddt_mean,
        alphafold_error: result.alphafold_error,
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
