// A Web Worker that runs zchem tasks off the main thread (see zchem-worker.js
// for the promise-based client). It also runs as a Node `worker_threads`
// worker, which is how web/test.mjs tests it.
//
// Molecules do not cross the thread boundary: a task takes plain data
// (SMILES, Molfile text, options) and returns plain data, and frees every
// molecule it made before it answers.
//
// Protocol: {id, op, args} in, {id, ok: true, result} or {id, ok: false,
// error} out. The first message must be {id, op: "init", args: [wasmSource]}.

import { init, Mol, Reaction, findMcs, rgroupDecompose } from "./zchem.js";

/** Runs `fn` and frees every molecule it hands to `own`. */
function scoped(fn) {
  const owned = [];
  const own = (handle) => {
    owned.push(handle);
    return handle;
  };
  try {
    return fn(own);
  } finally {
    for (const handle of owned) handle.free();
  }
}

function readMol(own, input) {
  if (typeof input === "string") return own(Mol.fromSmiles(input));
  if (input && typeof input.molblock === "string") return own(Mol.fromMolblock(input.molblock));
  if (input && typeof input.smiles === "string") return own(Mol.fromSmiles(input.smiles));
  throw new Error("expected a SMILES string, {smiles} or {molblock}");
}

function forceFieldOptimize(mol, forceField, maxIterations) {
  if (forceField === "uff") return mol.uffOptimize({ maxIterations });
  return mol.mmffOptimize({ variant: forceField, maxIterations });
}

/** The tasks: each takes one argument object and returns structured-clone data. */
export const tasks = {
  /**
   * A 3D conformer: {mol, seed = 42, conformers = 1, optimize = true,
   * forceField = null ("uff", "mmff94", "mmff94s": a further optimization
   * after the embedder's own), maxIterations = 200} -> {molblock, smiles (of the input), energy}.
   */
  embed({ mol, seed = 42, conformers = 1, optimize = true, forceField = null, maxIterations = 200 }) {
    return scoped((own) => {
      const input = readMol(own, mol);
      const conformer = own(input.embed({ seed, conformers, optimize }));
      let energy = conformer.energy;
      let converged = true;
      if (forceField) ({ converged, energy } = forceFieldOptimize(conformer, forceField, maxIterations));
      return { molblock: conformer.toMolblock({ generateCoords: false }), smiles: input.toSmiles(), energy, converged };
    });
  },

  /** {mol (with 3D coordinates), forceField = "mmff94", maxIterations = 200} -> {molblock, converged, energy}. */
  optimize({ mol, forceField = "mmff94", maxIterations = 200 }) {
    return scoped((own) => {
      const m = readMol(own, mol);
      const { converged, energy } = forceFieldOptimize(m, forceField, maxIterations);
      return { molblock: m.toMolblock({ generateCoords: false }), converged, energy };
    });
  },

  /** {probe, reference, heavyAtomsOnly = false} (molecules with coordinates) -> the best RMSD. */
  rms({ probe, reference, heavyAtomsOnly = false }) {
    return scoped((own) => readMol(own, probe).bestRms(readMol(own, reference), { heavyAtomsOnly }));
  },

  /** {smarts, reactants: [mol, ...], maxSets = 1000} -> product sets as arrays of SMILES. */
  react({ smarts, reactants, maxSets = 1000 }) {
    return scoped((own) => {
      const reaction = own(new Reaction(smarts));
      const sets = reaction.run(reactants.map((r) => readMol(own, r)), { maxSets });
      return sets.map((set) => set.map((product) => own(product).toSmiles()));
    });
  },

  /** {mols: [mol, ...], ...options of findMcs} -> {smarts, numAtoms, numBonds, canceled}. */
  mcs({ mols, ...options }) {
    return scoped((own) => findMcs(mols.map((m) => readMol(own, m)), options));
  },

  /** {mol, method = "brics" | "recap", ...options} -> sorted fragment SMILES. */
  fragments({ mol, method = "brics", ...options }) {
    return scoped((own) => {
      const m = readMol(own, mol);
      if (method === "brics") return m.brics(options);
      if (method === "recap") return m.recap(options);
      throw new Error(`unknown fragmentation '${method}'`);
    });
  },

  /** {mol, sets = FilterSet.PAINS} -> [[setName, entryName], ...]. */
  filter({ mol, sets }) {
    return scoped((own) => readMol(own, mol).filterMatches(sets));
  },

  /**
   * {mol, kind = "stereoisomers" | "resonance" | "protonation" | "mmpa", ...options of that method}
   * -> SMILES of the stereoisomers or resonance structures, the
   * `{smiles, truncated, fallback}` of the protonation states, or the pairs of `mmpa`.
   */
  enumerate({ mol, kind = "stereoisomers", ...options }) {
    return scoped((own) => {
      const m = readMol(own, mol);
      if (kind === "stereoisomers") return m.stereoisomers(options).map((x) => own(x).toSmiles());
      if (kind === "resonance") return m.resonanceStructures(options).map((x) => own(x).toSmiles());
      if (kind === "protonation") {
        const { minPh, maxPh, ...rest } = options;
        return m.protonationStates(minPh, maxPh, rest);
      }
      if (kind === "mmpa") return m.mmpa(options);
      throw new Error(`unknown enumeration '${kind}'`);
    });
  },

  /** {core, mols: [mol, ...], coreIsSmarts, onlyMatchAtRgroups, keepHydrogenRgroups} -> {labels, rows, unmatched}. */
  rgroups({ core, mols, ...options }) {
    return scoped((own) => rgroupDecompose(core, mols.map((m) => readMol(own, m)), options));
  },

  /** {mol} -> the basic descriptors and the canonical SMILES. */
  describe({ mol }) {
    return scoped((own) => {
      const m = readMol(own, mol);
      return { smiles: m.toSmiles(), descriptors: m.descriptors() };
    });
  },
};

async function handle(message) {
  const { id, op, args } = message;
  try {
    let result;
    if (op === "init") {
      await init(...args);
    } else if (Object.hasOwn(tasks, op)) {
      result = tasks[op](args[0] ?? {});
    } else {
      throw new Error(`unknown task '${op}'`);
    }
    return { id, ok: true, result };
  } catch (err) {
    return { id, ok: false, error: (err && err.message) || String(err) };
  }
}

/** Answers `message` through `post`: every call gets an answer, also when its result cannot be sent. */
async function answer(post, message) {
  const reply = await handle(message);
  try {
    post(reply);
  } catch (err) {
    post({ id: reply.id, ok: false, error: `the result cannot be sent: ${(err && err.message) || err}` });
  }
}

const isNode = typeof process !== "undefined" && process.versions != null && process.versions.node != null;
if (isNode) {
  const { parentPort } = await import("node:worker_threads");
  if (parentPort) {
    parentPort.on("message", (message) => answer((reply) => parentPort.postMessage(reply), message));
  }
} else if (typeof self !== "undefined" && typeof WorkerGlobalScope !== "undefined" && self instanceof WorkerGlobalScope) {
  self.addEventListener("message", (event) => answer((reply) => self.postMessage(reply), event.data));
}
