// Promise-based client for web/worker.js: zchem tasks (embedding, force-field
// optimization, MCS, reactions ...) on a worker thread, so a page stays
// responsive while a conformer is generated.
//
//   import { ZchemWorker } from "./zchem-worker.js";
//   const worker = await ZchemWorker.create();     // starts worker.js, loads zchem.wasm there
//   const { molblock, energy } = await worker.embed({ mol: "CC(=O)Oc1ccccc1C(=O)O", forceField: "mmff94" });
//   worker.terminate();
//
// Works in browsers (module workers) and in Node 22 (worker_threads).

import { ZchemError } from "./zchem.js";

const isNode = typeof process !== "undefined" && process.versions != null && process.versions.node != null;

async function startWorker(url) {
  if (isNode) {
    const { Worker } = await import("node:worker_threads");
    const worker = new Worker(url);
    return {
      post: (message) => worker.postMessage(message),
      onMessage: (callback) => worker.on("message", callback),
      onError: (callback) => worker.on("error", callback),
      terminate: () => worker.terminate(),
    };
  }
  const worker = new Worker(url, { type: "module" });
  return {
    post: (message) => worker.postMessage(message),
    onMessage: (callback) => worker.addEventListener("message", (event) => callback(event.data)),
    onError: (callback) => worker.addEventListener("error", (event) => callback(new Error(event.message))),
    terminate: () => worker.terminate(),
  };
}

export class ZchemWorker {
  #worker;
  #pending = new Map();
  #next = 1;

  constructor(worker) {
    this.#worker = worker;
    worker.onMessage((message) => {
      const entry = this.#pending.get(message.id);
      if (!entry) return;
      this.#pending.delete(message.id);
      if (message.ok) entry.resolve(message.result);
      else entry.reject(new ZchemError(message.error));
    });
    worker.onError((err) => {
      for (const entry of this.#pending.values()) entry.reject(err);
      this.#pending.clear();
    });
  }

  /**
   * Starts the worker and loads the module in it. `worker` is the URL of
   * worker.js (default: next to this file), `wasm` the same kind of source
   * `init()` takes (a URL, a path, or bytes; default: as `init()` finds it).
   */
  static async create({ worker = new URL("./worker.js", import.meta.url), wasm } = {}) {
    const started = new ZchemWorker(await startWorker(worker));
    try {
      await started.call("init", wasm === undefined ? [] : [wasm]);
    } catch (err) {
      started.terminate();
      throw err;
    }
    return started;
  }

  /** Runs the task `op` of worker.js with `args`; resolves with its result. */
  call(op, ...args) {
    return new Promise((resolve, reject) => {
      const id = this.#next++;
      this.#pending.set(id, { resolve, reject });
      this.#worker.post({ id, op, args });
    });
  }

  /** {mol, seed, conformers, optimize, forceField, maxIterations} -> {molblock, smiles (of the input), energy, converged}. */
  embed(options) {
    return this.call("embed", options);
  }

  /** {mol, forceField, maxIterations} -> {molblock, converged, energy}. */
  optimize(options) {
    return this.call("optimize", options);
  }

  /** {probe, reference, heavyAtomsOnly} -> RMSD. */
  rms(options) {
    return this.call("rms", options);
  }

  /** {smarts, reactants, maxSets} -> product sets as arrays of SMILES. */
  react(options) {
    return this.call("react", options);
  }

  /** {mols, ...findMcs options} -> {smarts, numAtoms, numBonds, canceled}. */
  mcs(options) {
    return this.call("mcs", options);
  }

  /** {mol, method: "brics" | "recap", ...options} -> fragment SMILES. */
  fragments(options) {
    return this.call("fragments", options);
  }

  /** {mol, sets} -> [[setName, entryName], ...]. */
  filter(options) {
    return this.call("filter", options);
  }

  /** {mol, kind: "stereoisomers" | "resonance" | "protonation" | "mmpa", ...options} -> SMILES, protonation states or pairs. */
  enumerate(options) {
    return this.call("enumerate", options);
  }

  /** {core, mols, coreIsSmarts, ...} -> {labels, rows, unmatched}. */
  rgroups(options) {
    return this.call("rgroups", options);
  }

  /** {mol} -> {smiles, descriptors}. */
  describe(options) {
    return this.call("describe", options);
  }

  /** Stops the worker; calls still waiting for an answer are rejected. */
  terminate() {
    this.#worker.terminate();
    for (const entry of this.#pending.values()) entry.reject(new ZchemError("the worker was terminated"));
    this.#pending.clear();
  }
}
