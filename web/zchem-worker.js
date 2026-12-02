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
      post: (message, transfer) => worker.postMessage(message, transfer),
      onMessage: (callback) => worker.on("message", callback),
      onError: (callback) => worker.on("error", callback),
      terminate: () => worker.terminate(),
    };
  }
  const worker = new Worker(url, { type: "module" });
  return {
    post: (message, transfer) => worker.postMessage(message, transfer),
    onMessage: (callback) => worker.addEventListener("message", (event) => callback(event.data)),
    onError: (callback) => worker.addEventListener("error", (event) => callback(new Error(event.message))),
    terminate: () => worker.terminate(),
  };
}

/**
 * The `wasm` option of `create()` as something `postMessage` can carry:
 * `{ value, transfer }`, `value` being what the worker hands to `init()`.
 *
 * Bytes are copied once, here, and the copy is moved to the worker: the
 * caller keeps a usable buffer (moving the caller's own would detach it,
 * and a second worker made from the same bytes would get nothing), and a
 * view into a bigger buffer, such as a small Node `Buffer` in the shared
 * pool, sends its own bytes only. A `URL` becomes its text and a `Response`
 * is read here, because neither can be posted.
 */
async function wasmMessage(source) {
  if (source && typeof source.then === "function") source = await source;
  if (typeof Response !== "undefined" && source instanceof Response) {
    if (!source.ok) throw new ZchemError(`cannot load ${source.url || "zchem.wasm"}: ${source.status} ${source.statusText}`);
    const bytes = new Uint8Array(await source.arrayBuffer()); // ours already: no copy
    return { value: bytes, transfer: [bytes.buffer] };
  }
  if (source instanceof ArrayBuffer || ArrayBuffer.isView(source)) {
    const view = source instanceof ArrayBuffer ? new Uint8Array(source) : new Uint8Array(source.buffer, source.byteOffset, source.byteLength);
    const bytes = new Uint8Array(view.byteLength);
    bytes.set(view);
    return { value: bytes, transfer: [bytes.buffer] };
  }
  if (source instanceof URL) return { value: source.href, transfer: [] };
  if (typeof source === "string" || source instanceof WebAssembly.Module) return { value: source, transfer: [] };
  throw new ZchemError("wasm: expected a URL, a path, bytes, a Response or a WebAssembly.Module");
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
   * `init()` takes (a URL or path, relative to zchem.js; bytes as an
   * `ArrayBuffer`, a typed array or a Node `Buffer`, which are copied, so
   * yours stay usable; a `Response` or a promise of one, read here; a
   * compiled `WebAssembly.Module`). Default: as `init()` finds it.
   */
  static async create({ worker = new URL("./worker.js", import.meta.url), wasm } = {}) {
    // Before the worker starts: a source that cannot be sent leaves no thread behind.
    const source = wasm === undefined ? null : await wasmMessage(wasm);
    const started = new ZchemWorker(await startWorker(worker));
    try {
      if (source) await started.#send("init", [source.value], source.transfer);
      else await started.#send("init", []);
    } catch (err) {
      started.terminate();
      throw err;
    }
    return started;
  }

  /** Runs the task `op` of worker.js with `args`; resolves with its result. */
  call(op, ...args) {
    return this.#send(op, args);
  }

  #send(op, args, transfer = []) {
    return new Promise((resolve, reject) => {
      const id = this.#next++;
      this.#pending.set(id, { resolve, reject });
      try {
        this.#worker.post({ id, op, args }, transfer);
      } catch (err) {
        // Arguments that cannot be cloned: nothing was sent, no answer will come.
        this.#pending.delete(id);
        reject(err);
      }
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
