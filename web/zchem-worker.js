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

function closedError(message, cause) {
  const err = new ZchemError(message);
  if (cause !== undefined) err.cause = cause;
  return err;
}

/**
 * The two kinds of worker behind one interface. `listen(onMessage,
 * onClosed)` reports every answer and, once, the reason (a `ZchemError`)
 * the worker will give no more of them; it returns a function that removes
 * the listeners.
 */
async function startWorker(url) {
  if (isNode) {
    const { Worker } = await import("node:worker_threads");
    const worker = new Worker(url);
    return {
      post: (message, transfer) => worker.postMessage(message, transfer),
      listen(onMessage, onClosed) {
        // An uncaught exception in the worker: Node stops the thread.
        const onError = (err) => onClosed(closedError(`the worker failed: ${(err && err.message) || err}`, err));
        // An answer that could not be read: the call it was for would wait forever.
        const onMessageError = (err) => onClosed(closedError(`an answer of the worker could not be read: ${(err && err.message) || err}`, err));
        // The thread is gone, whatever ended it (process.exit() in the worker included).
        const onExit = (code) => onClosed(closedError(`the worker exited (code ${code})`));
        worker.on("message", onMessage);
        worker.on("error", onError);
        worker.on("messageerror", onMessageError);
        worker.on("exit", onExit);
        return () => {
          worker.off("message", onMessage);
          worker.off("messageerror", onMessageError);
          worker.off("exit", onExit);
          // An "error" event nobody listens for is thrown in this thread:
          // one that is still on its way must find a listener.
          worker.off("error", onError);
          worker.on("error", () => {});
        };
      },
      terminate: () => {
        worker.terminate().catch(() => {});
      },
    };
  }
  const worker = new Worker(url, { type: "module" });
  return {
    post: (message, transfer) => worker.postMessage(message, transfer),
    listen(onMessage, onClosed) {
      const message = (event) => onMessage(event.data);
      // worker.js could not be loaded, or threw outside a task. A browser
      // keeps such a worker, but the call the error belongs to is unknown.
      const error = (event) => onClosed(closedError(`the worker failed: ${event.message || "worker.js could not be loaded or run"}`, event.error ?? undefined));
      const messageError = () => onClosed(closedError("an answer of the worker could not be read"));
      worker.addEventListener("message", message);
      worker.addEventListener("error", error);
      worker.addEventListener("messageerror", messageError);
      return () => {
        worker.removeEventListener("message", message);
        worker.removeEventListener("error", error);
        worker.removeEventListener("messageerror", messageError);
      };
    },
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
  #closed = null; // why the worker takes no more calls (a ZchemError), once it does not
  #unlisten;

  constructor(worker) {
    this.#worker = worker;
    this.#unlisten = worker.listen(
      (message) => {
        const entry = message ? this.#pending.get(message.id) : undefined;
        if (!entry) return;
        this.#pending.delete(message.id);
        if (message.ok) entry.resolve(message.result);
        else entry.reject(new ZchemError(message.error));
      },
      (reason) => this.#close(reason),
    );
  }

  /**
   * The one way out, for `terminate()`, a worker that failed and one that
   * exited: no more calls, the thread stopped, the listeners removed and
   * every call still waiting rejected with `reason`. Only the first reason
   * counts.
   */
  #close(reason) {
    if (this.#closed) return;
    this.#closed = reason;
    this.#unlisten();
    this.#worker.terminate();
    const waiting = [...this.#pending.values()];
    this.#pending.clear();
    for (const entry of waiting) entry.reject(reason);
  }

  /** True once the worker was terminated, failed or exited: every call is rejected from then on. */
  get closed() {
    return this.#closed !== null;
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

  /**
   * Runs the task `op` of worker.js with `args`; resolves with its result.
   * Rejects with a `ZchemError` when the task fails, when the worker stops
   * before it answers, and at once when the worker is already closed.
   */
  call(op, ...args) {
    return this.#send(op, args);
  }

  #send(op, args, transfer = []) {
    return new Promise((resolve, reject) => {
      if (this.#closed) {
        reject(closedError(`the worker is closed: ${this.#closed.message}`, this.#closed));
        return;
      }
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

  /**
   * Stops the worker. Calls still waiting for an answer are rejected, and so
   * is every later call, with a `ZchemError`. Calling it again does nothing.
   */
  terminate() {
    this.#close(new ZchemError("the worker was terminated"));
  }
}
