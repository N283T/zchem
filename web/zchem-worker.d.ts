// Type declarations for web/zchem-worker.js.

import type { McsOptions, McsResult, MmffVariant, ProtonationStates, RGroupDecomposition, WasmSource } from "./zchem.js";

/** A molecule given to a task: SMILES, `{smiles}` or `{molblock}`. */
export type MolInput = string | { smiles: string } | { molblock: string };

export type ForceField = "uff" | MmffVariant;

export interface WorkerEmbedOptions {
  mol: MolInput;
  seed?: number;
  conformers?: number;
  /** Let the embedder optimize with UFF (default true). */
  optimize?: boolean;
  /** A further optimization after the embedder's own. */
  forceField?: ForceField | null;
  maxIterations?: number;
}

export class ZchemWorker {
  /**
   * Starts worker.js and loads the module in it. `worker`: URL of worker.js
   * (default: next to this file); `wasm`: where zchem.wasm is, as `init()`
   * takes it (default: as `init()` finds it). A URL is sent as text and a
   * relative one is resolved against zchem.js; bytes (`ArrayBuffer`, typed
   * array, Node `Buffer`) are copied once and stay usable by the caller; a
   * `Response` is read on the calling thread. Rejects with a `ZchemError`
   * for anything else, and when the module cannot be loaded.
   */
  static create(options?: { worker?: string | URL; wasm?: WasmSource }): Promise<ZchemWorker>;
  /**
   * True once the worker was terminated, failed (an uncaught error, an
   * answer that could not be read) or exited: it runs nothing any more.
   */
  readonly closed: boolean;
  /**
   * Runs a task of worker.js by name. Like every task method, it rejects
   * with a `ZchemError` when the task fails, when the worker stops before
   * it answers ("the worker was terminated", "the worker exited (code N)",
   * "the worker failed: ...") and, without waiting, when the worker is
   * closed already ("the worker is closed: ...", the reason as `cause`).
   */
  call<T = unknown>(op: string, ...args: unknown[]): Promise<T>;
  /** A conformer: its 3D Molfile, the SMILES of the input, the energy and whether the optimization converged. */
  embed(options: WorkerEmbedOptions): Promise<{ molblock: string; smiles: string; energy: number; converged: boolean }>;
  optimize(options: { mol: MolInput; forceField?: ForceField; maxIterations?: number }): Promise<{ molblock: string; converged: boolean; energy: number }>;
  /** Best RMSD of `probe` onto `reference` (both with coordinates). */
  rms(options: { probe: MolInput; reference: MolInput; heavyAtomsOnly?: boolean }): Promise<number>;
  /** Product sets as arrays of SMILES. */
  react(options: { smarts: string; reactants: MolInput[]; maxSets?: number }): Promise<string[][]>;
  mcs(options: { mols: MolInput[] } & McsOptions): Promise<McsResult>;
  fragments(options: { mol: MolInput; method?: "brics" | "recap"; allNodes?: boolean; allChildren?: boolean; singlePass?: boolean; minFragmentSize?: number }): Promise<string[]>;
  filter(options: { mol: MolInput; sets?: number }): Promise<[string, string][]>;
  /** SMILES of the stereoisomers or resonance structures, the protonation states, or the MMPA pairs; the options are those of the `Mol` method of that kind. */
  enumerate(options: { mol: MolInput; kind: "stereoisomers" | "resonance" }): Promise<string[]>;
  enumerate(options: { mol: MolInput; kind: "protonation"; minPh?: number; maxPh?: number; precision?: number; maxVariants?: number }): Promise<ProtonationStates>;
  enumerate(options: { mol: MolInput; kind: "mmpa"; minCuts?: number; maxCuts?: number; maxCutBonds?: number; pattern?: string }): Promise<[string | null, string][]>;
  rgroups(options: { core: string; mols: MolInput[]; coreIsSmarts?: boolean; onlyMatchAtRgroups?: boolean; keepHydrogenRgroups?: boolean }): Promise<RGroupDecomposition>;
  describe(options: { mol: MolInput }): Promise<{ smiles: string; descriptors: Record<string, number | string | null> }>;
  /** Stops the worker; calls still waiting and every later call are rejected. Calling it again does nothing. */
  terminate(): void;
}
