// Type declarations for web/zchem-worker.js.

import type { McsOptions, McsResult, MmffVariant, WasmSource } from "./zchem.js";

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
   * (default: next to this file); `wasm`: where zchem.wasm is (a URL string,
   * or bytes), as `init()` takes it.
   */
  static create(options?: { worker?: string | URL; wasm?: Exclude<WasmSource, Response | Promise<Response> | WebAssembly.Module> }): Promise<ZchemWorker>;
  /** Runs a task of worker.js by name. */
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
  describe(options: { mol: MolInput }): Promise<{ smiles: string; descriptors: Record<string, number | string | null> }>;
  /** Stops the worker; calls still waiting are rejected. */
  terminate(): void;
}
