// Type declarations for web/zchem.js.

/** Raised for every error the library reports. */
export class ZchemError extends Error {
  name: "ZchemError";
  constructor(message: string);
}

/** Bit values of `features()`. */
export const FEATURE_FULL: 1;
export const FEATURE_MORDRED: 2;

export const BondOrder: Readonly<{ ZERO: 0; SINGLE: 1; DOUBLE: 2; TRIPLE: 3; QUADRUPLE: 4; AROMATIC: 5; DATIVE: 6 }>;

export const FingerprintType: Readonly<{
  MORGAN: 0;
  RDKIT: 1;
  PATTERN: 2;
  MACCS: 3;
  ATOM_PAIR: 4;
  TORSION: 5;
  FEATURE_MORGAN: 6;
}>;
export type FingerprintKind = 0 | 1 | 2 | 3 | 4 | 5 | 6;

/**
 * Where to load the module from: a URL or path (relative to zchem.js), a
 * `Response`, bytes, or a compiled module. Without it `zchem.wasm` next to
 * zchem.js is tried, then `../zig-out/wasm/zchem.wasm`.
 */
export type WasmSource = string | URL | Response | Promise<Response> | ArrayBuffer | ArrayBufferView | WebAssembly.Module;

/** Loads the WebAssembly module; call once before anything else. */
export function init(source?: WasmSource): Promise<void>;

/** Bit set of `FEATURE_FULL` and `FEATURE_MORDRED`. */
export function features(): number;

/** Size of the WebAssembly linear memory in bytes. */
export function memoryBytes(): number;

/** The names of mordred's 2D descriptors (a build with mordred only). */
export function mordredNames(): string[];

export interface Atom {
  index: number;
  atomicNum: number;
  formalCharge: number;
  isotope: number;
  hydrogens: number;
  radicalElectrons: number;
  isAromatic: boolean;
  degree: number;
  atomMap: number;
}

export interface Bond {
  index: number;
  begin: number;
  end: number;
  /** A `BondOrder` value. */
  order: number;
  isAromatic: boolean;
}

export interface SmilesOptions {
  /** Default true. */
  canonical?: boolean;
  /** Keep stereo; default true. */
  isomeric?: boolean;
  /** Append a CXSMILES block with the enhanced stereo groups. */
  cx?: boolean;
  /** Append a CXSMILES block that also has radicals and coordinates. */
  coords?: boolean;
}

export interface MolblockOptions {
  v3000?: boolean;
  /** Draw coordinates for a molecule without them (default true). */
  generateCoords?: boolean;
}

export interface SvgOptions {
  width?: number;
  height?: number;
  /** Text under the drawing. */
  legend?: string;
  /** A SMARTS pattern (every atom of every match) or atom indices. */
  highlight?: string | ArrayLike<number>;
  highlightColor?: string;
  bondLength?: number;
  padding?: number;
  /** Fill of the whole drawing; transparent by default. */
  background?: string;
  /** Colour of bonds; `"currentColor"` follows the page's text colour. */
  color?: string;
  /** Colour heteroatoms by element (default true). */
  elementColors?: boolean;
  atomIndices?: boolean;
  bondIndices?: boolean;
  /** CIP labels and stereo group labels. */
  stereoLabels?: boolean;
  /** Label terminal carbon atoms. */
  methyl?: boolean;
  /** Show atom map numbers (default true). */
  atomMapNumbers?: boolean;
  /** Draw unspecified stereocentres with a wavy bond. */
  wavy?: boolean;
}

export interface MatchOptions {
  useChirality?: boolean;
}

export interface MatchesOptions extends MatchOptions {
  /** Report one match per atom set (default true). */
  uniquify?: boolean;
  /** Default 1000. */
  maxMatches?: number;
}

export interface FingerprintOptions {
  /** Morgan and feature Morgan; default 2. */
  radius?: number;
  /** RDKit fingerprint; default 7. */
  maxPath?: number;
  /** Default 2048; MACCS keys are always 167 bits. */
  nBits?: number;
  chirality?: boolean;
}

export interface EmbedOptions {
  /** Default 42. */
  seed?: number;
  /** Conformers to try; the one with the lowest UFF energy is kept. */
  conformers?: number;
  /** Optimize with UFF (default true). */
  optimize?: boolean;
}

export type ParentKind = "fragment" | "charge" | "isotope" | "stereo" | "tautomer" | "super";

/** Basic descriptors under the column names of `zchem desc`, plus `formula`. */
export interface Descriptors {
  formula: string;
  mol_weight: number;
  exact_mass: number;
  formal_charge: number;
  heavy_atoms: number;
  heteroatoms: number;
  rings: number;
  aromatic_rings: number;
  rotatable_bonds: number;
  h_bond_donors: number;
  h_bond_acceptors: number;
  lipinski_donors: number;
  lipinski_acceptors: number;
  fraction_csp3: number;
  stereocenters: number;
  unspecified_stereocenters: number;
  tpsa: number;
  crippen_logp: number;
  crippen_mr: number;
  amide_bonds: number;
  spiro_atoms: number;
  bridgehead_atoms: number;
  saturated_rings: number;
  aliphatic_rings: number;
  aromatic_heterocycles: number;
  aromatic_carbocycles: number;
  saturated_heterocycles: number;
  saturated_carbocycles: number;
  aliphatic_heterocycles: number;
  aliphatic_carbocycles: number;
  heterocycles: number;
  valence_electrons: number;
  radical_electrons: number;
  heavy_atom_mol_weight: number;
  balaban_j: number | null;
  bertz_ct: number | null;
  chi0: number;
  chi1: number;
  chi0v: number;
  chi1v: number;
  chi2v: number;
  chi3v: number;
  chi4v: number;
  chi0n: number;
  chi1n: number;
  chi2n: number;
  chi3n: number;
  chi4n: number;
  kappa1: number;
  kappa2: number;
  kappa3: number;
  hall_kier_alpha: number;
  qed: number;
  labute_asa: number;
  [vsa: `${"peoe" | "smr" | "slogp"}_vsa${number}`]: number;
}

/** A bit vector: bit i is bit i % 8 of byte i / 8. */
export class Fingerprint {
  readonly bytes: Uint8Array;
  readonly nBits: number;
  constructor(bytes: Uint8Array, nBits?: number);
  get length(): number;
  bit(i: number): boolean;
  popcount(): number;
  onBits(): number[];
  /** Lower-case hexadecimal, two digits per byte. */
  hex(): string;
  static fromHex(text: string, nBits?: number): Fingerprint;
  tanimoto(other: Fingerprint): number;
  dice(other: Fingerprint): number;
  isSubsetOf(other: Fingerprint): boolean;
}

/** A substructure pattern: SMARTS, or a molecule used as one. */
export class Query {
  private constructor(handle: number);
  static fromSmarts(smarts: string): Query;
  static fromMol(mol: Mol): Query;
  static isValidSmarts(smarts: string): boolean;
  /** `null` for a valid pattern, otherwise the error message. */
  static validateSmarts(smarts: string): string | null;
  get numAtoms(): number;
  /** The bits a molecule must have to match (pattern fingerprint; full build). */
  screen(nBits?: number): Fingerprint;
  readonly isFreed: boolean;
  free(): void;
  [Symbol.dispose](): void;
}

/** A molecule. Call `free()` when done; the garbage collector is only a safety net. */
export class Mol {
  private constructor(handle: number);
  /** Reads SMILES, or CXSMILES with an extension block. */
  static fromSmiles(smiles: string, options?: { rdkitDialect?: boolean; sanitize?: boolean }): Mol;
  static fromMolblock(block: string, options?: { sanitize?: boolean }): Mol;
  static fromBytes(bytes: Uint8Array): Mol;

  readonly isFreed: boolean;
  free(): void;
  [Symbol.dispose](): void;
  copy(): Mol;

  toSmiles(options?: SmilesOptions): string;
  toMolblock(options?: MolblockOptions): string;
  toSvg(options?: SvgOptions): string;
  toBytes(): Uint8Array;

  get numAtoms(): number;
  get numBonds(): number;
  get formula(): string;
  atom(index: number): Atom;
  atoms(): Atom[];
  bond(index: number): Bond;
  bonds(): Bond[];
  /** `null` when the molecule has no coordinates. */
  coords(): { coords: [number, number, number][]; is3d: boolean } | null;
  compute2dCoords(): void;
  cipLabels(): { atoms: Map<number, string>; bonds: Map<number, string> };
  addHs(): void;

  // Standardization (full build).
  fragments(): Mol[];
  largestFragment(): Mol;
  uncharge(options?: { force?: boolean }): Mol;
  normalize(): Mol;
  chargeParent(): Mol;
  cleanup(): Mol;
  disconnectMetals(): Mol;
  reionize(): Mol;
  removeFragments(): Mol;
  canonicalTautomer(): Mol;
  parent(kind: ParentKind, options?: { skipStandardize?: boolean }): Mol;
  /** `truncated` is true when a limit cut the enumeration short. */
  tautomers(): Mol[] & { truncated: boolean };
  murckoScaffold(options?: { generic?: boolean }): Mol;
  removeStereo(): void;
  removeIsotopes(): void;

  // 3D (full build).
  /** A 3D conformer with explicit hydrogens; `energy` is its UFF energy (NaN without optimization). */
  embed(options?: EmbedOptions): Mol & { energy: number };
  uffEnergy(): number;
  uffOptimize(options?: { maxIterations?: number }): { converged: boolean; energy: number };

  // Descriptors.
  descriptors(): Descriptors;
  /** One of the basic descriptors by name, e.g. `"mol_weight"`. */
  descriptor(name: keyof Descriptors | string): number | string | null;
  /** RDKit's 217 descriptors (full build); non-finite values are `null`. */
  descriptorsRdkit(): Record<string, number | null>;
  /** mordred's 2D descriptors (a build with mordred only). */
  mordred(): Record<string, number | null>;

  // Substructure search; `query` is a Query, a Mol or a SMARTS string.
  hasSubstructMatch(query: Query | Mol | string, options?: MatchOptions): boolean;
  substructMatches(query: Query | Mol | string, options?: MatchesOptions): number[][];

  // Fingerprints (full build).
  fingerprint(kind?: FingerprintKind, options?: FingerprintOptions): Fingerprint;
}
