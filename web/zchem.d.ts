// Type declarations for web/zchem.js.

/** Raised for every error the library reports. */
export class ZchemError extends Error {
  name: "ZchemError";
  constructor(message: string);
}

/** Bit values of `features()`. */
export const FEATURE_FULL: 1;
export const FEATURE_MORDRED: 2;
/** The build has InChI (`zig build wasm -Dwasm-inchi -Dinchi=PATH`). */
export const FEATURE_INCHI: 4;

/** What lenient reading can accept (`Mol.warnings`, `Atom.warnings`). */
export type ReadWarning = "over_valence" | "not_kekulized" | "aromatic_outside_ring";
export const READ_WARNINGS: readonly ReadWarning[];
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

/** RDKit's FilterCatalog sets; or them together (`PAINS`, `CHEMBL` and `ALL` are groups). */
export const FilterSet: Readonly<{
  PAINS_A: 1;
  PAINS_B: 2;
  PAINS_C: 4;
  BRENK: 8;
  NIH: 16;
  ZINC: 32;
  CHEMBL_GLAXO: 64;
  CHEMBL_DUNDEE: 128;
  CHEMBL_BMS: 256;
  CHEMBL_SURECHEMBL: 512;
  CHEMBL_MLSMR: 1024;
  CHEMBL_INPHARMATICA: 2048;
  CHEMBL_LINT: 4096;
  PAINS: 7;
  CHEMBL: 0x1fc0;
  ALL: 0x1fff;
}>;

/** RDKit's `rdMolHash.HashFunction`, for `Mol.molHash`. */
export const MolHash: Readonly<{
  ANONYMOUS_GRAPH: 0;
  ELEMENT_GRAPH: 1;
  CANONICAL_SMILES: 2;
  MURCKO_SCAFFOLD: 3;
  EXTENDED_MURCKO: 4;
  MOL_FORMULA: 5;
  ATOM_BOND_COUNTS: 6;
  DEGREE_VECTOR: 7;
  MESOMER: 8;
  HET_ATOM_TAUTOMER: 9;
  HET_ATOM_PROTOMER: 10;
  REDOX_PAIR: 11;
  REGIOISOMER: 12;
  NET_CHARGE: 13;
  SMALL_WORLD_INDEX_BR: 14;
  SMALL_WORLD_INDEX_BRL: 15;
  ARTHOR_SUBSTRUCTURE_ORDER: 16;
  HET_ATOM_TAUTOMER_V2: 17;
  HET_ATOM_PROTOMER_V2: 18;
}>;
export type MolHashFunction = (typeof MolHash)[keyof typeof MolHash];

/** The layers that go into RDKit's registration hash. */
export const RegHashScheme: Readonly<{ ALL_LAYERS: 0; STEREO_INSENSITIVE_LAYERS: 1; TAUTOMER_INSENSITIVE_LAYERS: 2 }>;
export type RegHashSchemeValue = (typeof RegHashScheme)[keyof typeof RegHashScheme];

/**
 * Where to load the module from: a URL or path (relative to zchem.js), a
 * `Response`, bytes, or a compiled module. Without it `zchem.wasm` next to
 * zchem.js is tried, then `../zig-out/wasm/zchem.wasm`.
 */
export type WasmSource = string | URL | Response | Promise<Response> | ArrayBuffer | ArrayBufferView | WebAssembly.Module;

/** Loads the WebAssembly module; call once before anything else. */
export function init(source?: WasmSource): Promise<void>;

/** Bit set of `FEATURE_FULL`, `FEATURE_MORDRED` and `FEATURE_INCHI`. */
export function features(): number;

/** Size of the WebAssembly linear memory in bytes. */
export function memoryBytes(): number;

/** The names of mordred's 2D descriptors (a build with mordred only). */
export function mordredNames(): string[];

/** Whether this build has InChI. Without it the InChI functions throw. */
export function inchiAvailable(): boolean;
/** The version of the InChI library, "1.07.5". */
export function inchiVersion(): string;
/** The InChIKey of an InChI string. */
export function inchiKey(inchi: string): string;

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
  /** What lenient reading accepted at this atom; `[]` for nothing. */
  warnings: ReadWarning[];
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
  /** Pixels, positive and at most 100000 (as `height`); other values throw. */
  width?: number;
  height?: number;
  /** Text under the drawing. */
  legend?: string;
  /** A SMARTS pattern (every atom of every match) or atom indices. */
  highlight?: string | ArrayLike<number>;
  highlightColor?: string;
  /** Positive, at most 10000. */
  bondLength?: number;
  /** Non-negative, at most 10000. */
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
  /** RDKit fingerprint, 1 to 16; default 7. */
  maxPath?: number;
  /** Default 2048; MACCS keys are always 167 bits; atom pairs and torsions need at least 5. */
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

/**
 * A bit vector of `nBits` bits: bit i is bit i % 8 of byte i / 8. The bits
 * that fill the last byte (a 7-bit fingerprint, the 167 MACCS keys) are
 * padding and not part of it. Fingerprints are comparable only when they
 * have the same number of bits: `tanimoto`, `dice`, `isSubsetOf`,
 * `maxMinPick` and `butinaCluster` throw a `ZchemError` otherwise.
 */
export class Fingerprint {
  /** ceil(nBits / 8) bytes. */
  readonly bytes: Uint8Array;
  readonly nBits: number;
  /** `nBits` defaults to eight per byte. Throws when it does not fit `bytes` or a padding bit is set. */
  constructor(bytes: Uint8Array, nBits?: number);
  /** The number of bits, `nBits`. */
  get length(): number;
  /** Bit `i`; a `RangeError` outside 0 to `nBits - 1`. */
  bit(i: number): boolean;
  popcount(): number;
  onBits(): number[];
  /** Lower-case hexadecimal, two digits per byte. The number of bits is not part of it. */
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

export type MmffVariant = "mmff94" | "mmff94s" | "MMFF94" | "MMFF94s";

/** A molecule. Call `free()` when done; the garbage collector is only a safety net. */
export class Mol {
  private constructor(handle: number);
  /** Reads SMILES, or CXSMILES with an extension block. */
  static fromSmiles(smiles: string, options?: { rdkitDialect?: boolean; sanitize?: boolean; lenient?: boolean }): Mol;
  static fromMolblock(block: string, options?: { sanitize?: boolean; lenient?: boolean }): Mol;
  /** A wwPDB Chemical Component Dictionary component from the text of one data block. */
  static fromCcd(text: string, options?: { lenient?: boolean }): Mol;
  /** What lenient reading accepted anywhere in the molecule; `[]` for nothing. */
  readonly warnings: ReadWarning[];
  /** Reads what `toBytes` wrote (a pickle of the molecule). Not for untrusted input. */
  static fromBytes(bytes: Uint8Array): Mol;
  /** The first molecule of a Marvin document (full build). */
  static fromMrv(text: string): Mol;
  /** PDB atoms up to the first END or ENDMDL; bonds from CONECT records or distances (full build). */
  static fromPdb(text: string): Mol;
  /** The first XYZ frame; bonds, orders and stereo from the geometry, net charge 0 (full build). */
  static fromXyz(text: string): Mol;
  /** The first Tripos Mol2 record (full build). */
  static fromMol2(text: string): Mol;
  /** The molecule a SELFIES string describes (full build). */
  /** The molecule an InChI string describes, as RDKit's MolFromInchi (a build with InChI). */
  static fromInchi(inchi: string): Mol;
  static fromSelfies(text: string): Mol;
  /** The molecule a DeepSMILES string describes (full build). */
  static fromDeepsmiles(text: string, options?: DeepsmilesOptions): Mol;

  readonly isFreed: boolean;
  free(): void;
  [Symbol.dispose](): void;
  copy(): Mol;

  toSmiles(options?: SmilesOptions): string;
  toMolblock(options?: MolblockOptions): string;
  toSvg(options?: SvgOptions): string;
  toBytes(): Uint8Array;
  /** Marvin document; a molecule without coordinates is drawn in 2D (full build). */
  toMrv(): string;
  /** PDB file; needs coordinates and hydrogens as atoms (full build). */
  toPdb(): string;
  /** XYZ frame; needs coordinates and hydrogens as atoms (full build). */
  toXyz(): string;
  /** Tripos Mol2 record (full build). */
  toMol2(): string;
  /** Same canonical CXSMILES, enhanced stereo groups included. */
  equals(other: Mol): boolean;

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
  /**
   * The coordinates change in place. `converged` is false when `maxIterations` were not
   * enough (calling again goes on); throws `ZchemError` when the minimization fails (no
   * descent direction, as with atoms piled on one point, or a NaN energy).
   */
  uffOptimize(options?: { maxIterations?: number }): { converged: boolean; energy: number };
  mmffEnergy(options?: { variant?: MmffVariant }): number;
  /** As `uffOptimize` with MMFF. */
  mmffOptimize(options?: { variant?: MmffVariant; maxIterations?: number }): { converged: boolean; energy: number };
  /** Smallest RMSD over every mapping of this molecule's atoms onto `reference` (RDKit's GetBestRMS); this molecule stays put. */
  bestRms(reference: Mol, options?: { heavyAtomsOnly?: boolean }): number;
  /** Moves this molecule onto `reference` as `bestRms` maps it; returns the RMSD. */
  alignTo(reference: Mol, options?: { heavyAtomsOnly?: boolean }): number;

  // Conformer sets, chemical features and pharmacophores (full build).
  /** Several conformers (RDKit's EmbedMultipleConfs followed by UFF), lowest energy first, each with `energy`. */
  embedMultiple(conformers?: number, options?: { seed?: number | bigint; pruneRms?: number; optimize?: boolean }): Mol[];
  /** The chemical features by RDKit's BaseFeatures.fdef (GetFeaturesForMol). */
  features(options?: { family?: string }): ChemicalFeature[];
  /**
   * The ways a pharmacophore fits this molecule's features on its own coordinates (RDKit's
   * GetAllPharmacophoreMatches). `bounds` lists `[feature, feature, lowest, highest]` distances.
   */
  pharmacophoreMatches(
    families: Iterable<string>,
    bounds?: [number, number, number, number][],
    options?: { check3d?: boolean; limit?: number },
  ): [string, number[]][][];
  /** How well this molecule's features, as placed, lie on those of `reference` (RDKit's FeatMaps). */
  featmapScore(reference: Mol, options?: { mode?: "all" | "closest" | "best" }): number;

  // Similarity by common parts, scaffold trees, abbreviations (full build).
  /** RASCAL's maximum common edge substructure with `other` (RDKit's rdRascalMCES.FindMCES, the best result). */
  rascalMces(other: Mol, options?: RascalOptions): RascalResult;
  /** Fraggle similarity of this molecule to `query` (RDKit's GetFraggleSimilarity) and the part of the query that gave it. */
  fraggleSimilarity(query: Mol, options?: { tverskyThreshold?: number }): { similarity: number; fragment: string | null };
  /** The scaffold tree (Schuffenhauer's rules as ScaffoldGraph applies them), from the Murcko scaffold down to one ring. */
  scaffoldTree(options?: { rule7?: boolean }): ScaffoldLevel[];
  /** A copy with groups replaced by labelled dummy atoms (RDKit's CondenseMolAbbreviations); CXSMILES carries the labels. */
  abbreviate(options?: { linkers?: boolean; maxCoverage?: number }): Mol;

  // 3D descriptors, surfaces, shape and conformer comparison (full build).
  /** RDKit's Descriptors3D of the coordinates, by name (PMI1, NPR1, RadiusOfGyration, ...). */
  descriptors3d(options?: { useAtomicMasses?: boolean }): Record<string, number>;
  /** One of RDKit's descriptor vectors, with its default parameters; all but AUTOCORR2D need 3D coordinates. */
  descriptorVector(kind: DescriptorVector): number[];
  /** RDKit's Coulomb matrix, one row per atom. */
  coulombMatrix(): number[][];
  /** Shrake-Rupley solvent accessible surface area with RDKit's van der Waals radii. */
  sasa(options?: { probeRadius?: number; points?: number }): SurfaceArea;
  /** RDKit's DoubleCubicLatticeVolume. */
  dclv(options?: { probeRadius?: number }): LatticeVolume;
  /** The 12 USR shape values (RDKit's GetUSR); compare with `usrScore`. */
  usr(): number[];
  /** The 60 USRCAT values (RDKit's GetUSRCAT). */
  usrcat(): number[];
  /** Shape Tanimoto distance as placed (0 the same shape); `oriented` puts copies on their principal axes first. */
  shapeTanimotoDistance(other: Mol, options?: { ignoreHs?: boolean; oriented?: boolean }): number;
  /** Shape Tversky index: `alpha` weighs this molecule's part outside `other`, `beta` the reverse. */
  shapeTverskyIndex(other: Mol, alpha: number, beta: number, options?: { ignoreHs?: boolean }): number;
  /** The fraction of the smaller molecule outside the other (RDKit's ShapeProtrudeDist). */
  shapeProtrudeDistance(other: Mol, options?: { ignoreHs?: boolean; allowReordering?: boolean }): number;
  /** Torsion fingerprint deviation to `other`, the same molecule with other coordinates. */
  tfd(other: Mol, options?: { maxDev?: "equal" | "spec"; useWeights?: boolean; ignoreColinearBonds?: boolean }): number;
  /** Open3DAlign (MMFF94, or Crippen contributions): moves this molecule onto `reference`. */
  o3aAlignTo(
    reference: Mol,
    options?: { crippen?: boolean; reflect?: boolean; localOnly?: boolean; move?: boolean },
  ): { score: number; rmsd: number };

  // Fragmentation and filters (full build).
  /** BRICS fragments: sorted canonical SMILES with labelled dummy atoms. */
  brics(options?: { allNodes?: boolean; singlePass?: boolean; minFragmentSize?: number }): string[];
  /** RECAP fragments: the leaves, or every fragment with `allChildren`; sorted SMILES. */
  recap(options?: { allChildren?: boolean; minFragmentSize?: number }): string[];
  /** Matching entries of the built-in filter catalogs as `[setName, entryName]`. */
  filterMatches(sets?: number): [string, string][];

  // Name and data fields, what an SD file record carries (full build).
  /** The first line of an SD file record; empty when the molecule has no name. */
  name: string;
  /** The data fields in order (a copy: assign an object or a `Map` to change them, or use `setProp`). */
  props: Record<string, string>;
  /** Sets a data field, replacing its value or adding it after the others. A name and a field name cannot hold a line break, a field name not '>' either. */
  setProp(key: string, value: string): void;

  // Hashes, enumerations and encodings (full build).
  /** One of RDKit's molecular hashes as the string RDKit writes. */
  molHash(fn?: MolHashFunction, options?: { cxStereoGroups?: boolean }): string;
  /** RDKit's registration hash: 40 hexadecimal digits. */
  registrationHash(scheme?: RegHashSchemeValue, options?: RegistrationHashOptions): string;
  /** The layers of the registration hash by name. */
  registrationLayers(options?: RegistrationHashOptions): Record<string, string>;
  /** The stereoisomers, sorted by canonical SMILES; `maxIsomers: null` for no limit. The caller frees them. */
  stereoisomers(options?: { onlyUnassigned?: boolean; unique?: boolean; maxIsomers?: number | null }): Mol[];
  /** Two to the number of stereo elements (saturated at 2^64 - 1 from 64 elements on). */
  stereoisomerCount(options?: { onlyUnassigned?: boolean }): number;
  /** Protonation states between two pH values (Dimorphite-DL). */
  protonationStates(minPh?: number, maxPh?: number, options?: { precision?: number; maxVariants?: number }): ProtonationStates;
  /** The resonance structures, most important first. The caller frees them. */
  resonanceStructures(options?: ResonanceOptions): Mol[] & { truncated: boolean };
  /** Matched molecular pair fragmentations as `[core, sideChains]`; the core is `null` for a single cut. */
  mmpa(options?: { minCuts?: number; maxCuts?: number; maxCutBonds?: number; pattern?: string }): [string | null, string][];
  /** SELFIES of the canonical Kekule SMILES. */
  /** The InChI (a build with InChI); `options` are the library's, separated by blanks ("-FixedH -RecMet"). */
  toInchi(options?: string): string;
  /** The InChIKey (27 characters); see `toInchi`. */
  toInchiKey(options?: string): string;
  toSelfies(): string;
  /** DeepSMILES of the canonical SMILES. */
  toDeepsmiles(options?: DeepsmilesOptions): string;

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

/** A reaction written as reaction SMARTS (`reactants>>products` with atom maps); full build. */
export class Reaction {
  constructor(smarts: string);
  readonly numReactants: number;
  readonly numProducts: number;
  /**
   * Product sets, one per way the reaction applies to the reactants (in the
   * order of the reactant templates), each an array of `numProducts` molecules.
   * The caller frees them.
   */
  run(reactants: Iterable<Mol>, options?: { maxSets?: number }): Mol[][];
  free(): void;
  [Symbol.dispose](): void;
}

/**
 * Turns molecules into rows of numbers described by a spec string: blocks
 * separated by `;`, each `name` or `name:param,param`, side by side
 * (`"morgan:radius=2,size=1024;maccs;rdkit217"`). Blocks: morgan, rdkitfp,
 * pattern, atompair, torsion, maccs, mqn, erg, rdkit217, desc, and mordred
 * in a build with it. Full build.
 */
export class Featurizer {
  constructor(spec: string);
  readonly spec: string;
  readonly numColumns: number;
  /** The name of each column. */
  readonly columns: string[];
  /** Whether every column is 0 or 1. */
  readonly allBits: boolean;
  /** The row of one molecule; a descriptor that cannot be computed is NaN. */
  featurize(mol: Mol): Float64Array;
  /** The rows of the molecules one after the other: `mols.length * numColumns` numbers. */
  matrix(mols: Iterable<Mol>): Float64Array;
  free(): void;
  [Symbol.dispose](): void;
}

export interface SplitOptions {
  method?: "random" | "scaffold" | "scaffoldBalanced" | "groups" | "stratified" | "time";
  /** Two or three numbers that add up to 1 (default 0.8, 0.1, 0.1). */
  fractions?: ArrayLike<number>;
  seed?: number | bigint;
  /** k-fold when 2 or more: the result is the fold of each molecule. */
  folds?: number;
  /** A label per molecule: the groups of "groups", the classes of "stratified". */
  groups?: ArrayLike<number>;
  /** A value per molecule for "time": the smallest go to the training set. */
  values?: ArrayLike<number>;
  /** The scaffold methods group by the generic scaffold. */
  genericScaffold?: boolean;
}

/** Assigns each molecule to the training (0), validation (1) or test (2) set, or to a fold; full build. */
export function split(mols: Iterable<Mol>, options?: SplitOptions): number[];

export interface McsOptions {
  atoms?: "elements" | "any" | "isotopes";
  bonds?: "order" | "order_exact" | "any";
  ringMatchesRingOnly?: boolean;
  completeRingsOnly?: boolean;
  /** Most atoms, then most bonds; the default is the reverse. */
  maximizeAtoms?: boolean;
  /** Fraction of the molecules that must contain it (default 1). */
  threshold?: number;
  /** Stop after this many steps; `canceled` is then true. */
  maxSteps?: number | bigint;
}

export interface McsResult {
  /** Empty when nothing is shared. */
  smarts: string;
  numAtoms: number;
  numBonds: number;
  canceled: boolean;
}

/** The maximum common substructure of two or more molecules (RDKit's FindMCS); full build. */
export function findMcs(mols: Iterable<Mol>, options?: McsOptions): McsResult;

/** The molecules of an SD file, with their names and data fields, and how many records were skipped (`skipBad`); full build. */
export function readSdf(text: string, options?: { skipBad?: boolean; lenient?: boolean }): { mols: Mol[]; skipped: number };

/** The molecules as SD file records, with their names and data fields (full build). */
export function writeSdf(mols: Iterable<Mol>): string;

export interface DeepsmilesOptions {
  /** Ring closures as sizes instead of digit pairs (default true). */
  rings?: boolean;
  /** Branches as closing parentheses only (default true). */
  branches?: boolean;
}

export interface RegistrationHashOptions {
  /** Free text for the escape layer (no line breaks). */
  escape?: string;
  /** The second version of the tautomer hash. */
  tautomerV2?: boolean;
}

export interface ProtonationStates {
  smiles: string[];
  /** More states were possible than `maxVariants`; the most probable were kept. */
  truncated: boolean;
  /** The molecule could not be neutralized and `smiles` holds it as it was. */
  fallback: boolean;
}

export interface ResonanceOptions {
  allowIncompleteOctets?: boolean;
  allowChargeSeparation?: boolean;
  unconstrainedCations?: boolean;
  unconstrainedAnions?: boolean;
  /** Default 1000. */
  maxStructs?: number;
  /** Ends the search early (default 2 ** 24); the result then has `truncated` set. */
  maxSteps?: number;
}

/** Every molecule of a ChemDraw CDXML document, with the name it has there (full build). The caller frees them. */
export function readCdxml(text: string): Mol[];
/** Every molecule of a Marvin document, with the name it has there (full build). The caller frees them. */
export function readMrv(text: string): Mol[];

/** DeepSMILES of a SMILES string (text level); full build. */
export function smilesToDeepsmiles(smiles: string, options?: DeepsmilesOptions): string;
/** The SMILES of a DeepSMILES string (text level); full build. */
export function deepsmilesToSmiles(deepsmiles: string, options?: DeepsmilesOptions): string;

export interface RGroupRow {
  /** Position of the molecule in the input. */
  index: number;
  /** The core as found in the molecule, with `[*:n]` where R groups attach. */
  core: string;
  /** SMILES of the R groups by label (`"R1"`); labels without a group are absent. */
  groups: Record<string, string>;
}

export interface RGroupDecomposition {
  /** The R labels of the table: `"R1"`, `"R2"`, ... */
  labels: string[];
  rows: RGroupRow[];
  /** Positions of the molecules the core does not match. */
  unmatched: number[];
}

/**
 * R-group decomposition around a core (SMILES, or SMARTS with `coreIsSmarts`;
 * attachment points are dummy atoms such as `[*:1]`); full build.
 */
export function rgroupDecompose(
  core: string,
  mols: Iterable<Mol>,
  options?: { coreIsSmarts?: boolean; onlyMatchAtRgroups?: boolean; keepHydrogenRgroups?: boolean },
): RGroupDecomposition;

/** Indices of `count` diverse fingerprints (RDKit's MaxMinPicker on 1 - Tanimoto); full build. */
export interface ChemicalFeature {
  family: string;
  type: string;
  atoms: number[];
  /** Null for a molecule without coordinates. */
  position: [number, number, number] | null;
}

/** The best RMSD between every two conformers of one molecule: the lower triangle, (1,0), (2,0), (2,1), ...; full build. */
export function conformerRmsdMatrix(conformers: Iterable<Mol>, options?: { heavyAtomsOnly?: boolean; symmetry?: boolean }): number[];
/** The torsion fingerprint deviation between every two conformers, in the same layout; full build. */
export function conformerTfdMatrix(
  conformers: Iterable<Mol>,
  options?: { maxDev?: "equal" | "spec"; useWeights?: boolean; ignoreColinearBonds?: boolean },
): number[];
/** Butina clusters of `n` items from the lower triangle of their distances, the centroid first; full build. */
export function clusterDistances(distances: ArrayLike<number>, n: number, cutoff: number, options?: { reordering?: boolean }): number[][];

/** RDKit's RascalOptions, as far as they are wrapped. */
export interface RascalOptions {
  similarityThreshold?: number;
  ringMatchesRingOnly?: boolean;
  completeSmallestRings?: boolean;
  exactConnectionsMatch?: boolean;
  singleLargestFrag?: boolean;
  ignoreBondOrders?: boolean;
  completeAromaticRings?: boolean;
  ignoreAtomAromaticity?: boolean;
  /** The result does not depend on the order the atoms were written in. */
  canonicalOrder?: boolean;
  /** Ends a long search early (0: no limit). */
  maxSteps?: number | bigint;
}

export interface RascalResult {
  /** Empty when the molecules are less similar than the threshold or share nothing. */
  smarts: string;
  /** Johnson similarity. */
  similarity: number;
  numBonds: number;
  numAtoms: number;
  timedOut: boolean;
}

export interface ScaffoldLevel {
  smiles: string;
  numRings: number;
  /** The rule that chose this level, by ScaffoldGraph's name; `none` for the first. */
  rule: string;
}

export interface ScaffoldNetworkOptions {
  includeGenericScaffolds?: boolean;
  includeGenericBondScaffolds?: boolean;
  includeScaffoldsWithoutAttachments?: boolean;
  includeScaffoldsWithAttachments?: boolean;
  keepOnlyFirstFragment?: boolean;
  pruneBeforeFragmenting?: boolean;
  flattenIsotopes?: boolean;
  flattenChirality?: boolean;
  flattenKeepLargest?: boolean;
  /** The BRICS bond breakers, both fragments kept (getBRICSNetworkParams). */
  brics?: boolean;
}

export interface ScaffoldNetwork {
  nodes: string[];
  /** How often each node was reached. */
  counts: number[];
  /** From how many molecules each node was reached. */
  molCounts: number[];
  /** [from, to, type]: Fragment, Generic, GenericBond, RemoveAttachment or Initialize. */
  edges: [number, number, string][];
}

/** The scaffold network of molecules (RDKit's CreateScaffoldNetwork); full build. */
export function scaffoldNetwork(mols: Iterable<Mol>, options?: ScaffoldNetworkOptions): ScaffoldNetwork;
/**
 * Clusters molecules by the similarity of their RASCAL MCES (RDKit's RascalCluster, or with
 * `butina` RascalButinaCluster): arrays of indices, largest first. The fuzzy clusters may
 * overlap and end with the molecules that have no neighbour. Full build.
 */
export function rascalCluster(mols: Iterable<Mol>, options?: { similarityCutoff?: number; butina?: boolean }): number[][];
/** Joins molecules at dummy atoms with the same label (RDKit's molzip); full build. */
export function molzip(mols: Iterable<Mol>, options?: { label?: "atomMap" | "isotope" | "fragmentOnBonds" }): Mol;
/** The molecules a CXSMILES (or a Molfile) with position variation, link nodes or repeat units stands for; full build. */
export function enumerateMolecules(text: string, options?: { molblock?: boolean; maxPerOperation?: number }): Mol[];
/** The retro template of an atom-mapped reaction SMILES (rdchiral's extract_from_reaction); full build. */
export function extractTemplate(reactionSmiles: string): string;
/** Applies a retro template to a SMILES (rdchiral's rdchiralRunText): the precursor sets; full build. */
export function retroRun(template: string, smiles: string): string[];

export const DescriptorVector: {
  readonly AUTOCORR2D: 0;
  readonly AUTOCORR3D: 1;
  readonly RDF: 2;
  readonly MORSE: 3;
  readonly WHIM: 4;
  readonly GETAWAY: 5;
};
export type DescriptorVector = (typeof DescriptorVector)[keyof typeof DescriptorVector];

export interface SurfaceArea {
  total: number;
  polar: number;
  apolar: number;
  /** The area of each atom. */
  atoms: number[];
}

export interface LatticeVolume {
  surfaceArea: number;
  volume: number;
  vdwVolume: number;
  compactness: number;
  packingDensity: number;
  polarSurfaceArea: number;
  polarVolume: number;
}

/** RDKit's GetUSRScore of two USR or USRCAT descriptors; `weights` has one entry per block of 12. */
export function usrScore(a: ArrayLike<number>, b: ArrayLike<number>, options?: { weights?: ArrayLike<number> }): number;

export function maxMinPick(fingerprints: Iterable<Fingerprint>, count: number, options?: { seed?: number }): number[];
/** Butina clusters on 1 - Tanimoto, each the centroid followed by its other members; full build. */
export function butinaCluster(fingerprints: Iterable<Fingerprint>, cutoff: number, options?: { reordering?: boolean }): number[][];
