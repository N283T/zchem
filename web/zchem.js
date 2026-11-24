// zchem for JavaScript: a thin wrapper over zchem.wasm (see ../src/wasm_api.zig).
// ES module without dependencies; works in browsers and in Node 22.
//
//   import { init, Mol } from "./zchem.js";
//   await init();                       // loads zchem.wasm once
//   const mol = Mol.fromSmiles("c1ccccc1O");
//   console.log(mol.toSmiles(), mol.descriptors().mol_weight);
//   mol.free();                         // or let the garbage collector do it
//
// The names follow the Python package (python/zchem/__init__.py) in camelCase.

/** Raised for every error the library reports (invalid input, out of memory, ...). */
export class ZchemError extends Error {
  constructor(message) {
    super(message);
    this.name = "ZchemError";
  }
}

/** Bit values of `features()`. */
export const FEATURE_FULL = 1;
export const FEATURE_MORDRED = 2;

export const BondOrder = Object.freeze({ ZERO: 0, SINGLE: 1, DOUBLE: 2, TRIPLE: 3, QUADRUPLE: 4, AROMATIC: 5, DATIVE: 6 });

export const FingerprintType = Object.freeze({
  MORGAN: 0,
  RDKIT: 1,
  PATTERN: 2,
  MACCS: 3,
  ATOM_PAIR: 4,
  TORSION: 5,
  FEATURE_MORGAN: 6,
});

const PARENTS = ["fragment", "charge", "isotope", "stereo", "tautomer", "super"];
const OP = {
  cleanup: 0,
  disconnectMetals: 1,
  reionize: 2,
  removeFragments: 3,
  canonicalTautomer: 4,
  parentBase: 5,
  uncharge: 11,
  unchargeForce: 12,
  normalize: 13,
  largestFragment: 14,
  murckoScaffold: 15,
  genericScaffold: 16,
};
const SKIP_CLEANUP = 0x100;

// Names of the Python package's Descriptor enum that differ from the
// column names of `descriptors()`.
const DESCRIPTOR_ALIASES = { hbond_acceptors: "h_bond_acceptors", hbond_donors: "h_bond_donors" };

const encoder = new TextEncoder();
const decoder = new TextDecoder("utf-8");

let wasm = null; // the exports of the instance
let loading = null;

async function readSource(source) {
  if (source instanceof WebAssembly.Module) return { module: source };
  if (source instanceof ArrayBuffer || ArrayBuffer.isView(source)) return { bytes: source };
  if (source && typeof source.then === "function") return readSource(await source);
  if (typeof Response !== "undefined" && source instanceof Response) return { response: source };
  const url = source instanceof URL ? source : new URL(source, import.meta.url);
  const isNode = typeof process !== "undefined" && process.versions != null && process.versions.node != null;
  if (isNode && url.protocol === "file:") {
    const { readFile } = await import("node:fs/promises");
    return { bytes: await readFile(url) };
  }
  const response = await fetch(url);
  if (!response.ok) throw new ZchemError(`cannot load ${url}: ${response.status} ${response.statusText}`);
  return { response };
}

async function instantiate(input) {
  const imports = {};
  if (input.module) return { instance: await WebAssembly.instantiate(input.module, imports) };
  if (input.bytes) return await WebAssembly.instantiate(input.bytes, imports);
  const response = input.response;
  if (WebAssembly.instantiateStreaming && (response.headers.get("content-type") || "").startsWith("application/wasm")) {
    return await WebAssembly.instantiateStreaming(response, imports);
  }
  return await WebAssembly.instantiate(await response.arrayBuffer(), imports);
}

/**
 * Loads the WebAssembly module (once). `source` is a URL or path (relative to
 * this file), a `Response`, bytes, or a compiled `WebAssembly.Module`. Without
 * it, `zchem.wasm` next to this file is tried, then `../zig-out/wasm/zchem.wasm`.
 */
export async function init(source) {
  if (wasm) return;
  if (!loading) {
    loading = (async () => {
      const candidates = source !== undefined ? [source] : ["./zchem.wasm", "../zig-out/wasm/zchem.wasm"];
      let failure = null;
      for (const candidate of candidates) {
        try {
          const { instance } = await instantiate(await readSource(candidate));
          wasm = instance.exports;
          return;
        } catch (err) {
          failure = err;
        }
      }
      throw new ZchemError(`cannot load zchem.wasm: ${failure && failure.message}`);
    })();
    loading.catch(() => {
      loading = null;
    });
  }
  await loading;
}

function api() {
  if (!wasm) throw new ZchemError("zchem is not loaded: await init() first");
  return wasm;
}

/** Bit set of FEATURE_FULL and FEATURE_MORDRED. */
export function features() {
  return api().zchem_features();
}

/** Bytes of the WebAssembly linear memory (for leak checks). */
export function memoryBytes() {
  return api().memory.buffer.byteLength;
}

function bytesOf(ptr, len) {
  return new Uint8Array(api().memory.buffer, ptr, len);
}

function lastError() {
  const w = api();
  return decoder.decode(bytesOf(w.zchem_error_ptr(), w.zchem_error_len()));
}

function check(status) {
  if (status < 0) throw new ZchemError(lastError());
  return status;
}

/** Runs `fn(ptr, len)` on UTF-8 or raw bytes copied into wasm memory. */
function withBytes(data, fn) {
  const w = api();
  const bytes = typeof data === "string" ? encoder.encode(data) : data;
  const ptr = w.zchem_alloc(bytes.length);
  if (!ptr) throw new ZchemError("out of memory");
  try {
    bytesOf(ptr, bytes.length).set(bytes);
    return fn(ptr, bytes.length);
  } finally {
    w.zchem_free(ptr, bytes.length);
  }
}

/** Options as the NUL-separated key/value blob of the wasm interface. */
function blob(options) {
  const parts = [];
  for (const [key, value] of Object.entries(options)) {
    if (value === undefined || value === null || value === false) continue;
    parts.push(key, value === true ? "1" : Array.isArray(value) ? value.join(",") : String(value));
  }
  return parts.length ? encoder.encode(parts.join("\0") + "\0") : new Uint8Array(0);
}

function resultBytes(length) {
  check(length);
  const w = api();
  return bytesOf(w.zchem_result_ptr(), length).slice();
}

function resultText(length) {
  check(length);
  const w = api();
  return decoder.decode(bytesOf(w.zchem_result_ptr(), length));
}

function resultJson(length) {
  return JSON.parse(resultText(length));
}

// ---------------------------------------------------------------------------
// Handles: freed by `free()`, and by the garbage collector as a safety net.

const molRegistry = new FinalizationRegistry((handle) => {
  if (wasm) wasm.zchem_mol_free(handle);
});
const queryRegistry = new FinalizationRegistry((handle) => {
  if (wasm) wasm.zchem_query_free(handle);
});

function descriptorKey(name) {
  return DESCRIPTOR_ALIASES[name] || name;
}

function fingerprintBits(kind, nBits) {
  return kind === FingerprintType.MACCS ? 167 : nBits;
}

/** A bit vector: bit i is bit i % 8 of byte i / 8. */
export class Fingerprint {
  constructor(bytes, nBits = bytes.length * 8) {
    this.bytes = bytes;
    this.nBits = nBits;
  }

  get length() {
    return this.nBits;
  }

  bit(i) {
    if (!Number.isInteger(i) || i < 0 || i >= this.nBits) throw new RangeError(`bit ${i} out of range`);
    return ((this.bytes[i >> 3] >> (i & 7)) & 1) === 1;
  }

  popcount() {
    let n = 0;
    for (const b of this.bytes) {
      let x = b;
      while (x) {
        n += x & 1;
        x >>= 1;
      }
    }
    return n;
  }

  onBits() {
    const out = [];
    for (let i = 0; i < this.nBits; i++) if (this.bit(i)) out.push(i);
    return out;
  }

  /** Lower-case hexadecimal, two digits per byte (RDKit's FPS order). */
  hex() {
    let text = "";
    for (const b of this.bytes) text += b.toString(16).padStart(2, "0");
    return text;
  }

  static fromHex(text, nBits) {
    if (text.length % 2 !== 0 || /[^0-9a-f]/i.test(text)) throw new ZchemError("invalid fingerprint hex");
    const bytes = new Uint8Array(text.length / 2);
    for (let i = 0; i < bytes.length; i++) bytes[i] = parseInt(text.slice(2 * i, 2 * i + 2), 16);
    return new Fingerprint(bytes, nBits);
  }

  #checked(other) {
    if (this.bytes.length !== other.bytes.length) throw new ZchemError("fingerprints differ in length");
    return other.bytes;
  }

  #pair(other, fn) {
    const b = this.#checked(other);
    return withBytes(this.bytes, (pa, len) => withBytes(b, (pb) => fn(pa, pb, len)));
  }

  tanimoto(other) {
    return this.#pair(other, (a, b, len) => api().zchem_tanimoto(a, b, len));
  }

  dice(other) {
    return this.#pair(other, (a, b, len) => api().zchem_dice(a, b, len));
  }

  isSubsetOf(other) {
    return this.#pair(other, (a, b, len) => api().zchem_bits_subset(a, b, len)) === 1;
  }
}

/** A substructure pattern: SMARTS, or a molecule used as one. */
export class Query {
  #handle;

  constructor(handle) {
    if (!handle) throw new ZchemError(lastError());
    this.#handle = handle;
    queryRegistry.register(this, handle, this);
  }

  static fromSmarts(smarts) {
    return new Query(withBytes(smarts, (p, n) => api().zchem_query_from_smarts(p, n)));
  }

  static fromMol(mol) {
    return new Query(api().zchem_query_from_mol(mol._h()));
  }

  /** True when `smarts` parses; use `validateSmarts` for the message. */
  static isValidSmarts(smarts) {
    return Query.validateSmarts(smarts) === null;
  }

  /** `null` for a valid pattern, otherwise the error message. */
  static validateSmarts(smarts) {
    const status = withBytes(smarts, (p, n) => api().zchem_smarts_validate(p, n));
    return status < 0 ? lastError() : null;
  }

  _h() {
    if (!this.#handle) throw new ZchemError("query has been freed");
    return this.#handle;
  }

  get numAtoms() {
    return api().zchem_query_num_atoms(this._h());
  }

  /** Bits a molecule must have to match (pattern fingerprint), full build only. */
  screen(nBits = 2048) {
    return new Fingerprint(resultBytes(api().zchem_query_screen(this._h(), nBits)), nBits);
  }

  get isFreed() {
    return this.#handle === 0;
  }

  free() {
    if (!this.#handle) return;
    queryRegistry.unregister(this);
    api().zchem_query_free(this.#handle);
    this.#handle = 0;
  }

  [Symbol.dispose]() {
    this.free();
  }
}

function asQuery(query) {
  if (query instanceof Query) return { query, owned: false };
  if (typeof query === "string") return { query: Query.fromSmarts(query), owned: true };
  if (query instanceof Mol) return { query: Query.fromMol(query), owned: true };
  throw new TypeError("expected a Query, a Mol or a SMARTS string");
}

function withQuery(query, fn) {
  const { query: q, owned } = asQuery(query);
  try {
    return fn(q);
  } finally {
    if (owned) q.free();
  }
}

/** A molecule. Call `free()` when done (or `using mol = ...`); the garbage collector is only a safety net. */
export class Mol {
  #handle;

  /** @param {number} handle a handle from the wasm module (use the `from*` methods). */
  constructor(handle) {
    if (!handle) throw new ZchemError(lastError());
    this.#handle = handle;
    molRegistry.register(this, handle, this);
  }

  /** Reads SMILES, or CXSMILES with an extension block. `rdkitDialect`: lone-pair centres as RDKit writes them. */
  static fromSmiles(smiles, { rdkitDialect = false, sanitize = true } = {}) {
    const flags = (rdkitDialect ? 1 : 0) | (sanitize ? 0 : 2);
    return new Mol(withBytes(smiles, (p, n) => api().zchem_mol_from_smiles(p, n, flags)));
  }

  static fromMolblock(block, { sanitize = true } = {}) {
    return new Mol(withBytes(block, (p, n) => api().zchem_mol_from_molblock(p, n, sanitize ? 0 : 2)));
  }

  static fromBytes(bytes) {
    return new Mol(withBytes(bytes, (p, n) => api().zchem_mol_from_bytes(p, n)));
  }

  _h() {
    if (!this.#handle) throw new ZchemError("molecule has been freed");
    return this.#handle;
  }

  get isFreed() {
    return this.#handle === 0;
  }

  /** Releases the molecule now. Safe to call twice. */
  free() {
    if (!this.#handle) return;
    molRegistry.unregister(this);
    api().zchem_mol_free(this.#handle);
    this.#handle = 0;
  }

  [Symbol.dispose]() {
    this.free();
  }

  copy() {
    return new Mol(api().zchem_mol_clone(this._h()));
  }

  /** SMILES. `cx` adds a CXSMILES block with the stereo groups, `coords` one with radicals and coordinates too. */
  toSmiles({ canonical = true, isomeric = true, cx = false, coords = false } = {}) {
    const flags = (canonical ? 0 : 1) | (isomeric ? 0 : 2) | (cx ? 4 : 0) | (coords ? 8 : 0);
    return resultText(api().zchem_mol_to_smiles(this._h(), flags));
  }

  toMolblock({ v3000 = false, generateCoords = true } = {}) {
    return resultText(api().zchem_mol_to_molblock(this._h(), (v3000 ? 1 : 0) | (generateCoords ? 0 : 2)));
  }

  /**
   * An SVG drawing. `highlight` is a SMARTS pattern (every atom of every match)
   * or an array of atom indices. Other options: `width`, `height`, `legend`,
   * `bondLength`, `padding`, `highlightColor`, `background`, `color`,
   * `elementColors`, `atomIndices`, `bondIndices`, `stereoLabels`, `methyl`,
   * `atomMapNumbers`, `wavy`.
   */
  toSvg(options = {}) {
    const o = {
      width: options.width,
      height: options.height,
      bond_length: options.bondLength,
      padding: options.padding,
      legend: options.legend,
      highlight_color: options.highlightColor,
      background: options.background,
      color: options.color,
      no_element_colors: options.elementColors === false,
      atom_indices: options.atomIndices,
      bond_indices: options.bondIndices,
      stereo_labels: options.stereoLabels,
      methyl: options.methyl,
      no_maps: options.atomMapNumbers === false,
      wavy: options.wavy,
    };
    if (typeof options.highlight === "string") o.highlight = options.highlight;
    else if (options.highlight) o.highlight_atoms = Array.from(options.highlight);
    return withBytes(blob(o), (p, n) => resultText(api().zchem_mol_to_svg(this._h(), p, n)));
  }

  toBytes() {
    return resultBytes(api().zchem_mol_to_bytes(this._h()));
  }

  get numAtoms() {
    return api().zchem_mol_num_atoms(this._h());
  }

  get numBonds() {
    return api().zchem_mol_num_bonds(this._h());
  }

  /** The atom at `index`: `{index, atomicNum, formalCharge, isotope, hydrogens, radicalElectrons, isAromatic, degree, atomMap}`. */
  atom(index) {
    const list = this.atoms();
    if (!Number.isInteger(index) || index < 0 || index >= list.length) throw new ZchemError(`atom index ${index} out of range`);
    return list[index];
  }

  atoms() {
    return resultJson(api().zchem_mol_atoms(this._h())).map((a, index) => ({
      index,
      atomicNum: a.atomic_num,
      formalCharge: a.formal_charge,
      isotope: a.isotope,
      hydrogens: a.hydrogens,
      radicalElectrons: a.radical_electrons,
      isAromatic: a.is_aromatic,
      degree: a.degree,
      atomMap: a.atom_map,
    }));
  }

  /** The bond at `index`: `{index, begin, end, order, isAromatic}` (order as in `BondOrder`). */
  bond(index) {
    const list = this.bonds();
    if (!Number.isInteger(index) || index < 0 || index >= list.length) throw new ZchemError(`bond index ${index} out of range`);
    return list[index];
  }

  bonds() {
    return resultJson(api().zchem_mol_bonds(this._h())).map((b, index) => ({
      index,
      begin: b.begin,
      end: b.end,
      order: b.order,
      isAromatic: b.is_aromatic,
    }));
  }

  /** `{coords: [[x, y, z], ...], is3d}` or `null` when the molecule has none. */
  coords() {
    const c = resultJson(api().zchem_mol_coords(this._h()));
    return c === null ? null : { coords: c.coords, is3d: c.dim === 3 };
  }

  compute2dCoords() {
    check(api().zchem_mol_compute_2d_coords(this._h()));
  }

  /** CIP labels: `{atoms: {index: "R"|"S"|"r"|"s"}, bonds: {index: "E"|"Z"|"e"|"z"}}`. */
  cipLabels() {
    const labels = resultJson(api().zchem_mol_cip_labels(this._h()));
    const toMap = (o) => new Map(Object.entries(o).map(([k, v]) => [Number(k), v]));
    return { atoms: toMap(labels.atoms), bonds: toMap(labels.bonds) };
  }

  addHs() {
    check(api().zchem_mol_add_hs(this._h()));
  }

  // -- standardization (full build) -----------------------------------------

  #standardize(which) {
    return new Mol(api().zchem_mol_standardize(this._h(), which));
  }

  #handles(count) {
    check(count);
    const w = api();
    const raw = bytesOf(w.zchem_result_ptr(), 4 * count).slice();
    const view = new DataView(raw.buffer);
    const mols = [];
    for (let i = 0; i < count; i++) mols.push(new Mol(view.getUint32(4 * i, true)));
    return mols;
  }

  fragments() {
    return this.#handles(api().zchem_mol_fragments(this._h()));
  }

  largestFragment() {
    return this.#standardize(OP.largestFragment);
  }

  uncharge({ force = false } = {}) {
    return this.#standardize(force ? OP.unchargeForce : OP.uncharge);
  }

  normalize() {
    return this.#standardize(OP.normalize);
  }

  chargeParent() {
    return this.parent("charge");
  }

  cleanup() {
    return this.#standardize(OP.cleanup);
  }

  disconnectMetals() {
    return this.#standardize(OP.disconnectMetals);
  }

  reionize() {
    return this.#standardize(OP.reionize);
  }

  removeFragments() {
    return this.#standardize(OP.removeFragments);
  }

  /** The tautomer RDKit's `TautomerEnumerator.Canonicalize` scores highest. */
  canonicalTautomer() {
    return this.#standardize(OP.canonicalTautomer);
  }

  /** One of RDKit's parents: fragment, charge, isotope, stereo, tautomer or super. */
  parent(kind, { skipStandardize = false } = {}) {
    const i = PARENTS.indexOf(kind);
    if (i < 0) throw new RangeError(`unknown parent '${kind}'; one of ${PARENTS.join(", ")}`);
    return this.#standardize(OP.parentBase + i + (skipStandardize ? SKIP_CLEANUP : 0));
  }

  /** The tautomers RDKit enumerates; the array's `truncated` is true when a limit cut it short. */
  tautomers() {
    const mols = this.#handles(api().zchem_mol_tautomers(this._h()));
    mols.truncated = api().zchem_last_flag() !== 0;
    return mols;
  }

  murckoScaffold({ generic = false } = {}) {
    return this.#standardize(generic ? OP.genericScaffold : OP.murckoScaffold);
  }

  removeStereo() {
    check(api().zchem_mol_remove_stereo(this._h()));
  }

  removeIsotopes() {
    check(api().zchem_mol_remove_isotopes(this._h()));
  }

  // -- 3D (full build) ------------------------------------------------------

  /**
   * A 3D conformer as a new molecule with explicit hydrogens (CPU-heavy).
   * `energy` of the result is the UFF energy, or NaN without optimization.
   */
  embed({ seed = 42, conformers = 1, optimize = true } = {}) {
    const o = blob({ seed: String(seed), conformers, no_optimize: !optimize });
    const handle = withBytes(o, (p, n) => api().zchem_mol_embed(this._h(), p, n));
    const mol = new Mol(handle);
    mol.energy = api().zchem_last_energy();
    return mol;
  }

  uffEnergy() {
    check(api().zchem_mol_uff_energy(this._h()));
    return api().zchem_last_energy();
  }

  /** `{converged, energy}`; the coordinates change in place. */
  uffOptimize({ maxIterations = 200 } = {}) {
    const status = check(api().zchem_mol_uff_optimize(this._h(), maxIterations));
    return { converged: status === 0, energy: api().zchem_last_energy() };
  }

  // -- descriptors -----------------------------------------------------------

  /** The basic descriptors by lower-case name (as `zchem desc` columns), plus `formula`. */
  descriptors() {
    return resultJson(api().zchem_mol_descriptors(this._h()));
  }

  /** One of the basic descriptors, e.g. `mol_weight`, `crippen_logp`, `tpsa`, `qed`. */
  descriptor(name) {
    const all = this.descriptors();
    const key = descriptorKey(String(name).toLowerCase());
    if (!(key in all)) throw new ZchemError(`unknown descriptor ${name}`);
    return all[key];
  }

  /** RDKit's 217 descriptors under RDKit's names (`null` where RDKit has none); full build. */
  descriptorsRdkit() {
    return resultJson(api().zchem_mol_descriptors_rdkit(this._h()));
  }

  /** mordred's 2D descriptors by name (`null` for missing ones); needs a build with mordred. */
  mordred() {
    const names = mordredNames();
    const values = resultJson(api().zchem_mol_mordred(this._h()));
    const out = {};
    names.forEach((name, i) => {
      out[name] = values[i];
    });
    return out;
  }

  get formula() {
    return resultText(api().zchem_mol_formula(this._h()));
  }

  // -- substructure -----------------------------------------------------------

  /** `query` is a `Query`, a `Mol` or a SMARTS string. */
  hasSubstructMatch(query, { useChirality = false } = {}) {
    return withQuery(query, (q) => check(api().zchem_has_substruct_match(this._h(), q._h(), useChirality ? 1 : 0)) === 1);
  }

  /** Matches as arrays of atom indices of this molecule, one entry per pattern atom. */
  substructMatches(query, { useChirality = false, uniquify = true, maxMatches = 1000 } = {}) {
    const flags = (useChirality ? 1 : 0) | (uniquify ? 0 : 2);
    return withQuery(query, (q) => resultJson(api().zchem_substruct_matches(this._h(), q._h(), flags, maxMatches)));
  }

  // -- fingerprints (full build) ------------------------------------------------

  /**
   * `radius` applies to Morgan and feature Morgan, `maxPath` to the RDKit
   * fingerprint; MACCS keys are 167 bits. `chirality` hashes stereo in as
   * RDKit's includeChirality does.
   */
  fingerprint(kind = FingerprintType.MORGAN, { radius = 2, maxPath = 7, nBits = 2048, chirality = false } = {}) {
    const param =
      kind === FingerprintType.MORGAN || kind === FingerprintType.FEATURE_MORGAN ? radius : kind === FingerprintType.RDKIT ? maxPath : 0;
    const bytes = resultBytes(api().zchem_mol_fingerprint(this._h(), kind | (chirality ? 0x100 : 0), param, nBits));
    return new Fingerprint(bytes, fingerprintBits(kind, nBits));
  }
}

let mordredNameCache = null;

/** The names of mordred's 2D descriptors; needs a build with mordred. */
export function mordredNames() {
  if (!mordredNameCache) mordredNameCache = resultJson(api().zchem_mordred_names());
  return mordredNameCache;
}
