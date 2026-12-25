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
export const FEATURE_INCHI = 4;

/** What lenient reading can accept, in the order of the library's warning bits. */
export const READ_WARNINGS = Object.freeze(["over_valence", "not_kekulized", "aromatic_outside_ring"]);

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

/** RDKit's FilterCatalog sets, or-ed together for `Mol.filterMatches`. */
export const FilterSet = Object.freeze({
  PAINS_A: 1 << 0,
  PAINS_B: 1 << 1,
  PAINS_C: 1 << 2,
  BRENK: 1 << 3,
  NIH: 1 << 4,
  ZINC: 1 << 5,
  CHEMBL_GLAXO: 1 << 6,
  CHEMBL_DUNDEE: 1 << 7,
  CHEMBL_BMS: 1 << 8,
  CHEMBL_SURECHEMBL: 1 << 9,
  CHEMBL_MLSMR: 1 << 10,
  CHEMBL_INPHARMATICA: 1 << 11,
  CHEMBL_LINT: 1 << 12,
  PAINS: 0x7,
  CHEMBL: 0x1fc0,
  ALL: 0x1fff,
});

/** RDKit's `rdMolHash.HashFunction`, for `Mol.molHash`. */
export const MolHash = Object.freeze({
  ANONYMOUS_GRAPH: 0,
  ELEMENT_GRAPH: 1,
  CANONICAL_SMILES: 2,
  MURCKO_SCAFFOLD: 3,
  EXTENDED_MURCKO: 4,
  MOL_FORMULA: 5,
  ATOM_BOND_COUNTS: 6,
  DEGREE_VECTOR: 7,
  MESOMER: 8,
  HET_ATOM_TAUTOMER: 9,
  HET_ATOM_PROTOMER: 10,
  REDOX_PAIR: 11,
  REGIOISOMER: 12,
  NET_CHARGE: 13,
  SMALL_WORLD_INDEX_BR: 14,
  SMALL_WORLD_INDEX_BRL: 15,
  ARTHOR_SUBSTRUCTURE_ORDER: 16,
  HET_ATOM_TAUTOMER_V2: 17,
  HET_ATOM_PROTOMER_V2: 18,
});

/** The layers that go into RDKit's registration hash (`Mol.registrationHash`). */
/** RDKit's descriptor vectors, for `Mol.descriptorVector`. */
export const DescriptorVector = Object.freeze({ AUTOCORR2D: 0, AUTOCORR3D: 1, RDF: 2, MORSE: 3, WHIM: 4, GETAWAY: 5 });

export const RegHashScheme = Object.freeze({ ALL_LAYERS: 0, STEREO_INSENSITIVE_LAYERS: 1, TAUTOMER_INSENSITIVE_LAYERS: 2 });

const FORMAT = { molfile: 0, mrv: 1, pdb: 2, xyz: 3, mol2: 4 };
const DOCUMENT = { cdxml: 0, mrv: 1 };
const MMFF_VARIANTS = { mmff94: 0, mmff94s: 1 };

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

/**
 * What a build with InChI imports: the IUPAC library is C and comes with a
 * C library made for WASI. zchem reads and writes no file, so every call
 * that would is refused; the clock and the random source are real. A build
 * without InChI imports nothing and ignores this.
 */
function wasiImports(memory) {
  const ENOSYS = 52;
  const EBADF = 8;
  const view = () => new DataView(memory().buffer);
  const calls = {
    fd_write(fd, iovs, count, written) {
      // Text for standard output or error goes nowhere.
      let total = 0;
      for (let i = 0; i < count; i++) total += view().getUint32(iovs + 8 * i + 4, true);
      view().setUint32(written, total, true);
      return 0;
    },
    fd_close: () => 0,
    fd_fdstat_get(fd, out) {
      if (fd > 2) return EBADF;
      new Uint8Array(memory().buffer, out, 24).fill(0);
      view().setUint8(out, 2); // a character device
      return 0;
    },
    // No directory is open for the module.
    fd_prestat_get: () => EBADF,
    clock_time_get(id, precision, out) {
      view().setBigUint64(out, BigInt(Date.now()) * 1000000n, true);
      return 0;
    },
    clock_res_get(id, out) {
      view().setBigUint64(out, 1000000n, true);
      return 0;
    },
    random_get(buffer, length) {
      const bytes = new Uint8Array(memory().buffer, buffer, length);
      for (let at = 0; at < length; at += 65536) globalThis.crypto.getRandomValues(bytes.subarray(at, Math.min(length, at + 65536)));
      return 0;
    },
    proc_exit(code) {
      throw new ZchemError(`zchem.wasm ended with status ${code}`);
    },
  };
  const refuse = () => ENOSYS;
  return { wasi_snapshot_preview1: new Proxy(calls, { get: (target, name) => target[name] ?? refuse, has: () => true }) };
}

async function instantiate(input) {
  let instance = null;
  const imports = wasiImports(() => instance.exports.memory);
  if (input.module) {
    instance = await WebAssembly.instantiate(input.module, imports);
  } else if (input.bytes) {
    instance = (await WebAssembly.instantiate(input.bytes, imports)).instance;
  } else {
    const response = input.response;
    const streamed = WebAssembly.instantiateStreaming && (response.headers.get("content-type") || "").startsWith("application/wasm");
    const made = streamed ? await WebAssembly.instantiateStreaming(response, imports) : await WebAssembly.instantiate(await response.arrayBuffer(), imports);
    instance = made.instance;
  }
  // A WASI build sets its C library up here; the plain build has no such export.
  if (instance.exports._initialize) instance.exports._initialize();
  return { instance };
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

/** Bit set of FEATURE_FULL, FEATURE_MORDRED and FEATURE_INCHI. */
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

function checkUint(name, value) {
  if (typeof value !== "number" || !Number.isInteger(value) || value < 0 || value > 0xffffffff) {
    throw new ZchemError(`invalid value for option ${name}: ${value}`);
  }
  return value;
}

function checkFinite(name, value) {
  if (typeof value !== "number" || !Number.isFinite(value)) {
    throw new ZchemError(`invalid value for option ${name}: ${value}`);
  }
  return value;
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

/** Runs `fn(ptr, n)` on the handles of `mols` (u32 each) copied into wasm memory. */
function withHandles(mols, fn) {
  const w = api();
  const bytes = new Uint8Array(4 * mols.length);
  const view = new DataView(bytes.buffer);
  mols.forEach((mol, i) => view.setUint32(4 * i, mol._h(), true));
  const ptr = w.zchem_alloc(bytes.length);
  if (!ptr) throw new ZchemError("out of memory");
  try {
    bytesOf(ptr, bytes.length).set(bytes);
    return fn(ptr, mols.length);
  } finally {
    w.zchem_free(ptr, bytes.length);
  }
}

/** Options as the NUL-separated key/value blob of the wasm interface. */
function blob(options) {
  const parts = [];
  for (const [key, value] of Object.entries(options)) {
    if (value === undefined || value === null || value === false) continue;
    const text = value === true ? "1" : Array.isArray(value) ? value.join(",") : String(value);
    // A NUL would end the key or value early and shift the rest of the blob.
    if (key.includes("\0") || text.includes("\0")) throw new ZchemError(`option ${key} cannot contain a NUL`);
    parts.push(key, text);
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

function mmffVariant(name) {
  const value = MMFF_VARIANTS[String(name).toLowerCase()];
  if (value === undefined) throw new ZchemError(`unknown MMFF variant '${name}'; one of ${Object.keys(MMFF_VARIANTS).join(", ")}`);
  return value;
}

function rmsOrThrow(value) {
  if (Number.isNaN(value)) throw new ZchemError(lastError());
  return value;
}

/** Molecules made of the handles the last call stored in the result buffer. */
function molsFromResult(count) {
  check(count);
  const raw = bytesOf(api().zchem_result_ptr(), 4 * count).slice();
  const view = new DataView(raw.buffer);
  const mols = [];
  for (let i = 0; i < count; i++) mols.push(new Mol(view.getUint32(4 * i, true)));
  return mols;
}

function descriptorKey(name) {
  return DESCRIPTOR_ALIASES[name] || name;
}

function fingerprintBits(kind, nBits) {
  return kind === FingerprintType.MACCS ? 167 : nBits;
}

/**
 * A bit vector of `nBits` bits: bit i is bit i % 8 of byte i / 8. `bytes`
 * holds ceil(nBits / 8) of them; the bits that fill the last byte (a 7-bit
 * fingerprint, the 167 MACCS keys) are padding, not part of the fingerprint,
 * and a set one is refused. Two fingerprints are comparable only when they
 * have the same number of bits, whatever their length in bytes.
 */
export class Fingerprint {
  constructor(bytes, nBits = bytes.length * 8) {
    if (!Number.isInteger(nBits) || nBits < 0) throw new ZchemError(`invalid number of fingerprint bits: ${nBits}`);
    if (Math.ceil(nBits / 8) !== bytes.length) throw new ZchemError(`${nBits} bits take ${Math.ceil(nBits / 8)} bytes, not ${bytes.length}`);
    if (nBits % 8 !== 0 && bytes[bytes.length - 1] >> nBits % 8 !== 0) throw new ZchemError(`bits past the ${nBits} of the fingerprint are set`);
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

  /** Lower-case hexadecimal, two digits per byte (RDKit's FPS order). The number of bits is not part of it. */
  hex() {
    let text = "";
    for (const b of this.bytes) text += b.toString(16).padStart(2, "0");
    return text;
  }

  /** The fingerprint `hex()` wrote; `nBits` is its number of bits, eight per byte when left out. */
  static fromHex(text, nBits) {
    if (text.length % 2 !== 0 || /[^0-9a-f]/i.test(text)) throw new ZchemError("invalid fingerprint hex");
    const bytes = new Uint8Array(text.length / 2);
    for (let i = 0; i < bytes.length; i++) bytes[i] = parseInt(text.slice(2 * i, 2 * i + 2), 16);
    return new Fingerprint(bytes, nBits);
  }

  #checked(other) {
    if (this.nBits !== other.nBits) throw new ZchemError(`fingerprints have different sizes (${this.nBits} and ${other.nBits} bits)`);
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
    checkUint("nBits", nBits);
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

  /**
   * Reads SMILES, or CXSMILES with an extension block. `rdkitDialect`: lone-pair centres as RDKit writes them.
   * `lenient`: what the valence and aromaticity checks reject is kept as written and marked (`warnings`);
   * syntax errors still throw.
   */
  static fromSmiles(smiles, { rdkitDialect = false, sanitize = true, lenient = false } = {}) {
    const flags = (rdkitDialect ? 1 : 0) | (sanitize ? 0 : 2) | (lenient ? 4 : 0);
    return new Mol(withBytes(smiles, (p, n) => api().zchem_mol_from_smiles(p, n, flags)));
  }

  static fromMolblock(block, { sanitize = true, lenient = false } = {}) {
    const flags = (sanitize ? 0 : 2) | (lenient ? 4 : 0);
    return new Mol(withBytes(block, (p, n) => api().zchem_mol_from_molblock(p, n, flags)));
  }

  /** A wwPDB Chemical Component Dictionary component from the text of one data block; `lenient` as for `fromSmiles`. */
  static fromCcd(text, { lenient = false } = {}) {
    return new Mol(withBytes(text, (p, n) => api().zchem_mol_from_ccd(p, n, lenient ? 4 : 0)));
  }

  /** What lenient reading accepted anywhere in the molecule: names of `READ_WARNINGS`, `[]` for nothing. */
  get warnings() {
    const all = new Set(this.atoms().flatMap((a) => a.warnings));
    return READ_WARNINGS.filter((w) => all.has(w));
  }

  /** Reads what `toBytes` wrote (a pickle of the molecule). Not for untrusted input. */
  static fromBytes(bytes) {
    return new Mol(withBytes(bytes, (p, n) => api().zchem_mol_from_bytes(p, n)));
  }

  /** The first molecule of a Marvin document (full build). */
  static fromMrv(text) {
    return Mol.#fromText(text, FORMAT.mrv);
  }

  /** The atoms of a PDB file up to the first END or ENDMDL; bonds from CONECT records or distances (full build). */
  static fromPdb(text) {
    return Mol.#fromText(text, FORMAT.pdb);
  }

  /** The first frame of an XYZ file; bonds, orders and stereo from the geometry, net charge 0 (full build). */
  static fromXyz(text) {
    return Mol.#fromText(text, FORMAT.xyz);
  }

  /** The first record of a Tripos Mol2 file (full build). */
  static fromMol2(text) {
    return Mol.#fromText(text, FORMAT.mol2);
  }

  static #fromText(text, format) {
    return new Mol(withBytes(text, (p, n) => api().zchem_mol_from_text(p, n, format)));
  }

  /** The molecule an InChI string describes, as RDKit's MolFromInchi (a build with InChI). */
  static fromInchi(inchi) {
    return new Mol(withBytes(inchi, (p, n) => api().zchem_mol_from_inchi(p, n)));
  }

  /** The molecule a SELFIES string describes (full build). */
  static fromSelfies(text) {
    return new Mol(withBytes(text, (p, n) => api().zchem_mol_from_selfies(p, n)));
  }

  /** The molecule a DeepSMILES string describes (full build). */
  static fromDeepsmiles(text, { rings = true, branches = true } = {}) {
    return Mol.fromSmiles(deepsmilesToSmiles(text, { rings, branches }));
  }

  #toText(format) {
    return resultText(api().zchem_mol_to_text(this._h(), format));
  }

  /** A Marvin document; a molecule without coordinates is drawn in 2D (full build). */
  toMrv() {
    return this.#toText(FORMAT.mrv);
  }

  /** A PDB file; needs coordinates and hydrogens as atoms (see `embed`) (full build). */
  toPdb() {
    return this.#toText(FORMAT.pdb);
  }

  /** An XYZ frame; needs coordinates and hydrogens as atoms (see `embed`) (full build). */
  toXyz() {
    return this.#toText(FORMAT.xyz);
  }

  /** A Tripos Mol2 record (full build). */
  toMol2() {
    return this.#toText(FORMAT.mol2);
  }

  /** True when both molecules have the same canonical CXSMILES (enhanced stereo groups included). */
  equals(other) {
    if (!(other instanceof Mol)) return false;
    return check(api().zchem_mol_equals(this._h(), other._h())) === 1;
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
      warnings: READ_WARNINGS.filter((_, bit) => (a.warnings >> bit) & 1),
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

  // -- fragmentation and filters (full build) -----------------------------------

  /**
   * BRICS fragments (RDKit's BRICSDecompose): sorted canonical SMILES with
   * labelled dummy atoms such as `[4*]`. `allNodes` also returns every
   * intermediate fragment, `singlePass` cuts one bond at a time.
   */
  brics({ allNodes = false, singlePass = false, minFragmentSize = 1 } = {}) {
    const o = blob({ all_nodes: allNodes, single_pass: singlePass, min_fragment_size: minFragmentSize });
    return withBytes(o, (p, n) => resultJson(api().zchem_mol_brics(this._h(), p, n)));
  }

  /** RECAP fragments (RDKit's RecapDecompose): the leaves, or with `allChildren` every fragment; sorted SMILES. */
  recap({ allChildren = false, minFragmentSize = 0 } = {}) {
    const o = blob({ all_children: allChildren, min_fragment_size: minFragmentSize });
    return withBytes(o, (p, n) => resultJson(api().zchem_mol_recap(this._h(), p, n)));
  }

  /** Entries of RDKit's built-in filter catalogs that match, as `[setName, entryName]` pairs. */
  filterMatches(sets = FilterSet.PAINS) {
    return resultJson(api().zchem_mol_filter_matches(this._h(), sets));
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

  /**
   * `{converged, energy}`; the coordinates change in place. `converged` is
   * false when `maxIterations` were not enough (calling again goes on);
   * throws when the minimization fails (no descent direction, a NaN energy).
   */
  uffOptimize({ maxIterations = 200 } = {}) {
    checkUint("maxIterations", maxIterations);
    const status = check(api().zchem_mol_uff_optimize(this._h(), maxIterations));
    return { converged: status === 0, energy: api().zchem_last_energy() };
  }

  /** MMFF energy in kcal/mol (`variant` "mmff94" or "mmff94s") of a molecule with explicit hydrogens and 3D coordinates. */
  mmffEnergy({ variant = "mmff94" } = {}) {
    check(api().zchem_mol_mmff_energy(this._h(), mmffVariant(variant)));
    return api().zchem_last_energy();
  }

  /** As `uffOptimize` with MMFF. */
  mmffOptimize({ variant = "mmff94", maxIterations = 200 } = {}) {
    checkUint("maxIterations", maxIterations);
    const status = check(api().zchem_mol_mmff_optimize(this._h(), mmffVariant(variant), maxIterations));
    return { converged: status === 0, energy: api().zchem_last_energy() };
  }

  /**
   * The smallest RMSD between this molecule's coordinates and the reference's
   * over every mapping of its atoms (RDKit's GetBestRMS); this molecule is a
   * substructure of the reference and stays where it is.
   */
  bestRms(reference, { heavyAtomsOnly = false } = {}) {
    return rmsOrThrow(api().zchem_mol_best_rms(this._h(), reference._h(), heavyAtomsOnly ? 1 : 0));
  }

  /** Moves this molecule onto the reference as `bestRms` maps it; returns the RMSD. */
  alignTo(reference, { heavyAtomsOnly = false } = {}) {
    return rmsOrThrow(api().zchem_mol_align(this._h(), reference._h(), heavyAtomsOnly ? 1 : 0));
  }

  /** Several conformers, lowest UFF energy first, each with `energy` set (NaN when not optimized). */
  embedMultiple(conformers = 10, { seed = 42, pruneRms = 0, optimize = true } = {}) {
    const o = blob({ seed: String(seed), conformers, prune_rms: pruneRms, no_optimize: !optimize });
    const mols = withBytes(o, (p, n) => molsFromResult(api().zchem_mol_embed_multiple(this._h(), p, n)));
    for (const mol of mols) {
      mol.energy = api().zchem_mol_uff_energy(mol._h()) === 0 && optimize ? api().zchem_last_energy() : NaN;
    }
    return mols;
  }

  /** The chemical features by RDKit's BaseFeatures.fdef: `{ family, type, atoms, position }`. */
  features({ family = "" } = {}) {
    return withBytes(family, (p, n) => resultJson(api().zchem_mol_features(this._h(), p, n)));
  }

  /** The ways a pharmacophore fits this molecule's features: per match, `[family, atoms]` for each pharmacophore feature. */
  pharmacophoreMatches(families, bounds = [], { check3d = true, limit = 0 } = {}) {
    checkUint("limit", limit);
    const flat = new Uint8Array(Float64Array.from(bounds.flatMap(([i, j, low, high]) => [i, j, low, high])).buffer);
    const run = (bp) =>
      withBytes(Array.from(families).join(","), (fp, fn) =>
        resultJson(api().zchem_mol_pharmacophore_matches(this._h(), fp, fn, bp, bounds.length, check3d ? 0 : 1, limit)),
      );
    return flat.length ? withBytes(flat, run) : run(0);
  }

  /** How well this molecule's features, as placed, lie on those of `reference` (RDKit's FeatMaps, default parameters). */
  featmapScore(reference, { mode = "all" } = {}) {
    const modes = { all: 0, closest: 1, best: 2 };
    if (!(mode in modes)) throw new ZchemError(`unknown mode '${mode}': all, closest or best`);
    return rmsOrThrow(api().zchem_featmap_score(reference._h(), this._h(), modes[mode]));
  }

  /** RASCAL's maximum common edge substructure with `other` (RDKit's rdRascalMCES.FindMCES, the best result). */
  rascalMces(other, options = {}) {
    const o = blob({
      similarity_threshold: options.similarityThreshold,
      ring_matches_ring_only: options.ringMatchesRingOnly,
      complete_smallest_rings: options.completeSmallestRings,
      exact_connections_match: options.exactConnectionsMatch,
      single_largest_frag: options.singleLargestFrag,
      ignore_bond_orders: options.ignoreBondOrders,
      partial_aromatic_rings: options.completeAromaticRings === false,
      match_atom_aromaticity: options.ignoreAtomAromaticity === false,
      canonical_order: options.canonicalOrder,
      max_steps: options.maxSteps === undefined ? undefined : String(options.maxSteps),
    });
    const raw = withBytes(o, (p, n) => resultJson(api().zchem_rascal_mces(this._h(), other._h(), p, n)));
    return { smarts: raw.smarts, similarity: raw.similarity, numBonds: raw.num_bonds, numAtoms: raw.num_atoms, timedOut: raw.timed_out };
  }

  /** Fraggle similarity of this molecule to `query` and the part of the query that gave it (or null). */
  fraggleSimilarity(query, { tverskyThreshold = 0.8 } = {}) {
    checkFinite("tverskyThreshold", tverskyThreshold);
    return resultJson(api().zchem_fraggle_similarity(query._h(), this._h(), tverskyThreshold));
  }

  /** The scaffold tree: `{ smiles, numRings, rule }` from the Murcko scaffold down to one ring. */
  scaffoldTree({ rule7 = false } = {}) {
    return resultJson(api().zchem_mol_scaffold_tree(this._h(), rule7 ? 1 : 0)).map((l) => ({ smiles: l.smiles, numRings: l.num_rings, rule: l.rule }));
  }

  /** A copy with groups replaced by labelled dummy atoms (RDKit's CondenseMolAbbreviations). */
  abbreviate({ linkers = false, maxCoverage = 0.4 } = {}) {
    checkFinite("maxCoverage", maxCoverage);
    const copy = this.copy();
    try {
      check(api().zchem_mol_abbreviate(copy._h(), linkers ? 1 : 0, maxCoverage));
    } catch (error) {
      copy.free();
      throw error;
    }
    return copy;
  }

  /** RDKit's Descriptors3D of the coordinates, by name (PMI1, NPR1, RadiusOfGyration, ...). */
  descriptors3d({ useAtomicMasses = true } = {}) {
    return resultJson(api().zchem_mol_descriptors3d(this._h(), useAtomicMasses ? 0 : 1));
  }

  /** One of RDKit's descriptor vectors (`DescriptorVector.*`), with its default parameters. */
  descriptorVector(kind) {
    return resultJson(api().zchem_mol_descriptor_vector(this._h(), kind));
  }

  /** RDKit's Coulomb matrix, one row per atom. */
  coulombMatrix() {
    return resultJson(api().zchem_mol_coulomb_matrix(this._h()));
  }

  /** Shrake-Rupley accessible surface area: `{ total, polar, apolar, atoms }`. */
  sasa({ probeRadius = 1.4, points = 100 } = {}) {
    checkFinite("probeRadius", probeRadius);
    checkUint("points", points);
    return resultJson(api().zchem_mol_sasa(this._h(), probeRadius, points));
  }

  /** RDKit's DoubleCubicLatticeVolume: surface area, volumes, compactness, packing density. */
  dclv({ probeRadius = 1.4 } = {}) {
    checkFinite("probeRadius", probeRadius);
    return resultJson(api().zchem_mol_dclv(this._h(), probeRadius));
  }

  /** The 12 USR shape values (RDKit's GetUSR). */
  usr() {
    return resultJson(api().zchem_mol_usr(this._h(), 0));
  }

  /** The 60 USRCAT values (RDKit's GetUSRCAT). */
  usrcat() {
    return resultJson(api().zchem_mol_usr(this._h(), 1));
  }

  /** Shape Tanimoto distance to `other` as placed; `oriented` puts copies on their principal axes first. */
  shapeTanimotoDistance(other, { ignoreHs = true, oriented = false } = {}) {
    const flags = ignoreHs ? 0 : 1;
    return rmsOrThrow(api().zchem_shape_distance(this._h(), other._h(), oriented ? 3 : 0, oriented ? flags | 4 : flags, 0, 0));
  }

  /** Shape Tversky index: `alpha` weighs this molecule's part outside `other`, `beta` the reverse. */
  shapeTverskyIndex(other, alpha, beta, { ignoreHs = true } = {}) {
    checkFinite("alpha", alpha);
    checkFinite("beta", beta);
    return rmsOrThrow(api().zchem_shape_distance(this._h(), other._h(), 1, ignoreHs ? 0 : 1, alpha, beta));
  }

  /** The fraction of the smaller molecule outside the other (RDKit's ShapeProtrudeDist). */
  shapeProtrudeDistance(other, { ignoreHs = true, allowReordering = true } = {}) {
    return rmsOrThrow(api().zchem_shape_distance(this._h(), other._h(), 2, (ignoreHs ? 0 : 1) | (allowReordering ? 0 : 2), 0, 0));
  }

  /** Torsion fingerprint deviation to `other`, the same molecule with other coordinates. */
  tfd(other, { maxDev = "equal", useWeights = true, ignoreColinearBonds = true } = {}) {
    if (maxDev !== "equal" && maxDev !== "spec") throw new ZchemError(`unknown maxDev '${maxDev}': equal or spec`);
    const flags = (maxDev === "spec" ? 1 : 0) | (useWeights ? 0 : 2) | (ignoreColinearBonds ? 0 : 4);
    return rmsOrThrow(api().zchem_mol_tfd(this._h(), other._h(), flags));
  }

  /** Open3DAlign: moves this molecule onto `reference`; returns `{ score, rmsd }`. */
  o3aAlignTo(reference, { crippen = false, reflect = false, localOnly = false, move = true } = {}) {
    const flags = (crippen ? 1 : 0) | (reflect ? 2 : 0) | (localOnly ? 4 : 0) | (move ? 0 : 8);
    return resultJson(api().zchem_mol_o3a(this._h(), reference._h(), flags));
  }

  // -- name and data fields (full build) ----------------------------------------

  #meta() {
    return resultJson(api().zchem_mol_meta(this._h()));
  }

  /** The name of the molecule: the first line of an SD file record. Empty when it has none. */
  get name() {
    return this.#meta().name;
  }

  set name(value) {
    check(withBytes(String(value), (p, n) => api().zchem_mol_set_name(this._h(), p, n)));
  }

  /**
   * The data fields of an SD file record as an object, in order (a copy:
   * assign to change them, or use `setProp`). A field name repeated in a file
   * keeps its last value. `writeSdf` writes them. Assign an object or a `Map`.
   */
  get props() {
    return Object.fromEntries(this.#meta().props);
  }

  set props(values) {
    const entries = values instanceof Map ? Array.from(values) : Object.entries(values);
    const previous = this.#meta().props;
    api().zchem_mol_clear_props(this._h());
    try {
      for (const [key, value] of entries) this.setProp(key, value);
    } catch (err) {
      api().zchem_mol_clear_props(this._h());
      for (const [key, value] of previous) this.setProp(key, value);
      throw err;
    }
  }

  /** Sets the data field `key`, replacing its value or adding it after the others. A name and a field name cannot hold a line break, a field name not '>' either. */
  setProp(key, value) {
    check(withBytes(String(key), (kp, kn) => withBytes(String(value), (vp, vn) => api().zchem_mol_set_prop(this._h(), kp, kn, vp, vn))));
  }

  // -- hashes, enumerations and encodings (full build) ------------------------------

  /**
   * One of RDKit's molecular hashes (`MolHash.CANONICAL_SMILES`, ...) as the
   * string RDKit writes. `cxStereoGroups` appends the enhanced stereo groups
   * to the hashes that are SMILES.
   */
  molHash(fn = MolHash.CANONICAL_SMILES, { cxStereoGroups = false } = {}) {
    return resultText(api().zchem_mol_molhash(this._h(), fn, cxStereoGroups ? 1 : 0));
  }

  /**
   * RDKit's registration hash: 40 hexadecimal digits of the SHA1 of the layers
   * of `scheme` (`RegHashScheme`). `escape` is free text for the escape layer
   * (no line breaks); `tautomerV2` uses the second version of the tautomer hash.
   */
  registrationHash(scheme = RegHashScheme.ALL_LAYERS, { escape, tautomerV2 = false } = {}) {
    const o = blob({ escape: escape || undefined, tautomer_v2: tautomerV2 });
    return withBytes(o, (p, n) => resultText(api().zchem_mol_reghash(this._h(), scheme, p, n)));
  }

  /** The layers of the registration hash by name: `canonical_smiles`, `escape`, `formula`, `no_stereo_smiles`, `no_stereo_tautomer_hash`, `sgroup_data`, `tautomer_hash`. */
  registrationLayers({ escape, tautomerV2 = false } = {}) {
    const o = blob({ escape: escape || undefined, tautomer_v2: tautomerV2 });
    return withBytes(o, (p, n) => resultJson(api().zchem_mol_reghash_layers(this._h(), p, n)));
  }

  /**
   * The stereoisomers (RDKit's `EnumerateStereoisomers`), sorted by canonical
   * SMILES. With `onlyUnassigned` the marks the molecule has stay (except those
   * of OR and AND groups). `maxIsomers: null` sets no limit (more than 62 stereo
   * elements need one). The caller frees the molecules.
   */
  stereoisomers({ onlyUnassigned = true, unique = true, maxIsomers = 1024 } = {}) {
    const o = blob({ all_elements: !onlyUnassigned, not_unique: !unique, max_isomers: maxIsomers ?? 0 });
    return withBytes(o, (p, n) => molsFromResult(api().zchem_mol_stereoisomers(this._h(), p, n)));
  }

  /**
   * Two to the number of stereo elements: an upper bound on the number of
   * stereoisomers. From 64 elements on the count saturates at 2^64 - 1, which
   * a JavaScript number shows as 18446744073709552000.
   */
  stereoisomerCount({ onlyUnassigned = true } = {}) {
    const o = blob({ all_elements: !onlyUnassigned });
    return Number(withBytes(o, (p, n) => resultText(api().zchem_mol_stereoisomer_count(this._h(), p, n))));
  }

  /**
   * Protonation states between two pH values (Dimorphite-DL 2.1.0):
   * `{smiles, truncated, fallback}`. `precision` is the width of a pKa range in
   * standard deviations.
   */
  protonationStates(minPh = 6.4, maxPh = 8.4, { precision = 1.0, maxVariants = 128 } = {}) {
    const o = blob({ min_ph: minPh, max_ph: maxPh, precision, max_variants: maxVariants });
    return withBytes(o, (p, n) => resultJson(api().zchem_mol_protonation_states(this._h(), p, n)));
  }

  /** The resonance structures (RDKit's `ResonanceMolSupplier`), most important first. The caller frees the molecules. */
  resonanceStructures({ allowIncompleteOctets = false, allowChargeSeparation = false, unconstrainedCations = false, unconstrainedAnions = false, maxStructs = 1000, maxSteps } = {}) {
    const o = blob({
      allow_incomplete_octets: allowIncompleteOctets,
      allow_charge_separation: allowChargeSeparation,
      unconstrained_cations: unconstrainedCations,
      unconstrained_anions: unconstrainedAnions,
      max_structs: maxStructs,
      max_steps: maxSteps,
    });
    const mols = withBytes(o, (p, n) => molsFromResult(api().zchem_mol_resonance_structures(this._h(), p, n)));
    // The search stopped at `maxSteps`: structures may be missing.
    mols.truncated = api().zchem_last_flag() !== 0;
    return mols;
  }

  /**
   * Matched molecular pair fragmentations (RDKit's `rdMMPA.FragmentMol`) as
   * `[core, sideChains]` SMILES with attachment points `[*:n]`; the core is
   * `null` for a single cut. `pattern` is a SMARTS of two atoms and the bond
   * between them, to cut instead of RDKit's.
   */
  mmpa({ minCuts = 1, maxCuts = 3, maxCutBonds = 20, pattern } = {}) {
    const o = blob({ min_cuts: minCuts, max_cuts: maxCuts, max_cut_bonds: maxCutBonds, pattern });
    return withBytes(o, (p, n) => resultJson(api().zchem_mol_mmpa(this._h(), p, n)));
  }

  /** The InChI; `options` are the library's, separated by blanks ("-FixedH -RecMet"). A build with InChI. */
  toInchi(options = "") {
    return withBytes(options, (p, n) => resultText(api().zchem_mol_to_inchi(this._h(), 0, p, n)));
  }

  /** The InChIKey (27 characters); see `toInchi`. */
  toInchiKey(options = "") {
    return withBytes(options, (p, n) => resultText(api().zchem_mol_to_inchi(this._h(), 1, p, n)));
  }

  /** SELFIES (selfies 2.2.0) of the canonical Kekule SMILES. */
  toSelfies() {
    return resultText(api().zchem_mol_to_selfies(this._h()));
  }

  /** DeepSMILES of the canonical SMILES. */
  toDeepsmiles({ rings = true, branches = true } = {}) {
    return smilesToDeepsmiles(this.toSmiles(), { rings, branches });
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
    checkUint("maxMatches", maxMatches);
    const flags = (useChirality ? 1 : 0) | (uniquify ? 0 : 2);
    return withQuery(query, (q) => resultJson(api().zchem_substruct_matches(this._h(), q._h(), flags, maxMatches)));
  }

  // -- fingerprints (full build) ------------------------------------------------

  /**
   * `radius` applies to Morgan and feature Morgan, `maxPath` (1 to 16) to the
   * RDKit fingerprint; MACCS keys are 167 bits. `chirality` hashes stereo in as
   * RDKit's includeChirality does.
   */
  fingerprint(kind = FingerprintType.MORGAN, { radius = 2, maxPath = 7, nBits = 2048, chirality = false } = {}) {
    checkUint("radius", radius);
    checkUint("maxPath", maxPath);
    checkUint("nBits", nBits);
    const param =
      kind === FingerprintType.MORGAN || kind === FingerprintType.FEATURE_MORGAN ? radius : kind === FingerprintType.RDKIT ? maxPath : 0;
    const bytes = resultBytes(api().zchem_mol_fingerprint(this._h(), kind | (chirality ? 0x100 : 0), param, nBits));
    return new Fingerprint(bytes, fingerprintBits(kind, nBits));
  }
}

let mordredNameCache = null;

/** Whether this build has InChI (`zig build wasm -Dwasm-inchi -Dinchi=PATH`). */
export function inchiAvailable() {
  return (api().zchem_features() & FEATURE_INCHI) !== 0;
}

/** The version of the InChI library, "1.07.5". */
export function inchiVersion() {
  return resultText(api().zchem_inchi_library_version());
}

/** The InChIKey of an InChI string. */
export function inchiKey(inchi) {
  return withBytes(inchi, (p, n) => resultText(api().zchem_inchi_to_key(p, n)));
}

/** The names of mordred's 2D descriptors; needs a build with mordred. */
export function mordredNames() {
  if (!mordredNameCache) mordredNameCache = resultJson(api().zchem_mordred_names());
  return mordredNameCache;
}

/** A reaction written as reaction SMARTS (`reactants>>products` with atom maps); full build. */
export class Reaction {
  #handle;

  constructor(smarts) {
    const handle = withBytes(smarts, (p, n) => api().zchem_reaction_from_smarts(p, n));
    if (!handle) throw new ZchemError(lastError());
    this.#handle = handle;
    reactionRegistry.register(this, handle, this);
  }

  _h() {
    if (!this.#handle) throw new ZchemError("reaction has been freed");
    return this.#handle;
  }

  get numReactants() {
    return api().zchem_reaction_num_reactants(this._h());
  }

  get numProducts() {
    return api().zchem_reaction_num_products(this._h());
  }

  /**
   * Product sets, one per way the reaction applies to the reactants (given in
   * the order of the reactant templates): arrays of `numProducts` molecules.
   * Products are sanitized; a set with an invalid product is left out. The
   * caller frees the molecules.
   */
  run(reactants, { maxSets = 1000 } = {}) {
    checkUint("maxSets", maxSets);
    const list = Array.from(reactants);
    if (list.length !== this.numReactants) {
      throw new ZchemError(`the reaction takes ${this.numReactants} reactants, got ${list.length}`);
    }
    const sets = withHandles(list, (ptr) => check(api().zchem_reaction_run(this._h(), ptr, maxSets)));
    const width = this.numProducts;
    const mols = molsFromResult(sets * width);
    const out = [];
    for (let i = 0; i < sets; i++) out.push(mols.slice(i * width, (i + 1) * width));
    return out;
  }

  free() {
    if (!this.#handle) return;
    reactionRegistry.unregister(this);
    api().zchem_reaction_free(this.#handle);
    this.#handle = 0;
  }

  [Symbol.dispose]() {
    this.free();
  }
}

const reactionRegistry = new FinalizationRegistry((handle) => {
  if (wasm) wasm.zchem_reaction_free(handle);
});

const featurizerRegistry = new FinalizationRegistry((handle) => {
  if (wasm) wasm.zchem_featurizer_free(handle);
});

/**
 * Turns molecules into rows of numbers described by a spec string: blocks
 * separated by `;`, each `name` or `name:param,param`
 * (`"morgan:radius=2,size=1024;maccs;rdkit217"`), side by side (full build).
 */
export class Featurizer {
  #handle;

  constructor(spec) {
    const handle = withBytes(spec, (p, n) => api().zchem_featurizer_new(p, n));
    if (!handle) throw new ZchemError(lastError());
    this.#handle = handle;
    this.spec = spec;
    featurizerRegistry.register(this, handle, this);
  }

  _h() {
    if (!this.#handle) throw new ZchemError("featurizer has been freed");
    return this.#handle;
  }

  get numColumns() {
    return api().zchem_featurizer_columns(this._h());
  }

  /** The name of each column. */
  get columns() {
    return resultJson(api().zchem_featurizer_column_names(this._h()));
  }

  /** Whether every column is 0 or 1. */
  get allBits() {
    return api().zchem_featurizer_all_bits(this._h()) !== 0;
  }

  /** The row of one molecule; a descriptor that cannot be computed is NaN. */
  featurize(mol) {
    const bytes = resultBytes(api().zchem_featurizer_compute(this._h(), mol._h()));
    return new Float64Array(bytes.buffer, bytes.byteOffset, bytes.byteLength / 8);
  }

  /** The rows of the molecules, one after the other, in one array of `mols.length * numColumns` numbers. */
  matrix(mols) {
    const list = Array.from(mols);
    const width = this.numColumns;
    const out = new Float64Array(list.length * width);
    list.forEach((mol, i) => out.set(this.featurize(mol), i * width));
    return out;
  }

  free() {
    if (!this.#handle) return;
    featurizerRegistry.unregister(this);
    api().zchem_featurizer_free(this.#handle);
    this.#handle = 0;
  }

  [Symbol.dispose]() {
    this.free();
  }
}

const SPLIT_METHODS = { random: 0, scaffold: 1, scaffoldBalanced: 2, groups: 3, stratified: 4, time: 5 };

/**
 * Assigns each molecule to the training (0), validation (1) or test (2) set
 * by `fractions`, or with `folds` of 2 or more to a fold (full build).
 * `method`: "random", "scaffold", "scaffoldBalanced", "groups" (a label per
 * molecule in `groups`), "stratified" (classes in `groups`) or "time"
 * (ordered by `values`).
 */
export function split(mols, { method = "random", fractions = [0.8, 0.1, 0.1], seed = 0, folds = 0, groups, values, genericScaffold = false } = {}) {
  if (!(method in SPLIT_METHODS)) throw new ZchemError(`unknown method '${method}'`);
  const list = Array.from(mols);
  if (groups && groups.length !== list.length) throw new ZchemError("one group per molecule");
  if (values && values.length !== list.length) throw new ZchemError("one value per molecule");
  const o = blob({ fractions: Array.from(fractions), seed: String(seed), folds, generic_scaffold: genericScaffold });
  const g = groups ? new Uint8Array(Uint32Array.from(groups).buffer) : null;
  const v = values ? new Uint8Array(Float64Array.from(values).buffer) : null;
  const withOptional = (bytes, fn) => (bytes ? withBytes(bytes, fn) : fn(0));
  const sets = withHandles(list, (ptr, n) =>
    withOptional(g, (gp) => withOptional(v, (vp) => withBytes(o, (p, len) => resultBytes(api().zchem_split(ptr, n, SPLIT_METHODS[method], gp, vp, p, len))))),
  );
  return Array.from(sets);
}

const MCS_ATOMS = new Set(["elements", "any", "isotopes"]);
const MCS_BONDS = new Set(["order", "order_exact", "any"]);

/**
 * The maximum common substructure of two or more molecules (RDKit's FindMCS),
 * as `{smarts, numAtoms, numBonds, canceled}`; `smarts` is empty when nothing
 * is shared (full build). Options: `atoms` ("elements", "any", "isotopes"),
 * `bonds` ("order", "order_exact", "any"), `ringMatchesRingOnly`,
 * `completeRingsOnly`, `maximizeAtoms`, `threshold`, `maxSteps`.
 */
export function findMcs(mols, { atoms, bonds, ringMatchesRingOnly, completeRingsOnly, maximizeAtoms, threshold, maxSteps } = {}) {
  if (atoms !== undefined && !MCS_ATOMS.has(atoms)) throw new ZchemError(`unknown atom comparison '${atoms}'`);
  if (bonds !== undefined && !MCS_BONDS.has(bonds)) throw new ZchemError(`unknown bond comparison '${bonds}'`);
  const o = blob({
    atoms,
    bonds,
    ring_matches_ring_only: ringMatchesRingOnly,
    complete_rings_only: completeRingsOnly,
    maximize_atoms: maximizeAtoms,
    threshold,
    max_steps: maxSteps === undefined ? undefined : String(maxSteps),
  });
  const raw = withHandles(Array.from(mols), (ptr, n) => withBytes(o, (p, len) => resultJson(api().zchem_find_mcs(ptr, n, p, len))));
  return { smarts: raw.smarts, numAtoms: raw.num_atoms, numBonds: raw.num_bonds, canceled: raw.canceled };
}

/**
 * The records of an SD file as molecules, and the number of records skipped:
 * `{mols, skipped}`. A record that cannot be read throws (naming the record)
 * unless `skipBad` is set. Each molecule has the record's `name` and `props` (full build).
 */
export function readSdf(text, { skipBad = false, lenient = false } = {}) {
  const count = withBytes(text, (p, n) => api().zchem_mols_from_sdf(p, n, (skipBad ? 1 : 0) | (lenient ? 4 : 0)));
  const skipped = api().zchem_last_flag();
  return { mols: molsFromResult(count), skipped };
}

/** The molecules as SD file records, with their names and data fields; one without coordinates is drawn in 2D (full build). */
export function writeSdf(mols) {
  return withHandles(Array.from(mols), (ptr, n) => resultText(api().zchem_mols_to_sdf(ptr, n)));
}

function readDocument(text, format) {
  return withBytes(text, (p, n) => molsFromResult(api().zchem_mols_from_document(p, n, format)));
}

/** Every molecule of a ChemDraw CDXML document, with the name it has there (full build). The caller frees the molecules. */
export function readCdxml(text) {
  return readDocument(text, DOCUMENT.cdxml);
}

/** Every molecule of a Marvin document, with the name it has there (full build). The caller frees the molecules. */
export function readMrv(text) {
  return readDocument(text, DOCUMENT.mrv);
}

function deepsmilesFlags(rings, branches) {
  return (rings ? 0 : 1) | (branches ? 0 : 2);
}

/** DeepSMILES of a SMILES string (text level: it is not read as a molecule); full build. */
export function smilesToDeepsmiles(smiles, { rings = true, branches = true } = {}) {
  return withBytes(smiles, (p, n) => resultText(api().zchem_smiles_to_deepsmiles(p, n, deepsmilesFlags(rings, branches))));
}

/** The SMILES of a DeepSMILES string (text level); full build. */
export function deepsmilesToSmiles(deepsmiles, { rings = true, branches = true } = {}) {
  return withBytes(deepsmiles, (p, n) => resultText(api().zchem_deepsmiles_to_smiles(p, n, deepsmilesFlags(rings, branches))));
}

/**
 * R-group decomposition of `mols` around `core` (RDKit's `RGroupDecomposition`,
 * greedy): `{labels, rows, unmatched}` with `labels` like `["R1", "R2"]`,
 * `rows` of `{index, core, groups}` (`groups` maps a label to the SMILES of the
 * R group; labels without a group are absent) and `unmatched` the positions of
 * the molecules the core does not match. The core is SMILES, or SMARTS with
 * `coreIsSmarts`; its attachment points are dummy atoms, `[*:1]` (full build).
 */
export function rgroupDecompose(core, mols, { coreIsSmarts = false, onlyMatchAtRgroups = false, keepHydrogenRgroups = false } = {}) {
  const o = blob({ core_smarts: coreIsSmarts, only_match_at_rgroups: onlyMatchAtRgroups, keep_hydrogen_rgroups: keepHydrogenRgroups });
  return withBytes(core, (cp, cn) =>
    withHandles(Array.from(mols), (ptr, n) => withBytes(o, (p, len) => resultJson(api().zchem_rgroup_decompose(cp, cn, ptr, n, p, len)))),
  );
}

/** The fingerprints one after the other, and the size of each in bytes; all must have the same number of bits. */
function packFingerprints(fingerprints) {
  const list = Array.from(fingerprints);
  const size = list.length ? list[0].bytes.length : 0;
  const other = list.findIndex((f) => f.nBits !== list[0].nBits);
  if (other !== -1) throw new ZchemError(`fingerprints have different sizes (${list[0].nBits} bits, and ${list[other].nBits} at index ${other})`);
  const packed = new Uint8Array(size * list.length);
  list.forEach((f, i) => packed.set(f.bytes, i * size));
  return { packed, size, count: list.length };
}

/**
 * Indices of `count` diverse fingerprints (RDKit's MaxMinPicker, distance
 * 1 - Tanimoto): the first from a Mersenne Twister seeded with `seed`, each
 * next the one farthest from the picks so far (full build).
 */
/** The scaffold network of molecules (RDKit's CreateScaffoldNetwork; the options are ScaffoldNetworkParams). */
export function scaffoldNetwork(mols, options = {}) {
  const brics = options.brics === true;
  if (brics && options.keepOnlyFirstFragment === true) throw new ZchemError("the BRICS network keeps both fragments");
  const keepAll = options.keepOnlyFirstFragment === undefined ? brics : !options.keepOnlyFirstFragment;
  const flags =
    (options.includeGenericScaffolds === false ? 1 : 0) |
    (options.includeGenericBondScaffolds ? 2 : 0) |
    (options.includeScaffoldsWithoutAttachments === false ? 4 : 0) |
    (options.includeScaffoldsWithAttachments === false ? 8 : 0) |
    (keepAll ? 16 : 0) |
    (options.pruneBeforeFragmenting === false ? 32 : 0) |
    (options.flattenIsotopes === false ? 64 : 0) |
    (options.flattenChirality === false ? 128 : 0) |
    (options.flattenKeepLargest === false ? 256 : 0) |
    (brics ? 512 : 0);
  const raw = withHandles(Array.from(mols), (ptr, n) => resultJson(api().zchem_scaffold_network(ptr, n, flags)));
  return { nodes: raw.nodes, counts: raw.counts, molCounts: raw.mol_counts, edges: raw.edges };
}

/** Clusters molecules by the similarity of their RASCAL MCES (RDKit's RascalCluster, or with `butina` RascalButinaCluster). */
export function rascalCluster(mols, { similarityCutoff = 0.7, butina = false } = {}) {
  checkFinite("similarityCutoff", similarityCutoff);
  const list = Array.from(mols);
  if (list.length === 0) return [];
  return withHandles(list, (ptr, n) => resultJson(api().zchem_rascal_cluster(ptr, n, butina ? 1 : 0, similarityCutoff)));
}

/** The best RMSD between every two conformers of one molecule: the lower triangle, (1,0), (2,0), (2,1), ... */
export function conformerRmsdMatrix(conformers, { heavyAtomsOnly = true, symmetry = true } = {}) {
  const flags = (heavyAtomsOnly ? 0 : 1) | (symmetry ? 0 : 2);
  return withHandles(Array.from(conformers), (ptr, n) => resultJson(api().zchem_conformer_matrix(ptr, n, 0, flags)));
}

/** The torsion fingerprint deviation between every two conformers, in the layout of `conformerRmsdMatrix`. */
export function conformerTfdMatrix(conformers, { maxDev = "equal", useWeights = true, ignoreColinearBonds = true } = {}) {
  if (maxDev !== "equal" && maxDev !== "spec") throw new ZchemError(`unknown maxDev '${maxDev}': equal or spec`);
  const flags = (maxDev === "spec" ? 1 : 0) | (useWeights ? 0 : 2) | (ignoreColinearBonds ? 0 : 4);
  return withHandles(Array.from(conformers), (ptr, n) => resultJson(api().zchem_conformer_matrix(ptr, n, 1, flags)));
}

/** Butina clusters of `n` items from the lower triangle of their distances: arrays of indices, the centroid first. */
export function clusterDistances(distances, n, cutoff, { reordering = false } = {}) {
  checkFinite("cutoff", cutoff);
  if (!Number.isInteger(n) || n < 0) throw new ZchemError(`the number of items must be a whole number that is not negative, not ${n}`);
  if (distances.length !== (n * (n - 1)) / 2) throw new ZchemError(`${n} items need ${(n * (n - 1)) / 2} distances`);
  if (n === 0) return [];
  const bytes = new Uint8Array(Float64Array.from(distances.length ? distances : [0]).buffer);
  return withBytes(bytes, (p) => resultJson(api().zchem_cluster_distances(p, n, cutoff, reordering ? 1 : 0)));
}

const MOLZIP_LABELS = { atomMap: 0, isotope: 1, fragmentOnBonds: 2 };

/** Joins molecules at dummy atoms with the same label (RDKit's molzip). */
export function molzip(mols, { label = "atomMap" } = {}) {
  if (!(label in MOLZIP_LABELS)) throw new ZchemError(`unknown label '${label}': atomMap, isotope or fragmentOnBonds`);
  return new Mol(withHandles(Array.from(mols), (ptr, n) => api().zchem_molzip(ptr, n, MOLZIP_LABELS[label])));
}

/** The molecules a CXSMILES (or with `molblock` a Molfile) with position variation, link nodes or repeat units stands for. */
export function enumerateMolecules(text, { molblock = false, maxPerOperation = 1000 } = {}) {
  checkUint("maxPerOperation", maxPerOperation);
  return withBytes(text, (p, n) => molsFromResult(api().zchem_enumerate(p, n, molblock ? 0 : 1, maxPerOperation)));
}

/** The retro template of an atom-mapped reaction SMILES (rdchiral's extract_from_reaction). */
export function extractTemplate(reactionSmiles) {
  return withBytes(reactionSmiles, (p, n) => resultText(api().zchem_reaction_template(p, n)));
}

/** Applies a retro template to a SMILES (rdchiral's rdchiralRunText): the precursor sets. */
export function retroRun(template, smiles) {
  return withBytes(template, (tp, tn) => withBytes(smiles, (sp, sn) => resultJson(api().zchem_retro_run(tp, tn, sp, sn))));
}

/** RDKit's GetUSRScore of two USR or USRCAT descriptors; `weights` has one entry per block of 12. */
export function usrScore(a, b, { weights } = {}) {
  if (a.length !== b.length || a.length % 12 !== 0) throw new ZchemError("USR descriptors need the same length, a multiple of 12");
  if (weights && weights.length !== a.length / 12) throw new ZchemError("one weight per block of 12 values");
  const n = a.length;
  const bytes = new Uint8Array(new Float64Array([...a, ...b, ...(weights ?? [])]).buffer);
  return withBytes(bytes, (p) => rmsOrThrow(api().zchem_usr_score(p, p + 8 * n, n, weights ? p + 16 * n : 0)));
}

export function maxMinPick(fingerprints, count, { seed = 0 } = {}) {
  checkUint("count", count);
  checkUint("seed", seed);
  const { packed, size, count: n } = packFingerprints(fingerprints);
  return withBytes(packed, (p) => resultJson(api().zchem_max_min_pick(p, n, size, count, seed)));
}

/**
 * Butina clustering (RDKit's `Butina.ClusterData`) on 1 - Tanimoto: items
 * within `cutoff` of each other are neighbours. The clusters in RDKit's order,
 * each the centroid followed by its other members (full build).
 */
export function butinaCluster(fingerprints, cutoff, { reordering = false } = {}) {
  checkFinite("cutoff", cutoff);
  const { packed, size, count: n } = packFingerprints(fingerprints);
  return withBytes(packed, (p) => resultJson(api().zchem_butina_cluster(p, n, size, cutoff, reordering ? 1 : 0)));
}
