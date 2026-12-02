# zchem for the browser and Node

zchem compiled to WebAssembly, with a small dependency-free JavaScript
wrapper (`zchem.js`, `zchem.d.ts`), a Web Worker with its client
(`worker.js`, `zchem-worker.js`), a demo page (`index.html`) and tests
(`test.mjs`). The module runs entirely on the client: no network access, no
server.

## Build

```bash
zig build wasm                      # zig-out/wasm/zchem.wasm (full profile, ReleaseSmall)
zig build wasm -Dwasm-profile=small # parsing, writers, SVG, substructure, basic descriptors
zig build wasm -Dwasm-mordred=true  # full, plus mordred's 2D descriptors
zig build wasm -Dwasm-inchi -Dinchi=PATH  # full, plus InChI (PATH: a checkout of IUPAC-InChI/InChI)
zig build test-wasm                 # build, then node web/test.mjs (skipped without node)
```

The step builds for `wasm32-freestanding` (`wasm32-wasi` with InChI, see
below) and uses `ReleaseSmall` unless `-Doptimize` is given. The other build
steps are not affected.

Sizes (ReleaseSmall, Zig 0.17.1):

| Build                        | raw       | gzip -9   |
|------------------------------|-----------|-----------|
| `small`                      |   944 KB  |   371 KB  |
| `full` (default)             | 3,389 KB  | 1,239 KB  |
| `full` + mordred             | 3,390 KB  | 1,240 KB  |
| `full` + InChI               | 4,331 KB  | 1,610 KB  |

(`full` was 2,466 KB before the 3D descriptors, shape comparison, RASCAL,
scaffold trees and networks, the featurizer, conformer sets and
pharmacophores were added. The featurizer's `mordred` block brings mordred's
code into every `full` build, so `-Dwasm-mordred` now only adds
`mordredNames()` and `mol.mordred()`.)

`small` has no RDKit descriptor list, fingerprints, standardization, 3D
embedding, force fields, reactions, MCS, BRICS, RECAP, filter catalogs, SD
files (and names and data fields), MRV/PDB/XYZ/Mol2/CDXML, alignment,
molecular and registration hashes, stereoisomer, protonation and resonance
enumeration, SELFIES, DeepSMILES, R groups, MMPA, MaxMin or Butina; calling one raises a `ZchemError`
("... is not part of this build"). `features()` tells what a loaded module has.

## Try the demo

```bash
zig build wasm
python3 -m http.server          # in the repository root
# open http://localhost:8000/web/
```

`zchem.js` loads `zchem.wasm` from its own directory and falls back to
`../zig-out/wasm/zchem.wasm`, so with the repository root served nothing needs
copying (the browser console shows one harmless 404 for the first
candidate). To deploy, copy `index.html`, `zchem.js` and `zchem.wasm`
(`web/zchem.wasm` is git-ignored) to any static host; serve `.wasm` as
`application/wasm` for streaming compilation. Pages opened from `file://`
cannot fetch the module; serve them.

## Use

```js
import { init, Mol, Query, FingerprintType } from "./zchem.js";

await init();                                   // once; init(url | bytes | Response) to choose the file
const mol = Mol.fromSmiles("CC(=O)Oc1ccccc1C(=O)O");
mol.toSmiles();                                 // canonical
mol.toSvg({ highlight: "C(=O)O", width: 300, height: 220, legend: "aspirin" });
mol.descriptors().mol_weight;                   // basic set
mol.descriptorsRdkit();                         // RDKit's 217 descriptors
mol.fingerprint(FingerprintType.MORGAN).tanimoto(other.fingerprint());
mol.substructMatches("c1ccccc1");               // [[1, 2, ...]]
mol.canonicalTautomer().toSmiles();
const conformer = mol.embed();                  // 3D, Mol block via conformer.toMolblock()
mol.free();                                     // or: let the garbage collector do it
```

The API follows the Python package (`python/zchem/__init__.py`) in
camelCase: `Mol.fromSmiles`, `fromMolblock`, `fromBytes`, `copy`,
`toSmiles({canonical, isomeric, cx, coords})`, `toMolblock({v3000,
generateCoords})`, `toSvg`, `toBytes`, `numAtoms`, `numBonds`, `atom(i)`,
`atoms()`, `bond(i)`, `bonds()`, `coords()`, `compute2dCoords()`,
`cipLabels()`, `fragments()`, `largestFragment()`, `uncharge()`,
`normalize()`, `chargeParent()`, `cleanup()`, `disconnectMetals()`,
`reionize()`, `removeFragments()`, `canonicalTautomer()`, `parent(kind)`,
`tautomers()`, `murckoScaffold()`, `removeStereo()`, `removeIsotopes()`,
`embed()`, `addHs()`, `uffEnergy()`, `uffOptimize()`, `descriptor(name)`,
`descriptors()`, `formula`, `hasSubstructMatch()`, `substructMatches()`,
`fingerprint()`, `equals(other)` (same canonical CXSMILES, enhanced stereo
groups included), `toBytes()` / `Mol.fromBytes()` (a pickle of the molecule:
`structuredClone` and `postMessage` cannot send a `Mol`, send these bytes),
`Mol.fromMrv/fromPdb/fromXyz/fromMol2` and `toMrv/toPdb/toXyz/toMol2`,
`brics()`, `recap()`, `filterMatches(FilterSet.PAINS | ...)`,
`mmffEnergy()`, `mmffOptimize()`, `bestRms(reference)`, `alignTo(reference)`,
`descriptors3d()`, `descriptorVector(DescriptorVector.*)`, `coulombMatrix()`,
`sasa()`, `dclv()`, `usr()`, `usrcat()` (compared with `usrScore(a, b)`),
`shapeTanimotoDistance(other)`, `shapeTverskyIndex(other, alpha, beta)`,
`shapeProtrudeDistance(other)`, `tfd(other)`, `o3aAlignTo(reference)`,
`embedMultiple(n)`, `features()`, `pharmacophoreMatches(families, bounds)`,
`featmapScore(reference)`,
`rascalMces(other)`, `fraggleSimilarity(query)`, `scaffoldTree()`,
`abbreviate()`,
`name`, `props` and `setProp()` (what SD records carry), `molHash(MolHash.*)`,
`registrationHash()`, `registrationLayers()`, `stereoisomers()`,
`stereoisomerCount()`, `protonationStates()`, `resonanceStructures()`,
`mmpa()`, `toSelfies()` / `Mol.fromSelfies()` and `toDeepsmiles()` /
`Mol.fromDeepsmiles()`, `Mol.fromCcd(text)` (a CCD component); `fromSmiles`,
`fromMolblock`, `fromCcd` and `readSdf` take `{lenient: true}` to keep what
the valence and aromaticity checks reject, marked in `mol.warnings` and
`atom.warnings` (names of `READ_WARNINGS`);
`Reaction` (`new Reaction(smarts)`, `numReactants`, `numProducts`,
`run([reactants])`), `findMcs(mols, options)`, `readSdf(text, {skipBad})`,
`writeSdf(mols)`, `readCdxml(text)`, `readMrv(text)`,
`rgroupDecompose(core, mols)`, `scaffoldNetwork(mols)`, `molzip(mols)`,
`enumerateMolecules(cxsmiles)`, `extractTemplate(reactionSmiles)`,
`retroRun(template, smiles)`, `new Featurizer(spec)` (`featurize(mol)`,
`matrix(mols)`, `columns`), `split(mols, options)`,
`conformerRmsdMatrix(mols)`, `conformerTfdMatrix(mols)`,
`clusterDistances(distances, n, cutoff)`, `rascalCluster(mols)`, `maxMinPick(fingerprints, count)`,
`butinaCluster(fingerprints, cutoff)`, `smilesToDeepsmiles()` and
`deepsmilesToSmiles()`; `Query.fromSmarts`, `fromMol`, `validateSmarts`,
`isValidSmarts`, `numAtoms`, `screen()`; `Fingerprint` with `nBits`,
`length`, `bit(i)`, `hex()`, `Fingerprint.fromHex(text, nBits)`,
`popcount()`, `onBits()`, `tanimoto()`, `dice()`, `isSubsetOf()`. The size
of a fingerprint is its number of bits, not of bytes (the MACCS keys are
167 bits in 21 bytes; the bits that fill the last byte are padding, never
set and not indexable): comparing fingerprints of different sizes, 7 and 8
bits included, and passing them together to `maxMinPick` or `butinaCluster`,
throws a `ZchemError`. Not in the
Python package: `descriptorsRdkit()`, `mordred()` (a build with mordred),
`Query.validateSmarts` and the SVG options. InChI is not in the module (it
would need the IUPAC library built for wasm); everything else of the C
interface is.

Differences from the Python names: `descriptors()` returns the columns of
`zchem desc` (`h_bond_donors`, ...), which `descriptor(name)` accepts along
with the Python names (`hbond_donors`); NaN and infinite descriptor values
are `null`.

Errors are `ZchemError`s carrying the library's message
(`invalid SMILES: branch must start with a bond or an atom (position 3)`).
A molecule that was freed raises a `ZchemError` when used.

### Memory

Molecules live in the module's linear memory. Call `free()` (Node 24 and
current browsers also accept `using mol = ...`) when you are done with one;
a `FinalizationRegistry` frees forgotten molecules as a safety net, but its
timing is up to the engine, so do not rely on it in loops. The module's
memory does not shrink, only grow when needed; `test.mjs` checks that 10,000
parse/free cycles leave it unchanged.

### Reactions, MCS, formats and fragments

```js
import { Reaction, findMcs, readSdf, FilterSet } from "./zchem.js";

const coupling = new Reaction("[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]");
for (const [product] of coupling.run([acid, amine])) console.log(product.toSmiles());

findMcs([a, b, c], { atoms: "elements", bonds: "order", threshold: 1 });   // {smarts, numAtoms, numBonds, canceled}
const { mols, skipped } = readSdf(text, { skipBad: true });                // each mol has .name and .props
mol.brics();                                                               // sorted SMILES with [4*]-style dummies
mol.filterMatches(FilterSet.PAINS | FilterSet.BRENK);                      // [["PAINS_A", "ene_five_het_A(201)"], ...]
```

```js
import { readCdxml, rgroupDecompose, maxMinPick, MolHash, RegHashScheme } from "./zchem.js";

mol.name = "aspirin"; mol.props = { ID: "A-1" };                           // written by writeSdf
mol.molHash(MolHash.HET_ATOM_TAUTOMER_V2); mol.registrationHash(RegHashScheme.ALL_LAYERS);
mol.stereoisomers({ maxIsomers: 64 }); mol.protonationStates(6.4, 8.4);    // {smiles, truncated, fallback}
mol.resonanceStructures(); mol.toSelfies(); mol.toDeepsmiles(); mol.mmpa();
rgroupDecompose("c1ccccc1[*:1]", mols);                                    // {labels, rows, unmatched}
maxMinPick(fingerprints, 10, { seed: 42 });                                // indices
```

Everything these calls return that is a molecule is yours to `free()`.

## Running in a Web Worker

Embedding a drug-sized molecule takes up to a second or more and blocks the
page while it runs. `worker.js` runs zchem tasks on a worker thread, and
`zchem-worker.js` wraps it in promises:

```js
import { ZchemWorker } from "./zchem-worker.js";

const worker = await ZchemWorker.create({ wasm: new URL("./zchem.wasm", import.meta.url).href });
const { molblock, energy } = await worker.embed({ mol: "CC(=O)Oc1ccccc1C(=O)O", seed: 42, forceField: "mmff94" });
const rms = await worker.rms({ probe: { molblock }, reference: { molblock } });
const sets = await worker.react({ smarts: "[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]", reactants: ["CC(=O)O", "CCN"] });
worker.terminate();
```

Tasks: `embed`, `optimize`, `rms`, `react`, `mcs`, `fragments` (BRICS or
RECAP), `filter` and `describe`; `worker.call(name, args)` runs any of them by
name (`worker.js` exports the table as `tasks`, to add one). A molecule never
crosses the thread boundary: a task takes SMILES, `{smiles}` or `{molblock}`
and returns text and numbers, and frees what it made before it answers. The
worker loads its own copy of `zchem.wasm`: `wasm` is anything `init()`
takes, and without it the worker looks where `init()` does. A `URL` is sent
as its text, bytes (an `ArrayBuffer`, a typed array, a Node `Buffer`) are
copied once, so the buffer you passed stays usable, for a second worker
too, and a `Response` is read on the calling thread.

A worker that has stopped answers nothing, so the client settles every call
itself. `worker.terminate()`, an uncaught error in the worker, an answer
that cannot be read and, in Node, the end of the thread for any reason
(`process.exit()` in a task included) close the client: the calls still
waiting are rejected with a `ZchemError` that says which it was, every later
call is rejected at once ("the worker is closed: ..."), and `worker.closed`
is true. `terminate()` may be called any number of times. A browser does
not tell a page that a worker closed itself (`self.close()`), so calls to
such a worker stay pending there; `worker.js` never does that. `worker.js`
is a module worker (`new Worker(url, { type: "module" })`) in browsers and a
`worker_threads` worker in Node 22, which is how `test.mjs` runs it. Serve
`zchem.js`, `worker.js`, `zchem-worker.js` and `zchem.wasm` from one origin.

## The wasm interface

`src/wasm_api.zig` is the module's root (like `c_api.zig` for the C
interface). Everything is plain integers into linear memory:

* `zchem_alloc(n)` / `zchem_free(ptr, n)` for the host's input buffers.
* Molecules and queries are handles (`zchem_mol_free`, `zchem_query_free`);
  a constructor returns 0 on failure.
* A molecule's name and data fields (SD records) live beside its handle:
  `zchem_mol_set_name`, `zchem_mol_set_prop`, `zchem_mol_clear_props` and
  `zchem_mol_meta` (JSON); `zchem_mol_free` drops them, `zchem_mol_clone` and
  the SD functions use them.
* A call with a text, JSON or binary result writes it to one shared result
  buffer and returns its length (-1 on failure); the host reads it through
  `zchem_result_ptr` and `zchem_result_len` before the next call.
  `zchem_error_ptr` and `zchem_error_len` hold the last error as UTF-8.
  Calls that make several molecules (`zchem_mol_fragments`,
  `zchem_mol_tautomers`, `zchem_reaction_run`, `zchem_mols_from_sdf`,
  `zchem_mols_from_document`, `zchem_mol_stereoisomers`,
  `zchem_mol_resonance_structures`) put
  their handles there as little-endian `u32`s. Calls that take several
  molecules (`zchem_reaction_run`, `zchem_find_mcs`, `zchem_mols_to_sdf`) read
  their handles from a `u32` array in linear memory.
* Reactions are handles too (`zchem_reaction_free`). `zchem_mol_best_rms` and
  `zchem_mol_align` return the RMSD as a double, NaN on failure.
* Options are a blob of NUL-terminated key/value pairs.
* `zchem_last_energy` and `zchem_last_flag` carry a second return value
  (UFF or MMFF energy; tautomer enumeration truncated, SD records skipped).

## Why `wasm32-freestanding`

The library never opens files or spawns threads: its I/O goes through
`std.Io.Reader` and `Writer` over memory, and the only things that talk to
the OS are in the command line (`main.zig`, `depict_cli.zig`, ...) and
`c_api.zig`, none of which the wasm module includes. A WASI build would only
add a system interface (and imports the host must provide) that nothing
uses, so the module is freestanding and has no imports: `new
WebAssembly.Instance(module, {})` is enough. What the freestanding target
needed:

* **Allocator:** `c_api.zig` uses the C allocator; the wasm entry uses
  `std.heap.wasm_allocator`.
* **Stack:** canonical ranking and ring perception recurse; the stack is 8 MiB
  (`exe.stack_size` in `build.zig`) instead of the default 1 MiB.
* **Threads, time, `std.Io`:** not needed. Models built from tables
  (Crippen, QED, SMARTS fragments, the standardizer) are built on first use
  and cached by `Lazy` in `wasm_api.zig`, as `Shared` does in `c_api.zig`
  but without atomics.
* **One library change:** `fingerprint.zig` computed a shift amount as
  `@intCast(64 - @ctz(self.slots.len))`, which does not compile where
  `usize` is 32 bits (`@ctz` gives a `u6`, which cannot hold 64). It now
  subtracts from a `u32`; the value is the same on 64-bit targets.
* **Math:** `@sin`, `@exp`, `@pow` and friends come from Zig's compiler-rt,
  not the platform's libm. On the test sample (thousands of molecules, all
  217 RDKit descriptors, mordred, 3D embedding) results are bit-for-bit the
  same as the native build's, which is checked by `test.mjs`.

### With InChI: `wasm32-wasi`

The IUPAC InChI library is C and needs a C library, so `-Dwasm-inchi` (with
`-Dinchi=PATH`) builds the module for WASI as a reactor: the same exports,
called the same way, plus imports from `wasi_snapshot_preview1` that
wasi-libc's `stdio` pulls in. `zchem.js` supplies them (`wasiImports`): the
clock and the random source are real, text written to standard output or
error is dropped, and every call that would open or read a file is refused,
since nothing reads one. The build is about 1 MB larger. It adds
`inchiAvailable()`, `inchiVersion()`, `inchiKey(inchi)`, `mol.toInchi(options)`,
`mol.toInchiKey(options)` and `Mol.fromInchi(inchi)`; without it these throw
"not part of this build" and `features() & FEATURE_INCHI` is 0. A host that
instantiates the module itself, without `zchem.js`, has to supply the same
imports and call the `_initialize` export once.

## Tests

`node web/test.mjs` (Node 22, no packages) exercises every export, compares
a sample of `work/ccd_openeye.smi` (`ZCHEM_CORPUS`, `ZCHEM_SAMPLE`, default
300 molecules) with the native `zig-out/bin/zchem`, and checks the error
paths and memory growth, and runs the worker in a `worker_threads` thread;
see the header of the file. `ZCHEM_WASM=path` runs
it against another build.
