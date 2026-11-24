# zchem for the browser and Node

zchem compiled to WebAssembly, with a small dependency-free JavaScript
wrapper (`zchem.js`, `zchem.d.ts`), a demo page (`index.html`) and tests
(`test.mjs`). The module runs entirely on the client: no network access, no
server.

## Build

```bash
zig build wasm                      # zig-out/wasm/zchem.wasm (full profile, ReleaseSmall)
zig build wasm -Dwasm-profile=small # parsing, writers, SVG, substructure, basic descriptors
zig build wasm -Dwasm-mordred=true  # full, plus mordred's 2D descriptors
zig build test-wasm                 # build, then node web/test.mjs (skipped without node)
```

The step builds for `wasm32-freestanding` and uses `ReleaseSmall` unless
`-Doptimize` is given. The other build steps are not affected.

Sizes (ReleaseSmall, Zig 0.16):

| Build                        | raw       | gzip -9   |
|------------------------------|-----------|-----------|
| `small`                      |   778 KB  |   313 KB  |
| `full` (default)             | 1,414 KB  |   521 KB  |
| `full` + mordred             | 1,548 KB  |   567 KB  |

`small` has no RDKit descriptor list, fingerprints, standardization, 3D
embedding or force fields; calling one raises a `ZchemError` ("... is not
part of this build"). `features()` tells what a loaded module has.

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
`fingerprint()`; `Query.fromSmarts`, `fromMol`, `validateSmarts`,
`isValidSmarts`, `numAtoms`, `screen()`; `Fingerprint` with `hex()`,
`popcount()`, `onBits()`, `tanimoto()`, `dice()`, `isSubsetOf()`. Not in the
Python package: `descriptorsRdkit()`, `mordred()` (a build with mordred),
`Query.validateSmarts` and the SVG options. Reactions, MCS and the other
modules of the C interface are not wrapped.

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

## The wasm interface

`src/wasm_api.zig` is the module's root (like `c_api.zig` for the C
interface). Everything is plain integers into linear memory:

* `zchem_alloc(n)` / `zchem_free(ptr, n)` for the host's input buffers.
* Molecules and queries are handles (`zchem_mol_free`, `zchem_query_free`);
  a constructor returns 0 on failure.
* A call with a text, JSON or binary result writes it to one shared result
  buffer and returns its length (-1 on failure); the host reads it through
  `zchem_result_ptr` and `zchem_result_len` before the next call.
  `zchem_error_ptr` and `zchem_error_len` hold the last error as UTF-8.
  Calls that make several molecules (`zchem_mol_fragments`,
  `zchem_mol_tautomers`) put their handles there as little-endian `u32`s.
* Options are a blob of NUL-terminated key/value pairs.
* `zchem_last_energy` and `zchem_last_flag` carry a second return value
  (UFF energy, tautomer enumeration truncated).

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

## Tests

`node web/test.mjs` (Node 22, no packages) exercises every export, compares
a sample of `work/ccd_openeye.smi` (`ZCHEM_CORPUS`, `ZCHEM_SAMPLE`, default
300 molecules) with the native `zig-out/bin/zchem`, and checks the error
paths and memory growth; see the header of the file. `ZCHEM_WASM=path` runs
it against another build.
