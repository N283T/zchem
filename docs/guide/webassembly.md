# WebAssembly

`zig build wasm` compiles zchem to `zig-out/wasm/zchem.wasm` for browsers and
Node, and `web/zchem.js` is a small wrapper around it with no dependencies.
The module runs on the client with no server and no network access. The
details (profiles, sizes, the raw interface, why it is freestanding) are in
[web/README.md](../../web/README.md); this page is the short path.

```bash
zig build wasm                       # full profile, ReleaseSmall
zig build wasm -Dwasm-profile=small  # parsing, writers, SVG, substructure, basic descriptors
zig build wasm -Dwasm-mordred=true   # full, plus mordred's 2D descriptors
zig build wasm -Dwasm-inchi -Dinchi=PATH  # full, plus InChI
zig build test-wasm                  # build, then node web/test.mjs (skipped without node)
```

The `small` profile has no RDKit descriptor list, fingerprints,
standardization, 3D embedding or force fields; calling one raises a
`ZchemError`. The sizes of each build are in web/README.md.

## Use from Node

Copy `web/zchem.js` and `zig-out/wasm/zchem.wasm` next to your script (the
wrapper looks for the module in its own directory first), then:

<!-- file: examples/hello.mjs#js -->
```js
import { init, Mol, FingerprintType } from "./zchem.js";

await init();

const mol = Mol.fromSmiles("OC(=O)c1ccccc1OC(C)=O");
console.log(mol.toSmiles(), mol.formula);
console.log(mol.hasSubstructMatch("C(=O)[OH]"));

const other = Mol.fromSmiles("OC(=O)c1ccccc1O");
const fp = mol.fingerprint(FingerprintType.MORGAN);
console.log(fp.tanimoto(other.fingerprint()).toFixed(4));

mol.free();
other.free();
```

The next block is run by `check-docs` when `zig-out/wasm/zchem.wasm` exists
(the step builds it), with both files copied into the temporary directory
as described:

```console wasm
$ node hello.mjs
CC(=O)Oc1ccccc1C(=O)O C9H8O4
true
0.4483
```

Molecules live in the module's linear memory: call `free()` when you are done
with one. A finalization registry frees forgotten molecules as a safety net,
but its timing is up to the engine.

## Use in a page

`web/index.html` is a demo page. Serve the repository root (a page opened
from `file://` cannot fetch the module) and open `/web/`:

```bash
zig build wasm
python3 -m http.server
```

To deploy, copy `index.html`, `zchem.js` and `zchem.wasm` to a static host
and serve `.wasm` as `application/wasm`.

## What it covers

The wrapper follows the Python package in camel case: molecules from SMILES,
Molfile or binary, SMILES, Molfile and SVG output (with options), atom and
bond tables, coordinates, CIP labels, standardization and parents,
tautomers, Murcko scaffolds, 3D embedding and UFF, descriptors (the basic
set, RDKit's 217, and mordred in a build with it), substructure search,
fingerprints with similarity, and in the `full` build what the C interface
has beyond that (reactions, MCS, the other formats, fragmentation, filters,
MMFF, superposition, 3D descriptors, shape and conformer comparison, hashes,
enumerations); InChI is in a build with `-Dwasm-inchi`. `web/README.md`
lists the functions and
[bindings](bindings.md) what the C interface itself leaves out. Results are checked against the native build by
`web/test.mjs` (canonical SMILES, descriptors, fingerprints and drawings of a
sample of molecules must agree exactly; the comparison needs a SMILES file,
see the header of the test).
