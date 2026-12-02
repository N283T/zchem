# C and Python bindings

zchem is a Zig library, but not only for Zig programs. `libzchem` exposes a
C interface (`include/zchem.h`), and `python/` is a Python package that wraps
it with `ctypes` (no compiled extension, no dependencies). Both cover a
subset of the library: the part that is useful to call one molecule at a
time. The command line and the Zig API cover the rest; see
[what they cover](#what-the-bindings-cover).

Build the library first:

```bash
zig build lib -Doptimize=ReleaseSafe    # zig-out/lib/libzchem.{a,dylib|so}, zchem.h
zig build test-c                        # the C interface's own tests (capi/test.c)
```

The commands below run only when `zig-out/lib` exists (`zig build check-docs`
builds it).

## C

Handles are opaque (`zchem_mol *`, `zchem_query *`, `zchem_reaction *`),
strings come back `malloc`ed and are released with `zchem_free`, and an error
is a NULL or negative return plus `zchem_last_error()`. SMILES, SMARTS and
Molfile text are passed with their length, so they need not be
NUL-terminated. `zchem_mol_from_smiles_flags`, `zchem_mol_from_molblock_flags`,
`zchem_mol_from_ccd` and `zchem_mols_from_sdf` take `ZCHEM_READ_LENIENT` to keep
what the valence and aromaticity checks reject ("Molecules sanitization
rejects" in [reading-and-writing.md](reading-and-writing.md));
`zchem_mol_warnings` and `zchem_mol_atom_warnings` say what was accepted. In
Python and JavaScript the readers take `lenient=True` / `{lenient: true}`.

<!-- file: examples/c/hello.c#c_mol -->
```c
zchem_mol *mol = zchem_mol_from_smiles(text, strlen(text));
if (!mol) {
    fprintf(stderr, "%s\n", zchem_last_error());
    return 1;
}
char *smiles = zchem_mol_to_smiles(mol, ZCHEM_SMILES_DEFAULT); /* canonical */
double logp;
zchem_mol_descriptor(mol, ZCHEM_CRIPPEN_LOGP, &logp);
printf("%s logP=%.3f atoms=%u\n", smiles, logp, zchem_mol_num_atoms(mol));
```

<!-- file: examples/c/hello.c#c_match -->
```c
const char *pattern = "C(=O)[OH]";
zchem_query *acid = zchem_query_from_smarts(pattern, strlen(pattern));
int found = zchem_has_substruct_match(mol, acid, ZCHEM_MATCH_DEFAULT);
printf("carboxylic acid: %d\n", found);
```

Fingerprints are byte arrays, bit `i` being bit `i % 8` of byte `i / 8`:

<!-- file: examples/c/hello.c#c_fp -->
```c
uint8_t fp[256]; /* 2048 bits */
size_t size = zchem_fingerprint_bytes(ZCHEM_FP_MORGAN, 2048);
zchem_mol_fingerprint(mol, ZCHEM_FP_MORGAN, 2, 2048, fp);
printf("fingerprint bytes: %zu, self similarity %.1f\n", size, zchem_tanimoto(fp, fp, size));
```

Compile and link against the static library (any C compiler works; `zig cc`
is used here because Zig is already installed):

```console lib
$ zig cc -std=c99 -Wall -I"$ZCHEM_ROOT/include" c/hello.c "$ZCHEM_ROOT/zig-out/lib/libzchem.a" -o hello
$ ./hello
CC(=O)Oc1ccccc1C(=O)O logP=1.310 atoms=13
carboxylic acid: 1
fingerprint bytes: 256, self similarity 1.0
```

## Python

```bash
zig build lib -Doptimize=ReleaseSafe
cd python && uv run pytest           # the package's tests
```

The package looks for the shared library in `ZCHEM_LIBRARY`, next to the
package and in `zig-out/lib` of the source tree, in that order.
`scripts/build_wheels.py` builds wheels that carry the library for Linux,
macOS and Windows by cross-compiling; see [python/README.md](../../python/README.md).

<!-- file: examples/python/hello.py#py_mol -->
```python
mol = zchem.Mol.from_smiles("OC(=O)c1ccccc1OC(C)=O")
print(mol.to_smiles(), mol.formula)
print(round(mol.descriptor(zchem.Descriptor.CRIPPEN_LOGP), 3))
```

<!-- file: examples/python/hello.py#py_match -->
```python
acid = zchem.Query.from_smarts("C(=O)[OH]")
print(mol.has_substruct_match(acid), mol.substruct_matches(acid))
```

<!-- file: examples/python/hello.py#py_similarity -->
```python
other = zchem.Mol.from_smiles("OC(=O)c1ccccc1O")
print(round(mol.fingerprint().tanimoto(other.fingerprint()), 4))
```

<!-- file: examples/python/hello.py#py_standardize -->
```python
salt = zchem.Mol.from_smiles("CC(=O)[O-].[Na+]")
print(salt.charge_parent().to_smiles())
```

<!-- file: examples/python/hello.py#py_labels -->
```python
amino = zchem.Mol.from_smiles("C/C=C/[C@H](N)C(=O)O")
print(amino.cip_labels())
```

```console lib
$ python3 python/hello.py
CC(=O)Oc1ccccc1C(=O)O C9H8O4
1.31
True [(1, 2, 0)]
0.4483
CC(=O)O
({3: 'S'}, {1: 'E'})
```

A `Mol` compares by canonical SMILES (`==`), pickles through zchem's
binary form, and shows as a drawing in Jupyter (`_repr_svg_`). Objects free
their handle when garbage collected.

A `Mol` is not hashable, so it cannot be a dictionary key or a member of a
set: `remove_stereo()`, `remove_isotopes()` and `add_hs()` change a molecule
in place, and a key must not change its hash. Use the text equality is
defined on, `mol.to_smiles(cx=True)`, as the key:
`{m.to_smiles(cx=True): m for m in mols}` keeps one molecule of each kind.
(Up to version 0.2.0 a `Mol` hashed by that text, and a molecule changed while it
was a key could no longer be found.)

A `Fingerprint` knows its number of bits (`len(fp)`, `fp.n_bits`), which is
not always eight per byte: the MACCS keys are 167 bits in 21 bytes.
Indexing, iteration and `on_bits()` stop there, and `tanimoto`, `dice`,
`is_subset_of`, `max_min_pick` and `butina_cluster` raise `ValueError` for
fingerprints of different sizes, 7 and 8 bits included. In C the number is
`zchem_fingerprint_bits(type, n_bits)`, and the caller compares it: the
similarity functions take a length in bytes only.

## What the bindings cover

Both bindings wrap the same C functions (`include/zchem.h`; the Python
package has a wrapper for each), so they cover the same things:

| Area | In the C interface and Python | Not there |
|---|---|---|
| Reading and writing | SMILES (also RDKit's dialect) and CXSMILES, Molfile V2000/V3000, SD files with names and data fields, MRV, PDB, XYZ, Mol2, CCD components, CDXML and MRV documents (read), SELFIES, DeepSMILES (text), InChI and InChIKey (with `-Dinchi`), binary form; lenient reading | JSON, CDXML writing, sequences, FASTA and HELM, SMARTS writing, Kekule or rooted SMILES |
| Structure | atom and bond tables, coordinates, lenient-reading warnings, 2D coordinate generation, CIP labels, SVG with highlighted atoms | drawing options (sizes, colours, legends, grids, reactions), aromaticity models, graph matrices |
| 3D | `embed` (one or several conformers, UFF), conformer sets with RMSD and TFD matrices and their clustering, add hydrogens, UFF and MMFF94/MMFF94s energy and optimization, superposition and best RMSD, Open3DAlign, TFD, shape distances, USR and USRCAT, RDKit's 3D descriptors and descriptor vectors (AUTOCORR, RDF, MORSE, WHIM, GETAWAY), Coulomb matrix, SASA and lattice volumes, chemical features, 3D pharmacophore matches, feature map scores | constrained embedding, ETKDG torsions, torsion scans and constraints, pharmacophore embedding, feature map files, 3D fingerprints |
| Standardization | largest fragment, fragments, uncharge, normalize, charge parent, clean-up, metal disconnection, reionization, fragment removal, the parents, canonical tautomer, tautomers, Murcko scaffold, scaffold trees and scaffold networks, removal of stereo and isotopes, stereoisomers and their count, protonation states, resonance structures, abbreviations | tautomer enumeration options |
| Descriptors | 27 basic descriptors, formula, mordred's 2D descriptors | RDKit's 217, mordred's 3D, rules, SA and NP scores, mass spectrometry |
| Search | SMARTS and molecule queries, has-match and matches with chirality, screening bits, maximum common substructure, RASCAL's maximum common edge substructure and clustering, Fraggle similarity, substructure libraries (not in WebAssembly), filter catalogs (PAINS, BRENK, NIH, ZINC, ChEMBL) | query adjustment, tautomer queries |
| Fingerprints | Morgan, feature Morgan, RDKit, pattern, MACCS, atom-pair, torsion, with chirality; Tanimoto, Dice, subset test; MaxMin picking and Butina clustering | count fingerprints, layered, ErG, 2D pharmacophores, MHFP, MAP4, 3D fingerprints, index files |
| Reactions and fragments | reaction SMARTS and `run`; BRICS and RECAP decomposition, R-group decomposition, matched molecular pairs, molzip, enumeration of position variation, link nodes and repeat units, rdchiral's template extraction and retro application | reaction files, reaction fingerprints, library enumeration, BRICS building |
| Hashes | RDKit's molecular hashes and the registration hash (and its layers) | |
| Datasets | featurization by a spec string (`Featurizer`), splits (random, scaffold, balanced scaffold, groups, stratified, time, k-fold) | duplicate keys, summaries, SD file tools |

Also not there: parallel processing (`--threads`).
The WebAssembly module (`web/`) has a few of these the C interface lacks,
drawing options among them; see `web/README.md`.

For batch work on files, call the command line (`zchem ... --threads 0`) from
Python with `subprocess` or use the Zig API. The header documents every C
function, and `capi/test.c` is a complete example.

The PostgreSQL extension (`pg/`) is a separate interface with its own
documentation, [pg/README.md](../../pg/README.md).
