# C and Python bindings

zchem is a Zig library, but not only for Zig programs. `libzchem` exposes a
C interface (`include/zchem.h`), and `python/` is a Python package that wraps
it with `ctypes` (no compiled extension, no dependencies). Both cover a
subset of the library: the part that is useful to call one molecule at a
time. The command line and the Zig API cover the rest; see
[what is not covered](#what-the-bindings-do-not-cover).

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

A `Mol` compares and hashes by canonical SMILES, pickles through zchem's
binary form, and shows as a drawing in Jupyter (`_repr_svg_`). Objects free
their handle when garbage collected.

## What the bindings do not cover

Both bindings wrap the same C functions, so they cover the same things:

| Area | In the C interface and Python |
|---|---|
| Conversion | SMILES (also RDKit's dialect), CXSMILES, Molfile, binary form; no SD files, XYZ, Mol2, PDB, JSON, SELFIES or InChI |
| Structure | atom and bond tables, coordinates, 2D coordinate generation, CIP labels, SVG with a highlight |
| 3D | `embed` (one or several conformers, UFF), add hydrogens, UFF energy and optimization; no MMFF, alignment, RMSD, shape or torsion fingerprints |
| Standardization | largest fragment, fragments, uncharge, normalize, charge parent, clean-up, metal disconnection, reionization, fragment removal, parents, canonical tautomer, tautomers, Murcko scaffold, removal of stereo and isotopes |
| Descriptors | 27 basic descriptors, formula and mordred's 2D descriptors; not RDKit's 217 or mordred's 3D |
| Search | SMARTS and molecule queries, has-match and matches with chirality; maximum common substructure (`zchem_find_mcs`, `find_mcs`); no query adjustment or tautomer queries |
| Fingerprints | Morgan, feature Morgan, RDKit, pattern, MACCS, atom-pair, torsion, with chirality; Tanimoto, Dice, subset test, substructure screening bits; no index files, picking or clustering |
| Reactions | reaction SMARTS and `run`; no reaction files or library enumeration |
| Not at all | fragmentation (BRICS, RECAP, R-groups, MMPA), stereoisomer enumeration, resonance, hashes, filter catalogs, rules, drawing options, parallel processing |

For batch work on files, call the command line (`zchem ... --threads 0`) from
Python with `subprocess` or use the Zig API. The header documents every C
function, and `capi/test.c` is a complete example.

The PostgreSQL extension (`pg/`) is a separate interface with its own
documentation, [pg/README.md](../../pg/README.md).
