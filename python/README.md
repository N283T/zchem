# zchem for Python

Python bindings for [zchem](../README.md), a cheminformatics toolkit written
in Zig. They load `libzchem` through `ctypes`; there is no compiled Python
extension and no dependency.

```python
import zchem

mol = zchem.Mol.from_smiles("OC(=O)c1ccccc1OC(C)=O")
mol.to_smiles()  # 'CC(=O)Oc1ccccc1C(=O)O'
mol.formula, mol.descriptor(zchem.Descriptor.CRIPPEN_LOGP)
mol.has_substruct_match(zchem.Query.from_smarts("C(=O)[OH]"))
mol.substruct_matches(zchem.Query.from_smarts("c:c"))

other = zchem.Mol.from_smiles("OC(=O)c1ccccc1O")
mol.fingerprint().tanimoto(other.fingerprint())  # Morgan, radius 2, 2048 bits
mol.cip_labels()  # ({atom: 'R' | 'S' ...}, {bond: 'E' | 'Z' ...})
```

```python
salt = zchem.Mol.from_smiles("CC(=O)[O-].[Na+]")
salt.charge_parent().to_smiles()  # 'CC(=O)O': largest fragment, neutralized
salt.fragments(), salt.largest_fragment(), salt.uncharge()
```

RDKit's clean-up and parents: `mol.cleanup()`, `mol.disconnect_metals()`,
`mol.reionize()`, `mol.remove_fragments()` and `mol.parent(kind)` with
`fragment`, `charge`, `isotope`, `stereo`, `tautomer` or `super`.
`mol.canonical_tautomer()` and `mol.tautomers()` follow its
`TautomerEnumerator`.

`zchem.Reaction("[C:1][OH]>>[C:1]Cl").run(mol)` applies a reaction SMARTS and
returns the product sets; `mol.normalize()` rewrites functional groups as
RDKit's normalizer does; `mol.to_smiles(cx=True)` writes CXSMILES.

`mol.mordred()` returns mordred's 1,613 2D descriptors by name.

`zchem.find_mcs(mols)` finds the maximum common substructure (RDKit's
`FindMCS`) and returns its SMARTS, sizes and a `query` to match with.

`mol.embed(seed=42)` returns a 3D conformer (explicit hydrogens, distance
geometry and UFF); `uff_energy()` and `uff_optimize()` work on it, and
`to_molblock()` writes it.

`mol.to_svg(highlight=match)` draws the molecule, and in Jupyter a `Mol` shows
as its drawing.

`Mol` objects compare and hash by canonical SMILES, pickle through zchem's
binary form, and read and write Molfiles (`from_molblock`, `to_molblock`).

Other file formats: `Mol.from_mrv`, `from_pdb`, `from_xyz` and `from_mol2` read the
first molecule of a Marvin, PDB, XYZ or Mol2 text (XYZ and PDB take bonds,
orders and stereo from the geometry), `to_mrv`, `to_pdb`, `to_xyz` and
`to_mol2` write one. `zchem.read_sdf(text)` returns the molecules of an SD
file and the number of records skipped (`skip_bad=True`); `zchem.write_sdf(mols)`
writes one. Names and data fields are not carried.

```python
mol.brics()                      # BRICSDecompose: sorted SMILES with [4*]-style dummies
mol.recap(all_children=True)     # RECAP hierarchy, leaves or every fragment
mol.filter_matches(zchem.FilterSet.PAINS | zchem.FilterSet.BRENK)
# [('PAINS_A', 'ene_five_het_A(201)'), ...]

fps = [m.fingerprint() for m in mols]
zchem.max_min_pick(fps, 10, seed=42)     # MaxMinPicker on 1 - Tanimoto
zchem.butina_cluster(fps, 0.35)          # [[centroid, member, ...], ...]

conformer = mol.embed(seed=42)
conformer.mmff_optimize(variant="mmff94s")   # or uff_optimize()
probe.best_rms(conformer)                    # GetBestRMS; align_to() moves the probe
```

## Setup

Build the shared library in the zchem source tree, then use the package from
`python/`:

```bash
zig build lib -Doptimize=ReleaseSafe
cd python
uv run pytest
```

Wheels that carry the library, one per platform (Linux x86-64 and arm64,
macOS x86-64 and arm64, Windows x86-64), are built on any machine by
cross-compiling:

```bash
uv run scripts/build_wheels.py        # writes dist/zchem-*.whl
```

The library is looked for in `ZCHEM_LIBRARY` (path of the shared library),
next to the package, and in `zig-out/lib` of the source tree, in that order.
