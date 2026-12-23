# zchem for Python

Python bindings for [zchem](https://github.com/N283T/zchem), a cheminformatics
toolkit written in Zig. They load `libzchem` through `ctypes`; there is no
compiled Python extension and no dependency.

```bash
pip install zchem
```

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

`Mol` objects compare by canonical SMILES (`==`), pickle through zchem's
binary form, and read and write Molfiles (`from_molblock`, `to_molblock`).
They are not hashable, because `remove_stereo()`, `remove_isotopes()` and
`add_hs()` change a molecule in place: for a dictionary key or a set, use
`mol.to_smiles(cx=True)`, the text `==` compares.

A `Fingerprint` has `n_bits` bits (`len(fp)`) in `data`; the bits that fill
the last byte (a 7-bit fingerprint, the 167 MACCS keys) are not part of it.
Fingerprints of different sizes are not comparable: `tanimoto`, `dice`,
`is_subset_of`, `max_min_pick` and `butina_cluster` raise `ValueError`.
`Fingerprint(bytes.fromhex(text), n_bits)` reads back what `hex()` wrote.

Other file formats: `Mol.from_mrv`, `from_pdb`, `from_xyz` and `from_mol2` read the
first molecule of a Marvin, PDB, XYZ or Mol2 text (XYZ and PDB take bonds,
orders and stereo from the geometry), `to_mrv`, `to_pdb`, `to_xyz` and
`to_mol2` write one. `zchem.read_sdf(text)` returns the molecules of an SD
file and the number of records skipped (`skip_bad=True`; `lenient=True` as
below); `zchem.write_sdf(mols)`
writes one. A record's name and data fields are `mol.name` and `mol.props`
(a dict; assign to change it, or `mol.set_prop(key, value)`), and
`write_sdf` writes them. `zchem.read_cdxml(text)` and `zchem.read_mrv(text)`
return every molecule of a ChemDraw or Marvin document, with its name.

`Mol.from_smiles`, `from_molblock`, `from_ccd` (a component of the wwPDB
Chemical Component Dictionary, from one data block) and `read_sdf` take
`lenient=True`: what the valence and aromaticity checks reject is kept as
written and marked, in `mol.warnings` and `atom.warnings` (`zchem.ReadWarning`:
`OVER_VALENCE`, `NOT_KEKULIZED`, `AROMATIC_OUTSIDE_RING`). Syntax errors still
raise.

```python
mol.brics()  # BRICSDecompose: sorted SMILES with [4*]-style dummies
mol.recap(all_children=True)  # RECAP hierarchy, leaves or every fragment
mol.filter_matches(zchem.FilterSet.PAINS | zchem.FilterSet.BRENK)
# [('PAINS_A', 'ene_five_het_A(201)'), ...]

fps = [m.fingerprint() for m in mols]
zchem.max_min_pick(fps, 10, seed=42)  # MaxMinPicker on 1 - Tanimoto
zchem.butina_cluster(fps, 0.35)  # [[centroid, member, ...], ...]

conformer = mol.embed(seed=42)
conformer.mmff_optimize(variant="mmff94s")  # or uff_optimize()
probe.best_rms(conformer)  # GetBestRMS; align_to() moves the probe
```

```python
conformer.descriptors3d()  # {'PMI1': ..., 'NPR1': ..., 'RadiusOfGyration': ..., ...}
conformer.descriptor_vector(zchem.DescriptorVector.WHIM)  # also RDF, MORSE, GETAWAY, AUTOCORR2D/3D
conformer.sasa().total, conformer.dclv().volume  # rdFreeSASA, DoubleCubicLatticeVolume
zchem.usr_score(conformer.usr(), probe.usr())  # GetUSR, GetUSRScore; usrcat() too
conformer.shape_tanimoto_distance(probe)  # as placed; oriented=True aligns principal axes
conformer.tfd(probe)  # GetTFDBetweenMolecules: the same molecule, other coordinates
score, rmsd = probe.o3a_align_to(conformer)  # Open3DAlign; crippen=True for GetCrippenO3A
```

```python
mol.rascal_mces(other).smarts  # rdRascalMCES.FindMCES; also .similarity, .num_bonds
mol.fraggle_similarity(query)  # (similarity, part of the query)
mol.scaffold_tree()  # [ScaffoldLevel(smiles, num_rings, rule), ...]
zchem.scaffold_network(mols).nodes  # CreateScaffoldNetwork; also .edges, .counts
zchem.molzip(zchem.Mol.from_smiles("[*:1]CC"), zchem.Mol.from_smiles("[*:1]O"))  # CCO
zchem.enumerate_molecules("*C1CCCCC1.CO |m:0:7.8|")  # MolEnumerator
mol.abbreviate().to_smiles(cx=True)  # CondenseMolAbbreviations: '*C1CCC(O)CC1 |$CF3;;;;;;;$|'
template = zchem.extract_template(mapped_reaction_smiles)  # rdchiral
zchem.retro_run(template, "CNC(C)=O")  # ['CC(=O)O.CN']
```

```python
featurizer = zchem.Featurizer("morgan:radius=2,size=1024;maccs;rdkit217")
x = numpy.asarray(featurizer.matrix(mols))  # shape (len(mols), featurizer.num_columns)
featurizer.columns  # ['morgan2_0', ..., 'maccs_0', ..., 'MaxAbsEStateIndex', ...]
zchem.split(mols, method="scaffold", fractions=(0.8, 0.1, 0.1))  # [0, 0, 2, 1, ...]
zchem.split(mols, folds=5, seed=1)  # fold of each molecule
```

```python
library = zchem.SubstructLibrary()  # SubstructLibrary with pattern fingerprints
for mol in mols:
    library.add(mol, mol.name or "")
library.matches(zchem.Query.from_smarts("c1ccccc1[OH]"))  # indices; pickles, to_bytes()
zchem.rascal_cluster(mols)  # RascalCluster; butina=True for RascalButinaCluster
mol.resonance_structures(max_steps=10**6).truncated  # True when the search was cut short
```

```python
conformers = [m for m, energy in mol.embed_multiple(20, prune_rms=0.5)]  # EmbedMultipleConfs + UFF
rmsd = zchem.conformer_rmsd_matrix(conformers)  # lower triangle; conformer_tfd_matrix too
zchem.cluster_distances(rmsd, len(conformers), 1.0)  # Butina on any such matrix
conformers[0].features()  # [ChemicalFeature('Donor', 'SingleAtomDonor', (0,), (x, y, z)), ...]
conformers[0].pharmacophore_matches(["Donor", "Aromatic"], {(0, 1): (3.0, 5.0)})
probe.featmap_score(conformers[0])  # FeatMaps score on the reference's features
```

```python
mol.mol_hash(zchem.MolHash.HET_ATOM_TAUTOMER_V2)  # rdMolHash
mol.registration_hash(zchem.RegHashScheme.STEREO_INSENSITIVE_LAYERS)
mol.registration_layers()  # {'canonical_smiles': ..., ...}
mol.stereoisomers(max_isomers=64), mol.stereoisomer_count()
mol.protonation_states(6.4, 8.4).smiles  # Dimorphite-DL; also .truncated, .fallback
mol.resonance_structures()
mol.to_selfies(), zchem.Mol.from_selfies("[C][C][O]")
mol.to_deepsmiles(), zchem.Mol.from_deepsmiles("cccccc6")
mol.mmpa()  # [(core or None, "chains"), ...]

result = zchem.rgroup_decompose("c1ccccc1[*:1]", mols)  # core as SMILES, or core_is_smarts=True
result.labels, result.rows[0].groups, result.unmatched

if zchem.inchi_available():  # a library built with -Dinchi=PATH
    mol.to_inchi(), mol.to_inchikey(), zchem.Mol.from_inchi(text)
```

Without InChI the InChI functions raise `ZchemError` ("zchem was built
without InChI"); `zchem.inchi_available()` says which library you have.

## Setup

Build the shared library in the zchem source tree, then use the package from
`python/`:

```bash
zig build lib -Doptimize=ReleaseSafe
cd python
uv run pytest
```

Build with `-Dinchi=$HOME/ghq/github.com/IUPAC-InChI/InChI` (a checkout of the
IUPAC library) to have InChI too; its tests are skipped otherwise.

Wheels that carry the library, one per platform (Linux x86-64 and arm64,
macOS x86-64 and arm64, Windows x86-64), are built on any machine by
cross-compiling:

```bash
uv run scripts/build_wheels.py        # writes dist/zchem-*.whl
```

CI builds them on Linux and then installs each one on a runner of its own
platform (the Intel macOS wheel on `macos-26-intel`) and runs
`python/tests/test_zchem.py` against the installed package.

The library is looked for in `ZCHEM_LIBRARY` (path of the shared library),
next to the package, and in `zig-out/lib` of the source tree, in that order.
