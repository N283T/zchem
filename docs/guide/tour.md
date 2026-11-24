# A tour of the command line, the library and the C interface

This page holds the long "how to" sections that used to be in the README,
moved here unchanged. Unlike the other pages of the guide, **its examples are
not run by `check-docs`**: they are illustrations written against a file
called `molecules.smi` or the like that does not exist here, and they can
drift from the code. The checked versions of most of them are in the pages
listed in the [index](README.md); prefer those, and use this page for the
extra options and notes it still carries.

## Command line

```bash
zig build -Doptimize=ReleaseFast
echo 'OC(=O)[C@H](C)N alanine' | zig-out/bin/zchem canon
# C[C@H](N)C(=O)O alanine

printf 'CC(=O)Oc1ccccc1C(=O)O aspirin\n' > mols.smi
zig-out/bin/zchem desc mols.smi                       # TSV with a header line
zig-out/bin/zchem desc --rdkit mols.smi                # RDKit's 217 descriptors
zig-out/bin/zchem mordred mols.smi                    # mordred's 1,613 2D descriptors
zig-out/bin/zchem mordred --3d confs.sdf              # and the 213 3D ones
zig-out/bin/zchem scaffold mols.smi                   # Murcko scaffolds; --generic
zig-out/bin/zchem molhash --function Mesomer,ExtendedMurcko mols.smi   # rdMolHash columns
zig-out/bin/zchem reghash mols.smi                    # registration hash (SHA1 columns)
zig-out/bin/zchem convert --in smi --out json mols.smi   # MolInterchange JSON
zig-out/bin/zchem mcs mols.smi                        # maximum common substructure of the file
zig-out/bin/zchem rgd 'c1ccccc1' mols.smi             # R-group table around a core
zig-out/bin/zchem replace core 'c1ccccc1' mols.smi    # side chains with [1*], [2*], ...
zig-out/bin/zchem mmpa mols.smi                       # MMP fragmentations, one per line
zig-out/bin/zchem resonance mols.smi                  # resonance structures
zig-out/bin/zchem filter --catalog pains,brenk mols.smi   # matched filter entries, | separated
zig-out/bin/zchem pick --n 100 --seed 1 mols.smi      # MaxMin diverse subset (Morgan, 1 - Tanimoto)
zig-out/bin/zchem cluster --cutoff 0.4 mols.smi       # Butina clusters, one per line
zig-out/bin/zchem brics mols.smi                      # BRICS fragments; --all-nodes, --break
zig-out/bin/zchem recap mols.smi                      # RECAP leaves; --all
zig-out/bin/zchem stereoisomers mols.smi              # unassigned stereo enumerated
zig-out/bin/zchem fp --radius 2 --size 2048 mols.smi  # hex; --format bits|counts
zig-out/bin/zchem fp --type pattern mols.smi          # or rdkit, maccs, atompair, torsion
zig-out/bin/zchem fp --features --chirality mols.smi  # FCFP4 with stereo
zig-out/bin/zchem sim 'OC(=O)c1ccccc1O' mols.smi
# 0.4483	CC(=O)Oc1ccccc1C(=O)O aspirin
echo 'C/C=C/[C@H](N)C(=O)O' | zig-out/bin/zchem cip
# 3:S 1-2:E	C/C=C/[C@H](N)C(=O)O
echo 'C[C@@H](O)[C@@H](F)C |o1:1,o1:3| rac' | zig-out/bin/zchem canon --cx
# C[C@@H](O)[C@H](C)F |o1:1,3| rac
```

Every command reads one SMILES per line and copies the rest of each line
through; a CXSMILES block `|...|` right after the SMILES is read as part of
the molecule, and `canon --cx` (or `convert --cx`) writes one. For SMILES
written by RDKit, add `--smiles-dialect rdkit`: RDKit and
OpenSMILES disagree on a stereocentre with a lone pair and one ring-closure
digit (`C[S@+]1CCCC1C`), and zchem follows OpenSMILES unless told otherwise
(`ParseOptions.smiles_dialect` in the library; see
[docs/rdkit-differences.md](../rdkit-differences.md)). `desc` writes one column per descriptor, `fp` a fingerprint (Morgan
unless `--type` says otherwise) and `sim` the Tanimoto (or `--dice`,
`--tversky A,B`, `--metric NAME`) similarity of Morgan fingerprints to a query. `cip` writes the CIP descriptor
of every stereocentre (by atom number, from 0) and stereo double bond (by the
numbers of its two atoms). `match` filters a
file by a SMARTS pattern, like `grep`:

```bash
zchem match '[CX3](=O)[OX2H1]' molecules.smi      # lines containing a carboxylic acid
zchem match -v 'a' molecules.smi                  # lines without aromatic atoms
zchem match --count 'c1ccccc1' molecules.smi      # every line, preceded by its number of matches
zchem match --count -f patterns.txt molecules.smi # one count column per pattern
```

See `zchem match --help` for options.

`convert` reads and writes SD/Mol files:

```bash
zig-out/bin/zchem convert ligands.sdf                 # SD file to canonical SMILES
zig-out/bin/zchem convert ligands.sdf -o clean.sdf    # read, perceive, write back
zig-out/bin/zchem convert --in smi --out sdf < molecules.smi > molecules.sdf
```

XYZ, Tripos Mol2 and PDB files (small molecules: `HETATM`/`ATOM` and
`CONECT` records) are read and written too. XYZ files have no bonds: they
are found from the distances, and bond orders and charges for the net
charge given with `--charge` (default 0, `auto` for as few charges as
possible), as RDKit's `rdDetermineBonds` does; stereo comes from the
geometry. Mol2 aromatic bonds and charged groups and PDB files without bond
orders go through the same solver. To write every hydrogen, keep them with
`--keep-hs`:

```bash
zig-out/bin/zchem convert --charge -1 ligand.xyz          # XYZ to canonical SMILES
zig-out/bin/zchem convert docked.mol2 -o docked.sdf       # every molecule of a Mol2 file
zig-out/bin/zchem embed molecules.smi | zig-out/bin/zchem convert --in sdf --keep-hs -o molecules.mol2
```

`zchem convert` picks the formats from the file extensions (`.smi`, `.sdf`,
`.mol`, `.xyz`, `.mol2`, `.pdb`, `.cdxml`, `.mrv`) or from `--in` and `--out`
(also `seq`, `fasta` and `helm` for peptide and nucleic acid sequences, with
`--flavor`; CDXML is read only). Records that cannot be read are reported
on standard error and skipped. Molecules read from SMILES are drawn in 2D for
SD output, with wedge bonds for their stereocentres; stereo the drawing
cannot show is reported on standard error, and `--no-coords` writes all atoms
at the origin instead. See `zchem convert --help` for options.

`embed` generates a 3D conformer of each SMILES, with all hydrogens, and
writes an SD file; `uff` reads such a file and reports UFF energies:

```bash
echo 'C[C@H](N)C(=O)O alanine' | zig-out/bin/zchem embed > alanine.sdf
zig-out/bin/zchem embed --seed 7 --conformers 10 molecules.smi   # the best of ten, by UFF energy
zig-out/bin/zchem embed --no-optimize molecules.smi              # distance geometry only
zig-out/bin/zchem uff alanine.sdf                  # energy, its terms and the atom types, as TSV
zig-out/bin/zchem uff --optimize ligands.sdf       # the records with their geometry optimized
zig-out/bin/zchem mmff --variant mmff94s alanine.sdf  # MMFF energy by term, atom types, partial charges
zig-out/bin/zchem embed --force-field mmff94 molecules.smi  # conformers optimized with MMFF94
zig-out/bin/zchem embed --conformers 20 --all --prune-rms 0.5 molecules.smi  # a pruned conformer set
zig-out/bin/zchem desc3d conformers.sdf            # PMI1-3, NPR1-2, ..., PBF as TSV
zig-out/bin/zchem desc3d-vec --type getaway conformers.sdf  # also autocorr3d, rdf, morse, whim; autocorr2d on SMILES
zig-out/bin/zchem sasa --per-atom conformers.sdf   # Shrake-Rupley accessible area; zchem dclv for the DCLV volume
zig-out/bin/zchem rms --heavy ref.sdf probe.sdf    # best RMSD over the symmetries, record by record
zig-out/bin/zchem addhs heavy_atoms.sdf            # hydrogens placed on existing coordinates
zig-out/bin/zchem usr --cat conformers.sdf         # USRCAT, 60 numbers per record
zig-out/bin/zchem shape a.sdf b.sdf                # shape Tanimoto distance of two placed conformers
zig-out/bin/zchem orient conformers.sdf            # records on their principal axes
zig-out/bin/zchem setgeom --dihedral 0 1 2 3 60 conformers.sdf
zig-out/bin/zchem network --brics mols.smi         # scaffold network: node and edge lines
```

The same seed gives the same coordinates. A conformer is only written when
the stereo read back from its coordinates is that of the SMILES; a molecule
for which none is found is reported on standard error and left out. A
molecule with an atom UFF has no type for (most metals in unusual
coordination, dummy atoms) is written as distance geometry leaves it, with a
note on standard error.

`standardize` writes the canonical SMILES of a standardized form of each
molecule:

```bash
echo 'C[C@H]([NH3+])C(=O)[O-].[Na+].[Cl-] salt' | zig-out/bin/zchem standardize --parent charge
# C[C@H](N)C(=O)O salt
zig-out/bin/zchem standardize --largest-fragment molecules.smi   # strip counter-ions and solvents
zig-out/bin/zchem standardize --uncharge molecules.smi           # neutralize, keep every fragment
zig-out/bin/zchem standardize --parent charge --no-stereo --no-isotopes molecules.smi
echo 'CS(=O)CC[N+](=O)[O-]' | zig-out/bin/zchem standardize --normalize
# C[S+]([O-])CC[N+]([O-])=O
echo 'CC(=O)O[Zn]OC(C)=O' | zig-out/bin/zchem standardize --disconnect-metals
# CC([O-])=O.CC([O-])=O.[Zn+2]
zig-out/bin/zchem standardize --cleanup molecules.smi           # RDKit's Cleanup
zig-out/bin/zchem standardize --parent super molecules.smi      # charge, isotope, stereo, tautomer parent
echo 'Oc1ccccn1' | zig-out/bin/zchem standardize --tautomer
# O=c1cccc[nH]1
echo 'CC(=O)C' | zig-out/bin/zchem tautomers
# C=C(C)O CC(C)=O	completed
```

`protonate` writes the protonation states of each molecule at a pH range,
one line per state (Dimorphite-DL's site table and method); `selfies` and
`deepsmiles` write the two string encodings and read them back with
`--decode`.

```bash
echo 'NCCCCC(=O)O lys' | zig-out/bin/zchem protonate --min-ph 6.4 --max-ph 8.4
# [NH3+]CCCCC([O-])=O lys
zig-out/bin/zchem protonate --sites molecules.smi   # sites, pKa ranges and states
echo 'c1ccccc1O phenol' | zig-out/bin/zchem selfies
# [O][C][=C][C][=C][C][=C][Ring1][=Branch1] phenol
echo '[C][C][=Branch1][C][=O][O]' | zig-out/bin/zchem selfies --decode
# CC(=O)O
echo 'c1ccccc1O' | zig-out/bin/zchem deepsmiles        # of the canonical Oc1ccccc1
# Occcccc6
zig-out/bin/zchem convert --out selfies molecules.smi
```

`react` applies a reaction SMARTS to the molecules of each line and writes
one line per product set, the products joined by `.`. A reaction with
several reactant templates reads that many SMILES per line, separated by
blanks or tabs; whatever follows is copied after every product set.

```bash
echo 'CC(=O)O NCc1ccccc1 amide' | zig-out/bin/zchem react '[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]'
# CC(=O)NCc1ccccc1 amide
echo 'C[C@H](Br)CC' | zig-out/bin/zchem react '[C@:1][Br]>>[C@@:1]O'       # SN2 with inversion
# CC[C@@H](C)O
echo 'CC(=O)OCC' | zig-out/bin/zchem react '[C:1](=[O:2])[O:3][C:4]>>[C:1](=[O:2])O.[O:3][C:4]'
# CC(=O)O.CCO
zig-out/bin/zchem react --unique '[c:1][Cl,Br,I].[c:2]B(O)O>>[c:1]-[c:2]' pairs.smi
```

Each combination of matches gives a product set, so a symmetric reactant
gives the same set more than once unless `--unique` is given. Products are
sanitized; a set with a product that is not a valid molecule is reported on
standard error and left out, and `--no-sanitize` writes the products as the
reaction leaves them.

`--largest-fragment`, `--uncharge` and `--normalize` are RDKit's
`LargestFragmentChooser`, `Uncharger` and `Normalizer`; `--cleanup` is its
`Cleanup` (metals disconnected, functional groups normalized, acids
reionized) and `--parent KIND` its parents, which run the clean-up first
unless `--skip-standardize` is given. `--prefer-organic`, `--force` and `--protonation-only` are
the options of the same names in RDKit. The largest fragment is the one with
the most atoms *counting hydrogens*, as in RDKit, so ethylamine beats
trifluoroacetic acid.

`ccd` builds every component of a file in the wwPDB Chemical Component
Dictionary format from its atom and bond tables, with stereo read from the
ideal (or model) coordinates:

```bash
gzip -dc components.cif.gz | zig-out/bin/zchem ccd > components.smi   # "SMILES<TAB>id" per component
zig-out/bin/zchem ccd --keep-invalid prdcc-all.cif                    # bare graph where valences fail
```

Fingerprint index files (format and algorithms in
[docs/fpindex.md](../fpindex.md)):

```bash
zig-out/bin/zchem index build molecules.smi -o molecules.zfp --threads 0   # Morgan r=2, 2048 bits
zig-out/bin/zchem index search molecules.zfp --query 'c1ccccc1C(=O)O' --threshold 0.7
zig-out/bin/zchem index search molecules.zfp --queries queries.smi --k 10 --threads 0
zig-out/bin/zchem index build molecules.smi -o pattern.zfp --type pattern
zig-out/bin/zchem index search pattern.zfp --query 'c1ccccc1[OX2H]' --substructure
```

```bash
zig-out/bin/zchem embed --conformers 50 --all --force-field mmff94 molecules.smi > confs.sdf
zig-out/bin/zchem conformers cluster confs.sdf --rms 0.5 -o representatives.sdf
zig-out/bin/zchem conformers boltzmann confs.sdf --temperature 298.15 --window 5
zig-out/bin/zchem torsion-scan --atoms 0,1,2,3 --step 10 --force-field mmff94 molecule.sdf
zig-out/bin/zchem rotor-search --max-rotors 4 molecules.smi > rotor_conformers.sdf
```

## Library

```zig
const zchem = @import("zchem");

var mol = try zchem.parseSmiles(allocator, "c1ccccc1O", .{});
defer mol.deinit();
const smiles = try zchem.writeSmiles(allocator, &mol, .{});
defer allocator.free(smiles);

const weight = zchem.descriptors.molWeight(&mol);
const tpsa = try zchem.descriptors.tpsa(&mol, .{});

const a = try zchem.fingerprint.morganBitVector(2048, allocator, &mol, .{ .radius = 2 });
const similarity = a.tanimoto(&a);
const fcfp = try zchem.fingerprint.morganBitVector(2048, allocator, &mol, .{ .features = true });
const pairs = try zchem.fingerprint.atom_pair.bitVector(2048, allocator, &mol, .{});
var torsions = try zchem.fingerprint.torsion.counts(allocator, &mol, .{ .include_chirality = true });
defer torsions.deinit();

// Pattern tables are compiled once and reused for every molecule.
var crippen = try zchem.crippen.Model.init(allocator);
defer crippen.deinit();
const logp = (try crippen.calc(allocator, &mol)).logp;
var qed_model = try zchem.qed.Model.init(allocator);
defer qed_model.deinit();
const qed = try qed_model.calc(allocator, &mol, &crippen, zchem.qed.weights_mean);
const balaban = try zchem.topological.balabanJ(allocator, &mol);
const asa = try zchem.surface.labuteAsa(allocator, &mol);

// mordred's 2D descriptors, `zchem.mordred.names` in mordred's order.
var mordred = try zchem.mordred.Calculator.init(allocator);
defer mordred.deinit();
const values = try mordred.calcAll(allocator, &mol); // []zchem.mordred.Value
defer allocator.free(values);

var scaffold = try zchem.scaffold.murckoScaffold(allocator, &mol);
defer scaffold.deinit();

var brics = try zchem.brics.Brics.init(allocator);
defer brics.deinit();
const fragments = try brics.decompose(allocator, &mol, .{}); // sorted SMILES
defer zchem.brics.freeSmiles(allocator, fragments);
var isomers = try zchem.stereoisomers.enumerate(allocator, &mol, .{});
defer isomers.deinit();
// rdMolHash functions; the v2 tautomer hashes and the registration hash
// share the compiled patterns of a `molhash.Model`
const taut = try zchem.molhash.hash(allocator, &mol, .het_atom_tautomer, .{});
defer allocator.free(taut);
var model = try zchem.molhash.Model.init(allocator);
defer model.deinit();
const reg = try zchem.reghash.getMolHash(allocator, &model, &mol, .all_layers, .{}); // [40]u8

var screen = try zchem.fingerprint.pattern.Generator.init(allocator);
defer screen.deinit();
const pattern_fp = try screen.bitVector(2048, allocator, &mol);
const rdkit_fp = try zchem.fingerprint.rdkit.bitVector(2048, allocator, &mol, .{});
var maccs = try zchem.fingerprint.maccs.Generator.init(allocator);
defer maccs.deinit();
const keys = try maccs.bits(allocator, &mol);

// From tables: atoms, bonds and optional 3D coordinates for stereo.
var water = try zchem.buildMol(allocator, &.{.{ .atomic_num = 8, .hydrogens = 2 }}, &.{}, .{});
defer water.deinit();

var phenol = try zchem.parseSmarts(allocator, "c[OX2H]", .{});
defer phenol.deinit();
if (try zchem.hasSubstructMatch(allocator, &mol, &phenol, .{})) {
    var matches = try zchem.getSubstructMatches(allocator, &mol, &phenol, .{});
    defer matches.deinit();
    for (0..matches.len()) |i| std.debug.print("{any}\n", .{matches.get(i)});

// Standardization: the neutral form of the largest fragment.
var uncharger = try zchem.standardize.Uncharger.init(allocator);
defer uncharger.deinit();
var parent = try zchem.standardize.chargeParent(&uncharger, allocator, &mol, .{});
defer parent.deinit();

// RDKit's Cleanup and parents (FragmentParent, ChargeParent, ..., SuperParent),
// and the canonical tautomer.
var standardizer = try zchem.standardize.Standardizer.init(allocator, .{});
defer standardizer.deinit();
var super = try standardizer.parent(allocator, &mol, .super, false);
defer super.deinit();
var te = try zchem.tautomer.TautomerEnumerator.init(allocator, .{});
defer te.deinit();
var canonical_tautomer = try te.canonicalize(allocator, &mol);
defer canonical_tautomer.deinit();
// A 3D conformer: a new molecule with explicit hydrogens and coordinates.
var info: zchem.embed.Diagnostic = .{};
var conformer = zchem.embed.embed(allocator, &mol, .{ .seed = 42, .diagnostic = &info }) catch |err| switch (err) {
    error.EmbedFailed => return, // no conformer with the stereo of the input; info says what was tried
    error.OutOfMemory => return err,
};
defer conformer.deinit();
// UFF on any molecule with explicit hydrogens and 3D coordinates.
const energy = try zchem.forcefield.uff.energy(allocator, &conformer, .{});
const result = try zchem.forcefield.uff.optimize(allocator, &conformer, .{ .max_iterations = 500 });
// MMFF94 (or .variant = .mmff94s): energy by kind of term, partial charges.
const terms = try zchem.forcefield.mmff.energyTerms(allocator, &conformer, .{ .variant = .mmff94 });
const charges = try zchem.forcefield.mmff.partialCharges(allocator, &conformer);
defer allocator.free(charges);
var with_hs = try mol.clone(allocator);
defer with_hs.deinit();
try zchem.hydrogens.addHs(&with_hs);

// CXSMILES: coordinates, enhanced stereo groups (mol.stereo_groups), ...
var racemate = try zchem.parseSmiles(allocator, "C[C@H](N)C(=O)O |&1:1|", .{});
defer racemate.deinit();
const cx = try zchem.writeSmiles(allocator, &racemate, .{ .cx = true });
defer allocator.free(cx);

// Reactions: every product set of an amide coupling.
var rxn = try zchem.reaction.Reaction.parse(allocator, "[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]", null);
defer rxn.deinit();
var sets = try rxn.runReactants(allocator, &.{ &acid, &amine }, .{});
defer sets.deinit();
for (0..sets.len()) |i| {
    for (sets.get(i)) |*product| {
        // Products are not sanitized, as in RDKit.
        zchem.reaction.sanitizeProduct(allocator, product) catch continue;
        const product_smiles = try zchem.writeSmiles(allocator, product, .{});
        defer allocator.free(product_smiles);
    }
}

var from_file = try zchem.parseMolfile(allocator, molfile_text, .{});
defer from_file.deinit();
const molblock = try zchem.writeMolfile(allocator, &from_file, .{ .name = "ligand" });
defer allocator.free(molblock);

var reader = zchem.SdfReader.init(allocator, &file_reader.interface, .{});
defer reader.deinit();
while (true) {
    var record = reader.next() catch |err| switch (err) {
        error.ReadFailed, error.StreamTooLong, error.OutOfMemory => return err,
        else => continue, // bad record: reader.diagnostic says why
    } orelse break;
    defer record.deinit();
    // record.mol, record.name, record.fields, record.get("KEY")
}
```

## C interface

`zig build lib` installs `libzchem.a`, the shared library and `zchem.h`
under `zig-out`. Handles are opaque, strings come back `malloc`ed, and
errors are a NULL or negative return plus `zchem_last_error()`:

```c
#include <zchem.h>

zchem_mol *mol = zchem_mol_from_smiles("OC(=O)c1ccccc1OC(C)=O", 21);
if (!mol) { fprintf(stderr, "%s\n", zchem_last_error()); return 1; }
char *smiles = zchem_mol_to_smiles(mol, ZCHEM_SMILES_DEFAULT); /* canonical */
double logp;
zchem_mol_descriptor(mol, ZCHEM_CRIPPEN_LOGP, &logp);

zchem_query *acid = zchem_query_from_smarts("C(=O)[OH]", 9);
int found = zchem_has_substruct_match(mol, acid, ZCHEM_MATCH_DEFAULT);

zchem_free(smiles);
zchem_query_free(acid);
zchem_mol_free(mol);
```

The header documents every function: conversion (SMILES, Molfile, binary),
atom and bond tables, coordinates, CIP labels, standardization, descriptors,
substructure search, fingerprints and similarity. Any language with a C FFI can load the
shared library; `capi/test.c` is a complete example.
