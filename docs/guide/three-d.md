# 3D structures

zchem makes 3D coordinates by distance geometry (`zchem embed`), optimizes
them with UFF or MMFF94, and compares and aligns conformers. It is a port of
what RDKit's `EmbedMolecule`, `UFFOptimizeMolecule`, `MMFFOptimizeMolecule`,
`GetBestRMS`, `GetO3A`, `TorsionFingerprints` and `ShapeHelpers` do, with
the differences listed under "3D coordinates" and "Alignment, RMSD,
conformer sets and 3D descriptors" in
[docs/rdkit-differences.md](../rdkit-differences.md). Read those before you
rely on conformer quality: the default embedder has no torsion-angle
preferences (ETKDG is an option, see below).

3D files are SD files with hydrogens as atoms. A molecule read from SMILES
has no coordinates; `embed` is the step that makes them. For XYZ, Mol2 and
PDB input (bonds found from the geometry), see
[reading and writing](reading-and-writing.md).

## Make a conformer

`embed` reads SMILES, adds every hydrogen as an atom, embeds, optimizes with
UFF and writes an SD file; the text after the SMILES becomes the record
title. The same seed gives the same coordinates. A conformer is written only
when the stereo read back from its coordinates is that of the SMILES; a
molecule for which none is found is reported on standard error, left out, and
the exit status is 2.

```console
$ echo 'C[C@H](N)C(=O)O alanine' | zchem embed --seed 1 > alanine.sdf
$ grep -c '^M  END' alanine.sdf
1
$ zchem convert alanine.sdf
C[C@H](N)C(=O)O	alanine
```

The stereo survives the round trip through coordinates. `--no-optimize`
writes the distance-geometry result as it is, `--max-iters N` limits the
optimization, and `--verbose` reports attempts and energy on standard error.

<!-- zig: examples/zig/threed_embed.zig#embed -->
```zig
var mol = try zchem.parseSmiles(allocator, "C[C@H](N)C(=O)O", .{});
defer mol.deinit();

// A new molecule: hydrogens as atoms, 3D coordinates, the stereo of the
// input. error.EmbedFailed when no conformer with that stereo is found.
var info: zchem.embed.Diagnostic = .{};
var conformer = try zchem.embed.embed(allocator, &mol, .{ .seed = 7, .diagnostic = &info });
defer conformer.deinit();

const energy = try zchem.forcefield.uff.energy(allocator, &conformer, .{});
```

RDKit equivalent: `AddHs`, `EmbedMolecule`, `UFFOptimizeMolecule`.

## ETKDG torsion preferences

`--torsions etkdg_v3` (or `sr_etkdg_v3`) adds RDKit's experimental torsion
preferences and basic-knowledge terms to the 3D stage, as an alternative to
zchem's own chair and staggering terms. `--exp-torsions` instead prints the
torsions the patterns assign to each molecule.

```console
$ echo 'CCCC(=O)OCC ethyl_butanoate' | zchem embed --torsions etkdg_v3 --exp-torsions | cut -f1
4:2:4-3-5-6 5:7:3-5-6-7 1:229:0-1-2-3 2:236:1-2-3-4
```

<!-- zig: examples/zig/threed_embed.zig#etkdg -->
```zig
var mol = try zchem.parseSmiles(allocator, "CCCC(=O)OCC", .{});
defer mol.deinit();

var conformer = try zchem.embed.embed(allocator, &mol, .{
    .seed = 7,
    .torsions = .etkdg_v3, // default .zchem; also .sr_etkdg_v3
});
defer conformer.deinit();
```

When embedding many molecules with ETKDG, make the pattern tables once and
pass them as `Options.torsion_model`.

RDKit equivalent: `EmbedMolecule(mol, ETKDGv3())`, `srETKDGv3`.

## Conformer sets

`--conformers N` embeds N conformers and writes the lowest-energy one. With
`--all` every conformer is written, lowest energy first, with the fields
`CONFORMER`, `UFF_ENERGY` and `UFF_CONVERGED`; `--prune-rms T` leaves out
a conformer whose heavy-atom RMSD (after superposition, over the molecule's
symmetries) to one of lower energy is below T angstrom. Conformer k comes from
the random numbers of round k, so asking for more conformers does not change
the first ones.

```console
$ echo 'CCCC(=O)OCC ethyl_butanoate' | zchem embed --seed 7 --conformers 8 --all --prune-rms 0.3 > conformers.sdf
$ grep -c '^\$\$\$\$' conformers.sdf
4
$ grep -A1 '<CONFORMER>' conformers.sdf | grep -v '^[->]'
1
2
3
4
```

<!-- zig: examples/zig/threed_embed.zig#conformers -->
```zig
var mol = try zchem.parseSmiles(allocator, "CCCC(=O)OCC", .{});
defer mol.deinit();

var set = try zchem.embed.embedMultiple(
    allocator,
    &mol,
    .{ .seed = 7 },
    .{ .num_conformers = 8, .prune_rms_thresh = 0.3 },
);
defer set.deinit();

// Lowest energy first. set.mol has the hydrogens and no coordinates;
// select copies one conformer into it.
try set.select(0);
const lowest = set.conformers[0].energy.?;
```

RDKit equivalent: `EmbedMultipleConfs(mol, n, pruneRmsThresh=...)`.

The commands below that need two or more records use this file, made by the
command above (seed 7, 8 conformers, 0.3 pruning), kept as
`examples/threed_conformers.sdf`.

## Force fields

`uff` and `mmff` read an SD file with 3D coordinates and explicit hydrogens
and write one row per record: the total energy in kcal/mol, the energy by
kind of term, and the atom types (UFF labels, or MMFF numeric types and
partial charges). `--optimize` writes the records with their geometry
optimized instead (fields `UFF_ENERGY`/`MMFF_ENERGY` and `*_CONVERGED`).

```console
$ zchem uff threed_conformers.sdf | cut -f1-6 | awk -F'\t' 'NR == 1 { print; next } { printf "%.1f %.1f %.1f %.1f %.1f %.1f\n", $1, $2, $3, $4, $5, $6 }'
energy	bond	angle	torsion	inversion	vdw
5.0 0.4 0.9 1.3 0.0 2.4
5.0 0.4 0.9 1.3 0.0 2.4
5.1 0.4 0.9 1.2 0.0 2.5
5.1 0.4 0.9 1.2 0.0 2.5
$ zchem mmff --variant mmff94s threed_conformers.sdf | awk -F'\t' 'NR == 1 { print $1 "\t" $2 "\t" $3; next } NR == 2 { printf "%.1f\t%.1f\t%.1f\n", $1, $2, $3 }'
energy	bond	angle
-3.8	3.8	7.6
$ zchem uff --optimize threed_conformers.sdf | grep -c UFF_CONVERGED
4
```

`zchem embed --force-field mmff94` (or `mmff94s`) optimizes the conformers
with MMFF instead; a molecule MMFF has no types for is left as distance
geometry made it. In the library:

<!-- zig: examples/zig/threed_embed.zig#mmff -->
```zig
const result = try zchem.forcefield.mmff.optimize(allocator, &conformer, .{ .max_iterations = 500 });
const terms = try zchem.forcefield.mmff.energyTerms(allocator, &conformer, .{ .variant = .mmff94s });
const charges = try zchem.forcefield.mmff.partialCharges(allocator, &conformer);
defer allocator.free(charges);
```

`zchem.forcefield.uff` has the same `energy`, `energyTerms` and `optimize`.
RDKit equivalent: `UFFGetMoleculeForceField`, `MMFFGetMoleculeForceField`,
`MMFFOptimizeMolecule`.

## RMSD

`zchem rms REF.sdf PROBE.sdf` pairs record i of both files and writes the RMSD
after superposition, minimized over the ways the probe maps onto the
reference (`GetBestRMS`). `--heavy` leaves hydrogens out, `--no-symmetry`
pairs atom i with atom i, `--no-align` compares the coordinates as they are
(`CalcRMS`).

```console
$ echo 'CC(=O)Oc1ccccc1C(=O)O aspirin' | zchem embed --seed 1 > a1.sdf
$ echo 'CC(=O)Oc1ccccc1C(=O)O aspirin' | zchem embed --seed 2 > a2.sdf
$ zchem rms --heavy a1.sdf a2.sdf | awk '{ printf "%.1f\t%s\n", $1, $2 }'
0.6	aspirin
```

<!-- zig: examples/zig/threed_compare.zig#rms -->
```zig
// Minimum over the symmetry-equivalent maps of probe onto ref, after
// superposition; probe is left superimposed. RDKit: rdMolAlign.GetBestRMS.
const rmsd = try zchem.alignment.bestRms(allocator, &probe, &ref, .{ .heavy_atoms_only = true });
```

`alignment.alignMol` superimposes on a given atom map, `alignPoints` on raw
coordinates. RDKit equivalent: `AlignMol`, `GetBestRMS`, `CalcRMS`.

## Torsion fingerprint deviation

`zchem tfd REF.sdf PROBE.sdf` writes the TFD between the records pair by
pair. With one file, the records are conformers of one molecule and line i
lists the TFD of record i + 1 to records 1 to i (`GetTFDMatrix`).

```console
$ zchem tfd a1.sdf a2.sdf | awk '{ printf "%.1f\t%s\n", $1, $2 }'
0.3	aspirin
$ zchem tfd threed_conformers.sdf | awk '{ for (i = 1; i <= NF; i++) printf "%s%.1f", (i > 1 ? " " : ""), $i; print "" }'
0.2
0.1 0.1
0.1 0.1 0.2
```

<!-- zig: examples/zig/threed_compare.zig#compare -->
```zig
// Torsion fingerprint deviation between two instances of one molecule.
const tfd = try zchem.tfd.tfdBetweenMolecules(allocator, &a, &b, .{});

// Shape Tanimoto distance of the molecules as placed (RDKit: ShapeTanimotoDist).
const shape = try zchem.shape.tanimotoDist(allocator, &a, &b, .{});

// USR descriptors (12 numbers) and their similarity.
const ua = try zchem.usr.usr(allocator, &a);
const ub = try zchem.usr.usr(allocator, &b);
const similarity = try zchem.usr.score(&ua, &ub, null);
```

Options: `--no-weights`, `--max-dev spec`, `--symm-radius N`,
`--keep-colinear`, `--details`. RDKit equivalent:
`TorsionFingerprints.GetTFDBetweenMolecules`, `GetTFDMatrix`.

## Alignment without a common substructure: Open3DAlign

`zchem align --o3a|--crippen REF.sdf PROBE.sdf` aligns record i of the probe
file onto record i of the reference, by MMFF94 atom types and charges
(`--o3a`) or Crippen logP contributions (`--crippen`), and writes the aligned
probes with the fields `O3A_SCORE` and `O3A_RMSD`. `--table` writes score,
RMSD and the matched atoms (`PROBE:REF`, 0-based) instead; `--reflect`
allows the mirror image, `--accuracy N` (0 to 3) trades accuracy for speed
and `--local` refines a superposition the records already have.

```console
$ zchem align --o3a a1.sdf a2.sdf | grep -A1 'O3A_SCORE' | tail -1 | awk '{ printf "%.0f\n", $1 }'
103
$ zchem align --o3a --table a1.sdf a2.sdf | cut -f1,3 | awk -F'\t' '{ n = split($2, m, ","); print n " matched atoms" }'
12 matched atoms
```

<!-- zig: examples/zig/threed_compare.zig#o3a -->
```zig
var result = try zchem.o3a.computeMmff(allocator, &probe, &ref, .{});
defer result.deinit();
// Moves the probe onto the reference; returns the RMSD of the matched atoms.
const rmsd = try result.apply(&probe, &ref);
```

`o3a.computeCrippen` is the Crippen variant. RDKit equivalent: `GetO3A`,
`GetCrippenO3A`.

## Shape and USR

`zchem shape REF.sdf PROBE.sdf` writes the shape distance of the records as
they are placed, on a 3D grid: `--metric tanimoto` (default), `tversky`
(with `--alpha`, `--beta`) or `protrude`; `--orient` puts each molecule on
its principal axes first. `usr` writes the 12 USR numbers of each record
(`--cat`: 60 USRCAT numbers) and `usrscore` scores two such tables line by
line.

```console
$ zchem shape a1.sdf a2.sdf | awk '{ printf "%.1f\t%s\n", $1, $2 }'
0.6	aspirin
$ zchem usr a1.sdf > u1.tsv
$ zchem usr a2.sdf > u2.tsv
$ zchem usrscore u1.tsv u2.tsv | awk '{ printf "%.1f\n", $1 }'
1.0
```

RDKit equivalent: `rdShapeHelpers.ShapeTanimotoDist`, `rdMolDescriptors.GetUSR`,
`GetUSRScore`.

## Shape descriptors

`desc3d` writes RDKit's 3D descriptors for each record (PMI1-3, NPR1-2,
radius of gyration, inertial shape factor, eccentricity, asphericity,
spherocity index, PBF); hydrogens count when they are atoms, and `--no-masses`
weighs every atom 1. mordred's 213 3D descriptors are `zchem mordred --3d`,
see [descriptors](descriptors.md).

```console
$ zchem desc3d a1.sdf | cut -f1-6 | awk -F'\t' 'NR == 1 { print; next } { printf "%.0f %.0f %.0f %.1f %.1f %.1f\n", $1, $2, $3, $4, $5, $6 }'
PMI1	PMI2	PMI3	NPR1	NPR2	RadiusOfGyration
471 767 1196 0.4 0.6 2.6
```

RDKit equivalent: `Descriptors3D` (`CalcMolDescriptors3D`).

## Orient, set geometry, add hydrogens

`orient` writes each record in the frame of its principal axes, centroid at
the origin (`--with-hs` counts hydrogens). `setgeom` sets bond lengths,
angles or dihedrals (degrees), atoms numbered from 0; the far side of the
bond moves. `addhs` places hydrogens on an existing 2D or 3D drawing from the
coordinates of their neighbours.

```console
$ zchem setgeom --length 0 1 1.6 a1.sdf > longer.sdf
$ zchem rms --no-align --heavy a1.sdf longer.sdf | awk '{ printf "%.1f\n", $1 }'
0.1
$ zchem orient a1.sdf | grep -c '^M  END'
1
$ zchem addhs drugs.sdf | sed -n 4p
 21 21  0  0  0  0  0  0  0  0999 V2000
```

<!-- zig: examples/zig/threed_compare.zig#geometry -->
```zig
const d = try zchem.descriptors3d.compute(&mol, .{});
// d.pmi1, d.npr1, d.radius_of_gyration, d.pbf, ...

// Atoms are numbered from 0; the far side of the bond moves.
try zchem.mol_transforms.setDihedralDeg(allocator, &mol, 0, 1, 2, 3, 60);
const angle = try zchem.mol_transforms.dihedralDeg(&mol, 0, 1, 2, 3);

// Principal axes at the origin (RDKit: CanonicalizeConformer).
try zchem.mol_transforms.canonicalizeConformer(&mol, .{});
```

<!-- zig: examples/zig/threed_compare.zig#addhs -->
```zig
// Drop the hydrogens (the coordinates of the others stay), then put them
// back from the geometry of their neighbours.
try zchem.hydrogens.removeHs(&mol);
const heavy = mol.numAtoms();
try zchem.hydrogens.addHsWithCoords(&mol);
```

RDKit equivalent: `CanonicalizeConformer`, `SetBondLength`, `SetAngleDeg`,
`SetDihedralDeg`, `AddHs(mol, addCoords=True)`.

Back to the [index](README.md).
