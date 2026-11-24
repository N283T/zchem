# Canonical SMILES and stereo

## Canonical SMILES

`zchem canon` and `zchem.writeSmiles` write canonical SMILES: the same
molecule gives the same string whatever order its atoms were written in. This
is tested on the whole wwPDB Chemical Component Dictionary against RDKit
(see the [README](../../README.md#validation)); the canonical form is zchem's
own, so a string differs from RDKit's while naming the same molecule.

```console
$ printf 'OC(=O)c1ccccc1OC(C)=O\nCC(=O)Oc1ccccc1C(O)=O\nc1ccc(c(c1)C(=O)O)OC(=O)C\n' | zchem canon
CC(=O)Oc1ccccc1C(=O)O
CC(=O)Oc1ccccc1C(=O)O
CC(=O)Oc1ccccc1C(=O)O
```

<!-- zig: examples/zig/stereo_canonical.zig#canonical -->
```zig
const inputs = [_][]const u8{ "OC(=O)c1ccccc1OC(C)=O", "CC(=O)Oc1ccccc1C(O)=O", "c1ccc(c(c1)C(=O)O)OC(=O)C" };
var first: ?[]u8 = null;
defer if (first) |f| allocator.free(f);
for (inputs) |text| {
    var mol = try zchem.parseSmiles(allocator, text, .{});
    defer mol.deinit();
    const canonical = try zchem.writeSmiles(allocator, &mol, .{});
    if (first) |f| {
        defer allocator.free(canonical);
        try std.testing.expectEqualStrings(f, canonical);
    } else first = canonical;
}
```

A random traversal of the same molecule, with a seed, is RDKit's `doRandom`.
Every such string reads back as the same molecule, which makes it useful to
test that something does not depend on the input order:

```console
$ echo 'CC(=O)Oc1ccccc1C(=O)O' | zchem canon --shuffle 3
O=C(C)Oc1c(cccc1)C(O)=O
$ echo 'CC(=O)Oc1ccccc1C(=O)O' | zchem canon --shuffle 3 | zchem canon
CC(=O)Oc1ccccc1C(=O)O
```

<!-- zig: examples/zig/stereo_canonical.zig#shuffle -->
```zig
var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer mol.deinit();

const random = try zchem.writeSmiles(allocator, &mol, .{ .shuffle_seed = 3 });
defer allocator.free(random);

var again = try zchem.parseSmiles(allocator, random, .{});
defer again.deinit();
const canonical = try zchem.writeSmiles(allocator, &again, .{});
defer allocator.free(canonical);
```

`--no-isomeric` leaves out isotopes and stereo, `--no-canonical` keeps the
input atom order, `--no-sanitize` skips perception (see
[reading and writing](reading-and-writing.md#smiles-and-cxsmiles) for the
others).

RDKit equivalent: `Chem.MolToSmiles(mol)`, `isomericSmiles=False`,
`canonical=False`, `doRandom=True`.

## Stereo

Tetrahedral centres, cis/trans double bonds and ring and spiro stereo are
read from SMILES marks (`@`, `@@`, `/`, `\`), from wedges and coordinates in
Molfiles and from 3D geometry. Marks that mean nothing (a centre with two
identical ligands) are removed by stereo clean-up, as in RDKit, so a molecule
only keeps the marks that tell molecules apart:

```console
$ printf 'C[C@H](O)C\nC[C@H](O)CC\nC/C=C/C\nC/C=C(/C)C\n' | zchem canon
CC(C)O
CC[C@H](C)O
C/C=C/C
CC=C(C)C
```

Centres without a mark stay unspecified. `descriptors.stereocenterCount` and
`unspecifiedStereocenterCount` count them:

<!-- zig: examples/zig/stereo_canonical.zig#centres -->
```zig
var mol = try zchem.parseSmiles(allocator, "C[C@H](O)C(F)Cl", .{});
defer mol.deinit();

// All tetrahedral centres, specified or not, and the unspecified ones.
const total = try zchem.descriptors.stereocenterCount(allocator, &mol);
const unspecified = try zchem.descriptors.unspecifiedStereocenterCount(allocator, &mol);
```

RDKit equivalent: `Chem.FindMolChiralCenters(mol, includeUnassigned=True)`,
`rdMolDescriptors.CalcNumAtomStereoCenters`.

## CIP labels

`zchem cip` writes the CIP descriptor of every stereo mark: `ATOM:LABEL` for
a centre and `BEGIN-END:LABEL` for a double bond, atoms numbered from 0 in
input order, then a tab, the input SMILES and the name. The labels are R, S, r, s, E, Z,
`e` (seqTrans), `z` (seqCis) and `?` where none could be determined.

```console
$ echo 'C/C=C/[C@H](N)C(=O)O' | zchem cip
3:S 1-2:E	C/C=C/[C@H](N)C(=O)O
$ printf 'N[C@@H](C)C(=O)O L-alanine\nN[C@H](C)C(=O)O D-alanine\nC[C@H](O)[C@@H](C)O meso-butanediol\n' | zchem cip
1:S	N[C@@H](C)C(=O)O	L-alanine
1:R	N[C@H](C)C(=O)O	D-alanine
1:S 3:R	C[C@H](O)[C@@H](C)O	meso-butanediol
```

This is the hierarchical-digraph algorithm with sequence rules 1a to 6 of
RDKit's new CIP labeler (`Code/GraphMol/CIPLabeler`), ported function by
function, including pseudo-asymmetric centres (`r`, `s`). It is not RDKit's
legacy `_CIPCode`, which `MolFromSmiles` sets and which is a different, less
accurate algorithm. The labeler has no axial stereo units: allenes and even
cumulenes keep their configuration through reading, canonical ranking and
writing, but get no M/P label, and atropisomers are not perceived.

<!-- zig: examples/zig/stereo_canonical.zig#cip -->
```zig
var mol = try zchem.parseSmiles(allocator, "C/C=C/[C@H](N)C(=O)O", .{});
defer mol.deinit();

var labels = try zchem.cip.assign(allocator, &mol, .{});
defer labels.deinit();

// labels.atoms[i] and labels.bonds[j] are a zchem.cip.Label each.
const centre = labels.atoms[3];
const double_bond = labels.bonds[mol.bondBetween(1, 2).?];
```

`cip.Options` limits the work for highly symmetric cages (`max_nodes`,
`max_comparisons`); a mark that hits a limit is labelled `unknown`, and
`labels.gave_up` counts them.

RDKit equivalent: `rdCIPLabeler.AssignCIPLabels(mol)`, then
`atom.GetProp("_CIPCode")`.

## Enhanced stereo groups

An enhanced stereo group says how a set of centres relates to the rest: they
are known absolutely (`abs`), or one of the two enantiomers of the group is
present (`or`), or both (`and`, a racemate). CXSMILES writes them as
`|o1:1,3|`, `|&1:1,3|`, `|a:1,3|`, V3000 Molfiles as collections.

```console
$ echo 'C[C@H](O)[C@H](C)F |o1:1,3|' | zchem canon --cx
C[C@@H](O)[C@@H](C)F |o1:1,3|
$ printf 'C[C@H](O)[C@H](C)F |o1:1,3|\nC[C@@H](O)[C@@H](C)F |o1:1,3|\nC[C@H](O)[C@H](C)F |&1:1,3|\n' | zchem canon --cx
C[C@@H](O)[C@@H](C)F |o1:1,3|
C[C@@H](O)[C@@H](C)F |o1:1,3|
C[C@@H](O)[C@@H](C)F |&1:1,3|
```

The first two lines are the two enantiomers written for one `or` group, and
come out as the same molecule; the third is a racemate and does not. The
canonical form writes every inversion of the groups and keeps the smallest
text. Stereo groups survive standardization, stereoisomer enumeration and
reactions, and are stored in the binary form (`serialize`).

<!-- zig: examples/zig/stereo_canonical.zig#groups -->
```zig
var mol = try zchem.parseSmiles(allocator, "C[C@H](O)[C@H](C)F |o1:1,3|", .{});
defer mol.deinit();

for (mol.stereo_groups.items) |group| {
    // group.kind: .abs, .@"or" or .@"and"; group.atoms: the centres
    try std.testing.expectEqual(zchem.StereoGroupKind.@"or", group.kind);
    try std.testing.expectEqual(@as(usize, 2), group.atoms.len);
}

// Writing it without .cx drops the group; with .cx it is kept.
const cx = try zchem.writeSmiles(allocator, &mol, .{ .cx = true });
defer allocator.free(cx);
```

RDKit equivalent: `mol.GetStereoGroups()`, `Chem.MolToCXSmiles`.

## SMILES dialects

RDKit and OpenSMILES disagree on one thing: a stereocentre with three
neighbours, a lone pair and exactly one ring-closure digit, such as a
sulfonium `C[S@+]1CCCC1C`. zchem follows OpenSMILES unless told otherwise.
For SMILES written by RDKit add `--smiles-dialect rdkit` to any command that
reads SMILES:

```console
$ echo 'C[S@+]1CCCC1C' | zchem canon
CC1[S@@+](C)CCC1
$ echo 'C[S@+]1CCCC1C' | zchem canon --smiles-dialect rdkit
CC1[S@+](C)CCC1
```

In the library it is `ParseOptions.smiles_dialect` (`.opensmiles` or
`.rdkit`):

<!-- zig: examples/zig/stereo_canonical.zig#dialect -->
```zig
const text = "C[S@+]1CCCC1C";
var as_opensmiles = try zchem.parseSmiles(allocator, text, .{});
defer as_opensmiles.deinit();
var as_rdkit = try zchem.parseSmiles(allocator, text, .{ .smiles_dialect = .rdkit });
defer as_rdkit.deinit();

const a = try zchem.writeSmiles(allocator, &as_opensmiles, .{});
defer allocator.free(a);
const b = try zchem.writeSmiles(allocator, &as_rdkit, .{});
defer allocator.free(b);
```

On the 49,540 SMILES of the Chemical Component Dictionary the only strings
read differently are the ones with a digit on such a centre; see
[docs/rdkit-differences.md](../rdkit-differences.md) for how that was
measured and for the other deliberate differences.
