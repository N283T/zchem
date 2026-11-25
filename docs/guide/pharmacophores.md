# Pharmacophores, feature maps and 3D fingerprints

A pharmacophore here is a set of chemical features (donor, acceptor,
aromatic ring, ...) with distances between them. zchem finds the features of
a molecule with RDKit's `BaseFeatures.fdef` (`zchem features`, see
[Substructure search](substructure-search.md)), matches pharmacophores to
the features of a conformer, scores conformers against a feature map, and
turns conformers into fingerprints.

The 3D commands read SD files. The examples here make their input with
`zchem embed --seed N` inside the command, so they run from SMILES; seeded
coordinates may differ from one platform to another, so the examples print
counts and rounded values, not coordinates.

## Match a pharmacophore in a conformer

`zchem pharm3d match --features Donor,Aromatic` looks for one molecule feature
of each family, in the order given. One line per record: the record number,
the name, the number of matches, and the matches separated by `|`; a match
lists `Family@atoms` for each feature (atoms numbered from 0, no two features
of a match share an atom). `--bounds I-J:LOW-HIGH` constrains the distance
in angstroms between pharmacophore features I and J (numbered from 0),
`--bounds2d` does the same in bonds with `--use-2d`, and `--no-3d` leaves out
the distances.

```console
$ echo 'Nc1ccccc1C(=O)O anthranilic_acid' | zchem embed --seed 3 -o conf.sdf
$ zchem pharm3d match --features Donor,Acceptor --no-3d conf.sdf
record	name	matches	assignments
1	anthranilic_acid	3	Donor@0 Acceptor@8|Donor@0 Acceptor@9|Donor@9 Acceptor@8
$ zchem pharm3d match --features Donor,Aromatic --bounds 0-1:3-8 conf.sdf
record	name	matches	assignments
1	anthranilic_acid	1	Donor@9 Aromatic@1,2,3,4,5,6
$ zchem pharm3d match --features Donor,Aromatic --bounds 0-1:1-2 conf.sdf
record	name	matches	assignments
1	anthranilic_acid	0	
$ zchem pharm3d match --features Donor,Acceptor --bounds2d 0-1:2-3 --use-2d --no-3d conf.sdf
record	name	matches	assignments
1	anthranilic_acid	1	Donor@9 Acceptor@8
```

`--limit N` stops after N matches per record and `--fdef FILE` replaces the
feature definitions. The command needs the coordinates of each record (the
conformer) unless `--no-3d` is given.

<!-- zig: examples/zig/pharm_basic.zig#pharm3d -->
```zig
var mol = try zchem.parseSmiles(allocator, "Nc1ccccc1C(=O)O", .{});
defer mol.deinit();
var conformer = try zchem.embed.embed(allocator, &mol, .{ .seed = 3 });
defer conformer.deinit();

var factory = try zchem.features.Factory.initBase(allocator);
defer factory.deinit();
var feats = try factory.features(allocator, &conformer, .{});
defer feats.deinit();

// A donor and an aromatic ring; the positions only name the families,
// the bounds say how far apart the features may be (angstroms).
const wanted = [_]zchem.pharm3d.Feature{
    .{ .family = "Donor", .pos = .{ 0, 0, 0 } },
    .{ .family = "Aromatic", .pos = .{ 0, 0, 0 } },
};
var p = try zchem.pharm3d.Pharmacophore.initUnbounded(allocator, &wanted);
defer p.deinit();
try p.setLowerBound(0, 1, 3.0);
try p.setUpperBound(0, 1, 8.0);

// Every assignment of molecule features to the pharmacophore's; each
// item holds, per pharmacophore feature, an index into feats.items.
var matches = try zchem.pharm3d.getAllPharmacophoreMatches(
    allocator,
    &conformer,
    feats.items,
    &p,
    .{ .limit = 10 },
);
defer matches.deinit();
```

`Pharmacophore.fromMolFeatures` builds a pharmacophore from the features of a
placed molecule, with its own distances as the bounds. Where RDKit checks a
combination against distance-geometry bounds, zchem checks the distances
between the feature positions against the bounds directly; the module header
of `src/pharm3d.zig` says how.

## Embed a molecule onto a pharmacophore

`zchem pharm3d embed` generates conformers of each SMILES line whose features
keep the pharmacophore's distances (RDKit's `EmbedPharmacophore`). The
features are assigned as `pharm3d match --no-3d` assigns them (the first
assignment whose bounds agree with the molecule's, or `--matches N` of
them; `--match 0,1,2;5` names the atoms instead); a feature of several atoms,
such as an aromatic ring, is placed at their centre. `--count N` makes N
attempts with the seeds `SEED + 10 * i`; each conformer is a record with the
fields `PHARM_MATCH`, `PHARM_ATTEMPT` and `PHARM_MAX_VIOLATION` (by how many
angstroms the farthest pair of feature centres misses its bounds). Here a
ring centre and a hydroxyl oxygen are held closer than the stretched-out
chain would put them:

```console
$ echo 'c1ccccc1CCCCO phenylbutanol' | zchem pharm3d embed --features Aromatic,Acceptor --bounds 0-1:3.9-4.6 --count 3 | awk '/<PHARM_MATCH>/ { getline; m = $0 } /<PHARM_MAX_VIOLATION>/ { getline; print m, ($1 < 0.05 ? "met" : "missed") }'
Aromatic@0,1,2,3,4,5 Acceptor@10 met
Aromatic@0,1,2,3,4,5 Acceptor@10 met
Aromatic@0,1,2,3,4,5 Acceptor@10 met
```

The conformers are optimized with UFF, the pharmacophore's distances held as
restraints; `--no-optimize` writes the distance-geometry coordinates, as
RDKit does, which miss the bounds by up to about a tenth of an angstrom. In
Zig, `zchem.pharm3d.embedPharmacophore` takes the atoms of each feature, and
`pharmacophoreBounds` gives the bounds matrix it embeds with.

## Feature maps

A feature map is a set of weighted feature points, each family with a radius
and a profile. `zchem featmap score` builds one from the features of every
record of a reference file (`--ref`), or reads one in RDKit's text format
(`--map`), and writes a score for each record of the probe file, as placed.
Each point contributes up to its weight, so a probe placed on its own
reference scores about the number of points; farther away it scores less.

```console
$ zchem featmap score --ref conf.sdf conf.sdf | awk -F'\t' 'NR > 1 { printf "%.0f\n", $3 }'
9
$ echo 'Nc1ccccc1C(=O)O probe' | zchem embed --seed 3 --conformers 6 --all -o probe.sdf
$ zchem featmap score --ref conf.sdf probe.sdf | awk -F'\t' 'NR > 1 { n += ($3 > 0) } END { print n, "of 6 probes overlap the map" }'
6 of 6 probes overlap the map
$ zchem featmap score --ref conf.sdf --family Donor,Acceptor --mode best --radius 1.5 conf.sdf | awk -F'\t' 'NR > 1 { printf "%.0f\n", $3 }'
4
```

`--mode all|closest|best`, `--radius`, `--width`, `--profile
gaussian|triangle|box` and `--weight` set the scoring. `featmap write`
prints the map in the text format, so it can be saved and read back with
`--map`, and `featmap merge` merges the points of one map or combines two
(`--map2`; RDKit's `MergeFeatPoints` and `CombineFeatMaps`).

```console
$ zchem featmap write --ref conf.sdf > conf.fm
$ grep -c 'pos=' conf.fm
9
$ zchem featmap score --map conf.fm conf.sdf | tail -1 | cut -f1,2
1	anthranilic_acid
$ zchem featmap merge --map conf.fm --metric overlap --tol 0.1 | grep -c 'pos='
7
```

<!-- zig: examples/zig/pharm_basic.zig#featmap -->
```zig
var map = zchem.featmap.FeatMap.init(allocator);
defer map.deinit();
// Every family that takes part needs its parameters before scoring.
for ([_][]const u8{ "Donor", "Acceptor", "Aromatic" }) |family| {
    try map.setParams(family, .{ .radius = 2.5, .width = 1.0 });
}
for (feats.items) |f| {
    if (zchem.featmap.pointFromFeature(f, 1.0)) |point| {
        map.addPoint(point) catch |err| switch (err) {
            error.UnknownFamily => {}, // a family without parameters
            else => return err,
        };
    }
}

// The probe: the same features, placed as they are.
var probe: std.ArrayList(zchem.featmap.Point) = .empty;
defer probe.deinit(allocator);
for (map.points.items) |point| try probe.append(allocator, point);

var score = try map.scoreFeats(allocator, probe.items);
defer score.deinit();
// score.total is the sum over the probe's features; score.feat_scores
// has one value per probe feature.
```

## Fingerprints of conformers

`zchem fp --type e3fp|gobbi3d|pharm3d|electroshape|atompair3d` writes one line per
record of an SD file: the fingerprint, a tab and the record name.

- `e3fp` is the 3D extended connectivity fingerprint of Axen et al.: the
  sorted bit identifiers (or `id:count` with `--format counts`), by default
  unfolded (2^32 bits; `--size N` folds it). Hydrogens are ignored.
- `gobbi3d` and `pharm3d` are the 2D pharmacophore fingerprints (`--type
  gobbi`, `--type pharm2d` in [Fingerprints and similarity](fingerprints-and-similarity.md))
  with the distances taken from the conformer; `--bins` sets the distance bins.
- `electroshape` is USR with the partial charge as a fourth dimension: 15
  numbers (`--charges gasteiger|mmff94`).
- `atompair3d` is the atom-pair fingerprint with the distance between the
  atoms in whole angstroms (RDKit's `use2D=False`): unfolded pair codes,
  or `code:count` with `--format counts`.

Consecutive records with the same name can be the conformers of one molecule
(as the `e3fp` package reads an SD file): `--first N` keeps the first N of
them, and `--conformers union` writes one line per molecule, the union of the
bit identifiers of its conformers (with `--format counts` their counts added
up). This works for every type except `electroshape`.

```console
$ zchem fp --type e3fp conf.sdf | awk -F'\t' '{ n = split($1, a, ","); print (n > 5 ? "many bits" : "few bits"), $2 }'
many bits anthranilic_acid
$ zchem fp --type electroshape conf.sdf | awk -F'\t' '{ n = split($1, a, ","); print n, "numbers" }'
15 numbers
$ zchem fp --type pharm3d conf.sdf | awk -F'\t' '{ print ($1 != "" ? "bits set" : "empty"), $2 }'
bits set anthranilic_acid
$ zchem fp --type gobbi3d conf.sdf | awk -F'\t' '{ print ($1 != "" ? "bits set" : "empty"), $2 }'
bits set anthranilic_acid
```

<!-- zig: examples/zig/pharm_basic.zig#fp3d -->
```zig
// E3FP: the sorted identifiers of the bits set (unfolded by default,
// or folded to .bits).
const ids = try zchem.fingerprint.e3fp.bitList(allocator, &conformer, .{});
defer allocator.free(ids);

// Electroshape: 15 numbers, USR with the partial charge as a fourth
// dimension. One charge per atom.
const charges = try zchem.gasteiger.charges(allocator, &conformer);
defer allocator.free(charges);
const shape = try zchem.fingerprint.electroshape.electroshape(allocator, &conformer, charges, .{});
```

Similarity between two such fingerprints is the Tanimoto of the bit sets for
the first three and `fingerprint.electroshape.score` for electroshape. The
shape descriptors USR and USRCAT (`zchem usr`) and the 3D descriptors are in
[3D](three-d.md) and [Descriptors](descriptors.md).
