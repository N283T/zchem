# Fingerprints and similarity

zchem writes the fingerprint types RDKit has, plus a few more, and compares
them with the usual similarity measures. For large collections it can keep
fingerprints in an index file and search it. Picking a diverse subset and
clustering are here too.

The Morgan, atom-pair, torsion, pattern, RDKit, MACCS and the other bit
fingerprints are checked bit for bit against RDKit; the cases where they
differ (mostly metal complexes) are in the README's validation section and in
[rdkit-differences.md](../rdkit-differences.md).

## Write fingerprints

`zchem fp` writes a fingerprint per molecule: Morgan with radius 2 and 2048
bits by default, as a hexadecimal string with bit 0 first. `--format bits`
lists the set bits and `--format counts` writes the unfolded counts as
`CODE:COUNT`.

```console
$ zchem fp --size 64 drugs.smi | head -3
a72dc30092808432	aspirin
0b84030893341807	caffeine
3284630e9202d02c	ibuprofen
$ zchem fp --size 64 --format bits drugs.smi | head -3
0,1,2,5,7,8,10,11,13,16,17,22,23,33,36,39,47,50,55,57,60,61	aspirin
0,1,3,10,15,16,17,27,32,33,36,39,42,44,45,51,52,56,57,58	caffeine
1,4,5,10,15,16,17,21,22,25,26,27,33,36,39,41,52,54,55,58,59,61	ibuprofen
$ zchem fp --format counts drugs.smi | sed -n 8p
864662311:1,1535166686:1,2245384272:1,2246728737:1,3542456614:1,4018048386:1	ethanol
```

`--radius N`, `--features` (feature Morgan, FCFP) and `--chirality` change
what Morgan hashes. The fingerprint types, chosen with `--type`:

| `--type` | what it is | RDKit |
|---|---|---|
| `morgan` (default) | circular environments | `GetMorganGenerator` |
| `pattern` | substructure screening | `PatternFingerprint` |
| `rdkit` | hashed subgraphs of 1 to 7 bonds | `RDKFingerprint` |
| `maccs` | the 167 MACCS keys | `MACCSkeys` |
| `atompair` | atom pairs with distance | `GetAtomPairGenerator` |
| `torsion` | topological torsions | `GetTopologicalTorsionGenerator` |
| `layered` | subgraphs in six layers of detail | `LayeredFingerprint` |
| `erg` | extended reduced graph, 315 numbers | `rdReducedGraphs` |
| `gobbi`, `pharm2d` | 2D pharmacophores, sparse bit ids | `Pharm2D` |
| `mhfp`, `secfp` | MinHash of SMILES shingles | `rdMHFPFingerprint` |

`--no-count-simulation` gives atom pairs and torsions one bit per feature
instead of RDKit's default of four bits for 1, 2, 4 and 8 occurrences.

```console
$ zchem fp --type maccs --format bits drugs.smi | sed -n 8p
82,109,114,139,153,155,157,160,164	ethanol
$ zchem fp --type atompair --size 128 --format bits drugs.smi | sed -n 8p
60,124,125	ethanol
$ zchem fp --type erg drugs.smi | sed -n 1p | cut -c1-50
0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.3,1,0.6,1,0.6,1,0.
```

In Zig the size of a bit vector is a comptime parameter, and the types
that need compiled patterns (`maccs`, `pattern`) have a `Generator` to
build once:

<!-- zig: examples/zig/fp_basic.zig#types -->
```zig
const rdkit = try zchem.fingerprint.rdkit.bitVector(2048, allocator, &mol, .{});
const pairs = try zchem.fingerprint.atom_pair.bitVector(2048, allocator, &mol, .{});
const torsions = try zchem.fingerprint.torsion.bitVector(2048, allocator, &mol, .{});

// MACCS keys and the pattern fingerprint hold compiled patterns.
var maccs_generator = try zchem.fingerprint.maccs.Generator.init(allocator);
defer maccs_generator.deinit();
const keys = try maccs_generator.bits(allocator, &mol);
```

<!-- zig: examples/zig/fp_basic.zig#variants -->
```zig
var mol = try zchem.parseSmiles(allocator, "C[C@H](N)C(=O)O", .{});
defer mol.deinit();

// FCFP4 with stereo.
const fcfp = try zchem.fingerprint.morganBitVector(2048, allocator, &mol, .{ .features = true, .include_chirality = true });

// Unfolded counts: no bit collisions.
var counts = try zchem.fingerprint.morganCounts(allocator, &mol, .{ .radius = 2 });
defer counts.deinit();
const self_similarity = counts.tanimoto(counts);
```

RDKit equivalent: `rdFingerprintGenerator.GetMorganGenerator(radius=2,
fpSize=2048).GetFingerprint(mol)` and the generators of the same family.

## Compare molecules

`zchem sim QUERY FILE` writes the similarity of each molecule to the query
(Morgan bits by default; `--type` and the other fingerprint options as for
`fp`, for every type with a bit vector, and `--counts` for unfolded counts),
then a tab, the input SMILES and the name.
Tanimoto is the default.

```console
$ zchem sim 'OC(=O)c1ccccc1O' drugs.smi | head -3
0.4483	CC(=O)Oc1ccccc1C(=O)O	aspirin
0.0750	Cn1cnc2c1c(=O)n(C)c(=O)n2C	caffeine
0.1944	CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	ibuprofen
$ zchem sim --dice 'OC(=O)c1ccccc1O' drugs.smi | head -3
0.6190	CC(=O)Oc1ccccc1C(=O)O	aspirin
0.1395	Cn1cnc2c1c(=O)n(C)c(=O)n2C	caffeine
0.3256	CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	ibuprofen
$ zchem sim --tversky 0.9,0.1 'OC(=O)c1ccccc1O' drugs.smi | head -3
0.6989	CC(=O)Oc1ccccc1C(=O)O	aspirin
0.1604	Cn1cnc2c1c(=O)n(C)c(=O)n2C	caffeine
0.3743	CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	ibuprofen
$ zchem sim --metric cosine --digits 3 'OC(=O)c1ccccc1O' drugs.smi | head -3
0.625	CC(=O)Oc1ccccc1C(=O)O	aspirin
0.141	Cn1cnc2c1c(=O)n(C)c(=O)n2C	caffeine
0.330	CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	ibuprofen
$ zchem sim --counts 'OC(=O)c1ccccc1O' drugs.smi | head -3
0.5122	CC(=O)Oc1ccccc1C(=O)O	aspirin
0.0667	Cn1cnc2c1c(=O)n(C)c(=O)n2C	caffeine
0.2407	CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	ibuprofen
```

`--metric` takes tanimoto, dice, cosine, sokal, russel, kulczynski,
mcconnaughey and braun-blanquet (RDKit's `DataStructs` definitions);
`--tversky A,B` weighs the query's bits by A and the molecule's by B;
`--counts` compares unfolded counts (Tanimoto and Dice only).

<!-- zig: examples/zig/fp_basic.zig#morgan -->
```zig
var aspirin = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer aspirin.deinit();
var salicylic = try zchem.parseSmiles(allocator, "OC(=O)c1ccccc1O", .{});
defer salicylic.deinit();

// The number of bits is a comptime parameter of the vector type.
const a = try zchem.fingerprint.morganBitVector(2048, allocator, &aspirin, .{ .radius = 2 });
const b = try zchem.fingerprint.morganBitVector(2048, allocator, &salicylic, .{ .radius = 2 });

const tanimoto = a.tanimoto(&b);
const dice = a.dice(&b);
const tversky = a.tversky(&b, 0.9, 0.1);
```

When the user picks the measure, `fingerprint.Metric` names them all (except
Tversky, which needs its weights):

<!-- zig: examples/zig/fp_basic.zig#metric -->
```zig
const a = try zchem.fingerprint.morganBitVector(1024, allocator, &mol, .{});
const b = try zchem.fingerprint.morganBitVector(1024, allocator, &other, .{});

const metric: zchem.fingerprint.Metric = .cosine;
const similarity = metric.of(&a.words, &b.words, 1024);
```

RDKit equivalent: `DataStructs.TanimotoSimilarity`, `DiceSimilarity`,
`TverskySimilarity`, `FingerprintSimilarity(..., metric=...)`.

## Pick a diverse subset and cluster

`zchem pick` runs the MaxMin picker on Morgan fingerprints with distance
1 - Tanimoto and writes the line number and the input line of each pick, in
pick order. The first pick is random (`--seed`, default 0) unless `--first`
gives line numbers. `zchem cluster` does Butina clustering: one line per
cluster with the line numbers of its members, the centroid first.

```console
$ zchem pick --n 3 --seed 1 drugs.smi
4	CC(=O)Nc1ccc(O)cc1 paracetamol
7	c1ccccc1 benzene
8	CCO ethanol
$ zchem pick --n 3 --first 1 drugs.smi
1	CC(=O)Oc1ccccc1C(=O)O aspirin
2	Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine
8	CCO ethanol
$ zchem cluster --cutoff 0.7 drugs.smi
6 1
8
7
5
4
3
2
```

<!-- zig: examples/zig/fp_collections.zig#diversity -->
```zig
const set: zchem.diversity.BitVectors = .{
    .n_words = zchem.fingerprint.wordCount(2048),
    .words = words,
};
// The distance is 1 - Tanimoto between two vectors of the set.
const distance = zchem.diversity.Distance.tanimoto(&set);

// MaxMin picking: three of the six, starting from item 0.
const picks = try zchem.diversity.maxMinPick(allocator, distance, 6, 3, .{ .first_picks = &.{0} });
defer allocator.free(picks);

// Butina clustering: molecules at most 0.7 apart are neighbours.
var clusters = try zchem.diversity.butina(allocator, 6, distance, 0.7, .{});
defer clusters.deinit();
// clusters.get(i) lists the members of cluster i, the centroid first.
```

Both agree with RDKit's `LazyBitVectorPick` and `Butina.ClusterData` on the
comparison in the README. `Distance` is a function pointer plus context, so
any distance works; `diversity.condensedDistances` gives the condensed matrix
RDKit's `Butina` takes.

## Search a large collection

A fingerprint index (format and algorithms in [fpindex.md](../fpindex.md))
keeps the fingerprints of a SMILES file sorted by popcount in a
memory-mapped file. Threshold and k-nearest searches by Tanimoto, Dice or
Tversky skip most of the file with popcount bounds.

`index build` reports its line counts and timing on standard error.

```console
$ zchem index build drugs.smi -o drugs.zfp 2>/dev/null
$ zchem index info drugs.zfp
format	ZCHEMFPI version 1
fingerprint	morgan bits=2048 radius=2
entries	8
smiles	stored
smiles_dialect	opensmiles
file_size	19136
popcount	min 3 max 25 mean 16.63
$ zchem index search drugs.zfp --query 'OC(=O)c1ccccc1O' --threshold 0.4 --smiles
query	query_id	target	target_id	score	smiles
1	OC(=O)c1ccccc1O	6	salicylic_acid	1	OC(=O)c1ccccc1O
1	OC(=O)c1ccccc1O	1	aspirin	0.4482758620689655	CC(=O)Oc1ccccc1C(=O)O
$ zchem index search drugs.zfp --query 'OC(=O)c1ccccc1O' --k 3 --metric dice
query	query_id	target	target_id	score
1	OC(=O)c1ccccc1O	6	salicylic_acid	1
1	OC(=O)c1ccccc1O	1	aspirin	0.6190476190476191
1	OC(=O)c1ccccc1O	4	paracetamol	0.3684210526315789
```

`index build` takes `--type` (morgan, rdkit, pattern, maccs, atompair,
torsion or layered), `--radius`, `--size`, `--features`, `--chirality`,
`--no-count-simulation` and `--threads N`. A search writes one line per hit,
best first: query line, query id, target line, target id and score. With
`--queries FILE` many queries run together, and `--threads` spreads them
over cores.

An index built with `--type pattern` also answers substructure queries: the
pattern fingerprint screens, then the stored SMILES are matched.

```console
$ zchem index build drugs.smi -o pattern.zfp --type pattern 2>/dev/null
$ zchem index search pattern.zfp --query 'c1ccccc1[OX2H]' --substructure
query	query_id	target	target_id
1	c1ccccc1[OX2H]	4	paracetamol
1	c1ccccc1[OX2H]	6	salicylic_acid
```

<!-- zig: examples/zig/fp_collections.zig#index -->
```zig
// The input is the same text the command line reads: a SMILES and an
// identifier on each line.
var input: std.Io.Reader = .fixed(
    \\CC(=O)Oc1ccccc1C(=O)O aspirin
    \\OC(=O)c1ccccc1O salicylic_acid
    \\CC(=O)Nc1ccc(O)cc1 paracetamol
    \\c1ccccc1 benzene
    \\
);
var log: std.Io.Writer.Allocating = .init(allocator);
defer log.deinit();
var report: zchem.fpindex.BuildReport = .{};
try zchem.fpindex.build(allocator, std.testing.io, &input, tmp.dir, "drugs.zfp", .{
    .spec = .{ .kind = .morgan, .radius = 2, .n_bits = 2048 },
}, &log.writer, &report);

var index = try zchem.fpindex.Index.open(std.testing.io, tmp.dir, "drugs.zfp");
defer index.close();

// The query is a fingerprint made with the index's own parameters.
var generator = try zchem.fpindex.Generator.init(allocator, index.spec);
defer generator.deinit();
var query_mol = try zchem.parseSmiles(allocator, "OC(=O)c1ccccc1O", .{});
defer query_mol.deinit();
const query = try allocator.alloc(u64, index.spec.words());
defer allocator.free(query);
try generator.compute(allocator, &query_mol, query);

const hits = try zchem.fpindex.search(&index, allocator, query, .{ .threshold = 0.4 });
defer allocator.free(hits);
// Best first; hit.entry is an entry of the index, index.id(hit.entry)
// the identifier from the input line.
```

Timings on one million molecules are in the README's performance section
(reproduce them with `scripts/bench_index.py`); a single query in its own
process takes mostly the time to open the index.

`zchem index info FILE --verify` checks every fingerprint of a file against
its popcount bin.
