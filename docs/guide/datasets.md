# Datasets

Preparing a set of molecules for modelling takes four steps that zchem has
commands for: clean and summarize the file (`dataset`), cut it into training,
validation and test sets (`split`), turn it into a matrix (`featurize`), and
move data between SD files and tables (`sdf`). None of this is RDKit
functionality as such; the parts it is built from (fingerprints, descriptors,
scaffolds, clustering) follow RDKit. The options in full, the file formats and
the validation are in [docs/dataset-tools.md](../dataset-tools.md).

All of these read a SMILES file with one molecule per line. The text after the
SMILES is kept with the line; where an option takes a column, 1 is the SMILES
and 2 the first field after it. When a line contains a TAB, its fields are
separated by TABs and an empty field keeps its place (as `zchem esol` and
`efficiency` read them); otherwise runs of blanks separate them. A line that
cannot be read is reported on standard error and left out, and the exit
status is 2. `dataset sort --column` and `dataset sample --method random`
do not read the molecules, so they keep every line.

The example files here are a small messy set, `dataset_messy.smi` (a sodium
salt, a stereoisomer pair, a duplicate, a line that is not SMILES, a mercury
compound), and `dataset_years.smi`.

## Clean up a dataset

`zchem dataset stats` summarizes a file: counts of molecules, duplicates and
charged molecules, the elements, the quantiles of descriptors (RDKit
descriptor names; default MolWt, HeavyAtomCount, MolLogP, TPSA, NumHDonors,
NumHAcceptors, NumRotatableBonds, RingCount, NumAromaticRings, FractionCSP3,
qed) and the Murcko scaffolds.

```console
$ zchem dataset stats --descriptors MolWt dataset_messy.smi 2>&1
counts	molecules	9
counts	parsed	8
counts	failed	1
counts	unique_smiles	7
counts	duplicate_lines	1
counts	duplicate_groups	1
counts	net_charged	0
element	C	8	61
element	O	7	19
element	Na	1	1
element	Cl	1	1
element	Hg	1	1
descriptor	MolWt	8	171.032625	46.069	78.28755000000001	138.12199999999999	191.14999999999998	206.28499999999997	235.40044999999998	251.078
scaffold	unique	1
scaffold	acyclic_molecules	2
scaffold	singletons	0
scaffold	largest	6	c1ccccc1
zchem dataset: line 7 cannot be read
```

`dedupe` finds duplicates by a key: `smiles` (canonical, with stereo; the
default), `nostereo` (without stereo and isotopes), `fragment` (largest
fragment), `parent` (largest
fragment, neutralized), `tautomer` (RDKit's tautomer hash) or `inchikey` (a
build with InChI). The policy says what happens to a group of duplicates:
`first` keeps its first line, `flag` keeps every line and adds the line
number of the group's first member and 0 or 1 (1 for a later member), and
`aggregate` writes one line per group with the numeric `--column` replaced by
the mean, median, minimum or maximum (`--agg`) of the group. `--tol X` drops
the groups whose values differ by more than X, `--rel` makes X a fraction of
the mean.

```console
$ zchem dataset dedupe --key nostereo --policy flag dataset_messy.smi 2>&1
CC(=O)Oc1ccccc1C(=O)O	aspirin	4.9	1	0
[Na+].CC(=O)Oc1ccccc1C(=O)[O-]	aspirin_sodium	5.1	2	0
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	ibuprofen	5.5	3	0
CC(C)Cc1ccc(cc1)C(C)C(=O)O	ibuprofen_flat	5.3	3	1
OC(=O)c1ccccc1O	salicylic_acid	3.8	5	0
OC(=O)c1ccccc1O	salicylic_acid_again	4.0	5	1
CCO	ethanol	1.0	8	0
C[Hg]Cl	methylmercury	6.0	9	0
zchem dataset: line 7 cannot be read
zchem dataset dedupe: 9 lines, 8 readable, 6 groups, 2 duplicates
$ zchem dataset dedupe --key parent --policy aggregate --column 3 --agg mean dataset_messy.smi 2>&1
CC(=O)Oc1ccccc1C(=O)O	aspirin	5
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	ibuprofen	5.5
CC(C)Cc1ccc(cc1)C(C)C(=O)O	ibuprofen_flat	5.3
OC(=O)c1ccccc1O	salicylic_acid	3.9
CCO	ethanol	1
C[Hg]Cl	methylmercury	6
zchem dataset: line 7 cannot be read
zchem dataset dedupe: 9 lines, 8 readable, 6 groups, 2 duplicates, 0 groups dropped for disagreeing values, 0 for having no value
```

`filter` keeps the lines that satisfy every condition: `--desc NAME=A:B`
(an RDKit descriptor, or `heavy` for heavy atoms; `A:`, `:B` or `A` also
work), `--elements` and `--exclude-elements`, `--smarts` and `--not-smarts`,
and `--catalog` (keep what matches none of the [filter
catalogs](substructure-search.md), or `--catalog-match` for what matches
one). `-v` inverts the whole filter. `sort` orders by a descriptor or a
numeric column (stable; lines without a value last) and `sample` picks `--n`
or `--frac` of the lines, at random or `--method diverse` (MaxMin on Morgan
fingerprints), in input order.

```console
$ zchem dataset filter --exclude-elements Hg --desc heavy=3: dataset_messy.smi 2>&1
CC(=O)Oc1ccccc1C(=O)O	aspirin	4.9
[Na+].CC(=O)Oc1ccccc1C(=O)[O-]	aspirin_sodium	5.1
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	ibuprofen	5.5
CC(C)Cc1ccc(cc1)C(C)C(=O)O	ibuprofen_flat	5.3
OC(=O)c1ccccc1O	salicylic_acid	3.8
OC(=O)c1ccccc1O	salicylic_acid_again	4.0
CCO	ethanol	1.0
zchem dataset: line 7 cannot be read
zchem dataset filter: kept 7 of 9 lines (1 unreadable)
$ zchem dataset sort --column 3 --reverse dataset_messy.smi 2>/dev/null | head -3
C[Hg]Cl	methylmercury	6.0
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	ibuprofen	5.5
CC(C)Cc1ccc(cc1)C(C)C(=O)O	ibuprofen_flat	5.3
$ zchem dataset sample --n 3 --method diverse drugs.smi
Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine
C[C@H](N)C(=O)O alanine
c1ccccc1 benzene
```

<!-- zig: examples/zig/datasets_basic.zig#dedupe -->
```zig
// The charge parent: the largest fragment, neutralized.
var models = try zchem.dataset.KeyModels.init(allocator, .parent);
defer models.deinit();

var salt = try zchem.parseSmiles(allocator, "[Na+].CC(=O)Oc1ccccc1C(=O)[O-]", .{});
defer salt.deinit();
var acid = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer acid.deinit();

const key_salt = try zchem.dataset.molKey(allocator, &models, .parent, &salt);
defer allocator.free(key_salt);
const key_acid = try zchem.dataset.molKey(allocator, &models, .parent, &acid);
defer allocator.free(key_acid);
const same = std.mem.eql(u8, key_salt, key_acid);
```

## Split into training, validation and test sets

`zchem split --method M` writes either files (`-o PREFIX` gives
`PREFIX.train.smi`, `PREFIX.valid.smi`, `PREFIX.test.smi`, or
`PREFIX.fold0.smi` and so on with `--folds K`) or every input line followed by
its set (`--assign FILE`, `-` for standard output). `--frac A,B,C` sets the
fractions (default 0.8,0.1,0.1) and `--seed` the random numbers.
A file to write that is the input, or the same file as another one to
write (`--assign result.test.smi -o result`), is refused before anything is
written.

| method | what stays together or is balanced |
|---|---|
| `random` | nothing: a seeded shuffle |
| `scaffold` | molecules with one Murcko scaffold (`--generic` for generic ones); the biggest groups go to training first |
| `scaffold-balanced` | the same, with the large groups spread over the sets |
| `cluster` | Butina clusters of Morgan fingerprints (`--cutoff` 0.4 on 1 - Tanimoto) |
| `stratified` | the distribution of a label or of the quantile bins of a number in `--column` |
| `time` | order by `--column`, numbers or dates (`YYYY`, `YYYY-MM`, `YYYY-MM-DD`): the lowest values train, the highest test |

```console
$ zchem split --method random --seed 1 --frac 0.5,0.5 --assign - drugs.smi
CC(=O)Oc1ccccc1C(=O)O aspirin	test
Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine	train
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O ibuprofen	test
CC(=O)Nc1ccc(O)cc1 paracetamol	test
C[C@H](N)C(=O)O alanine	train
OC(=O)c1ccccc1O salicylic_acid	train
c1ccccc1 benzene	train
CCO ethanol	test
zchem split: random, 8 molecules, train 4, test 4
$ zchem split --method scaffold --groups - --assign /dev/null drugs.smi
1	c1ccccc1
2	O=c1[nH]c(=O)c2[nH]cnc2[nH]1
3	c1ccccc1
4	c1ccccc1
5	
6	c1ccccc1
7	c1ccccc1
8	
zchem split: scaffold, 8 molecules, train 6, valid 2, test 0
$ zchem split --method time --column 3 --frac 0.5,0.25,0.25 --assign - dataset_years.smi
CC(=O)Oc1ccccc1C(=O)O	aspirin	1897	valid
Cn1cnc2c1c(=O)n(C)c(=O)n2C	caffeine	1820	train
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	ibuprofen	1961	test
CC(=O)Nc1ccc(O)cc1	paracetamol	1877	valid
OC(=O)c1ccccc1O	salicylic_acid	1838	train
CCO	ethanol	1000	train
zchem split: time, 6 molecules, train 3, valid 2, test 1
$ printf 'CCO\ta\t1\nCCC\t\t3\nCCCC\tb\t2\nCCCCC\tc\t4\n' | zchem split --method time --column 3 --frac 0.5,0.5 --assign -
CCO	a	1	train
CCC		3	test
CCCC	b	2	train
CCCCC	c	4	test
zchem split: time, 4 molecules, train 2, test 2
$ zchem split --method cluster --cutoff 0.6 --folds 2 --assign - drugs.smi
CC(=O)Oc1ccccc1C(=O)O aspirin	0
Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine	0
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O ibuprofen	1
CC(=O)Nc1ccc(O)cc1 paracetamol	1
C[C@H](N)C(=O)O alanine	1
OC(=O)c1ccccc1O salicylic_acid	0
c1ccccc1 benzene	1
CCO ethanol	0
zchem split: cluster, 8 molecules, fold0 4, fold1 4
```

`--groups FILE` writes the group of every line (its scaffold SMILES, or for a
cluster its smallest member), which is the way to see why a split looks the
way it does. A scaffold split keeps every group in one set, so a small file with one
dominant scaffold gives lopsided sets, as in the second example above (benzene
rings in five of eight molecules; no test set at all).

<!-- zig: examples/zig/datasets_basic.zig#split -->
```zig
// The identity of each item (here its position) and, for the scaffold
// methods, its group number. Items of one group stay together.
const keys = [_][]const u8{ "a", "b", "c", "d", "e", "f", "g", "h" };
const groups = [_]u32{ 0, 0, 0, 1, 1, 2, 3, 4 };
const group_keys = [_][]const u8{ "c1ccccc1", "c1ccncc1", "C1CCCCC1", "", "C1CC1" };

const sets = try zchem.dataset_split.assign(
    allocator,
    .{ .keys = &keys, .groups = &groups, .group_keys = &group_keys },
    .{ .method = .scaffold, .fractions = &.{ 0.6, 0.2, 0.2 } },
);
defer allocator.free(sets);
// sets[i] is 0 (train), 1 (valid) or 2 (test) for items[i].
```

## Featurize into a matrix

`zchem featurize --spec SPEC -o OUT` computes features for every line and
writes a matrix with one row per input line, in input order for any number of
threads. A spec lists blocks separated by `;`: `morgan[:radius=,size=,counts,features,chirality]`,
`rdkitfp`, `pattern`, `atompair`, `torsion`, `maccs`, `mqn`, `erg`, `rdkit217`,
`desc` and `mordred`. The format follows the extension of the output (`.npy`,
`.csv`, `.tsv`, `.bin`); `--dtype f32|f64|u8|packed` sets the element type,
`--names FILE` writes the column names, `--skip-header` skips a first line.
A line that cannot be read gives a row of NaN and is listed as a failure.

```console
$ zchem featurize --spec 'morgan:radius=2,size=64;maccs' -o drugs.csv drugs.smi
$ head -1 drugs.csv | tr ',' '\n' | sed -n '1,3p;65,66p;$p'
name
morgan2_0
morgan2_1
morgan2_63
maccs_0
maccs_166
$ awk -F, 'NR > 1 { print $1, NF }' drugs.csv | head -3
aspirin 232
caffeine 232
ibuprofen 232
$ zchem featurize --spec mqn --names mqn.txt -o mqn.tsv drugs.smi
$ wc -l < mqn.txt | tr -d ' '
42
$ zchem featurize --spec 'morgan:size=64' -o drugs.npy drugs.smi
$ ls drugs.*
drugs.csv
drugs.json
drugs.npy
drugs.rows.tsv
drugs.sdf
drugs.smi
drugs.valid.npy
```

A `.npy` output comes with sidecar files: a `.json` with the shape and the
column names, `.rows.tsv` with the row names and status, and `.valid.npy` with
one byte per row. NumPy reads the matrix with `numpy.load`. A row of
`.rows.tsv` always has four tab-separated fields (`row`, `name`, `status`,
`smiles`): a tab inside a name is written as a space, and `row` is the
zero-based line of the input, where the name stands as it was. None of
these files may be the input file; the command checks that before it
writes anything.

<!-- zig: examples/zig/datasets_basic.zig#featurize -->
```zig
var spec = try zchem.featurize.Spec.parse(allocator, "morgan:radius=2,size=64;maccs", null);
defer spec.deinit();
// The featurizer holds the compiled models (MACCS patterns here); it is
// read-only after creation, so threads can share it.
const featurizer = try zchem.featurize.Featurizer.create(allocator, spec);
defer featurizer.destroy();

var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer mol.deinit();

const row = try allocator.alloc(f64, spec.columns());
defer allocator.free(row);
// Scratch memory is not freed by compute: give it an arena and reset
// it between molecules.
var scratch = std.heap.ArenaAllocator.init(allocator);
defer scratch.deinit();
try featurizer.compute(scratch.allocator(), &mol, row); // 64 + 167 numbers
```

## SD files and tables

`zchem sdf` moves between SD files and tab-separated tables without reading
the molecules more than it must.

- `sdf fields FILE` lists the data fields and how many records have each.
- `sdf to-table [--fields A,B]` writes a table: `smiles`, `name` (the first
  line of the Molfile) and the fields.
- `sdf from-table --smiles-column C [--name-column C] [--coords 2d|3d|none]`
  writes an SD file from a table with a header line; the other columns become
  data fields (empty values are left out).
- `sdf split --records N -o PREFIX` cuts a file into files of N records,
  copying the records as text (`PREFIX_0001.sdf`, ...).

```console
$ zchem sdf from-table --smiles-column smiles --name-column name assays.tsv -o assays.sdf
$ zchem sdf fields assays.sdf
pic50	4
target	5
records	5
$ zchem sdf to-table --fields pic50,target assays.sdf | cut -f2-
name	pic50	target
aspirin	4.9	COX1
ibuprofen	5.5	COX1
dexibuprofen_mirror	5.1	COX1
paracetamol		COX2
caffeine	3.2	ADORA2A
$ zchem sdf split --records 2 -o part assays.sdf
zchem sdf: 5 records in 3 files
$ ls part_*
part_0001.sdf
part_0002.sdf
part_0003.sdf
```

For SD files in general (reading, writing, `convert`) see [Reading and
writing molecules](reading-and-writing.md).
