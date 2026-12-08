# Dataset tools

A small toolkit for preparing molecule datasets: featurization into matrices
(`zchem featurize`, `zchem.featurize`), splits (`zchem split`,
`zchem.dataset_split`), cleaning (`zchem dataset`) and SD file utilities
(`zchem sdf`). None of it is RDKit functionality; the pieces it is built from
(fingerprints, descriptors, scaffolds, clustering) follow RDKit. Validation:
`uv run scripts/compare_dataset_tools.py` (see the end of this file).

The featurizer and the splits are also in the C interface
(`zchem_featurizer_*`, `zchem_split`), the Python package
(`zchem.Featurizer`, `zchem.split`) and the WebAssembly module
(`Featurizer`, `split`). There a molecule is identified by its canonical
SMILES and the `groups` and `stratified` methods take a label per molecule;
the clustering and the column handling described below are the command
line's.

Input files are SMILES files: one molecule per line, the text after the
SMILES (separated by white space) is the name and, for the tools that take a
column, further fields. Column 1 is the SMILES. When a line contains a TAB,
its fields are separated by TABs and an empty field counts (`CCC<TAB><TAB>3`
has `3` in column 3); otherwise they are separated by runs of blanks.
CXSMILES blocks are read. `-` or no file is standard
input.

## featurize

```
zchem featurize --spec "morgan:radius=2,size=2048;rdkit217" -o X.npy [--names names.txt]
                [--threads N] [--dtype f32|f64|u8|packed] [--format npy|csv|tsv|bin] FILE.smi
```

One row per input line, in input order for any number of threads (the output
bytes do not depend on `--threads`; the default is one thread per CPU).
Memory is bounded by a chunk of lines, not by the file: rows are written as
they are computed and the `.npy` header is rewritten with the row count at the
end.

### Spec grammar

```
spec   = block { ";" block }
block  = name [ ":" param { "," param } ]
param  = key "=" value | flag
```

White space around names and parameters is ignored; the columns of a row are
the blocks side by side in the order given. Flags are `counts`, or
`counts=false`.

| block | columns | parameters (defaults first) |
|---|---|---|
| `morgan` | `size` | `radius=2`, `size=2048`, `counts` (counts folded as RDKit's `GetCountFingerprint`, otherwise bits), `features` (FCFP), `chirality` |
| `rdkitfp` | `size` | `size=2048` (RDKit's hashed-subgraph fingerprint) |
| `pattern` | `size` | `size=2048` |
| `atompair`, `torsion` | `size` | `size=2048`, `counts` (hashed counts), `chirality`; bits use count simulation like RDKit's bit vectors |
| `maccs` | 167 | (bit 0 is always 0, as in RDKit) |
| `mqn` | 42 | |
| `erg` | 315 | |
| `rdkit217` (alias `descriptors`) | 217 | RDKit's `Descriptors._descList` |
| `desc` | 89 | the numeric columns of `zchem desc` |
| `mordred` | 1613 | mordred's 2D descriptors |

Column names: the descriptor's own name for `rdkit217`, `desc` and `mordred`;
`PREFIX_i` otherwise, with `PREFIX` `morgan2`, `fmorgan2` (features), a `c`
appended for counts (`morgan2c`), `rdkitfp`, `pattern`, `atompair`,
`atompairc`, `torsion`, `torsionc`, `maccs`, `mqn`, `erg`, and `i` counting
from 0 within the block. A descriptor that cannot be computed is NaN.

### Output

`--dtype`: `f32` (default), `f64`, `u8` (one byte per column, 0 or 1) or
`packed` (8 columns to a byte, column `i` in bit `i % 8` of byte `i / 8`, as
`numpy.unpackbits(..., bitorder="little")`; a row is padded to a whole byte).
`u8` and `packed` need a spec of bit fingerprints only (`morgan` without
`counts`, `rdkitfp`, `pattern`, `atompair`, `torsion` without `counts`,
`maccs`).

Formats, by the extension of `-o` or `--format`:

- `npy`: NumPy format 1.0, C order, little endian, a 128-byte header. The
  matrix has shape `(rows, columns)` (`(rows, ceil(columns / 8))` for
  `packed`).
- `bin`: the same bytes without the header. The shape and dtype are in the
  sidecar `.json`.
- `csv`, `tsv`: a header line `name,col1,...`, then the row's name (the text
  after the SMILES, else the line number) and the values; failed rows are
  empty fields. Written to standard output without `-o`.

Failures: a line that cannot be parsed, or a blank line, gives a row of NaN
(zeros for `u8` and `packed`), is reported in the summary on standard error
and makes the exit status 2. For `npy` and `bin` output, files next to the
output (its path without the extension, then):

- `.json`: `format` (`zchem-featurize-1`), `spec`, `file`, `order`,
  `byte_order`, `dtype`, `packed_bits`, `shape`, `columns_count`,
  `rows_file`, `valid_file`, `failures_count`, `failures` (zero-based row
  numbers) and `columns` (the names). `file`, `rows_file` and `valid_file`
  are the names of the matrix as given to `-o` and of the two other
  sidecars, without their directory (they are next to the `.json`).
- `.rows.tsv`: `row`, `name`, `status` (`ok` or the error), `smiles` for every
  row. Every line has these four tab-separated fields: a tab (or carriage
  return) inside a name, or inside a CXSMILES block, is written as a space,
  as the `csv` and `tsv` formats and `sdf to-table` write names. Where the
  exact text matters, `row` finds it: it is the zero-based number of the
  line in the input (not counting the line `--skip-header` skips), whose
  text after the SMILES is the name; a row without a name has its one-based
  line number as `name`.
- `.valid.npy` or `.valid.bin`: the validity mask, one byte per row (1 for a
  valid row; `.npy` has dtype bool).

`--names FILE` writes the column names one per line. `--skip-header` ignores
the first line of the input.

The output, the `--names` file and the sidecars are checked before any of
them is created: the command stops if one of them is the input file (the
same path or another name of the file, such as a link), or if two of them
are the same file, as `-o x.npy --names x.json` would be.

Library: `zchem.featurize.Spec.parse`, `Featurizer.create` and
`Featurizer.compute(allocator, mol, row)` (one `f64` row; the caller
encodes it with `writeRow`), `npyHeader`.

## split

```
zchem split --method scaffold --frac 0.8,0.1,0.1 [--seed S] [--column N] FILE.smi -o PREFIX
zchem split --method cluster --folds 5 --assign out.tsv FILE.smi
```

`-o PREFIX` writes `PREFIX.train.smi`, `PREFIX.valid.smi` and
`PREFIX.test.smi` (two fractions: train and test; with `--folds K`:
`PREFIX.fold0.smi` ... where each file is one fold): the input lines, as they
are, in input order. `--assign FILE` writes every input line with a last
column holding the set (`train`, `valid`, `test`), or the fold number; lines
that cannot be read get `-` and the exit status is 2. `--groups FILE` writes
the group (scaffold or cluster) of every line. Fractions must add up to 1.

Every method is deterministic for a given seed. The keys of the molecules are
their canonical SMILES, so the result does not depend on the order of the
atoms of the input SMILES, and where a method needs an order of its own it
uses the key, never the line number. The methods:

- `random`: molecules ordered by a hash (Wyhash) of the seed and the
  canonical SMILES, cut by the fractions (`round(f0 n)`, `round((f0 + f1) n)`).
  Independent of the order of the lines; identical molecules (equal keys) are
  the one exception, because ties are broken by line number.
- `scaffold`: the Bemis-Murcko scaffold of each molecule (Bemis and Murcko,
  J. Med. Chem. 39, 2887, 1996; the canonical SMILES of the Murcko scaffold
  without stereo; molecules without a ring share the empty scaffold;
  `--generic` uses the generic scaffold, every atom carbon and every bond
  single). Groups are sorted by size, largest first, ties by the scaffold
  SMILES (`--groups` shows it), and assigned in that order: to the training
  set unless it would grow beyond `f0 n`, else to the validation set unless
  training plus validation would grow beyond `(f0 + f1) n`, else to the test
  set. This is DeepChem's `ScaffoldSplitter` rule (Ramsundar et al., *Deep
  Learning for the Life Sciences*, 2019; used for MoleculeNet by Wu et al.,
  Chem. Sci. 9, 513, 2018). Where DeepChem breaks ties between groups of equal
  size by first appearance in the file, zchem uses the scaffold text, which
  makes the split independent of the order of the lines. A tiny offset (1e-9)
  is added to the cut sizes so that 0.7 + 0.2 of 100 is 90, not
  89.99999999999999. Whole groups are assigned, so the sizes of the sets
  are met to within one group.
- `scaffold-balanced`: Chemprop's `scaffold_balanced` (Yang et al., J. Chem.
  Inf. Model. 59, 3370, 2019): groups larger than half the validation or test
  size come first, then the others, each part in a random order (seeded, from
  the groups sorted by scaffold SMILES); a group goes to the first set that
  has room (sizes are `floor(f n)`), else to the test set. Depends on
  `--seed`.
- `cluster`: Butina clustering (Butina, J. Chem. Inf. Comput. Sci. 39, 747,
  1999; RDKit's algorithm) on Morgan fingerprints (`--radius`, `--size`),
  distance `1 - Tanimoto`, `--cutoff` (default 0.4); clusters are whole
  groups assigned as for `scaffold`, the cluster's text being its smallest
  member SMILES. The molecules are taken in the order of their canonical
  SMILES before clustering, so the clusters do not depend on the order of the
  lines (RDKit's tie-breaking depends on the index; here the index is the
  canonical order). Memory and time are quadratic in the number of molecules:
  suitable up to some tens of thousands.
- `stratified`: every class of the column `--column N` is divided by the
  fractions on its own, molecules ordered by the hash as in `random` and a
  per-class offset spreading the rounding, so a class of `m` molecules puts
  `f m` (up to one molecule) in each set. The column is a label, or a number:
  numbers with more than 20 distinct values (and no `--classes`) are cut into
  `--bins` (10) quantile bins (the edges are the values at positions
  `k n / bins` of the sorted list; equal values share a bin).
- `time`: molecules ordered by the column `--column N` (numbers, or dates
  `YYYY`, `YYYY-MM`, `YYYY-MM-DD`; ties by the random hash), the oldest to
  training, then validation, then test (see Sheridan, J. Chem. Inf. Model. 53,
  783, 2013, for the case for time splits). The column holds a number on
  every line or a date on every line. A date has a four-digit year, `-`, `/`
  or `.` between its parts (the same one twice) and must be a day of the
  calendar: `2024-99-01` and `2023-02-29` are refused. A full date may be
  followed by `T` or a blank and a time (`hh:mm`, `hh:mm:ss`,
  `hh:mm:ss.fff`, with or without a final `Z`), which orders the molecules
  of one day; a time zone offset is not read. A value that is neither stops
  the command with its line number, before anything is written.

The files a split writes (`--groups`, the `PREFIX.*.smi` files of `-o`,
`--assign`) are checked before the input is read: none may be the input
file, and no two the same file (the same path written differently, or a
symbolic or hard link), since the one written later would replace the
other.

k-fold (`--folds K`, 2 to 255; not for `time`): `random` deals the hash
order round-robin; `scaffold`, `scaffold-balanced` and `cluster` put each
group, largest first, into the fold that has fewest molecules so far (ties:
the lowest fold), as scikit-learn's `GroupKFold` does; `stratified` deals each
class round-robin from a per-class start. Fold sizes differ by at most one
molecule (random, stratified) or one group.

Library: `zchem.dataset_split.assign(allocator, items, options)` takes the
keys (and group numbers, classes or values) and returns the set or fold of
every item; `scaffoldKey`, `groupLabels` and `quantileBins` build the inputs.

## dataset

```
zchem dataset dedupe [--key K] [--policy first|flag|aggregate] [--column N --agg A --tol X [--rel]] FILE.smi
zchem dataset filter [--desc NAME=A:B ...] [--elements C,N,O] [--smarts S] [--catalog pains] FILE.smi
zchem dataset sort (--by NAME | --column N) [--reverse] FILE.smi
zchem dataset sample (--n N | --frac F) [--method random|diverse] [--seed S] FILE.smi
zchem dataset stats FILE.smi
```

All of them read the whole file, work on `--threads` threads (default: one
per CPU), keep the text after the SMILES of each line, write to `-o FILE` or
standard output, report lines that cannot be read on standard error and end
with exit status 2 if there were any. `sort --column` and `sample --method
random` do not read the molecules: they keep every line.

**dedupe** keys (`--key`): `smiles` (canonical with stereo), `nostereo`
(canonical without stereo and without isotopes, RDKit's
`isomericSmiles=False`: `[13CH3]O` and `CO` are duplicates),
`inchikey` (only when zchem was built with `-Dinchi=PATH`), `tautomer`
(RDKit's `HetAtomTautomerv2` molecular hash, which merges tautomers that move
mobile hydrogens between heteroatoms, not keto-enol), `parent` (RDKit's
`Uncharger` applied to the `LargestFragmentChooser` result: salts and
charged forms), `fragment` (the largest fragment). Policies: `first` keeps
the first line of every group; `flag` keeps every line and appends two
columns, the line number of the group's first member and 0 or 1 (1 for a
later member); `aggregate` writes one line per group, the first member's, with
the numeric column `--column N` replaced by the mean (default), median,
minimum or maximum of the group's values; with `--tol X` groups whose values
span more than `X` (or `X` times the mean absolute value with `--rel`) are
dropped. Lines whose value is not a number do not take part; a group without
a value is dropped.

**filter** keeps the lines that satisfy all of: `--desc NAME=RANGE` (an
RDKit descriptor of `zchem desc --rdkit`, or `heavy` for the heavy atom
count; `A:B`, `A:`, `:B` or `A`; repeatable), `--elements` (only these
elements), `--exclude-elements`, `--smarts` / `--not-smarts` (repeatable),
`--catalog NAMES` (match none of the filter catalogs of `zchem filter`;
`--catalog-match` for the opposite). `-v` inverts the whole condition.

**sort** is stable and ascending (`--reverse`), by an RDKit descriptor,
`heavy` or a numeric column; molecules without a value come last.

**sample** writes the chosen lines in input order. `random` picks by a seeded
shuffle of the lines (it depends on their order); `diverse` runs the MaxMin
picker on Morgan fingerprints (as RDKit's `MaxMinPicker`; `--seed` chooses the
first pick and gives RDKit's picks for RDKit's seed; Ashton et al., Quant.
Struct.-Act. Relat. 21, 598, 2002).

**stats** prints tab-separated lines, the first column the kind: `counts`
(molecules, parsed, failed, unique_smiles, duplicate_lines, duplicate_groups,
net_charged), `element` (symbol, molecules containing it, atoms),
`descriptor` (name, count, mean, minimum, 5%, 25%, median, 75%, 95%, maximum;
quantiles by linear interpolation as NumPy) for `--descriptors` (default
`MolWt,HeavyAtomCount,MolLogP,TPSA,NumHDonors,NumHAcceptors,NumRotatableBonds,
RingCount,NumAromaticRings,FractionCSP3,qed`) and `scaffold` (unique Murcko
scaffolds, acyclic molecules, scaffolds of one molecule, the largest group
and its scaffold).

Library: `zchem.dataset` (`KeyKind`, `molKey`, `Aggregate`, `Range`,
`ElementSet`, `Summary`).

## sdf

```
zchem sdf fields FILE.sdf
zchem sdf to-table [--fields A,B] FILE.sdf
zchem sdf from-table --smiles-column COLUMN [--name-column C] [--coords 2d|3d|none] FILE.tsv -o OUT.sdf
zchem sdf split --records N -o PREFIX FILE.sdf
```

`fields` lists the data fields in order of first appearance with the number of
records that have them, then `records` and the record count; it scans text,
so records zchem cannot parse are counted. `to-table` writes `smiles`, `name`
and the fields as a tab-separated table with a header; values have tabs and
line breaks turned into spaces. `from-table` reads such a table (the header
names the fields; empty values are left out) and writes an SD file, with a
drawing (`2d`, default), an embedded conformer with hydrogens (`3d`, seeded
by `--seed`) or zero coordinates (`none`). `split` copies the records as text
into PREFIX_0001.sdf, PREFIX_0002.sdf, ... with N records each; joined, the
pieces are the original file.

## Validation

`uv run scripts/compare_dataset_tools.py` (RDKit and NumPy; the input is the
ordinary organic molecules of `work/ccd_openeye.smi`: 47,622 molecules with
at most 60 heavy atoms) checks:

- featurize: every block against RDKit (Morgan bits, counts and feature
  Morgan, MACCS, atom pair and torsion bits and counts, RDKit and pattern
  fingerprints, MQN, ErG, the 217 descriptors) and against `zchem fp`,
  `desc`, `desc --rdkit` and `mordred`; identical bytes for 1, 3 and all
  threads; failures flagged; every dtype and format read back; throughput
  with `--throughput`.
- split: scaffold groups against RDKit's Murcko scaffolds (computed with
  RDKit 2025.9.1, as `compare_scaffold.py` does, because 2026.09.2's
  `MurckoDecompose` raises), the assignment against an independent
  implementation of the rule above, no group in two sets, fractions, random
  and stratified fractions, same seed same split, cluster groups against
  RDKit's Butina, k-fold, independence of line and atom order.
- dedupe, filter, sort, sample and stats against RDKit canonical SMILES,
  `MolHash`, `Uncharger`, descriptors, `FilterCatalog`, `MaxMinPicker` and
  NumPy; `--zchem-inchi PATH` (a build with `-Dinchi`) adds the InChIKey
  groups.
- sdf: fields, to-table, from-table (2D and 3D) and split round trips.

Known: the canonical SMILES of about 30 bridgehead amines with a stereo mark
depends on the atom order of the input (RDKit's random SMILES of the same
molecule); the random split's order-independence check leaves them out.
