# Dataset tools

A small toolkit for preparing molecule datasets: featurization into matrices
(`zchem featurize`, `zchem.featurize`), splits (`zchem split`,
`zchem.dataset_split`), cleaning (`zchem dataset`) and SD file utilities
(`zchem sdf`). None of it is RDKit functionality; the pieces it is built from
(fingerprints, descriptors, scaffolds, clustering) follow RDKit. Validation:
`uv run scripts/compare_dataset_tools.py` (see the end of this file).

Input files are SMILES files: one molecule per line, the text after the
SMILES (separated by white space) is the name and, for the tools that take a
column, further fields. CXSMILES blocks are read. `-` or no file is standard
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
  numbers) and `columns` (the names).
- `.rows.tsv`: `row`, `name`, `status` (`ok` or the error), `smiles` for every
  row.
- `.valid.npy` or `.valid.bin`: the validity mask, one byte per row (1 for a
  valid row; `.npy` has dtype bool).

`--names FILE` writes the column names one per line. `--skip-header` ignores
the first line of the input.

Library: `zchem.featurize.Spec.parse`, `Featurizer.create` and
`Featurizer.compute(allocator, mol, row)` (one `f64` row; the caller
encodes it with `writeRow`), `npyHeader`.
