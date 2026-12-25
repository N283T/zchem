# Fingerprint index (`zchem.fpindex`, `zchem index`)

An index file holds the fingerprints of a SMILES file, sorted by popcount,
with the identifier and (optionally) the SMILES of every entry. A search
opens it with a memory map and reads only the popcount bins that can reach
the threshold. The design follows chemfp's FPB format (popcount-sorted,
mappable, with a popcount offset table) and FPSim2 (popcount bins as the
search bound); the code and the file format are zchem's own.

```bash
zchem index build molecules.smi -o molecules.zfp --threads 0          # Morgan, radius 2, 2048 bits
zchem index build molecules.smi -o pattern.zfp --type pattern
zchem index info molecules.zfp --verify
zchem index search molecules.zfp --query 'c1ccccc1C(=O)O' --threshold 0.7
zchem index search molecules.zfp --queries queries.smi --k 10 --threads 0
zchem index search molecules.zfp --queries q.smi --metric tversky --alpha 0.9 --beta 0.1 --k 5
zchem index search pattern.zfp --query 'c1ccccc1[OX2H]' --substructure --smiles
zchem index dump molecules.zfp                                         # line, id, hex fingerprint
```

## File format, version 1

All integers are little-endian; a big-endian host refuses the file.
Offsets are from the start of the file, and every section starts at a
multiple of 64 bytes (zero padding between sections), so the u64 tables
can be used in place from a mapping.

Header (128 bytes, `fpindex.Header`):

| offset | size | field | |
|---:|---:|---|---|
| 0 | 8 | magic | `ZCHEMFPI` |
| 8 | 4 | version | 1 |
| 12 | 4 | header_size | 128 |
| 16 | 1 | kind | 1 morgan, 2 rdkit, 3 pattern, 4 maccs, 5 atompair, 6 torsion, 7 layered |
| 17 | 1 | radius | Morgan radius, 0 for the other kinds |
| 18 | 1 | flags | 1 feature invariants (FCFP), 2 chirality, 4 no count simulation, 8 SMILES stored in RDKit's dialect |
| 19 | 1 | reserved | 0 |
| 20 | 4 | n_bits | 1 to 65536 (167 for MACCS) |
| 24 | 4 | words | ceil(n_bits / 64), u64 words per fingerprint |
| 28 | 4 | reserved | 0 |
| 32 | 8 | count | number of entries N |
| 40 | 8 | file_size | the file's length |
| 48 | 8 | bins_offset | popcount offset table |
| 56 | 8 | fingerprints_offset | fingerprints |
| 64 | 8 | lines_offset | input line numbers |
| 72 | 8 | ids_offset | identifier string table |
| 80 | 8 | smiles_offset | SMILES string table, 0 if not stored |
| 88 | 40 | reserved | 0 |

Sections:

- **Popcount offset table**: n_bits + 2 u64. The entries with popcount p
  are `bins[p] .. bins[p + 1]`; `bins[0] = 0`, `bins[n_bits + 1] = N`.
- **Fingerprints**: N × words u64, entry i at `i × words`. Bit j of a
  fingerprint is bit `j % 64` of word `j / 64` (the FPS byte order when
  written as bytes); bits past n_bits are 0. Entries are sorted by popcount,
  and entries of equal popcount keep the input order.
- **Lines**: N u64, the line of each entry in the SMILES file the index was
  built from, from 1. This is the identity of an entry across tools: lines
  that failed to parse and blank lines have no entry, so entry numbers do
  not map to lines without this table.
- **String tables** (identifiers, SMILES): N + 1 u64 offsets, then the bytes.
  String i is `blob[offsets[i] .. offsets[i + 1]]`, where the blob starts
  right after the offsets. The identifier is the text after the molecule on
  the input line (trimmed); the SMILES is the molecule as written, with its
  CXSMILES block if it had one.

`Index.fromBytes` (and `open`) check the magic, the version, the file size,
every offset and size, that the popcount table is monotone and ends at N,
and that the string offsets are monotone and inside the file: time linear
in N, no fingerprint read. `Index.verify` (`index info --verify`) also
checks that every fingerprint has the popcount of its bin, no bit past
n_bits and increasing lines within a bin; it reads the whole file.

A new version number is needed for any change to this layout. The reserved
fields are zero so that a later version can give them a meaning.

## Building

`fpindex.build` streams the SMILES file in chunks (16,384 lines by default):
each chunk is parsed and fingerprinted on the workers of a
`parallel.Pool`, then the fingerprints are appended to a temporary file in
input order and the identifier and SMILES to another, while memory keeps
about 30 bytes per entry (line, string offsets, popcount). After the input,
a counting sort by popcount gives the order, and the index is written
section by section, gathering fingerprints and strings from the mapped
temporary files. The result appears under its name only when complete
(written as `NAME.part`, then renamed); the temporary files are removed
whatever happens. The file is the same byte for byte for any thread count
and chunk size. `zchem index build` refuses an output that is its input
file (the same path, or a symbolic or hard link to it), and an input that
is one of the temporary files (`NAME.part`, `NAME.fp.tmp`, `NAME.str.tmp`).

## Similarity measures

Scores are computed from the bit counts with RDKit's formulas
(`DataStructs/BitOps.cpp`), as doubles: with a and b the bits set in query
and target and c those set in both,

- Tanimoto: c / (a + b − c), 0 when both are empty;
- Dice: 2c / (a + b), 0 when both are empty;
- Tversky: c / (α a + β b + (1 − α − β) c), 0 when either is empty, 1 when
  the denominator is 0. α weighs the query's own bits, β the target's
  (`TverskySimilarity(query, target, α, β)`). Both weights must lie in
  `[0, 1]` (checked by `Metric.initTversky`, `Metric.validate`,
  `Metric.bound`, `search`, `searchParallel` and `searchMany`, which return
  `error.InvalidMetric` otherwise).

Tanimoto and Dice are the doubles RDKit returns. RDKit's Tversky
denominator is compiled with fused multiply-adds on arm64 (checked on the
2026.09.2 wheel: every difference matches `fma((1−α−β), c, fma(α, a, βb))`);
zchem rounds each operation, as everywhere else in `fingerprint.zig`, so
Tversky scores can differ from RDKit's in the last bits, and two targets
with nearly equal scores can swap places.

## Threshold search

A target with b bits can share at most min(a, b) bits with the query, and
each measure grows with c, so the best score of a popcount bin is the score
with c = min(a, b). For Tanimoto this is min(a, b) / max(a, b), and a
threshold T leaves only the bins with T·a ≤ b ≤ a / T (Swamidass and
Baldi, 2007). zchem evaluates this bound for every bin, so the same code
serves Dice and Tversky (whose bounds are also unimodal in b), and reads the
bins whose bound reaches the threshold. Each target in them is scored from
`@popCount` of the AND of query and target words; for the common word
counts (1, 2, 3, 4, 8, 16, 32, 64) the loop works on a `@Vector` of the
whole fingerprint, which the compiler turns into vector popcounts (NEON `cnt`
on arm64; on x86-64 whatever the target CPU offers); there is no
architecture-specific code. A hit is reported if its score is at least T.

The bound is compared with a slack of 1e-9, for rounding in the Tversky
formula: the bound only decides what is read, never what is reported.

Hits are ordered by score, best first, then by input line.

## Early exit inside a bin

Most targets of a bin that is read are still far from the threshold, and
for fingerprints of 16, 32 or 64 words (1024, 2048, 4096 bits) the scan
leaves them before reading all of their words. With P a set of bit
positions, query and target share at most the bits they share inside P
plus the bits either has outside P. For each bin the scan computes the
least number of common bits that reaches the threshold (by bisection on the
score, so that it agrees with the comparison a hit goes through); a target
whose bound after reading P is below that number cannot be a hit. In a k
search the level is the k-th score once there are k hits, and rises with
it. The hits, their scores and their order are those of the scan that
reads everything.

- One query (`search`, `searchParallel`): P is the 4 words where the query
  has most bits, then the 8, then the 16 (the query's bits outside them are
  counted once per query), so the bound falls as fast as it can: at
  threshold 0.7 nine targets in ten are left after 4 of 32 words. A stage
  no target is likely to fail is skipped, and with a level too low for any
  stage the whole fingerprint is read at once, as before.
- A block of queries (`searchMany`): P is the first 8 words, the first 16,
  ... in file order, so that one load of a group of words serves every
  query of the block; a query leaves a target on its own bound, and the
  groups no query needs are not read. Below the queries' popcounts the
  target's own remaining bits (its popcount is that of the bin, less the
  bits read) are the tighter bound, counted once per target for all
  queries.

`formal/` (Lean 4) has the proofs: the bounds, the soundness of skipping
bins and of the early exit for threshold and k searches, and what rounding
can do to them; see `formal/README.md`.

## k nearest neighbours

The k best hits are kept in a binary heap with the worst at the top. Bins
are read best bound first, and reading stops at the first bin whose bound
is below the score of the k-th hit, once there are k: no target in that bin
or the later ones can enter. A bin whose bound equals the k-th score is
still read, because a target with an equal score and an earlier line wins
the tie. With a threshold as well (`--k 10 --threshold 0.5`), only bins
reaching the threshold are read and only hits reaching it are kept.

Ties are broken by input line, so the result is deterministic and the same
as sorting all scores by (score descending, line ascending) and taking the
first k: `scripts/bench_index.py check` compares exactly that against RDKit.

## Threads

- `searchMany` (`--queries`): queries are read in chunks (at least 1,024);
  a chunk's query fingerprints are computed on the workers, then its
  queries are sorted by popcount and cut into blocks of up to 16 of similar
  popcount, one block per worker at a time. A block reads each candidate
  bin once and scores every target against each query of the block that
  can still use that bin (threshold reachable, and for k searches the bound
  not below the query's k-th score), so one pass over the fingerprints
  serves up to 16 queries. On a large index the scan is bound by memory
  bandwidth: on 1M fingerprints (327 MiB) one query per worker scaled to
  only 4 times on 12 threads, blocks of 16 to 8 times. A k search in a
  block reads the bins between the block's popcounts first, then outward
  on both sides until no query can gain. Hits are written in query order.
- `searchParallel` (`--query` with `--threads`): the candidate bins are cut
  into pieces of at least 1,024 entries that the workers take in turn. Each
  worker keeps its own hits (or its own k best); they are merged and sorted
  at the end. The result equals the single-thread search.

The index is read-only and shared; per-thread state is the worker's hit
list or heap. Output is the same for any thread count.

## Substructure screening

An index of pattern fingerprints (`--type pattern`, with the SMILES)
answers substructure queries: `fingerprint.pattern.QueryScreen` gives the
bits every molecule containing the SMARTS query must have; the candidates
are the entries whose fingerprint has all of them (only bins with at least
that many bits are read), and the stored SMILES of each candidate is parsed
and matched on the workers. Results are in input order. The screen has no
false negatives, so the result is exactly what `zchem match` finds on the
input file (checked by `scripts/bench_index.py check`); how much it saves
depends on the query: a query of plain elements and bond orders screens out
most entries, `[!#6]~*` none.

## Measurements

`scripts/bench_index.py bench` on an Apple M2 Max (8 performance and 4
efficiency cores, `ReleaseFast`), 1,000,000 SMILES lines (the CCD from
OpenEye and CACTVS plus RDKit-made variants), Morgan radius 2, 2048 bits,
999,413 entries, a 327 MiB file; 1,000 queries sampled from the corpus:

| | 1 thread | 12 threads |
|---|---:|---:|
| build | 72,800 lines/s (13.7 s) | 473,000 lines/s (2.1 s) |
| threshold 0.7, `--queries` | 286 queries/s | 2,440 queries/s |
| k = 10, `--queries` | 211 queries/s | 1,730 queries/s |
| one query, whole process (threshold 0.7 / k = 10) | | 10 ms / 13 ms |

For comparison, RDKit 2026.09.2 from Python: `BulkTanimotoSimilarity` over
the same bit vectors in memory, 6.4 queries/s; `MolFromSmiles` and a Morgan
fingerprint, 9,600 lines/s.

The table predates the early exit inside a bin. With the early exit, on
the 1,000,000-compound ChEMBL 37 subset (`work/chembl.smi`, Morgan radius 2,
2048 bits, 335 MiB index; 1,000 queries sampled from the corpus, Apple M5
Ultra, 30 logical CPUs, `ReleaseFast`, `scripts/bench_index.py bench`):

| | 1 thread | 30 threads |
|---|---:|---:|
| build | 23,200 lines/s (43.2 s) | 273,000 lines/s (3.67 s) |
| threshold 0.7, `--queries` | 479 queries/s | 6,870 queries/s |
| k = 10, `--queries` | 105 queries/s | 2,700 queries/s |
| one query, whole process (threshold 0.7 / k = 10) | | 23 ms / 27 ms |

RDKit 2026.09.2 on the same machine and corpus (1 thread): `MolFromSmiles`
and Morgan fingerprint, 5,210 lines/s (50,000-line sample);
`BulkTanimotoSimilarity` at threshold 0.7 over the same bit vectors in
memory, 2.8 queries/s (20 queries).

Earlier, on the M2 Max and every tenth line of the CCD corpus (99,934
entries, 33 MiB, in cache; 1,000 queries, best of 3): threshold 0.7 with
`--queries` went from 2,950 to 7,400 queries/s on 1 thread and from 16,600
to 43,500 on 12; k = 10 from 1,490 to 2,040 and from 11,800 to 15,500. A
single query through `search` (300 queries, in process) went from 0.31 to
0.16 ms at threshold 0.7, 0.10 to 0.04 ms at 0.9, 0.50 to 0.37 ms at 0.5
and 0.60 to 0.49 ms for k = 10; at threshold 0.3 and for k = 100 the level
is too low for an exit and the times are the same.

What limits it (before the early exit):

- A core scores a target in about 5.5 ns (2048 bits); at threshold 0.7 the
  popcount bounds leave about half of the entries to read (on the CCD the
  median query reads 49%; half of the molecules have 31 to 57 bits set).
  The single-thread rate is this compute bound.
- Several threads on a large index are bound by memory bandwidth. One query
  per worker reached only 4 times the single thread on 12 threads (1,180
  queries/s); the blocks of `searchMany` reach 8.5 times. On the 49,000
  CCD entries (16 MiB, in cache) one query per worker scales nearly
  linearly over the 8 performance cores.
- The build runs the sort and the writing on one thread after the
  parallel fingerprinting: 6.5 times on 12 threads.
- A single query in a fresh process spends most of its 10 to 15 ms opening
  the index (checking the offset tables) and faulting in the pages it reads.

## Limits

- At most 2^32 − 1 entries and 65,536 bits per fingerprint.
- Little-endian hosts only.
- The memory map comes from `std.Io.File.MemoryMap`: `mmap` on Linux, macOS
  and the BSDs, a section on Windows, and reading the whole file into memory
  where mapping is unavailable. Building and searching have been run on
  macOS (arm64) only.
- Count fingerprints, unfolded fingerprints and the SECFP, ErG, MHFP and
  pharmacophore fingerprints cannot be indexed.
