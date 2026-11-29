# Parallel processing and performance

Most commands that read a file of SMILES can spread the lines over several
threads, and the library has the same machinery (`zchem.parallel`) for your
own per-molecule code. Output is the same for any number of threads.

This page makes no speed claims of its own. The measurements zchem has are in
the [README](../performance.md) and
[docs/fpindex.md](../fpindex.md), each with the script that produced it
(`scripts/bench.py`, `scripts/bench_index.py`, `scripts/stress.py`,
`scripts/compare_threads.py`).

## Build for speed first

A debug build (`zig build`) is for development. For any real input use

```bash
zig build -Doptimize=ReleaseFast
```

The benchmarks in [performance](../performance.md) are `ReleaseFast` builds. `ReleaseSafe` keeps
bounds and overflow checks and is what the Python bindings are tested with
(`zig build lib -Doptimize=ReleaseSafe`).

## `--threads` on the command line

`--threads N` processes lines on N threads, 0 meaning one per CPU; the
default is 1. The commands that take it are `canon`, `desc`, `mordred` (2D),
`cip`, `fp`, `sim`, `standardize`, `scaffold`, `molhash`, `reghash`,
`filter`, `features`, `rules`, `sascore`, `tautomers`, `brics`, `recap`,
`stereoisomers`, `replace`, `resonance`, `mmpa`, `abbreviate`, `match`
(also with `--query-mol`), `protonate`, `selfies`, `deepsmiles`, `inchi`,
`npscore`, `esol`, `complexity`, `efficiency`, `rules --all`, `embed`,
`depict`, `scaffold-tree`, `rings`, `ifg`, `rascal`, `fraggle`, `formula`,
`adducts` and `convert`, and `zchem index` (see below). `scaffold-tree
--tree` and `ifg --table` work out each molecule on the threads and fold
them into the summary in input order. Some options keep a command on one
thread, since a molecule then depends on the ones before it: `depict
--grid` and a SMARTS `--align-to` template, and `convert` from anything but
SMILES, InChI or SELFIES lines, or to JSON. `rascal` gives the same output
for any N unless a search reaches its `--time-limit`, which depends on the
machine's load anyway. The [dataset](datasets.md) commands `featurize`,
`split` and `dataset` take it too (default: one thread per CPU), and so do
`sublib` (also one per CPU), `conformers` (for the RMSD matrix) and
`rascal-cluster` (for the MCES of every pair; the same output for any N, as
for `rascal`).
Commands that need all molecules at once (`pick`, `cluster`, `mcs`, `rgd`,
`network`) cannot take it; the remaining line commands (`sdf`, `smarts`,
`graph`, `uff`, `mmff`, ...) do not take it yet and reject it as an unknown
option. `zchem COMMAND --help` lists it for the commands that take it.

The output, the standard error text and the exit status are the same for any
N. Lines come out in input order, and a line that fails is reported at the
same place however the work was divided. (`canon` writes a line it cannot
read with an empty SMILES, so only its name is left; the problem goes to
standard error and the exit status is 2.)

```console
$ awk 'BEGIN { while ((getline l < "drugs.smi") > 0) a[n++] = l; for (i = 0; i < 8000; i++) print a[i % n] }' > many.smi
$ awk 'END { print NR }' many.smi
8000
$ zchem canon --threads 1 many.smi > one.txt
$ zchem canon --threads 4 many.smi > four.txt
$ zchem canon --threads 0 many.smi > all.txt
$ cmp one.txt four.txt && cmp one.txt all.txt && echo identical
identical
$ printf 'CCO a\nC1CC bad\nc1ccccc1 b\n' | zchem canon --threads 3 > out.txt 2> err.txt; echo "exit $?"
exit 2
$ cat err.txt out.txt
line 2: InvalidSmiles at position 5: unclosed ring: C1CC
CCO a
 bad
c1ccccc1 b
```

The README gives measured scaling for `desc` and `canon` (see
"Performance"): the more work a command does per molecule, the more threads
help; `canon` on a small file is dominated by reading and writing.

RDKit equivalent: none in the toolkit itself; you would use
`multiprocessing`. `scripts/compare_threads.py` compares standard output, standard error
and exit status of every such command across thread counts, byte for byte.

## The pool in the library

`zchem.parallel.Pool` is a set of workers on `std.Io`: the calling thread
works too, items are handed out through an atomic counter (so slow molecules
do not stall the rest), and each result is stored at its item's index. Every
worker owns two arenas: `worker.scratch()`, reset before every item, and
`worker.allocator()`, whose contents live until `pool.reset()`. The backing
allocator must be thread-safe (the process `gpa`, `std.heap.smp_allocator`).

What may be shared: zchem's compiled models (`crippen.Model`, `qed.Model`,
`mordred.Calculator`, `fingerprint.pattern.Generator`,
`standardize.Uncharger`, ...) are immutable after `init`, so one instance
serves all workers. A `Mol` is not: its ring cache is filled on first use, so
a molecule belongs to one worker at a time.

<!-- zig: examples/zig/parallel_pool.zig#shared -->
```zig
/// What every worker needs, read-only: the compiled Crippen table and the
/// inputs. Models are immutable after `init`, so one instance serves all workers.
const Context = struct {
    model: *const zchem.crippen.Model,
    inputs: []const []const u8,
};

/// One item: runs on some worker. Scratch memory is reset before each item;
/// what an item returns must come from `worker.allocator()`.
fn logp(context: *const Context, worker: *zchem.parallel.Worker, index: usize) !f64 {
    var mol = try zchem.parseSmiles(worker.scratch(), context.inputs[index], .{});
    defer mol.deinit();
    return (try context.model.calc(worker.scratch(), &mol)).logp;
}
```

<!-- zig: examples/zig/parallel_pool.zig#pool -->
```zig
var model = try zchem.crippen.Model.init(allocator);
defer model.deinit();
const context: Context = .{ .model = &model, .inputs = &smiles_list };

// The allocator must be thread-safe; threads = 0 means one per CPU.
var pool = try zchem.parallel.Pool.init(allocator, std.testing.io, threads);
defer pool.deinit();

// out[i] holds the value of item i or the error it ended with.
pool.map(f64, out, &context, logp);
```

In a program the `Io` is `init.io` of `std.process.Init`. `Pool.map` gives a
`Result(T)` per item (a value or that item's error; an error ends that item
only), `Pool.forEach` is the primitive underneath (`grain` sets how many items
a worker takes at a time; 1 balances best, larger values suit very cheap
items), and `parallel.resolveThreads` turns 0 into the CPU count.

## Large files: `streamLines`

`streamLines` is the driver behind `--threads`: it reads a chunk of lines,
processes them in parallel into per-worker buffers, writes the buffers in
input order, then reads the next chunk. Memory is bounded by the chunk, not
the file. A chunk ends after `max_lines` lines (default 4,096) or `max_bytes`
bytes (default 16 MiB); a line must fit the reader's buffer
(`error.StreamTooLong` otherwise). Writes to `out` and to `log` (standard
error in the CLI) keep their relative order per stream, and the same bytes
come out for every thread count and chunk size.

<!-- zig: examples/zig/parallel_pool.zig#stream -->
```zig
const Canon = struct {
    // Writes to `out` and `log` go to buffers of the worker and are
    // copied to the real streams in input order.
    fn line(_: void, worker: *zchem.parallel.Worker, input: zchem.parallel.Line, out: *Io.Writer, log: *Io.Writer) !void {
        const text = std.mem.trim(u8, input.text, " \t\r");
        var mol = zchem.parseSmiles(worker.scratch(), text, .{}) catch |err| {
            try log.print("line {d}: {s}\n", .{ input.number, @errorName(err) });
            return err;
        };
        defer mol.deinit();
        const smiles = try zchem.writeSmiles(worker.scratch(), &mol, .{});
        try out.print("{s}\n", .{smiles});
    }
};

var pool = try zchem.parallel.Pool.init(allocator, std.testing.io, 4);
defer pool.deinit();

var reader: Io.Reader = .fixed("OC(=O)C\nC1CC\nc1ccccc1O\n");
var out: Io.Writer.Allocating = .init(allocator);
defer out.deinit();
var log: Io.Writer.Allocating = .init(allocator);
defer log.deinit();

const summary = try zchem.parallel.streamLines(&pool, &reader, &out.writer, &log.writer, .{}, null, {}, Canon.line);
```

`Summary` counts the lines and the failures and names the first failure;
`StreamOptions.stop_on_error` ends the stream at the first error in input
order instead.

## The fingerprint index

For similarity search over many molecules, build an index once and search it
with threads (`--threads 0`): the build fingerprints in parallel, a search
with `--queries` scores blocks of queries per pass over the data, and a
single `--query` splits the candidate bins over the workers. Results are the
same for any thread count. See [fingerprints and
similarity](fingerprints-and-similarity.md) and
[docs/fpindex.md](../fpindex.md) for the format, the limits and the measured
rates.

```console
$ zchem index build many.smi -o many.zfp --threads 0 2> /dev/null
$ zchem index search many.zfp --query 'OC(=O)c1ccccc1O' --threshold 0.4 --threads 1 > hits1.tsv
$ zchem index search many.zfp --query 'OC(=O)c1ccccc1O' --threshold 0.4 --threads 0 > hits0.tsv
$ cmp hits1.tsv hits0.tsv && echo identical
identical
$ cut -f3,5 hits1.tsv | head -4
target	score
6	1
14	1
22	1
```

## Tips

- Reuse compiled tables: `crippen.Model`, `qed.Model`, `mordred.Calculator`,
  `fingerprint.pattern.Generator`, `fingerprint.maccs.Generator`,
  `standardize.Uncharger`, `filter_catalog` and the ETKDG
  `torsion_model` of `embed.Options` are built once and shared. Building one
  per molecule is the usual cause of slow Zig code. The CLI does this for you.
- Use `--threads 0` for `desc`, `mordred`, `standardize` and the fingerprint
  index; the gain on `canon` is small unless the file is large.
- Keep per-item results in `worker.allocator()` and call `pool.reset()`
  between batches, so arenas keep their capacity instead of going back to the
  allocator.
- Repeated work per molecule is cheaper when the molecule is parsed once:
  descriptors, fingerprints and substructure tests all take a `*Mol`.
- A single query against an index in its own process is dominated by opening
  the file; use `--queries` for many.

## Size and memory limits

Time and memory grow close to linearly with input size for chains, trees,
peptides, polyenes, any number of fragments and fused ring systems made of
small rings; `scripts/stress.py` generates such families at growing sizes and
reports time, peak memory and the scaling exponent. A few things are bounded
by fixed limits: ring perception of one ring system (about 10^9 steps or
2^25 stored numbers), SMARTS nesting depth (32) and primitives per
expression (1,024), canonical ranking of highly symmetric ring stereo, and
the number of OR/AND stereo groups written canonically (10). They are listed,
with what happens past each, under "Limits on large input" in
[docs/rdkit-differences.md](../rdkit-differences.md). The index file format
has its own limits (at most 2^32 - 1 entries, 65,536 bits), in
[docs/fpindex.md](../fpindex.md#limits).

Back to the [index](README.md).
