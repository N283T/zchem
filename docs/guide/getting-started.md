# Getting started

zchem is a Zig library and a command line tool. This page builds both, runs a
few commands and shows how to use the library from another Zig project.

Every `console` block in this guide is run by `zig build check-docs`, and
every Zig excerpt comes from a file that `zig build test-guide` compiles and
runs, so what you see here is what the code at this commit does.

## Build

zchem needs Zig 0.17 and nothing else.

```bash
zig build                          # debug build: zig-out/bin/zchem
zig build -Doptimize=ReleaseFast   # optimized build
zig build test --summary all       # unit tests
```

Put `zig-out/bin` on your `PATH` (the examples call plain `zchem`). The
timings in [performance](../performance.md) are `ReleaseFast` builds; a
debug build is slower, so use `ReleaseFast` for anything beyond a small
file.

InChI is opt-in, because it compiles the IUPAC InChI library from a checkout
you point to: `zig build -Dinchi=PATH`. See
[reading and writing](reading-and-writing.md#inchi).

## First commands

Every line-oriented command reads one SMILES per line and carries the rest of
the line (a name, an identifier) through to the output, as its last column.
A command that writes SMILES again (`canon`, `standardize`, ...) copies the
rest as it is, separator included; a table with a header line has a `name`
column; any other output gives the name after a tab. `zchem --help` states
the rule.

```console
$ echo 'OC(=O)[C@H](C)N alanine' | zchem canon
C[C@H](N)C(=O)O alanine
$ zchem canon drugs.smi
CC(=O)Oc1ccccc1C(=O)O aspirin
Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O ibuprofen
CC(=O)Nc1ccc(O)cc1 paracetamol
C[C@H](N)C(=O)O alanine
O=C(O)c1ccccc1O salicylic_acid
c1ccccc1 benzene
CCO ethanol
$ zchem desc drugs.smi | cut -f1-6
smiles	formula	mol_weight	exact_mass	formal_charge	heavy_atoms
CC(=O)Oc1ccccc1C(=O)O	C9H8O4	180.159	180.042259	0	13
Cn1cnc2c1c(=O)n(C)c(=O)n2C	C8H10N4O2	194.194	194.080376	0	14
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	C13H18O2	206.285	206.130680	0	15
CC(=O)Nc1ccc(O)cc1	C8H9NO2	151.165	151.063329	0	11
C[C@H](N)C(=O)O	C3H7NO2	89.094	89.047678	0	6
OC(=O)c1ccccc1O	C7H6O3	138.122	138.031694	0	10
c1ccccc1	C6H6	78.114	78.046950	0	6
CCO	C2H6O	46.069	46.041865	0	3
$ zchem match 'c1ccccc1[OX2H]' drugs.smi
CC(=O)Nc1ccc(O)cc1 paracetamol
OC(=O)c1ccccc1O salicylic_acid
$ zchem sim 'OC(=O)c1ccccc1O' drugs.smi | sort -rn | head -3
1.0000	OC(=O)c1ccccc1O	salicylic_acid
0.4483	CC(=O)Oc1ccccc1C(=O)O	aspirin
0.2258	CC(=O)Nc1ccc(O)cc1	paracetamol
```

A line that cannot be read is reported on standard error and the exit status
is 2. Where the output has one line per input line (`canon`, tables), the line
is still written with empty fields, so the output stays aligned with the
input; commands that write records or any number of lines per molecule
(`convert`, `embed`, `depict`, `react`, `rings`, ...) leave the molecule out.
`-o FILE` (`--output`) writes to a file instead of standard output in the
commands that write files: `depict`, `embed`, `uff`, `mmff`, `addhs`, `orient`,
`setgeom`, `align`, `convert`, `conformers`, `rotor-search` and the dataset
commands. The line commands such as `canon` write to standard output.

```console
$ printf 'CCO a\nC1CC bad\nc1ccccc1 b\n' | zchem convert -o out.txt; echo "exit $?"
line 2: InvalidSmiles at position 5: unclosed ring: C1CC
exit 2
$ cat out.txt
CCO	a
c1ccccc1	b
```

`zchem --help` lists every command, grouped by topic, and the rules they
share; `zchem COMMAND --help` (or `zchem help COMMAND`) gives a command's
synopsis, description and options. Where to look for a task:

- [Mass spectrometry](mass-spectrometry.md): formulas, isotope patterns, adducts
- [Property models](property-models.md): NP score, ESOL, complexity, efficiency
- [Pharmacophores](pharmacophores.md): 3D matching, feature maps, 3D fingerprints
- [Datasets](datasets.md): clean, split, featurize, SD tables

The command line and the library are the same code: `zchem canon` calls
`parseSmiles` and `writeSmiles`, nothing more. When a CLI example is enough
for what you need, you do not have to write any Zig.

## Use the library from a Zig project

zchem is a Zig package that exports one module, `zchem`. `zig fetch`
adds it to your project's `build.zig.zon`, from a checkout of this
repository (`zig fetch --save=zchem ../zchem`), a tarball or a
`git+https://` URL. It writes an entry with the package hash:

```zig
.dependencies = .{
    .zchem = .{
        .url = "../zchem",
        .hash = "zchem-0.2.0-...",
    },
},
```

Zig 0.17 refuses a `.path` dependency outside the project's own directory,
so a checkout next to the project goes through `zig fetch` too; run it
again after updating the checkout, since the hash covers the contents.

and `build.zig` hands the module to your executable:

<!-- zig: examples/dependency/build.zig#build -->
```zig
const zchem = b.dependency("zchem", .{ .target = target, .optimize = optimize });
const exe = b.addExecutable(.{
    .name = "guide-app",
    .root_module = b.createModule(.{
        .root_source_file = b.path("src/main.zig"),
        .target = target,
        .optimize = optimize,
        .imports = &.{.{ .name = "zchem", .module = zchem.module("zchem") }},
    }),
});
```

The complete project is `docs/guide/examples/dependency`. `check-docs`
copies it, fetches this checkout (`$ZCHEM_ROOT`) and runs it:

```console
$ cd dependency && zig fetch --save=zchem "$ZCHEM_ROOT" && zig build run 2>&1 | tail -1
C[C@H](N)C(=O)O
```

## The shape of the API

Molecules are values of `zchem.Mol`. A function that makes one takes an
allocator and the molecule owns memory from it: call `deinit`. Strings the
library returns are owned by the caller, who frees them with the same
allocator.

<!-- zig: examples/zig/first_steps.zig#first -->
```zig
var mol = try zchem.parseSmiles(allocator, "OC(=O)[C@H](C)N", .{});
defer mol.deinit();

const smiles = try zchem.writeSmiles(allocator, &mol, .{});
defer allocator.free(smiles);

const weight = zchem.descriptors.molWeight(&mol);
```

Options are structs with defaults (`.{}`), so a call only names what it
changes. Parsing is sanitizing parsing by default (valences checked, rings
and aromaticity perceived, stereo cleaned up); `.sanitize = false` gives the
bare graph.

A parse that fails returns an error; pass a `zchem.Diagnostic` to learn
where and why:

<!-- zig: examples/zig/first_steps.zig#errors -->
```zig
var diagnostic: zchem.Diagnostic = .{};
const result = zchem.parseSmiles(allocator, "C1CC", .{ .diagnostic = &diagnostic });
```

On the command line a line that cannot be read is reported on standard error
and skipped, and the exit status is 2:

```console
$ printf 'CCO ok\nC1CC broken\nc1ccccc1 benzene\n' | zchem canon
line 2: InvalidSmiles at position 5: unclosed ring: C1CC
CCO ok
 broken
c1ccccc1 benzene
```

Anything that is expensive to set up, such as pattern tables, is a `Model`
or `Generator` type with `init` and `deinit`: build it once and use it for
every molecule (`crippen.Model`, `qed.Model`, `fingerprint.maccs.Generator`).

## Where to go next

- [Using zchem as a Zig library](library.md) for `zig fetch` by release tag, public modules, conventions and the compatibility promise
- [Reading and writing molecules](reading-and-writing.md)
- [RDKit to zchem](rdkit-cheatsheet.md) if you know RDKit's names
- The [index](README.md) lists every page.
