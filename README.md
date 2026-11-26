# zchem

Cheminformatics toolkit written in Zig, part of [ZBioKit](https://github.com/N283T).

zchem aims to cover the core of what RDKit provides — molecular graphs,
SMILES I/O, valence and aromaticity perception, canonicalization, substructure
search, descriptors and fingerprints — as a dependency-free Zig library with a
thin command line tool on top.

RDKit is the reference implementation for behaviour and the oracle for
differential testing. zchem is not a line-by-line port: where RDKit's behaviour
looks like an accident rather than a decision, zchem documents the difference
instead of copying it.

> Status: early development. Nothing here is stable yet.

## Quick start

```bash
zig build -Doptimize=ReleaseFast
echo 'OC(=O)[C@H](C)N alanine' | zig-out/bin/zchem canon
# C[C@H](N)C(=O)O alanine
```

Every command reads one SMILES per line and copies the rest of each line
through; `zchem --help` lists them all.

## Build

Requires Zig 0.17.

```bash
zig build                          # debug build, binary in zig-out/bin/zchem
zig build -Doptimize=ReleaseFast   # optimized build
zig build test --summary all       # unit tests
zig build pg -Dpg-config=$(which pg_config)   # PostgreSQL extension, see pg/README.md
zig build lib                      # libzchem and zchem.h (C interface)
zig build test-c                   # tests of the C interface
zig build wasm                     # zig-out/wasm/zchem.wasm, see web/README.md
zig build test-wasm                # build it and run web/test.mjs with Node
```

InChI is opt-in: clone the IUPAC InChI repository (release 1.07.2 or later,
tested with 1.07.5) and pass its path. The library is compiled with Zig's C
compiler and linked statically, so it cross-compiles like the rest; without
the option nothing of it is needed and `zchem.inchi` returns
`error.InchiNotAvailable`.

```bash
git clone --branch v1.07.5 https://github.com/IUPAC-InChI/InChI ~/src/InChI
zig build -Doptimize=ReleaseFast -Dinchi=$HOME/src/InChI
echo 'C[C@H](N)C(=O)O alanine' | zig-out/bin/zchem inchi --key
# InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1	QNAYBMKLOCPYGJ-REOHCLBHSA-N alanine
zig build test --summary all -Dinchi=$HOME/src/InChI   # unit tests with InChI
```

## Documentation

- [User guide](docs/guide/README.md) — task-oriented pages with tested examples
- [Features](docs/features.md) — what zchem covers
- [Validation](docs/validation.md) and [differences from RDKit](docs/rdkit-differences.md)
- [Performance](docs/performance.md)
- [All documentation](docs/README.md)

Bindings: [C and Python](docs/guide/bindings.md),
[WebAssembly](web/README.md), [PostgreSQL](pg/README.md).

## License

MIT. Element data and several algorithms are derived from RDKit (BSD-3-Clause)
and other projects; see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
