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

## What works

- SMILES reading (OpenSMILES plus dative bonds and `%(n)` ring closures)
- Valence checking and implicit hydrogens (RDKit's model)
- Ring perception, kekulization, aromaticity (RDKit's default model)
- Tetrahedral and cis/trans stereo, including ring and spiro stereo
- Canonical SMILES writing

## Command line

```bash
zig build -Doptimize=ReleaseFast
echo 'OC(=O)[C@H](C)N alanine' | zig-out/bin/zchem canon
# C[C@H](N)C(=O)O alanine
```

`zchem canon` reads one SMILES per line and copies the rest of each line
through. See `zchem --help` for options.

## Library

```zig
const zchem = @import("zchem");

var mol = try zchem.parseSmiles(allocator, "c1ccccc1O", .{});
defer mol.deinit();
const smiles = try zchem.writeSmiles(allocator, &mol, .{});
defer allocator.free(smiles);
```

## Build

Requires Zig 0.16.

```bash
zig build                          # debug build, binary in zig-out/bin/zchem
zig build -Doptimize=ReleaseFast   # optimized build
zig build test --summary all       # unit tests
```

## Validation

`scripts/compare_rdkit.py` runs zchem and RDKit side by side on a SMILES file
and checks that they accept the same input, that RDKit and InChI read zchem's
output as the same molecule, and that zchem's canonical SMILES does not depend
on atom order.

```bash
uv run scripts/compare_rdkit.py molecules.smi
```

`scripts/compare_ccd_inchi.py` goes one step further and compares both
toolkits against the InChI stored in the Chemical Component Dictionary, which
does not depend on any SMILES reader.

On the 49,540 OpenEye SMILES of the wwPDB Chemical Component Dictionary
(RDKit 2026.09.2): zchem rejects nothing RDKit accepts, InChI reports no
changed molecule, and no canonical SMILES depends on atom order. The
remaining disagreements are listed in
[docs/rdkit-differences.md](docs/rdkit-differences.md).

## Performance

Reading, perceiving and writing canonical SMILES for the 49,540 CCD
components takes 1.2 s on an Apple M2 Max (single thread, `ReleaseFast`),
about 40,000 molecules per second. RDKit 2026.09.2 needs 5.6 s for the same
work from Python (`scripts/bench.py`).

## License

MIT. Element data and several algorithms are derived from RDKit (BSD-3-Clause);
see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
