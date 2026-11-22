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
- MDL Molfile and SD file reading (V2000 and V3000): charges, isotopes,
  radicals, atom maps, coordinates, chirality from wedge bonds or 3D
  geometry, cis/trans from atom positions, SD data fields
- Molfile and SD file writing (V2000, V3000 where needed), kekulized, with
  wedge bonds derived from the stereo when the molecule has 2D coordinates

There is no coordinate generation yet: a molecule read from SMILES is written
to a Molfile with all atoms at the origin, which cannot carry its
stereochemistry.

## Command line

```bash
zig build -Doptimize=ReleaseFast
echo 'OC(=O)[C@H](C)N alanine' | zig-out/bin/zchem canon
# C[C@H](N)C(=O)O alanine
```

`zchem canon` reads one SMILES per line and copies the rest of each line
through.

```bash
zig-out/bin/zchem convert ligands.sdf                 # SD file to canonical SMILES
zig-out/bin/zchem convert ligands.sdf -o clean.sdf    # read, perceive, write back
zig-out/bin/zchem convert --in smi --out sdf < molecules.smi > molecules.sdf
```

`zchem convert` picks the formats from the file extensions (`.smi`, `.sdf`,
`.mol`) or from `--in` and `--out`. Records that cannot be read are reported
on standard error and skipped. See `zchem --help` for options.

## Library

```zig
const zchem = @import("zchem");

var mol = try zchem.parseSmiles(allocator, "c1ccccc1O", .{});
defer mol.deinit();
const smiles = try zchem.writeSmiles(allocator, &mol, .{});
defer allocator.free(smiles);

var from_file = try zchem.parseMolfile(allocator, molfile_text, .{});
defer from_file.deinit();
const molblock = try zchem.writeMolfile(allocator, &from_file, .{ .name = "ligand" });
defer allocator.free(molblock);

var reader = zchem.SdfReader.init(allocator, &file_reader.interface, .{});
defer reader.deinit();
while (true) {
    var record = reader.next() catch |err| switch (err) {
        error.ReadFailed, error.StreamTooLong, error.OutOfMemory => return err,
        else => continue, // bad record: reader.diagnostic says why
    } orelse break;
    defer record.deinit();
    // record.mol, record.name, record.fields, record.get("KEY")
}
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

On the 49,540 OpenEye SMILES of the wwPDB Chemical Component Dictionary
(RDKit 2026.09.2): zchem rejects nothing RDKit accepts, InChI reports no
changed molecule, and no canonical SMILES depends on atom order. The
remaining disagreements are listed in
[docs/rdkit-differences.md](docs/rdkit-differences.md).

`scripts/compare_molfile.py` does the same for Molfiles: RDKit draws every
molecule as a 2D Mol block with wedge bonds (and embeds a subset in 3D),
zchem reads it and writes it back, and RDKit and InChI judge both steps.

```bash
uv run scripts/compare_molfile.py molecules.smi
```

On the same set (49,268 2D blocks, 2,826 3D blocks): zchem reads every
block, RDKit reads every block zchem writes, and InChI finds no molecule
changed by the round trip through zchem's writer. zchem's reading differs
from RDKit's for 44 2D and 18 3D blocks, all of them in the classes described
in the differences document (lone-pair centres in SMILES, double bonds in
metal chelate rings, non-tetrahedral metal centres, cage atoms in 3D).

## License

MIT. Element data and several algorithms are derived from RDKit (BSD-3-Clause);
see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
