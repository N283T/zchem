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
- Descriptors: formula, average and monoisotopic mass, atom and ring counts,
  rotatable bonds, hydrogen-bond donors and acceptors, fraction of sp3
  carbons, stereocentres, TPSA
- Morgan fingerprints (bit vectors and counts) that are bit-for-bit identical
  to RDKit's, with Tanimoto and Dice similarity
- SMARTS reading (RDKit's dialect, including recursive SMARTS and ranges)
- Substructure search: has-match, first match, all or unique matches,
  optional tetrahedral and cis/trans stereo; a molecule can serve as the
  pattern, as in RDKit

## Command line

```bash
zig build -Doptimize=ReleaseFast
echo 'OC(=O)[C@H](C)N alanine' | zig-out/bin/zchem canon
# C[C@H](N)C(=O)O alanine

printf 'CC(=O)Oc1ccccc1C(=O)O aspirin\n' > mols.smi
zig-out/bin/zchem desc mols.smi                       # TSV with a header line
zig-out/bin/zchem fp --radius 2 --size 2048 mols.smi  # hex; --format bits|counts
zig-out/bin/zchem sim 'OC(=O)c1ccccc1O' mols.smi
# 0.4483	CC(=O)Oc1ccccc1C(=O)O aspirin
```

Every command reads one SMILES per line and copies the rest of each line
through. `desc` writes one column per descriptor, `fp` the Morgan fingerprint
and `sim` the Tanimoto (or `--dice`) similarity to a query. `match` filters a
file by a SMARTS pattern, like `grep`:

```bash
zchem match '[CX3](=O)[OX2H1]' molecules.smi      # lines containing a carboxylic acid
zchem match -v 'a' molecules.smi                  # lines without aromatic atoms
zchem match --count 'c1ccccc1' molecules.smi      # every line, preceded by its number of matches
zchem match --count -f patterns.txt molecules.smi # one count column per pattern
```

See `zchem --help` for options.

## Library

```zig
const zchem = @import("zchem");

var mol = try zchem.parseSmiles(allocator, "c1ccccc1O", .{});
defer mol.deinit();
const smiles = try zchem.writeSmiles(allocator, &mol, .{});
defer allocator.free(smiles);

const weight = zchem.descriptors.molWeight(&mol);
const tpsa = try zchem.descriptors.tpsa(&mol, .{});

const a = try zchem.fingerprint.morganBitVector(2048, allocator, &mol, .{ .radius = 2 });
const similarity = a.tanimoto(&a);

var phenol = try zchem.parseSmarts(allocator, "c[OX2H]", .{});
defer phenol.deinit();
if (try zchem.hasSubstructMatch(allocator, &mol, &phenol, .{})) {
    var matches = try zchem.getSubstructMatches(allocator, &mol, &phenol, .{});
    defer matches.deinit();
    for (0..matches.len()) |i| std.debug.print("{any}\n", .{matches.get(i)});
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

`scripts/compare_descriptors.py` does the same for descriptors, fingerprints
and similarity values.

```bash
uv run scripts/compare_rdkit.py molecules.smi
uv run scripts/compare_descriptors.py molecules.smi
```

`scripts/compare_ccd_inchi.py` goes one step further and compares both
toolkits against the InChI stored in the Chemical Component Dictionary, which
does not depend on any SMILES reader.

On the 49,540 OpenEye SMILES of the wwPDB Chemical Component Dictionary
(RDKit 2026.09.2): zchem rejects nothing RDKit accepts, InChI reports no
changed molecule, and no canonical SMILES depends on atom order. Descriptors
agree with RDKit on all of them except for metal complexes (0.5%) and the
stereocentre count; Morgan fingerprints are identical for all but 18 metal
complexes. The remaining disagreements are listed in
[docs/rdkit-differences.md](docs/rdkit-differences.md).

`scripts/compare_substruct.py` does the same for substructure search: every
SMARTS collection that ships with RDKit (functional groups, fragment
descriptors, PAINS, Crippen, MACCS, BRICS, RECAP, the filter catalogs; 2364
distinct patterns, of which both toolkits reject the same 54) against a
sample of molecules, comparing whether each pattern matches and how many
unique matches it has.

```bash
uv run scripts/compare_substruct.py molecules.smi --rdkit-src path/to/rdkit
```

On 4000 CCD molecules (9.2 million pattern-molecule pairs) the two agree on
all but 184 pairs, which come from 20 molecules whose rings the toolkits
perceive differently (metal chelates and one macrocycle). Using 1500 small
CCD molecules as patterns, with and without stereo, gives no disagreement in
6 million pairs.

## Performance

Reading, perceiving and writing canonical SMILES for the 49,540 CCD
components takes 1.2 s on an Apple M2 Max (single thread, `ReleaseFast`),
about 40,000 molecules per second. RDKit 2026.09.2 needs 5.6 s for the same
work from Python (`scripts/bench.py`).

## License

MIT. Element data and several algorithms are derived from RDKit (BSD-3-Clause);
see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
