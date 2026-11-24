# Drawing

`zchem depict` and `zchem.svg` draw skeletal formulas as SVG: one drawing per
molecule, a grid, or a reaction. The 2D layout comes from
`zchem.depict` (`compute2DCoords`); a molecule that already has 2D
coordinates is drawn where it is.

The images on this page were made by the commands shown, then copied into
`docs/guide/img/`. `check-docs` runs the commands but does not compare the
images.

## One molecule

`depict` writes one `<svg>` element per input line, one after another, so
redirect to a file when you want one image:

```console
$ echo 'CC(=O)Oc1ccccc1C(=O)O aspirin' | zchem depict --legend > aspirin.svg
$ head -c 62 aspirin.svg
<svg xmlns="http://www.w3.org/2000/svg" width="210" height="18
```

![aspirin](img/aspirin.svg)

Options of `svg.Options` that matter most: `--bond-length` (pixels, 36 by
default), `--size WxH` (fixed image, drawing fitted to it), `--background`,
`--no-color` (one colour, taken from the surrounding text so the image follows
a dark page), `--methyl` (label terminal carbons).

<!-- zig: examples/zig/drawing_basic.zig#one -->
```zig
var mol = try zchem.parseSmiles(allocator, "C[C@H](N)C(=O)O", .{});
defer mol.deinit();

const svg = try zchem.svg.write(allocator, &mol, .{
    .stereo_labels = true, // (S) next to the centre
    .atom_indices = true,
    .legend = "L-alanine",
});
defer allocator.free(svg);
```

The result is owned by the caller. RDKit equivalent: `rdMolDraw2D.MolDraw2DSVG`
and `MolToImage`.

## Annotations: indices, CIP labels, maps

All off by default, so a plain drawing is unchanged.

```console
$ echo 'N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O L-tryptophan' | zchem depict --indices --stereo --legend > trp.svg
$ grep -c '<text' trp.svg
20
```

![L-tryptophan with indices and CIP labels](img/trp.svg)

- `--indices` and `--bond-indices`: zero-based atom and bond indices, the
  numbers `zchem cip`, `match` and the Zig API use.
- `--stereo`: CIP labels (R/S, E/Z) and enhanced stereo groups (`abs`, `or1`,
  `and1`).
- `--wavy`: a wavy bond on every unspecified stereocentre.
- `--no-maps`: hide atom map numbers (shown by default).

In Zig, `atom_labels`, `atom_notes` and `bond_notes` replace atom symbols or
add small text beside atoms and bonds; `atom_highlights` and `bond_highlights`
take a colour and radius for each.

## Highlighting a substructure

`--highlight SMARTS` marks the atoms of the first match (and the bonds
between them):

```console
$ echo 'CC(=O)Oc1ccccc1C(=O)O aspirin' | zchem depict --highlight 'C(=O)[OH]' --legend > acid.svg
$ grep -c '#ffd24a' acid.svg
1
```

![the carboxylic acid group highlighted](img/acid.svg)

<!-- zig: examples/zig/drawing_basic.zig#highlight -->
```zig
var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer mol.deinit();
var acid = try zchem.parseSmarts(allocator, "C(=O)[OH]", .{});
defer acid.deinit();

const match = (try zchem.getSubstructMatch(allocator, &mol, &acid, .{})).?;
defer allocator.free(match);

const svg = try zchem.svg.write(allocator, &mol, .{
    .highlight_atoms = match,
    .highlight_color = "#ffd24a",
    .background = "white",
});
defer allocator.free(svg);
```

## Grids

`--grid COLS` puts the molecules of the input into one image; `--cell WxH`
sets the size of a cell (default 260x220), and `--legend` writes the name under
each molecule.

```console
$ zchem depict --grid 2 --legend drugs.smi > drugs.svg
$ head -1 drugs.svg
<svg xmlns="http://www.w3.org/2000/svg" width="520" height="880" viewBox="0 0 520 880">
```

![the drugs of the examples in a grid](img/drugs.svg)

<!-- zig: examples/zig/drawing_basic.zig#grid -->
```zig
const smiles = [_][]const u8{ "c1ccccc1O", "CCN(CC)CC", "C1CCCCC1" };
var mols: [smiles.len]zchem.Mol = undefined;
var pointers: [smiles.len]*zchem.Mol = undefined;
for (smiles, &mols, &pointers) |text, *mol, *pointer| {
    mol.* = try zchem.parseSmiles(allocator, text, .{});
    pointer.* = mol;
}
defer for (&mols) |*mol| mol.deinit();

const svg = try zchem.svg.writeGrid(allocator, &pointers, .{
    .columns = 2,
    .legends = &.{ "phenol", "triethylamine", "cyclohexane" },
    .border = "#888888",
});
defer allocator.free(svg);
```

Molecules keep their natural bond length in a grid unless
`GridOptions.scale_up` is set, so methanol and a steroid have bonds of one
length. RDKit equivalent: `MolsToGridImage`.

## Reactions

`--reaction TEXT` draws `reactants>agents>products` (SMILES, or SMARTS whose
atoms are valid SMILES); no input is read. `--maps` shows atom maps.

```console
$ zchem depict --reaction 'CC(=O)O.OCC>[H+]>CC(=O)OCC.O' > ester.svg
$ head -1 ester.svg
<svg xmlns="http://www.w3.org/2000/svg" width="603" height="99" viewBox="0.00 0.00 602.82 98.99">
```

![Fischer esterification](img/ester.svg)

<!-- zig: examples/zig/drawing_reaction_align.zig#reaction -->
```zig
var acid = try zchem.parseSmiles(allocator, "CC(=O)O", .{});
defer acid.deinit();
var alcohol = try zchem.parseSmiles(allocator, "OCC", .{});
defer alcohol.deinit();
var ester = try zchem.parseSmiles(allocator, "CC(=O)OCC", .{});
defer ester.deinit();
var water = try zchem.parseSmiles(allocator, "O", .{});
defer water.deinit();

const svg = try zchem.svg.writeReaction(
    allocator,
    &.{ &acid, &alcohol }, // reactants
    &.{}, // agents, drawn above the arrow
    &.{ &ester, &water }, // products
    .{ .legend = "Fischer esterification" },
);
defer allocator.free(svg);
```

RDKit equivalent: `Draw.ReactionToImage`.

## One orientation for a series

`--align-to TEMPLATE` (a SMILES, or a SMARTS whose first match sets the
layout) draws every molecule that contains the template with those atoms at
the template's own coordinates, the rest laid out around them. A molecule
without the template keeps its own layout, and `depict` says so on standard
error. `--straighten` rotates drawings so bonds lie on multiples of 30
degrees.

```console
$ zchem depict --grid 2 --legend --align-to 'c1ccc2[nH]ccc2c1' drawing_series.smi > series.svg
$ head -1 series.svg
<svg xmlns="http://www.w3.org/2000/svg" width="520" height="440" viewBox="0 0 520 440">
```

![a series of indoles on one scaffold](img/series.svg)

<!-- zig: examples/zig/drawing_reaction_align.zig#align -->
```zig
// The reference needs 2D coordinates: draw it first.
var reference = try zchem.parseSmiles(allocator, "c1ccc2[nH]ccc2c1", .{});
defer reference.deinit();
_ = try zchem.compute2DCoords(allocator, &reference, .{});

var mol = try zchem.parseSmiles(allocator, "Cc1ccc2[nH]cc(CCN)c2c1", .{});
defer mol.deinit();

// false (molecule unchanged) when the reference is not a substructure.
const found = try zchem.depict_align.generateMatchingStructure(allocator, &mol, &reference, .{});
```

`depict_align.alignDepiction` instead moves a finished depiction rigidly onto
a reference. With `--molfile`, `depict` writes the computed layouts as an SD
file instead of drawings, so the aligned coordinates can be used elsewhere.
RDKit equivalent: `rdDepictor.GenerateDepictionMatching2DStructure`,
`AlignMolToTemplate2D`.

## Atom weights

`--weights crippen|gasteiger` draws a circle on every atom with the size of
its Crippen logP contribution (or Gasteiger charge): red positive, blue
negative. It is a simplified similarity map without the contour plot.

```console
$ echo 'Oc1ccccc1 phenol' | zchem depict --weights crippen --legend > weights.svg
$ grep -c 'rgba(' weights.svg
7
```

![Crippen contributions of phenol](img/weights.svg)

<!-- zig: examples/zig/drawing_reaction_align.zig#weights -->
```zig
var mol = try zchem.parseSmiles(allocator, "Oc1ccccc1", .{});
defer mol.deinit();
var model = try zchem.crippen.Model.init(allocator);
defer model.deinit();

const logp = try allocator.alloc(f64, mol.numAtoms());
defer allocator.free(logp);
const mr = try allocator.alloc(f64, mol.numAtoms());
defer allocator.free(mr);
try model.atomContribs(allocator, &mol, logp, mr);

var arena: std.heap.ArenaAllocator = .init(allocator);
defer arena.deinit();
const circles = try zchem.svg.weightHighlights(arena.allocator(), logp, .{});

const svg = try zchem.svg.write(allocator, &mol, .{ .atom_highlights = circles });
defer allocator.free(svg);
```

RDKit equivalent: `SimilarityMaps.GetSimilarityMapFromWeights` (without
the contours).

## Limits

Substructure matches, fingerprint-bit atoms or any list of atom indices can
be drawn by passing them to `highlight_atoms` as above. The layout is a
quality measure, not a pass mark: the README's validation section
([compare_depict.py](../../README.md#validation)) lists how it was tested, and
[docs/rdkit-differences.md](../rdkit-differences.md) what differs from RDKit.
A stereocentre that no wedge can express is reported on standard error when
a layout is written to a Molfile.

Back to the [index](README.md).
