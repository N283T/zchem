//! Drawing: one molecule as SVG, with options, and a grid.

const std = @import("std");
const zchem = @import("zchem");

test "draw one molecule with CIP labels and atom indices" {
    const allocator = std.testing.allocator;

    // region: one
    var mol = try zchem.parseSmiles(allocator, "C[C@H](N)C(=O)O", .{});
    defer mol.deinit();

    const svg = try zchem.svg.write(allocator, &mol, .{
        .stereo_labels = true, // (S) next to the centre
        .atom_indices = true,
        .legend = "L-alanine",
    });
    defer allocator.free(svg);
    // endregion

    try std.testing.expect(std.mem.startsWith(u8, svg, "<svg "));
    try std.testing.expect(std.mem.indexOf(u8, svg, "L-alanine") != null);
}

test "highlight the atoms of a match" {
    const allocator = std.testing.allocator;

    // region: highlight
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
    // endregion

    try std.testing.expect(std.mem.indexOf(u8, svg, "#ffd24a") != null);
}

test "a grid of molecules with legends" {
    const allocator = std.testing.allocator;

    // region: grid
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
    // endregion

    try std.testing.expect(std.mem.indexOf(u8, svg, "triethylamine") != null);
}
