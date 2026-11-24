//! Drawing: reactions, depictions aligned to a scaffold, atom weights.

const std = @import("std");
const zchem = @import("zchem");

test "draw a reaction" {
    const allocator = std.testing.allocator;

    // region: reaction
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
    // endregion

    try std.testing.expect(std.mem.indexOf(u8, svg, "Fischer esterification") != null);
}

test "draw a molecule on the layout of a scaffold" {
    const allocator = std.testing.allocator;

    // region: align
    // The reference needs 2D coordinates: draw it first.
    var reference = try zchem.parseSmiles(allocator, "c1ccc2[nH]ccc2c1", .{});
    defer reference.deinit();
    _ = try zchem.compute2DCoords(allocator, &reference, .{});

    var mol = try zchem.parseSmiles(allocator, "Cc1ccc2[nH]cc(CCN)c2c1", .{});
    defer mol.deinit();

    // false (molecule unchanged) when the reference is not a substructure.
    const found = try zchem.depict_align.generateMatchingStructure(allocator, &mol, &reference, .{});
    // endregion

    try std.testing.expect(found);
    const svg = try zchem.svg.write(allocator, &mol, .{});
    defer allocator.free(svg);
    try std.testing.expect(std.mem.startsWith(u8, svg, "<svg "));
}

test "Crippen contributions as circles" {
    const allocator = std.testing.allocator;

    // region: weights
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
    // endregion

    try std.testing.expect(circles.len > 0);
    try std.testing.expect(std.mem.indexOf(u8, svg, "rgba(") != null);
}
