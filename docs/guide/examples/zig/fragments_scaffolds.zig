//! Scaffolds, BRICS, RECAP and cutting chosen bonds.

const std = @import("std");
const zchem = @import("zchem");

test "Murcko and generic scaffold" {
    const allocator = std.testing.allocator;

    // region: murcko
    var mol = try zchem.parseSmiles(allocator, "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O", .{});
    defer mol.deinit();

    var scaffold = try zchem.scaffold.murckoScaffold(allocator, &mol);
    defer scaffold.deinit();
    var generic = try zchem.scaffold.genericScaffold(allocator, &scaffold);
    defer generic.deinit();
    // endregion

    const s = try zchem.writeSmiles(allocator, &scaffold, .{});
    defer allocator.free(s);
    const g = try zchem.writeSmiles(allocator, &generic, .{});
    defer allocator.free(g);
    try std.testing.expectEqualStrings("c1ccccc1", s);
    try std.testing.expectEqualStrings("C1CCCCC1", g);
}

test "BRICS fragments" {
    const allocator = std.testing.allocator;

    // region: brics
    // The compiled BRICS reactions are built once and reused.
    var brics = try zchem.brics.Brics.init(allocator);
    defer brics.deinit();

    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();

    const fragments = try brics.decompose(allocator, &mol, .{});
    defer zchem.brics.freeSmiles(allocator, fragments);
    // fragments: sorted canonical SMILES with labelled dummy atoms
    // endregion

    try std.testing.expectEqual(@as(usize, 4), fragments.len);
    try std.testing.expectEqualStrings("[1*]C(C)=O", fragments[0]);
    try std.testing.expectEqualStrings("[6*]C(=O)O", fragments[3]);
}

test "RECAP leaves" {
    const allocator = std.testing.allocator;

    // region: recap
    var recap = try zchem.recap.Recap.init(allocator);
    defer recap.deinit();

    var mol = try zchem.parseSmiles(allocator, "CC(=O)Nc1ccc(O)cc1", .{});
    defer mol.deinit();

    var hierarchy = try recap.decompose(allocator, &mol, .{});
    defer hierarchy.deinit();
    const leaves = try hierarchy.leaves(allocator);
    defer zchem.brics.freeSmiles(allocator, leaves);
    // endregion

    try std.testing.expectEqual(@as(usize, 2), leaves.len);
    try std.testing.expectEqualStrings("*C(C)=O", leaves[0]);
    try std.testing.expectEqualStrings("*Nc1ccc(O)cc1", leaves[1]);
}

test "cut chosen bonds" {
    const allocator = std.testing.allocator;

    // region: on_bonds
    var mol = try zchem.parseSmiles(allocator, "CCOC", .{});
    defer mol.deinit();

    // Bond 1 is the C-O bond of the ethyl group. Atoms keep their indices,
    // two dummy atoms are added; by default they are labelled with the
    // index of the atom they replace.
    var cut = try zchem.fragment.fragmentOnBonds(allocator, &mol, &.{1}, .{});
    defer cut.deinit();
    // endregion

    const s = try zchem.writeSmiles(allocator, &cut, .{});
    defer allocator.free(s);
    try std.testing.expectEqualStrings("[1*]OC.[2*]CC", s);
}
