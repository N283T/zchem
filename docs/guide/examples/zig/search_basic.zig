//! Substructure search with SMARTS and with a molecule as the pattern.

const std = @import("std");
const zchem = @import("zchem");

test "has a match, list the matches, count them" {
    const allocator = std.testing.allocator;

    // region: smarts
    var aspirin = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer aspirin.deinit();

    var acid = try zchem.parseSmarts(allocator, "[CX3](=O)[OX2H1]", .{});
    defer acid.deinit();

    const found = try zchem.hasSubstructMatch(allocator, &aspirin, &acid, .{});

    var matches = try zchem.getSubstructMatches(allocator, &aspirin, &acid, .{});
    defer matches.deinit();
    // Each match lists the molecule's atom for every atom of the pattern.
    const first = matches.get(0);
    // endregion

    try std.testing.expect(found);
    try std.testing.expectEqual(@as(usize, 1), matches.len());
    try std.testing.expectEqualSlices(zchem.AtomIdx, &.{ 10, 11, 12 }, first);
    try std.testing.expectEqual(@as(usize, 1), try zchem.countSubstructMatches(allocator, &aspirin, &acid, .{}));
}

test "a molecule as the pattern, with stereo" {
    const allocator = std.testing.allocator;

    // region: molecule
    var target = try zchem.parseSmiles(allocator, "C[C@H](N)C(=O)O", .{});
    defer target.deinit();
    var pattern_mol = try zchem.parseSmiles(allocator, "C[C@@H](N)C(=O)O", .{});
    defer pattern_mol.deinit();

    // The molecule is used the way RDKit uses one: element, charge and
    // bond order must agree.
    var pattern = try zchem.queryFromMol(allocator, &pattern_mol);
    defer pattern.deinit();

    const ignoring_stereo = try zchem.hasSubstructMatch(allocator, &target, &pattern, .{});
    const with_stereo = try zchem.hasSubstructMatch(allocator, &target, &pattern, .{ .use_chirality = true });
    // endregion

    try std.testing.expect(ignoring_stereo);
    try std.testing.expect(!with_stereo);
}
