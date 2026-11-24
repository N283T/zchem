//! Scaffold trees, ring systems, functional groups, building molecules,
//! RASCAL, Fraggle and the substructure library.

const std = @import("std");
const zchem = @import("zchem");

test "scaffold tree of one molecule" {
    const allocator = std.testing.allocator;

    // region: scaffold_tree
    var mol = try zchem.parseSmiles(allocator, "c1ccccc1CC(=O)NC1CC1", .{});
    defer mol.deinit();

    // The molecule's scaffold first, then one ring fewer at each level.
    const levels = try zchem.scaffold_tree.tree(allocator, &mol);
    defer zchem.scaffold_tree.freeScaffolds(allocator, levels);
    // levels[0].smiles is "O=C(Cc1ccccc1)NC1CC1", levels[1] a single ring;
    // levels[i].rule is the rule of Schuffenhauer et al. that chose it.
    // endregion

    try std.testing.expectEqual(@as(usize, 2), levels.len);
    try std.testing.expectEqual(@as(u32, 2), levels[0].n_rings);
    try std.testing.expectEqual(@as(u32, 1), levels[1].n_rings);
}

test "ring systems and functional groups" {
    const allocator = std.testing.allocator;

    var mol = try zchem.parseSmiles(allocator, "Cn1cnc2c1c(=O)n(C)c(=O)n2C", .{});
    defer mol.deinit();

    // region: rings
    const systems = try zchem.ring_analysis.ringSystems(allocator, &mol);
    defer zchem.ring_analysis.freeRingSystems(allocator, systems);
    // One fused system of two rings: kind, fusion atoms, hetero atoms.
    const kind = systems[0].kind; // .fused
    const hetero = systems[0].n_hetero_atoms;
    // endregion

    try std.testing.expectEqual(@as(usize, 1), systems.len);
    try std.testing.expectEqual(@as(usize, 2), systems[0].nRings());
    try std.testing.expect(kind == .fused);
    try std.testing.expectEqual(@as(u32, 4), hetero);

    // region: ifg
    var finder = try zchem.functional_groups.Finder.init(allocator);
    defer finder.deinit();
    const groups = try finder.identify(allocator, &mol);
    defer zchem.functional_groups.freeGroups(allocator, groups);
    // Each group has its atoms and a SMILES of the group in its carbon
    // environment, groups[i].type.
    // endregion

    try std.testing.expect(groups.len > 0);
}

test "build molecules from BRICS fragments, and zip" {
    const allocator = std.testing.allocator;

    // region: brics_build
    var rules = try zchem.brics_build.Rules.init(allocator);
    defer rules.deinit();

    var fragments = [_]zchem.Mol{
        try zchem.parseSmiles(allocator, "[4*]CCC", .{}),
        try zchem.parseSmiles(allocator, "[3*]OC", .{}),
    };
    defer for (&fragments) |*f| f.deinit();

    var builder = try zchem.brics_build.Builder.init(allocator, &rules, &fragments, null, .{ .max_depth = 1 });
    defer builder.deinit();
    var first = (try builder.next()).?; // the caller owns each molecule
    defer first.deinit();
    // endregion

    try std.testing.expectEqual(@as(usize, 5), first.numAtoms());

    // region: molzip
    // Join two parts at the dummies with the same atom map number.
    var left = try zchem.parseSmiles(allocator, "c1ccccc1[*:1]", .{});
    defer left.deinit();
    var right = try zchem.parseSmiles(allocator, "[*:1]CC(=O)O", .{});
    defer right.deinit();
    var joined = try zchem.molzip.zip(allocator, &.{ &left, &right }, .{});
    defer joined.deinit();
    // endregion

    try std.testing.expectEqual(@as(usize, 10), joined.numAtoms());
}

test "similarity by maximum common edge subgraph and Fraggle" {
    const allocator = std.testing.allocator;

    // region: rascal
    var a = try zchem.parseSmiles(allocator, "c1ccccc1CCc1ccncc1", .{});
    defer a.deinit();
    var b = try zchem.parseSmiles(allocator, "c1ccccc1Cc1ccncc1", .{});
    defer b.deinit();

    var mces = try zchem.rascal.findMces(allocator, &a, &b, .{ .similarity_threshold = 0.5 });
    defer mces.deinit();
    // Each result has the bonds and atoms matched, a SMARTS for both
    // molecules and the Johnson similarity.
    const best = mces.items[0];
    const johnson = best.similarity; // 0.863
    // endregion

    try std.testing.expectApproxEqAbs(@as(f64, 0.8633), johnson, 0.0001);

    // region: fraggle
    // The query a and the reference b, as above.
    var result = try zchem.fraggle.similarity(allocator, &a, &b, .{});
    defer result.deinit(allocator);
    // result.similarity, and result.fragment: the part of the query that
    // gave it (null when the similarity is 0).
    // endregion

    try std.testing.expect(result.similarity > 0.5);
    try std.testing.expect(result.fragment != null);
}

test "a substructure library" {
    const allocator = std.testing.allocator;

    // region: sublib
    var library = try zchem.substruct_library.Library.init(allocator, .{});
    defer library.deinit();
    _ = try library.addSmiles("CC(=O)Oc1ccccc1C(=O)O", "aspirin");
    _ = try library.addSmiles("c1ccccc1", "benzene");
    _ = try library.addSmiles("CCO", "ethanol");

    var query = try zchem.parseSmarts(allocator, "C(=O)O", .{});
    defer query.deinit();
    var pool = try zchem.parallel.Pool.init(allocator, std.testing.io, 1);
    defer pool.deinit();

    // Indices of the molecules that contain the pattern, in library order;
    // the pattern fingerprints screen before the matcher runs.
    const hits = try library.getMatches(allocator, &pool, &query, .{});
    defer allocator.free(hits);
    // endregion

    try std.testing.expectEqualSlices(u32, &.{0}, hits);
    try std.testing.expectEqualStrings("aspirin", library.label(hits[0]));
}
