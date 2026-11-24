//! Query adjustment, tautomer-insensitive search and maximum common
//! substructure.

const std = @import("std");
const zchem = @import("zchem");

test "adjust a query molecule so that its atoms keep their degree" {
    const allocator = std.testing.allocator;

    // region: adjust
    var core_mol = try zchem.parseSmiles(allocator, "c1ccccc1", .{});
    defer core_mol.deinit();
    // The defaults of RDKit's AdjustQueryProperties: adjustDegree is on.
    var core = try zchem.query_adjust.adjust(allocator, &core_mol, .{});
    defer core.deinit();

    var toluene = try zchem.parseSmiles(allocator, "Cc1ccccc1", .{});
    defer toluene.deinit();
    var benzene = try zchem.parseSmiles(allocator, "c1ccccc1", .{});
    defer benzene.deinit();

    // Every ring atom of the pattern has degree 2, so a substituted ring
    // does not match; the plain molecule query matches both.
    const toluene_hit = try zchem.hasSubstructMatch(allocator, &toluene, &core, .{});
    const benzene_hit = try zchem.hasSubstructMatch(allocator, &benzene, &core, .{});
    // endregion

    try std.testing.expect(!toluene_hit);
    try std.testing.expect(benzene_hit);
}

test "tautomer query" {
    const allocator = std.testing.allocator;

    // region: tautomer
    var hydroxypyridine = try zchem.parseSmiles(allocator, "Oc1ncccc1", .{});
    defer hydroxypyridine.deinit();
    var pyridone = try zchem.parseSmiles(allocator, "O=c1cccc[nH]1", .{});
    defer pyridone.deinit();

    var tq = try zchem.tautomer_query.TautomerQuery.init(allocator, &hydroxypyridine);
    defer tq.deinit();
    const tautomer_hit = try tq.hasMatch(allocator, &pyridone);

    var plain = try zchem.queryFromMol(allocator, &hydroxypyridine);
    defer plain.deinit();
    const plain_hit = try zchem.hasSubstructMatch(allocator, &pyridone, &plain, .{});
    // endregion

    try std.testing.expect(tautomer_hit);
    try std.testing.expect(!plain_hit);
}

test "maximum common substructure" {
    const allocator = std.testing.allocator;

    // region: mcs
    var a = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer a.deinit();
    var b = try zchem.parseSmiles(allocator, "OC(=O)c1ccccc1O", .{});
    defer b.deinit();

    var result = try zchem.mcs.findMcs(allocator, &.{ &a, &b }, .{});
    defer result.deinit();
    // result.smarts is the substructure, result.mappings the atoms of each
    // molecule that correspond to it.
    // endregion

    try std.testing.expectEqual(@as(u32, 10), result.num_atoms);
    try std.testing.expectEqual(@as(u32, 10), result.num_bonds);
    try std.testing.expectEqual(@as(usize, 2), result.mappings.len);
}
