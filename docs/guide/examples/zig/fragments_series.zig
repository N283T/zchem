//! Core replacement, R-group decomposition and matched molecular pairs.

const std = @import("std");
const zchem = @import("zchem");

test "replace a core" {
    const allocator = std.testing.allocator;

    // region: replace_core
    var mol = try zchem.parseSmiles(allocator, "Cc1ccc(cc1)C(=O)NCC", .{});
    defer mol.deinit();
    var core = try zchem.parseSmarts(allocator, "c1ccccc1", .{});
    defer core.deinit();

    // null when the core does not match
    var chains = (try zchem.rgroup.replaceCore(allocator, &mol, &core, .{})).?;
    defer chains.deinit();
    // endregion

    const s = try zchem.writeSmiles(allocator, &chains, .{});
    defer allocator.free(s);
    try std.testing.expectEqualStrings("[1*]C(=O)NCC.[2*]C", s);
}

test "R-group decomposition" {
    const allocator = std.testing.allocator;

    // region: decompose
    var core_mol = try zchem.parseSmiles(allocator, "c1ccccc1C(=O)N", .{});
    defer core_mol.deinit();
    var core = try zchem.rgroup_decomp.Core.fromMol(allocator, &core_mol);
    defer core.deinit();

    var a = try zchem.parseSmiles(allocator, "Cc1ccc(cc1)C(=O)NCC", .{});
    defer a.deinit();
    var b = try zchem.parseSmiles(allocator, "Clc1ccc(cc1)C(=O)NCC", .{});
    defer b.deinit();

    var table = try zchem.rgroup_decomp.decompose(allocator, &core, &.{ &a, &b }, .{});
    defer table.deinit();
    // table.labels are the R numbers; each row has the core and one
    // optional SMILES per label; table.unmatched lists input indices.
    // endregion

    try std.testing.expectEqual(@as(usize, 2), table.rows.len);
    try std.testing.expectEqual(@as(usize, 2), table.labels.len);
    try std.testing.expectEqualStrings("[*:1]CC", table.rows[0].groups[0].?);
    try std.testing.expectEqualStrings("[*:2]C", table.rows[0].groups[1].?);
    try std.testing.expectEqualStrings("[*:2]Cl", table.rows[1].groups[1].?);
    try std.testing.expectEqual(@as(usize, 0), table.unmatched.len);
}

test "matched molecular pair fragmentations" {
    const allocator = std.testing.allocator;

    // region: mmpa
    var mol = try zchem.parseSmiles(allocator, "c1ccccc1OC", .{});
    defer mol.deinit();

    // One cut (core empty) up to three cuts; here exactly two.
    var result = try zchem.mmpa.fragmentMol(allocator, &mol, .{ .min_cuts = 2, .max_cuts = 2 });
    defer result.deinit();
    const first = result.items[0]; // .core is null for a single cut
    // endregion

    try std.testing.expectEqualStrings("[*:1]O[*:2]", first.core.?);
    try std.testing.expectEqualStrings("[*:1]C.[*:2]c1ccccc1", first.chains);
}
