//! Canonical SMILES, CIP labels, stereo groups and the SMILES dialect.

const std = @import("std");
const zchem = @import("zchem");

test "canonical SMILES does not depend on the input order" {
    const allocator = std.testing.allocator;

    // region: canonical
    const inputs = [_][]const u8{ "OC(=O)c1ccccc1OC(C)=O", "CC(=O)Oc1ccccc1C(O)=O", "c1ccc(c(c1)C(=O)O)OC(=O)C" };
    var first: ?[]u8 = null;
    defer if (first) |f| allocator.free(f);
    for (inputs) |text| {
        var mol = try zchem.parseSmiles(allocator, text, .{});
        defer mol.deinit();
        const canonical = try zchem.writeSmiles(allocator, &mol, .{});
        if (first) |f| {
            defer allocator.free(canonical);
            try std.testing.expectEqualStrings(f, canonical);
        } else first = canonical;
    }
    // endregion
    try std.testing.expectEqualStrings("CC(=O)Oc1ccccc1C(=O)O", first.?);
}

test "random SMILES, the same molecule" {
    const allocator = std.testing.allocator;

    // region: shuffle
    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();

    const random = try zchem.writeSmiles(allocator, &mol, .{ .shuffle_seed = 3 });
    defer allocator.free(random);

    var again = try zchem.parseSmiles(allocator, random, .{});
    defer again.deinit();
    const canonical = try zchem.writeSmiles(allocator, &again, .{});
    defer allocator.free(canonical);
    // endregion
    try std.testing.expectEqualStrings("CC(=O)Oc1ccccc1C(=O)O", canonical);
}

test "CIP labels of centres and double bonds" {
    const allocator = std.testing.allocator;

    // region: cip
    var mol = try zchem.parseSmiles(allocator, "C/C=C/[C@H](N)C(=O)O", .{});
    defer mol.deinit();

    var labels = try zchem.cip.assign(allocator, &mol, .{});
    defer labels.deinit();

    // labels.atoms[i] and labels.bonds[j] are a zchem.cip.Label each.
    const centre = labels.atoms[3];
    const double_bond = labels.bonds[mol.bondBetween(1, 2).?];
    // endregion

    try std.testing.expectEqualStrings("S", centre.text());
    try std.testing.expectEqualStrings("E", double_bond.text());
}

test "unspecified centres" {
    const allocator = std.testing.allocator;

    // region: centres
    var mol = try zchem.parseSmiles(allocator, "C[C@H](O)C(F)Cl", .{});
    defer mol.deinit();

    // All tetrahedral centres, specified or not, and the unspecified ones.
    const total = try zchem.descriptors.stereocenterCount(allocator, &mol);
    const unspecified = try zchem.descriptors.unspecifiedStereocenterCount(allocator, &mol);
    // endregion
    try std.testing.expectEqual(@as(u32, 2), total);
    try std.testing.expectEqual(@as(u32, 1), unspecified);
}

test "the SMILES dialect of a lone-pair centre" {
    const allocator = std.testing.allocator;

    // region: dialect
    const text = "C[S@+]1CCCC1C";
    var as_opensmiles = try zchem.parseSmiles(allocator, text, .{});
    defer as_opensmiles.deinit();
    var as_rdkit = try zchem.parseSmiles(allocator, text, .{ .smiles_dialect = .rdkit });
    defer as_rdkit.deinit();

    const a = try zchem.writeSmiles(allocator, &as_opensmiles, .{});
    defer allocator.free(a);
    const b = try zchem.writeSmiles(allocator, &as_rdkit, .{});
    defer allocator.free(b);
    // endregion
    try std.testing.expect(!std.mem.eql(u8, a, b));
}

test "enhanced stereo groups" {
    const allocator = std.testing.allocator;

    // region: groups
    var mol = try zchem.parseSmiles(allocator, "C[C@H](O)[C@H](C)F |o1:1,3|", .{});
    defer mol.deinit();

    for (mol.stereo_groups.items) |group| {
        // group.kind: .abs, .@"or" or .@"and"; group.atoms: the centres
        try std.testing.expectEqual(zchem.StereoGroupKind.@"or", group.kind);
        try std.testing.expectEqual(@as(usize, 2), group.atoms.len);
    }

    // Writing it without .cx drops the group; with .cx it is kept.
    const cx = try zchem.writeSmiles(allocator, &mol, .{ .cx = true });
    defer allocator.free(cx);
    // endregion
    try std.testing.expect(std.mem.indexOf(u8, cx, "|o1:") != null);
}
