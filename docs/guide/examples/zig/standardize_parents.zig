//! Standardization: fragments, charge parent, super parent, clean-up.

const std = @import("std");
const zchem = @import("zchem");

fn canonical(allocator: std.mem.Allocator, mol: *zchem.Mol) ![]u8 {
    return zchem.writeSmiles(allocator, mol, .{});
}

test "largest fragment of a salt" {
    const allocator = std.testing.allocator;

    // region: largest
    var salt = try zchem.parseSmiles(allocator, "C[C@H]([NH3+])C(=O)[O-].[Na+].[Cl-]", .{});
    defer salt.deinit();

    var largest = try zchem.standardize.largestFragment(allocator, &salt, .{});
    defer largest.deinit();
    // endregion

    const text = try canonical(allocator, &largest);
    defer allocator.free(text);
    try std.testing.expectEqualStrings("C[C@H]([NH3+])C([O-])=O", text);
}

test "charge parent" {
    const allocator = std.testing.allocator;

    // region: charge_parent
    var salt = try zchem.parseSmiles(allocator, "C[C@H]([NH3+])C(=O)[O-].[Na+].[Cl-]", .{});
    defer salt.deinit();

    // The patterns are compiled once; reuse the Uncharger for every molecule.
    var uncharger = try zchem.standardize.Uncharger.init(allocator);
    defer uncharger.deinit();
    var parent = try zchem.standardize.chargeParent(&uncharger, allocator, &salt, .{});
    defer parent.deinit();
    // endregion

    const text = try canonical(allocator, &parent);
    defer allocator.free(text);
    try std.testing.expectEqualStrings("C[C@H](N)C(=O)O", text);
}

test "super parent with the Standardizer" {
    const allocator = std.testing.allocator;

    // region: super_parent
    var standardizer = try zchem.standardize.Standardizer.init(allocator, .{});
    defer standardizer.deinit();

    var mol = try zchem.parseSmiles(allocator, "[13CH3][C@H]([NH3+])C(=O)[O-].[Na+]", .{});
    defer mol.deinit();

    // fragment, charge, isotope, stereo and tautomer parent in one call;
    // `false`: run the clean-up first.
    var super = try standardizer.parent(allocator, &mol, .super, false);
    defer super.deinit();
    // endregion

    const text = try canonical(allocator, &super);
    defer allocator.free(text);
    try std.testing.expectEqualStrings("CC(N)C(=O)O", text);
}

test "cleanup normalizes a nitro group" {
    const allocator = std.testing.allocator;

    // region: cleanup
    var standardizer = try zchem.standardize.Standardizer.init(allocator, .{});
    defer standardizer.deinit();

    var nitro = try zchem.parseSmiles(allocator, "CN(=O)=O", .{});
    defer nitro.deinit();
    var cleaned = try standardizer.cleanup(allocator, &nitro);
    defer cleaned.deinit();
    // endregion

    const text = try canonical(allocator, &cleaned);
    defer allocator.free(text);
    try std.testing.expectEqualStrings("C[N+]([O-])=O", text);
}
