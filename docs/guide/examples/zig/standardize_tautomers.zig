//! Tautomers and protonation states.

const std = @import("std");
const zchem = @import("zchem");

test "enumerate tautomers" {
    const allocator = std.testing.allocator;

    // region: enumerate
    var enumerator = try zchem.tautomer.TautomerEnumerator.init(allocator, .{});
    defer enumerator.deinit();

    var acetone = try zchem.parseSmiles(allocator, "CC(=O)C", .{});
    defer acetone.deinit();

    var result = try enumerator.enumerate(allocator, &acetone);
    defer result.deinit();
    // result.smiles holds the canonical SMILES, in sorted order
    // endregion

    try std.testing.expectEqual(@as(usize, 2), result.len());
    try std.testing.expectEqualStrings("C=C(C)O", result.smiles[0]);
    try std.testing.expectEqualStrings("CC(C)=O", result.smiles[1]);
    try std.testing.expectEqual(zchem.tautomer.Status.completed, result.status);
}

test "canonical tautomer" {
    const allocator = std.testing.allocator;

    // region: canonical
    var enumerator = try zchem.tautomer.TautomerEnumerator.init(allocator, .{});
    defer enumerator.deinit();

    var pyridone = try zchem.parseSmiles(allocator, "Oc1ccccn1", .{});
    defer pyridone.deinit();

    var canonical = try enumerator.canonicalize(allocator, &pyridone);
    defer canonical.deinit();
    // endregion

    const text = try zchem.writeSmiles(allocator, &canonical, .{});
    defer allocator.free(text);
    try std.testing.expectEqualStrings("O=c1cccc[nH]1", text);
}

test "protonation states" {
    const allocator = std.testing.allocator;

    // region: protonation
    var model = try zchem.protonation.Model.init(allocator);
    defer model.deinit();

    var lysine = try zchem.parseSmiles(allocator, "NCCCCC(=O)O", .{});
    defer lysine.deinit();

    // The default pH range is 6.4 to 8.4.
    var variants = try model.enumerate(allocator, &lysine, .{ .min_ph = 6.4, .max_ph = 8.4 });
    defer variants.deinit();
    // endregion

    try std.testing.expectEqual(@as(usize, 1), variants.smiles.len);
    try std.testing.expectEqualStrings("[NH3+]CCCCC([O-])=O", variants.smiles[0]);
}
