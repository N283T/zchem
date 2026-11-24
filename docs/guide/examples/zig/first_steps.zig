//! Getting started: parse a SMILES string, write it back, take its weight.

const std = @import("std");
const zchem = @import("zchem");

test "parse, write and weigh a molecule" {
    const allocator = std.testing.allocator;

    // region: first
    var mol = try zchem.parseSmiles(allocator, "OC(=O)[C@H](C)N", .{});
    defer mol.deinit();

    const smiles = try zchem.writeSmiles(allocator, &mol, .{});
    defer allocator.free(smiles);

    const weight = zchem.descriptors.molWeight(&mol);
    // endregion

    try std.testing.expectEqualStrings("C[C@H](N)C(=O)O", smiles);
    try std.testing.expectApproxEqAbs(@as(f64, 89.094), weight, 0.001);
}

test "a failed parse says where" {
    const allocator = std.testing.allocator;

    // region: errors
    var diagnostic: zchem.Diagnostic = .{};
    const result = zchem.parseSmiles(allocator, "C1CC", .{ .diagnostic = &diagnostic });
    // endregion

    try std.testing.expect(std.meta.isError(result));
    try std.testing.expect(diagnostic.message.len > 0);
}
