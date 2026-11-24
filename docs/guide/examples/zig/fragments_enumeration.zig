//! Stereoisomers, resonance structures and scaffold networks.

const std = @import("std");
const zchem = @import("zchem");

test "enumerate stereoisomers" {
    const allocator = std.testing.allocator;

    // region: stereoisomers
    var mol = try zchem.parseSmiles(allocator, "CC(O)C(F)C", .{});
    defer mol.deinit();

    var isomers = try zchem.stereoisomers.enumerate(allocator, &mol, .{});
    defer isomers.deinit();
    // isomers.mols and isomers.smiles, sorted by SMILES
    // endregion

    try std.testing.expectEqual(@as(usize, 4), isomers.len());
    try std.testing.expectEqualStrings("C[C@@H](O)[C@@H](C)F", isomers.smiles[0]);
}

test "resonance structures" {
    const allocator = std.testing.allocator;

    // region: resonance
    var mol = try zchem.parseSmiles(allocator, "CC=CC=CC=O", .{});
    defer mol.deinit();

    var result = try zchem.resonance.enumerate(allocator, &mol, .{ .unconstrained_cations = true });
    defer result.deinit();
    // result.smiles: canonical SMILES, most important first
    // endregion

    try std.testing.expectEqual(@as(usize, 3), result.smiles.len);
    try std.testing.expectEqualStrings("CC=CC=CC=O", result.smiles[0]);
}

test "scaffold network" {
    const allocator = std.testing.allocator;

    // region: network
    var a = try zchem.parseSmiles(allocator, "c1ccccc1CCc1ccncc1", .{});
    defer a.deinit();
    var b = try zchem.parseSmiles(allocator, "c1ccccc1Cc1ccncc1", .{});
    defer b.deinit();

    var net = try zchem.scaffold_network.createDefault(allocator, &.{
        .{ .mol = &a },
        .{ .mol = &b },
    });
    defer net.deinit();
    // net.nodes (SMILES), net.counts, net.edges
    // endregion

    try std.testing.expect(net.nodes.items.len >= 2);
    try std.testing.expect(net.edges.items.len >= 1);
}
