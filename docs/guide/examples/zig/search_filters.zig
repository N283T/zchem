//! Filter catalogs and chemical features.

const std = @import("std");
const zchem = @import("zchem");

test "structural alerts" {
    const allocator = std.testing.allocator;

    // region: filter
    // The patterns are compiled once, here, and used for every molecule.
    var catalog = try zchem.filter_catalog.Catalog.init(allocator, &zchem.filter_catalog.all);
    defer catalog.deinit();

    var mol = try zchem.parseSmiles(allocator, "CC(=O)C=C", .{});
    defer mol.deinit();

    var hits = try catalog.matches(allocator, &mol);
    defer hits.deinit();
    var michael = false;
    for (hits.items) |hit| {
        // hit.entry.name is the entry's name, hit.atoms(0) its first match.
        if (std.mem.eql(u8, hit.entry.name, "Michael_acceptor_1")) michael = true;
    }
    // endregion

    try std.testing.expect(michael);
}

test "chemical features" {
    const allocator = std.testing.allocator;

    // region: features
    var factory = try zchem.features.Factory.initBase(allocator);
    defer factory.deinit();

    var mol = try zchem.parseSmiles(allocator, "OC(=O)c1ccccc1O", .{});
    defer mol.deinit();

    var list = try factory.features(allocator, &mol, .{ .family = "Aromatic" });
    defer list.deinit();
    // One six-membered aromatic ring: list.items[0].atoms has its six atoms.
    // endregion

    try std.testing.expectEqual(@as(usize, 1), list.items.len);
    try std.testing.expectEqual(@as(usize, 6), list.items[0].atoms.len);
}
