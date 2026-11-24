//! 3D pharmacophores, feature maps and fingerprints of conformers.

const std = @import("std");
const zchem = @import("zchem");

test "match a pharmacophore in a conformer" {
    const allocator = std.testing.allocator;

    // region: pharm3d
    var mol = try zchem.parseSmiles(allocator, "Nc1ccccc1C(=O)O", .{});
    defer mol.deinit();
    var conformer = try zchem.embed.embed(allocator, &mol, .{ .seed = 3 });
    defer conformer.deinit();

    var factory = try zchem.features.Factory.initBase(allocator);
    defer factory.deinit();
    var feats = try factory.features(allocator, &conformer, .{});
    defer feats.deinit();

    // A donor and an aromatic ring; the positions only name the families,
    // the bounds say how far apart the features may be (angstroms).
    const wanted = [_]zchem.pharm3d.Feature{
        .{ .family = "Donor", .pos = .{ 0, 0, 0 } },
        .{ .family = "Aromatic", .pos = .{ 0, 0, 0 } },
    };
    var p = try zchem.pharm3d.Pharmacophore.initUnbounded(allocator, &wanted);
    defer p.deinit();
    try p.setLowerBound(0, 1, 3.0);
    try p.setUpperBound(0, 1, 8.0);

    // Every assignment of molecule features to the pharmacophore's; each
    // item holds, per pharmacophore feature, an index into feats.items.
    var matches = try zchem.pharm3d.getAllPharmacophoreMatches(
        allocator,
        &conformer,
        feats.items,
        &p,
        .{ .limit = 10 },
    );
    defer matches.deinit();
    // endregion

    try std.testing.expect(matches.items.len >= 1);
    try std.testing.expectEqual(@as(usize, 2), matches.items[0].len);
}

test "score a conformer against a feature map" {
    const allocator = std.testing.allocator;

    var mol = try zchem.parseSmiles(allocator, "Nc1ccccc1C(=O)O", .{});
    defer mol.deinit();
    var conformer = try zchem.embed.embed(allocator, &mol, .{ .seed = 3 });
    defer conformer.deinit();
    var factory = try zchem.features.Factory.initBase(allocator);
    defer factory.deinit();
    var feats = try factory.features(allocator, &conformer, .{});
    defer feats.deinit();

    // region: featmap
    var map = zchem.featmap.FeatMap.init(allocator);
    defer map.deinit();
    // Every family that takes part needs its parameters before scoring.
    for ([_][]const u8{ "Donor", "Acceptor", "Aromatic" }) |family| {
        try map.setParams(family, .{ .radius = 2.5, .width = 1.0 });
    }
    for (feats.items) |f| {
        if (zchem.featmap.pointFromFeature(f, 1.0)) |point| {
            map.addPoint(point) catch |err| switch (err) {
                error.UnknownFamily => {}, // a family without parameters
                else => return err,
            };
        }
    }

    // The probe: the same features, placed as they are.
    var probe: std.ArrayList(zchem.featmap.Point) = .empty;
    defer probe.deinit(allocator);
    for (map.points.items) |point| try probe.append(allocator, point);

    var score = try map.scoreFeats(allocator, probe.items);
    defer score.deinit();
    // score.total is the sum over the probe's features; score.feat_scores
    // has one value per probe feature.
    // endregion

    try std.testing.expect(map.points.items.len >= 3);
    try std.testing.expect(score.total >= @as(f64, @floatFromInt(probe.items.len)));
}

test "fingerprints of a conformer" {
    const allocator = std.testing.allocator;

    var mol = try zchem.parseSmiles(allocator, "CCCC(=O)OCC", .{});
    defer mol.deinit();
    var conformer = try zchem.embed.embed(allocator, &mol, .{ .seed = 7 });
    defer conformer.deinit();

    // region: fp3d
    // E3FP: the sorted identifiers of the bits set (unfolded by default,
    // or folded to .bits).
    const ids = try zchem.fingerprint.e3fp.bitList(allocator, &conformer, .{});
    defer allocator.free(ids);

    // Electroshape: 15 numbers, USR with the partial charge as a fourth
    // dimension. One charge per atom.
    const charges = try zchem.gasteiger.charges(allocator, &conformer);
    defer allocator.free(charges);
    const shape = try zchem.fingerprint.electroshape.electroshape(allocator, &conformer, charges, .{});
    // endregion

    try std.testing.expect(ids.len > 5);
    try std.testing.expectEqual(@as(usize, 15), shape.len);
}
