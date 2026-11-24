//! Dataset tools: featurization, splits and duplicate keys.

const std = @import("std");
const zchem = @import("zchem");

test "featurize one molecule" {
    const allocator = std.testing.allocator;

    // region: featurize
    var spec = try zchem.featurize.Spec.parse(allocator, "morgan:radius=2,size=64;maccs", null);
    defer spec.deinit();
    // The featurizer holds the compiled models (MACCS patterns here); it is
    // read-only after creation, so threads can share it.
    const featurizer = try zchem.featurize.Featurizer.create(allocator, spec);
    defer featurizer.destroy();

    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();

    const row = try allocator.alloc(f64, spec.columns());
    defer allocator.free(row);
    // Scratch memory is not freed by compute: give it an arena and reset
    // it between molecules.
    var scratch = std.heap.ArenaAllocator.init(allocator);
    defer scratch.deinit();
    try featurizer.compute(scratch.allocator(), &mol, row); // 64 + 167 numbers
    // endregion

    try std.testing.expectEqual(@as(usize, 64 + 167), row.len);
    var set: usize = 0;
    for (row[0..64]) |v| set += @intFromBool(v != 0);
    try std.testing.expect(set > 5);
}

test "split a dataset" {
    const allocator = std.testing.allocator;

    // region: split
    // The identity of each item (here its position) and, for the scaffold
    // methods, its group number. Items of one group stay together.
    const keys = [_][]const u8{ "a", "b", "c", "d", "e", "f", "g", "h" };
    const groups = [_]u32{ 0, 0, 0, 1, 1, 2, 3, 4 };
    const group_keys = [_][]const u8{ "c1ccccc1", "c1ccncc1", "C1CCCCC1", "", "C1CC1" };

    const sets = try zchem.dataset_split.assign(
        allocator,
        .{ .keys = &keys, .groups = &groups, .group_keys = &group_keys },
        .{ .method = .scaffold, .fractions = &.{ 0.6, 0.2, 0.2 } },
    );
    defer allocator.free(sets);
    // sets[i] is 0 (train), 1 (valid) or 2 (test) for items[i].
    // endregion

    try std.testing.expectEqual(keys.len, sets.len);
    // Members of one scaffold group land in one set.
    try std.testing.expectEqual(sets[0], sets[1]);
    try std.testing.expectEqual(sets[0], sets[2]);
    try std.testing.expectEqual(sets[3], sets[4]);
}

test "duplicate keys" {
    const allocator = std.testing.allocator;

    // region: dedupe
    // The charge parent: the largest fragment, neutralized.
    var models = try zchem.dataset.KeyModels.init(allocator, .parent);
    defer models.deinit();

    var salt = try zchem.parseSmiles(allocator, "[Na+].CC(=O)Oc1ccccc1C(=O)[O-]", .{});
    defer salt.deinit();
    var acid = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer acid.deinit();

    const key_salt = try zchem.dataset.molKey(allocator, &models, .parent, &salt);
    defer allocator.free(key_salt);
    const key_acid = try zchem.dataset.molKey(allocator, &models, .parent, &acid);
    defer allocator.free(key_acid);
    const same = std.mem.eql(u8, key_salt, key_acid);
    // endregion

    try std.testing.expect(same);
}
