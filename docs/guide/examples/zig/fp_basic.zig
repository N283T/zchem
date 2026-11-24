//! Fingerprints of the different types, and similarity.

const std = @import("std");
const zchem = @import("zchem");

test "morgan bit vectors and similarity" {
    const allocator = std.testing.allocator;

    // region: morgan
    var aspirin = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer aspirin.deinit();
    var salicylic = try zchem.parseSmiles(allocator, "OC(=O)c1ccccc1O", .{});
    defer salicylic.deinit();

    // The number of bits is a comptime parameter of the vector type.
    const a = try zchem.fingerprint.morganBitVector(2048, allocator, &aspirin, .{ .radius = 2 });
    const b = try zchem.fingerprint.morganBitVector(2048, allocator, &salicylic, .{ .radius = 2 });

    const tanimoto = a.tanimoto(&b);
    const dice = a.dice(&b);
    const tversky = a.tversky(&b, 0.9, 0.1);
    // endregion

    try std.testing.expectApproxEqAbs(@as(f64, 0.4483), tanimoto, 0.0001);
    try std.testing.expect(dice > tanimoto);
    try std.testing.expect(tversky > 0);
}

test "feature morgan and counts" {
    const allocator = std.testing.allocator;

    // region: variants
    var mol = try zchem.parseSmiles(allocator, "C[C@H](N)C(=O)O", .{});
    defer mol.deinit();

    // FCFP4 with stereo.
    const fcfp = try zchem.fingerprint.morganBitVector(2048, allocator, &mol, .{ .features = true, .include_chirality = true });

    // Unfolded counts: no bit collisions.
    var counts = try zchem.fingerprint.morganCounts(allocator, &mol, .{ .radius = 2 });
    defer counts.deinit();
    const self_similarity = counts.tanimoto(counts);
    // endregion

    try std.testing.expect(fcfp.popCount() > 0);
    try std.testing.expectEqual(@as(f64, 1), self_similarity);
}

test "other fingerprint types" {
    const allocator = std.testing.allocator;

    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();

    // region: types
    const rdkit = try zchem.fingerprint.rdkit.bitVector(2048, allocator, &mol, .{});
    const pairs = try zchem.fingerprint.atom_pair.bitVector(2048, allocator, &mol, .{});
    const torsions = try zchem.fingerprint.torsion.bitVector(2048, allocator, &mol, .{});

    // MACCS keys and the pattern fingerprint hold compiled patterns.
    var maccs_generator = try zchem.fingerprint.maccs.Generator.init(allocator);
    defer maccs_generator.deinit();
    const keys = try maccs_generator.bits(allocator, &mol);
    // endregion

    try std.testing.expect(rdkit.popCount() > 0);
    try std.testing.expect(pairs.popCount() > 0);
    try std.testing.expect(torsions.popCount() > 0);
    try std.testing.expect(keys.popCount() > 0);
    try std.testing.expectEqual(@as(usize, 167), @TypeOf(keys).bit_count);
}

test "choose a metric by name" {
    const allocator = std.testing.allocator;

    var mol = try zchem.parseSmiles(allocator, "CCO", .{});
    defer mol.deinit();
    var other = try zchem.parseSmiles(allocator, "CCN", .{});
    defer other.deinit();

    // region: metric
    const a = try zchem.fingerprint.morganBitVector(1024, allocator, &mol, .{});
    const b = try zchem.fingerprint.morganBitVector(1024, allocator, &other, .{});

    const metric: zchem.fingerprint.Metric = .cosine;
    const similarity = metric.of(&a.words, &b.words, 1024);
    // endregion

    try std.testing.expect(similarity > 0 and similarity < 1);
}
