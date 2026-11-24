//! MQN, MAP4 and the Morgan generator with its options.

const std = @import("std");
const zchem = @import("zchem");

test "molecular quantum numbers" {
    const allocator = std.testing.allocator;

    // region: mqn
    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();

    // 42 counts: atoms, bonds, polarity, topology.
    const mqn = try zchem.fingerprint.mqn.compute(&mol);
    // endregion

    try std.testing.expectEqual(@as(usize, 42), mqn.len);
    try std.testing.expectEqual(@as(u32, 9), mqn[0]); // carbon atoms
}

test "MAP4" {
    const allocator = std.testing.allocator;

    // region: map4
    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();

    // MinHash of atom pairs of circular substructures: the encoder holds the
    // permutations (1024 numbers by default), built once.
    var encoder = try zchem.fingerprint.mhfp.Encoder.init(
        allocator,
        zchem.fingerprint.map4.default_permutations,
        zchem.fingerprint.mhfp.default_seed,
    );
    defer encoder.deinit();

    const values = try allocator.alloc(u32, zchem.fingerprint.map4.default_permutations);
    defer allocator.free(values);
    try zchem.fingerprint.map4.encode(&encoder, allocator, &mol, .{ .radius = 2 }, values);
    // endregion

    try std.testing.expectEqual(@as(usize, 1024), values.len);
}

test "the Morgan generator and its additional output" {
    const allocator = std.testing.allocator;

    // region: generator
    var mol = try zchem.parseSmiles(allocator, "CCO", .{});
    defer mol.deinit();

    // RDKit's generator options: no bond types, no ring membership, only
    // the atoms in `from_atoms`, ...
    const options: zchem.fingerprint.morgan_generator.Options = .{
        .radius = 2,
        .use_bond_types = false,
        .from_atoms = &.{0},
    };
    var words: [1]u64 = undefined;
    try zchem.fingerprint.morgan_generator.bits(allocator, &mol, options, 64, null, &words);

    // What produced each bit (RDKit's AdditionalOutput): per bit the
    // (atom, radius) pairs, and per atom the bits it is in.
    var extra = try zchem.fingerprint.morgan_generator.additionalOutput(allocator, &mol, .{}, 64, null);
    defer extra.deinit();
    const first = extra.bit_info[0]; // .bit and .items
    // endregion

    try std.testing.expect(words[0] != 0);
    try std.testing.expect(first.items.len > 0);
    try std.testing.expectEqual(@as(usize, 3), extra.atom_to_bits.len);
}
