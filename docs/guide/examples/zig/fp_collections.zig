//! Picking, clustering and the on-disk fingerprint index.

const std = @import("std");
const zchem = @import("zchem");

const smiles_list = [_][]const u8{
    "CC(=O)Oc1ccccc1C(=O)O",
    "OC(=O)c1ccccc1O",
    "CC(=O)Nc1ccc(O)cc1",
    "c1ccccc1",
    "CCO",
    "CCCO",
};

/// Morgan fingerprints of `smiles_list` in one array, 2048 bits each.
fn fingerprints(allocator: std.mem.Allocator) ![]u64 {
    const n_words = zchem.fingerprint.wordCount(2048);
    const words = try allocator.alloc(u64, smiles_list.len * n_words);
    errdefer allocator.free(words);
    for (smiles_list, 0..) |smiles, i| {
        var mol = try zchem.parseSmiles(allocator, smiles, .{});
        defer mol.deinit();
        try zchem.fingerprint.morganBits(allocator, &mol, .{}, 2048, words[i * n_words ..][0..n_words]);
    }
    return words;
}

test "pick a diverse subset and cluster" {
    const allocator = std.testing.allocator;
    const words = try fingerprints(allocator);
    defer allocator.free(words);

    // region: diversity
    const set: zchem.diversity.BitVectors = .{
        .n_words = zchem.fingerprint.wordCount(2048),
        .words = words,
    };
    // The distance is 1 - Tanimoto between two vectors of the set.
    const distance = zchem.diversity.Distance.tanimoto(&set);

    // MaxMin picking: three of the six, starting from item 0.
    const picks = try zchem.diversity.maxMinPick(allocator, distance, 6, 3, .{ .first_picks = &.{0} });
    defer allocator.free(picks);

    // Butina clustering: molecules at most 0.7 apart are neighbours.
    var clusters = try zchem.diversity.butina(allocator, 6, distance, 0.7, .{});
    defer clusters.deinit();
    // clusters.get(i) lists the members of cluster i, the centroid first.
    // endregion

    try std.testing.expectEqual(@as(usize, 3), picks.len);
    try std.testing.expectEqual(@as(u32, 0), picks[0]);
    var total: usize = 0;
    for (0..clusters.len()) |i| total += clusters.get(i).len;
    try std.testing.expectEqual(@as(usize, 6), total);
}

test "build an index and search it" {
    const allocator = std.testing.allocator;
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    // region: index
    // The input is the same text the command line reads: a SMILES and an
    // identifier on each line.
    var input: std.Io.Reader = .fixed(
        \\CC(=O)Oc1ccccc1C(=O)O aspirin
        \\OC(=O)c1ccccc1O salicylic_acid
        \\CC(=O)Nc1ccc(O)cc1 paracetamol
        \\c1ccccc1 benzene
        \\
    );
    var log: std.Io.Writer.Allocating = .init(allocator);
    defer log.deinit();
    var report: zchem.fpindex.BuildReport = .{};
    try zchem.fpindex.build(allocator, std.testing.io, &input, tmp.dir, "drugs.zfp", .{
        .spec = .{ .kind = .morgan, .radius = 2, .n_bits = 2048 },
    }, &log.writer, &report);

    var index = try zchem.fpindex.Index.open(std.testing.io, tmp.dir, "drugs.zfp");
    defer index.close();

    // The query is a fingerprint made with the index's own parameters.
    var generator = try zchem.fpindex.Generator.init(allocator, index.spec);
    defer generator.deinit();
    var query_mol = try zchem.parseSmiles(allocator, "OC(=O)c1ccccc1O", .{});
    defer query_mol.deinit();
    const query = try allocator.alloc(u64, index.spec.words());
    defer allocator.free(query);
    try generator.compute(allocator, &query_mol, query);

    const hits = try zchem.fpindex.search(&index, allocator, query, .{ .threshold = 0.4 });
    defer allocator.free(hits);
    // Best first; hit.entry is an entry of the index, index.id(hit.entry)
    // the identifier from the input line.
    // endregion

    try std.testing.expectEqual(@as(usize, 4), report.entries);
    try std.testing.expectEqual(@as(usize, 2), hits.len);
    try std.testing.expectEqualStrings("salicylic_acid", index.id(hits[0].entry));
    try std.testing.expectEqualStrings("aspirin", index.id(hits[1].entry));
}
