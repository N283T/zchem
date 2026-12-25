//! Examples for docs/guide/library.md.

const std = @import("std");
const zchem = @import("zchem");

test "library conventions: arena, diagnostics, sanitize and model reuse" {
    const gpa = std.testing.allocator;

    // region: sanitize
    var raw = try zchem.parseSmiles(gpa, "c1ccccc1O", .{ .sanitize = false });
    defer raw.deinit();

    var sdiag: zchem.sanitize.Diagnostic = .{};
    try zchem.sanitize.sanitizeWith(gpa, &raw, .{}, &sdiag);
    try std.testing.expect(raw.atoms.items[0].is_aromatic);
    // endregion

    // region: model_reuse
    var crippen = try zchem.crippen.Model.init(gpa);
    defer crippen.deinit();

    var arena_state = std.heap.ArenaAllocator.init(gpa);
    defer arena_state.deinit();
    const batch = [_][]const u8{ "CCO", "c1ccccc1O", "CC(=O)O" };
    var logp_sum: f64 = 0;
    for (batch) |smi| {
        _ = arena_state.reset(.retain_capacity);
        const arena = arena_state.allocator();
        var diag: zchem.Diagnostic = .{};
        var mol = try zchem.parseSmiles(arena, smi, .{ .diagnostic = &diag });
        logp_sum += (try crippen.calc(arena, &mol)).logp;
    }
    try std.testing.expect(std.math.isFinite(logp_sum));
    // endregion

    // region: time_split
    var dates: [3]f64 = undefined;
    const bad = zchem.dataset_split.parseDates(&.{ "2023-01-10", "2024-06-01", "2025-02-15" }, &dates);
    try std.testing.expectEqual(@as(?usize, null), bad);
    const sets = try zchem.dataset_split.assign(
        gpa,
        .{ .keys = &.{ "CCO", "CCC", "CCCC" }, .values = &dates },
        .{ .method = .time, .fractions = &.{ 0.67, 0.33 } },
    );
    defer gpa.free(sets);
    try std.testing.expectEqualSlices(u8, &.{ 0, 0, 2 }, sets);
    // endregion
}
