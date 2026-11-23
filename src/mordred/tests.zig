//! Every implemented descriptor against mordred on a few molecules.
//!
//! `testdata/mordred_reference.tsv` holds mordredcommunity's values
//! (`scripts/compare_mordred.py --write-reference`): a header with the
//! descriptor names, then one row per SMILES, an empty cell for a missing
//! value. Each row is compared over the names zchem implements, with the
//! tolerance of the comparison script.

const std = @import("std");
const mordred = @import("../mordred.zig");
const parseSmiles = @import("../root.zig").parseSmiles;

const reference = @embedFile("testdata/mordred_reference.tsv");

test "mordred reference values" {
    const gpa = std.testing.allocator;
    var calc = try mordred.Calculator.init(gpa);
    defer calc.deinit();

    var lines = std.mem.splitScalar(u8, reference, '\n');
    const header = lines.next().?;
    var columns: std.ArrayList(?usize) = .empty;
    defer columns.deinit(gpa);
    var head = std.mem.splitScalar(u8, header, '\t');
    _ = head.next();
    var implemented: usize = 0;
    var last: ?usize = null;
    while (head.next()) |name| {
        const idx = mordred.indexOf(name);
        if (idx) |i| {
            implemented += 1;
            // zchem's order is mordred's.
            if (last) |l| try std.testing.expect(i > l);
            last = i;
        }
        try columns.append(gpa, idx);
    }
    try std.testing.expectEqual(mordred.names.len, implemented);

    var failures: usize = 0;
    while (lines.next()) |line| {
        if (line.len == 0) continue;
        var cells = std.mem.splitScalar(u8, line, '\t');
        const smiles = cells.next().?;
        var mol = try parseSmiles(gpa, smiles, .{});
        defer mol.deinit();
        const values = try calc.calcAll(gpa, &mol);
        defer gpa.free(values);
        for (columns.items) |col| {
            const cell = cells.next().?;
            const idx = col orelse continue;
            const got = values[idx].get();
            const ok = if (cell.len == 0) got == null else blk: {
                const want = try std.fmt.parseFloat(f64, cell);
                const g = got orelse break :blk false;
                if (std.math.isInf(want)) break :blk g == want;
                break :blk @abs(g - want) <= 1e-9 + 1e-6 * @abs(want);
            };
            if (!ok) {
                failures += 1;
                std.debug.print("{s}: {s} zchem {?d} mordred '{s}'\n", .{ smiles, mordred.names[idx], got, cell });
            }
        }
    }
    try std.testing.expectEqual(@as(usize, 0), failures);
}
