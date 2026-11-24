//! Parallel batch processing: a worker pool, a shared model, and the
//! streaming line driver. Results do not depend on the thread count.

const std = @import("std");
const zchem = @import("zchem");

const smiles_list = [_][]const u8{
    "CC(=O)Oc1ccccc1C(=O)O",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O",
    "not a molecule",
    "CC(=O)Nc1ccc(O)cc1",
    "C[C@H](N)C(=O)O",
};

// region: shared
/// What every worker needs, read-only: the compiled Crippen table and the
/// inputs. Models are immutable after `init`, so one instance serves all workers.
const Context = struct {
    model: *const zchem.crippen.Model,
    inputs: []const []const u8,
};

/// One item: runs on some worker. Scratch memory is reset before each item;
/// what an item returns must come from `worker.allocator()`.
fn logp(context: *const Context, worker: *zchem.parallel.Worker, index: usize) !f64 {
    var mol = try zchem.parseSmiles(worker.scratch(), context.inputs[index], .{});
    defer mol.deinit();
    return (try context.model.calc(worker.scratch(), &mol)).logp;
}
// endregion

fn run(threads: usize, out: []zchem.parallel.Result(f64)) !void {
    const allocator = std.testing.allocator;

    // region: pool
    var model = try zchem.crippen.Model.init(allocator);
    defer model.deinit();
    const context: Context = .{ .model = &model, .inputs = &smiles_list };

    // The allocator must be thread-safe; threads = 0 means one per CPU.
    var pool = try zchem.parallel.Pool.init(allocator, std.testing.io, threads);
    defer pool.deinit();

    // out[i] holds the value of item i or the error it ended with.
    pool.map(f64, out, &context, logp);
    // endregion
}

test "results are the same for any thread count, and a bad item only fails itself" {
    var one: [smiles_list.len]zchem.parallel.Result(f64) = undefined;
    var four: [smiles_list.len]zchem.parallel.Result(f64) = undefined;
    try run(1, &one);
    try run(4, &four);

    for (one, four, 0..) |a, b, i| {
        if (i == 3) {
            try std.testing.expect(a == .err and b == .err);
        } else {
            try std.testing.expectEqual(a.ok, b.ok);
        }
    }
}

test "stream lines through the pool, in input order" {
    const allocator = std.testing.allocator;
    const Io = std.Io;

    // region: stream
    const Canon = struct {
        // Writes to `out` and `log` go to buffers of the worker and are
        // copied to the real streams in input order.
        fn line(_: void, worker: *zchem.parallel.Worker, input: zchem.parallel.Line, out: *Io.Writer, log: *Io.Writer) !void {
            const text = std.mem.trim(u8, input.text, " \t\r");
            var mol = zchem.parseSmiles(worker.scratch(), text, .{}) catch |err| {
                try log.print("line {d}: {s}\n", .{ input.number, @errorName(err) });
                return err;
            };
            defer mol.deinit();
            const smiles = try zchem.writeSmiles(worker.scratch(), &mol, .{});
            try out.print("{s}\n", .{smiles});
        }
    };

    var pool = try zchem.parallel.Pool.init(allocator, std.testing.io, 4);
    defer pool.deinit();

    var reader: Io.Reader = .fixed("OC(=O)C\nC1CC\nc1ccccc1O\n");
    var out: Io.Writer.Allocating = .init(allocator);
    defer out.deinit();
    var log: Io.Writer.Allocating = .init(allocator);
    defer log.deinit();

    const summary = try zchem.parallel.streamLines(&pool, &reader, &out.writer, &log.writer, .{}, null, {}, Canon.line);
    // endregion

    try std.testing.expectEqual(@as(usize, 3), summary.lines);
    try std.testing.expectEqual(@as(usize, 1), summary.failed);
    try std.testing.expectEqualStrings("CC(=O)O\nOc1ccccc1\n", out.written());
    try std.testing.expect(std.mem.startsWith(u8, log.written(), "line 2: "));
}
