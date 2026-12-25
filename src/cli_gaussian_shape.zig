//! `zchem shape-align`: Gaussian molecular shape overlay and scoring
//! (RDKit's `rdShapeAlign` / PubChem3D).

const std = @import("std");
const Io = std.Io;
const Allocator = std.mem.Allocator;
const zchem = @import("zchem");
const cli_common = @import("cli_common.zig");
const gs = zchem.gaussian_shape;

pub const usage_text =
    \\Usage:
    \\  zchem shape-align [options] REF.sdf PROBE.sdf
    \\
    \\Overlay each 3D record of PROBE.sdf onto the matching record of REF.sdf
    \\by maximizing Gaussian volume overlap (RDKit's rdShapeAlign / PubChem3D).
    \\By default, writes the aligned probe records as an SD file with the
    \\fields SHAPE_TANIMOTO and COLOR_TANIMOTO.
    \\
    \\Options:
    \\  --table             Write shape_tanimoto, color_tanimoto and probe name
    \\                      (tab-separated) instead of an SD file
    \\  --score-only        Score records as placed without optimizing poses
    \\                      (implies --table)
    \\  --one-to-many       Overlay every record of PROBE.sdf onto the first
    \\                      record of REF.sdf (default: pair record i with i)
    \\  --no-color          Ignore pharmacophore color features
    \\  --opt-param X       Balance of shape and color in [0, 1]: 1.0 shape
    \\                      only (default), 0.5 equal, 0.0 color only
    \\  --preiters N        Phase-1 iterations on all poses (default 10)
    \\  --postiters N       Phase-2 iterations on surviving poses (default 30)
    \\  --include-dummies   Include dummy atoms (*) in the Gaussian shape
    \\  --dummy-radius R    Radius for dummy atoms in Angstrom (default 2.16)
    \\  --no-cutoff         Disable the 4.5 Angstrom pairwise distance cutoff
    \\  -o, --output FILE   Write to FILE instead of standard output
    \\  -h, --help          Show this help
    \\
;

const Args = struct {
    args: []const []const u8,
    next: usize = 0,
    stderr: *Io.Writer,

    const Error = error{Usage} || Io.Writer.Error;

    fn fail(self: *Args, comptime fmt: []const u8, values: anytype) Error {
        try self.stderr.print("zchem shape-align: " ++ fmt ++ "\n", values);
        return error.Usage;
    }

    fn value(self: *Args, option: []const u8) Error![]const u8 {
        if (self.next >= self.args.len) return self.fail("{s} needs a value", .{option});
        defer self.next += 1;
        return self.args[self.next];
    }

    fn uint(self: *Args, option: []const u8) Error!u32 {
        const text = try self.value(option);
        return std.fmt.parseInt(u32, text, 10) catch self.fail("invalid value '{s}' for {s}", .{ text, option });
    }

    fn float(self: *Args, option: []const u8) Error!f64 {
        const text = try self.value(option);
        const v = std.fmt.parseFloat(f64, text) catch return self.fail("invalid value '{s}' for {s}", .{ text, option });
        if (!std.math.isFinite(v)) return self.fail("invalid value '{s}' for {s}", .{ text, option });
        return v;
    }
};

const SdStream = struct {
    file: ?Io.File = null,
    file_reader: Io.File.Reader = undefined,
    buffer: [64 * 1024]u8 = undefined,
    reader: zchem.SdfReader = undefined,
    number: usize = 0,

    fn open(self: *SdStream, gpa: Allocator, io: Io, path: []const u8, stderr: *Io.Writer) !void {
        if (std.mem.eql(u8, path, "-")) {
            self.file = null;
            self.file_reader = .initStreaming(.stdin(), io, &self.buffer);
        } else {
            self.file = cli_common.openInput(io, path) catch |err| {
                try stderr.print("zchem shape-align: cannot open '{s}': {s}\n", .{ path, @errorName(err) });
                return error.Usage;
            };
            self.file_reader = self.file.?.reader(io, &self.buffer);
        }
        self.reader = zchem.SdfReader.init(gpa, &self.file_reader.interface, .{ .remove_hs = false });
    }

    fn deinit(self: *SdStream, io: Io) void {
        self.reader.deinit();
        if (self.file) |f| f.close(io);
    }

    fn next(self: *SdStream, stderr: *Io.Writer) !?zchem.SdfRecord {
        self.number += 1;
        return self.reader.next() catch |err| switch (err) {
            error.OutOfMemory, error.ReadFailed => return err,
            else => {
                const msg = self.reader.diagnostic.message;
                try stderr.print("record {d}: {s}\n", .{ self.number, if (msg.len > 0) msg else @errorName(err) });
                return error.BadRecord;
            },
        };
    }
};

pub fn run(init: std.process.Init, args: []const []const u8, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    for (args) |arg| {
        if (std.mem.eql(u8, arg, "-h") or std.mem.eql(u8, arg, "--help")) {
            try stdout.writeAll(usage_text);
            return 0;
        }
    }
    return runInner(init, args, stdout, stderr) catch |err| switch (err) {
        error.Usage => 1,
        else => err,
    };
}

fn runInner(init: std.process.Init, args: []const []const u8, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    var a: Args = .{ .args = args, .stderr = stderr };
    var table = false;
    var score_only = false;
    var one_to_many = false;
    var shape_opts: gs.ShapeInputOptions = .{};
    var align_opts: gs.AlignOptions = .{};
    var output_path: ?[]const u8 = null;
    var positional: [2][]const u8 = undefined;
    var n_pos: usize = 0;

    while (a.next < a.args.len) {
        const arg = a.args[a.next];
        a.next += 1;
        if (std.mem.eql(u8, arg, "--table")) {
            table = true;
        } else if (std.mem.eql(u8, arg, "--score-only")) {
            score_only = true;
            table = true;
        } else if (std.mem.eql(u8, arg, "--one-to-many")) {
            one_to_many = true;
        } else if (std.mem.eql(u8, arg, "--no-color")) {
            shape_opts.use_colors = false;
            align_opts.use_colors = false;
        } else if (std.mem.eql(u8, arg, "--opt-param")) {
            const v = try a.float(arg);
            if (v < 0.0 or v > 1.0) return a.fail("--opt-param must be between 0 and 1", .{});
            align_opts.opt_param = v;
        } else if (std.mem.eql(u8, arg, "--preiters")) {
            align_opts.max_preiters = try a.uint(arg);
        } else if (std.mem.eql(u8, arg, "--postiters")) {
            align_opts.max_postiters = try a.uint(arg);
        } else if (std.mem.eql(u8, arg, "--include-dummies")) {
            shape_opts.include_dummies = true;
        } else if (std.mem.eql(u8, arg, "--dummy-radius")) {
            const v = try a.float(arg);
            if (!(v > 0.0)) return a.fail("--dummy-radius must be positive", .{});
            shape_opts.dummy_radius = v;
        } else if (std.mem.eql(u8, arg, "--no-cutoff")) {
            shape_opts.use_cutoff = false;
            align_opts.use_cutoff = false;
        } else if (std.mem.eql(u8, arg, "-o") or std.mem.eql(u8, arg, "--output")) {
            output_path = try a.value(arg);
        } else if (arg.len > 1 and arg[0] == '-') {
            return a.fail("unknown option '{s}'", .{arg});
        } else {
            if (n_pos >= 2) return a.fail("too many input files", .{});
            positional[n_pos] = arg;
            n_pos += 1;
        }
    }
    if (n_pos != 2) return a.fail("needs two SD files (REF.sdf PROBE.sdf)", .{});

    const io = init.io;
    const gpa = init.gpa;
    if (output_path) |out_p| {
        if (cli_common.sameFile(io, positional[0], out_p) or cli_common.sameFile(io, positional[1], out_p)) {
            try cli_common.reportSameFile(stderr, "shape-align", out_p);
            return error.Usage;
        }
    }

    var ref_stream: SdStream = .{};
    try ref_stream.open(gpa, io, positional[0], stderr);
    defer ref_stream.deinit(io);
    var probe_stream: SdStream = .{};
    try probe_stream.open(gpa, io, positional[1], stderr);
    defer probe_stream.deinit(io);

    var out_file: ?Io.File = null;
    var out_buf: [64 * 1024]u8 = undefined;
    var out_file_writer: Io.File.Writer = undefined;
    var out: *Io.Writer = stdout;
    if (output_path) |out_p| {
        if (!std.mem.eql(u8, out_p, "-")) {
            out_file = Io.Dir.cwd().createFile(io, out_p, .{}) catch |err| {
                try stderr.print("zchem shape-align: cannot create '{s}': {s}\n", .{ out_p, @errorName(err) });
                return error.Usage;
            };
            out_file_writer = .initStreaming(out_file.?, io, &out_buf);
            out = &out_file_writer.interface;
        }
    }
    defer if (out_file) |f| {
        out_file_writer.interface.flush() catch {};
        f.close(io);
    };

    var model = try gs.Model.init(gpa);
    defer model.deinit();

    var fixed_ref_shape: ?gs.ShapeInput = null;
    defer if (fixed_ref_shape) |*s| s.deinit();

    if (one_to_many) {
        var first_ref = (ref_stream.next(stderr) catch |err| switch (err) {
            error.BadRecord => return 2,
            else => return err,
        }) orelse return a.fail("REF.sdf has no records", .{});
        defer first_ref.deinit();
        var ref_opts = shape_opts;
        if (score_only) ref_opts.normalize = false;
        fixed_ref_shape = gs.prepareConformerWith(gpa, &model, &first_ref.mol, ref_opts) catch |err| {
            try stderr.print("record 1: {s}\n", .{@errorName(err)});
            return 2;
        };
    }

    var arena_state = std.heap.ArenaAllocator.init(gpa);
    defer arena_state.deinit();
    var failures: usize = 0;

    while (true) {
        _ = arena_state.reset(.retain_capacity);
        const arena = arena_state.allocator();

        var bad = false;
        var ref_rec: ?zchem.SdfRecord = null;
        if (!one_to_many) {
            ref_rec = ref_stream.next(stderr) catch |err| switch (err) {
                error.BadRecord => blk: {
                    bad = true;
                    break :blk null;
                },
                else => return err,
            };
        }
        defer if (ref_rec) |*r| r.deinit();

        var probe_rec = probe_stream.next(stderr) catch |err| switch (err) {
            error.BadRecord => blk: {
                bad = true;
                break :blk null;
            },
            else => return err,
        };
        defer if (probe_rec) |*p| p.deinit();

        if (one_to_many) {
            if (probe_rec == null and !bad) break;
            if (probe_rec == null) {
                failures += 1;
                continue;
            }
        } else {
            if (ref_rec == null and probe_rec == null and !bad) break;
            if (ref_rec == null or probe_rec == null) {
                failures += 1;
                if (bad) continue;
                try stderr.print("record {d}: the files have different numbers of records\n", .{probe_stream.number});
                break;
            }
        }

        const p_mol = &probe_rec.?.mol;
        const p_name = probe_rec.?.name;

        var shape_score: f64 = 0.0;
        var color_score: f64 = 0.0;

        if (score_only) {
            const scores = if (one_to_many) blk: {
                var p_opts = shape_opts;
                p_opts.normalize = false;
                var p_shape = gs.prepareConformerWith(arena, &model, p_mol, p_opts) catch |err| {
                    failures += 1;
                    try stderr.print("record {d}: {s}\n", .{ probe_stream.number, @errorName(err) });
                    try out.print("\t\t{s}\n", .{p_name});
                    continue;
                };
                defer p_shape.deinit();
                break :blk gs.scoreShapes(&fixed_ref_shape.?, &p_shape, shape_opts.use_colors, shape_opts.use_cutoff);
            } else gs.scoreMolWith(arena, &model, &ref_rec.?.mol, p_mol, shape_opts, shape_opts) catch |err| {
                failures += 1;
                try stderr.print("record {d}: {s}\n", .{ probe_stream.number, @errorName(err) });
                try out.print("\t\t{s}\n", .{p_name});
                continue;
            };
            shape_score = scores.shape;
            color_score = scores.color;
        } else {
            const res = if (one_to_many)
                gs.alignMolToShapeWith(arena, &model, &fixed_ref_shape.?, p_mol, shape_opts, align_opts, true)
            else
                gs.alignMolWith(arena, &model, &ref_rec.?.mol, p_mol, shape_opts, shape_opts, align_opts);
            const aln = res catch |err| {
                failures += 1;
                try stderr.print("record {d}: {s}\n", .{ probe_stream.number, @errorName(err) });
                if (table) try out.print("\t\t{s}\n", .{p_name});
                continue;
            };
            shape_score = aln.shape_tanimoto;
            color_score = aln.color_tanimoto;
        }

        if (table) {
            try out.print("{d:.6}\t{d:.6}\t{s}\n", .{ shape_score, color_score, p_name });
        } else {
            const st_text = try std.fmt.allocPrint(arena, "{d:.6}", .{shape_score});
            const ct_text = try std.fmt.allocPrint(arena, "{d:.6}", .{color_score});
            var fields: std.ArrayList(zchem.SdfField) = .empty;
            try fields.appendSlice(arena, probe_rec.?.fields);
            try fields.append(arena, .{ .name = "SHAPE_TANIMOTO", .value = st_text });
            try fields.append(arena, .{ .name = "COLOR_TANIMOTO", .value = ct_text });
            var writer = zchem.SdfWriter.init(arena, out);
            writer.generate_coords = false;
            writer.write(p_mol, p_name, fields.items) catch |err| switch (err) {
                error.UnsupportedBondOrder => {
                    failures += 1;
                    try stderr.print("record {d}: {s}\n", .{ probe_stream.number, @errorName(err) });
                },
                else => return err,
            };
        }
    }

    if (out_file != null) {
        out_file_writer.interface.flush() catch |err| {
            try stderr.print("zchem shape-align: cannot write output: {s}\n", .{@errorName(err)});
            return 1;
        };
    }
    return if (failures > 0) 2 else 0;
}

test "shape-align CLI table and score-only" {
    const gpa = std.testing.allocator;
    const io = std.testing.io;
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    // Build two 3D molecules and write them as SDFs.
    var m1 = try zchem.parseSmiles(gpa, "Cc1ccccc1O", .{});
    defer m1.deinit();
    try m1.setCoords(&.{
        .{ 0, 0, 0 },   .{ 1.5, 0, 0 },    .{ 2.2, 1.2, 0 },    .{ 3.6, 1.2, 0.1 },
        .{ 4.3, 0, 0 }, .{ 3.6, -1.2, 0 }, .{ 2.2, -1.2, 0.2 }, .{ 1.5, -2.4, 0 },
    }, true);
    var m2 = try m1.clone(gpa);
    defer m2.deinit();
    for (m2.coords.?) |*c| {
        const old = c.*;
        c.* = .{ -old[1] + 10.0, old[0] - 5.0, old[2] + 2.0 };
    }

    var sdf1: Io.Writer.Allocating = .init(gpa);
    defer sdf1.deinit();
    var w1 = zchem.SdfWriter.init(gpa, &sdf1.writer);
    w1.generate_coords = false;
    try w1.write(&m1, "ref1", &.{});

    var sdf2: Io.Writer.Allocating = .init(gpa);
    defer sdf2.deinit();
    var w2 = zchem.SdfWriter.init(gpa, &sdf2.writer);
    w2.generate_coords = false;
    try w2.write(&m2, "probe1", &.{});

    try tmp.dir.writeFile(io, .{ .sub_path = "ref.sdf", .data = sdf1.written() });
    try tmp.dir.writeFile(io, .{ .sub_path = "probe.sdf", .data = sdf2.written() });

    var dir_buf: [Io.Dir.max_path_bytes]u8 = undefined;
    const dir = dir_buf[0..try tmp.dir.realPath(io, &dir_buf)];
    const ref_path = try std.fs.path.join(gpa, &.{ dir, "ref.sdf" });
    defer gpa.free(ref_path);
    const probe_path = try std.fs.path.join(gpa, &.{ dir, "probe.sdf" });
    defer gpa.free(probe_path);

    var arena = std.heap.ArenaAllocator.init(gpa);
    defer arena.deinit();
    var out: Io.Writer.Allocating = .init(gpa);
    defer out.deinit();
    var err_buf: [256]u8 = undefined;
    var stderr_w: Io.Writer = .fixed(&err_buf);

    const rc = try run(cli_common.testInit(&arena), &.{ "--table", ref_path, probe_path }, &out.writer, &stderr_w);
    try std.testing.expectEqual(@as(u8, 0), rc);
    try std.testing.expectEqual(@as(usize, 0), stderr_w.buffered().len);
    const line = std.mem.trimEnd(u8, out.written(), "\r\n");
    var cols = std.mem.splitScalar(u8, line, '\t');
    const st = try std.fmt.parseFloat(f64, cols.next().?);
    const ct = try std.fmt.parseFloat(f64, cols.next().?);
    const name = cols.next().?;
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), st, 1e-3);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), ct, 1e-3);
    try std.testing.expectEqualStrings("probe1", name);
}
