//! `zchem mmp-index`: matched molecular pair indexing and property delta
//! statistics (`mmpdb` manner).

const std = @import("std");
const Io = std.Io;
const Allocator = std.mem.Allocator;
const zchem = @import("zchem");
const cli_common = @import("cli_common.zig");
const mmp = zchem.mmp_index;

pub const usage_text =
    \\Usage:
    \\  zchem mmp-index rules [options] [FILE]
    \\  zchem mmp-index pairs [options] [FILE]
    \\
    \\Index matched molecular pairs from a SMILES or TSV file (one molecule per
    \\line: SMILES [ID [prop1 prop2 ...]]) and aggregate property deltas per
    \\transformation in the manner of mmpdb.
    \\
    \\Subcommands:
    \\  rules   Write aggregated transformation rules and property delta
    \\          statistics (from_smiles, to_smiles, radius, env, property,
    \\          count, avg, std, kurtosis, skewness, min, q1, median, q3,
    \\          max, paired_t, p_value). Without properties, writes
    \\          from_smiles, to_smiles, radius, env, count.
    \\  pairs   Write every matched molecular pair (id1, smiles1, id2, smiles2,
    \\          from_smiles, to_smiles, constant_smiles, num_cuts, plus
    \\          delta_<prop> columns when properties are provided).
    \\
    \\Options:
    \\  --props FILE              Tab-separated properties file (ID\tprop1\t...)
    \\  --header                  Input FILE has a header row; columns after
    \\                            SMILES and ID are treated as numeric properties
    \\  --min-cuts N              Fewest bonds cut (default 1)
    \\  --max-cuts N              Most bonds cut (1..3, default 3)
    \\  --max-cut-bonds N         Skip molecules with more cuttable bonds (default 20)
    \\  --pattern SMARTS|ALIAS    Cut SMARTS or alias: rdkit (default), mmpdb,
    \\                            cut_AlkylChains, cut_Amides, cut_all,
    \\                            exocyclic, exocyclic_NoMethyl
    \\  --min-variable-heavies N  Minimum heavy atoms in variable part (default 0)
    \\  --max-variable-heavies N  Maximum heavy atoms in variable part (default 10;
    \\                            0 for unlimited)
    \\  --min-variable-ratio X    Minimum variable / total heavy ratio (default 0)
    \\  --max-variable-ratio X    Maximum variable / total heavy ratio (default 1)
    \\  --max-heavies-transf N    Maximum |heavies(to) - heavies(from)| (default 0)
    \\  --no-h-replacements       Do not emit single-cut [*:1][H] replacements
    \\  --asymmetric              Emit only one canonical direction per pair
    \\                            (default: both directions, like mmpdb --symmetric)
    \\  --min-radius N            Minimum constant environment radius (default 0)
    \\  --max-radius N            Maximum constant environment radius (default 0)
    \\  --min-pairs N             Minimum pair count per rule-env (default 1)
    \\  --smiles-dialect D        opensmiles (default) or rdkit
    \\  -o, --output FILE         Write to FILE instead of standard output
    \\  -h, --help                Show this help
    \\
;

const Args = struct {
    args: []const []const u8,
    next: usize = 0,
    stderr: *Io.Writer,

    const Error = error{Usage} || Io.Writer.Error;

    fn fail(self: *Args, comptime fmt: []const u8, values: anytype) Error {
        try self.stderr.print("zchem mmp-index: " ++ fmt ++ "\n", values);
        return error.Usage;
    }

    fn value(self: *Args, option: []const u8) Error![]const u8 {
        if (self.next >= self.args.len) return self.fail("{s} needs a value", .{option});
        defer self.next += 1;
        return self.args[self.next];
    }

    fn uint(self: *Args, comptime T: type, option: []const u8) Error!T {
        const text = try self.value(option);
        return std.fmt.parseInt(T, text, 10) catch self.fail("invalid value '{s}' for {s}", .{ text, option });
    }

    fn float(self: *Args, option: []const u8) Error!f64 {
        const text = try self.value(option);
        const v = std.fmt.parseFloat(f64, text) catch return self.fail("invalid value '{s}' for {s}", .{ text, option });
        if (!std.math.isFinite(v)) return self.fail("invalid value '{s}' for {s}", .{ text, option });
        return v;
    }
};

fn readAllFile(gpa: Allocator, io: Io, path: []const u8, stderr: *Io.Writer) ![]u8 {
    var file: ?Io.File = null;
    defer if (file) |f| f.close(io);
    var buf: [64 * 1024]u8 = undefined;
    var reader: Io.File.Reader = undefined;
    if (std.mem.eql(u8, path, "-")) {
        reader = .initStreaming(.stdin(), io, &buf);
    } else {
        file = cli_common.openInput(io, path) catch |err| {
            try stderr.print("zchem mmp-index: cannot open '{s}': {s}\n", .{ path, @errorName(err) });
            return error.Usage;
        };
        reader = file.?.reader(io, &buf);
    }
    var out: std.ArrayList(u8) = .empty;
    errdefer out.deinit(gpa);
    var chunk: [16 * 1024]u8 = undefined;
    while (true) {
        const line = reader.interface.takeDelimiter('\n') catch |err| switch (err) {
            error.StreamTooLong => {
                // Fall back to reading chunk directly if a line exceeds buffer.
                const n = reader.interface.readSliceShort(&chunk) catch return err;
                if (n == 0) break;
                try out.appendSlice(gpa, chunk[0..n]);
                continue;
            },
            else => return err,
        };
        if (line == null) break;
        try out.appendSlice(gpa, line.?);
        try out.append(gpa, '\n');
    }
    return out.toOwnedSlice(gpa);
}

fn parseNullableFloat(text: []const u8) ?f64 {
    const trimmed = std.mem.trim(u8, text, " \t\r");
    if (trimmed.len == 0 or std.mem.eql(u8, trimmed, "NA") or std.mem.eql(u8, trimmed, "NaN") or std.mem.eql(u8, trimmed, "*") or std.mem.eql(u8, trimmed, ".")) {
        return null;
    }
    const v = std.fmt.parseFloat(f64, trimmed) catch return null;
    return if (std.math.isFinite(v)) v else null;
}

fn writeOptFloat(out: *Io.Writer, val: ?f64) Io.Writer.Error!void {
    if (val) |v| try out.print("{d:.6}", .{v});
}

pub fn run(init: std.process.Init, args: []const []const u8, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    if (args.len == 0) {
        try stderr.writeAll(usage_text);
        return 1;
    }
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
    const mode: enum { rules, pairs } = if (std.mem.eql(u8, args[0], "rules"))
        .rules
    else if (std.mem.eql(u8, args[0], "pairs"))
        .pairs
    else {
        try stderr.print("zchem mmp-index: unknown subcommand '{s}' (expected 'rules' or 'pairs')\n", .{args[0]});
        return error.Usage;
    };

    var a: Args = .{ .args = args[1..], .stderr = stderr };
    var opts: mmp.Options = .{};
    var pattern_text: ?[]const u8 = null;
    var props_path: ?[]const u8 = null;
    var has_header = false;
    var output_path: ?[]const u8 = null;
    var dialect: zchem.smiles_parser.Dialect = .opensmiles;
    var input_path: []const u8 = "-";
    var saw_pos = false;

    while (a.next < a.args.len) {
        const arg = a.args[a.next];
        a.next += 1;
        if (std.mem.eql(u8, arg, "--props")) {
            props_path = try a.value(arg);
        } else if (std.mem.eql(u8, arg, "--header")) {
            has_header = true;
        } else if (std.mem.eql(u8, arg, "--min-cuts")) {
            opts.min_cuts = try a.uint(u32, arg);
        } else if (std.mem.eql(u8, arg, "--max-cuts")) {
            opts.max_cuts = try a.uint(u32, arg);
        } else if (std.mem.eql(u8, arg, "--max-cut-bonds")) {
            opts.max_cut_bonds = try a.uint(u32, arg);
        } else if (std.mem.eql(u8, arg, "--pattern")) {
            pattern_text = try a.value(arg);
        } else if (std.mem.eql(u8, arg, "--min-variable-heavies")) {
            opts.min_variable_heavies = try a.uint(u32, arg);
        } else if (std.mem.eql(u8, arg, "--max-variable-heavies")) {
            opts.max_variable_heavies = try a.uint(u32, arg);
        } else if (std.mem.eql(u8, arg, "--min-variable-ratio")) {
            opts.min_variable_ratio = try a.float(arg);
        } else if (std.mem.eql(u8, arg, "--max-variable-ratio")) {
            opts.max_variable_ratio = try a.float(arg);
        } else if (std.mem.eql(u8, arg, "--max-heavies-transf")) {
            opts.max_heavies_transf = try a.uint(u32, arg);
        } else if (std.mem.eql(u8, arg, "--no-h-replacements")) {
            opts.include_h_replacements = false;
        } else if (std.mem.eql(u8, arg, "--asymmetric")) {
            opts.symmetric = false;
        } else if (std.mem.eql(u8, arg, "--min-radius")) {
            opts.min_radius = try a.uint(u32, arg);
        } else if (std.mem.eql(u8, arg, "--max-radius")) {
            opts.max_radius = try a.uint(u32, arg);
        } else if (std.mem.eql(u8, arg, "--min-pairs")) {
            opts.min_pairs = try a.uint(usize, arg);
        } else if (std.mem.eql(u8, arg, "--smiles-dialect")) {
            const d = try a.value(arg);
            dialect = std.meta.stringToEnum(zchem.smiles_parser.Dialect, d) orelse
                return a.fail("unknown SMILES dialect '{s}' (opensmiles or rdkit)", .{d});
        } else if (std.mem.eql(u8, arg, "-o") or std.mem.eql(u8, arg, "--output")) {
            output_path = try a.value(arg);
        } else if (arg.len > 1 and arg[0] == '-') {
            return a.fail("unknown option '{s}'", .{arg});
        } else {
            if (saw_pos) return a.fail("too many input files", .{});
            input_path = arg;
            saw_pos = true;
        }
    }

    if (opts.min_cuts < 1 or opts.min_cuts > opts.max_cuts or opts.max_cuts > 3) {
        return a.fail("--min-cuts and --max-cuts must satisfy 1 <= min <= max <= 3", .{});
    }
    if (opts.min_radius > opts.max_radius) {
        return a.fail("--min-radius must not exceed --max-radius", .{});
    }

    const io = init.io;
    const gpa = init.gpa;
    if (output_path) |out_p| {
        if (cli_common.sameFile(io, input_path, out_p) or
            (props_path != null and cli_common.sameFile(io, props_path.?, out_p)))
        {
            try cli_common.reportSameFile(stderr, "mmp-index", out_p);
            return error.Usage;
        }
    }

    var own_query: ?zchem.Query = null;
    defer if (own_query) |*q| q.deinit();
    if (pattern_text) |pt| {
        const smarts_str = mmp.cutPatternAlias(pt) orelse pt;
        own_query = zchem.parseSmarts(gpa, smarts_str, .{}) catch {
            return a.fail("invalid cut pattern SMARTS '{s}'", .{smarts_str});
        };
        opts.pattern = &own_query.?;
    }

    // Read input file.
    const input_text = try readAllFile(gpa, io, input_path, stderr);
    defer gpa.free(input_text);

    var arena_state = std.heap.ArenaAllocator.init(gpa);
    defer arena_state.deinit();
    const arena = arena_state.allocator();

    // Load optional external properties table (`--props FILE`).
    var prop_names: std.ArrayList([]const u8) = .empty;
    var ext_props: std.StringHashMapUnmanaged([]const ?f64) = .empty;
    if (props_path) |pp| {
        const props_text = try readAllFile(gpa, io, pp, stderr);
        defer gpa.free(props_text);
        var plines = std.mem.splitScalar(u8, props_text, '\n');
        var header_read = false;
        while (plines.next()) |raw| {
            const line = std.mem.trimEnd(u8, raw, "\r");
            if (std.mem.trim(u8, line, " \t").len == 0) continue;
            var cols = std.mem.splitAny(u8, line, "\t ");
            const id_col = cols.next() orelse continue;
            if (!header_read) {
                header_read = true;
                while (cols.next()) |col| {
                    if (col.len == 0) continue;
                    try prop_names.append(arena, try arena.dupe(u8, col));
                }
                continue;
            }
            const vals = try arena.alloc(?f64, prop_names.items.len);
            @memset(vals, null);
            var pi: usize = 0;
            while (cols.next()) |col| {
                if (col.len == 0) continue;
                if (pi < vals.len) vals[pi] = parseNullableFloat(col);
                pi += 1;
            }
            try ext_props.put(arena, try arena.dupe(u8, id_col), vals);
        }
    }

    // Parse molecules from input lines.
    var mols: std.ArrayList(zchem.Mol) = .empty;
    defer {
        for (mols.items) |*m| m.deinit();
        mols.deinit(gpa);
    }
    var ids: std.ArrayList([]const u8) = .empty;
    var mol_props: std.ArrayList([]const ?f64) = .empty;
    var failures: usize = 0;

    var lines = std.mem.splitScalar(u8, input_text, '\n');
    var line_no: usize = 0;
    var header_done = !has_header;
    while (lines.next()) |raw| {
        line_no += 1;
        const line = std.mem.trimEnd(u8, raw, "\r");
        if (std.mem.trim(u8, line, " \t").len == 0) continue;

        if (!header_done) {
            header_done = true;
            if (props_path == null) {
                var cols = std.mem.splitScalar(u8, line, '\t');
                _ = cols.next(); // smiles
                _ = cols.next(); // id
                while (cols.next()) |col| {
                    try prop_names.append(arena, try arena.dupe(u8, std.mem.trim(u8, col, " \t")));
                }
            }
            continue;
        }

        // Split SMILES and remaining columns.
        const has_tab = std.mem.indexOfScalar(u8, line, '\t') != null;
        const parts = zchem.cxsmiles.split(line);
        const smi_with_cx = if (parts.block != null)
            line[0 .. (@intFromPtr(parts.block.?.ptr) - @intFromPtr(line.ptr)) + parts.block.?.len]
        else
            parts.smiles;

        var diag: zchem.Diagnostic = .{};
        var mol = zchem.parseSmiles(gpa, smi_with_cx, .{
            .smiles_dialect = dialect,
            .diagnostic = &diag,
        }) catch |err| {
            failures += 1;
            try stderr.print("line {d}: {s}\n", .{ line_no, if (diag.message.len > 0) diag.message else @errorName(err) });
            continue;
        };
        errdefer mol.deinit();

        const rest = std.mem.trimStart(u8, parts.rest, " \t");
        var id_str: []const u8 = "";
        var inline_vals: []const ?f64 = &.{};
        if (has_header and props_path == null and has_tab) {
            var cols = std.mem.splitScalar(u8, rest, '\t');
            id_str = std.mem.trim(u8, cols.next() orelse "", " \t");
            const vals = try arena.alloc(?f64, prop_names.items.len);
            @memset(vals, null);
            var pi: usize = 0;
            while (cols.next()) |col| {
                if (pi < vals.len) vals[pi] = parseNullableFloat(col);
                pi += 1;
            }
            inline_vals = vals;
        } else {
            // First token of `rest` is ID (if any).
            var toks = std.mem.tokenizeAny(u8, rest, " \t");
            id_str = toks.next() orelse "";
        }
        const final_id = if (id_str.len > 0)
            try arena.dupe(u8, id_str)
        else
            try std.fmt.allocPrint(arena, "mol_{d}", .{line_no});

        const props_slice = if (props_path != null)
            (ext_props.get(final_id) orelse &.{})
        else
            inline_vals;

        try mols.append(gpa, mol);
        try ids.append(arena, final_id);
        try mol_props.append(arena, props_slice);
    }

    const inputs = try arena.alloc(mmp.CompoundInput, mols.items.len);
    for (0..mols.items.len) |i| {
        inputs[i] = .{ .id = ids.items[i], .mol = &mols.items[i], .properties = mol_props.items[i] };
    }

    var idx = try mmp.buildIndex(gpa, inputs, prop_names.items, opts);
    defer idx.deinit();

    var out_file: ?Io.File = null;
    var out_buf: [64 * 1024]u8 = undefined;
    var out_file_writer: Io.File.Writer = undefined;
    var out: *Io.Writer = stdout;
    if (output_path) |out_p| {
        if (!std.mem.eql(u8, out_p, "-")) {
            out_file = Io.Dir.cwd().createFile(io, out_p, .{}) catch |err| {
                try stderr.print("zchem mmp-index: cannot create '{s}': {s}\n", .{ out_p, @errorName(err) });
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

    switch (mode) {
        .rules => {
            if (idx.property_names.len == 0) {
                try out.writeAll("from_smiles\tto_smiles\tradius\tenv\tcount\n");
                for (idx.rules) |r| {
                    try out.print("{s}\t{s}\t{d}\t{s}\t{d}\n", .{ r.from_smiles, r.to_smiles, r.radius, r.env, r.pair_count });
                }
            } else {
                try out.writeAll("from_smiles\tto_smiles\tradius\tenv\tproperty\tcount\tavg\tstd\tkurtosis\tskewness\tmin\tq1\tmedian\tq3\tmax\tpaired_t\tp_value\n");
                for (idx.rules) |r| {
                    for (r.property_stats) |ps| {
                        const s = ps.stats;
                        try out.print("{s}\t{s}\t{d}\t{s}\t{s}\t{d}\t{d:.6}\t", .{
                            r.from_smiles, r.to_smiles, r.radius, r.env, ps.property_name, s.count, s.mean,
                        });
                        try writeOptFloat(out, s.std_dev);
                        try out.writeByte('\t');
                        try writeOptFloat(out, s.kurtosis);
                        try out.writeByte('\t');
                        try writeOptFloat(out, s.skewness);
                        try out.print("\t{d:.6}\t{d:.6}\t{d:.6}\t{d:.6}\t{d:.6}\t", .{
                            s.min, s.q1, s.median, s.q3, s.max,
                        });
                        try writeOptFloat(out, s.paired_t);
                        try out.writeByte('\t');
                        try writeOptFloat(out, s.p_value);
                        try out.writeByte('\n');
                    }
                }
            }
        },
        .pairs => {
            try out.writeAll("id1\tsmiles1\tid2\tsmiles2\tfrom_smiles\tto_smiles\tconstant_smiles\tnum_cuts");
            for (idx.property_names) |pn| try out.print("\tdelta_{s}", .{pn});
            try out.writeByte('\n');
            for (idx.pairs) |p| {
                try out.print("{s}\t{s}\t{s}\t{s}\t{s}\t{s}\t{s}\t{d}", .{
                    p.id1, p.smiles1, p.id2, p.smiles2, p.from_smiles, p.to_smiles, p.constant_smiles, p.num_cuts,
                });
                const p1 = mol_props.items[p.compound1];
                const p2 = mol_props.items[p.compound2];
                for (0..idx.property_names.len) |pi| {
                    try out.writeByte('\t');
                    if (pi < p1.len and pi < p2.len and p1[pi] != null and p2[pi] != null) {
                        try out.print("{d:.6}", .{p2[pi].? - p1[pi].?});
                    }
                }
                try out.writeByte('\n');
            }
        },
    }

    if (out_file != null) {
        out_file_writer.interface.flush() catch |err| {
            try stderr.print("zchem mmp-index: cannot write output: {s}\n", .{@errorName(err)});
            return 1;
        };
    }
    return if (failures > 0) 2 else 0;
}

test "mmp-index CLI rules and pairs" {
    const gpa = std.testing.allocator;
    const io = std.testing.io;
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    try tmp.dir.writeFile(io, .{
        .sub_path = "data.tsv",
        .data = "smiles\tid\tlogP\nc1ccccc1\tc1\t1.68\nCc1ccccc1\tc2\t1.99\nOc1ccccc1\tc3\t1.39\nCc1ccc(O)cc1\tc4\t1.70\n",
    });
    var dir_buf: [Io.Dir.max_path_bytes]u8 = undefined;
    const dir = dir_buf[0..try tmp.dir.realPath(io, &dir_buf)];
    const data_path = try std.fs.path.join(gpa, &.{ dir, "data.tsv" });
    defer gpa.free(data_path);

    var arena = std.heap.ArenaAllocator.init(gpa);
    defer arena.deinit();
    var out: Io.Writer.Allocating = .init(gpa);
    defer out.deinit();
    var err_buf: [256]u8 = undefined;
    var stderr_w: Io.Writer = .fixed(&err_buf);

    const rc = try run(cli_common.testInit(&arena), &.{ "rules", "--header", data_path }, &out.writer, &stderr_w);
    try std.testing.expectEqual(@as(u8, 0), rc);
    try std.testing.expectEqual(@as(usize, 0), stderr_w.buffered().len);
    try std.testing.expect(std.mem.indexOf(u8, out.written(), "[*:1][H]\t[*:1]C\t0\t[*:1]\tlogP\t2\t0.310000") != null);
}
