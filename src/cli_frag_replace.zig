//! `zchem frag-replace`: CReM-style context-keyed fragment database building
//! and `mutate`, `grow`, `link` structure generation.

const std = @import("std");
const Io = std.Io;
const Allocator = std.mem.Allocator;
const zchem = @import("zchem");
const cli_common = @import("cli_common.zig");
const fr = zchem.frag_replace;

pub const usage_text =
    \\Usage:
    \\  zchem frag-replace build [options] [CORPUS.smi]
    \\  zchem frag-replace mutate --db DB.tsv [options] [FILE.smi]
    \\  zchem frag-replace grow --db DB.tsv [options] [FILE.smi]
    \\  zchem frag-replace link --db DB.tsv [options] SMILES1 SMILES2
    \\  zchem frag-replace link --db DB.tsv [options] --pairs [FILE.tsv]
    \\
    \\Context-keyed fragment replacement in the manner of CReM.
    \\
    \\Subcommands:
    \\  build   Fragment a SMILES corpus and write a context-keyed fragment
    \\          database TSV (radius, env, core, heavy_atoms, freq).
    \\  mutate  Replace fragments of each input molecule with context-compatible
    \\          fragments from --db; writes one product SMILES per line with the
    \\          input name.
    \\  grow    Attach 1-cut substituents from --db at replaceable hydrogens
    \\          (or explicit [*:1] attachment points) of each input molecule.
    \\  link    Link two molecules (either SMILES1 SMILES2 on the command line
    \\          or tab/space-separated pairs with --pairs) via 2-cut linkers
    \\          from --db.
    \\
    \\Build options:
    \\  --min-radius N        Minimum context bond radius (default 1; 0 for class)
    \\  --max-radius N        Maximum context bond radius (default 3)
    \\  --max-cuts N          Maximum bonds cut per molecule (1..3, default 3)
    \\  --max-cut-bonds N     Skip molecules with more cuttable bonds (default 30)
    \\  --max-heavy N         Maximum heavy atoms in indexed fragments (default 20)
    \\  --keep-stereo         Retain stereochemistry in contexts and fragments
    \\
    \\Generation options (mutate, grow, link):
    \\  --db FILE             Fragment database TSV built by `frag-replace build`
    \\  --radius N            Context bond radius to match (default 3)
    \\  --min-freq N          Minimum fragment frequency in DB (default 1)
    \\  --max-replacements N  Maximum products per input (default 0 = unlimited)
    \\  --keep-stereo         Retain stereochemistry
    \\  mutate only:
    \\    --min-size N        Minimum heavy atoms of removed fragment (default 0)
    \\    --max-size N        Maximum heavy atoms of removed fragment (default 10)
    \\    --min-inc N         Minimum heavy-atom delta (default -2)
    \\    --max-inc N         Maximum heavy-atom delta (default 2)
    \\    --min-replace-size N  Minimum heavy atoms of replacement (default 0)
    \\    --max-replace-size N  Maximum heavy atoms of replacement (default 0)
    \\    --max-cuts N        Maximum cuts on input molecule (default 3)
    \\  grow / link:
    \\    --min-atoms N       Minimum heavy atoms of added/linker fragment (default 1)
    \\    --max-atoms N       Maximum heavy atoms of added/linker fragment (default 10)
    \\
    \\Common options:
    \\  --smiles-dialect D    opensmiles (default) or rdkit
    \\  -o, --output FILE     Write to FILE instead of standard output
    \\  -h, --help            Show this help
    \\
;

const Args = struct {
    args: []const []const u8,
    next: usize = 0,
    stderr: *Io.Writer,

    const Error = error{Usage} || Io.Writer.Error;

    fn fail(self: *Args, comptime fmt: []const u8, values: anytype) Error {
        try self.stderr.print("zchem frag-replace: " ++ fmt ++ "\n", values);
        return error.Usage;
    }

    fn value(self: *Args, option: []const u8) Error![]const u8 {
        if (self.next >= self.args.len) return self.fail("{s} needs a value", .{option});
        defer self.next += 1;
        return self.args[self.next];
    }

    fn int(self: *Args, comptime T: type, option: []const u8) Error!T {
        const text = try self.value(option);
        return std.fmt.parseInt(T, text, 10) catch self.fail("invalid value '{s}' for {s}", .{ text, option });
    }
};

fn readAll(gpa: Allocator, io: Io, path: []const u8, stderr: *Io.Writer) ![]u8 {
    var file: ?Io.File = null;
    defer if (file) |f| f.close(io);
    var buf: [64 * 1024]u8 = undefined;
    var reader: Io.File.Reader = undefined;
    if (std.mem.eql(u8, path, "-")) {
        reader = .initStreaming(.stdin(), io, &buf);
    } else {
        file = cli_common.openInput(io, path) catch |err| {
            try stderr.print("zchem frag-replace: cannot open '{s}': {s}\n", .{ path, @errorName(err) });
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

fn openOutput(
    io: Io,
    output_path: ?[]const u8,
    stdout: *Io.Writer,
    stderr: *Io.Writer,
    out_file: *?Io.File,
    out_buf: *[64 * 1024]u8,
    out_file_writer: *Io.File.Writer,
) !*Io.Writer {
    if (output_path) |p| {
        if (!std.mem.eql(u8, p, "-")) {
            out_file.* = Io.Dir.cwd().createFile(io, p, .{}) catch |err| {
                try stderr.print("zchem frag-replace: cannot create '{s}': {s}\n", .{ p, @errorName(err) });
                return error.Usage;
            };
            out_file_writer.* = .initStreaming(out_file.*.?, io, out_buf);
            return &out_file_writer.interface;
        }
    }
    return stdout;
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
    const cmd = args[0];
    var a: Args = .{ .args = args[1..], .stderr = stderr };
    if (std.mem.eql(u8, cmd, "build")) return runBuild(init, &a, stdout, stderr);
    if (std.mem.eql(u8, cmd, "mutate")) return runMutate(init, &a, stdout, stderr);
    if (std.mem.eql(u8, cmd, "grow")) return runGrow(init, &a, stdout, stderr);
    if (std.mem.eql(u8, cmd, "link")) return runLink(init, &a, stdout, stderr);
    try stderr.print("zchem frag-replace: unknown subcommand '{s}' (expected build, mutate, grow or link)\n", .{cmd});
    return error.Usage;
}

fn parseDialect(a: *Args, option: []const u8) !zchem.smiles_parser.Dialect {
    const d = try a.value(option);
    return std.meta.stringToEnum(zchem.smiles_parser.Dialect, d) orelse
        a.fail("unknown SMILES dialect '{s}' (opensmiles or rdkit)", .{d});
}

fn runBuild(init: std.process.Init, a: *Args, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    var opts: fr.BuildOptions = .{};
    var output_path: ?[]const u8 = null;
    var dialect: zchem.smiles_parser.Dialect = .opensmiles;
    var input_path: []const u8 = "-";
    var saw_pos = false;

    while (a.next < a.args.len) {
        const arg = a.args[a.next];
        a.next += 1;
        if (std.mem.eql(u8, arg, "--min-radius")) {
            opts.min_radius = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--max-radius")) {
            opts.max_radius = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--max-cuts")) {
            opts.max_cuts = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--max-cut-bonds")) {
            opts.max_cut_bonds = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--max-heavy")) {
            opts.max_heavy_atoms = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--keep-stereo")) {
            opts.keep_stereo = true;
        } else if (std.mem.eql(u8, arg, "--smiles-dialect")) {
            dialect = try parseDialect(a, arg);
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

    if (opts.min_radius > opts.max_radius) return a.fail("--min-radius must not exceed --max-radius", .{});
    if (opts.max_cuts < 1 or opts.max_cuts > 3) return a.fail("--max-cuts must be 1, 2 or 3", .{});

    const io = init.io;
    const gpa = init.gpa;
    if (output_path) |op| {
        if (cli_common.sameFile(io, input_path, op)) {
            try cli_common.reportSameFile(stderr, "frag-replace", op);
            return error.Usage;
        }
    }

    const text = try readAll(gpa, io, input_path, stderr);
    defer gpa.free(text);

    var builder = try fr.Builder.init(gpa, opts);
    defer builder.deinit();

    var failures: usize = 0;
    var lines = std.mem.splitScalar(u8, text, '\n');
    var line_no: usize = 0;
    while (lines.next()) |raw| {
        line_no += 1;
        const line = std.mem.trimEnd(u8, raw, "\r");
        if (std.mem.trim(u8, line, " \t").len == 0) continue;
        const parts = zchem.cxsmiles.split(line);
        const smi_with_cx = if (parts.block != null)
            line[0 .. (@intFromPtr(parts.block.?.ptr) - @intFromPtr(line.ptr)) + parts.block.?.len]
        else
            parts.smiles;

        var diag: zchem.Diagnostic = .{};
        var mol = zchem.parseSmiles(gpa, smi_with_cx, .{ .smiles_dialect = dialect, .diagnostic = &diag }) catch |err| {
            failures += 1;
            try stderr.print("line {d}: {s}\n", .{ line_no, if (diag.message.len > 0) diag.message else @errorName(err) });
            continue;
        };
        defer mol.deinit();
        try builder.addMol(&mol);
    }

    var db = try builder.finish();
    defer db.deinit();

    var out_file: ?Io.File = null;
    var out_buf: [64 * 1024]u8 = undefined;
    var out_file_writer: Io.File.Writer = undefined;
    const out = try openOutput(io, output_path, stdout, stderr, &out_file, &out_buf, &out_file_writer);
    defer if (out_file) |f| {
        out_file_writer.interface.flush() catch {};
        f.close(io);
    };

    try db.writeTsv(gpa, out);
    if (out_file != null) {
        out_file_writer.interface.flush() catch |err| {
            try stderr.print("zchem frag-replace: cannot write output: {s}\n", .{@errorName(err)});
            return 1;
        };
    }
    return if (failures > 0) 2 else 0;
}

fn loadDb(gpa: Allocator, io: Io, db_path: ?[]const u8, a: *Args, stderr: *Io.Writer) !fr.Database {
    const p = db_path orelse return a.fail("needs --db FILE", .{});
    const text = try readAll(gpa, io, p, stderr);
    defer gpa.free(text);
    return fr.Database.readTsv(gpa, text) catch |err| switch (err) {
        error.OutOfMemory => return err,
        else => a.fail("invalid fragment database '{s}'", .{p}),
    };
}

fn runMutate(init: std.process.Init, a: *Args, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    var opts: fr.MutateOptions = .{};
    var db_path: ?[]const u8 = null;
    var output_path: ?[]const u8 = null;
    var dialect: zchem.smiles_parser.Dialect = .opensmiles;
    var input_path: []const u8 = "-";
    var saw_pos = false;

    while (a.next < a.args.len) {
        const arg = a.args[a.next];
        a.next += 1;
        if (std.mem.eql(u8, arg, "--db")) {
            db_path = try a.value(arg);
        } else if (std.mem.eql(u8, arg, "--radius")) {
            opts.radius = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--min-size")) {
            opts.min_size = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--max-size")) {
            opts.max_size = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--min-inc")) {
            opts.min_inc = try a.int(i32, arg);
        } else if (std.mem.eql(u8, arg, "--max-inc")) {
            opts.max_inc = try a.int(i32, arg);
        } else if (std.mem.eql(u8, arg, "--min-replace-size")) {
            opts.min_replace_size = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--max-replace-size")) {
            opts.max_replace_size = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--min-freq")) {
            opts.min_freq = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--max-cuts")) {
            opts.max_cuts = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--max-replacements")) {
            opts.max_replacements = try a.int(usize, arg);
        } else if (std.mem.eql(u8, arg, "--keep-stereo")) {
            opts.keep_stereo = true;
        } else if (std.mem.eql(u8, arg, "--smiles-dialect")) {
            dialect = try parseDialect(a, arg);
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

    if (opts.min_size > opts.max_size) return a.fail("--min-size must not exceed --max-size", .{});
    if (opts.min_inc > opts.max_inc) return a.fail("--min-inc must not exceed --max-inc", .{});
    if (opts.max_cuts < 1 or opts.max_cuts > 3) return a.fail("--max-cuts must be 1, 2 or 3", .{});

    const io = init.io;
    const gpa = init.gpa;
    if (output_path) |op| {
        if (cli_common.sameFile(io, input_path, op) or (db_path != null and cli_common.sameFile(io, db_path.?, op))) {
            try cli_common.reportSameFile(stderr, "frag-replace", op);
            return error.Usage;
        }
    }

    var db = try loadDb(gpa, io, db_path, a, stderr);
    defer db.deinit();

    const text = try readAll(gpa, io, input_path, stderr);
    defer gpa.free(text);

    var out_file: ?Io.File = null;
    var out_buf: [64 * 1024]u8 = undefined;
    var out_file_writer: Io.File.Writer = undefined;
    const out = try openOutput(io, output_path, stdout, stderr, &out_file, &out_buf, &out_file_writer);
    defer if (out_file) |f| {
        out_file_writer.interface.flush() catch {};
        f.close(io);
    };

    var failures: usize = 0;
    var lines = std.mem.splitScalar(u8, text, '\n');
    var line_no: usize = 0;
    while (lines.next()) |raw| {
        line_no += 1;
        const line = std.mem.trimEnd(u8, raw, "\r");
        if (std.mem.trim(u8, line, " \t").len == 0) continue;
        const parts = zchem.cxsmiles.split(line);
        const smi_with_cx = if (parts.block != null)
            line[0 .. (@intFromPtr(parts.block.?.ptr) - @intFromPtr(line.ptr)) + parts.block.?.len]
        else
            parts.smiles;

        var diag: zchem.Diagnostic = .{};
        var mol = zchem.parseSmiles(gpa, smi_with_cx, .{ .smiles_dialect = dialect, .diagnostic = &diag }) catch |err| {
            failures += 1;
            try stderr.print("line {d}: {s}\n", .{ line_no, if (diag.message.len > 0) diag.message else @errorName(err) });
            continue;
        };
        defer mol.deinit();

        var prods = try fr.mutate(gpa, &db, &mol, opts);
        defer prods.deinit();
        for (prods.items) |psmi| {
            try out.writeAll(psmi);
            try cli_common.endLine(out, parts.rest);
        }
    }

    if (out_file != null) {
        out_file_writer.interface.flush() catch |err| {
            try stderr.print("zchem frag-replace: cannot write output: {s}\n", .{@errorName(err)});
            return 1;
        };
    }
    return if (failures > 0) 2 else 0;
}

fn runGrow(init: std.process.Init, a: *Args, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    var opts: fr.GrowOptions = .{};
    var db_path: ?[]const u8 = null;
    var output_path: ?[]const u8 = null;
    var dialect: zchem.smiles_parser.Dialect = .opensmiles;
    var input_path: []const u8 = "-";
    var saw_pos = false;

    while (a.next < a.args.len) {
        const arg = a.args[a.next];
        a.next += 1;
        if (std.mem.eql(u8, arg, "--db")) {
            db_path = try a.value(arg);
        } else if (std.mem.eql(u8, arg, "--radius")) {
            opts.radius = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--min-atoms")) {
            opts.min_atoms = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--max-atoms")) {
            opts.max_atoms = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--min-freq")) {
            opts.min_freq = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--max-replacements")) {
            opts.max_replacements = try a.int(usize, arg);
        } else if (std.mem.eql(u8, arg, "--keep-stereo")) {
            opts.keep_stereo = true;
        } else if (std.mem.eql(u8, arg, "--smiles-dialect")) {
            dialect = try parseDialect(a, arg);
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

    if (opts.max_atoms > 0 and opts.min_atoms > opts.max_atoms) return a.fail("--min-atoms must not exceed --max-atoms", .{});

    const io = init.io;
    const gpa = init.gpa;
    if (output_path) |op| {
        if (cli_common.sameFile(io, input_path, op) or (db_path != null and cli_common.sameFile(io, db_path.?, op))) {
            try cli_common.reportSameFile(stderr, "frag-replace", op);
            return error.Usage;
        }
    }

    var db = try loadDb(gpa, io, db_path, a, stderr);
    defer db.deinit();

    const text = try readAll(gpa, io, input_path, stderr);
    defer gpa.free(text);

    var out_file: ?Io.File = null;
    var out_buf: [64 * 1024]u8 = undefined;
    var out_file_writer: Io.File.Writer = undefined;
    const out = try openOutput(io, output_path, stdout, stderr, &out_file, &out_buf, &out_file_writer);
    defer if (out_file) |f| {
        out_file_writer.interface.flush() catch {};
        f.close(io);
    };

    var failures: usize = 0;
    var lines = std.mem.splitScalar(u8, text, '\n');
    var line_no: usize = 0;
    while (lines.next()) |raw| {
        line_no += 1;
        const line = std.mem.trimEnd(u8, raw, "\r");
        if (std.mem.trim(u8, line, " \t").len == 0) continue;
        const parts = zchem.cxsmiles.split(line);
        const smi_with_cx = if (parts.block != null)
            line[0 .. (@intFromPtr(parts.block.?.ptr) - @intFromPtr(line.ptr)) + parts.block.?.len]
        else
            parts.smiles;

        var diag: zchem.Diagnostic = .{};
        var mol = zchem.parseSmiles(gpa, smi_with_cx, .{ .smiles_dialect = dialect, .diagnostic = &diag }) catch |err| {
            failures += 1;
            try stderr.print("line {d}: {s}\n", .{ line_no, if (diag.message.len > 0) diag.message else @errorName(err) });
            continue;
        };
        defer mol.deinit();

        var prods = try fr.grow(gpa, &db, &mol, opts);
        defer prods.deinit();
        for (prods.items) |psmi| {
            try out.writeAll(psmi);
            try cli_common.endLine(out, parts.rest);
        }
    }

    if (out_file != null) {
        out_file_writer.interface.flush() catch |err| {
            try stderr.print("zchem frag-replace: cannot write output: {s}\n", .{@errorName(err)});
            return 1;
        };
    }
    return if (failures > 0) 2 else 0;
}

fn runLink(init: std.process.Init, a: *Args, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    var opts: fr.LinkOptions = .{};
    var db_path: ?[]const u8 = null;
    var output_path: ?[]const u8 = null;
    var dialect: zchem.smiles_parser.Dialect = .opensmiles;
    var pairs_mode = false;
    var positional: [2][]const u8 = undefined;
    var n_pos: usize = 0;

    while (a.next < a.args.len) {
        const arg = a.args[a.next];
        a.next += 1;
        if (std.mem.eql(u8, arg, "--db")) {
            db_path = try a.value(arg);
        } else if (std.mem.eql(u8, arg, "--radius")) {
            opts.radius = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--min-atoms")) {
            opts.min_atoms = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--max-atoms")) {
            opts.max_atoms = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--min-freq")) {
            opts.min_freq = try a.int(u32, arg);
        } else if (std.mem.eql(u8, arg, "--max-replacements")) {
            opts.max_replacements = try a.int(usize, arg);
        } else if (std.mem.eql(u8, arg, "--keep-stereo")) {
            opts.keep_stereo = true;
        } else if (std.mem.eql(u8, arg, "--pairs")) {
            pairs_mode = true;
        } else if (std.mem.eql(u8, arg, "--smiles-dialect")) {
            dialect = try parseDialect(a, arg);
        } else if (std.mem.eql(u8, arg, "-o") or std.mem.eql(u8, arg, "--output")) {
            output_path = try a.value(arg);
        } else if (arg.len > 1 and arg[0] == '-') {
            return a.fail("unknown option '{s}'", .{arg});
        } else {
            if (n_pos >= 2) return a.fail("too many positional arguments", .{});
            positional[n_pos] = arg;
            n_pos += 1;
        }
    }

    if (opts.max_atoms > 0 and opts.min_atoms > opts.max_atoms) return a.fail("--min-atoms must not exceed --max-atoms", .{});
    if (!pairs_mode and n_pos != 2) return a.fail("needs SMILES1 SMILES2 (or --pairs [FILE])", .{});
    if (pairs_mode and n_pos > 1) return a.fail("--pairs takes at most one input file", .{});

    const io = init.io;
    const gpa = init.gpa;
    const input_path: []const u8 = if (pairs_mode and n_pos == 1) positional[0] else "-";
    if (output_path) |op| {
        if ((pairs_mode and cli_common.sameFile(io, input_path, op)) or
            (db_path != null and cli_common.sameFile(io, db_path.?, op)))
        {
            try cli_common.reportSameFile(stderr, "frag-replace", op);
            return error.Usage;
        }
    }

    var db = try loadDb(gpa, io, db_path, a, stderr);
    defer db.deinit();

    var out_file: ?Io.File = null;
    var out_buf: [64 * 1024]u8 = undefined;
    var out_file_writer: Io.File.Writer = undefined;
    const out = try openOutput(io, output_path, stdout, stderr, &out_file, &out_buf, &out_file_writer);
    defer if (out_file) |f| {
        out_file_writer.interface.flush() catch {};
        f.close(io);
    };

    var failures: usize = 0;
    if (!pairs_mode) {
        var m1 = zchem.parseSmiles(gpa, positional[0], .{ .smiles_dialect = dialect }) catch |err| {
            return a.fail("cannot parse '{s}': {s}", .{ positional[0], @errorName(err) });
        };
        defer m1.deinit();
        var m2 = zchem.parseSmiles(gpa, positional[1], .{ .smiles_dialect = dialect }) catch |err| {
            return a.fail("cannot parse '{s}': {s}", .{ positional[1], @errorName(err) });
        };
        defer m2.deinit();
        var prods = try fr.link(gpa, &db, &m1, &m2, opts);
        defer prods.deinit();
        for (prods.items) |psmi| {
            try out.print("{s}\n", .{psmi});
        }
    } else {
        const text = try readAll(gpa, io, input_path, stderr);
        defer gpa.free(text);
        var lines = std.mem.splitScalar(u8, text, '\n');
        var line_no: usize = 0;
        while (lines.next()) |raw| {
            line_no += 1;
            const line = std.mem.trimEnd(u8, raw, "\r");
            if (std.mem.trim(u8, line, " \t").len == 0) continue;
            var toks = std.mem.tokenizeAny(u8, line, " \t");
            const s1 = toks.next() orelse continue;
            const s2 = toks.next() orelse {
                failures += 1;
                try stderr.print("line {d}: needs two SMILES\n", .{line_no});
                continue;
            };
            const rest = toks.rest();
            var m1 = zchem.parseSmiles(gpa, s1, .{ .smiles_dialect = dialect }) catch |err| {
                failures += 1;
                try stderr.print("line {d}: {s}\n", .{ line_no, @errorName(err) });
                continue;
            };
            defer m1.deinit();
            var m2 = zchem.parseSmiles(gpa, s2, .{ .smiles_dialect = dialect }) catch |err| {
                failures += 1;
                try stderr.print("line {d}: {s}\n", .{ line_no, @errorName(err) });
                continue;
            };
            defer m2.deinit();
            var prods = try fr.link(gpa, &db, &m1, &m2, opts);
            defer prods.deinit();
            for (prods.items) |psmi| {
                try out.writeAll(psmi);
                try cli_common.endLine(out, rest);
            }
        }
    }

    if (out_file != null) {
        out_file_writer.interface.flush() catch |err| {
            try stderr.print("zchem frag-replace: cannot write output: {s}\n", .{@errorName(err)});
            return 1;
        };
    }
    return if (failures > 0) 2 else 0;
}

test "frag-replace CLI build, mutate, grow, link" {
    const gpa = std.testing.allocator;
    const io = std.testing.io;
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    try tmp.dir.writeFile(io, .{
        .sub_path = "corpus.smi",
        .data = "Cc1ccccc1\nOc1ccccc1\nFc1ccccc1\nc1ccc(Oc2ccccc2)cc1\nc1ccc(Cc2ccccc2)cc1\n",
    });
    try tmp.dir.writeFile(io, .{
        .sub_path = "query.smi",
        .data = "Cc1ccccc1 tol\n",
    });

    var dir_buf: [Io.Dir.max_path_bytes]u8 = undefined;
    const dir = dir_buf[0..try tmp.dir.realPath(io, &dir_buf)];
    const corpus_path = try std.fs.path.join(gpa, &.{ dir, "corpus.smi" });
    defer gpa.free(corpus_path);
    const db_path = try std.fs.path.join(gpa, &.{ dir, "frags.tsv" });
    defer gpa.free(db_path);
    const query_path = try std.fs.path.join(gpa, &.{ dir, "query.smi" });
    defer gpa.free(query_path);

    var arena = std.heap.ArenaAllocator.init(gpa);
    defer arena.deinit();
    var err_buf: [256]u8 = undefined;
    var stderr_w: Io.Writer = .fixed(&err_buf);
    var out: Io.Writer.Allocating = .init(gpa);
    defer out.deinit();

    // 1. Build DB.
    const rc_b = try run(cli_common.testInit(&arena), &.{ "build", "--max-radius", "2", "-o", db_path, corpus_path }, &out.writer, &stderr_w);
    try std.testing.expectEqual(@as(u8, 0), rc_b);
    try std.testing.expectEqual(@as(usize, 0), stderr_w.buffered().len);

    // 2. Mutate toluene.
    out.clearRetainingCapacity();
    const rc_m = try run(cli_common.testInit(&arena), &.{ "mutate", "--db", db_path, "--radius", "1", "--min-size", "1", "--max-size", "3", "--min-inc", "-3", "--max-inc", "3", query_path }, &out.writer, &stderr_w);
    try std.testing.expectEqual(@as(u8, 0), rc_m);
    try std.testing.expect(std.mem.indexOf(u8, out.written(), "Fc1ccccc1\ttol\n") != null);
    try std.testing.expect(std.mem.indexOf(u8, out.written(), "Oc1ccccc1\ttol\n") != null);

    // 3. Link two benzenes.
    out.clearRetainingCapacity();
    const rc_l = try run(cli_common.testInit(&arena), &.{ "link", "--db", db_path, "--radius", "1", "c1ccccc1", "c1ccccc1" }, &out.writer, &stderr_w);
    try std.testing.expectEqual(@as(u8, 0), rc_l);
    try std.testing.expect(std.mem.indexOf(u8, out.written(), "c1ccc(cc1)Oc1ccccc1\n") != null);
    try std.testing.expect(std.mem.indexOf(u8, out.written(), "c1ccc(cc1)Cc1ccccc1\n") != null);
}
