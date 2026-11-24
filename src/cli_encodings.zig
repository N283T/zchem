//! `zchem protonate`, `zchem selfies` and `zchem deepsmiles`: protonation
//! states after Dimorphite-DL and the SELFIES and DeepSMILES string
//! encodings on the command line.

const std = @import("std");
const Io = std.Io;
const Allocator = std.mem.Allocator;
const zchem = @import("zchem");

pub const usage_text =
    \\Usage:
    \\  zchem protonate [--min-ph X] [--max-ph Y] [--precision P]
    \\                  [--max-variants N] [--sites] [FILE]
    \\  zchem selfies [--decode] [--raw] [FILE]
    \\  zchem deepsmiles [--decode] [--raw] [--no-rings] [--no-branches] [FILE]
    \\
    \\protonate  Write the protonation states of each molecule at a pH range
    \\           (Dimorphite-DL's method and site table), one line per
    \\           state: canonical SMILES, then the rest of the input line.
    \\           --min-ph and --max-ph give the range (default 6.4 to 8.4),
    \\           --precision the width of a pKa range in standard
    \\           deviations (default 1), --max-variants the most states per
    \\           molecule (default 128; the most probable are kept). --sites
    \\           writes one line per ionizable site instead: the input SMILES,
    \\           the atom (from 0, input order), the group, the pKa mean,
    \\           standard deviation and range, and its state (protonated,
    \\           deprotonated or both), tab-separated.
    \\selfies    Write each molecule as SELFIES (from its canonical Kekule
    \\           SMILES), then the rest of the input line. --decode reads
    \\           SELFIES strings (first field) and writes canonical SMILES;
    \\           with --raw the SMILES the selfies package's decoder writes.
    \\           For SELFIES made from RDKit's SMILES, decode with
    \\           --smiles-dialect rdkit (lone-pair stereocentres).
    \\deepsmiles Write each molecule's canonical SMILES as DeepSMILES (ring
    \\           closures as ring sizes, no opening parentheses); --raw
    \\           converts the SMILES text as it is, --no-rings and
    \\           --no-branches turn either change off. --decode reads
    \\           DeepSMILES (first field) and writes canonical SMILES, or
    \\           with --raw the decoded text.
    \\
    \\A line that cannot be converted is reported on standard error and
    \\written with an empty first field; the exit status is then 2.
    \\
;

const Context = struct {
    init: std.process.Init,
    name: []const u8,
    stdout: *Io.Writer,
    stderr: *Io.Writer,

    fn usage(self: *const Context, comptime fmt: []const u8, values: anytype) !u8 {
        try self.stderr.print("zchem {s}: " ++ fmt ++ "\n", .{self.name} ++ values);
        return 1;
    }
};

/// Calls `handler.line(allocator, number, first_field, rest, out)` for each
/// input line; `first_field` ends at the first blank (after a CXSMILES block
/// when `smiles` is set), `rest` keeps the blank.
fn forEachLine(ctx: *const Context, path: ?[]const u8, smiles: bool, handler: anytype) !u8 {
    const io = ctx.init.io;
    var file: Io.File = .stdin();
    var close_file = false;
    if (path) |p| {
        if (!std.mem.eql(u8, p, "-")) {
            file = Io.Dir.cwd().openFile(io, p, .{}) catch |err| {
                return ctx.usage("cannot open '{s}': {s}", .{ p, @errorName(err) });
            };
            close_file = true;
        }
    }
    defer if (close_file) file.close(io);
    const gpa = ctx.init.gpa;
    const buffer = try gpa.alloc(u8, 4 * 1024 * 1024);
    defer gpa.free(buffer);
    var file_reader = file.readerStreaming(io, buffer);
    const reader = &file_reader.interface;
    var arena = std.heap.ArenaAllocator.init(gpa);
    defer arena.deinit();

    var failures: usize = 0;
    var number: usize = 0;
    while (true) {
        const raw = reader.takeDelimiter('\n') catch |err| switch (err) {
            error.StreamTooLong => return ctx.usage("line {d} is too long", .{number + 1}),
            else => return err,
        } orelse break;
        number += 1;
        const text = std.mem.trimEnd(u8, raw, "\r");
        var end: usize = undefined;
        if (smiles) {
            const parts = zchem.cxsmiles.split(text);
            end = if (parts.block) |b| parts.block_pos + b.len else parts.smiles.len;
        } else {
            end = std.mem.indexOfAny(u8, text, " \t") orelse text.len;
        }
        _ = arena.reset(.retain_capacity);
        const ok = try handler.line(arena.allocator(), number, text[0..end], text[end..], ctx.stdout);
        if (!ok) failures += 1;
    }
    return if (failures > 0) 2 else 0;
}

fn reportSmilesError(ctx: *const Context, number: usize, err: anyerror, diag: zchem.Diagnostic, text: []const u8) !void {
    try ctx.stderr.print("line {d}: {s}", .{ number, @errorName(err) });
    if (diag.pos) |pos| try ctx.stderr.print(" at position {d}", .{pos + 1});
    if (diag.message.len > 0) try ctx.stderr.print(": {s}", .{diag.message});
    try ctx.stderr.print(": {s}\n", .{text});
}

fn parse(ctx: *const Context, allocator: Allocator, number: usize, text: []const u8, dialect: zchem.smiles_parser.Dialect) !?zchem.Mol {
    var diag: zchem.Diagnostic = .{};
    return zchem.parseSmiles(allocator, text, .{ .diagnostic = &diag, .smiles_dialect = dialect }) catch |err| switch (err) {
        error.OutOfMemory => return err,
        else => {
            try reportSmilesError(ctx, number, err, diag, text);
            return null;
        },
    };
}

/// Option parsing shared by the three commands: `--smiles-dialect`, one
/// input file.
const Args = struct {
    ctx: *const Context,
    args: []const []const u8,
    i: usize = 0,
    path: ?[]const u8 = null,
    dialect: zchem.smiles_parser.Dialect = .opensmiles,

    const Next = union(enum) { option: []const u8, done, failed: u8 };

    fn next(self: *Args) !Next {
        while (self.i < self.args.len) {
            const arg = self.args[self.i];
            self.i += 1;
            if (std.mem.eql(u8, arg, "-h") or std.mem.eql(u8, arg, "--help")) {
                try self.ctx.stdout.writeAll(usage_text);
                return .{ .failed = 0 };
            }
            if (std.mem.eql(u8, arg, "--smiles-dialect")) {
                const v = self.value() orelse return .{ .failed = try self.ctx.usage("--smiles-dialect needs opensmiles or rdkit", .{}) };
                self.dialect = std.meta.stringToEnum(zchem.smiles_parser.Dialect, v) orelse
                    return .{ .failed = try self.ctx.usage("unknown SMILES dialect '{s}'", .{v}) };
                continue;
            }
            if (arg.len > 1 and arg[0] == '-') return .{ .option = arg };
            if (self.path != null) return .{ .failed = try self.ctx.usage("more than one input file", .{}) };
            self.path = arg;
        }
        return .done;
    }

    fn value(self: *Args) ?[]const u8 {
        if (self.i >= self.args.len) return null;
        defer self.i += 1;
        return self.args[self.i];
    }

    fn number(self: *Args, comptime T: type, option: []const u8) !union(enum) { ok: T, failed: u8 } {
        const text = self.value() orelse return .{ .failed = try self.ctx.usage("{s} needs a value", .{option}) };
        const v = (if (T == f64) std.fmt.parseFloat(f64, text) else std.fmt.parseInt(T, text, 10)) catch
            return .{ .failed = try self.ctx.usage("invalid value '{s}' for {s}", .{ text, option }) };
        return .{ .ok = v };
    }
};

// ---------------------------------------------------------------------------

const Protonate = struct {
    ctx: *const Context,
    model: *const zchem.protonation.Model,
    options: zchem.protonation.Options,
    sites: bool,
    dialect: zchem.smiles_parser.Dialect,

    fn line(self: *Protonate, allocator: Allocator, number: usize, text: []const u8, rest: []const u8, out: *Io.Writer) !bool {
        var m = (try parse(self.ctx, allocator, number, text, self.dialect)) orelse {
            if (!self.sites) try out.print("{s}\n", .{rest});
            return false;
        };
        if (self.sites) {
            const sites = try self.model.findSites(allocator, &m, self.options);
            for (sites) |s| {
                try out.print("{s}\t{d}\t{s}\t{d:.3}\t{d:.3}\t{d:.3}\t{d:.3}\t{s}\n", .{
                    text, s.atom, s.name, s.mean, s.stdev, s.pka_min, s.pka_max, @tagName(s.state),
                });
            }
            return true;
        }
        var variants = try self.model.enumerate(allocator, &m, self.options);
        defer variants.deinit();
        if (variants.fallback) try self.ctx.stderr.print("line {d}: the neutral form cannot be sanitized; written unchanged: {s}\n", .{ number, text });
        for (variants.smiles) |s| try out.print("{s}{s}\n", .{ s, rest });
        return true;
    }
};

pub fn protonate(init: std.process.Init, args: []const []const u8, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    const ctx: Context = .{ .init = init, .name = "protonate", .stdout = stdout, .stderr = stderr };
    var a: Args = .{ .ctx = &ctx, .args = args };
    var options: zchem.protonation.Options = .{};
    var sites = false;
    while (true) {
        switch (try a.next()) {
            .done => break,
            .failed => |code| return code,
            .option => |o| {
                if (std.mem.eql(u8, o, "--sites")) {
                    sites = true;
                } else if (std.mem.eql(u8, o, "--min-ph") or std.mem.eql(u8, o, "--max-ph") or std.mem.eql(u8, o, "--precision")) {
                    const v = switch (try a.number(f64, o)) {
                        .ok => |v| v,
                        .failed => |code| return code,
                    };
                    if (std.mem.eql(u8, o, "--min-ph")) options.min_ph = v else if (std.mem.eql(u8, o, "--max-ph")) options.max_ph = v else options.precision = v;
                } else if (std.mem.eql(u8, o, "--max-variants")) {
                    options.max_variants = switch (try a.number(usize, o)) {
                        .ok => |v| v,
                        .failed => |code| return code,
                    };
                } else return ctx.usage("unknown option '{s}'", .{o});
            },
        }
    }
    if (!options.valid()) return ctx.usage("need --min-ph <= --max-ph, --precision 0 to 10 and --max-variants 1 to 10000", .{});
    var model = try zchem.protonation.Model.init(init.gpa);
    defer model.deinit();
    var handler: Protonate = .{ .ctx = &ctx, .model = &model, .options = options, .sites = sites, .dialect = a.dialect };
    return forEachLine(&ctx, a.path, true, &handler);
}

// ---------------------------------------------------------------------------

const Selfies = struct {
    ctx: *const Context,
    decode: bool,
    raw: bool,
    dialect: zchem.smiles_parser.Dialect,

    fn line(self: *Selfies, allocator: Allocator, number: usize, text: []const u8, rest: []const u8, out: *Io.Writer) !bool {
        var diag: zchem.selfies.Diagnostic = .{};
        if (self.decode) {
            const smiles = zchem.selfies.decodeToSmiles(allocator, text, &diag) catch |err| switch (err) {
                error.OutOfMemory => return err,
                else => return self.failed(number, err, diag, text, rest, out),
            };
            if (self.raw) {
                try out.print("{s}{s}\n", .{ smiles, rest });
                return true;
            }
            var m = (try parse(self.ctx, allocator, number, smiles, self.dialect)) orelse {
                try out.print("{s}\n", .{rest});
                return false;
            };
            try out.print("{s}{s}\n", .{ try zchem.writeSmiles(allocator, &m, .{}), rest });
            return true;
        }
        var m = (try parse(self.ctx, allocator, number, text, self.dialect)) orelse {
            try out.print("{s}\n", .{rest});
            return false;
        };
        const s = zchem.selfies.encode(allocator, &m, &diag) catch |err| switch (err) {
            error.OutOfMemory => return err,
            else => return self.failed(number, err, diag, text, rest, out),
        };
        try out.print("{s}{s}\n", .{ s, rest });
        return true;
    }

    fn failed(self: *Selfies, number: usize, err: anyerror, diag: zchem.selfies.Diagnostic, text: []const u8, rest: []const u8, out: *Io.Writer) !bool {
        try self.ctx.stderr.print("line {d}: {s}", .{ number, @errorName(err) });
        if (diag.message.len > 0) try self.ctx.stderr.print(": {s}", .{diag.message});
        try self.ctx.stderr.print(": {s}\n", .{text});
        try out.print("{s}\n", .{rest});
        return false;
    }
};

pub fn selfies(init: std.process.Init, args: []const []const u8, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    const ctx: Context = .{ .init = init, .name = "selfies", .stdout = stdout, .stderr = stderr };
    var a: Args = .{ .ctx = &ctx, .args = args };
    var handler: Selfies = .{ .ctx = &ctx, .decode = false, .raw = false, .dialect = .opensmiles };
    while (true) {
        switch (try a.next()) {
            .done => break,
            .failed => |code| return code,
            .option => |o| {
                if (std.mem.eql(u8, o, "--decode")) {
                    handler.decode = true;
                } else if (std.mem.eql(u8, o, "--raw")) {
                    handler.raw = true;
                } else return ctx.usage("unknown option '{s}'", .{o});
            },
        }
    }
    handler.dialect = a.dialect;
    return forEachLine(&ctx, a.path, !handler.decode, &handler);
}

// ---------------------------------------------------------------------------

const DeepSmiles = struct {
    ctx: *const Context,
    decode: bool,
    raw: bool,
    options: zchem.deepsmiles.Options,
    dialect: zchem.smiles_parser.Dialect,

    fn line(self: *DeepSmiles, allocator: Allocator, number: usize, text: []const u8, rest: []const u8, out: *Io.Writer) !bool {
        var diag: zchem.deepsmiles.Diagnostic = .{};
        if (self.decode) {
            const smiles = zchem.deepsmiles.decode(allocator, text, self.options, &diag) catch |err| switch (err) {
                error.OutOfMemory => return err,
                else => return self.failed(number, err, diag, text, rest, out),
            };
            if (self.raw) {
                try out.print("{s}{s}\n", .{ smiles, rest });
                return true;
            }
            var m = (try parse(self.ctx, allocator, number, smiles, .opensmiles)) orelse {
                try out.print("{s}\n", .{rest});
                return false;
            };
            try out.print("{s}{s}\n", .{ try zchem.writeSmiles(allocator, &m, .{}), rest });
            return true;
        }
        var input = text;
        if (!self.raw) {
            var m = (try parse(self.ctx, allocator, number, text, self.dialect)) orelse {
                try out.print("{s}\n", .{rest});
                return false;
            };
            input = try zchem.writeSmiles(allocator, &m, .{});
        }
        const s = zchem.deepsmiles.encode(allocator, input, self.options, &diag) catch |err| switch (err) {
            error.OutOfMemory => return err,
            else => return self.failed(number, err, diag, text, rest, out),
        };
        try out.print("{s}{s}\n", .{ s, rest });
        return true;
    }

    fn failed(self: *DeepSmiles, number: usize, err: anyerror, diag: zchem.deepsmiles.Diagnostic, text: []const u8, rest: []const u8, out: *Io.Writer) !bool {
        try self.ctx.stderr.print("line {d}: {s} at position {d}", .{ number, @errorName(err), diag.pos + 1 });
        if (diag.message.len > 0) try self.ctx.stderr.print(": {s}", .{diag.message});
        try self.ctx.stderr.print(": {s}\n", .{text});
        try out.print("{s}\n", .{rest});
        return false;
    }
};

pub fn deepsmiles(init: std.process.Init, args: []const []const u8, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    const ctx: Context = .{ .init = init, .name = "deepsmiles", .stdout = stdout, .stderr = stderr };
    var a: Args = .{ .ctx = &ctx, .args = args };
    var handler: DeepSmiles = .{ .ctx = &ctx, .decode = false, .raw = false, .options = .{}, .dialect = .opensmiles };
    while (true) {
        switch (try a.next()) {
            .done => break,
            .failed => |code| return code,
            .option => |o| {
                if (std.mem.eql(u8, o, "--decode")) {
                    handler.decode = true;
                } else if (std.mem.eql(u8, o, "--raw")) {
                    handler.raw = true;
                } else if (std.mem.eql(u8, o, "--no-rings")) {
                    handler.options.rings = false;
                } else if (std.mem.eql(u8, o, "--no-branches")) {
                    handler.options.branches = false;
                } else return ctx.usage("unknown option '{s}'", .{o});
            },
        }
    }
    handler.dialect = a.dialect;
    return forEachLine(&ctx, a.path, !handler.decode and !handler.raw, &handler);
}
