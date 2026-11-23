//! `zchem rxn`: reaction files, reaction utilities, reaction fingerprints
//! and library enumeration on the command line.

const std = @import("std");
const Io = std.Io;
const Allocator = std.mem.Allocator;
const zchem = @import("zchem");

const rio = zchem.reaction_io;
const mdl = zchem.reaction_mdl;

pub const usage_text =
    \\Usage: zchem rxn COMMAND [options] [FILE]
    \\
    \\Commands:
    \\  convert     Read reactions and write them in another format
    \\
    \\Reactions are read as reaction SMARTS, one per line (the text after the
    \\first blank is a name), unless --from says otherwise:
    \\  --from smarts|smiles|rxn|rdf
    \\                  rxn: the input is one RXN block (V2000 or V3000);
    \\                  rdf: an RD file with any number of reactions
    \\
    \\Options for convert:
    \\  --to smarts|smiles|engine|rxn|rxn3000|rdf|rdf3000
    \\                  Output format (default smarts). rxn writes the RXN
    \\                  blocks one after the other; rdf an RD file with one
    \\                  record per reaction and the input line number in a
    \\                  LINE data field. engine is the SMARTS zchem runs the
    \\                  reaction from.
    \\  --separate-agents  Write agents in an agent section of their own
    \\  --no-canonical  Keep the template order instead of sorting
    \\
;

const Format = enum { smarts, smiles, rxn, rdf };

const Input = struct {
    from: Format = .smarts,
    path: ?[]const u8 = null,
};

/// One reaction read from the input, with where it came from.
const Item = struct {
    rxn: ?rio.ChemicalReaction,
    line: usize,
    name: []const u8 = "",
    fields: []const mdl.DataField = &.{},
};

const Context = struct {
    init: std.process.Init,
    gpa: Allocator,
    stdout: *Io.Writer,
    stderr: *Io.Writer,
    failures: usize = 0,

    fn readInput(self: *Context, path: ?[]const u8) ![]u8 {
        const io = self.init.io;
        if (path) |p| {
            if (!std.mem.eql(u8, p, "-")) {
                return Io.Dir.cwd().readFileAlloc(io, p, self.gpa, .unlimited);
            }
        }
        var buf: [64 * 1024]u8 = undefined;
        var reader = Io.File.stdin().readerStreaming(io, &buf);
        return reader.interface.allocRemaining(self.gpa, .unlimited);
    }

    /// Calls `sink.reaction(item)` for every reaction of the input.
    fn forEachReaction(self: *Context, input: Input, sink: anytype) !void {
        const text = self.readInput(input.path) catch |err| {
            try self.stderr.print("zchem rxn: cannot read input: {s}\n", .{@errorName(err)});
            self.failures += 1;
            return;
        };
        defer self.gpa.free(text);
        switch (input.from) {
            .smarts, .smiles => {
                var it = std.mem.splitScalar(u8, text, '\n');
                var line_no: usize = 0;
                while (it.next()) |raw| {
                    line_no += 1;
                    const line = std.mem.trimEnd(u8, raw, "\r");
                    if (line.len == 0 and it.peek() == null) break;
                    var diag: rio.Diagnostic = .{};
                    const parsed = (if (input.from == .smarts)
                        rio.parseSmarts(self.gpa, line, &diag)
                    else
                        rio.parseSmiles(self.gpa, line, &diag)) catch |err| switch (err) {
                        error.OutOfMemory => return err,
                        error.InvalidReaction => blk: {
                            self.failures += 1;
                            try self.stderr.print("line {d}: cannot read reaction at position {d}: {s}\n", .{ line_no, diag.pos + 1, diag.message });
                            break :blk null;
                        },
                    };
                    var item: Item = .{ .rxn = parsed, .line = line_no, .name = nameOf(line) };
                    defer if (item.rxn) |*r| r.deinit();
                    try sink.reaction(self, &item);
                }
            },
            .rxn => {
                var diag: mdl.Diagnostic = .{};
                const parsed = mdl.parseRxnBlock(self.gpa, text, &diag) catch |err| switch (err) {
                    error.OutOfMemory => return err,
                    error.InvalidRxn => blk: {
                        self.failures += 1;
                        try self.stderr.print("line {d}: {s}\n", .{ diag.line, diag.message });
                        break :blk null;
                    },
                };
                var item: Item = .{ .rxn = parsed, .line = 1 };
                defer if (item.rxn) |*r| r.deinit();
                try sink.reaction(self, &item);
            },
            .rdf => {
                var diag: mdl.Diagnostic = .{};
                var reader = mdl.RdfReader.init(self.gpa, text, &diag);
                var n: usize = 0;
                while (true) {
                    const rec = reader.next() catch |err| switch (err) {
                        error.OutOfMemory => return err,
                        error.InvalidRxn => {
                            self.failures += 1;
                            try self.stderr.print("line {d}: {s}\n", .{ diag.line, diag.message });
                            break;
                        },
                    } orelse break;
                    n += 1;
                    var record = rec;
                    var item: Item = .{ .rxn = record.reaction, .line = n, .fields = record.fields };
                    for (record.fields) |f| {
                        if (std.mem.eql(u8, f.name, "LINE")) item.line = std.fmt.parseInt(usize, f.value, 10) catch n;
                    }
                    defer record.deinit();
                    try sink.reaction(self, &item);
                }
            },
        }
    }
};

fn nameOf(line: []const u8) []const u8 {
    const t = std.mem.trim(u8, line, " \t");
    const sp = std.mem.indexOfAny(u8, t, " \t") orelse return "";
    return std.mem.trim(u8, t[sp..], " \t");
}

const OutFormat = enum { smarts, smiles, engine, rxn, rxn3000, rdf, rdf3000 };

const Convert = struct {
    to: OutFormat = .smarts,
    separate_agents: bool = false,
    canonical: ?bool = null,
    started: bool = false,

    fn reaction(self: *Convert, ctx: *Context, item: *Item) !void {
        const gpa = ctx.gpa;
        const out = ctx.stdout;
        const rxn = if (item.rxn) |*r| r else {
            switch (self.to) {
                .smarts, .smiles, .engine => try out.writeByte('\n'),
                else => {},
            }
            return;
        };
        switch (self.to) {
            .smarts, .smiles, .engine => {
                const text = switch (self.to) {
                    .smarts => try rio.writeSmarts(gpa, rxn, .{ .canonical = self.canonical }),
                    .smiles => try rio.writeSmiles(gpa, rxn, .{ .canonical = self.canonical }),
                    else => try rxn.engineSmarts(gpa),
                };
                defer gpa.free(text);
                try out.writeAll(text);
                try out.writeByte('\n');
            },
            .rxn, .rxn3000 => {
                const block = try mdl.writeRxnBlock(gpa, rxn, .{ .separate_agents = self.separate_agents, .v3000 = self.to == .rxn3000 });
                defer gpa.free(block);
                try out.writeAll(block);
            },
            .rdf, .rdf3000 => {
                var buf: std.ArrayList(u8) = .empty;
                defer buf.deinit(gpa);
                if (!self.started) try mdl.writeRdfHeader(gpa, &buf);
                self.started = true;
                var line_buf: [32]u8 = undefined;
                const line_text = try std.fmt.bufPrint(&line_buf, "{d}", .{item.line});
                var fields: std.ArrayList(mdl.DataField) = .empty;
                defer fields.deinit(gpa);
                for (item.fields) |f| {
                    if (!std.mem.eql(u8, f.name, "LINE")) try fields.append(gpa, f);
                }
                try fields.append(gpa, .{ .name = "LINE", .value = line_text });
                try mdl.writeRdfRecord(gpa, &buf, rxn, fields.items, .{ .separate_agents = self.separate_agents, .v3000 = self.to == .rdf3000 });
                try out.writeAll(buf.items);
            },
        }
    }
};

fn parseFormat(text: []const u8) ?Format {
    return std.meta.stringToEnum(Format, text);
}

/// Entry point: `args` are the arguments after `rxn`.
pub fn run(init: std.process.Init, args: []const []const u8, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    if (args.len == 0 or std.mem.eql(u8, args[0], "-h") or std.mem.eql(u8, args[0], "--help")) {
        try (if (args.len == 0) stderr else stdout).writeAll(usage_text);
        return if (args.len == 0) 1 else 0;
    }
    var ctx: Context = .{ .init = init, .gpa = init.gpa, .stdout = stdout, .stderr = stderr };
    const command = args[0];
    var input: Input = .{};
    var positional: std.ArrayList([]const u8) = .empty;
    defer positional.deinit(init.gpa);
    var convert: Convert = .{};
    var i: usize = 1;
    while (i < args.len) : (i += 1) {
        const arg = args[i];
        const value: ?[]const u8 = if (i + 1 < args.len) args[i + 1] else null;
        if (std.mem.eql(u8, arg, "--from")) {
            input.from = parseFormat(value orelse "") orelse return usage(stderr, "--from needs smarts, smiles, rxn or rdf");
            i += 1;
        } else if (std.mem.eql(u8, arg, "--to")) {
            convert.to = std.meta.stringToEnum(OutFormat, value orelse "") orelse return usage(stderr, "unknown --to format");
            i += 1;
        } else if (std.mem.eql(u8, arg, "--separate-agents")) {
            convert.separate_agents = true;
        } else if (std.mem.eql(u8, arg, "--no-canonical")) {
            convert.canonical = false;
        } else if (arg.len > 1 and arg[0] == '-') {
            try stderr.print("zchem rxn: unknown option '{s}'\n", .{arg});
            return 1;
        } else {
            try positional.append(init.gpa, arg);
        }
    }
    if (positional.items.len > 0) input.path = positional.items[0];
    if (std.mem.eql(u8, command, "convert")) {
        try ctx.forEachReaction(input, &convert);
    } else {
        try stderr.print("zchem rxn: unknown command '{s}'\n", .{command});
        return 1;
    }
    return if (ctx.failures > 0) 2 else 0;
}

fn usage(stderr: *Io.Writer, message: []const u8) !u8 {
    try stderr.print("zchem rxn: {s}\n", .{message});
    return 1;
}
