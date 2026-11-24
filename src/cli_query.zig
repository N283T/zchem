//! Query Mol blocks on the command line: `zchem match --query-mol FILE`
//! (a Mol block with query features as the pattern) and `zchem smarts
//! --from-mol FILE` (its SMARTS).

const std = @import("std");
const Io = std.Io;
const zchem = @import("zchem");

const mq = zchem.molfile_query;

const usage =
    \\usage: zchem match --query-mol FILE.mol [options] [SMILES-FILE]
    \\
    \\Reads FILE.mol (V2000 or V3000, with MDL query features) as a query
    \\and searches the molecules of SMILES-FILE (default standard input).
    \\Prints the lines that match, or with
    \\  -c, --count        the number of matches before each line
    \\  --matches          the matches (atom indices of the target in query
    \\                     atom order, `,` within a match, `;` between)
    \\  --chirality        compare tetrahedral and cis/trans stereo
    \\  --no-uniquify      report every mapping, not each atom set once
    \\  --max-matches N    stop after N matches (default 1000)
    \\  --threads N        process lines on N threads (0: one per CPU;
    \\                     default 1); the output is the same for any N
    \\  --write-mol        print the query as a V2000 Mol block and stop
    \\  --write-v3000      the same as V3000
    \\  --write-smarts     print the query as SMARTS and stop
    \\
;

fn readQuery(init: std.process.Init, path: []const u8, stderr: *Io.Writer) !?mq.QueryMol {
    const text = Io.Dir.cwd().readFileAlloc(init.io, path, init.arena.allocator(), .unlimited) catch |err| {
        try stderr.print("zchem: cannot read '{s}': {s}\n", .{ path, @errorName(err) });
        return null;
    };
    var diag: mq.Diagnostic = .{};
    return mq.parseQueryMol(init.gpa, text, .{ .diagnostic = &diag }) catch |err| switch (err) {
        error.OutOfMemory => return err,
        else => {
            try stderr.print("zchem: {s}: {s}", .{ path, @errorName(err) });
            if (diag.line != 0) try stderr.print(" at line {d}", .{diag.line});
            if (diag.message.len > 0) try stderr.print(": {s}", .{diag.message});
            try stderr.writeByte('\n');
            return null;
        },
    };
}

/// `zchem smarts --from-mol FILE`: the SMARTS of a query Mol block.
pub fn smartsFromMol(init: std.process.Init, path: []const u8, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    var qm = try readQuery(init, path, stderr) orelse return 1;
    defer qm.deinit();
    const text = try zchem.writeSmarts(init.gpa, &qm.query);
    defer init.gpa.free(text);
    try stdout.print("{s}\n", .{text});
    return 0;
}

/// `zchem match --query-mol FILE ...`; `args` are the arguments after
/// `match`.
pub fn match(init: std.process.Init, args: []const []const u8, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    const gpa = init.gpa;
    var options: zchem.substructure.Options = .{};
    var query_path: ?[]const u8 = null;
    var input: ?[]const u8 = null;
    var count = false;
    var show_matches = false;
    const Write = enum { none, v2000, v3000, smarts };
    var write: Write = .none;
    var threads: usize = 1;
    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const arg = args[i];
        if (std.mem.eql(u8, arg, "--query-mol")) {
            i += 1;
            if (i >= args.len) {
                try stderr.writeAll("zchem match: --query-mol needs a path\n");
                return 1;
            }
            query_path = args[i];
        } else if (std.mem.eql(u8, arg, "-c") or std.mem.eql(u8, arg, "--count")) {
            count = true;
        } else if (std.mem.eql(u8, arg, "--matches")) {
            show_matches = true;
        } else if (std.mem.eql(u8, arg, "--chirality")) {
            options.use_chirality = true;
        } else if (std.mem.eql(u8, arg, "--no-uniquify")) {
            options.uniquify = false;
        } else if (std.mem.eql(u8, arg, "--max-matches")) {
            i += 1;
            options.max_matches = std.fmt.parseInt(usize, if (i < args.len) args[i] else "", 10) catch {
                try stderr.writeAll("zchem match: --max-matches needs a number\n");
                return 1;
            };
        } else if (std.mem.eql(u8, arg, "--threads")) {
            i += 1;
            threads = std.fmt.parseInt(usize, if (i < args.len) args[i] else "", 10) catch {
                try stderr.writeAll("zchem match: --threads needs a number of threads\n");
                return 1;
            };
        } else if (std.mem.eql(u8, arg, "--write-mol")) {
            write = .v2000;
        } else if (std.mem.eql(u8, arg, "--write-v3000")) {
            write = .v3000;
        } else if (std.mem.eql(u8, arg, "--write-smarts")) {
            write = .smarts;
        } else if (std.mem.eql(u8, arg, "-h") or std.mem.eql(u8, arg, "--help")) {
            try stdout.writeAll(usage);
            return 0;
        } else if (arg.len > 1 and arg[0] == '-') {
            try stderr.print("zchem match: unknown option '{s}' with --query-mol (see zchem match --query-mol FILE --help)\n", .{arg});
            return 1;
        } else if (input == null) {
            input = arg;
        } else {
            try stderr.writeAll("zchem match: too many arguments\n");
            return 1;
        }
    }
    var qm = try readQuery(init, query_path.?, stderr) orelse return 1;
    defer qm.deinit();
    switch (write) {
        .none => {},
        .smarts => {
            const text = try zchem.writeSmarts(gpa, &qm.query);
            defer gpa.free(text);
            try stdout.print("{s}\n", .{text});
            return 0;
        },
        .v2000, .v3000 => {
            const text = try mq.write(gpa, &qm.query, .{ .v3000 = write == .v3000, .labels = qm.labels });
            defer gpa.free(text);
            try stdout.writeAll(text);
            return 0;
        },
    }

    const handler: QueryMatch = .{ .query = &qm.query, .options = options, .count = count, .show_matches = show_matches };
    const code = try @import("cli_lines.zig").forEachLine(init, stdout, stderr, .{ .name = "match", .path = input, .split = .blank, .threads = threads }, &handler);
    // A line that cannot be read makes the exit status 1 here.
    return if (code == 2) 1 else code;
}

const QueryMatch = struct {
    pub const thread_safe = true;

    query: *const zchem.Query,
    options: zchem.substructure.Options,
    count: bool,
    show_matches: bool,

    pub fn line(self: *const QueryMatch, allocator: std.mem.Allocator, line_no: usize, smiles: []const u8, rest: []const u8, out: *Io.Writer, log: *Io.Writer) !bool {
        // The SMILES and the rest are adjacent parts of the line.
        const text = smiles.ptr[0 .. smiles.len + rest.len];
        var m = zchem.parseSmiles(allocator, smiles, .{}) catch |err| switch (err) {
            error.OutOfMemory => return err,
            else => {
                try log.print("line {d}: {s}: {s}\n", .{ line_no, @errorName(err), smiles });
                if (self.count or self.show_matches) try out.print("\t{s}\n", .{text});
                return false;
            },
        };
        var target = try zchem.substructure.Target.init(allocator, &m);
        var found = try target.allMatches(allocator, self.query, self.options);
        defer found.deinit();
        if (self.show_matches) {
            for (0..found.len()) |k| {
                if (k > 0) try out.writeByte(';');
                for (found.get(k), 0..) |a, j| {
                    if (j > 0) try out.writeByte(',');
                    try out.print("{d}", .{a});
                }
            }
            try out.print("\t{s}\n", .{text});
        } else if (self.count) {
            try out.print("{d}\t{s}\n", .{ found.len(), text });
        } else if (found.len() > 0) {
            try out.print("{s}\n", .{text});
        }
        return true;
    }
};
