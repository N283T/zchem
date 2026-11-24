//! Query Mol blocks on the command line: `zchem match --query-mol FILE`
//! (a Mol block with query features as the pattern) and `zchem smarts
//! --from-mol FILE` (its SMARTS); `zchem match --generic` (generic groups,
//! from a Mol block or a pattern with CXSMILES atom labels).

const std = @import("std");
const Io = std.Io;
const zchem = @import("zchem");

const mq = zchem.molfile_query;
const gg = zchem.generic_groups;

const usage =
    \\usage: zchem match --query-mol FILE.mol [options] [SMILES-FILE]
    \\       zchem match --generic [--smiles] PATTERN [options] [SMILES-FILE]
    \\
    \\Reads FILE.mol (V2000 or V3000, with MDL query features) as a query
    \\and searches the molecules of SMILES-FILE (default standard input).
    \\With --generic, an atom labelled with a generic group (RDKit's names:
    \\ARY, ALK, CYC, ... as an atom symbol or a SUP S-group) only matches
    \\where a group of that kind is attached. Without --query-mol the
    \\pattern is SMARTS (with --smiles, SMILES) whose CXSMILES block labels
    \\the atoms, as in '*C=O |$ARY_p;;$|'.
    \\Prints the lines that match, or with
    \\  -c, --count        the number of matches before each line
    \\  --matches          the matches (atom indices of the target in query
    \\                     atom order, `,` within a match, `;` between)
    \\  --generic          check generic groups (RDKit's useGenericMatchers)
    \\  --smiles           with --generic and a pattern: read it as SMILES
    \\  --keep-hs          keep the explicit hydrogens of the molecules
    \\                     (`[H]`), as RDKit's removeHs=False
    \\  --chirality        compare tetrahedral and cis/trans stereo
    \\  --no-uniquify      report every mapping, not each atom set once
    \\  --max-matches N    stop after N matches (default 1000)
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

/// A SMARTS (or SMILES) pattern with an optional CXSMILES block whose atom
/// labels name generic groups. The labels are kept in their short form.
fn readPattern(init: std.process.Init, text: []const u8, as_smiles: bool, stderr: *Io.Writer) !?mq.QueryMol {
    const gpa = init.gpa;
    const arena = init.arena.allocator();
    const parts = zchem.cxsmiles.split(text);
    var query: zchem.Query = undefined;
    var groups: []?gg.Group = undefined;
    if (as_smiles) {
        var diag: zchem.Diagnostic = .{};
        var m = zchem.parseSmiles(gpa, text, .{ .strict_cx = false, .diagnostic = &diag }) catch |err| switch (err) {
            error.OutOfMemory => return err,
            else => {
                try stderr.print("zchem match: pattern: {s}", .{@errorName(err)});
                if (diag.message.len > 0) try stderr.print(": {s}", .{diag.message});
                try stderr.print(": {s}\n", .{text});
                return null;
            },
        };
        defer m.deinit();
        query = try zchem.queryFromMol(gpa, &m);
        groups = try gg.fromMolLabels(arena, &m);
    } else {
        if (parts.rest.len != 0) {
            try stderr.print("zchem match: text after the pattern: {s}\n", .{text});
            return null;
        }
        var diag: zchem.Diagnostic = .{};
        query = zchem.parseSmarts(gpa, parts.smiles, .{ .diagnostic = &diag }) catch |err| switch (err) {
            error.OutOfMemory => return err,
            else => {
                try stderr.print("zchem match: pattern: {s}", .{@errorName(err)});
                if (diag.message.len > 0) try stderr.print(": {s}", .{diag.message});
                try stderr.print(": {s}\n", .{text});
                return null;
            },
        };
        groups = try gg.fromCxBlock(arena, parts.block orelse "", query.numAtoms());
    }
    errdefer query.deinit();
    const labels = try query.arena.allocator().alloc(?[]const u8, query.numAtoms());
    for (labels, 0..) |*l, i| l.* = if (i < groups.len) if (groups[i]) |g| g.abbreviation() else null else null;
    return .{ .query = query, .labels = labels };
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
    var pattern: ?[]const u8 = null;
    var input: ?[]const u8 = null;
    var count = false;
    var show_matches = false;
    var generic = false;
    var as_smiles = false;
    var keep_hs = false;
    const Write = enum { none, v2000, v3000, smarts };
    var write: Write = .none;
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
        } else if (std.mem.eql(u8, arg, "--generic")) {
            generic = true;
        } else if (std.mem.eql(u8, arg, "--smiles")) {
            as_smiles = true;
        } else if (std.mem.eql(u8, arg, "--keep-hs")) {
            keep_hs = true;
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
            try stderr.print("zchem match: unknown option '{s}' with {s}\n", .{ arg, if (query_path != null) "--query-mol" else "--generic" });
            return 1;
        } else if (query_path == null and pattern == null) {
            pattern = arg;
        } else if (input == null) {
            input = arg;
        } else {
            try stderr.writeAll("zchem match: too many arguments\n");
            return 1;
        }
    }
    // Without --query-mol the first argument is the pattern.
    if (query_path != null and pattern != null) {
        input = pattern;
        pattern = null;
    }
    if (query_path != null and as_smiles) {
        try stderr.writeAll("zchem match: --smiles and --query-mol cannot be combined\n");
        return 1;
    }
    var qm = (if (query_path) |p| try readQuery(init, p, stderr) else try readPattern(init, pattern orelse {
        try stderr.writeAll("zchem match: missing pattern\n");
        return 1;
    }, as_smiles, stderr)) orelse return 1;
    defer qm.deinit();
    var groups: []?gg.Group = &.{};
    if (generic) {
        groups = try gg.fromLabels(init.arena.allocator(), qm.labels);
        try gg.prepareQuery(&qm.query, groups);
    }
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

    var file: Io.File = .stdin();
    var close_file = false;
    if (input) |p| {
        if (!std.mem.eql(u8, p, "-")) {
            file = Io.Dir.cwd().openFile(init.io, p, .{}) catch |err| {
                try stderr.print("zchem match: cannot open '{s}': {s}\n", .{ p, @errorName(err) });
                return 1;
            };
            close_file = true;
        }
    }
    defer if (close_file) file.close(init.io);
    const read_buffer = try gpa.alloc(u8, 4 * 1024 * 1024);
    defer gpa.free(read_buffer);
    var file_reader = file.readerStreaming(init.io, read_buffer);
    const reader = &file_reader.interface;
    var line_arena = std.heap.ArenaAllocator.init(gpa);
    defer line_arena.deinit();
    var failures: usize = 0;
    var line_no: usize = 0;
    while (true) {
        const raw = reader.takeDelimiter('\n') catch |err| switch (err) {
            error.StreamTooLong => {
                try stderr.print("zchem match: line {d} is too long\n", .{line_no + 1});
                return 1;
            },
            else => return err,
        } orelse break;
        line_no += 1;
        _ = line_arena.reset(.retain_capacity);
        const allocator = line_arena.allocator();
        const line = std.mem.trimEnd(u8, raw, "\r");
        const end = std.mem.indexOfAny(u8, line, " \t") orelse line.len;
        var m = zchem.parseSmiles(allocator, line[0..end], .{ .remove_hs = !keep_hs }) catch |err| switch (err) {
            error.OutOfMemory => return err,
            else => {
                failures += 1;
                try stderr.print("line {d}: {s}: {s}\n", .{ line_no, @errorName(err), line[0..end] });
                if (count or show_matches) try stdout.print("\t{s}\n", .{line});
                continue;
            },
        };
        var target = try zchem.substructure.Target.init(allocator, &m);
        var found = if (generic)
            try gg.allMatches(allocator, &target, &m, &qm.query, groups, options)
        else
            try target.allMatches(allocator, &qm.query, options);
        if (show_matches) {
            for (0..found.len()) |k| {
                if (k > 0) try stdout.writeByte(';');
                for (found.get(k), 0..) |a, j| {
                    if (j > 0) try stdout.writeByte(',');
                    try stdout.print("{d}", .{a});
                }
            }
            try stdout.print("\t{s}\n", .{line});
        } else if (count) {
            try stdout.print("{d}\t{s}\n", .{ found.len(), line });
        } else if (found.len() > 0) {
            try stdout.print("{s}\n", .{line});
        }
        found.deinit();
    }
    return if (failures > 0) 1 else 0;
}
