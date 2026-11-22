const std = @import("std");
const Io = std.Io;
const zchem = @import("zchem");

const usage_text =
    \\zchem - cheminformatics toolkit
    \\
    \\Usage:
    \\  zchem canon [options] [FILE]
    \\  zchem match [options] SMARTS [FILE]
    \\  zchem match [options] -f PATTERNS [FILE]
    \\
    \\Commands:
    \\  canon    Read SMILES, one per line, and write canonical SMILES.
    \\           Text after the first whitespace on a line (a name or other
    \\           columns) is copied through unchanged.
    \\  match    Read SMILES, one per line, and print the lines whose
    \\           molecule contains the SMARTS pattern.
    \\
    \\Options for canon:
    \\  --no-isomeric   Leave out isotopes and stereochemistry
    \\  --no-canonical  Keep the input atom order
    \\  --no-sanitize   Skip valence, aromaticity and stereo perception
    \\  --shuffle SEED  Write atoms in a pseudo-random order (for testing)
    \\  -h, --help      Show this help
    \\
    \\Options for match:
    \\  -c, --count         Print every line, preceded by its number of matches
    \\                      and a tab, instead of selecting lines
    \\  -v, --invert-match  Print the lines that do not match
    \\  -f, --file PATTERNS Read patterns from a file, one per line (text after
    \\                      whitespace, blank lines and lines starting with
    \\                      '#' are ignored). A line is selected if any pattern
    \\                      matches; --count prints one column per pattern
    \\  --smiles            Patterns are SMILES, used as queries the way RDKit
    \\                      uses a molecule (element, charge and bond order)
    \\  --chirality         Stereo written in the pattern must match
    \\  --no-uniquify       Count every mapping, not every set of atoms
    \\  --max-matches N     Stop counting at N matches (default 1000)
    \\  --timing            Report the time spent matching on standard error
    \\  -h, --help          Show this help
    \\
    \\FILE defaults to standard input ("-"). Lines that fail to parse are
    \\reported on standard error and written as an empty SMILES (canon) or
    \\skipped (match; with --count the count is left empty). The exit status
    \\is 2 if any line or pattern failed.
    \\
;

pub fn main(init: std.process.Init) void {
    const code = run(init) catch |err| {
        std.debug.print("zchem: {s}\n", .{@errorName(err)});
        std.process.exit(1);
    };
    std.process.exit(code);
}

fn run(init: std.process.Init) !u8 {
    const arena = init.arena.allocator();
    const args = try init.minimal.args.toSlice(arena);

    var stdout_buffer: [64 * 1024]u8 = undefined;
    var stdout_writer: Io.File.Writer = .init(.stdout(), init.io, &stdout_buffer);
    const stdout = &stdout_writer.interface;
    defer stdout.flush() catch {};
    var stderr_buffer: [4096]u8 = undefined;
    var stderr_writer: Io.File.Writer = .initStreaming(.stderr(), init.io, &stderr_buffer);
    const stderr = &stderr_writer.interface;
    defer stderr.flush() catch {};

    if (args.len < 2) {
        try stderr.writeAll(usage_text);
        return 1;
    }
    const command = args[1];
    if (std.mem.eql(u8, command, "-h") or std.mem.eql(u8, command, "--help") or std.mem.eql(u8, command, "help")) {
        try stdout.writeAll(usage_text);
        return 0;
    }
    if (std.mem.eql(u8, command, "canon")) return canon(init, args[2..], stdout, stderr);
    if (std.mem.eql(u8, command, "match")) return match(init, args[2..], stdout, stderr);

    try stderr.print("zchem: unknown command '{s}'\n\n", .{command});
    try stderr.writeAll(usage_text);
    return 1;
}

fn canon(init: std.process.Init, args: []const []const u8, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    var parse_options: zchem.ParseOptions = .{};
    var write_options: zchem.WriteOptions = .{};
    var path: ?[]const u8 = null;
    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const arg = args[i];
        if (std.mem.eql(u8, arg, "--shuffle")) {
            i += 1;
            if (i >= args.len) {
                try stderr.writeAll("zchem canon: --shuffle needs a seed\n");
                return 1;
            }
            write_options.shuffle_seed = std.fmt.parseInt(u64, args[i], 10) catch {
                try stderr.print("zchem canon: invalid seed '{s}'\n", .{args[i]});
                return 1;
            };
        } else if (std.mem.eql(u8, arg, "--no-isomeric")) {
            write_options.isomeric = false;
        } else if (std.mem.eql(u8, arg, "--no-canonical")) {
            write_options.canonical = false;
        } else if (std.mem.eql(u8, arg, "--no-sanitize")) {
            parse_options.sanitize = false;
        } else if (std.mem.eql(u8, arg, "-h") or std.mem.eql(u8, arg, "--help")) {
            try stdout.writeAll(usage_text);
            return 0;
        } else if (arg.len > 1 and arg[0] == '-') {
            try stderr.print("zchem canon: unknown option '{s}'\n", .{arg});
            return 1;
        } else if (path == null) {
            path = arg;
        } else {
            try stderr.writeAll("zchem canon: more than one input file\n");
            return 1;
        }
    }

    var file: Io.File = .stdin();
    var close_file = false;
    if (path) |p| {
        if (!std.mem.eql(u8, p, "-")) {
            file = Io.Dir.cwd().openFile(init.io, p, .{}) catch |err| {
                try stderr.print("zchem canon: cannot open '{s}': {s}\n", .{ p, @errorName(err) });
                return 1;
            };
            close_file = true;
        }
    }
    defer if (close_file) file.close(init.io);

    const gpa = init.gpa;
    const read_buffer = try gpa.alloc(u8, 4 * 1024 * 1024);
    defer gpa.free(read_buffer);
    var file_reader = file.readerStreaming(init.io, read_buffer);
    const reader = &file_reader.interface;

    // Per-line allocations are released together after each line.
    var line_arena = std.heap.ArenaAllocator.init(gpa);
    defer line_arena.deinit();

    var failures: usize = 0;
    var line_no: usize = 0;
    while (true) {
        const raw = reader.takeDelimiter('\n') catch |err| switch (err) {
            error.StreamTooLong => {
                try stderr.print("zchem canon: line {d} is too long\n", .{line_no + 1});
                return 1;
            },
            else => return err,
        } orelse break;
        line_no += 1;
        const line = std.mem.trimEnd(u8, raw, "\r");
        const smiles_end = std.mem.indexOfAny(u8, line, " \t") orelse line.len;
        const smiles = line[0..smiles_end];
        const rest = line[smiles_end..];

        _ = line_arena.reset(.retain_capacity);
        const allocator = line_arena.allocator();
        var diag: zchem.Diagnostic = .{};
        parse_options.diagnostic = &diag;
        if (zchem.parseSmiles(allocator, smiles, parse_options)) |parsed| {
            var m = parsed;
            var line_options = write_options;
            // A different order for every line.
            if (line_options.shuffle_seed) |seed| line_options.shuffle_seed = seed +% line_no *% 0x9E3779B97F4A7C15;
            const out = try zchem.writeSmiles(allocator, &m, line_options);
            try stdout.writeAll(out);
        } else |err| switch (err) {
            error.OutOfMemory => return err,
            else => {
                failures += 1;
                try stderr.print("line {d}: {s}", .{ line_no, @errorName(err) });
                if (diag.pos) |pos| try stderr.print(" at position {d}", .{pos + 1});
                if (diag.atom) |atom| try stderr.print(" at atom {d}", .{atom + 1});
                if (diag.message.len > 0) try stderr.print(": {s}", .{diag.message});
                try stderr.print(": {s}\n", .{smiles});
            },
        }
        try stdout.writeAll(rest);
        try stdout.writeByte('\n');
    }
    return if (failures > 0) 2 else 0;
}

const MatchPattern = struct {
    text: []const u8,
    /// Null when the pattern failed to parse.
    query: ?zchem.Query,
};

fn parsePattern(gpa: std.mem.Allocator, text: []const u8, as_smiles: bool, diag: *zchem.Diagnostic) !zchem.Query {
    if (!as_smiles) return zchem.parseSmarts(gpa, text, .{ .diagnostic = diag });
    var m = try zchem.parseSmiles(gpa, text, .{ .diagnostic = diag });
    defer m.deinit();
    return zchem.queryFromMol(gpa, &m);
}

fn match(init: std.process.Init, args: []const []const u8, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    const arena = init.arena.allocator();
    var options: zchem.MatchOptions = .{};
    var count = false;
    var invert = false;
    var as_smiles = false;
    var timing = false;
    var pattern_file: ?[]const u8 = null;
    var positional: [2]?[]const u8 = .{ null, null };
    var n_positional: usize = 0;
    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const arg = args[i];
        if (std.mem.eql(u8, arg, "-c") or std.mem.eql(u8, arg, "--count")) {
            count = true;
        } else if (std.mem.eql(u8, arg, "-v") or std.mem.eql(u8, arg, "--invert-match")) {
            invert = true;
        } else if (std.mem.eql(u8, arg, "-f") or std.mem.eql(u8, arg, "--file")) {
            i += 1;
            if (i >= args.len) {
                try stderr.writeAll("zchem match: --file needs a path\n");
                return 1;
            }
            pattern_file = args[i];
        } else if (std.mem.eql(u8, arg, "--smiles")) {
            as_smiles = true;
        } else if (std.mem.eql(u8, arg, "--chirality")) {
            options.use_chirality = true;
        } else if (std.mem.eql(u8, arg, "--no-uniquify")) {
            options.uniquify = false;
        } else if (std.mem.eql(u8, arg, "--max-matches")) {
            i += 1;
            if (i >= args.len) {
                try stderr.writeAll("zchem match: --max-matches needs a number\n");
                return 1;
            }
            options.max_matches = std.fmt.parseInt(usize, args[i], 10) catch {
                try stderr.print("zchem match: invalid number '{s}'\n", .{args[i]});
                return 1;
            };
        } else if (std.mem.eql(u8, arg, "--timing")) {
            timing = true;
        } else if (std.mem.eql(u8, arg, "-h") or std.mem.eql(u8, arg, "--help")) {
            try stdout.writeAll(usage_text);
            return 0;
        } else if (arg.len > 1 and arg[0] == '-') {
            try stderr.print("zchem match: unknown option '{s}'\n", .{arg});
            return 1;
        } else if (n_positional < positional.len) {
            positional[n_positional] = arg;
            n_positional += 1;
        } else {
            try stderr.writeAll("zchem match: too many arguments\n");
            return 1;
        }
    }
    if (count and invert) {
        try stderr.writeAll("zchem match: --count and --invert-match cannot be combined\n");
        return 1;
    }

    const gpa = init.gpa;
    var failures: usize = 0;
    var patterns: std.ArrayList(MatchPattern) = .empty;
    defer {
        for (patterns.items) |*p| if (p.query) |*q| q.deinit();
        patterns.deinit(gpa);
    }
    var path: ?[]const u8 = null;
    if (pattern_file) |pf| {
        if (n_positional > 1) {
            try stderr.writeAll("zchem match: more than one input file\n");
            return 1;
        }
        path = positional[0];
        const text = Io.Dir.cwd().readFileAlloc(init.io, pf, arena, .unlimited) catch |err| {
            try stderr.print("zchem match: cannot read '{s}': {s}\n", .{ pf, @errorName(err) });
            return 1;
        };
        var lines = std.mem.splitScalar(u8, text, '\n');
        while (lines.next()) |raw| {
            const line = std.mem.trim(u8, raw, " \t\r");
            if (line.len == 0 or line[0] == '#') continue;
            const end = std.mem.indexOfAny(u8, line, " \t") orelse line.len;
            try patterns.append(gpa, .{ .text = line[0..end], .query = null });
        }
    } else {
        const text = positional[0] orelse {
            try stderr.writeAll("zchem match: missing pattern\n");
            return 1;
        };
        path = positional[1];
        try patterns.append(gpa, .{ .text = text, .query = null });
    }
    for (patterns.items, 0..) |*p, pi| {
        var diag: zchem.Diagnostic = .{};
        p.query = parsePattern(gpa, p.text, as_smiles, &diag) catch |err| switch (err) {
            error.OutOfMemory => return err,
            else => blk: {
                failures += 1;
                try stderr.print("pattern {d}: {s}", .{ pi + 1, @errorName(err) });
                if (diag.pos) |pos| try stderr.print(" at position {d}", .{pos + 1});
                if (diag.message.len > 0) try stderr.print(": {s}", .{diag.message});
                try stderr.print(": {s}\n", .{p.text});
                break :blk null;
            },
        };
    }
    // A single pattern that does not parse leaves nothing to search for.
    if (pattern_file == null and failures > 0) return 1;

    var file: Io.File = .stdin();
    var close_file = false;
    if (path) |p| {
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

    var match_time: Io.Duration = .{ .nanoseconds = 0 };
    var n_pairs: usize = 0;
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
        const line = std.mem.trimEnd(u8, raw, "\r");
        const smiles_end = std.mem.indexOfAny(u8, line, " \t") orelse line.len;
        const smiles = line[0..smiles_end];

        _ = line_arena.reset(.retain_capacity);
        const allocator = line_arena.allocator();
        var diag: zchem.Diagnostic = .{};
        var m = zchem.parseSmiles(allocator, smiles, .{ .diagnostic = &diag }) catch |err| switch (err) {
            error.OutOfMemory => return err,
            else => {
                failures += 1;
                try stderr.print("line {d}: {s}", .{ line_no, @errorName(err) });
                if (diag.pos) |pos| try stderr.print(" at position {d}", .{pos + 1});
                if (diag.atom) |atom| try stderr.print(" at atom {d}", .{atom + 1});
                if (diag.message.len > 0) try stderr.print(": {s}", .{diag.message});
                try stderr.print(": {s}\n", .{smiles});
                if (count) {
                    for (patterns.items) |_| try stdout.writeByte('\t');
                    try stdout.writeAll(line);
                    try stdout.writeByte('\n');
                }
                continue;
            },
        };

        const start: Io.Timestamp = if (timing) .now(init.io, .awake) else .zero;
        var target = try zchem.substructure.Target.init(allocator, &m);
        var any = false;
        for (patterns.items) |*p| {
            const q = if (p.query) |*q| q else {
                if (count) try stdout.writeByte('\t');
                continue;
            };
            if (count) {
                try stdout.print("{d}\t", .{try target.countMatches(q, options)});
            } else if (!any) {
                any = try target.hasMatch(q, options);
            } else continue;
            n_pairs += 1;
        }
        if (timing) match_time.nanoseconds += start.untilNow(init.io, .awake).nanoseconds;
        if (count or any != invert) {
            try stdout.writeAll(line);
            try stdout.writeByte('\n');
        }
    }
    if (timing) {
        const seconds = @as(f64, @floatFromInt(match_time.nanoseconds)) / 1e9;
        const rate = if (seconds > 0) @as(f64, @floatFromInt(n_pairs)) / seconds else 0;
        try stderr.print("matched {d} pattern-molecule pairs in {d:.3} s ({d:.0} pairs/s)\n", .{ n_pairs, seconds, rate });
    }
    return if (failures > 0) 2 else 0;
}
