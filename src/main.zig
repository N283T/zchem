const std = @import("std");
const Io = std.Io;
const zchem = @import("zchem");

const usage_text =
    \\zchem - cheminformatics toolkit
    \\
    \\Usage:
    \\  zchem canon [options] [FILE]
    \\
    \\Commands:
    \\  canon    Read SMILES, one per line, and write canonical SMILES.
    \\           Text after the first whitespace on a line (a name or other
    \\           columns) is copied through unchanged.
    \\
    \\Options for canon:
    \\  --no-isomeric   Leave out isotopes and stereochemistry
    \\  --no-canonical  Keep the input atom order
    \\  --no-sanitize   Skip valence, aromaticity and stereo perception
    \\  --shuffle SEED  Write atoms in a pseudo-random order (for testing)
    \\  -h, --help      Show this help
    \\
    \\FILE defaults to standard input ("-"). Lines that fail to parse are
    \\reported on standard error and written as an empty SMILES; the exit
    \\status is 2 if any line failed.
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
