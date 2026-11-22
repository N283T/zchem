const std = @import("std");
const Io = std.Io;
const zchem = @import("zchem");

const usage_text =
    \\zchem - cheminformatics toolkit
    \\
    \\Usage:
    \\  zchem canon [options] [FILE]
    \\  zchem convert [options] [FILE]
    \\
    \\Commands:
    \\  canon    Read SMILES, one per line, and write canonical SMILES.
    \\           Text after the first whitespace on a line (a name or other
    \\           columns) is copied through unchanged.
    \\  convert  Convert between SMILES and SD/Mol files.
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
    \\Options for convert:
    \\  --in FORMAT     Input format: smi or sdf (a Mol file is a one-record
    \\                  SD file). Default: from the extension of FILE, else smi
    \\  --out FORMAT    Output format: smi or sdf. Default: from the extension
    \\                  of the output file, else smi
    \\  -o, --output F  Write to F instead of standard output
    \\  --v3000         Write V3000 Molfiles even where V2000 would do
    \\  --no-isomeric, --no-canonical, --no-sanitize   As for canon
    \\
    \\SMILES lines are "SMILES NAME"; the name becomes the Molfile title and
    \\back. SD data fields are kept from SD to SD and dropped otherwise.
    \\Molecules read from SMILES have no coordinates, so their SD output has
    \\all atoms at the origin and no stereo. Records that fail are reported
    \\on standard error and left out; the exit status is 2 if any failed.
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
    // Streaming, not positional: standard output may be opened for appending
    // or share its file with standard error, and positional writes would
    // start at offset zero regardless.
    var stdout_writer: Io.File.Writer = .initStreaming(.stdout(), init.io, &stdout_buffer);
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
    if (std.mem.eql(u8, command, "convert")) return convert(init, args[2..], stdout, stderr);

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

const Format = enum {
    smiles,
    sdf,

    fn fromName(name: []const u8) ?Format {
        const smiles_names = [_][]const u8{ "smi", "smiles", "ism", "can" };
        const sdf_names = [_][]const u8{ "sdf", "sd", "mol" };
        for (smiles_names) |n| if (std.ascii.eqlIgnoreCase(name, n)) return .smiles;
        for (sdf_names) |n| if (std.ascii.eqlIgnoreCase(name, n)) return .sdf;
        return null;
    }

    fn fromPath(path: []const u8) ?Format {
        const ext = std.fs.path.extension(path);
        return if (ext.len > 1) fromName(ext[1..]) else null;
    }
};

fn reportFailure(stderr: *Io.Writer, what: []const u8, number: usize, err: anyerror, diag: zchem.Diagnostic, label: []const u8) !void {
    try stderr.print("{s} {d}: {s}", .{ what, number, @errorName(err) });
    if (diag.pos) |pos| try stderr.print(" at position {d}", .{pos + 1});
    if (diag.line) |line| try stderr.print(" at line {d}", .{line});
    if (diag.atom) |atom| try stderr.print(" at atom {d}", .{atom + 1});
    if (diag.message.len > 0) try stderr.print(": {s}", .{diag.message});
    if (label.len > 0) try stderr.print(": {s}", .{label});
    try stderr.writeByte('\n');
}

fn convert(init: std.process.Init, args: []const []const u8, stdout: *Io.Writer, stderr: *Io.Writer) !u8 {
    var parse_options: zchem.ParseOptions = .{};
    var write_options: zchem.WriteOptions = .{};
    var in_format: ?Format = null;
    var out_format: ?Format = null;
    var in_path: ?[]const u8 = null;
    var out_path: ?[]const u8 = null;
    var v3000 = false;
    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const arg = args[i];
        const is_output = std.mem.eql(u8, arg, "-o") or std.mem.eql(u8, arg, "--output");
        const is_in = std.mem.eql(u8, arg, "--in");
        const is_out = std.mem.eql(u8, arg, "--out");
        if (is_output or is_in or is_out) {
            i += 1;
            if (i >= args.len) {
                try stderr.print("zchem convert: {s} needs a value\n", .{arg});
                return 1;
            }
            const value = args[i];
            if (is_output) {
                out_path = value;
            } else {
                const format = Format.fromName(value) orelse {
                    try stderr.print("zchem convert: unknown format '{s}'\n", .{value});
                    return 1;
                };
                if (is_in) in_format = format else out_format = format;
            }
        } else if (std.mem.eql(u8, arg, "--v3000")) {
            v3000 = true;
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
            try stderr.print("zchem convert: unknown option '{s}'\n", .{arg});
            return 1;
        } else if (in_path == null) {
            in_path = arg;
        } else {
            try stderr.writeAll("zchem convert: more than one input file\n");
            return 1;
        }
    }
    const from = in_format orelse (if (in_path) |p| Format.fromPath(p) else null) orelse .smiles;
    const to = out_format orelse (if (out_path) |p| Format.fromPath(p) else null) orelse .smiles;

    var file: Io.File = .stdin();
    var close_file = false;
    if (in_path) |p| {
        if (!std.mem.eql(u8, p, "-")) {
            file = Io.Dir.cwd().openFile(init.io, p, .{}) catch |err| {
                try stderr.print("zchem convert: cannot open '{s}': {s}\n", .{ p, @errorName(err) });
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

    var out_file: Io.File = undefined;
    var out_buffer: [64 * 1024]u8 = undefined;
    var out_writer: Io.File.Writer = undefined;
    var out = stdout;
    if (out_path) |p| {
        out_file = Io.Dir.cwd().createFile(init.io, p, .{}) catch |err| {
            try stderr.print("zchem convert: cannot create '{s}': {s}\n", .{ p, @errorName(err) });
            return 1;
        };
        out_writer = .init(out_file, init.io, &out_buffer);
        out = &out_writer.interface;
    }
    defer if (out_path != null) out_file.close(init.io);

    // Per-record allocations are released together after each record.
    var record_arena = std.heap.ArenaAllocator.init(gpa);
    defer record_arena.deinit();
    const allocator = record_arena.allocator();

    var sdf_reader = zchem.SdfReader.init(gpa, reader, .{ .sanitize = parse_options.sanitize });
    defer sdf_reader.deinit();
    var sdf_writer = zchem.SdfWriter.init(allocator, out);
    sdf_writer.force_v3000 = v3000;

    var failures: usize = 0;
    var number: usize = 0;
    while (true) {
        _ = record_arena.reset(.retain_capacity);
        number += 1;
        var parsed: zchem.Mol = undefined;
        // A pointer, so that caches built while writing land in the owner.
        var mol: *zchem.Mol = &parsed;
        var name: []const u8 = "";
        var fields: []const zchem.SdfField = &.{};
        var record: ?zchem.SdfRecord = null;
        defer if (record) |*r| r.deinit();

        switch (from) {
            .smiles => {
                const raw = reader.takeDelimiter('\n') catch |err| switch (err) {
                    error.StreamTooLong => {
                        try stderr.print("zchem convert: line {d} is too long\n", .{number});
                        return 1;
                    },
                    else => return err,
                } orelse break;
                const line = std.mem.trim(u8, raw, " \t\r");
                if (line.len == 0) continue;
                const smiles_end = std.mem.indexOfAny(u8, line, " \t") orelse line.len;
                // The line buffer is reused; the name has to outlive it.
                name = try allocator.dupe(u8, std.mem.trim(u8, line[smiles_end..], " \t"));
                var diag: zchem.Diagnostic = .{};
                parse_options.diagnostic = &diag;
                parsed = zchem.parseSmiles(allocator, line[0..smiles_end], parse_options) catch |err| switch (err) {
                    error.OutOfMemory => return err,
                    else => {
                        failures += 1;
                        try reportFailure(stderr, "line", number, err, diag, line[0..smiles_end]);
                        continue;
                    },
                };
            },
            .sdf => {
                record = sdf_reader.next() catch |err| switch (err) {
                    error.OutOfMemory, error.ReadFailed => return err,
                    error.StreamTooLong => {
                        try stderr.writeAll("zchem convert: a line of the input is too long\n");
                        return 1;
                    },
                    else => {
                        failures += 1;
                        const d = sdf_reader.diagnostic;
                        try reportFailure(stderr, "record", number, err, .{ .line = d.line, .atom = d.atom, .message = d.message }, "");
                        continue;
                    },
                } orelse break;
                mol = &record.?.mol;
                name = record.?.name;
                fields = record.?.fields;
            },
        }

        switch (to) {
            .smiles => {
                const smiles = try zchem.writeSmiles(allocator, mol, write_options);
                try out.writeAll(smiles);
                if (name.len > 0) try out.print("\t{s}", .{name});
                try out.writeByte('\n');
            },
            .sdf => sdf_writer.write(mol, name, if (from == .sdf) fields else &.{}) catch |err| switch (err) {
                error.UnsupportedBondOrder => {
                    failures += 1;
                    try reportFailure(stderr, "record", number, err, .{ .message = "bond order has no Molfile equivalent" }, name);
                },
                else => return err,
            },
        }
    }
    if (out_path != null) try out.flush();
    return if (failures > 0) 2 else 0;
}
