//! SD files: a sequence of Molfiles, each followed by named data fields and
//! terminated by a `$$$$` line.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const molfile = @import("molfile.zig");

const Mol = mol_mod.Mol;

/// A data field: `> <name>` followed by the value, which may span lines.
pub const Field = struct {
    name: []const u8,
    value: []const u8,
};

/// One molecule of an SD file. Owns the molecule and all strings.
pub const Record = struct {
    mol: Mol,
    /// First line of the Molfile.
    name: []const u8,
    fields: []const Field,
    /// Position variation, link nodes and repeat units of the Molfile, for
    /// the atoms and bonds of `mol` (`molfile.Features`).
    features: molfile.Features = .{},
    arena: std.heap.ArenaAllocator,

    pub fn deinit(self: *Record) void {
        self.mol.deinit();
        self.features.deinit(self.arena.child_allocator);
        self.arena.deinit();
        self.* = undefined;
    }

    /// Value of the first field called `name`.
    pub fn get(self: *const Record, name: []const u8) ?[]const u8 {
        for (self.fields) |f| {
            if (std.mem.eql(u8, f.name, name)) return f.value;
        }
        return null;
    }
};

fn isBlank(line: []const u8) bool {
    return std.mem.trim(u8, line, " \t\r").len == 0;
}

/// Parses the data fields that follow a Molfile. Strings are copied into
/// `arena`.
fn parseFields(arena: Allocator, text: []const u8) Allocator.Error![]const Field {
    var fields: std.ArrayList(Field) = .empty;
    var value: std.ArrayList(u8) = .empty;
    var name: ?[]const u8 = null;
    var lines = std.mem.splitScalar(u8, text, '\n');
    while (lines.next()) |raw| {
        const line = std.mem.trimEnd(u8, raw, "\r");
        // A header inside a value means the blank line that should end the
        // previous field is missing.
        const is_header = line.len > 0 and line[0] == '>' and (name == null or std.mem.indexOfScalar(u8, line, '<') != null);
        if (is_header or (name != null and isBlank(line))) {
            if (name) |n| {
                try fields.append(arena, .{ .name = n, .value = try arena.dupe(u8, value.items) });
                value.clearRetainingCapacity();
                name = null;
            }
        }
        if (is_header) {
            // `> <NAME>`, possibly with a field number or registry number
            // around it; without angle brackets, whatever follows the `>`.
            const open = std.mem.indexOfScalar(u8, line, '<');
            const close = std.mem.lastIndexOfScalar(u8, line, '>').?;
            const label = if (open != null and close > open.?)
                line[open.? + 1 .. close]
            else
                std.mem.trim(u8, line[1..], " \t");
            name = try arena.dupe(u8, label);
        } else if (name != null) {
            if (value.items.len > 0) try value.append(arena, '\n');
            try value.appendSlice(arena, line);
        }
    }
    if (name) |n| try fields.append(arena, .{ .name = n, .value = try arena.dupe(u8, value.items) });
    return fields.toOwnedSlice(arena);
}

pub const ReadOptions = struct {
    /// See `molfile.ParseOptions`.
    sanitize: bool = true,
    remove_hs: bool = true,
    lenient: bool = false,
};

/// Reads an SD file record by record.
///
/// ```zig
/// var reader = sdf.Reader.init(allocator, &file_reader.interface, .{});
/// defer reader.deinit();
/// while (true) {
///     var record = reader.next() catch |err| switch (err) {
///         error.ReadFailed, error.StreamTooLong, error.OutOfMemory => return err,
///         else => continue, // bad record; `reader.diagnostic` says why
///     } orelse break;
///     defer record.deinit();
/// }
/// ```
///
/// A record that cannot be parsed is consumed up to its `$$$$` line before
/// the error is returned, so the next call continues with the following
/// record. The reader's buffer must hold the longest line of the file.
pub const Reader = struct {
    allocator: Allocator,
    input: *std.Io.Reader,
    options: ReadOptions,
    /// Text of the record being read.
    buffer: std.ArrayList(u8) = .empty,
    /// Number of the record returned or failed last, starting at 1.
    record_no: usize = 0,
    /// Line of the file on which that record starts, starting at 1.
    record_line: usize = 0,
    /// Detail for the last failed record. `line` counts from the start of
    /// the file.
    diagnostic: molfile.Diagnostic = .{},
    lines_read: usize = 0,
    at_end: bool = false,

    pub const Error = molfile.Error || error{
        /// The underlying reader failed.
        ReadFailed,
        /// A line does not fit into the underlying reader's buffer.
        StreamTooLong,
    };

    pub fn init(allocator: Allocator, input: *std.Io.Reader, options: ReadOptions) Reader {
        return .{ .allocator = allocator, .input = input, .options = options };
    }

    pub fn deinit(self: *Reader) void {
        self.buffer.deinit(self.allocator);
        self.* = undefined;
    }

    /// Fills `buffer` with the next record, without its `$$$$` line.
    /// Returns false at the end of the input.
    fn readRecord(self: *Reader) Error!bool {
        self.buffer.clearRetainingCapacity();
        if (self.at_end) return false;
        self.record_line = self.lines_read + 1;
        var blank = true;
        while (true) {
            const line = try self.input.takeDelimiter('\n') orelse {
                self.at_end = true;
                // Blank lines after the last `$$$$` are not a record.
                return !blank;
            };
            self.lines_read += 1;
            if (std.mem.startsWith(u8, line, "$$$$")) return true;
            blank = blank and isBlank(line);
            try self.buffer.appendSlice(self.allocator, line);
            try self.buffer.append(self.allocator, '\n');
        }
    }

    /// The next record, or null at the end of the file.
    pub fn next(self: *Reader) Error!?Record {
        if (!try self.readRecord()) return null;
        self.record_no += 1;
        self.diagnostic = .{};
        const text = self.buffer.items;

        var raw = molfile.parseRaw(self.allocator, text, &self.diagnostic) catch |err| {
            if (self.diagnostic.line) |*line| line.* += self.record_line - 1;
            return err;
        };
        defer self.allocator.free(raw.wedges);
        errdefer raw.mol.deinit();
        errdefer raw.features.deinit(self.allocator);
        try molfile.perceiveWithFeatures(self.allocator, &raw, .{
            .sanitize = self.options.sanitize,
            .remove_hs = self.options.remove_hs,
            .lenient = self.options.lenient,
            .diagnostic = &self.diagnostic,
        });

        var arena = std.heap.ArenaAllocator.init(self.allocator);
        errdefer arena.deinit();
        const name = try arena.allocator().dupe(u8, raw.name);
        const fields = try parseFields(arena.allocator(), text[raw.end..]);
        return .{ .mol = raw.mol, .name = name, .fields = fields, .features = raw.features, .arena = arena };
    }
};

/// Writes molecules as SD file records.
pub const Writer = struct {
    allocator: Allocator,
    output: *std.Io.Writer,
    force_v3000: bool = false,
    /// Draw molecules that have no coordinates; see `molfile.WriteOptions`.
    generate_coords: bool = true,
    /// Stereo the most recent record does not show.
    diagnostic: molfile.WriteDiagnostic = .{},

    pub const Error = molfile.WriteError || std.Io.Writer.Error;

    pub fn init(allocator: Allocator, output: *std.Io.Writer) Writer {
        return .{ .allocator = allocator, .output = output };
    }

    /// Writes one record. Empty lines inside a field value are dropped,
    /// because an empty line ends the value.
    pub fn write(self: *Writer, mol: *Mol, name: []const u8, fields: []const Field) Error!void {
        const text = try molfile.write(self.allocator, mol, .{
            .name = name,
            .force_v3000 = self.force_v3000,
            .generate_coords = self.generate_coords,
            .diagnostic = &self.diagnostic,
        });
        defer self.allocator.free(text);
        try self.output.writeAll(text);
        for (fields) |f| {
            try self.output.print(">  <{s}>\n", .{f.name});
            var lines = std.mem.splitScalar(u8, f.value, '\n');
            while (lines.next()) |raw| {
                const line = std.mem.trimEnd(u8, raw, "\r");
                if (isBlank(line)) continue;
                try self.output.writeAll(line);
                try self.output.writeByte('\n');
            }
            try self.output.writeByte('\n');
        }
        try self.output.writeAll("$$$$\n");
    }
};

const testing = std.testing;
const smiles_writer = @import("smiles_writer.zig");

const sample =
    \\ethanol
    \\
    \\
    \\  3  2  0  0  0  0  0  0  0  0999 V2000
    \\    0.0000    0.0000    0.0000 C   0  0
    \\    1.5000    0.0000    0.0000 C   0  0
    \\    2.2500    1.3000    0.0000 O   0  0
    \\  1  2  1  0
    \\  2  3  1  0
    \\M  END
    \\>  <ID>  (1)
    \\E-1
    \\
    \\> <NOTE>
    \\first line
    \\second line
    \\
    \\> <EMPTY>
    \\
    \\$$$$
    \\broken
    \\
    \\
    \\  2  1  0  0  0  0  0  0  0  0999 V2000
    \\    0.0000    0.0000    0.0000 C   0  0
    \\    1.5000    0.0000    0.0000 Xx  0  0
    \\  1  2  1  0
    \\M  END
    \\> <ID>
    \\E-2
    \\
    \\$$$$
    \\overvalent
    \\
    \\
    \\  2  1  0  0  0  0  0  0  0  0999 V2000
    \\    0.0000    0.0000    0.0000 F   0  0
    \\    1.5000    0.0000    0.0000 F   0  0
    \\  1  2  2  0
    \\M  END
    \\$$$$
    \\water
    \\
    \\
    \\  1  0  0  0  0  0  0  0  0  0999 V2000
    \\    0.0000    0.0000    0.0000 O   0  0
    \\M  END
    \\> <ID>
    \\E-4
    \\
    \\$$$$
    \\
;

test "reader yields records and continues after bad ones" {
    var input: std.Io.Reader = .fixed(sample);
    var reader = Reader.init(testing.allocator, &input, .{});
    defer reader.deinit();

    {
        var rec = (try reader.next()).?;
        defer rec.deinit();
        try testing.expectEqualStrings("ethanol", rec.name);
        try testing.expectEqual(@as(u32, 3), rec.mol.numAtoms());
        try testing.expectEqual(@as(usize, 3), rec.fields.len);
        try testing.expectEqualStrings("E-1", rec.get("ID").?);
        try testing.expectEqualStrings("first line\nsecond line", rec.get("NOTE").?);
        try testing.expectEqualStrings("", rec.get("EMPTY").?);
        try testing.expectEqual(@as(?[]const u8, null), rec.get("MISSING"));
    }

    try testing.expectError(error.InvalidMolfile, reader.next());
    try testing.expectEqual(@as(usize, 2), reader.record_no);
    try testing.expectEqual(@as(usize, 21), reader.record_line);
    try testing.expectEqual(@as(?usize, 26), reader.diagnostic.line);

    try testing.expectError(error.InvalidValence, reader.next());
    try testing.expectEqual(@as(usize, 3), reader.record_no);

    {
        var rec = (try reader.next()).?;
        defer rec.deinit();
        try testing.expectEqualStrings("water", rec.name);
        try testing.expectEqualStrings("E-4", rec.get("ID").?);
    }
    try testing.expectEqual(@as(?Record, null), try reader.next());
    try testing.expectEqual(@as(?Record, null), try reader.next());
}

test "a lone Molfile is a one-record SD file" {
    const text = "x\n\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 N   0  0\nM  END";
    var input: std.Io.Reader = .fixed(text);
    var reader = Reader.init(testing.allocator, &input, .{});
    defer reader.deinit();
    var rec = (try reader.next()).?;
    defer rec.deinit();
    try testing.expectEqualStrings("x", rec.name);
    try testing.expectEqual(@as(?Record, null), try reader.next());
}

test "writer output is read back" {
    var input: std.Io.Reader = .fixed(sample);
    var reader = Reader.init(testing.allocator, &input, .{});
    defer reader.deinit();
    var rec = (try reader.next()).?;
    defer rec.deinit();

    var out: std.Io.Writer.Allocating = .init(testing.allocator);
    defer out.deinit();
    var writer = Writer.init(testing.allocator, &out.writer);
    try writer.write(&rec.mol, rec.name, rec.fields);
    try writer.write(&rec.mol, "again", &.{.{ .name = "K", .value = "a\n\nb" }});

    var input2: std.Io.Reader = .fixed(out.written());
    var reader2 = Reader.init(testing.allocator, &input2, .{});
    defer reader2.deinit();
    var first = (try reader2.next()).?;
    defer first.deinit();
    try testing.expectEqualStrings("ethanol", first.name);
    try testing.expectEqualStrings("first line\nsecond line", first.get("NOTE").?);
    try testing.expectEqualStrings("", first.get("EMPTY").?);
    const smiles = try smiles_writer.write(testing.allocator, &first.mol, .{});
    defer testing.allocator.free(smiles);
    try testing.expectEqualStrings("CCO", smiles);

    var second = (try reader2.next()).?;
    defer second.deinit();
    try testing.expectEqualStrings("again", second.name);
    try testing.expectEqualStrings("a\nb", second.get("K").?);
    try testing.expectEqual(@as(?Record, null), try reader2.next());
}
