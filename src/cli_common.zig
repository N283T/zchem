//! What the command line tool's files share: how the text after the SMILES
//! on an input line (its name, or other columns) reaches the output.
//!
//! The rule (stated in `zchem --help`): a command that writes one line per
//! input line carries the rest of the input line as the last column.
//!
//! - A SMILES line (one molecule, as `canon` writes it) copies the rest as
//!   it is, separating whitespace included, so the output reads back as
//!   SMILES with the same names: `rest` is written unchanged.
//! - A table with a header line has a last column `name`, present on every
//!   row (empty when the line has no name): `endRow`.
//! - Any other tab-separated line ends in a tab and the name when the line
//!   has one: `endLine`.

const std = @import("std");
const Io = std.Io;

/// The name: the rest of the line without the whitespace that separates it
/// from the SMILES (blanks or tabs inside it stay).
pub fn name(rest: []const u8) []const u8 {
    return std.mem.trimStart(u8, rest, " \t");
}

/// Ends an output line without a header: a tab and the name if there is
/// one, then the line break.
pub fn endLine(out: *Io.Writer, rest: []const u8) Io.Writer.Error!void {
    const n = name(rest);
    if (n.len > 0) {
        try out.writeByte('\t');
        try out.writeAll(n);
    }
    try out.writeByte('\n');
}

/// Ends a table row: the `name` cell (a tab, then the name, possibly
/// empty) and the line break.
pub fn endRow(out: *Io.Writer, rest: []const u8) Io.Writer.Error!void {
    try out.writeByte('\t');
    try out.writeAll(name(rest));
    try out.writeByte('\n');
}

/// Whether `output` names a file that already exists and is the same file
/// as `input`: creating `output` would empty the input before it is read.
/// The same file is the same inode, size and modification time (`Io.File.Stat`
/// has no device number); "-" (standard input or output) and paths that
/// cannot be looked at (an output that does not exist yet) are never the
/// same. Only regular files count: `/dev/null` as both is harmless.
pub fn sameFile(io: Io, input: []const u8, output: []const u8) bool {
    if (std.mem.eql(u8, input, "-") or std.mem.eql(u8, output, "-")) return false;
    const cwd = Io.Dir.cwd();
    const a = cwd.statFile(io, input, .{}) catch return false;
    const b = cwd.statFile(io, output, .{}) catch return false;
    if (a.kind != .file or b.kind != .file) return false;
    return a.inode == b.inode and a.size == b.size and a.mtime.nanoseconds == b.mtime.nanoseconds;
}

/// Writes the message for an output file that is one of the inputs.
pub fn reportSameFile(stderr: *Io.Writer, command: []const u8, output: []const u8) Io.Writer.Error!void {
    try stderr.print("zchem {s}: the output file '{s}' is an input file; writing it would destroy the input\n", .{ command, output });
}

/// Opens an input file for reading; a directory is refused with
/// `error.IsDir` (opening one succeeds, and only the first read fails).
pub fn openInput(io: Io, path: []const u8) !Io.File {
    const file = try Io.Dir.cwd().openFile(io, path, .{});
    errdefer file.close(io);
    const st = try file.stat(io);
    if (st.kind == .directory) return error.IsDir;
    return file;
}

/// A `std.process.Init` for tests of command code: the testing allocator
/// and `Io`, the given arena; no arguments or environment.
pub fn testInit(arena: *std.heap.ArenaAllocator) std.process.Init {
    return .{
        .minimal = undefined,
        .arena = arena,
        .gpa = std.testing.allocator,
        .io = std.testing.io,
        .environ_map = undefined,
        .preopens = undefined,
    };
}

test "sameFile" {
    const io = std.testing.io;
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();
    try tmp.dir.writeFile(io, .{ .sub_path = "a.smi", .data = "CCO\n" });
    try tmp.dir.writeFile(io, .{ .sub_path = "b.smi", .data = "CCO\n" });
    var buffer: [3][Io.Dir.max_path_bytes]u8 = undefined;
    const dir_len = try tmp.dir.realPath(io, &buffer[0]);
    const dir = buffer[0][0..dir_len];
    const a = try std.fmt.bufPrint(&buffer[1], "{s}/a.smi", .{dir});
    const b = try std.fmt.bufPrint(&buffer[2], "{s}/b.smi", .{dir});
    try std.testing.expect(sameFile(io, a, a));
    try std.testing.expect(!sameFile(io, a, b));
    var dotted: [Io.Dir.max_path_bytes]u8 = undefined;
    try std.testing.expect(sameFile(io, a, try std.fmt.bufPrint(&dotted, "{s}/./a.smi", .{dir})));
    try std.testing.expect(!sameFile(io, a, "-"));
    try std.testing.expect(!sameFile(io, a, "no/such/file.smi"));
    try std.testing.expectError(error.IsDir, openInput(io, dir));
}

test "name column" {
    var buffer: [64]u8 = undefined;
    var out: Io.Writer = .fixed(&buffer);
    try endLine(&out, " ethanol");
    try endLine(&out, "");
    try endRow(&out, "\tbenzene\tx");
    try endRow(&out, "");
    try std.testing.expectEqualStrings("\tethanol\n\n\tbenzene\tx\n\t\n", out.buffered());
}
