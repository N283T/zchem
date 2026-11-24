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

test "name column" {
    var buffer: [64]u8 = undefined;
    var out: Io.Writer = .fixed(&buffer);
    try endLine(&out, " ethanol");
    try endLine(&out, "");
    try endRow(&out, "\tbenzene\tx");
    try endRow(&out, "");
    try std.testing.expectEqualStrings("\tethanol\n\n\tbenzene\tx\n\t\n", out.buffered());
}
