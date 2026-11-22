//! zchem: cheminformatics toolkit in Zig.
//!
//! Typical use:
//!
//! ```zig
//! var mol = try zchem.parseSmiles(allocator, "c1ccccc1O", .{});
//! defer mol.deinit();
//! const smiles = try zchem.writeSmiles(allocator, &mol, .{});
//! defer allocator.free(smiles);
//! ```
//!
//! Molfiles work the same way through `parseMolfile` and `writeMolfile`; SD
//! files are read with `SdfReader` and written with `SdfWriter`.

const std = @import("std");

pub const element = @import("element.zig");
pub const mol = @import("mol.zig");
pub const smiles_parser = @import("smiles_parser.zig");
pub const smiles_writer = @import("smiles_writer.zig");
pub const valence = @import("valence.zig");
pub const rings = @import("rings.zig");
pub const kekulize = @import("kekulize.zig");
pub const aromaticity = @import("aromaticity.zig");
pub const canon = @import("canon.zig");
pub const stereo = @import("stereo.zig");
pub const hydrogens = @import("hydrogens.zig");
pub const sanitize_mod = @import("sanitize.zig");
pub const coord_stereo = @import("coord_stereo.zig");
pub const molfile = @import("molfile.zig");
pub const sdf = @import("sdf.zig");

pub const Mol = mol.Mol;
pub const Atom = mol.Atom;
pub const Bond = mol.Bond;
pub const AtomIdx = mol.AtomIdx;
pub const BondIdx = mol.BondIdx;

pub const ParseError = smiles_parser.ParseError || sanitize_mod.SanitizeError;

/// Why parsing failed, when it did.
pub const Diagnostic = struct {
    /// Byte offset into the SMILES for syntax errors.
    pos: ?usize = null,
    /// Line of the Molfile, starting at 1, for format errors.
    line: ?usize = null,
    /// Offending atom for chemistry errors, indexed as written in the input
    /// with explicit hydrogens already folded away.
    atom: ?AtomIdx = null,
    message: []const u8 = "",
};

pub const ParseOptions = struct {
    /// Check valences and perceive aromaticity and stereo. Without it the
    /// molecule is the bare graph as written.
    sanitize: bool = true,
    /// Fold ordinary explicit hydrogens (`[H]`) into hydrogen counts.
    remove_hs: bool = true,
    diagnostic: ?*Diagnostic = null,
};

/// Parses a SMILES string into a molecule owned by `allocator`.
pub fn parseSmiles(allocator: std.mem.Allocator, smiles: []const u8, options: ParseOptions) ParseError!Mol {
    var pdiag: smiles_parser.Diagnostic = .{};
    var m = smiles_parser.parseRaw(allocator, smiles, &pdiag) catch |err| {
        if (options.diagnostic) |d| d.* = .{ .pos = pdiag.pos, .message = pdiag.message };
        return err;
    };
    errdefer m.deinit();
    if (!options.sanitize) return m;

    stereo.assignBondStereoFromDirections(&m);
    if (options.remove_hs) try hydrogens.removeHs(&m);
    var sdiag: sanitize_mod.Diagnostic = .{};
    sanitize_mod.sanitize(allocator, &m, &sdiag) catch |err| {
        if (options.diagnostic) |d| d.* = .{
            .atom = sdiag.atom,
            .message = switch (err) {
                error.InvalidValence => "atom has more bonds than its valence allows",
                error.CannotKekulize => "aromatic system cannot be kekulized",
                error.AromaticOutsideRing => "aromatic atom or bond outside a ring",
                error.OutOfMemory => "out of memory",
            },
        };
        return err;
    };
    try stereo.cleanup(allocator, &m);
    return m;
}

pub const WriteOptions = smiles_writer.Options;

/// Writes a molecule as SMILES, canonical by default. The caller owns the
/// returned string.
pub fn writeSmiles(allocator: std.mem.Allocator, m: *Mol, options: WriteOptions) std.mem.Allocator.Error![]u8 {
    return smiles_writer.write(allocator, m, options);
}

pub const MolfileParseError = molfile.Error;

/// Parses an MDL Molfile (V2000 or V3000) into a molecule owned by
/// `allocator`. Coordinates are kept on the molecule; chirality is read from
/// wedge bonds (2D) or from the geometry (3D), cis/trans from the atom
/// positions.
pub fn parseMolfile(allocator: std.mem.Allocator, text: []const u8, options: ParseOptions) MolfileParseError!Mol {
    var mdiag: molfile.Diagnostic = .{};
    return molfile.parse(allocator, text, .{
        .sanitize = options.sanitize,
        .remove_hs = options.remove_hs,
        .diagnostic = &mdiag,
    }) catch |err| {
        if (options.diagnostic) |d| d.* = .{ .line = mdiag.line, .atom = mdiag.atom, .message = mdiag.message };
        return err;
    };
}

pub const MolfileWriteOptions = molfile.WriteOptions;
pub const MolfileWriteError = molfile.WriteError;

/// Writes a molecule as an MDL Molfile; see `molfile.write` for what is and
/// is not preserved. The caller owns the returned text.
pub fn writeMolfile(allocator: std.mem.Allocator, m: *Mol, options: MolfileWriteOptions) MolfileWriteError![]u8 {
    return molfile.write(allocator, m, options);
}

pub const SdfReader = sdf.Reader;
pub const SdfWriter = sdf.Writer;
pub const SdfRecord = sdf.Record;
pub const SdfField = sdf.Field;

test {
    std.testing.refAllDecls(@This());
    _ = @import("tests.zig");
}
