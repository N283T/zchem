//! Sanitization: turning a parsed graph into a chemically consistent
//! molecule.
//!
//! The steps mirror RDKit's `sanitizeMol`: charge-separate hypervalent
//! nitrogens, check valences, kekulize, assign radicals, perceive
//! aromaticity, and settle hydrogen counts in the aromatic form.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const valence = @import("valence.zig");
const kekulize = @import("kekulize.zig");
const aromaticity = @import("aromaticity.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;

pub const SanitizeError = valence.ValenceError || kekulize.KekulizeError;

/// Rewrites neutral five-valent nitrogens in their charge-separated form:
/// `CN(=O)=O` becomes `C[N+](=O)[O-]`, `CN=N#N` becomes `CN=[N+]=[N-]`.
fn cleanUpNitrogens(mol: *Mol) void {
    for (mol.atoms.items, 0..) |*atom, i| {
        if (atom.atomic_num != 7 or atom.formal_charge != 0) continue;
        const idx: AtomIdx = @intCast(i);
        const ev = valence.calcExplicit(mol, idx, false) catch continue;
        if (ev != 5) continue;
        for (mol.bondsOf(idx)) |bi| {
            const b = &mol.bonds.items[bi];
            const nbr = &mol.atoms.items[b.other(idx)];
            if (nbr.formal_charge != 0) continue;
            if (nbr.atomic_num == 8 and b.order == .double) {
                b.order = .single;
            } else if (nbr.atomic_num == 7 and b.order == .triple) {
                b.order = .double;
            } else continue;
            atom.formal_charge = 1;
            nbr.formal_charge = -1;
            break;
        }
    }
}

/// After aromaticity perception an aromatic atom is only filled up to its
/// default valence, which can drop a hydrogen the Kekule form had (pyrrole
/// nitrogen). Such hydrogens are made explicit so they are not lost.
fn adjustHs(mol: *Mol) void {
    for (0..mol.numAtoms()) |i| {
        const idx: AtomIdx = @intCast(i);
        const atom = &mol.atoms.items[idx];
        const old_implicit = atom.implicit_hs;
        const ev = valence.calcExplicit(mol, idx, false) catch continue;
        const new_implicit = valence.calcImplicit(mol, idx, ev, false) catch continue;
        if (new_implicit < old_implicit) atom.explicit_hs += @intCast(old_implicit - new_implicit);
        valence.updateAtom(mol, idx, false) catch {};
    }
}

/// Optional detail about a sanitization failure.
pub const Diagnostic = struct {
    atom: ?AtomIdx = null,
};

pub fn sanitize(allocator: Allocator, mol: *Mol, diag: ?*Diagnostic) SanitizeError!void {
    cleanUpNitrogens(mol);
    var vdiag: valence.Diagnostic = .{};
    valence.update(mol, true, &vdiag) catch |err| {
        if (diag) |d| d.atom = vdiag.atom;
        return err;
    };
    const info = try mol.ringInfo();
    try kekulize.kekulize(allocator, mol, info);
    valence.update(mol, true, &vdiag) catch |err| {
        if (diag) |d| d.atom = vdiag.atom;
        return err;
    };
    valence.assignRadicals(mol);
    _ = try aromaticity.perceive(allocator, mol, info);
    adjustHs(mol);
}

const testing = std.testing;
const parseRaw = @import("smiles_parser.zig").parseRaw;

test "nitro groups are charge separated" {
    var m = try parseRaw(testing.allocator, "CN(=O)=O", null);
    defer m.deinit();
    try sanitize(testing.allocator, &m, null);
    try testing.expectEqual(@as(i8, 1), m.atoms.items[1].formal_charge);
    const charges = m.atoms.items[2].formal_charge + m.atoms.items[3].formal_charge;
    try testing.expectEqual(@as(i8, -1), charges);
}

test "pyrrole keeps its hydrogen" {
    var m = try parseRaw(testing.allocator, "C1=CNC=C1", null);
    defer m.deinit();
    try sanitize(testing.allocator, &m, null);
    try testing.expect(m.atoms.items[2].is_aromatic);
    try testing.expectEqual(@as(u8, 1), m.atoms.items[2].totalHs());
    try testing.expectEqual(@as(u8, 1), m.atoms.items[2].explicit_hs);
}

test "sanitize reports the offending atom" {
    var m = try parseRaw(testing.allocator, "CC(C)(C)(C)C", null);
    defer m.deinit();
    var diag: Diagnostic = .{};
    try testing.expectError(error.InvalidValence, sanitize(testing.allocator, &m, &diag));
    try testing.expectEqual(@as(?AtomIdx, 1), diag.atom);
}
