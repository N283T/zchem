//! RDKit's alternative aromaticity models: `Chem.SetAromaticity(mol, model)`
//! and `Chem.Kekulize(mol, clearAromaticFlags=True)`.
//!
//! The readers still perceive aromaticity with RDKit's default model; this
//! module re-perceives it on a molecule that has been sanitized, in place
//! (the caller clones first to keep the original). Aromatic flags and bond
//! orders are cleared by kekulization, the model sets them again, and
//! hydrogens that the aromatic form would lose become explicit, as after
//! sanitization.
//!
//! - `rdkit`: the default model (`aromaticity.zig`).
//! - `simple`: single five- and six-membered rings only (no fused systems).
//! - `mdl`: only carbon and nitrogen that give one electron, no exocyclic
//!   multiple bonds; a fused system needs at least six atoms, so isolated
//!   five-membered rings never qualify.
//! - `mmff94`: MMFF's ring-by-ring rule (`forcefield/mmff.zig`).
//!
//! Rings are zchem's relevant cycles, RDKit's are the symmetrized SSSR; the
//! two differ on cages and macrocycles (see `docs/rdkit-differences.md`).
//! The `custom` model of RDKit takes a function and has no counterpart.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const kekulize_mod = @import("kekulize.zig");
const aromaticity = @import("aromaticity.zig");
const valence = @import("valence.zig");
const sanitize_mod = @import("sanitize.zig");
const mmff = @import("forcefield/mmff.zig");

const Mol = mol_mod.Mol;

pub const Model = enum {
    rdkit,
    simple,
    mdl,
    mmff94,

    /// The name used by the command line: RDKit's constant without the
    /// `AROMATICITY_` prefix, in lower case.
    pub fn parse(name: []const u8) ?Model {
        return std.meta.stringToEnum(Model, name);
    }
};

pub const Error = sanitize_mod.SanitizeError || mmff.Error;

/// `Chem.Kekulize(mol, clearAromaticFlags=True)`: every aromatic bond
/// becomes single or double and no atom or bond is aromatic any more.
pub fn kekulize(allocator: Allocator, mol: *Mol) Error!void {
    const info = try mol.ringInfo();
    try kekulize_mod.kekulize(allocator, mol, info);
    try valence.update(mol, false, null);
}

/// `Chem.SetAromaticity(mol, model)` on a sanitized molecule: forgets the
/// current aromaticity and perceives it again by `model`.
pub fn apply(allocator: Allocator, mol: *Mol, model: Model) Error!void {
    switch (model) {
        .mmff94 => {
            // MMFF kekulizes a copy itself and reads hybridization and
            // valences from the molecule as it is now.
            var typed = try mmff.aromaticCopy(allocator, mol);
            defer typed.deinit();
            for (mol.atoms.items, typed.atoms.items) |*a, t| a.is_aromatic = t.is_aromatic;
            for (mol.bonds.items, typed.bonds.items) |*b, t| {
                b.order = t.order;
                b.is_aromatic = t.is_aromatic;
            }
            try valence.update(mol, false, null);
        },
        else => {
            try kekulize(allocator, mol);
            const info = try mol.ringInfo();
            const rules: aromaticity.Rules = switch (model) {
                .rdkit => .{},
                .simple => aromaticity.Rules.simple,
                .mdl => aromaticity.Rules.mdl_model,
                .mmff94 => unreachable,
            };
            _ = try aromaticity.perceiveWith(allocator, mol, info, rules);
        },
    }
    sanitize_mod.adjustHs(mol);
}

const testing = std.testing;
const root = @import("root.zig");

fn aromaticAtomCount(m: *const Mol) usize {
    var n: usize = 0;
    for (m.atoms.items) |a| n += @intFromBool(a.is_aromatic);
    return n;
}

fn countWith(smiles: []const u8, model: Model) !usize {
    var m = try root.parseSmiles(testing.allocator, smiles, .{});
    defer m.deinit();
    try apply(testing.allocator, &m, model);
    return aromaticAtomCount(&m);
}

test "the rdkit model gives back the default perception" {
    for ([_][]const u8{ "c1ccc2ccccc2c1", "c1cc[nH]c1", "O=c1cc[nH]cc1", "c1ccc2c(c1)cc[nH]2", "C1=CC=CC=CC=C1" }) |smi| {
        var m = try root.parseSmiles(testing.allocator, smi, .{});
        defer m.deinit();
        const before = aromaticAtomCount(&m);
        try apply(testing.allocator, &m, .rdkit);
        try testing.expectEqual(before, aromaticAtomCount(&m));
    }
}

test "simple model: single five and six rings only" {
    try testing.expectEqual(@as(usize, 6), try countWith("c1ccccc1", .simple));
    try testing.expectEqual(@as(usize, 5), try countWith("c1cc[nH]c1", .simple));
    // Naphthalene's rings are each aromatic alone.
    try testing.expectEqual(@as(usize, 10), try countWith("c1ccc2ccccc2c1", .simple));
    // Azulene: the 10-electron system is only aromatic as a whole.
    try testing.expectEqual(@as(usize, 0), try countWith("c1ccc2cccc2cc1", .simple));
    try testing.expectEqual(@as(usize, 10), try countWith("c1ccc2cccc2cc1", .rdkit));
}

test "mdl model leaves five-membered rings alone" {
    try testing.expectEqual(@as(usize, 6), try countWith("c1ccccc1", .mdl));
    try testing.expectEqual(@as(usize, 0), try countWith("c1cc[nH]c1", .mdl));
    try testing.expectEqual(@as(usize, 0), try countWith("c1ccoc1", .mdl));
    try testing.expectEqual(@as(usize, 6), try countWith("c1ccncc1", .mdl));
    try testing.expectEqual(@as(usize, 10), try countWith("c1ccc2ccccc2c1", .mdl));
    // A pyridone has an exocyclic C=O.
    try testing.expectEqual(@as(usize, 0), try countWith("O=c1cc[nH]cc1", .mdl));
    // Indole: only the six-membered ring.
    try testing.expectEqual(@as(usize, 6), try countWith("c1ccc2[nH]ccc2c1", .mdl));
}

test "mmff94 model" {
    try testing.expectEqual(@as(usize, 6), try countWith("c1ccccc1", .mmff94));
    try testing.expectEqual(@as(usize, 5), try countWith("c1cc[nH]c1", .mmff94));
}

test "a model's result can be written" {
    var m = try root.parseSmiles(testing.allocator, "c1ccc2[nH]ccc2c1", .{});
    defer m.deinit();
    try apply(testing.allocator, &m, .mdl);
    const out = try root.writeSmiles(testing.allocator, &m, .{});
    defer testing.allocator.free(out);
    try testing.expectEqualStrings("C1=Cc2ccccc2N1", out);
}

test "kekulize clears the flags" {
    var m = try root.parseSmiles(testing.allocator, "c1ccccc1", .{});
    defer m.deinit();
    try kekulize(testing.allocator, &m);
    try testing.expectEqual(@as(usize, 0), aromaticAtomCount(&m));
    for (m.bonds.items) |b| try testing.expect(b.order != .aromatic and !b.is_aromatic);
}
