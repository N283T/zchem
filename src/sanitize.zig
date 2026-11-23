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
const element = @import("element.zig");
const canon = @import("canon.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;

pub const SanitizeError = valence.ValenceError || kekulize.KekulizeError;

fn explicitValence(mol: *const Mol, idx: AtomIdx) i32 {
    return valence.calcExplicit(mol, idx, false) catch 0;
}

/// Rewrites neutral five-valent nitrogens in their charge-separated form:
/// `CN(=O)=O` becomes `C[N+](=O)[O-]`, `CN=N#N` becomes `CN=[N+]=[N-]`.
/// Oxygens are handled for every nitrogen before any N#N triple bond, so a
/// nitro group next to an azide resolves the same way in any atom order.
fn cleanUpNitrogens(mol: *Mol) void {
    const Pass = struct { partner: u8, from: mol_mod.BondOrder, to: mol_mod.BondOrder };
    const passes = [_]Pass{
        .{ .partner = 8, .from = .double, .to = .single },
        .{ .partner = 7, .from = .triple, .to = .double },
    };
    for (passes) |pass| {
        for (mol.atoms.items, 0..) |*atom, i| {
            if (atom.atomic_num != 7 or atom.formal_charge != 0) continue;
            const idx: AtomIdx = @intCast(i);
            if (explicitValence(mol, idx) != 5) continue;
            for (mol.bondsOf(idx)) |bi| {
                const b = &mol.bonds.items[bi];
                const nbr = &mol.atoms.items[b.other(idx)];
                if (nbr.atomic_num != pass.partner or nbr.formal_charge != 0 or b.order != pass.from) continue;
                b.order = pass.to;
                atom.formal_charge = 1;
                nbr.formal_charge = -1;
                break;
            }
        }
    }
}

/// `C=P(=O)X` type phosphorus (five-valent, three neighbours, one double bond
/// to oxygen and one to carbon or nitrogen) becomes `C=[P+]([O-])X`.
fn cleanUpPhosphorus(mol: *Mol, idx: AtomIdx) void {
    const atom = &mol.atoms.items[idx];
    if (atom.formal_charge != 0) return;
    if (explicitValence(mol, idx) != 5 or mol.degree(idx) != 3) return;
    var to_oxygen: ?mol_mod.BondIdx = null;
    var has_double_to_c_or_n = false;
    for (mol.bondsOf(idx)) |bi| {
        const b = mol.bonds.items[bi];
        if (b.order != .double) continue;
        const nbr_idx = b.other(idx);
        const nbr = mol.atoms.items[nbr_idx];
        if (nbr.atomic_num == 8 and nbr.formal_charge == 0) {
            to_oxygen = bi;
        } else if ((nbr.atomic_num == 6 or nbr.atomic_num == 7) and mol.degree(nbr_idx) >= 2) {
            has_double_to_c_or_n = true;
        }
    }
    const bi = to_oxygen orelse return;
    if (!has_double_to_c_or_n) return;
    const b = &mol.bonds.items[bi];
    mol.atoms.items[b.other(idx)].formal_charge = -1;
    b.order = .single;
    atom.formal_charge = 1;
}

/// Halogen oxoacids and oxoanions are written with separated charges:
/// `OCl(=O)(=O)=O` becomes `O[Cl+3]([O-])([O-])[O-]`.
fn cleanUpHalogen(mol: *Mol, idx: AtomIdx) void {
    const atom = &mol.atoms.items[idx];
    if (atom.formal_charge != 0) return;
    // Count the hydrogens the valence model is about to add: `COI(=O)O` is
    // written back as `CO[IH](=O)O`, and both must be treated alike.
    const bonded = explicitValence(mol, idx);
    const implicit = valence.calcImplicit(mol, idx, std.math.cast(i8, bonded) orelse return, false) catch 0;
    const ev = bonded + implicit;
    if (ev != 7 and ev != 5 and ev != 3) return;
    for (mol.bondsOf(idx)) |bi| {
        if (mol.atoms.items[mol.neighbor(idx, bi)].atomic_num != 8) return;
    }
    var charge: i8 = 0;
    for (mol.bondsOf(idx)) |bi| {
        const b = &mol.bonds.items[bi];
        if (b.order != .double) continue;
        b.order = .single;
        mol.atoms.items[b.other(idx)].formal_charge = -1;
        charge += 1;
    }
    atom.formal_charge = charge;
}

fn cleanUp(mol: *Mol) void {
    cleanUpNitrogens(mol);
    for (0..mol.numAtoms()) |i| {
        switch (mol.atoms.items[i].atomic_num) {
            15 => cleanUpPhosphorus(mol, @intCast(i)),
            17, 35, 53 => cleanUpHalogen(mol, @intCast(i)),
            else => {},
        }
    }
}

/// A non-metal with more bonds than any valence allows, such as the oxygen
/// of water or a halide ion bound to a metal.
fn isHypervalentNonMetal(mol: *const Mol, idx: AtomIdx) bool {
    const atom = mol.atoms.items[idx];
    if (element.isMetal(atom.atomic_num)) return false;
    const eff = @as(i32, atom.atomic_num) - atom.formal_charge;
    if (eff <= 0 or eff > element.max_atomic_num) return false;
    const vals = element.valences(@intCast(eff));
    const max_valence: i32 = vals[vals.len - 1];
    const ev = explicitValence(mol, idx);
    // An ion with a closed shell, such as bromide, has no bond to give at
    // all; any bond it has to a metal is the ion coordinating.
    if (max_valence == 0 and vals.len == 1) return ev > 0;
    if (max_valence <= 0) return false;
    if (ev > max_valence) return true;
    const total_degree = @as(i32, @intCast(mol.degree(idx))) + atom.explicit_hs;
    return ev == max_valence and atom.is_aromatic and total_degree == 4;
}

fn canDonate(atomic_num: u8) bool {
    return switch (atomic_num) {
        1, 2, 9, 10 => false,
        else => true,
    };
}

fn dativeCount(mol: *const Mol, idx: AtomIdx) usize {
    var n: usize = 0;
    for (mol.bondsOf(idx)) |bi| n += @intFromBool(mol.bonds.items[bi].order == .dative);
    return n;
}

/// Whether `b` is a bond from `idx` to a metal that could be a dative bond
/// instead. Normally that is a single bond; some dictionaries also draw
/// double bonds from a ligand atom that has no electrons left for one
/// (`V=N` to a pyridine nitrogen).
fn isCovalentToMetal(mol: *const Mol, b: mol_mod.Bond, idx: AtomIdx) bool {
    return switch (b.order) {
        .single, .double, .triple => element.isMetal(mol.atoms.items[b.other(idx)].atomic_num),
        else => false,
    };
}

fn hasMetalToFix(mol: *const Mol, idx: AtomIdx) bool {
    if (!canDonate(mol.atoms.items[idx].atomic_num) or !isHypervalentNonMetal(mol, idx)) return false;
    for (mol.bondsOf(idx)) |bi| {
        const b = mol.bonds.items[bi];
        if (isCovalentToMetal(mol, b, idx)) return true;
    }
    return false;
}

/// Turns one bond from each overvalent non-metal to a metal into a dative
/// bond, following the IUPAC picture of ligand-to-metal coordination:
/// `[OH2][Ca+2]` becomes `[OH2]->[Ca+2]`. With several metals to choose
/// from, the one with the fewest dative bonds so far is taken, then the
/// highest canonical rank, so the result does not depend on atom order.
///
/// Unlike RDKit, which converts one bond per atom and call, this repeats
/// until the atom is no longer overvalent, so sanitizing is idempotent.
fn cleanUpOrganometallics(allocator: Allocator, mol: *Mol) Allocator.Error!void {
    var needed = false;
    for (0..mol.numAtoms()) |i| {
        if (hasMetalToFix(mol, @intCast(i))) {
            needed = true;
            break;
        }
    }
    if (!needed) return;

    valence.update(mol, false, null) catch unreachable;
    const info = try mol.ringInfo();
    const rank = try canon.rankAtoms(allocator, mol, info, .{ .stereo = false });
    defer allocator.free(rank);
    const by_rank = try allocator.alloc(AtomIdx, rank.len);
    defer allocator.free(by_rank);
    for (rank, 0..) |r, i| by_rank[r] = @intCast(i);

    for (by_rank) |idx| {
        // Keep converting until the atom fits its valence: stopping after one
        // bond (as RDKit does) would convert another each time the molecule
        // is read again.
        while (hasMetalToFix(mol, idx)) convertOne(mol, rank, idx);
    }
    // Dative bonds do not count for ring perception, so the rings found
    // above (for the ranking) are no longer right.
    mol.invalidateRings();
}

fn convertOne(mol: *Mol, rank: []const u32, idx: AtomIdx) void {
    {
        var best: ?mol_mod.BondIdx = null;
        for (mol.bondsOf(idx)) |bi| {
            const b = mol.bonds.items[bi];
            const metal = b.other(idx);
            if (!isCovalentToMetal(mol, b, idx)) continue;
            if (best) |cur| {
                const cur_bond = mol.bonds.items[cur];
                const cur_metal = cur_bond.other(idx);
                // The bond that costs the atom most valence goes first.
                const order = b.order.valenceTwice();
                const cur_order = cur_bond.order.valenceTwice();
                const nd = dativeCount(mol, metal);
                const cur_nd = dativeCount(mol, cur_metal);
                if (order != cur_order) {
                    if (order > cur_order) best = bi;
                } else if (nd < cur_nd or (nd == cur_nd and rank[metal] > rank[cur_metal])) best = bi;
            } else best = bi;
        }
        const b = &mol.bonds.items[best.?];
        const metal = b.other(idx);
        b.order = .dative;
        b.begin = idx;
        b.end = metal;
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
    cleanUp(mol);
    try cleanUpOrganometallics(allocator, mol);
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

test "halogen oxoacids are charge separated" {
    var m = try parseRaw(testing.allocator, "OCl(=O)(=O)=O", null);
    defer m.deinit();
    try sanitize(testing.allocator, &m, null);
    try testing.expectEqual(@as(i8, 3), m.atoms.items[1].formal_charge);
}

test "bonds from overvalent atoms to metals become dative" {
    var m = try parseRaw(testing.allocator, "[OH2][Ca+2]", null);
    defer m.deinit();
    try sanitize(testing.allocator, &m, null);
    const b = m.bonds.items[0];
    try testing.expectEqual(mol_mod.BondOrder.dative, b.order);
    try testing.expectEqual(@as(AtomIdx, 0), b.begin);
    try testing.expectEqual(@as(AtomIdx, 1), b.end);
}

test "closed-shell ions bound to metals become donors" {
    var m = try parseRaw(testing.allocator, "[Br-][Pt]([Br-])(Br)Br", null);
    defer m.deinit();
    try sanitize(testing.allocator, &m, null);
    var n_dative: usize = 0;
    for (m.bonds.items) |b| {
        if (b.order != .dative) continue;
        n_dative += 1;
        try testing.expectEqual(@as(u8, 35), m.atoms.items[b.begin].atomic_num);
    }
    try testing.expectEqual(@as(usize, 2), n_dative);

    // Not without a metal.
    var c = try parseRaw(testing.allocator, "[Cl-]C", null);
    defer c.deinit();
    try testing.expectError(error.InvalidValence, sanitize(testing.allocator, &c, null));
}

test "a double bond from an overvalent atom to a metal becomes dative" {
    var m = try parseRaw(testing.allocator, "C1=CC=CC=N1=[V]", null);
    defer m.deinit();
    try sanitize(testing.allocator, &m, null);
    const b = m.bonds.items[m.bondBetween(5, 6).?];
    try testing.expectEqual(mol_mod.BondOrder.dative, b.order);
    try testing.expectEqual(@as(AtomIdx, 5), b.begin);
    try testing.expect(m.atoms.items[5].is_aromatic);
}

test "dative conversion is idempotent" {
    var m = try parseRaw(testing.allocator, "C[S-]([Au]Cl)[Au]Cl", null);
    defer m.deinit();
    try sanitize(testing.allocator, &m, null);
    var n_dative: usize = 0;
    for (m.bonds.items) |b| n_dative += @intFromBool(b.order == .dative);
    try testing.expectEqual(@as(usize, 2), n_dative);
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
