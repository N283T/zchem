//! Hydrogen handling: folding explicit hydrogen atoms into their neighbours.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;
const BondIdx = mol_mod.BondIdx;

/// Whether hydrogen atom `h` is an ordinary hydrogen that can be expressed
/// as a hydrogen count on its neighbour.
fn isRemovable(mol: *const Mol, h: AtomIdx) bool {
    const a = mol.atoms.items[h];
    if (a.atomic_num != 1 or a.isotope != 0 or a.formal_charge != 0 or a.atom_map != 0) return false;
    if (a.explicit_hs != 0) return false;
    const bonds = mol.bondsOf(h);
    if (bonds.len != 1) return false;
    const b = mol.bonds.items[bonds[0]];
    if (b.order != .single) return false;
    const nbr = mol.atoms.items[b.other(h)];
    // H2 and hydrogens on dummy atoms keep their atoms.
    if (nbr.atomic_num == 1 or nbr.atomic_num == 0) return false;
    return true;
}

/// Removes explicit hydrogen atoms, recording them as hydrogen counts.
///
/// Hydrogens that carry information of their own stay: isotopes, charged or
/// mapped hydrogens, bridging hydrogens, H2, and a hydrogen that is the only
/// substituent defining the geometry of a stereo double bond. Chirality tags
/// and double-bond stereo references of the neighbours are adjusted, and
/// coordinates of the remaining atoms are kept.
pub fn removeHs(mol: *Mol) Allocator.Error!void {
    _ = try removeHsTracked(mol, null);
}

/// `removeHs` that also says whether any atom went, and keeps a per-atom
/// table in step: `origin` has one entry per atom on entry, and afterwards
/// its first `mol.numAtoms()` entries are those of the atoms that remain.
pub fn removeHsTracked(mol: *Mol, origin: ?[]AtomIdx) Allocator.Error!bool {
    const allocator = mol.allocator;
    const n = mol.numAtoms();
    const remove = try allocator.alloc(bool, n);
    defer allocator.free(remove);
    var any = false;
    for (0..n) |i| {
        remove[i] = isRemovable(mol, @intCast(i));
        any = any or remove[i];
    }
    if (!any) return false;

    // Hydrogens used as double-bond stereo references: move the reference to
    // the other substituent, or keep the hydrogen if there is none.
    for (mol.bonds.items, 0..) |*b, bi| {
        if (b.stereo == .none) continue;
        const ends = [2]AtomIdx{ b.begin, b.end };
        for (ends, 0..) |end, k| {
            const ref = b.stereo_atoms[k];
            if (!remove[ref]) continue;
            var other: ?AtomIdx = null;
            for (mol.bondsOf(end)) |obi| {
                if (obi == bi) continue;
                const cand = mol.neighbor(end, obi);
                if (cand != ref and !remove[cand]) other = cand;
            }
            if (other) |o| {
                b.stereo_atoms[k] = o;
                b.stereo = if (b.stereo == .cis) .trans else .cis;
                continue;
            }
            // No other substituent. With a second hydrogen on this end
            // (`[H]/C([H])=C/F`) there is no geometry to keep.
            var hydrogens: usize = mol.atoms.items[end].explicit_hs;
            for (mol.bondsOf(end)) |obi| {
                if (obi != bi and mol.atoms.items[mol.neighbor(end, obi)].atomic_num == 1) hydrogens += 1;
            }
            if (hydrogens >= 2) {
                b.stereo = .none;
                break;
            }
            remove[ref] = false;
        }
    }

    // Fold each hydrogen into its neighbour.
    for (0..n) |i| {
        if (!remove[i]) continue;
        const bi = mol.bondsOf(@intCast(i))[0];
        const heavy_idx = mol.neighbor(@intCast(i), bi);
        const heavy = &mol.atoms.items[heavy_idx];
        heavy.explicit_hs +|= 1;
        if (heavy.chiral_tag != .none) {
            // The hydrogen moves from its place in the bond list to the
            // implicit position at the end.
            const bonds = mol.bondsOf(heavy_idx);
            const pos = std.mem.indexOfScalar(BondIdx, bonds, bi).?;
            if ((bonds.len - 1 - pos) % 2 == 1) heavy.chiral_tag = heavy.chiral_tag.flipped();
        }
    }

    // Rebuild without the removed atoms. Adding bonds in index order keeps
    // every atom's bond order, which chirality depends on.
    var out = Mol.init(allocator);
    errdefer out.deinit();
    const map = try allocator.alloc(AtomIdx, n);
    defer allocator.free(map);
    for (mol.atoms.items, 0..) |a, i| {
        map[i] = if (remove[i]) mol_mod.removed_atom else try out.addAtom(a);
    }
    for (mol.bonds.items) |b| {
        if (remove[b.begin] or remove[b.end]) continue;
        const nb = try out.addBond(map[b.begin], map[b.end], b.order);
        var copy = b;
        copy.begin = map[b.begin];
        copy.end = map[b.end];
        if (b.stereo != .none) copy.stereo_atoms = .{ map[b.stereo_atoms[0]], map[b.stereo_atoms[1]] };
        out.bonds.items[nb] = copy;
    }
    if (mol.coords) |coords| {
        const kept = try allocator.alloc(mol_mod.Coord, out.numAtoms());
        for (coords, 0..) |c, i| {
            if (!remove[i]) kept[map[i]] = c;
        }
        out.coords = kept;
        out.coords_3d = mol.coords_3d;
    }
    // A hydrogen is never a stereocentre, but a group may name one.
    std.mem.swap(std.ArrayList(mol_mod.StereoGroup), &out.stereo_groups, &mol.stereo_groups);
    try out.remapStereoGroups(map);
    const removed = out.numAtoms() != n;
    if (origin) |o| {
        for (0..n) |i| {
            if (!remove[i]) o[map[i]] = o[i];
        }
    }
    mol.deinit();
    mol.* = out;
    return removed;
}

/// Adds every counted hydrogen as an atom of its own (RDKit `AddHs`): the
/// hydrogens of atom 0 first, then those of atom 1, and so on, after the
/// existing atoms. Valences must be up to date. Chirality tags stay valid,
/// since a single hydrogen takes the implicit position at the end of the
/// bond list; coordinates are dropped.
pub fn addHs(mol: *Mol) Allocator.Error!void {
    const n = mol.numAtoms();
    for (0..n) |i| {
        const a = &mol.atoms.items[i];
        const count = a.totalHs();
        // The explicit valence already counts `explicit_hs`; the implicit
        // hydrogens become bonds too.
        if (a.explicit_valence >= 0 and a.implicit_hs > 0) a.explicit_valence += a.implicit_hs;
        a.explicit_hs = 0;
        a.implicit_hs = 0;
        a.no_implicit = true;
        for (0..count) |_| {
            const h = try mol.addAtom(.{ .atomic_num = 1, .no_implicit = true, .explicit_valence = 1, .implicit_hs = 0 });
            _ = try mol.addBond(@intCast(i), h, .single);
        }
    }
}

const testing = std.testing;
const parseRaw = @import("smiles_parser.zig").parseRaw;

test "addHs makes hydrogen counts atoms" {
    var m = try @import("root.zig").parseSmiles(testing.allocator, "C[NH3+]", .{});
    defer m.deinit();
    try addHs(&m);
    try testing.expectEqual(@as(u32, 8), m.numAtoms());
    try testing.expectEqual(@as(u32, 7), m.numBonds());
    try testing.expectEqual(@as(u8, 0), m.atoms.items[0].totalHs());
    try testing.expectEqual(@as(i8, 4), m.atoms.items[0].explicit_valence);
    try testing.expectEqual(@as(i8, 4), m.atoms.items[1].explicit_valence);
    try testing.expectEqual(@as(u32, 4), m.degree(0));
    try testing.expectEqual(@as(u32, 4), m.degree(1));
    try testing.expectEqual(@as(AtomIdx, 0), m.neighbor(2, m.bondsOf(2)[0]));
}

test "explicit hydrogens become counts" {
    var m = try parseRaw(testing.allocator, "[H]C([H])([H])O[H]", null);
    defer m.deinit();
    try removeHs(&m);
    try testing.expectEqual(@as(u32, 2), m.numAtoms());
    try testing.expectEqual(@as(u32, 1), m.numBonds());
    try testing.expectEqual(@as(u8, 3), m.atoms.items[0].explicit_hs);
    try testing.expectEqual(@as(u8, 1), m.atoms.items[1].explicit_hs);
}

test "special hydrogens are kept" {
    var m = try parseRaw(testing.allocator, "[2H]C.[H][H].[H+].[H]*.[H-]", null);
    defer m.deinit();
    const before = m.numAtoms();
    try removeHs(&m);
    try testing.expectEqual(before, m.numAtoms());
}

test "two hydrogens on a double bond end leave no stereo" {
    var m = try parseRaw(testing.allocator, "[H]/C([H])=C/F", null);
    defer m.deinit();
    @import("stereo.zig").assignBondStereoFromDirections(&m);
    try removeHs(&m);
    try testing.expectEqual(@as(u32, 3), m.numAtoms());
    try testing.expectEqual(mol_mod.BondStereo.none, m.bonds.items[0].stereo);
}

test "chirality survives hydrogen removal" {
    var a = try parseRaw(testing.allocator, "F[C@]([H])(Cl)Br", null);
    defer a.deinit();
    try removeHs(&a);
    var b = try parseRaw(testing.allocator, "F[C@H](Cl)Br", null);
    defer b.deinit();
    try testing.expectEqual(b.atoms.items[1].chiral_tag, a.atoms.items[1].chiral_tag);

    var c = try parseRaw(testing.allocator, "F[C@](Cl)(Br)[H]", null);
    defer c.deinit();
    try removeHs(&c);
    // Moving H from second to last place is an even permutation.
    var d = try parseRaw(testing.allocator, "F[C@H](Cl)Br", null);
    defer d.deinit();
    try testing.expectEqual(d.atoms.items[1].chiral_tag, c.atoms.items[1].chiral_tag);
}

test "coordinates follow the remaining atoms" {
    var m = try parseRaw(testing.allocator, "[H]C([H])([H])O[H]", null);
    defer m.deinit();
    try m.setCoords(&.{ .{ 9, 0, 0 }, .{ 1, 0, 0 }, .{ 9, 1, 0 }, .{ 9, 2, 0 }, .{ 2, 0, 0 }, .{ 9, 3, 0 } }, false);
    try removeHs(&m);
    try testing.expectEqualSlices(mol_mod.Coord, &.{ .{ 1, 0, 0 }, .{ 2, 0, 0 } }, m.coords.?);
}
