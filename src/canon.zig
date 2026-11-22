//! Canonical atom ranking.
//!
//! Atoms start in classes ordered by local invariants (degree, element,
//! isotope, charge, hydrogens, ring membership, ...). Classes are then split
//! by iterative refinement: two atoms stay together only while their
//! neighbourhoods, described by bond types and neighbour classes, agree. The
//! result without tie breaking is the partition into symmetry classes used for
//! stereo perception. For canonical output the remaining ties are broken one
//! at a time, refining after each.
//!
//! Stereo enters as a second stage: a stereocentre whose neighbours are all
//! in different classes gets a parity relative to those classes, which is
//! independent of the input order and is added to the invariants. This
//! repeats until no further centre becomes resolvable.
//!
//! Some stereo cannot be resolved that way: in cis-1,4-dimethylcyclohexane
//! each centre has two equivalent ring neighbours, yet the relative
//! configuration is real. Breaking ties arbitrarily would then write the same
//! molecule in different ways. When such marks are present, every way of
//! breaking the ties is explored and the one giving the smallest stereo
//! certificate wins. The search only branches where a tie leaves a mark
//! undetermined; once every mark is determined the remaining ties are broken
//! along a single path. `stereo.cleanup` uses the same certificate to decide
//! whether a mark means anything.
//!
//! Limitations: refinement cannot separate every pair of non-equivalent atoms
//! (it is the 1-dimensional Weisfeiler-Leman test), and breaking a tie
//! between such atoms makes the result depend on atom order. Ring membership
//! in the invariants removes the common cases.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const rings_mod = @import("rings.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;
const BondIdx = mol_mod.BondIdx;
const RingInfo = rings_mod.RingInfo;

pub const Options = struct {
    /// Use chirality and double-bond stereo to separate classes.
    stereo: bool = true,
    /// Break remaining ties so every atom gets a distinct rank.
    break_ties: bool = true,
    /// Let isotope labels separate atoms. Off for non-isomeric output, which
    /// must not depend on them.
    isotopes: bool = true,
};

const Invariant = struct {
    degree: u8,
    atomic_num: u8,
    isotope: u16,
    charge: i8,
    total_hs: u8,
    /// Number of ring bonds at the atom. (Not the number of rings: with
    /// several equally small rings to choose from, as around a cyclodextrin
    /// macrocycle, the perceived ring set depends on atom order.)
    ring_bonds: u8,
    min_ring: u16,
    aromatic: bool,
    radicals: u8,
    atom_map: u32,

    fn order(a: Invariant, b: Invariant) std.math.Order {
        inline for (std.meta.fields(Invariant)) |f| {
            const x = @field(a, f.name);
            const y = @field(b, f.name);
            if (f.type == bool) {
                if (x != y) return if (y) .lt else .gt;
            } else {
                if (x != y) return std.math.order(x, y);
            }
        }
        return .eq;
    }
};

/// Class used for an implicit hydrogen when comparing neighbours: lower than
/// any real atom.
const h_class: i64 = -1;
/// Class used for a lone pair, below the hydrogen.
const lone_pair_class: i64 = -2;

const Ranker = struct {
    allocator: Allocator,
    mol: *const Mol,
    n: usize,
    class: []u32,
    n_classes: usize = 0,
    /// Atom indices, scratch for sorting.
    order: []u32,
    /// Per-atom sorted neighbour keys, flattened.
    key_start: []u32,
    keys: []u64,
    scratch: []u32,

    fn init(allocator: Allocator, mol: *const Mol) Allocator.Error!Ranker {
        const n = mol.numAtoms();
        var self: Ranker = .{
            .allocator = allocator,
            .mol = mol,
            .n = n,
            .class = &.{},
            .order = &.{},
            .key_start = &.{},
            .keys = &.{},
            .scratch = &.{},
        };
        errdefer self.deinit();
        self.class = try allocator.alloc(u32, n);
        self.order = try allocator.alloc(u32, n);
        self.scratch = try allocator.alloc(u32, n);
        self.key_start = try allocator.alloc(u32, n + 1);
        self.key_start[0] = 0;
        for (0..n) |i| self.key_start[i + 1] = self.key_start[i] + mol.degree(@intCast(i));
        self.keys = try allocator.alloc(u64, self.key_start[n]);
        return self;
    }

    fn deinit(self: *Ranker) void {
        self.allocator.free(self.class);
        self.allocator.free(self.order);
        self.allocator.free(self.scratch);
        self.allocator.free(self.key_start);
        self.allocator.free(self.keys);
    }

    fn keysOf(self: *const Ranker, atom: usize) []u64 {
        return self.keys[self.key_start[atom]..self.key_start[atom + 1]];
    }

    fn lessThan(self: *const Ranker, a: u32, b: u32) bool {
        if (self.class[a] != self.class[b]) return self.class[a] < self.class[b];
        return std.mem.order(u64, self.keysOf(a), self.keysOf(b)) == .lt;
    }

    fn sameCell(self: *const Ranker, a: u32, b: u32) bool {
        return self.class[a] == self.class[b] and std.mem.eql(u64, self.keysOf(a), self.keysOf(b));
    }

    /// Splits classes by neighbourhood until the partition is stable.
    fn refine(self: *Ranker) void {
        const bonds = self.mol.bonds.items;
        while (true) {
            for (0..self.n) |i| {
                const ks = self.keysOf(i);
                for (self.mol.bondsOf(@intCast(i)), 0..) |bi, k| {
                    const nbr = bonds[bi].other(@intCast(i));
                    ks[k] = (@as(u64, self.class[nbr]) << 8) | @intFromEnum(bonds[bi].order);
                }
                std.mem.sort(u64, ks, {}, std.sort.asc(u64));
            }
            for (self.order, 0..) |*o, i| o.* = @intCast(i);
            std.mem.sort(u32, self.order, self, struct {
                fn f(r: *Ranker, a: u32, b: u32) bool {
                    return r.lessThan(a, b);
                }
            }.f);
            var count: u32 = 0;
            for (self.order, 0..) |a, i| {
                if (i > 0 and !self.sameCell(self.order[i - 1], a)) count += 1;
                self.scratch[a] = count;
            }
            const new_count: usize = if (self.n == 0) 0 else count + 1;
            @memcpy(self.class, self.scratch);
            const stable = new_count == self.n_classes;
            self.n_classes = new_count;
            if (stable) return;
        }
    }

    fn initialClasses(self: *Ranker, info: *const RingInfo, use_isotopes: bool) Allocator.Error!void {
        const invs = try self.allocator.alloc(Invariant, self.n);
        defer self.allocator.free(invs);
        for (self.mol.atoms.items, 0..) |a, i| {
            const idx: AtomIdx = @intCast(i);
            invs[i] = .{
                .degree = @intCast(@min(self.mol.degree(idx), 255)),
                .atomic_num = a.atomic_num,
                .isotope = if (use_isotopes) a.isotope else 0,
                .charge = a.formal_charge,
                .total_hs = a.totalHs(),
                .ring_bonds = ring_bonds: {
                    var count: u8 = 0;
                    for (self.mol.bondsOf(idx)) |bi| count +|= @intFromBool(info.isBondInRing(bi));
                    break :ring_bonds count;
                },
                .min_ring = @intCast(@min(info.minAtomRingSize(idx), std.math.maxInt(u16))),
                .aromatic = a.is_aromatic,
                .radicals = a.radical_electrons,
                .atom_map = a.atom_map,
            };
        }
        for (self.order, 0..) |*o, i| o.* = @intCast(i);
        std.mem.sort(u32, self.order, invs, struct {
            fn f(v: []Invariant, a: u32, b: u32) bool {
                return v[a].order(v[b]) == .lt;
            }
        }.f);
        var count: u32 = 0;
        for (self.order, 0..) |a, i| {
            if (i > 0 and invs[self.order[i - 1]].order(invs[a]) != .eq) count += 1;
            self.class[a] = count;
        }
        self.n_classes = 0; // force at least one refinement pass
    }

    /// Adds order-independent stereo descriptors to the classes of centres
    /// that can be resolved, until nothing new resolves.
    fn refineStereo(self: *Ranker) Allocator.Error!void {
        const desc = try self.allocator.alloc(u8, self.n);
        defer self.allocator.free(desc);
        const bond_done = try self.allocator.alloc(bool, self.mol.numBonds());
        defer self.allocator.free(bond_done);
        @memset(desc, 0);
        @memset(bond_done, false);
        const atom_done = try self.allocator.alloc(bool, self.n);
        defer self.allocator.free(atom_done);
        @memset(atom_done, false);

        while (true) {
            var changed = false;
            @memset(desc, 0);
            for (self.mol.atoms.items, 0..) |a, i| {
                if (a.chiral_tag == .none or atom_done[i]) continue;
                const parity = atomParity(self.mol, self.class, @intCast(i)) orelse continue;
                desc[i] = parity;
                atom_done[i] = true;
                changed = true;
            }
            for (self.mol.bonds.items, 0..) |b, i| {
                if (b.stereo == .none or bond_done[i]) continue;
                const d = bondDescriptor(self.mol, self.class, @intCast(i)) orelse continue;
                desc[b.begin] = d;
                desc[b.end] = d;
                bond_done[i] = true;
                changed = true;
            }
            if (!changed) return;
            for (self.class, desc) |*c, d| c.* = c.* * 3 + d;
            self.n_classes = 0;
            self.refine();
        }
    }

    /// True when some stereo mark is not determined by the current classes.
    fn hasUnresolvedStereo(self: *const Ranker) bool {
        for (self.mol.atoms.items, 0..) |a, i| {
            if (a.chiral_tag != .none and atomParity(self.mol, self.class, @intCast(i)) == null) return true;
        }
        for (self.mol.bonds.items, 0..) |b, i| {
            if (b.stereo != .none and bondDescriptor(self.mol, self.class, @intCast(i)) == null) return true;
        }
        return false;
    }

    /// Stereo marks expressed relative to a complete ranking, listed in rank
    /// order. Two rankings of the same molecule related by a symmetry give
    /// the same certificate iff that symmetry preserves the stereo.
    fn certificate(self: *const Ranker, out: []u8) void {
        @memset(out, 0);
        for (self.mol.atoms.items, 0..) |a, i| {
            if (a.chiral_tag == .none) continue;
            out[self.class[i]] = atomParity(self.mol, self.class, @intCast(i)) orelse 0;
        }
        for (self.mol.bonds.items, 0..) |b, i| {
            if (b.stereo == .none) continue;
            const d = bondDescriptor(self.mol, self.class, @intCast(i)) orelse continue;
            out[self.class[b.begin]] = d + 2;
            out[self.class[b.end]] = d + 2;
        }
    }

    /// Splits `target` by moving `chosen` below its other members.
    fn individualize(self: *Ranker, target: u32, chosen: usize) void {
        for (self.class, 0..) |*c, i| {
            const in_target = c.* == target;
            c.* = c.* * 2;
            if (in_target and i != chosen) c.* += 1;
        }
        self.n_classes = 0;
        self.refine();
    }

    fn lowestTiedClass(self: *Ranker) u32 {
        @memset(self.scratch, 0);
        for (self.class) |c| self.scratch[c] += 1;
        var target: u32 = 0;
        while (self.scratch[target] < 2) target += 1;
        return target;
    }

    /// Lowest class containing two neighbours of one centre (or two
    /// substituents of one double-bond end) whose tie leaves a stereo mark
    /// undetermined, or null when every mark is determined.
    fn unresolvedClass(self: *const Ranker) ?u32 {
        var best: ?u32 = null;
        const mol = self.mol;
        for (mol.atoms.items, 0..) |a, i| {
            if (a.chiral_tag == .none) continue;
            if (atomParity(mol, self.class, @intCast(i)) != null) continue;
            self.tiedNeighborClass(@intCast(i), null, &best);
        }
        for (mol.bonds.items, 0..) |b, i| {
            if (b.stereo == .none) continue;
            if (bondDescriptor(mol, self.class, @intCast(i)) != null) continue;
            self.tiedNeighborClass(b.begin, @intCast(i), &best);
            self.tiedNeighborClass(b.end, @intCast(i), &best);
        }
        return best;
    }

    fn tiedNeighborClass(self: *const Ranker, atom: AtomIdx, skip: ?BondIdx, best: *?u32) void {
        const bonds = self.mol.bondsOf(atom);
        for (bonds, 0..) |b1, k| {
            if (skip != null and skip.? == b1) continue;
            const c1 = self.class[self.mol.neighbor(atom, b1)];
            for (bonds[k + 1 ..]) |b2| {
                if (skip != null and skip.? == b2) continue;
                if (self.class[self.mol.neighbor(atom, b2)] != c1) continue;
                if (best.* == null or c1 < best.*.?) best.* = c1;
            }
        }
    }

    const Search = struct {
        best_class: []u32,
        best_cert: []u8,
        cert: []u8,
        have_best: bool = false,
        leaves: usize = 0,
    };

    /// Upper bound on complete rankings examined before falling back to the
    /// first choice at every remaining tie.
    const max_leaves = 4096;

    fn explore(self: *Ranker, search: *Search) Allocator.Error!void {
        if (self.n_classes == self.n) {
            search.leaves += 1;
            self.certificate(search.cert);
            if (!search.have_best or std.mem.order(u8, search.cert, search.best_cert) == .lt) {
                search.have_best = true;
                @memcpy(search.best_cert, search.cert);
                @memcpy(search.best_class, self.class);
            }
            return;
        }
        // Once every mark is determined by the classes, further tie breaking
        // cannot change a parity: finish along a single path. Until then,
        // branch only on a class whose members are what keeps a mark
        // undetermined. Unrelated symmetric groups (tert-butyl, phenyl, a
        // thousand water molecules) then cost nothing.
        //
        // Marks that the last split made determinate are folded into the
        // classes first. Without that, two atoms that differ only in such a
        // mark would still look tied, and breaking that tie blindly would
        // make the result depend on atom order.
        try self.refineStereo();
        if (self.n_classes == self.n) return self.explore(search);
        const target = self.unresolvedClass() orelse {
            self.breakTies();
            return self.explore(search);
        };
        const saved = try self.allocator.dupe(u32, self.class);
        defer self.allocator.free(saved);
        const saved_count = self.n_classes;
        var first = true;
        for (saved, 0..) |c, i| {
            if (c != target) continue;
            if (!first and search.leaves >= max_leaves) break;
            first = false;
            @memcpy(self.class, saved);
            self.n_classes = saved_count;
            self.individualize(target, i);
            try self.explore(search);
        }
    }

    /// Breaks ties so that the stereo certificate is minimal.
    fn breakTiesExhaustive(self: *Ranker, cert_out: ?[]u8) Allocator.Error!void {
        var search: Search = .{
            .best_class = try self.allocator.alloc(u32, self.n),
            .best_cert = &.{},
            .cert = &.{},
        };
        defer self.allocator.free(search.best_class);
        search.best_cert = try self.allocator.alloc(u8, self.n);
        defer self.allocator.free(search.best_cert);
        search.cert = try self.allocator.alloc(u8, self.n);
        defer self.allocator.free(search.cert);
        try self.explore(&search);
        @memcpy(self.class, search.best_class);
        self.n_classes = self.n;
        if (cert_out) |out| @memcpy(out, search.best_cert);
    }

    fn breakTies(self: *Ranker) void {
        while (self.n_classes < self.n) {
            // Lowest class with more than one member; its first atom by index
            // is split off below the rest.
            @memset(self.scratch, 0);
            for (self.class) |c| self.scratch[c] += 1;
            var target: u32 = 0;
            while (self.scratch[target] < 2) target += 1;
            var first = true;
            for (self.class) |*c| {
                const was_target = c.* == target;
                c.* = c.* * 2;
                if (was_target) {
                    if (first) first = false else c.* += 1;
                }
            }
            self.n_classes = 0;
            self.refine();
        }
    }
};

/// Parity of a tetrahedral centre relative to its neighbours sorted by class:
/// 1 or 2, or null when two neighbours share a class.
pub fn atomParity(mol: *const Mol, class: []const u32, atom: AtomIdx) ?u8 {
    const a = mol.atoms.items[atom];
    const bonds = mol.bondsOf(atom);
    if (bonds.len > 4 or bonds.len < 2) return null;
    var nbr_class: [5]i64 = undefined;
    var n: usize = 0;
    for (bonds) |bi| {
        nbr_class[n] = class[mol.neighbor(atom, bi)];
        n += 1;
    }
    // Implicit positions come after the bonds: a hydrogen, then a lone pair
    // (a phosphine PH has both).
    if (n < 4 and a.totalHs() > 0) {
        nbr_class[n] = h_class;
        n += 1;
    }
    if (n < 4) {
        nbr_class[n] = lone_pair_class;
        n += 1;
    }
    if (n != 4) return null;
    var inversions: usize = 0;
    for (0..n) |i| {
        for (i + 1..n) |j| {
            if (nbr_class[i] == nbr_class[j]) return null;
            if (nbr_class[i] > nbr_class[j]) inversions += 1;
        }
    }
    const tag = if (inversions % 2 == 1) a.chiral_tag.flipped() else a.chiral_tag;
    return switch (tag) {
        .none => null,
        .ccw => 1,
        .cw => 2,
    };
}

/// Highest-class substituent on one end of a double bond, or null when the
/// end has two substituents in the same class (so no stereo is possible).
fn pickSubstituent(mol: *const Mol, class: []const u32, atom: AtomIdx, double_bond: BondIdx) ?AtomIdx {
    var best: ?AtomIdx = null;
    var count: usize = 0;
    for (mol.bondsOf(atom)) |bi| {
        if (bi == double_bond) continue;
        const nbr = mol.neighbor(atom, bi);
        count += 1;
        if (best) |cur| {
            if (class[nbr] == class[cur]) return null;
            if (class[nbr] > class[cur]) best = nbr;
        } else best = nbr;
    }
    if (count == 0 or count > 2) return null;
    return best;
}

/// Cis/trans of a stereo double bond relative to the highest-class
/// substituent on each end: 1 for cis, 2 for trans, null when unresolvable.
pub fn bondDescriptor(mol: *const Mol, class: []const u32, bond: BondIdx) ?u8 {
    const b = mol.bonds.items[bond];
    if (b.stereo == .none) return null;
    const x = pickSubstituent(mol, class, b.begin, bond) orelse return null;
    const y = pickSubstituent(mol, class, b.end, bond) orelse return null;
    var cis = b.stereo == .cis;
    if (x != b.stereo_atoms[0]) cis = !cis;
    if (y != b.stereo_atoms[1]) cis = !cis;
    return if (cis) 1 else 2;
}

/// Ranks the atoms of `mol`. Without tie breaking the result labels symmetry
/// classes (equal value = indistinguishable); with tie breaking it is a
/// permutation of 0..n-1. The caller owns the returned slice.
pub fn rankAtoms(allocator: Allocator, mol: *const Mol, info: *const RingInfo, options: Options) Allocator.Error![]u32 {
    var ranker = try Ranker.init(allocator, mol);
    defer ranker.deinit();
    try ranker.initialClasses(info, options.isotopes);
    ranker.refine();
    if (options.stereo) try ranker.refineStereo();
    if (options.break_ties) {
        if (options.stereo and ranker.hasUnresolvedStereo()) {
            try ranker.breakTiesExhaustive(null);
        } else {
            ranker.breakTies();
        }
    }
    return allocator.dupe(u32, ranker.class);
}

/// Canonical description of the molecule's stereo marks: equal for two
/// molecules with the same constitution iff they are the same stereoisomer.
/// The caller owns the returned slice.
pub fn stereoCertificate(allocator: Allocator, mol: *const Mol, info: *const RingInfo) Allocator.Error![]u8 {
    var ranker = try Ranker.init(allocator, mol);
    defer ranker.deinit();
    try ranker.initialClasses(info, true);
    ranker.refine();
    try ranker.refineStereo();
    const cert = try allocator.alloc(u8, ranker.n);
    errdefer allocator.free(cert);
    if (ranker.hasUnresolvedStereo()) {
        try ranker.breakTiesExhaustive(cert);
    } else {
        ranker.breakTies();
        ranker.certificate(cert);
    }
    return cert;
}

const testing = std.testing;
const parseRaw = @import("smiles_parser.zig").parseRaw;
const valence = @import("valence.zig");

fn classesOf(smiles: []const u8, options: Options) ![]u32 {
    var m = try parseRaw(testing.allocator, smiles, null);
    defer m.deinit();
    try valence.update(&m, false, null);
    const info = try m.ringInfo();
    return rankAtoms(testing.allocator, &m, info, options);
}

fn numClasses(smiles: []const u8) !usize {
    const c = try classesOf(smiles, .{ .break_ties = false });
    defer testing.allocator.free(c);
    var max: usize = 0;
    for (c) |v| max = @max(max, v + 1);
    return max;
}

test "symmetry classes" {
    try testing.expectEqual(@as(usize, 1), try numClasses("C1=CC=CC=C1"));
    try testing.expectEqual(@as(usize, 3), try numClasses("CCO"));
    try testing.expectEqual(@as(usize, 2), try numClasses("CC(C)(C)C"));
    try testing.expectEqual(@as(usize, 4), try numClasses("CCCCCCC"));
    try testing.expectEqual(@as(usize, 1), try numClasses("C12C3C4C1C5C2C3C45"));
    // Toluene: methyl, ipso, ortho, meta, para.
    try testing.expectEqual(@as(usize, 5), try numClasses("Cc1ccccc1"));
}

test "ring membership separates cyclopropane from cyclohexane carbons" {
    try testing.expectEqual(@as(usize, 2), try numClasses("C1CCCCC1.C1CC1.C1CC1"));
}

test "tie breaking gives a permutation" {
    const ranks = try classesOf("CC(C)(C)C1=CC=CC=C1", .{});
    defer testing.allocator.free(ranks);
    var seen: [10]bool = @splat(false);
    for (ranks) |r| {
        try testing.expect(!seen[r]);
        seen[r] = true;
    }
}

test "stereo separates otherwise equivalent atoms" {
    // Meso form: the two centres are mirror images of each other, so they
    // are distinguishable once configuration counts.
    const meso = try classesOf("F[C@H](Cl)C[C@@H](F)Cl", .{ .break_ties = false });
    defer testing.allocator.free(meso);
    try testing.expect(meso[1] != meso[4]);
    // Chiral form: a twofold axis swaps the two centres.
    const chiral = try classesOf("F[C@H](Cl)C[C@H](F)Cl", .{ .break_ties = false });
    defer testing.allocator.free(chiral);
    try testing.expect(chiral[1] == chiral[4]);
    // Without stereo both forms look the same.
    const flat = try classesOf("F[C@H](Cl)C[C@@H](F)Cl", .{ .break_ties = false, .stereo = false });
    defer testing.allocator.free(flat);
    try testing.expect(flat[1] == flat[4]);
}
