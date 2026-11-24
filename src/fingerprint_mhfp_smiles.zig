//! RDKit's canonical SMILES of the small fragments MHFP hashes: a port of
//! `Canon::rankMolAtoms` (`new_canon.h`, `new_canon.cpp`, `hanoiSort.h`),
//! the canonical traversal of `Canon::canonicalizeFragment` (`Canon.cpp`)
//! and the atom and bond writers of `SmilesWrite.cpp`, restricted to what
//! those fragments need.
//!
//! zchem's own canonical SMILES differ from RDKit's (see "Canonical SMILES
//! strings differ" in `docs/rdkit-differences.md`), and MHFP hashes the
//! strings themselves, so the fingerprint can only agree with RDKit's if
//! the strings are RDKit's, character for character. This module exists
//! for that and nothing else; it is not a general SMILES writer.
//!
//! Double-bond marks are written as `/` and `\` (`canonicalizeDoubleBonds`)
//! for fragments whose atoms have at most two neighbours, which covers the
//! ring fragments, the only isomeric shingles MHFP writes. Not ported:
//! chiral tags (MHFP writes its atom environments without stereo, and ring
//! fragments lose their tetrahedral marks to RDKit's stereo clean-up), the
//! clean-up of conflicting and redundant bond directions around atoms with
//! three neighbours, Kekule output, random output, atom and bond symbols
//! and enhanced stereo.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const element = @import("element.zig");
const valence = @import("valence.zig");
const fingerprint = @import("fingerprint.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;
const BondIdx = mol_mod.BondIdx;
const BondDir = mol_mod.BondDir;

/// RDKit's `Bond::BondType` number of a bond (aromatic bonds as AROMATIC).
fn bondType(b: mol_mod.Bond) u32 {
    return if (b.is_aromatic or b.order == .aromatic) 12 else fingerprint.bondInvariant(b.order);
}

// ---------------------------------------------------------------------------
// Canonical ranking (new_canon).

const BondHolder = struct {
    bond_type: u32,
    /// `Bond::BondStereo` when ranking with chirality: 2 Z, 3 E, else 0.
    /// RDKit then also compares E and Z directly (`compareStereo`), which
    /// adds nothing to this.
    stereo: u32 = 0,
    nbr_sym_class: u32 = 0,
    nbr_idx: u32,

    fn compare(x: BondHolder, y: BondHolder) i64 {
        if (x.bond_type < y.bond_type) return -1;
        if (x.bond_type > y.bond_type) return 1;
        if (x.stereo < y.stereo) return -1;
        if (x.stereo > y.stereo) return 1;
        return @as(i64, x.nbr_sym_class) - @as(i64, y.nbr_sym_class);
    }

    fn greater(_: void, a: BondHolder, b: BondHolder) bool {
        return compare(a, b) > 0;
    }
};

const CanonAtom = struct {
    index: i32,
    degree: u32,
    total_hs: u32,
    atomic_num: u32,
    isotope: u32,
    charge: i32,
    atom_map: u32,
    in_ring: bool,
    chiral_tag: mol_mod.ChiralTag = .none,
    nbr_ids: []u32,
    bonds: []BondHolder,
    neighbor_num: std.ArrayList(i32) = .empty,
    revisited: std.ArrayList(i32) = .empty,
};

fn lessSlices(a: []const i32, b: []const i32) i32 {
    return switch (std.mem.order(i32, a, b)) {
        .lt => -1,
        .gt => 1,
        .eq => 0,
    };
}

/// Parity of the permutation that turns `probe` into `ref`
/// (`countSwapsToInterconvert`, modulo 2); both hold the same values.
fn oddSwaps(ref: []const u32, probe: []u32) bool {
    var swaps: usize = 0;
    for (ref, 0..) |r, k| {
        if (probe[k] == r) continue;
        const at = std.mem.indexOfScalarPos(u32, probe, k, r).?;
        std.mem.swap(u32, &probe[k], &probe[at]);
        swaps += 1;
    }
    return swaps % 2 == 1;
}

const Ranker = struct {
    atoms: []CanonAtom,
    use_isotopes: bool,
    use_chirality: bool = false,
    mode: enum { plain, symmetry, chirality } = .plain,
    use_nbrs: bool = false,

    /// `getChiralRank`: 0 without a usable tag, else 1 or 2 by the tag and
    /// the parity of the neighbours' current classes.
    fn chiralRank(self: *const Ranker, i: usize) u32 {
        const a = &self.atoms[i];
        if (a.chiral_tag == .none) return 0;
        var perm: [16]u32 = undefined;
        if (a.nbr_ids.len > perm.len) return 0;
        for (a.nbr_ids, 0..) |nb, k| {
            const rank: u32 = @intCast(self.atoms[nb].index);
            if (std.mem.indexOfScalar(u32, perm[0..k], rank) != null) return 0;
            perm[k] = rank;
        }
        const n = a.nbr_ids.len;
        var sorted: [16]u32 = undefined;
        @memcpy(sorted[0..n], perm[0..n]);
        std.mem.sort(u32, sorted[0..n], {}, std.sort.asc(u32));
        var res: u32 = if (a.chiral_tag == .cw) 2 else 1;
        if (oddSwaps(sorted[0..n], perm[0..n])) res = 3 - res;
        return res;
    }

    /// `updateAtomNeighborNumSwaps`, compared pairwise as RDKit's special
    /// chirality functor does.
    fn compareSwaps(self: *Ranker, i: usize, j: usize) i32 {
        var si: [16][2]u32 = undefined;
        var sj: [16][2]u32 = undefined;
        const ni = self.neighborSwaps(i, &si);
        const nj = self.neighborSwaps(j, &sj);
        for (0..@min(ni, nj)) |k| {
            if (si[k][1] != sj[k][1]) return if (si[k][1] < sj[k][1]) -1 else 1;
        }
        return 0;
    }

    fn neighborSwaps(self: *Ranker, idx: usize, out: *[16][2]u32) usize {
        const atom = &self.atoms[idx];
        var n: usize = 0;
        for (atom.bonds) |b| {
            if (n == out.len) break;
            const nbr = &self.atoms[b.nbr_idx];
            var value: u32 = 0;
            if (atom.in_ring and nbr.chiral_tag != .none and nbr.nbr_ids.len <= 16) {
                var too_many = false;
                var seen: [16]i32 = undefined;
                var n_seen: usize = 0;
                for (nbr.nbr_ids) |nn| {
                    if (nn == idx) continue;
                    const cls = self.atoms[nn].index;
                    if (std.mem.indexOfScalar(i32, seen[0..n_seen], cls) != null) too_many = true else {
                        seen[n_seen] = cls;
                        n_seen += 1;
                    }
                }
                if (!too_many) {
                    var probe: [16]u32 = undefined;
                    probe[0] = @intCast(idx);
                    var k: usize = 1;
                    for (nbr.bonds) |nb| {
                        if (nb.nbr_idx != idx) {
                            probe[k] = nb.nbr_idx;
                            k += 1;
                        }
                    }
                    const odd = oddSwaps(nbr.nbr_ids, probe[0..k]);
                    value = if ((nbr.chiral_tag == .cw) == odd) 2 else 1;
                }
            }
            out[n] = .{ b.nbr_sym_class, value };
            n += 1;
        }
        const lt = struct {
            fn f(_: void, x: [2]u32, y: [2]u32) bool {
                return x[0] < y[0] or (x[0] == y[0] and x[1] < y[1]);
            }
        }.f;
        std.mem.sort([2]u32, out[0..n], {}, lt);
        return n;
    }

    fn updateNeighborIndex(self: *Ranker, i: usize) void {
        const bonds = self.atoms[i].bonds;
        for (bonds) |*b| b.nbr_sym_class = @intCast(self.atoms[b.nbr_idx].index);
        // Insertion sort, descending (`updateAtomNeighborIndexImpl`).
        var k: usize = 1;
        while (k < bonds.len) : (k += 1) {
            if (!BondHolder.greater({}, bonds[k], bonds[k - 1])) continue;
            const value = bonds[k];
            var j = k;
            while (true) {
                bonds[j] = bonds[j - 1];
                j -= 1;
                if (j == 0 or !BondHolder.greater({}, value, bonds[j - 1])) break;
            }
            bonds[j] = value;
        }
    }

    fn compareBonds(self: *Ranker, i: usize, j: usize) i32 {
        self.updateNeighborIndex(i);
        self.updateNeighborIndex(j);
        const bi = self.atoms[i].bonds;
        const bj = self.atoms[j].bonds;
        for (0..@min(bi.len, bj.len)) |k| {
            const c = BondHolder.compare(bi[k], bj[k]);
            if (c != 0) return if (c < 0) -1 else 1;
        }
        if (bi.len < bj.len) return -1;
        if (bi.len > bj.len) return 1;
        return 0;
    }

    fn basecomp(self: *const Ranker, i: usize, j: usize) i32 {
        const a = &self.atoms[i];
        const b = &self.atoms[j];
        if (a.index != b.index) return if (a.index < b.index) -1 else 1;
        if (a.atom_map != b.atom_map) return if (a.atom_map < b.atom_map) -1 else 1;
        if (a.degree != b.degree) return if (a.degree < b.degree) -1 else 1;
        if (a.atomic_num != b.atomic_num) return if (a.atomic_num < b.atomic_num) -1 else 1;
        if (self.use_isotopes and a.isotope != b.isotope) return if (a.isotope < b.isotope) -1 else 1;
        if (a.total_hs != b.total_hs) return if (a.total_hs < b.total_hs) -1 else 1;
        // RDKit compares charges as unsigned numbers: -1 above +1.
        const ca: u32 = @bitCast(a.charge);
        const cb: u32 = @bitCast(b.charge);
        if (ca != cb) return if (ca < cb) -1 else 1;
        if (self.use_chirality) {
            const ti: u32 = @intFromBool(a.chiral_tag != .none);
            const tj: u32 = @intFromBool(b.chiral_tag != .none);
            if (ti != tj) return if (ti < tj) -1 else 1;
            if (ti != 0) {
                const ri = self.chiralRank(i);
                const rj = self.chiralRank(j);
                if (ri != rj) return if (ri < rj) -1 else 1;
            }
        }
        return 0;
    }

    fn compare(self: *Ranker, i_: i32, j_: i32) i32 {
        const i: usize = @intCast(i_);
        const j: usize = @intCast(j_);
        if (self.mode == .chirality) {
            self.updateNeighborIndex(i);
            self.updateNeighborIndex(j);
            const bi = self.atoms[i].bonds;
            const bj = self.atoms[j].bonds;
            for (0..@min(bi.len, bj.len)) |k| {
                const c = BondHolder.compare(bi[k], bj[k]);
                if (c != 0) return if (c < 0) -1 else 1;
            }
            return self.compareSwaps(i, j);
        }
        if (self.mode == .symmetry) {
            const c = lessSlices(self.atoms[i].neighbor_num.items, self.atoms[j].neighbor_num.items);
            if (c != 0) return c;
            const r = lessSlices(self.atoms[i].revisited.items, self.atoms[j].revisited.items);
            if (r != 0) return r;
            return self.compareBonds(i, j);
        }
        const v = self.basecomp(i, j);
        if (v != 0) return v;
        if (self.use_nbrs) return self.compareBonds(i, j);
        return 0;
    }
};

/// `RDKit::detail::hanoi`: a merge sort that groups equal elements and
/// records the size of each group in `count` (at its first element).
fn hanoi(base: [*]i32, nel: usize, temp: [*]i32, count: []i32, changed: []i32, r: *Ranker) bool {
    if (nel == 1) {
        count[@intCast(base[0])] = 1;
        return false;
    } else if (nel == 2) {
        const n1 = base[0];
        const n2 = base[1];
        const stat = if (changed[@intCast(n1)] != 0 or changed[@intCast(n2)] != 0) r.compare(n1, n2) else 0;
        if (stat == 0) {
            count[@intCast(n1)] = 2;
            count[@intCast(n2)] = 0;
        } else if (stat < 0) {
            count[@intCast(n1)] = 1;
            count[@intCast(n2)] = 1;
        } else {
            count[@intCast(n1)] = 1;
            count[@intCast(n2)] = 1;
            base[0] = n2;
            base[1] = n1;
        }
        return false;
    }
    var n1 = nel / 2;
    var n2 = nel - n1;
    const b1 = base;
    const t1 = temp;
    const b2 = base + n1;
    const t2 = temp + n1;
    var s1: [*]i32 = undefined;
    var s2: [*]i32 = undefined;
    var ptr: [*]i32 = undefined;
    var result: bool = undefined;
    if (hanoi(b1, n1, t1, count, changed, r)) {
        s2 = if (hanoi(b2, n2, t2, count, changed, r)) t2 else b2;
        result = false;
        ptr = base;
        s1 = t1;
    } else {
        s2 = if (hanoi(b2, n2, t2, count, changed, r)) t2 else b2;
        result = true;
        ptr = temp;
        s1 = b1;
    }
    while (true) {
        const stat = if (changed[@intCast(s1[0])] != 0 or changed[@intCast(s2[0])] != 0) r.compare(s1[0], s2[0]) else 0;
        const len1: usize = @intCast(count[@intCast(s1[0])]);
        const len2: usize = @intCast(count[@intCast(s2[0])]);
        if (stat == 0) {
            count[@intCast(s1[0])] = @intCast(len1 + len2);
            count[@intCast(s2[0])] = 0;
            std.mem.copyForwards(i32, ptr[0..len1], s1[0..len1]);
            ptr += len1;
            n1 -= len1;
            if (n1 == 0) {
                if (ptr != s2) std.mem.copyForwards(i32, ptr[0..n2], s2[0..n2]);
                return result;
            }
            s1 += len1;
            std.mem.copyForwards(i32, ptr[0..len2], s2[0..len2]);
            ptr += len2;
            n2 -= len2;
            if (n2 == 0) {
                std.mem.copyForwards(i32, ptr[0..n1], s1[0..n1]);
                return result;
            }
            s2 += len2;
        } else if (stat < 0) {
            std.mem.copyForwards(i32, ptr[0..len1], s1[0..len1]);
            ptr += len1;
            n1 -= len1;
            if (n1 == 0) {
                if (ptr != s2) std.mem.copyForwards(i32, ptr[0..n2], s2[0..n2]);
                return result;
            }
            s1 += len1;
        } else {
            std.mem.copyForwards(i32, ptr[0..len2], s2[0..len2]);
            ptr += len2;
            n2 -= len2;
            if (n2 == 0) {
                std.mem.copyForwards(i32, ptr[0..n1], s1[0..n1]);
                return result;
            }
            s2 += len2;
        }
    }
}

const Partitions = struct {
    order: []i32,
    count: []i32,
    next: []i32,
    changed: []i32,
    touched: []u8,
    temp: []i32,
    activeset: i32 = -1,

    fn createSingle(self: *Partitions, atoms: []CanonAtom) void {
        for (atoms, 0..) |*a, i| {
            a.index = 0;
            self.order[i] = @intCast(i);
            self.count[i] = 0;
        }
        self.count[0] = @intCast(atoms.len);
    }

    fn activate(self: *Partitions) void {
        const n = self.order.len;
        self.activeset = -1;
        @memset(self.next, -2);
        var i: usize = 0;
        while (true) {
            const j: usize = @intCast(self.order[i]);
            if (self.count[j] > 1) {
                self.next[j] = self.activeset;
                self.activeset = @intCast(j);
                i += @intCast(self.count[j]);
            } else i += 1;
            if (i >= n) break;
        }
        for (self.order) |j| self.changed[@intCast(j)] = 1;
    }

    fn refine(self: *Partitions, atoms: []CanonAtom, r: *Ranker) void {
        while (self.activeset != -1) {
            var partition: usize = @intCast(self.activeset);
            self.activeset = self.next[partition];
            self.next[partition] = -2;
            const len: usize = @intCast(self.count[partition]);
            const offset: usize = @intCast(atoms[partition].index);
            const start = self.order[offset..][0..len];
            if (hanoi(start.ptr, len, self.temp.ptr, self.count, self.changed, r)) {
                @memcpy(start, self.temp[0..len]);
            }
            for (start) |k| self.changed[@intCast(k)] = 0;

            var index: usize = @intCast(start[0]);
            var symclass: i32 = 0;
            var i: usize = @intCast(self.count[index]);
            while (i < len) : (i += 1) {
                index = @intCast(start[i]);
                if (self.count[index] != 0) symclass = @intCast(offset + i);
                atoms[index].index = symclass;
                for (atoms[index].nbr_ids) |nb| self.changed[nb] = 1;
            }

            index = @intCast(start[0]);
            i = @intCast(self.count[index]);
            while (i < len) : (i += 1) {
                index = @intCast(start[i]);
                for (atoms[index].nbr_ids) |nb| self.touched[@intCast(atoms[nb].index)] = 1;
            }
            for (0..atoms.len) |ii| {
                if (self.touched[ii] == 0) continue;
                partition = @intCast(self.order[ii]);
                if (self.count[partition] > 1 and self.next[partition] == -2) {
                    self.next[partition] = self.activeset;
                    self.activeset = @intCast(partition);
                }
                self.touched[ii] = 0;
            }
        }
    }

    fn breakTies(self: *Partitions, atoms: []CanonAtom, r: *Ranker) void {
        const n = atoms.len;
        var i: usize = 0;
        while (i < n) : (i +%= 1) {
            const partition: usize = @intCast(self.order[i]);
            const old_part = atoms[partition].index;
            while (self.count[partition] > 1) {
                const len: usize = @intCast(self.count[partition]);
                const offset: usize = @as(usize, @intCast(atoms[partition].index)) + len - 1;
                const index: usize = @intCast(self.order[offset]);
                atoms[index].index = @intCast(offset);
                self.count[partition] = @intCast(len - 1);
                self.count[index] = 1;
                if (atoms[index].degree < 1) continue;
                for (atoms[index].nbr_ids) |nb| {
                    self.touched[@intCast(atoms[nb].index)] = 1;
                    self.changed[nb] = 1;
                }
                for (0..n) |ii| {
                    if (self.touched[ii] == 0) continue;
                    const npart: usize = @intCast(self.order[ii]);
                    if (self.count[npart] > 1 and self.next[npart] == -2) {
                        self.next[npart] = self.activeset;
                        self.activeset = @intCast(npart);
                    }
                    self.touched[ii] = 0;
                }
                self.refine(atoms, r);
            }
            if (atoms[partition].index != old_part) {
                // RDKit's `i -= 1` on an unsigned counter: look at this
                // position again.
                i -%= 1;
            }
        }
    }
};

/// `compareRingAtomsConcerningNumNeighbors`.
fn ringNeighborhoods(arena: Allocator, atoms: []CanonAtom) Allocator.Error!void {
    const n = atoms.len;
    const visited = try arena.alloc(u8, n);
    const last_level = try arena.alloc(u8, n);
    const current_level = try arena.alloc(u8, n);
    const revisited = try arena.alloc(i32, n);
    @memset(current_level, 0);
    @memset(revisited, 0);
    var modified: std.ArrayList(usize) = .empty;
    var next_level: std.ArrayList(usize) = .empty;
    var queue: std.ArrayList(usize) = .empty;
    for (0..n) |idx| {
        if (!atoms[idx].in_ring) continue;
        @memset(visited, 0);
        @memset(last_level, 0);
        queue.clearRetainingCapacity();
        try queue.append(arena, idx);
        var head: usize = 0;
        while (head < queue.items.len) {
            var level_count: i32 = 0;
            next_level.clearRetainingCapacity();
            while (head < queue.items.len) {
                const nidx = queue.items[head];
                head += 1;
                if (!atoms[nidx].in_ring) continue;
                last_level[nidx] = 1;
                visited[nidx] = 1;
                for (atoms[nidx].nbr_ids) |j| {
                    if (visited[j] != 0) continue;
                    current_level[j] = 1;
                    level_count += 1;
                    visited[j] = 1;
                    try next_level.append(arena, j);
                }
            }
            for (next_level.items) |i| {
                for (atoms[i].nbr_ids) |j| {
                    if (current_level[j] != 0 or last_level[j] != 0) {
                        if (revisited[j] == 0) try modified.append(arena, j);
                        revisited[j] += 1;
                    }
                }
            }
            @memset(last_level, 0);
            for (next_level.items) |i| {
                last_level[i] = 1;
                current_level[i] = 0;
            }
            var tmp: std.ArrayList(i32) = .empty;
            for (modified.items) |i| try tmp.append(arena, revisited[i]);
            std.mem.sort(i32, tmp.items, {}, std.sort.asc(i32));
            try tmp.append(arena, -1);
            try atoms[idx].revisited.appendSlice(arena, tmp.items);
            for (modified.items) |i| revisited[i] = 0;
            modified.clearRetainingCapacity();
            try atoms[idx].neighbor_num.append(arena, level_count);
            try atoms[idx].neighbor_num.append(arena, -1);
            try queue.appendSlice(arena, next_level.items);
        }
    }
}

/// Canonical ranks of the atoms of a molecule whose valences are up to
/// date (`Canon::rankMolAtoms` with ties broken, chirality left out). `ring_count[i]` is the number of rings
/// through atom i.
pub const Chirality = struct {
    /// Per bond: RDKit's legacy E/Z label as `Bond::BondStereo` (2 Z, 3 E),
    /// 0 for none.
    bond_stereo: []const u8,
};

pub fn rankAtoms(arena: Allocator, frag: *const Mol, ring_count: []const u16, use_isotopes: bool, chirality: ?Chirality) Allocator.Error![]u32 {
    const n = frag.numAtoms();
    const atoms = try arena.alloc(CanonAtom, n);
    for (atoms, 0..) |*ca, i| {
        const idx: AtomIdx = @intCast(i);
        const a = frag.atoms.items[i];
        const bonds = frag.bondsOf(idx);
        const nbr_ids = try arena.alloc(u32, bonds.len);
        const holders = try arena.alloc(BondHolder, bonds.len);
        for (bonds, nbr_ids, holders) |bi, *nb, *h| {
            const other = frag.neighbor(idx, bi);
            nb.* = other;
            h.* = .{
                .bond_type = bondType(frag.bonds.items[bi]),
                .stereo = if (chirality) |c| c.bond_stereo[bi] else 0,
                .nbr_idx = other,
            };
        }
        std.mem.sort(BondHolder, holders, {}, BondHolder.greater);
        ca.* = .{
            .index = @intCast(i),
            .degree = @intCast(bonds.len),
            .total_hs = a.totalHs(),
            .atomic_num = a.atomic_num,
            .isotope = a.isotope,
            .charge = a.formal_charge,
            .atom_map = a.atom_map,
            .in_ring = ring_count[i] > 0,
            .chiral_tag = if (chirality != null) a.chiral_tag else .none,
            .nbr_ids = nbr_ids,
            .bonds = holders,
        };
    }
    var parts: Partitions = .{
        .order = try arena.alloc(i32, n),
        .count = try arena.alloc(i32, n),
        .next = try arena.alloc(i32, n),
        .changed = try arena.alloc(i32, n),
        .touched = try arena.alloc(u8, n),
        .temp = try arena.alloc(i32, n),
    };
    @memset(parts.changed, 1);
    @memset(parts.touched, 0);
    var ranker: Ranker = .{ .atoms = atoms, .use_isotopes = use_isotopes, .use_chirality = chirality != null };
    parts.createSingle(atoms);
    ranker.use_nbrs = true;
    parts.activate();
    parts.refine(atoms, &ranker);

    var ties = false;
    for (parts.count) |c| ties = ties or c == 0;
    if (chirality != null and ties) {
        var special: Ranker = .{ .atoms = atoms, .use_isotopes = use_isotopes, .mode = .chirality };
        parts.activate();
        parts.refine(atoms, &special);
    }
    ties = false;
    var sym_ring_atoms: usize = 0;
    var ring_atoms: usize = 0;
    var branching = false;
    for (0..n) |i| {
        const o: usize = @intCast(parts.order[i]);
        if (ring_count[o] > 0) {
            if (parts.count[o] > 2) sym_ring_atoms += @intCast(parts.count[o]);
            ring_atoms += 1;
            if (ring_count[o] > 1 and parts.count[o] > 1) branching = true;
        }
        if (parts.count[i] == 0) ties = true;
    }
    if (ties and ring_atoms > 0 and @as(f32, @floatFromInt(sym_ring_atoms)) / @as(f32, @floatFromInt(ring_atoms)) > 0.5 and branching) {
        try ringNeighborhoods(arena, atoms);
        var special: Ranker = .{ .atoms = atoms, .use_isotopes = use_isotopes, .mode = .symmetry };
        parts.activate();
        parts.refine(atoms, &special);
    }
    parts.breakTies(atoms, &ranker);

    const ranks = try arena.alloc(u32, n);
    for (parts.order) |o| ranks[@intCast(o)] = @intCast(atoms[@intCast(o)].index);
    return ranks;
}

// ---------------------------------------------------------------------------
// Canonical traversal (Canon.cpp).

const max_natoms: i64 = 5000;
const max_bondtype: i64 = 32;

const Color = enum { white, grey, black };

const Possible = struct { rank: i64, atom: AtomIdx, bond: BondIdx };

fn lessPossible(_: void, a: Possible, b: Possible) bool {
    return a.rank < b.rank;
}

const StackElem = union(enum) {
    atom: AtomIdx,
    /// The bond and the atom written to its left.
    bond: struct { bond: BondIdx, left: AtomIdx },
    ring: u32,
    branch_open,
    branch_close,
};

const Traversal = struct {
    arena: Allocator,
    frag: *const Mol,
    ranks: []const u32,
    bond_in_ring: []const bool,
    colors: []Color,
    ring_closures: []std.ArrayList(BondIdx),
    /// `_TraversalRingClosureBond`: the ring number a bond opened, 0 if none.
    closure_number: []u32,
    cycles_available: []bool,
    stack: std.ArrayList(StackElem) = .empty,

    fn possibleRank(self: *const Traversal, other: AtomIdx, bi: BondIdx, grey_first: bool) i64 {
        var rank: i64 = self.ranks[other];
        const bt: i64 = bondType(self.frag.bonds.items[bi]);
        if (grey_first and self.colors[other] == .grey) {
            rank -= (max_bondtype + 1) * max_natoms * max_natoms;
            rank += (max_bondtype - bt) * max_natoms;
        } else if (self.bond_in_ring[bi]) {
            rank += (max_bondtype - bt) * max_natoms * max_natoms;
        }
        return rank;
    }

    fn findCycles(self: *Traversal, atom: AtomIdx, in_bond: ?BondIdx) Allocator.Error!void {
        self.colors[atom] = .grey;
        var possibles: std.ArrayList(Possible) = .empty;
        for (self.frag.bondsOf(atom)) |bi| {
            if (in_bond != null and bi == in_bond.?) continue;
            const other = self.frag.neighbor(atom, bi);
            try possibles.append(self.arena, .{ .rank = self.possibleRank(other, bi, true), .atom = other, .bond = bi });
        }
        std.mem.sort(Possible, possibles.items, {}, lessPossible);
        for (possibles.items) |p| {
            switch (self.colors[p.atom]) {
                .white => try self.findCycles(p.atom, p.bond),
                .grey => {
                    try self.ring_closures[p.atom].append(self.arena, p.bond);
                    try self.ring_closures[atom].append(self.arena, p.bond);
                },
                .black => {},
            }
        }
        self.colors[atom] = .black;
    }

    fn buildStack(self: *Traversal, atom: AtomIdx, in_bond: ?BondIdx) Allocator.Error!void {
        const frag = self.frag;
        const seen = try self.arena.alloc(bool, frag.numAtoms());
        @memset(seen, false);
        seen[atom] = true;
        try self.stack.append(self.arena, .{ .atom = atom });
        self.colors[atom] = .grey;

        var closed: std.ArrayList(u32) = .empty;
        for (self.ring_closures[atom].items) |bi| {
            seen[frag.neighbor(atom, bi)] = true;
            const number = self.closure_number[bi];
            if (number != 0) {
                try self.stack.append(self.arena, .{ .bond = .{ .bond = bi, .left = atom } });
                try self.stack.append(self.arena, .{ .ring = number });
                try closed.append(self.arena, number - 1);
            } else {
                const lowest = std.mem.indexOfScalar(bool, self.cycles_available, true).?;
                self.cycles_available[lowest] = false;
                self.closure_number[bi] = @intCast(lowest + 1);
                try self.stack.append(self.arena, .{ .ring = @intCast(lowest + 1) });
            }
        }
        for (closed.items) |c| self.cycles_available[c] = true;

        var possibles: std.ArrayList(Possible) = .empty;
        for (frag.bondsOf(atom)) |bi| {
            if (in_bond != null and bi == in_bond.?) continue;
            const other = frag.neighbor(atom, bi);
            if (self.colors[other] != .white or seen[other]) continue;
            try possibles.append(self.arena, .{ .rank = self.possibleRank(other, bi, false), .atom = other, .bond = bi });
        }
        std.mem.sort(Possible, possibles.items, {}, lessPossible);
        for (possibles.items, 0..) |p, k| {
            if (self.colors[p.atom] != .white) continue;
            const branch = k + 1 != possibles.items.len;
            if (branch) try self.stack.append(self.arena, .branch_open);
            try self.stack.append(self.arena, .{ .bond = .{ .bond = p.bond, .left = atom } });
            try self.buildStack(p.atom, p.bond);
            if (branch) try self.stack.append(self.arena, .branch_close);
        }
        self.colors[atom] = .black;
    }
};

// ---------------------------------------------------------------------------
// Double-bond directions (`Canon::canonicalizeDoubleBonds`).

fn flipDir(dir: BondDir) BondDir {
    return switch (dir) {
        .none => .none,
        .up => .down,
        .down => .up,
    };
}

/// `isCanonicalizableStereoDoubleBond`.
fn isStereoDouble(frag: *const Mol, st: []const mol_mod.BondStereo, bi: BondIdx) bool {
    return bondType(frag.bonds.items[bi]) == 2 and st[bi] != .none;
}

/// `canHaveDirection` (single and aromatic bonds); `canSetDoubleBondStereo`
/// adds dative bonds.
fn canHaveDirection(frag: *const Mol, bi: BondIdx, dative: bool) bool {
    const bt = bondType(frag.bonds.items[bi]);
    return bt == 1 or bt == 12 or (dative and bt == 17);
}

/// Whether `write` writes the marks of `frag`: some double bond has one, and
/// no atom has more than two neighbours. With three, RDKit's clean-up of
/// conflicting and redundant directions (`removeUnwantedBondDirSpecs`,
/// `removeRedundantBondDirSpecs`) comes into play; it is not ported. In a
/// ring or a chain no atom carries two directions, and those passes change
/// nothing.
fn hasWritableStereo(frag: *const Mol) bool {
    var any = false;
    for (frag.bonds.items) |b| any = any or (b.order == .double and b.stereo != .none);
    if (!any) return false;
    for (0..frag.numAtoms()) |i| {
        if (frag.degree(@intCast(i)) > 2) return false;
    }
    return true;
}

const DirState = struct {
    frag: *const Mol,
    /// Cis/trans of each double bond relative to its `stereo_atoms`.
    st: []mol_mod.BondStereo,
    atom_visit: []u32,
    bond_visit: []u32,
    /// `_TraversalRingClosureBond`.
    closure: []bool,
    dirs: []BondDir,
    bond_counts: []i8,
    atom_counts: []i8,

    fn isStereoAtom(self: *const DirState, dbl: BondIdx, atom: AtomIdx) bool {
        const sa = self.frag.bonds.items[dbl].stereo_atoms;
        return sa[0] == atom or sa[1] == atom;
    }

    /// `setDirectionFromNeighboringBond`.
    fn setFromNeighbor(self: *DirState, source: BondIdx, source_flipped: bool, target: BondIdx, target_flipped: bool) void {
        var dir = self.dirs[source];
        if (source_flipped == target_flipped) dir = flipDir(dir);
        self.dirs[target] = dir;
    }

    /// `getReferenceDirection`.
    fn referenceDirection(self: *const DirState, dbl: BondIdx, ref_atom: AtomIdx, target_atom: AtomIdx, ref_bond: BondIdx, ref_flipped: bool, target_bond: BondIdx, target_flipped: bool) BondDir {
        const frag = self.frag;
        var dir = self.dirs[ref_bond];
        if (self.st[dbl] == .cis) dir = flipDir(dir);
        std.debug.assert(dir != .none);
        if (frag.degree(ref_atom) == 3 and !self.isStereoAtom(dbl, frag.neighbor(ref_atom, ref_bond))) dir = flipDir(dir);
        if (frag.degree(target_atom) == 3 and !self.isStereoAtom(dbl, frag.neighbor(target_atom, target_bond))) dir = flipDir(dir);
        if (ref_flipped != target_flipped) dir = flipDir(dir);
        return dir;
    }

    const Ends = struct { first: ?BondIdx = null, second: ?BondIdx = null, dir_set: bool = false };

    fn neighborBonds(self: *const DirState, atom: AtomIdx, dbl: BondIdx) Ends {
        var e: Ends = .{};
        var first_visit: u32 = undefined;
        for (self.frag.bondsOf(atom)) |bi| {
            if (bi == dbl or !canHaveDirection(self.frag, bi, true)) continue;
            if (self.bond_counts[bi] > 0) e.dir_set = true;
            if (e.first == null or self.bond_visit[bi] < first_visit) {
                if (e.first) |f| e.second = f;
                e.first = bi;
                first_visit = self.bond_visit[bi];
            } else e.second = bi;
        }
        return e;
    }

    /// Whether the anchor of `bi` at `atom` is written after `atom` (for the
    /// first end of the double bond) or before it (for the second end).
    fn flipped(self: *const DirState, atom: AtomIdx, bi: ?BondIdx, first_end: bool) bool {
        const b = bi orelse return false;
        const anchor = self.frag.neighbor(atom, b);
        const after = if (first_end)
            self.atom_visit[atom] < self.atom_visit[anchor]
        else
            self.atom_visit[anchor] < self.atom_visit[atom];
        return after != self.closure[b];
    }

    fn count(self: *DirState, bi: BondIdx, atom: AtomIdx, by: i8) void {
        self.bond_counts[bi] += 1;
        self.atom_counts[atom] += by;
    }

    /// `canonicalizeDoubleBond`. The conflict checks of the branch where
    /// both ends are already set only log RDKit warnings and adjust counts
    /// for the clean-up passes; they are left out.
    fn canonicalize(self: *DirState, dbl: BondIdx) void {
        const frag = self.frag;
        const b = frag.bonds.items[dbl];
        var atom1 = b.begin;
        var atom2 = b.end;
        const d1 = frag.degree(atom1);
        const d2 = frag.degree(atom2);
        if ((d1 != 2 and d1 != 3) or (d2 != 2 and d2 != 3)) return;
        if (self.atom_visit[b.begin] >= self.atom_visit[b.end]) std.mem.swap(AtomIdx, &atom1, &atom2);

        const e1 = self.neighborBonds(atom1, dbl);
        const e2 = self.neighborBonds(atom2, dbl);
        const first1 = e1.first orelse return;
        const first2 = e2.first orelse return;
        const f1 = self.flipped(atom1, first1, true);
        const s1 = self.flipped(atom1, e1.second, true);
        const f2 = self.flipped(atom2, first2, false);
        const s2 = self.flipped(atom2, e2.second, false);

        if (e1.dir_set and e2.dir_set) {
            if (e1.second) |second| {
                if (self.bond_counts[first1] == 0) {
                    self.setFromNeighbor(second, s1, first1, f1);
                } else if (self.bond_counts[second] == 0) {
                    self.setFromNeighbor(first1, f1, second, s1);
                }
                self.count(second, atom1, 1);
            }
            self.count(first1, atom1, 1);
            if (e2.second) |second| {
                if (self.bond_counts[first2] == 0) {
                    self.setFromNeighbor(second, s2, first2, f2);
                } else if (self.bond_counts[second] == 0) {
                    self.setFromNeighbor(first2, f2, second, s2);
                }
                self.count(second, atom2, 1);
            }
            self.count(first2, atom2, 1);
            return;
        }

        var from_atom1 = true;
        var control1 = first1;
        var control2 = first2;
        if (!e1.dir_set and !e2.dir_set) {
            // Nothing constrains the choice: the first bond goes up.
            self.dirs[first1] = .up;
            self.count(first1, atom1, 1);
        } else if (!e2.dir_set) {
            if (self.bond_counts[first1] > 0) {
                self.count(first1, atom1, 1);
                if (e1.second) |second| {
                    if (self.bond_counts[second] > 0) self.count(second, atom1, 1);
                }
            } else {
                const second = e1.second.?;
                self.setFromNeighbor(second, s1, first1, f1);
                self.bond_counts[second] += 1;
                self.count(first1, atom1, 2);
                control1 = second;
            }
        } else {
            // A ring double bond whose far end was set first.
            from_atom1 = false;
            if (self.bond_counts[first2] > 0) {
                self.count(first2, atom2, 1);
                if (e2.second) |second| {
                    if (self.bond_counts[second] > 0) self.count(second, atom2, 1);
                }
            } else {
                const second = e2.second.?;
                self.setFromNeighbor(second, s2, first2, f2);
                self.bond_counts[second] += 1;
                self.count(first2, atom2, 2);
                control2 = second;
            }
        }

        if (from_atom1) {
            const cf = if (control1 == first1) f1 else s1;
            self.dirs[first2] = self.referenceDirection(dbl, atom1, atom2, control1, cf, first2, f2);
            self.count(first2, atom2, 1);
        } else {
            const cf = if (control2 == first2) f2 else s2;
            self.dirs[first1] = self.referenceDirection(dbl, atom2, atom1, control2, cf, first1, f1);
            self.count(first1, atom1, 1);
        }

        // The other bond at a three-connected end.
        if (frag.degree(atom1) == 3) {
            if (e1.second) |second| {
                if (self.bond_counts[second] == 0) {
                    self.setFromNeighbor(first1, f1, second, s1);
                    self.count(second, atom1, 1);
                }
            }
        }
        if (frag.degree(atom2) == 3) {
            if (e2.second) |second| {
                if (self.bond_counts[second] == 0) {
                    self.setFromNeighbor(first2, f2, second, s2);
                    self.count(second, atom2, 1);
                }
            }
        }
    }
};

/// The directions RDKit's isomeric SMILES writer gives the single bonds
/// next to marked double bonds: `canonicalizeDoubleBonds` over the
/// traversal `stack` (positions in it are the visit orders), bonds handled
/// in order of most neighbouring marked double bonds, then first written,
/// each followed by its conjugated neighbours.
fn stereoDirections(arena: Allocator, frag: *const Mol, stack: []const StackElem, closure_number: []const u32, dirs: []BondDir) Allocator.Error!void {
    const nb = frag.numBonds();
    var s: DirState = .{
        .frag = frag,
        .st = try arena.alloc(mol_mod.BondStereo, nb),
        .atom_visit = try arena.alloc(u32, frag.numAtoms()),
        .bond_visit = try arena.alloc(u32, nb),
        .closure = try arena.alloc(bool, nb),
        .dirs = dirs,
        .bond_counts = try arena.alloc(i8, nb),
        .atom_counts = try arena.alloc(i8, frag.numAtoms()),
    };
    for (frag.bonds.items, s.st) |b, *st| st.* = if (b.order == .double) b.stereo else .none;
    @memset(s.atom_visit, 0);
    @memset(s.bond_visit, 0);
    @memset(s.bond_counts, 0);
    @memset(s.atom_counts, 0);
    for (closure_number, s.closure) |c, *x| x.* = c != 0;
    for (stack, 1..) |elem, pos| switch (elem) {
        .atom => |a| s.atom_visit[a] = @intCast(pos),
        .bond => |b| s.bond_visit[b.bond] = @intCast(pos),
        else => {},
    };

    const Candidate = struct { bond: BondIdx, nbrs: []BondIdx };
    var candidates: std.ArrayList(Candidate) = .empty;
    for (stack) |elem| {
        if (elem != .bond) continue;
        const bi = elem.bond.bond;
        const b = frag.bonds.items[bi];
        if (!isStereoDouble(frag, s.st, bi) or s.atom_visit[b.stereo_atoms[0]] == 0 or s.atom_visit[b.stereo_atoms[1]] == 0) {
            s.st[bi] = .none;
            continue;
        }
        var nbrs: std.ArrayList(BondIdx) = .empty;
        for ([2]AtomIdx{ b.begin, b.end }) |end| {
            for (frag.bondsOf(end)) |nbi| {
                if (!canHaveDirection(frag, nbi, false)) continue;
                const other = frag.neighbor(end, nbi);
                for (frag.bondsOf(other)) |obi| {
                    if (obi != nbi and isStereoDouble(frag, s.st, obi)) {
                        try nbrs.append(arena, obi);
                        break;
                    }
                }
            }
        }
        const by_visit = struct {
            fn lt(v: []const u32, x: BondIdx, y: BondIdx) bool {
                return v[x] < v[y];
            }
        }.lt;
        std.mem.sort(BondIdx, nbrs.items, @as([]const u32, s.bond_visit), by_visit);
        try candidates.append(arena, .{ .bond = bi, .nbrs = nbrs.items });
    }
    // RDKit's priority queue: most neighbouring marked bonds first, then
    // the bond written first. The keys do not change, so a sort will do.
    const by_priority = struct {
        fn lt(v: []const u32, x: Candidate, y: Candidate) bool {
            if (x.nbrs.len != y.nbrs.len) return x.nbrs.len > y.nbrs.len;
            return v[x.bond] < v[y.bond];
        }
    }.lt;
    std.mem.sort(Candidate, candidates.items, @as([]const u32, s.bond_visit), by_priority);
    const nbrs_of = try arena.alloc([]BondIdx, nb);
    @memset(nbrs_of, &.{});
    for (candidates.items) |c| nbrs_of[c.bond] = c.nbrs;

    const seen = try arena.alloc(bool, nb);
    @memset(seen, false);
    var queue: std.ArrayList(BondIdx) = .empty;
    for (candidates.items) |c| {
        if (seen[c.bond]) continue;
        queue.clearRetainingCapacity();
        try queue.append(arena, c.bond);
        var head: usize = 0;
        while (head < queue.items.len) : (head += 1) {
            const cur = queue.items[head];
            if (seen[cur] or s.bond_visit[cur] == 0) continue;
            seen[cur] = true;
            if (!isStereoDouble(frag, s.st, cur)) {
                s.st[cur] = .none;
                continue;
            }
            s.canonicalize(cur);
            for (nbrs_of[cur]) |x| {
                if (!seen[x]) try queue.append(arena, x);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Writing.

fn inOrganicSubset(z: u8) bool {
    return switch (z) {
        0, 5, 6, 7, 8, 9, 15, 16, 17, 35, 53 => true,
        else => false,
    };
}

fn writeAtom(out: *std.ArrayList(u8), arena: Allocator, a: mol_mod.Atom, isomeric: bool) Allocator.Error!void {
    const z = a.atomic_num;
    const total_hs = a.totalHs();
    const total_valence: i32 = @as(i32, @max(a.explicit_valence, 0)) + @max(a.implicit_hs, 0);
    const needs_bracket = blk: {
        if (!inOrganicSubset(z)) break :blk true;
        if (a.formal_charge != 0) break :blk true;
        if (isomeric and a.isotope != 0) break :blk true;
        if (a.atom_map != 0) break :blk true;
        if (a.radical_electrons != 0) break :blk true;
        if ((z == 7 or z == 15) and a.is_aromatic and a.explicit_hs != 0) break :blk true;
        const default_valence: i32 = element.valences(z)[0];
        break :blk total_valence != default_valence and total_hs != 0;
    };
    if (needs_bracket) try out.append(arena, '[');
    if (isomeric and a.isotope != 0) try out.print(arena, "{d}", .{a.isotope});
    const symbol = element.symbol(z);
    const lower = a.is_aromatic and switch (z) {
        5, 6, 7, 8, 14, 15, 16, 33, 34, 52 => true,
        else => false,
    };
    if (lower) {
        try out.append(arena, std.ascii.toLower(symbol[0]));
        try out.appendSlice(arena, symbol[1..]);
    } else try out.appendSlice(arena, symbol);
    if (needs_bracket) {
        if (total_hs > 0) {
            try out.append(arena, 'H');
            if (total_hs > 1) try out.print(arena, "{d}", .{total_hs});
        }
        const fc = a.formal_charge;
        if (fc > 0) {
            try out.append(arena, '+');
            if (fc > 1) try out.print(arena, "{d}", .{fc});
        } else if (fc < 0) {
            if (fc < -1) try out.print(arena, "{d}", .{fc}) else try out.append(arena, '-');
        }
        if (a.atom_map != 0) try out.print(arena, ":{d}", .{a.atom_map});
        try out.append(arena, ']');
    }
}

fn writeBond(out: *std.ArrayList(u8), arena: Allocator, frag: *const Mol, bi: BondIdx, left: AtomIdx, dir: BondDir) Allocator.Error!void {
    const b = frag.bonds.items[bi];
    const bt = bondType(b);
    // Only isomeric output has directions (`GetBondSmiles`).
    if ((bt == 1 or bt == 12) and dir != .none) {
        try out.append(arena, if (dir == .up) '/' else '\\');
        return;
    }
    var aromatic = false;
    if (bt == 1 or bt == 2 or bt == 12) {
        const a1 = frag.atoms.items[left];
        const a2 = frag.atoms.items[b.other(left)];
        aromatic = a1.is_aromatic and a2.is_aromatic and (a1.atomic_num != 0 or a2.atomic_num != 0);
    }
    const bond_aromatic = b.is_aromatic or b.order == .aromatic;
    switch (bt) {
        1 => if (aromatic and !bond_aromatic) try out.append(arena, '-'),
        2 => if (!aromatic or !bond_aromatic) try out.append(arena, '='),
        3 => try out.append(arena, '#'),
        4 => try out.append(arena, '$'),
        12 => if (!aromatic) try out.append(arena, ':'),
        17 => try out.appendSlice(arena, if (b.begin == left) "->" else "<-"),
        else => try out.append(arena, '~'),
    }
}

/// Appends RDKit's canonical SMILES of `frag` (`MolToSmiles` with
/// `rootedAtAtom`), which must be connected and whose atoms carry the
/// properties RDKit's copies would: chiral tags are ignored. Valences are
/// recomputed as RDKit's `updatePropertyCache(false)` does. `isomeric`
/// writes isotopes and ranks by them, and writes the cis/trans marks of
/// the double bonds (`Bond.stereo`) as `/` and `\` when every atom has at
/// most two neighbours (a ring or a chain; see `stereoDirections`); the
/// marks of other fragments are ignored.
pub fn write(arena: Allocator, frag: *Mol, root: ?AtomIdx, isomeric: bool, out: *std.ArrayList(u8)) Allocator.Error!void {
    const n = frag.numAtoms();
    if (n == 0) return;
    valence.update(frag, false, null) catch unreachable;
    const info = try frag.ringInfo();

    const with_stereo = isomeric and hasWritableStereo(frag);
    var chirality: ?Chirality = null;
    if (with_stereo) {
        // RDKit's stereo perception on the copy labels each double bond E or
        // Z by its legacy CIP ranks; with one heavy neighbour per end (the
        // reference atom, ranked above any hydrogen) Z is cis.
        const bond_stereo = try arena.alloc(u8, frag.numBonds());
        for (frag.bonds.items, bond_stereo) |b, *st| st.* = switch (b.stereo) {
            .none => 0,
            .cis => 2,
            .trans => 3,
        };
        chirality = .{ .bond_stereo = bond_stereo };
    }
    const ranks = try rankAtoms(arena, frag, info.atom_ring_count, isomeric, chirality);

    var start: AtomIdx = undefined;
    if (root) |r| start = r else {
        var best: u32 = std.math.maxInt(u32);
        for (ranks, 0..) |rank, i| {
            if (rank < best) {
                best = rank;
                start = @intCast(i);
            }
        }
    }

    var t: Traversal = .{
        .arena = arena,
        .frag = frag,
        .ranks = ranks,
        .bond_in_ring = info.bond_in_ring,
        .colors = try arena.alloc(Color, n),
        .ring_closures = try arena.alloc(std.ArrayList(BondIdx), n),
        .closure_number = try arena.alloc(u32, frag.numBonds()),
        .cycles_available = try arena.alloc(bool, 1024),
    };
    @memset(t.ring_closures, .empty);
    @memset(t.closure_number, 0);
    @memset(t.cycles_available, true);
    @memset(t.colors, .white);
    try t.findCycles(start, null);
    @memset(t.colors, .white);
    try t.buildStack(start, null);

    const dirs = try arena.alloc(BondDir, frag.numBonds());
    @memset(dirs, .none);
    if (with_stereo) try stereoDirections(arena, frag, t.stack.items, t.closure_number, dirs);

    // FragmentSmilesConstruct: ring numbers to digits.
    const Digit = struct { ring: u32, digit: u32 };
    var open: std.ArrayList(Digit) = .empty;
    var to_erase: std.ArrayList(u32) = .empty;
    for (t.stack.items) |elem| {
        switch (elem) {
            .atom => |a| {
                for (to_erase.items) |ring| {
                    for (open.items, 0..) |d, k| {
                        if (d.ring == ring) {
                            _ = open.orderedRemove(k);
                            break;
                        }
                    }
                }
                to_erase.clearRetainingCapacity();
                try writeAtom(out, arena, frag.atoms.items[a], isomeric);
            },
            .bond => |b| try writeBond(out, arena, frag, b.bond, b.left, dirs[b.bond]),
            .ring => |ring| {
                var digit: u32 = undefined;
                const existing = for (open.items) |d| {
                    if (d.ring == ring) break d.digit;
                } else null;
                if (existing) |d| {
                    digit = d;
                    try to_erase.append(arena, ring);
                } else {
                    digit = 1;
                    while (true) {
                        const used = for (open.items) |d| {
                            if (d.digit == digit) break true;
                        } else false;
                        if (!used) break;
                        digit += 1;
                    }
                    try open.append(arena, .{ .ring = ring, .digit = digit });
                }
                if (digit < 10) {
                    try out.append(arena, @intCast('0' + digit));
                } else if (digit < 100) {
                    try out.print(arena, "%{d}", .{digit});
                } else try out.print(arena, "%({d})", .{digit});
            },
            .branch_open => try out.append(arena, '('),
            .branch_close => try out.append(arena, ')'),
        }
    }
}

/// The fragment of `mol` made of the bonds `bonds` and their atoms, as
/// RDKit's `pathToSubmol` copies it: atoms in the order of `order` (a
/// permutation of the atom indices; RDKit's fragments keep the order of
/// the molecule they come from, and ties in the fragment's ranking are
/// broken by it), bonds in increasing index order. The atoms are copied
/// from `atoms`, which stands in for `mol.atoms.items`. `map[i]` receives
/// the fragment index of atom i of `mol`, or null. Valences are left to
/// `write`.
pub fn fragment(arena: Allocator, mol: *const Mol, atoms: []const mol_mod.Atom, order: []const AtomIdx, bonds: []const BondIdx, map: []?AtomIdx) Allocator.Error!Mol {
    @memset(map, null);
    const in_frag = try arena.alloc(bool, mol.numBonds());
    @memset(in_frag, false);
    for (bonds) |bi| {
        in_frag[bi] = true;
        const b = mol.bonds.items[bi];
        map[b.begin] = 0;
        map[b.end] = 0;
    }
    var frag = Mol.init(arena);
    for (order) |i| {
        if (map[i] == null) continue;
        var copy = atoms[i];
        copy.explicit_valence = -1;
        copy.implicit_hs = -1;
        map[i] = try frag.addAtom(copy);
    }
    for (mol.bonds.items, 0..) |b, i| {
        if (!in_frag[i]) continue;
        const bi = try frag.addBond(map[b.begin].?, map[b.end].?, b.order);
        frag.bonds.items[bi].is_aromatic = b.is_aromatic;
    }
    return frag;
}

// ---------------------------------------------------------------------------

const testing = std.testing;
const parseSmiles = @import("root.zig").parseSmiles;

fn expectWhole(smiles: []const u8, root: ?AtomIdx, expected: []const u8) !void {
    errdefer std.debug.print("smiles: {s}\n", .{smiles});
    var arena_state = std.heap.ArenaAllocator.init(testing.allocator);
    defer arena_state.deinit();
    const arena = arena_state.allocator();
    var m = try parseSmiles(arena, smiles, .{});
    const all = try arena.alloc(BondIdx, m.numBonds());
    for (all, 0..) |*b, i| b.* = @intCast(i);
    const map = try arena.alloc(?AtomIdx, m.numAtoms());
    const order = try arena.alloc(AtomIdx, m.numAtoms());
    for (order, 0..) |*o, i| o.* = @intCast(i);
    var frag = try fragment(arena, &m, m.atoms.items, order, all, map);
    var out: std.ArrayList(u8) = .empty;
    try write(arena, &frag, if (root) |r| map[r].? else null, false, &out);
    try testing.expectEqualStrings(expected, out.items);
}

// Chem.MolToSmiles(mol, isomericSmiles=False) of RDKit 2026.09.2.
test "canonical SMILES agree with RDKit" {
    try expectWhole("OCC", null, "CCO");
    try expectWhole("CC(=O)Oc1ccccc1C(=O)O", null, "CC(=O)Oc1ccccc1C(=O)O");
    try expectWhole("c1ccncc1", null, "c1ccncc1");
    try expectWhole("C1CCC2CCCCC2C1", null, "C1CCC2CCCCC2C1");
    try expectWhole("OC(=O)c1ccccc1O", 0, "OC(=O)c1ccccc1O");
    try expectWhole("C[NH3+]", null, "C[NH3+]");
    try expectWhole("c1cc[nH]c1", null, "c1cc[nH]c1");
    try expectWhole("CS(=O)(=O)N", 3, "O=S(C)(N)=O");
    try expectWhole("C12C3C4C1C5C2C3C45", null, "C12C3C4C1C1C2C3C41");
    try expectWhole("c1ccc2cc3ccccc3cc2c1", null, "c1ccc2cc3ccccc3cc2c1");
    try expectWhole("C1CC2CCC1CC2", null, "C1CC2CCC1CC2");
}
