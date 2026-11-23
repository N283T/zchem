//! Kekulization: replacing aromatic bonds by alternating single and double
//! bonds.
//!
//! Which atoms need a double bond follows RDKit's rules (`markDbondCands` in
//! `Kekulize.cpp`), so both toolkits accept and reject the same aromatic
//! SMILES. The assignment itself is solved exactly as a matching problem with
//! Edmonds' blossom algorithm instead of RDKit's backtracking search: an
//! aromatic system is kekulizable iff the graph of candidate atoms joined by
//! aromatic bonds has a matching that covers every candidate.
//!
//! Aromatic dummy atoms (`*`) may or may not take a double bond. They are
//! modelled as optional vertices by giving each one a private partner, so a
//! matching is never forced through them.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const element = @import("element.zig");
const rings_mod = @import("rings.zig");
const valence = @import("valence.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;
const BondIdx = mol_mod.BondIdx;

pub const KekulizeError = error{
    /// No alternating single/double assignment satisfies every aromatic atom.
    CannotKekulize,
    /// An atom or bond outside any ring is marked aromatic.
    AromaticOutsideRing,
} || Allocator.Error;

const Candidacy = enum { no, required, optional };

/// Decides whether an aromatic atom must receive a double bond.
fn candidacy(mol: *const Mol, ring_info: *const rings_mod.RingInfo, ring_is_candidate: []const bool, idx: AtomIdx) Candidacy {
    const atom = mol.atoms.items[idx];

    // Bond order sum with aromatic bonds counted as single, and the number of
    // zero-order bonds, which do not use up a coordination site.
    var sbo: i32 = 0;
    var n_ignored: i32 = 0;
    for (mol.bondsOf(idx)) |bi| {
        const b = mol.bonds.items[bi];
        if (b.order == .aromatic) {
            sbo += 1;
        } else {
            const contrib: i32 = b.valenceTwiceFor(idx) / 2;
            sbo += contrib;
            if (contrib == 0) n_ignored += 1;
        }
    }

    if (atom.atomic_num == 0) {
        // A dummy can stand in for an aromatic atom when it sits between
        // aromatic neighbours in a ring that has aromatic atoms of its own.
        var non_aromatic_nbrs: u32 = 0;
        for (mol.bondsOf(idx)) |bi| {
            if (!ring_info.isBondInRing(bi)) continue;
            const nbr = mol.atoms.items[mol.neighbor(idx, bi)];
            if (nbr.atomic_num != 0 and !nbr.is_aromatic) non_aromatic_nbrs += 1;
        }
        var n_rings: u32 = 0;
        var n_non_candidate_rings: u32 = 0;
        for (ring_info.atom_rings, 0..) |ring, ri| {
            if (std.mem.indexOfScalar(AtomIdx, ring, idx) == null) continue;
            n_rings += 1;
            if (!ring_is_candidate[ri]) n_non_candidate_rings += 1;
        }
        if (non_aromatic_nbrs < n_rings and n_non_candidate_rings < n_rings) return .optional;
        return .no;
    }

    const total_hs: i32 = atom.totalHs();
    sbo += total_hs;

    var chg: i32 = atom.formal_charge;
    // Early elements and carbocations lose a valence with positive charge.
    if (element.isEarly(atom.atomic_num)) chg = -chg;
    if (atom.atomic_num == 6 and chg > 0) chg = -chg;

    var dv: i32 = @as(i32, element.defaultValence(atom.atomic_num)) + chg;
    const implicit: i32 = if (atom.implicit_hs > 0) atom.implicit_hs else 0;
    const tbo: i32 = @as(i32, atom.explicit_valence) + implicit;
    const radicals: i32 = atom.radical_electrons;
    const total_degree: i32 = @as(i32, @intCast(mol.degree(idx))) + implicit - n_ignored;

    // Move up to a higher valence state if the bonding demands it.
    const valences = element.valences(atom.atomic_num);
    var vi: usize = 1;
    while (tbo > dv and vi < valences.len and valences[vi] > 0) : (vi += 1) {
        dv = @as(i32, valences[vi]) + chg;
    }

    // Aromatic N-oxides written with a pentavalent nitrogen: O=n1ccccc1.
    if (tbo == 5 and sbo == 4 and dv == 3 and total_degree == 3 and radicals == 0 and chg == 0 and total_hs == 0) {
        switch (atom.atomic_num) {
            7, 15, 33 => dv = 5,
            else => {},
        }
    }

    if (total_degree + radicals >= dv) return .no;
    if (dv == sbo + 1 + radicals) return .required;
    // A bracket atom one hydrogen short can still take the double bond and
    // ends up as a radical.
    if (radicals == 0 and atom.no_implicit and dv == sbo + 2) return .required;
    return .no;
}

/// Maximum matching in a general graph (Edmonds' blossom algorithm, O(V^3)).
const Matcher = struct {
    allocator: Allocator,
    n: usize,
    adj_start: []const u32,
    adj: []const u32,
    match: []u32,
    parent: []u32,
    base: []u32,
    queue: []u32,
    used: []bool,
    blossom: []bool,
    lca_mark: []bool,
    /// Vertices whose `used`, `parent` or `base` entry the current search
    /// has changed, flagged in `is_touched`. A search only looks at part of
    /// the graph, and only that part is reset before the next one.
    touched: std.ArrayList(u32),
    is_touched: []bool,
    /// Scratch list of vertices: blossom flags set, vertices joining a
    /// blossom.
    marked: std.ArrayList(u32),
    /// Vertices from here on are the private partners of optional vertices.
    first_partner: u32 = std.math.maxInt(u32),
    /// When set, private partners are not used as path ends.
    skip_partners: bool = false,

    const none = std.math.maxInt(u32);

    fn init(allocator: Allocator, n: usize, adj_start: []const u32, adj: []const u32) Allocator.Error!Matcher {
        var self: Matcher = .{
            .allocator = allocator,
            .n = n,
            .adj_start = adj_start,
            .adj = adj,
            .match = &.{},
            .parent = &.{},
            .base = &.{},
            .queue = &.{},
            .used = &.{},
            .blossom = &.{},
            .lca_mark = &.{},
            .touched = .empty,
            .is_touched = &.{},
            .marked = .empty,
        };
        errdefer self.deinit();
        self.match = try allocator.alloc(u32, n);
        @memset(self.match, none);
        self.parent = try allocator.alloc(u32, n);
        self.base = try allocator.alloc(u32, n);
        self.queue = try allocator.alloc(u32, n);
        self.used = try allocator.alloc(bool, n);
        self.blossom = try allocator.alloc(bool, n);
        self.lca_mark = try allocator.alloc(bool, n);
        self.is_touched = try allocator.alloc(bool, n);
        self.touched = try .initCapacity(allocator, n);
        self.marked = try .initCapacity(allocator, 2 * n);
        @memset(self.parent, none);
        for (self.base, 0..) |*b, i| b.* = @intCast(i);
        @memset(self.used, false);
        @memset(self.blossom, false);
        @memset(self.lca_mark, false);
        @memset(self.is_touched, false);
        return self;
    }

    fn deinit(self: *Matcher) void {
        self.allocator.free(self.match);
        self.allocator.free(self.parent);
        self.allocator.free(self.base);
        self.allocator.free(self.queue);
        self.allocator.free(self.used);
        self.allocator.free(self.blossom);
        self.allocator.free(self.lca_mark);
        self.allocator.free(self.is_touched);
        self.touched.deinit(self.allocator);
        self.marked.deinit(self.allocator);
    }

    fn touch(self: *Matcher, v: u32) void {
        if (self.is_touched[v]) return;
        self.is_touched[v] = true;
        self.touched.appendAssumeCapacity(v);
    }

    fn lca(self: *Matcher, a_in: u32, b_in: u32) u32 {
        var a = a_in;
        while (true) {
            a = self.base[a];
            self.lca_mark[a] = true;
            if (self.match[a] == none) break;
            a = self.parent[self.match[a]];
        }
        var b = b_in;
        const found = while (true) {
            b = self.base[b];
            if (self.lca_mark[b]) break b;
            b = self.parent[self.match[b]];
        };
        a = a_in;
        while (true) {
            a = self.base[a];
            self.lca_mark[a] = false;
            if (self.match[a] == none) break;
            a = self.parent[self.match[a]];
        }
        return found;
    }

    fn markBlossom(self: *Matcher, v: u32) void {
        if (self.blossom[v]) return;
        self.blossom[v] = true;
        self.marked.appendAssumeCapacity(v);
    }

    fn markPath(self: *Matcher, v_in: u32, b: u32, child_in: u32) void {
        var v = v_in;
        var child = child_in;
        while (self.base[v] != b) {
            self.markBlossom(self.base[v]);
            self.markBlossom(self.base[self.match[v]]);
            self.touch(v);
            self.parent[v] = child;
            child = self.match[v];
            v = self.parent[self.match[v]];
        }
    }

    /// Breadth-first search for an augmenting path from `root`; returns its
    /// far end.
    fn findPath(self: *Matcher, root: u32) ?u32 {
        for (self.touched.items) |v| {
            self.used[v] = false;
            self.parent[v] = none;
            self.base[v] = v;
            self.is_touched[v] = false;
        }
        self.touched.clearRetainingCapacity();
        self.touch(root);
        self.used[root] = true;
        var head: usize = 0;
        var tail: usize = 0;
        self.queue[tail] = root;
        tail += 1;
        while (head < tail) : (head += 1) {
            const v = self.queue[head];
            for (self.adj[self.adj_start[v]..self.adj_start[v + 1]]) |to| {
                if (self.base[v] == self.base[to] or self.match[v] == to) continue;
                if (to == root or (self.match[to] != none and self.parent[self.match[to]] != none)) {
                    // Odd cycle: contract the blossom.
                    const cur_base = self.lca(v, to);
                    self.markPath(v, cur_base, to);
                    self.markPath(to, cur_base, v);
                    const n_flags = self.marked.items.len;
                    // Everything in the blossom has been touched. Its
                    // vertices join the queue in index order.
                    for (self.touched.items) |i| {
                        if (!self.blossom[self.base[i]]) continue;
                        self.base[i] = cur_base;
                        if (!self.used[i]) self.marked.appendAssumeCapacity(i);
                    }
                    for (self.marked.items[0..n_flags]) |i| self.blossom[i] = false;
                    const joining = self.marked.items[n_flags..];
                    std.mem.sort(u32, joining, {}, std.sort.asc(u32));
                    for (joining) |i| {
                        self.used[i] = true;
                        self.queue[tail] = i;
                        tail += 1;
                    }
                    self.marked.clearRetainingCapacity();
                } else if (self.parent[to] == none) {
                    if (to >= self.first_partner and self.skip_partners) continue;
                    self.touch(to);
                    self.parent[to] = v;
                    if (self.match[to] == none) return to;
                    const m = self.match[to];
                    // A dummy paired with its private partner is only parked
                    // there: it is as good as free.
                    if (m >= self.first_partner) {
                        self.match[m] = none;
                        self.match[to] = none;
                        return to;
                    }
                    self.touch(m);
                    self.used[m] = true;
                    self.queue[tail] = m;
                    tail += 1;
                }
            }
        }
        return null;
    }

    /// Tries to extend the matching so that it covers `root`. Vertices that
    /// are already matched stay matched.
    fn augment(self: *Matcher, root: u32) bool {
        if (self.match[root] != none) return true;
        var v = self.findPath(root) orelse return false;
        while (v != none) {
            const pv = self.parent[v];
            const next = self.match[pv];
            self.match[v] = pv;
            self.match[pv] = v;
            v = next;
        }
        return true;
    }
};

/// Whether a double bond may be placed on `b` during kekulization: aromatic
/// bonds, and ring single bonds to a dummy atom.
fn eligible(mol: *const Mol, ring_info: *const rings_mod.RingInfo, bi: usize) bool {
    const b = mol.bonds.items[bi];
    if (b.order == .aromatic) return true;
    if (b.order != .single or !ring_info.isBondInRing(@intCast(bi))) return false;
    return mol.atoms.items[b.begin].atomic_num == 0 or mol.atoms.items[b.end].atomic_num == 0;
}

/// Converts every aromatic bond into a single or double bond and clears the
/// aromatic flags. Valences must be up to date (`valence.update`).
pub fn kekulize(allocator: Allocator, mol: *Mol, ring_info: *const rings_mod.RingInfo) KekulizeError!void {
    const n_atoms = mol.numAtoms();

    var any_aromatic = false;
    for (mol.bonds.items, 0..) |*b, i| {
        if (b.order != .aromatic) continue;
        if (ring_info.isBondInRing(@intCast(i))) {
            any_aromatic = true;
        } else {
            // Two aromatic rings joined without a bond symbol (c1ccccc1c1ccccc1):
            // the link is a single bond.
            b.order = .single;
            b.is_aromatic = false;
        }
    }
    for (mol.atoms.items, 0..) |a, i| {
        if (!a.is_aromatic) continue;
        if (!ring_info.isAtomInRing(@intCast(i))) return error.AromaticOutsideRing;
        // An aromatic atom still has to be checked even when all its bonds
        // are written out (`C1=sCCCC1` must fail).
        any_aromatic = true;
    }
    if (!any_aromatic) {
        for (mol.atoms.items) |*a| a.is_aromatic = false;
        for (mol.bonds.items) |*b| b.is_aromatic = false;
        return;
    }

    // Total valence of every atom in the aromatic form, to verify afterwards
    // that kekulization did not change it.
    const before = try allocator.alloc(i16, n_atoms);
    defer allocator.free(before);
    for (mol.atoms.items, before) |a, *v| v.* = @as(i16, a.explicit_valence) + @max(a.implicit_hs, 0);

    // Vertices: one per candidate atom, plus a private partner for each
    // optional (dummy) atom.
    const none = std.math.maxInt(u32);
    const vertex = try allocator.alloc(u32, n_atoms);
    defer allocator.free(vertex);
    @memset(vertex, none);
    var required: std.ArrayList(u32) = .empty;
    defer required.deinit(allocator);
    var n_vertices: u32 = 0;
    var n_optional: u32 = 0;
    // A ring can host dummy double bonds only if it has an aromatic atom that
    // belongs to no other ring.
    const ring_is_candidate = try allocator.alloc(bool, ring_info.numRings());
    defer allocator.free(ring_is_candidate);
    for (ring_info.atom_rings, ring_is_candidate) |ring, *flag| {
        flag.* = false;
        for (ring) |a| {
            if (ring_info.atom_ring_count[a] == 1 and mol.isAromaticAtom(a)) {
                flag.* = true;
                break;
            }
        }
    }

    for (0..n_atoms) |i| {
        const idx: AtomIdx = @intCast(i);
        if (!ring_info.isAtomInRing(idx)) continue;
        if (mol.atoms.items[i].atomic_num != 0 and !mol.isAromaticAtom(idx)) continue;
        switch (candidacy(mol, ring_info, ring_is_candidate, idx)) {
            .no => {},
            .required => {
                vertex[i] = n_vertices;
                try required.append(allocator, n_vertices);
                n_vertices += 1;
            },
            .optional => {
                vertex[i] = n_vertices;
                n_vertices += 1;
                n_optional += 1;
            },
        }
    }
    const n_total = n_vertices + n_optional;

    // CSR adjacency over aromatic bonds between candidates.
    const adj_start = try allocator.alloc(u32, n_total + 1);
    defer allocator.free(adj_start);
    @memset(adj_start, 0);
    var partner = n_vertices;
    const partner_of = try allocator.alloc(u32, n_vertices);
    defer allocator.free(partner_of);
    @memset(partner_of, none);
    for (0..n_atoms) |i| {
        const v = vertex[i];
        if (v == none) continue;
        if (mol.atoms.items[i].atomic_num == 0) {
            partner_of[v] = partner;
            adj_start[v + 1] += 1;
            adj_start[partner + 1] += 1;
            partner += 1;
        }
    }
    for (mol.bonds.items, 0..) |b, bi| {
        if (!eligible(mol, ring_info, bi)) continue;
        const u = vertex[b.begin];
        const v = vertex[b.end];
        if (u == none or v == none) continue;
        adj_start[u + 1] += 1;
        adj_start[v + 1] += 1;
    }
    for (1..adj_start.len) |k| adj_start[k] += adj_start[k - 1];
    const adj = try allocator.alloc(u32, adj_start[n_total]);
    defer allocator.free(adj);
    const fill = try allocator.dupe(u32, adj_start[0..n_total]);
    defer allocator.free(fill);
    for (mol.bonds.items, 0..) |b, bi| {
        if (!eligible(mol, ring_info, bi)) continue;
        const u = vertex[b.begin];
        const v = vertex[b.end];
        if (u == none or v == none) continue;
        adj[fill[u]] = v;
        fill[u] += 1;
        adj[fill[v]] = u;
        fill[v] += 1;
    }
    // Private partners go last so real bonds are preferred during the search.
    for (partner_of, 0..) |p, v| {
        if (p == none) continue;
        adj[fill[v]] = p;
        fill[v] += 1;
        adj[fill[p]] = @intCast(v);
        fill[p] += 1;
    }

    var matcher = try Matcher.init(allocator, n_total, adj_start, adj);
    defer matcher.deinit();
    matcher.first_partner = n_vertices;
    for (required.items) |v| {
        if (!matcher.augment(v)) return error.CannotKekulize;
    }
    // Then give as many dummies as possible a double bond, so that the
    // result (and the aromaticity perceived from it) depends as little as
    // possible on the order in which the atoms were visited.
    matcher.skip_partners = true;
    for (partner_of, 0..) |p, v| {
        if (p == none) continue;
        if (matcher.match[v] != none and matcher.match[v] != p) continue;
        if (matcher.match[v] == p) {
            matcher.match[p] = none;
            matcher.match[v] = none;
        }
        _ = matcher.augment(@intCast(v));
    }

    for (mol.bonds.items, 0..) |*b, bi| {
        b.is_aromatic = false;
        if (!eligible(mol, ring_info, bi)) continue;
        const u = vertex[b.begin];
        const v = vertex[b.end];
        b.order = if (u != none and v != none and matcher.match[u] == v) .double else .single;
    }
    for (mol.atoms.items) |*a| {
        if (!a.is_aromatic) continue;
        a.is_aromatic = false;
        // `[nH]` only needs its explicit hydrogen while aromatic; afterwards
        // the valence model supplies it.
        if ((a.atomic_num == 7 or a.atomic_num == 15) and a.formal_charge == 0 and a.explicit_hs == 1) {
            a.no_implicit = false;
            a.explicit_hs = 0;
        }
    }

    // An aromatic atom is allowed a looser valence than the Kekule form it
    // stands for. If the valence changed, the input did not describe a real
    // Kekule structure (`C1=sCCCC1`: the sulfur would need three bonds).
    for (before, 0..) |v, i| {
        const idx: AtomIdx = @intCast(i);
        // Dummy atoms have no valence model and may gain a double bond.
        if (mol.atoms.items[i].atomic_num == 0) continue;
        const ev = valence.calcExplicit(mol, idx, false) catch return error.CannotKekulize;
        const ih = valence.calcImplicit(mol, idx, ev, false) catch return error.CannotKekulize;
        if (@as(i16, ev) + ih != v) return error.CannotKekulize;
    }
}

const testing = std.testing;
const parseRaw = @import("smiles_parser.zig").parseRaw;

fn countDoubles(smiles: []const u8) !u32 {
    var m = try parseRaw(testing.allocator, smiles, null);
    defer m.deinit();
    try valence.update(&m, true, null);
    var info = try rings_mod.find(testing.allocator, &m);
    defer info.deinit();
    try kekulize(testing.allocator, &m, &info);
    // The result must be a valid Kekule structure.
    try valence.update(&m, true, null);
    var n: u32 = 0;
    for (m.bonds.items) |b| {
        try testing.expect(b.order != .aromatic);
        try testing.expect(!b.is_aromatic);
        if (b.order == .double) n += 1;
    }
    for (m.atoms.items) |a| try testing.expect(!a.is_aromatic);
    return n;
}

test "benzene and friends" {
    try testing.expectEqual(@as(u32, 3), try countDoubles("c1ccccc1"));
    try testing.expectEqual(@as(u32, 5), try countDoubles("c1ccc2ccccc2c1"));
    try testing.expectEqual(@as(u32, 3), try countDoubles("c1ccncc1"));
    try testing.expectEqual(@as(u32, 2), try countDoubles("c1cc[nH]c1"));
    try testing.expectEqual(@as(u32, 2), try countDoubles("c1ccoc1"));
    try testing.expectEqual(@as(u32, 2), try countDoubles("c1ccsc1"));
    try testing.expectEqual(@as(u32, 2), try countDoubles("Cn1cccc1"));
    try testing.expectEqual(@as(u32, 4), try countDoubles("c1ccc2[nH]ccc2c1"));
    try testing.expectEqual(@as(u32, 5), try countDoubles("O=c1ccc2ccccc2o1"));
    try testing.expectEqual(@as(u32, 3), try countDoubles("c1cc[n+]([O-])cc1"));
    try testing.expectEqual(@as(u32, 5), try countDoubles("[cH-]1cccc1.c1ccccc1"));
}

test "azulene needs the blossom step" {
    try testing.expectEqual(@as(u32, 5), try countDoubles("c1ccc2cccc2cc1"));
}

test "unkekulizable input" {
    try testing.expectError(error.CannotKekulize, countDoubles("c1cccc1"));
    try testing.expectError(error.CannotKekulize, countDoubles("c1ccnc1"));
    try testing.expectError(error.AromaticOutsideRing, countDoubles("cc"));
    // Rejected before kekulization: the sulfur has three bonds' worth of
    // valence in any Kekule form.
    try testing.expectError(error.InvalidValence, countDoubles("C1=sCCCC1"));
}

test "aromatic dummies are optional" {
    try testing.expectEqual(@as(u32, 3), try countDoubles("*1ccccc1"));
    try testing.expectEqual(@as(u32, 2), try countDoubles("*1cccc1"));
    try testing.expectEqual(@as(u32, 2), try countDoubles("c1cc*c1"));
    // Dummies in a ring without aromatic atoms of its own stay single-bonded.
    try testing.expectEqual(@as(u32, 6), try countDoubles("c1ccc2c(c1)**c1ccccc12"));
}

test "dummies do not block a required atom" {
    // Same molecule in two atom orders; the second used to fail.
    try testing.expectEqual(@as(u32, 5), try countDoubles("c1ccc2*cccc2c1"));
    try testing.expectEqual(@as(u32, 5), try countDoubles("c1c*c2c(cccc2)c1"));
}

test "kekule input is left alone" {
    try testing.expectEqual(@as(u32, 3), try countDoubles("C1=CC=CC=C1"));
}
