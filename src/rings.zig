//! Ring perception.
//!
//! `find` returns the *relevant cycles* reachable from Horton's candidate set:
//! every ring that is not a sum of strictly smaller rings. This is a superset
//! of a smallest set of smallest rings (SSSR) that does not depend on atom
//! order, which is what RDKit's "symmetrized SSSR" approximates: cubane has
//! six rings here, not five. A subset forming an SSSR is flagged in
//! `RingInfo.in_sssr`.
//!
//! Method: ring bonds are found as non-bridge edges, then each connected ring
//! system is handled on its own. Candidates come from breadth-first trees
//! (Horton 1987) and are filtered by Gaussian elimination over GF(2).

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;
const BondIdx = mol_mod.BondIdx;

pub const RingInfo = struct {
    allocator: Allocator,
    /// Atoms of each ring in walk order.
    atom_rings: [][]AtomIdx = &.{},
    /// Bonds of each ring; `bond_rings[r][i]` joins `atom_rings[r][i]` and the
    /// next atom of the ring.
    bond_rings: [][]BondIdx = &.{},
    /// Whether each ring belongs to the chosen SSSR.
    in_sssr: []bool = &.{},
    /// Number of rings each atom / bond is part of.
    atom_ring_count: []u16 = &.{},
    bond_ring_count: []u16 = &.{},
    /// Topological ring membership of each bond (true for every non-bridge).
    bond_in_ring: []bool = &.{},

    pub fn deinit(self: *RingInfo) void {
        for (self.atom_rings) |r| self.allocator.free(r);
        for (self.bond_rings) |r| self.allocator.free(r);
        self.allocator.free(self.atom_rings);
        self.allocator.free(self.bond_rings);
        self.allocator.free(self.in_sssr);
        self.allocator.free(self.atom_ring_count);
        self.allocator.free(self.bond_ring_count);
        self.allocator.free(self.bond_in_ring);
        self.* = undefined;
    }

    pub fn numRings(self: *const RingInfo) usize {
        return self.atom_rings.len;
    }

    pub fn numSssr(self: *const RingInfo) usize {
        var n: usize = 0;
        for (self.in_sssr) |b| n += @intFromBool(b);
        return n;
    }

    pub fn isAtomInRing(self: *const RingInfo, atom: AtomIdx) bool {
        return self.atom_ring_count[atom] > 0;
    }

    pub fn isBondInRing(self: *const RingInfo, bond: BondIdx) bool {
        return self.bond_in_ring[bond];
    }

    /// Size of the smallest ring containing `atom`, or 0 when acyclic.
    pub fn minAtomRingSize(self: *const RingInfo, atom: AtomIdx) usize {
        var best: usize = 0;
        for (self.atom_rings) |ring| {
            if (best != 0 and ring.len >= best) continue;
            if (std.mem.indexOfScalar(AtomIdx, ring, atom) != null) best = ring.len;
        }
        return best;
    }

    /// Size of the smallest ring containing `bond`, or 0 when acyclic.
    pub fn minBondRingSize(self: *const RingInfo, bond: BondIdx) usize {
        var best: usize = 0;
        for (self.bond_rings) |ring| {
            if (best != 0 and ring.len >= best) continue;
            if (std.mem.indexOfScalar(BondIdx, ring, bond) != null) best = ring.len;
        }
        return best;
    }
};

/// Dative and zero-order bonds do not take part in ring perception: the
/// chelate ring of a metal complex is not a ring. This follows RDKit, so that
/// ring-based properties (SMARTS `R`, rotatable bonds, fingerprints) agree
/// with it for coordination compounds.
fn closesRings(order: mol_mod.BondOrder) bool {
    return order != .dative and order != .zero;
}

/// Marks bonds that lie on a cycle (non-bridges) with an iterative DFS.
fn findRingBonds(allocator: Allocator, mol: *const Mol, in_ring: []bool) Allocator.Error!void {
    const n = mol.numAtoms();
    @memset(in_ring, false);
    if (n == 0) return;

    const unvisited = std.math.maxInt(u32);
    const disc = try allocator.alloc(u32, n);
    defer allocator.free(disc);
    const low = try allocator.alloc(u32, n);
    defer allocator.free(low);
    @memset(disc, unvisited);

    const Frame = struct { atom: AtomIdx, parent_bond: BondIdx, next: u32 };
    const no_bond = std.math.maxInt(BondIdx);
    var stack: std.ArrayList(Frame) = .empty;
    defer stack.deinit(allocator);

    var counter: u32 = 0;
    for (0..n) |root| {
        if (disc[root] != unvisited) continue;
        disc[root] = counter;
        low[root] = counter;
        counter += 1;
        try stack.append(allocator, .{ .atom = @intCast(root), .parent_bond = no_bond, .next = 0 });
        while (stack.items.len > 0) {
            const top = &stack.items[stack.items.len - 1];
            const bonds = mol.bondsOf(top.atom);
            if (top.next < bonds.len) {
                const bi = bonds[top.next];
                top.next += 1;
                if (bi == top.parent_bond or !closesRings(mol.bonds.items[bi].order)) continue;
                const nbr = mol.neighbor(top.atom, bi);
                if (disc[nbr] == unvisited) {
                    disc[nbr] = counter;
                    low[nbr] = counter;
                    counter += 1;
                    try stack.append(allocator, .{ .atom = nbr, .parent_bond = bi, .next = 0 });
                } else {
                    low[top.atom] = @min(low[top.atom], disc[nbr]);
                }
            } else {
                const done = stack.pop().?;
                if (stack.items.len > 0) {
                    const parent = stack.items[stack.items.len - 1].atom;
                    low[parent] = @min(low[parent], low[done.atom]);
                    // The tree edge to `done` is a bridge unless something
                    // at or below `done` reaches back to the parent or above.
                    if (low[done.atom] <= disc[parent]) in_ring[done.parent_bond] = true;
                }
            }
        }
    }
    // Non-tree edges close a cycle by definition. In an undirected DFS they
    // always join a vertex to one of its ancestors, so the same test holds
    // for them with the deeper endpoint in the role of the child.
    for (mol.bonds.items, 0..) |b, i| {
        if (in_ring[i] or !closesRings(b.order)) continue;
        const child: AtomIdx = if (disc[b.begin] > disc[b.end]) b.begin else b.end;
        const parent = b.other(child);
        if (low[child] <= disc[parent]) in_ring[i] = true;
    }
}

/// Scratch state for one connected ring system.
const System = struct {
    allocator: Allocator,
    /// Local index -> molecule atom.
    atoms: []AtomIdx,
    /// Local edge index -> molecule bond, and its local endpoints.
    edges: []BondIdx,
    ends: [][2]u32,
    /// Local adjacency in CSR form: (neighbour, edge) pairs.
    adj_start: []u32,
    adj: [][2]u32,
    words: usize,

    fn deinit(self: *System) void {
        self.allocator.free(self.atoms);
        self.allocator.free(self.edges);
        self.allocator.free(self.ends);
        self.allocator.free(self.adj_start);
        self.allocator.free(self.adj);
    }
};

const Candidate = struct {
    size: u32,
    /// Offset of this candidate's bitset in the shared word pool.
    offset: usize,
};

fn lowestBit(words: []const u64) ?usize {
    for (words, 0..) |w, i| {
        if (w != 0) return i * 64 + @ctz(w);
    }
    return null;
}

fn testBit(words: []const u64, bit: usize) bool {
    return (words[bit / 64] >> @intCast(bit % 64)) & 1 == 1;
}

fn xorInto(dst: []u64, src: []const u64) void {
    for (dst, src) |*d, s| d.* ^= s;
}

const BitsetContext = struct {
    pool: *const std.ArrayList(u64),
    words: usize,

    pub fn hash(self: BitsetContext, offset: usize) u64 {
        return std.hash.Wyhash.hash(0, std.mem.sliceAsBytes(self.pool.items[offset..][0..self.words]));
    }

    pub fn eql(self: BitsetContext, a: usize, b: usize) bool {
        return std.mem.eql(u64, self.pool.items[a..][0..self.words], self.pool.items[b..][0..self.words]);
    }
};

const Output = struct {
    atom_rings: std.ArrayList([]AtomIdx) = .empty,
    bond_rings: std.ArrayList([]BondIdx) = .empty,
    in_sssr: std.ArrayList(bool) = .empty,

    fn deinit(self: *Output, allocator: Allocator) void {
        for (self.atom_rings.items) |r| allocator.free(r);
        for (self.bond_rings.items) |r| allocator.free(r);
        self.atom_rings.deinit(allocator);
        self.bond_rings.deinit(allocator);
        self.in_sssr.deinit(allocator);
    }
};

/// Turns an edge bitset describing a simple cycle into ordered atom and bond
/// lists and appends it to `out`.
fn emitRing(allocator: Allocator, sys: *const System, bits: []const u64, size: u32, sssr: bool, out: *Output) Allocator.Error!void {
    const atoms = try allocator.alloc(AtomIdx, size);
    errdefer allocator.free(atoms);
    const bonds = try allocator.alloc(BondIdx, size);
    errdefer allocator.free(bonds);

    const first_edge = lowestBit(bits).?;
    const start = sys.ends[first_edge][0];
    var cur = start;
    var prev_edge: usize = std.math.maxInt(usize);
    for (0..size) |i| {
        atoms[i] = sys.atoms[cur];
        // Follow the cycle edge at `cur` that we did not arrive by.
        var next_edge: usize = undefined;
        var next_atom: u32 = undefined;
        var found = false;
        for (sys.adj[sys.adj_start[cur]..sys.adj_start[cur + 1]]) |pair| {
            const e = pair[1];
            if (e == prev_edge or !testBit(bits, e)) continue;
            next_edge = e;
            next_atom = pair[0];
            found = true;
            break;
        }
        std.debug.assert(found);
        bonds[i] = sys.edges[next_edge];
        prev_edge = next_edge;
        cur = next_atom;
    }
    std.debug.assert(cur == start);

    try out.atom_rings.ensureUnusedCapacity(allocator, 1);
    try out.bond_rings.ensureUnusedCapacity(allocator, 1);
    try out.in_sssr.ensureUnusedCapacity(allocator, 1);
    out.atom_rings.appendAssumeCapacity(atoms);
    out.bond_rings.appendAssumeCapacity(bonds);
    out.in_sssr.appendAssumeCapacity(sssr);
}

fn processSystem(allocator: Allocator, sys: *const System, out: *Output) Allocator.Error!void {
    const nv = sys.atoms.len;
    const ne = sys.edges.len;
    const words = sys.words;
    const rank_target = ne - nv + 1;

    var pool: std.ArrayList(u64) = .empty;
    defer pool.deinit(allocator);
    var cands: std.ArrayList(Candidate) = .empty;
    defer cands.deinit(allocator);
    var seen: std.HashMapUnmanaged(usize, void, BitsetContext, std.hash_map.default_max_load_percentage) = .empty;
    defer seen.deinit(allocator);
    const ctx: BitsetContext = .{ .pool = &pool, .words = words };

    // Horton candidates: one breadth-first tree per vertex, one cycle per
    // non-tree edge whose endpoints hang off different children of the root.
    const none = std.math.maxInt(u32);
    const dist = try allocator.alloc(u32, nv);
    defer allocator.free(dist);
    const parent_edge = try allocator.alloc(u32, nv);
    defer allocator.free(parent_edge);
    const parent = try allocator.alloc(u32, nv);
    defer allocator.free(parent);
    const branch = try allocator.alloc(u32, nv);
    defer allocator.free(branch);
    const queue = try allocator.alloc(u32, nv);
    defer allocator.free(queue);

    for (0..nv) |root_usize| {
        const root: u32 = @intCast(root_usize);
        @memset(dist, none);
        dist[root] = 0;
        parent_edge[root] = none;
        parent[root] = none;
        branch[root] = none;
        var head: usize = 0;
        var tail: usize = 0;
        queue[tail] = root;
        tail += 1;
        while (head < tail) : (head += 1) {
            const v = queue[head];
            for (sys.adj[sys.adj_start[v]..sys.adj_start[v + 1]]) |pair| {
                const w = pair[0];
                if (dist[w] != none) continue;
                dist[w] = dist[v] + 1;
                parent[w] = v;
                parent_edge[w] = pair[1];
                branch[w] = if (v == root) w else branch[v];
                queue[tail] = w;
                tail += 1;
            }
        }
        for (sys.ends, 0..) |ends, e| {
            const x = ends[0];
            const y = ends[1];
            if (x == root or y == root) continue;
            if (parent_edge[x] == e or parent_edge[y] == e) continue;
            if (branch[x] == branch[y]) continue;

            const offset = pool.items.len;
            try pool.appendNTimes(allocator, 0, words);
            const bits = pool.items[offset..][0..words];
            bits[e / 64] |= @as(u64, 1) << @intCast(e % 64);
            for ([_]u32{ x, y }) |leaf| {
                var v = leaf;
                while (v != root) : (v = parent[v]) {
                    const pe = parent_edge[v];
                    bits[pe / 64] |= @as(u64, 1) << @intCast(pe % 64);
                }
            }
            const gop = try seen.getOrPutContext(allocator, offset, ctx);
            if (gop.found_existing) {
                pool.shrinkRetainingCapacity(offset);
            } else {
                try cands.append(allocator, .{ .size = dist[x] + dist[y] + 1, .offset = offset });
            }
        }
    }

    // Smallest first; ties broken by bit pattern so the result does not
    // depend on hash map or traversal order.
    const SortCtx = struct {
        pool: []const u64,
        words: usize,
        fn lessThan(c: @This(), a: Candidate, b: Candidate) bool {
            if (a.size != b.size) return a.size < b.size;
            return std.mem.order(u64, c.pool[a.offset..][0..c.words], c.pool[b.offset..][0..c.words]) == .lt;
        }
    };
    std.mem.sort(Candidate, cands.items, SortCtx{ .pool = pool.items, .words = words }, SortCtx.lessThan);

    // Gaussian elimination. Basis rows are stored in insertion order and each
    // is reduced against all earlier rows, so reducing against a prefix of the
    // rows is the same as eliminating against only those rows.
    var basis: std.ArrayList(u64) = .empty;
    defer basis.deinit(allocator);
    var pivots: std.ArrayList(usize) = .empty;
    defer pivots.deinit(allocator);
    const scratch = try allocator.alloc(u64, words);
    defer allocator.free(scratch);

    var i: usize = 0;
    while (i < cands.items.len) {
        // Rows from strictly smaller rings are final for this size class.
        const rows_smaller = pivots.items.len;
        if (rows_smaller == rank_target) break;
        const size = cands.items[i].size;
        while (i < cands.items.len and cands.items[i].size == size) : (i += 1) {
            const bits = pool.items[cands.items[i].offset..][0..words];
            @memcpy(scratch, bits);
            for (0..rows_smaller) |r| {
                if (testBit(scratch, pivots.items[r])) xorInto(scratch, basis.items[r * words ..][0..words]);
            }
            // Dependent on strictly smaller rings: not relevant.
            if (lowestBit(scratch) == null) continue;
            for (rows_smaller..pivots.items.len) |r| {
                if (testBit(scratch, pivots.items[r])) xorInto(scratch, basis.items[r * words ..][0..words]);
            }
            const pivot = lowestBit(scratch);
            if (pivot) |p| {
                try basis.appendSlice(allocator, scratch);
                try pivots.append(allocator, p);
            }
            try emitRing(allocator, sys, bits, size, pivot != null, out);
        }
    }
    std.debug.assert(pivots.items.len == rank_target);
}

/// Perceives rings in `mol`.
pub fn find(allocator: Allocator, mol: *const Mol) Allocator.Error!RingInfo {
    const n_atoms = mol.numAtoms();
    const n_bonds = mol.numBonds();

    const bond_in_ring = try allocator.alloc(bool, n_bonds);
    errdefer allocator.free(bond_in_ring);
    try findRingBonds(allocator, mol, bond_in_ring);

    var out: Output = .{};
    errdefer out.deinit(allocator);

    // Label connected ring systems.
    const none = std.math.maxInt(u32);
    const local = try allocator.alloc(u32, n_atoms);
    defer allocator.free(local);
    @memset(local, none);
    const visited = try allocator.alloc(bool, n_atoms);
    defer allocator.free(visited);
    @memset(visited, false);
    const edge_local = try allocator.alloc(u32, n_bonds);
    defer allocator.free(edge_local);

    var members: std.ArrayList(AtomIdx) = .empty;
    defer members.deinit(allocator);
    var edges: std.ArrayList(BondIdx) = .empty;
    defer edges.deinit(allocator);

    for (0..n_atoms) |seed| {
        if (visited[seed]) continue;
        var has_ring_bond = false;
        for (mol.bondsOf(@intCast(seed))) |bi| has_ring_bond = has_ring_bond or bond_in_ring[bi];
        if (!has_ring_bond) continue;

        // Flood fill over ring bonds.
        members.clearRetainingCapacity();
        edges.clearRetainingCapacity();
        visited[seed] = true;
        try members.append(allocator, @intCast(seed));
        var head: usize = 0;
        while (head < members.items.len) : (head += 1) {
            const a = members.items[head];
            for (mol.bondsOf(a)) |bi| {
                if (!bond_in_ring[bi]) continue;
                const nbr = mol.neighbor(a, bi);
                // Record each bond once, from its lower-visited end.
                if (!visited[nbr]) {
                    visited[nbr] = true;
                    try members.append(allocator, nbr);
                }
            }
        }
        // Sort for determinism independent of traversal order.
        std.mem.sort(AtomIdx, members.items, {}, std.sort.asc(AtomIdx));
        for (members.items, 0..) |a, li| local[a] = @intCast(li);
        for (members.items) |a| {
            for (mol.bondsOf(a)) |bi| {
                if (!bond_in_ring[bi]) continue;
                if (mol.bonds.items[bi].begin == a) try edges.append(allocator, bi);
            }
        }
        std.mem.sort(BondIdx, edges.items, {}, std.sort.asc(BondIdx));

        var sys: System = .{
            .allocator = allocator,
            .atoms = try allocator.dupe(AtomIdx, members.items),
            .edges = &.{},
            .ends = &.{},
            .adj_start = &.{},
            .adj = &.{},
            .words = (edges.items.len + 63) / 64,
        };
        defer sys.deinit();
        sys.edges = try allocator.dupe(BondIdx, edges.items);
        sys.ends = try allocator.alloc([2]u32, edges.items.len);
        sys.adj_start = try allocator.alloc(u32, members.items.len + 1);
        sys.adj = try allocator.alloc([2]u32, edges.items.len * 2);

        @memset(sys.adj_start, 0);
        for (sys.edges, 0..) |bi, e| {
            const b = mol.bonds.items[bi];
            sys.ends[e] = .{ local[b.begin], local[b.end] };
            edge_local[bi] = @intCast(e);
            sys.adj_start[local[b.begin] + 1] += 1;
            sys.adj_start[local[b.end] + 1] += 1;
        }
        for (1..sys.adj_start.len) |k| sys.adj_start[k] += sys.adj_start[k - 1];
        const fill = try allocator.dupe(u32, sys.adj_start[0..members.items.len]);
        defer allocator.free(fill);
        for (sys.ends, 0..) |ends, e| {
            sys.adj[fill[ends[0]]] = .{ ends[1], @intCast(e) };
            fill[ends[0]] += 1;
            sys.adj[fill[ends[1]]] = .{ ends[0], @intCast(e) };
            fill[ends[1]] += 1;
        }

        try processSystem(allocator, &sys, &out);
    }

    const atom_ring_count = try allocator.alloc(u16, n_atoms);
    errdefer allocator.free(atom_ring_count);
    const bond_ring_count = try allocator.alloc(u16, n_bonds);
    errdefer allocator.free(bond_ring_count);
    @memset(atom_ring_count, 0);
    @memset(bond_ring_count, 0);
    for (out.atom_rings.items) |ring| {
        for (ring) |a| atom_ring_count[a] +|= 1;
    }
    for (out.bond_rings.items) |ring| {
        for (ring) |b| bond_ring_count[b] +|= 1;
    }

    // Shrink in place first: once a list has been turned into a slice its
    // rings are no longer covered by `out.deinit`, so nothing may fail
    // between the conversions.
    try out.atom_rings.ensureTotalCapacityPrecise(allocator, out.atom_rings.items.len);
    try out.bond_rings.ensureTotalCapacityPrecise(allocator, out.bond_rings.items.len);
    try out.in_sssr.ensureTotalCapacityPrecise(allocator, out.in_sssr.items.len);
    const atom_rings = out.atom_rings.toOwnedSlice(allocator) catch unreachable;
    const bond_rings = out.bond_rings.toOwnedSlice(allocator) catch unreachable;
    const in_sssr = out.in_sssr.toOwnedSlice(allocator) catch unreachable;

    return .{
        .allocator = allocator,
        .atom_rings = atom_rings,
        .bond_rings = bond_rings,
        .in_sssr = in_sssr,
        .atom_ring_count = atom_ring_count,
        .bond_ring_count = bond_ring_count,
        .bond_in_ring = bond_in_ring,
    };
}

const testing = std.testing;
const parseRaw = @import("smiles_parser.zig").parseRaw;

fn expectRings(smiles: []const u8, n_rings: usize, n_sssr: usize, sizes: []const usize) !void {
    var m = try parseRaw(testing.allocator, smiles, null);
    defer m.deinit();
    var info = try find(testing.allocator, &m);
    defer info.deinit();
    try testing.expectEqual(n_rings, info.numRings());
    try testing.expectEqual(n_sssr, info.numSssr());
    var got: [64]usize = undefined;
    for (info.atom_rings, 0..) |r, i| got[i] = r.len;
    std.mem.sort(usize, got[0..info.numRings()], {}, std.sort.asc(usize));
    try testing.expectEqualSlices(usize, sizes, got[0..info.numRings()]);

    // Every ring must be a closed walk over existing bonds.
    for (info.atom_rings, info.bond_rings) |atoms, bonds| {
        for (atoms, bonds, 0..) |a, bi, i| {
            const next = atoms[(i + 1) % atoms.len];
            try testing.expectEqual(@as(?BondIdx, bi), m.bondBetween(a, next));
        }
    }
}

test "acyclic" {
    try expectRings("CCCC", 0, 0, &.{});
    try expectRings("", 0, 0, &.{});
}

test "simple and fused rings" {
    try expectRings("C1CCCCC1", 1, 1, &.{6});
    try expectRings("c1ccc2ccccc2c1", 2, 2, &.{ 6, 6 });
    try expectRings("C1CC1CC1CCCC1", 2, 2, &.{ 3, 5 });
    try expectRings("C1CCC2(CC1)CCCC2", 2, 2, &.{ 5, 6 });
}

test "bridged systems" {
    // Norbornane: the six-ring envelope is the sum of the two five-rings.
    try expectRings("C1CC2CCC1C2", 2, 2, &.{ 5, 5 });
    // Bicyclo[2.2.2]octane: three equivalent six-rings, any two form an SSSR.
    try expectRings("C1CC2CCC1CC2", 3, 2, &.{ 6, 6, 6 });
    // Adamantane: four six-rings, three in an SSSR.
    try expectRings("C1C2CC3CC1CC(C2)C3", 4, 3, &.{ 6, 6, 6, 6 });
}

test "cubane has six relevant rings" {
    try expectRings("C12C3C4C1C5C2C3C45", 6, 5, &.{ 4, 4, 4, 4, 4, 4 });
}

test "dative bonds do not close rings" {
    // Ethylenediamine chelate: five-membered ring only through the metal.
    try expectRings("C1C[NH2]->[Cu]<-[NH2]1", 0, 0, &.{});
    try expectRings("C1CC1[NH2]->[Cu]", 1, 1, &.{3});
}

test "ring membership" {
    var m = try parseRaw(testing.allocator, "CC1CC1C=C", null);
    defer m.deinit();
    var info = try find(testing.allocator, &m);
    defer info.deinit();
    try testing.expect(!info.isAtomInRing(0));
    try testing.expect(info.isAtomInRing(1));
    try testing.expect(!info.isBondInRing(0));
    try testing.expect(info.isBondInRing(1));
    try testing.expect(!info.isBondInRing(m.bondBetween(4, 5).?));
    try testing.expectEqual(@as(usize, 3), info.minAtomRingSize(2));
    try testing.expectEqual(@as(usize, 0), info.minAtomRingSize(0));
}

test "large macrocycle" {
    try expectRings("C1CCCCCCCCCCCCCCCCCCC1", 1, 1, &.{20});
}
