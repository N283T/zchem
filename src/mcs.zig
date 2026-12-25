//! Maximum common substructure (MCS) of two or more molecules, the search
//! RDKit's `rdFMCS.FindMCS` does.
//!
//! The common substructure is a connected set of bonds (with the atoms they
//! join) that occurs in every molecule, or in a fraction of them given by
//! `Options.threshold`. It is not an induced subgraph: two atoms of the
//! substructure may be bonded in one molecule and not in another. By default
//! the largest one has the most bonds and, among those, the most atoms
//! (`Options.maximize_bonds`).
//!
//! Atoms and bonds are compared through equivalence classes (`AtomCompare`,
//! `BondCompare`): two atoms can correspond when their classes are equal,
//! and the same for bonds. With `ring_matches_ring_only` ring membership is
//! part of the class of atoms and bonds; with `complete_rings_only` it is
//! part of the class of bonds, and every bond of the substructure that is a
//! ring bond in the molecules must also lie on a ring of the substructure
//! itself, so no ring is left open.
//!
//! The search is a branch and bound in the style of McSplit (McCreesh,
//! Prosser and Trimble 2017), run on bonds instead of atoms. It grows one
//! bond correspondence between the two smallest molecules at a time,
//! starting from a bond pair and always extending from atoms already
//! mapped, so the substructure stays connected. The bonds not yet decided
//! are kept in classes ("domains") of bonds that are interchangeable as far
//! as the mapping so far can tell: same bond class, same atom classes at
//! the ends, same position relative to the mapped atoms. The size of a
//! domain on the two sides bounds how many of its bonds can still be
//! matched, which gives the bound. Every further molecule is checked as the
//! substructure grows (an embedding is kept per molecule and extended, with
//! a full search when extending fails); a branch whose substructure is
//! missing from too many molecules ends there.
//!
//! The answer does not depend on the atom order of the inputs or on their
//! order: molecules are renumbered by canonical rank before the search and
//! ordered by size and canonical SMILES, so equal inputs give equal
//! searches. The SMARTS is written from that numbering.
//!
//! The search can be bounded by a number of steps (`Options.max_steps`),
//! which makes a cut-short result reproducible, and abandoned from outside
//! through `Options.interrupt`. A cut-short result is the best found so far
//! and says so (`Result.canceled`).
//!
//! Differences from RDKit are described in `docs/rdkit-differences.md`
//! ("Maximum common substructure"). Chirality (`MatchChiralTag`), valences,
//! charges and ring fusion options are not available.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const canon = @import("canon.zig");
const query_mod = @import("query.zig");
const smarts_mod = @import("smarts.zig");
const smiles_writer = @import("smiles_writer.zig");
const substructure = @import("substructure.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;
const BondOrder = mol_mod.BondOrder;
const Query = query_mod.Query;

pub const Interrupt = substructure.Interrupt;

/// Which atoms may correspond (RDKit's `AtomCompare`).
pub const AtomCompare = enum {
    /// Same element.
    elements,
    /// Any atom.
    any,
    /// Same isotope label, whatever the element (0 for none).
    isotopes,
};

/// Which bonds may correspond (RDKit's `BondCompare`).
pub const BondCompare = enum {
    /// Same order, an aromatic bond counting as single.
    order,
    /// Same order, aromatic being an order of its own.
    order_exact,
    /// Any bond.
    any,
};

pub const Options = struct {
    atom_compare: AtomCompare = .elements,
    bond_compare: BondCompare = .order,
    /// Ring atoms correspond only to ring atoms and ring bonds only to ring
    /// bonds; chain atoms and bonds likewise.
    ring_matches_ring_only: bool = false,
    /// Ring bonds correspond only to ring bonds, and no ring of a molecule
    /// may be cut open: a bond that is a ring bond in the molecules must lie
    /// on a ring of the common substructure.
    complete_rings_only: bool = false,
    /// Largest means most bonds, then most atoms; false: most atoms, then
    /// most bonds.
    maximize_bonds: bool = true,
    /// Fraction of the molecules that must contain the substructure. At
    /// least two always must.
    threshold: f64 = 1.0,
    /// Stop after this many search steps and return the best substructure
    /// found so far, marked as `canceled`. A step is one node of the search
    /// tree or one step of an embedding search. Null: no limit.
    max_steps: ?u64 = null,
    /// Polled every few thousand steps; see `substructure.Interrupt`.
    interrupt: ?*Interrupt = null,
};

pub const Error = Allocator.Error || error{
    /// Fewer than two molecules.
    TooFewMolecules,
    /// A threshold above 1 or not a number.
    InvalidThreshold,
};

pub const Result = struct {
    allocator: Allocator,
    num_atoms: u32,
    num_bonds: u32,
    /// The substructure as SMARTS, empty when there is none. Atoms are
    /// written as atomic numbers (`[#6]`), with the elements of all
    /// molecules when atoms of any element may correspond (`[#6,#7]`), or as
    /// isotopes (`[13*]`); bonds with the orders found in the molecules
    /// (`-,:`). Ring options add `R`/`!R` to atoms that are not on a ring of
    /// the substructure and `@`/`!@` to bonds.
    smarts: []u8,
    /// `smarts` parsed, null when there is no substructure.
    query: ?Query,
    /// The search was cut short by `max_steps` or `interrupt`: the
    /// substructure is common but may not be the largest. Also set when
    /// the search for a molecule's mapping was cut short, so a null in
    /// `mappings` may then be a molecule that contains the substructure.
    canceled: bool,
    /// For each input molecule, in input order: the atom matching each atom
    /// of `query` (in SMARTS order), or null for a molecule that does not
    /// contain the substructure (possible with a threshold below 1).
    mappings: []?[]AtomIdx,

    pub fn deinit(self: *Result) void {
        self.allocator.free(self.smarts);
        if (self.query) |*q| q.deinit();
        for (self.mappings) |m| if (m) |slice| self.allocator.free(slice);
        self.allocator.free(self.mappings);
        self.* = undefined;
    }
};

/// Finds the maximum common substructure of two or more sanitized
/// molecules. The molecules are not changed apart from their cached ring
/// information.
pub fn findMcs(allocator: Allocator, mols: []const *Mol, options: Options) Error!Result {
    if (mols.len < 2) return error.TooFewMolecules;
    if (!(options.threshold <= 1.0)) return error.InvalidThreshold;

    var arena_state = std.heap.ArenaAllocator.init(allocator);
    defer arena_state.deinit();
    const arena = arena_state.allocator();

    var labels: std.AutoHashMapUnmanaged(u32, u32) = .empty;
    const graphs = try arena.alloc(Graph, mols.len);
    for (mols, graphs, 0..) |m, *g, i| g.* = try Graph.build(arena, m, i, options, &labels);
    std.mem.sort(Graph, graphs, {}, Graph.lessThan);

    const n = mols.len;
    const wanted: usize = @intFromFloat(@ceil(@as(f64, @floatFromInt(n)) * @max(options.threshold, 0.0)));
    const required = @min(n, @max(2, wanted));

    var search = try Search.init(arena, graphs, options, required, labels.count());
    try search.run();
    return search.result(allocator, n);
}

const none: u32 = std.math.maxInt(u32);

/// A molecule as the search sees it: atoms renumbered by canonical rank,
/// bonds sorted by their (renumbered) atoms, classes as small integers.
const Graph = struct {
    /// Position of the molecule in the caller's list.
    input: usize,
    n_atoms: u32,
    n_bonds: u32,
    /// Atom class, numbered densely across all molecules.
    atom_label: []u32,
    atom_in_ring: []bool,
    atomic_num: []u8,
    isotope: []u16,
    /// Bond ends, the lower numbered first.
    begin: []u32,
    end: []u32,
    /// The molecule's own first atom of each bond: the donor of a dative
    /// bond.
    donor: []u32,
    order: []BondOrder,
    bond_label: []u32,
    /// A dative bond whose direction must agree.
    directed: []bool,
    bond_in_ring: []bool,
    /// For a bond in exactly one ring: that ring. `none` otherwise.
    group: []u32,
    /// Indices of bonds with `group[b] != none`.
    grouped_bonds: []u32,
    n_groups: u32,
    /// RDKit's seed weight: ring bond plus ring atoms at its ends.
    weight: []u8,
    adj_start: []u32,
    adj_atom: []u32,
    adj_bond: []u32,
    /// Atom index in the caller's molecule.
    orig_atom: []AtomIdx,
    /// Canonical SMILES, the last tie-breaker of the molecule order.
    smiles: []const u8,

    fn build(arena: Allocator, mol: *Mol, input: usize, options: Options, labels: *std.AutoHashMapUnmanaged(u32, u32)) Allocator.Error!Graph {
        const info = try mol.ringInfo();
        const n = mol.numAtoms();
        const nb = mol.numBonds();
        const rank = try canon.rankAtoms(arena, mol, info, .{ .stereo = false });
        const ring_atoms = options.ring_matches_ring_only;
        const ring_bonds = options.ring_matches_ring_only or options.complete_rings_only;

        var g: Graph = .{
            .input = input,
            .n_atoms = n,
            .n_bonds = nb,
            .atom_label = try arena.alloc(u32, n),
            .atom_in_ring = try arena.alloc(bool, n),
            .atomic_num = try arena.alloc(u8, n),
            .isotope = try arena.alloc(u16, n),
            .begin = try arena.alloc(u32, nb),
            .end = try arena.alloc(u32, nb),
            .donor = try arena.alloc(u32, nb),
            .order = try arena.alloc(BondOrder, nb),
            .bond_label = try arena.alloc(u32, nb),
            .directed = try arena.alloc(bool, nb),
            .bond_in_ring = try arena.alloc(bool, nb),
            .group = try arena.alloc(u32, nb),
            .grouped_bonds = &.{},
            .n_groups = @intCast(info.atom_rings.len),
            .weight = try arena.alloc(u8, nb),
            .adj_start = try arena.alloc(u32, n + 1),
            .adj_atom = try arena.alloc(u32, 2 * nb),
            .adj_bond = try arena.alloc(u32, 2 * nb),
            .orig_atom = try arena.alloc(AtomIdx, n),
            .smiles = try smiles_writer.write(arena, mol, .{}),
        };

        for (mol.atoms.items, 0..) |a, old| {
            const i = rank[old];
            g.orig_atom[i] = @intCast(old);
            g.atomic_num[i] = a.atomic_num;
            g.isotope[i] = a.isotope;
            g.atom_in_ring[i] = info.atom_ring_count[old] > 0;
            var raw: u32 = switch (options.atom_compare) {
                .elements => a.atomic_num,
                .isotopes => a.isotope,
                .any => 0,
            };
            if (ring_atoms) raw = raw * 2 + @intFromBool(g.atom_in_ring[i]);
            const gop = try labels.getOrPut(arena, raw);
            if (!gop.found_existing) gop.value_ptr.* = labels.count() - 1;
            g.atom_label[i] = gop.value_ptr.*;
        }

        // Bonds in the order of their renumbered atoms.
        const order = try arena.alloc(u32, nb);
        for (order, 0..) |*o, i| o.* = @intCast(i);
        const Ctx = struct {
            mol: *const Mol,
            rank: []const u32,
            fn key(self: @This(), b: u32) [2]u32 {
                const bond = self.mol.bonds.items[b];
                const x = self.rank[bond.begin];
                const y = self.rank[bond.end];
                return .{ @min(x, y), @max(x, y) };
            }
            fn lessThan(self: @This(), a: u32, b: u32) bool {
                const ka = self.key(a);
                const kb = self.key(b);
                return ka[0] < kb[0] or (ka[0] == kb[0] and ka[1] < kb[1]);
            }
        };
        std.mem.sort(u32, order, Ctx{ .mol = mol, .rank = rank }, Ctx.lessThan);
        const new_index = try arena.alloc(u32, nb);
        for (order, 0..) |old, i| new_index[old] = @intCast(i);

        @memset(g.group, none);
        for (order, 0..) |old, i| {
            const bond = mol.bonds.items[old];
            // Ends in canonical order: the direction a bond happens to be
            // written in must not steer the search.
            g.begin[i] = @min(rank[bond.begin], rank[bond.end]);
            g.end[i] = @max(rank[bond.begin], rank[bond.end]);
            g.donor[i] = rank[bond.begin];
            g.order[i] = bond.order;
            g.bond_in_ring[i] = info.bond_in_ring[old];
            var raw: u32 = switch (options.bond_compare) {
                .any => 0,
                .order_exact => @backingInt(bond.order),
                .order => @backingInt(if (bond.order == .aromatic) BondOrder.single else bond.order),
            };
            if (ring_bonds) raw = raw * 2 + @intFromBool(g.bond_in_ring[i]);
            g.bond_label[i] = raw;
            g.directed[i] = bond.order == .dative and options.bond_compare != .any;
            g.weight[i] = @as(u8, @intFromBool(g.bond_in_ring[i])) +
                @intFromBool(info.atom_ring_count[bond.begin] > 0) +
                @intFromBool(info.atom_ring_count[bond.end] > 0);
        }
        // A bond in exactly one ring can only lie on a cycle that contains
        // every other bond of that ring that is in no further ring. With a
        // truncated ring set the counts are not complete, so no groups.
        if (!info.truncated) {
            var gb: std.ArrayList(u32) = .empty;
            for (info.bond_rings, 0..) |ring, r| {
                for (ring) |old| {
                    if (info.bond_ring_count[old] == 1) {
                        const ni = new_index[old];
                        g.group[ni] = @intCast(r);
                        try gb.append(arena, ni);
                    }
                }
            }
            g.grouped_bonds = gb.items;
        }

        // Adjacency, neighbours in increasing order.
        @memset(g.adj_start, 0);
        for (0..nb) |b| {
            g.adj_start[g.begin[b] + 1] += 1;
            g.adj_start[g.end[b] + 1] += 1;
        }
        for (0..n) |i| g.adj_start[i + 1] += g.adj_start[i];
        const fill = try arena.dupe(u32, g.adj_start[0..n]);
        for (0..nb) |b| {
            for ([2]u32{ g.begin[b], g.end[b] }) |a| {
                g.adj_atom[fill[a]] = g.other(@intCast(b), a);
                g.adj_bond[fill[a]] = @intCast(b);
                fill[a] += 1;
            }
        }
        for (0..n) |a| {
            const lo = g.adj_start[a];
            const hi = g.adj_start[a + 1];
            // Insertion sort: degrees are small.
            var i = lo + 1;
            while (i < hi) : (i += 1) {
                var j = i;
                while (j > lo and g.adj_atom[j - 1] > g.adj_atom[j]) : (j -= 1) {
                    std.mem.swap(u32, &g.adj_atom[j - 1], &g.adj_atom[j]);
                    std.mem.swap(u32, &g.adj_bond[j - 1], &g.adj_bond[j]);
                }
            }
        }
        return g;
    }

    fn lessThan(_: void, a: Graph, b: Graph) bool {
        if (a.n_bonds != b.n_bonds) return a.n_bonds < b.n_bonds;
        if (a.n_atoms != b.n_atoms) return a.n_atoms < b.n_atoms;
        return std.mem.order(u8, a.smiles, b.smiles) == .lt;
    }

    fn other(g: *const Graph, b: u32, a: u32) u32 {
        return if (g.begin[b] == a) g.end[b] else g.begin[b];
    }

    fn touches(g: *const Graph, b: u32, a: u32) bool {
        return g.begin[b] == a or g.end[b] == a;
    }

    fn nbrAtoms(g: *const Graph, a: u32) []const u32 {
        return g.adj_atom[g.adj_start[a]..g.adj_start[a + 1]];
    }

    fn nbrBonds(g: *const Graph, a: u32) []const u32 {
        return g.adj_bond[g.adj_start[a]..g.adj_start[a + 1]];
    }

    fn bondBetween(g: *const Graph, a: u32, c: u32) ?u32 {
        for (g.nbrAtoms(a), g.nbrBonds(a)) |x, b| {
            if (x == c) return b;
        }
        return null;
    }

    /// Relation of bond `b` to atom `a` for splitting domains: 0 not
    /// touching, 1 touching, 2 touching as the donor of a directed bond.
    fn touchKey(g: *const Graph, b: u32, a: u32) u32 {
        if (!g.touches(b, a)) return 0;
        return 1 + @as(u32, @intFromBool(g.directed[b] and g.donor[b] == a));
    }
};

/// Bond `x` of `g`, read from its atom `xa`, may correspond to bond `y` of
/// `t` read from `ya`.
fn bondsCompatible(g: *const Graph, x: u32, xa: u32, t: *const Graph, y: u32, ya: u32) bool {
    if (g.bond_label[x] != t.bond_label[y]) return false;
    if (!g.directed[x]) return true;
    return (g.donor[x] == xa) == (t.donor[y] == ya);
}

const Score = struct { bonds: u32, atoms: u32 };

/// Unmatched bonds of the first two molecules that are interchangeable
/// given the mapping so far, as contiguous slices of `Search.g_bonds` and
/// `Search.h_bonds` refined in place.
const Domain = struct {
    g_start: u32,
    g_len: u32,
    h_start: u32,
    h_len: u32,
    /// The bonds touch a mapped atom.
    adjacent: bool,
    /// The bonds join two mapped atoms: one bond on each side.
    closure: bool,
    /// Position in `Search.active_doms`, or `none` when inactive.
    active_pos: u32,
    /// Position in `Search.adj_doms`, or `none` when not active and adjacent.
    adj_pos: u32,
};

const DomUndo = union(enum) {
    swap_g: struct { p1: u32, p2: u32 },
    swap_h: struct { p1: u32, p2: u32 },
    set_g_dom: struct { bond: u32, old_dom: u32 },
    set_h_dom: struct { bond: u32, old_dom: u32 },
    dom_state: struct { di: u32, g_len: u32, h_len: u32, was_active: bool },
};

const FramePhase = enum(u8) { enter, next_match, after_match, after_exclude };

const Frame = struct {
    phase: FramePhase = .enter,
    closure: bool = false,
    has_z: bool = false,
    limit: Score = .{ .bonds = 0, .atoms = 0 },
    di: u32 = none,
    e: u32 = none,
    h_start: u32 = 0,
    h_len: u32 = 0,
    k: u32 = 0,
    hb: u32 = none,
    z: u32 = none,
    t: u32 = none,
    dom_mark: u32 = 0,
    dom_undo_mark: u32 = 0,
    undo_mark: u32 = 0,
};

const TouchedBond = struct { dom: u32, bond: u32, key: u8 };

const Undo = union(enum) {
    extend: struct { t: u32, z: u32, w: u32 },
    full: struct { t: u32, offset: u32 },
    kill: u32,
};

const Best = struct {
    score: Score = .{ .bonds = 0, .atoms = 0 },
    /// Graph holding the substructure, and its bonds and atoms there.
    q: usize = 0,
    bonds_buf: []u32 = &.{},
    atoms_buf: []u32 = &.{},
    n_bonds: usize = 0,
    n_atoms: usize = 0,
    /// Pre-allocated per-graph mapping storage; `has_map[i]` says whether
    /// graph `i` currently holds a mapping for the best substructure.
    maps_buf: [][]u32 = &.{},
    has_map: []bool = &.{},

    fn bonds(self: *const Best) []const u32 {
        return self.bonds_buf[0..self.n_bonds];
    }

    fn atoms(self: *const Best) []const u32 {
        return self.atoms_buf[0..self.n_atoms];
    }
};

const Search = struct {
    /// Below this size `bound` runs the exact reachability BFS on every
    /// search node (preserving ordinary molecule behavior); above it, `bound`
    /// uses the O(1) domain sum and runs reachability amortized once per
    /// `g.n_bonds` steps.
    const exact_reach_limit: u32 = 512;

    arena: Allocator,
    opts: Options,
    graphs: []Graph,
    required: usize,
    cro: bool,

    // The current pair and the molecules checked alongside.
    qi: usize = 0,
    pi: usize = 0,
    g: *const Graph = undefined,
    h: *const Graph = undefined,
    others: []u32 = &.{},
    need: usize = 0,

    map_g: []u32,
    map_h: []u32,
    in_s: []bool,
    in_s_h: []bool,
    mapped: std.ArrayList(u32) = .empty,
    matched_bonds: std.ArrayList(u32) = .empty,
    n_matched: u32 = 0,
    n_matched_ring_bonds: u32 = 0,

    emb: [][]u32,
    inv: [][]u32,
    alive: []bool,
    n_alive: usize = 0,
    undo: std.ArrayList(Undo) = .empty,
    saved: std.ArrayList(u32) = .empty,

    // In-place domain partition and its undo trail.
    g_bonds: []u32,
    g_pos: []u32,
    g_dom: []u32,
    h_bonds: []u32,
    h_pos: []u32,
    h_dom: []u32,
    doms: std.ArrayList(Domain) = .empty,
    active_doms: std.ArrayList(u32) = .empty,
    adj_doms: std.ArrayList(u32) = .empty,
    dom_undo: std.ArrayList(DomUndo) = .empty,
    sum_min_bonds: u32 = 0,

    // Iterative search stack and scratch for in-place refinement.
    frames: std.ArrayList(Frame) = .empty,
    touched_g: std.ArrayList(TouchedBond) = .empty,
    touched_h: std.ArrayList(TouchedBond) = .empty,
    cro_drop: std.ArrayList(u32) = .empty,

    epoch: u32 = 0,
    g_bond_mark: []u32,
    g_atom_mark: []u32,
    h_bond_mark: []u32,
    h_atom_mark: []u32,
    queue_g: []u32,
    queue_h: []u32,
    count_g: []u32,
    count_h: []u32,
    dead_g: []u32,
    dead_h: []u32,
    steps_since_reach: u64 = 0,

    // Reusable buffers for iterative bridge detection (`ringsClosed`).
    bridge_flags: []bool,
    bridge_disc: []u32,
    bridge_low: []u32,
    bridge_stack: std.ArrayList(BridgeFrame) = .empty,

    // Embedding search (iterative).
    ord: []u32,
    pos: []u32,
    par_atom: []u32,
    par_bond: []u32,
    clo_start: []u32,
    clo: std.ArrayList([2]u32) = .empty,
    embed_idx: []u32,

    steps: u64 = 0,
    stopped: bool = false,
    canceled: bool = false,
    best: Best = .{},

    fn init(arena: Allocator, graphs: []Graph, opts: Options, required: usize, n_labels: usize) Allocator.Error!Search {
        var max_atoms: usize = 1;
        var max_bonds: usize = 1;
        var max_groups: usize = 1;
        for (graphs) |g| {
            max_atoms = @max(max_atoms, g.n_atoms);
            max_bonds = @max(max_bonds, g.n_bonds);
            max_groups = @max(max_groups, g.n_groups);
        }
        const n = graphs.len;
        var s: Search = .{
            .arena = arena,
            .opts = opts,
            .graphs = graphs,
            .required = required,
            .cro = opts.complete_rings_only,
            .map_g = try arena.alloc(u32, max_atoms),
            .map_h = try arena.alloc(u32, max_atoms),
            .in_s = try arena.alloc(bool, max_bonds),
            .in_s_h = try arena.alloc(bool, max_bonds),
            .emb = try arena.alloc([]u32, n),
            .inv = try arena.alloc([]u32, n),
            .alive = try arena.alloc(bool, n),
            .g_bonds = try arena.alloc(u32, max_bonds),
            .g_pos = try arena.alloc(u32, max_bonds),
            .g_dom = try arena.alloc(u32, max_bonds),
            .h_bonds = try arena.alloc(u32, max_bonds),
            .h_pos = try arena.alloc(u32, max_bonds),
            .h_dom = try arena.alloc(u32, max_bonds),
            .g_bond_mark = try arena.alloc(u32, max_bonds),
            .g_atom_mark = try arena.alloc(u32, max_atoms),
            .h_bond_mark = try arena.alloc(u32, max_bonds),
            .h_atom_mark = try arena.alloc(u32, max_atoms),
            .queue_g = try arena.alloc(u32, max_atoms),
            .queue_h = try arena.alloc(u32, max_atoms),
            .count_g = try arena.alloc(u32, @max(n_labels, 1)),
            .count_h = try arena.alloc(u32, @max(n_labels, 1)),
            .dead_g = try arena.alloc(u32, max_groups),
            .dead_h = try arena.alloc(u32, max_groups),
            .bridge_flags = try arena.alloc(bool, max_bonds),
            .bridge_disc = try arena.alloc(u32, max_atoms),
            .bridge_low = try arena.alloc(u32, max_atoms),
            .ord = try arena.alloc(u32, max_atoms),
            .pos = try arena.alloc(u32, max_atoms),
            .par_atom = try arena.alloc(u32, max_atoms),
            .par_bond = try arena.alloc(u32, max_atoms),
            .clo_start = try arena.alloc(u32, max_atoms + 1),
            .embed_idx = try arena.alloc(u32, max_atoms),
        };
        for (s.emb, s.inv) |*e, *v| {
            e.* = try arena.alloc(u32, max_atoms);
            v.* = try arena.alloc(u32, max_atoms);
        }
        for ([_][]u32{ s.g_bond_mark, s.g_atom_mark, s.h_bond_mark, s.h_atom_mark, s.dead_g, s.dead_h }) |m| @memset(m, 0);
        @memset(s.count_g, 0);
        @memset(s.count_h, 0);
        s.best.bonds_buf = try arena.alloc(u32, max_bonds);
        s.best.atoms_buf = try arena.alloc(u32, max_atoms);
        s.best.maps_buf = try arena.alloc([]u32, n);
        s.best.has_map = try arena.alloc(bool, n);
        @memset(s.best.has_map, false);
        for (s.best.maps_buf) |*m| m.* = try arena.alloc(u32, max_atoms);
        return s;
    }

    fn better(self: *const Search, a: Score, b: Score) bool {
        if (self.opts.maximize_bonds) return a.bonds > b.bonds or (a.bonds == b.bonds and a.atoms > b.atoms);
        return a.atoms > b.atoms or (a.atoms == b.atoms and a.bonds > b.bonds);
    }

    fn canImprove(self: *const Search, limit: Score) bool {
        return self.better(limit, self.best.score);
    }

    /// Counts a step; true once the search must end.
    fn tick(self: *Search) bool {
        if (self.stopped) return true;
        self.steps += 1;
        if (self.opts.max_steps) |limit| {
            if (self.steps > limit) self.stop();
        }
        if (self.opts.interrupt) |interrupt| {
            if (interrupt.interrupted or (self.steps & 0xfff == 0 and interrupt.requested())) {
                interrupt.interrupted = true;
                self.stop();
            }
        }
        return self.stopped;
    }

    fn stop(self: *Search) void {
        self.stopped = true;
        self.canceled = true;
    }

    fn run(self: *Search) Error!void {
        const n = self.graphs.len;
        const last_q = n - self.required;
        // The molecules containing the substructure are a set of at least
        // `required`; its first two in search order are the pair searched,
        // the rest come after the second.
        for (0..last_q + 1) |qi| {
            if (self.graphs[qi].n_atoms == 0) continue;
            for (qi + 1..last_q + 2) |pi| {
                if (self.stopped) break;
                if (!self.canImprove(self.labelBound(&self.graphs[qi], &self.graphs[pi]))) continue;
                try self.runPair(qi, pi);
            }
        }
        if (self.best.score.bonds == 0) try self.singleAtom() else try self.mapRest();
    }

    /// Steps allowed for finding the substructure in a molecule that was
    /// not part of the search that found it.
    const map_rest_budget = 1_000_000;

    /// With a threshold below 1 the substructure may also occur in
    /// molecules the winning search did not check; finds it there.
    fn mapRest(self: *Search) Allocator.Error!void {
        var missing: std.ArrayList(u32) = .empty;
        for (self.best.has_map, 0..) |has, i| {
            if (!has) try missing.append(self.arena, @intCast(i));
        }
        if (missing.items.len == 0) return;
        const q = &self.graphs[self.best.q];
        self.qi = self.best.q;
        self.g = q;
        @memset(self.in_s[0..q.n_bonds], false);
        for (self.best.bonds()) |b| self.in_s[b] = true;
        self.mapped.clearRetainingCapacity();
        try self.mapped.appendSlice(self.arena, self.best.atoms());
        self.others = missing.items;
        self.undo.clearRetainingCapacity();
        self.saved.clearRetainingCapacity();
        const stopped = self.stopped;
        const canceled = self.canceled;
        const limit = self.opts.max_steps;
        // An embedding cut short leaves a molecule without a mapping that
        // may contain the substructure: the result is then incomplete.
        var cut = false;
        defer {
            self.stopped = stopped;
            self.canceled = canceled or cut;
            self.opts.max_steps = limit;
        }
        for (missing.items, 0..) |gi, k| {
            @memset(self.emb[k][0..q.n_atoms], none);
            @memset(self.inv[k][0..self.graphs[gi].n_atoms], none);
            self.stopped = false;
            self.opts.max_steps = self.steps + map_rest_budget;
            if (try self.fullEmbed(@intCast(k))) {
                @memcpy(self.best.maps_buf[gi][0..q.n_atoms], self.emb[k][0..q.n_atoms]);
                self.best.has_map[gi] = true;
            } else if (self.stopped) cut = true;
            if (self.opts.interrupt) |i| if (i.interrupted) break;
        }
        self.undoTo(0);
    }

    /// Bound from counting bond and atom classes alone.
    fn labelBound(self: *Search, g: *const Graph, h: *const Graph) Score {
        var bonds: u32 = 0;
        var used = std.AutoHashMapUnmanaged(u32, i64).empty;
        defer used.deinit(self.arena);
        for (g.bond_label[0..g.n_bonds]) |l| {
            const gop = used.getOrPut(self.arena, l) catch return .{ .bonds = std.math.maxInt(u32), .atoms = std.math.maxInt(u32) };
            if (!gop.found_existing) gop.value_ptr.* = 0;
            gop.value_ptr.* += 1;
        }
        for (h.bond_label[0..h.n_bonds]) |l| {
            if (used.getPtr(l)) |c| {
                if (c.* > 0) {
                    c.* -= 1;
                    bonds += 1;
                }
            }
        }
        var atoms: u32 = 0;
        for (g.atom_label[0..g.n_atoms]) |l| self.count_g[l] += 1;
        for (h.atom_label[0..h.n_atoms]) |l| {
            if (self.count_g[l] > 0) {
                self.count_g[l] -= 1;
                atoms += 1;
            }
        }
        for (g.atom_label[0..g.n_atoms]) |l| self.count_g[l] = 0;
        return .{ .bonds = bonds, .atoms = @min(atoms, bonds + 1) };
    }

    // ------------------------------------------------------------------
    // In-place domain partition helpers

    fn activateDom(self: *Search, di: u32) Allocator.Error!void {
        const d = &self.doms.items[di];
        std.debug.assert(d.active_pos == none);
        d.active_pos = @intCast(self.active_doms.items.len);
        try self.active_doms.append(self.arena, di);
        if (d.adjacent) {
            d.adj_pos = @intCast(self.adj_doms.items.len);
            try self.adj_doms.append(self.arena, di);
        }
        self.sum_min_bonds += @min(d.g_len, d.h_len);
    }

    fn deactivateDom(self: *Search, di: u32) void {
        const d = &self.doms.items[di];
        std.debug.assert(d.active_pos != none);
        self.sum_min_bonds -= @min(d.g_len, d.h_len);
        const ap = d.active_pos;
        const last = self.active_doms.pop().?;
        if (ap < self.active_doms.items.len) {
            self.active_doms.items[ap] = last;
            self.doms.items[last].active_pos = ap;
        }
        d.active_pos = none;
        if (d.adj_pos != none) {
            const jp = d.adj_pos;
            const jlast = self.adj_doms.pop().?;
            if (jp < self.adj_doms.items.len) {
                self.adj_doms.items[jp] = jlast;
                self.doms.items[jlast].adj_pos = jp;
            }
            d.adj_pos = none;
        }
    }

    fn updateDomLen(self: *Search, di: u32, new_g: u32, new_h: u32) void {
        const d = &self.doms.items[di];
        if (d.active_pos != none) {
            if (new_g == 0 or new_h == 0) {
                self.deactivateDom(di);
                d.g_len = new_g;
                d.h_len = new_h;
                return;
            }
            const old_min = @min(d.g_len, d.h_len);
            const new_min = @min(new_g, new_h);
            self.sum_min_bonds = self.sum_min_bonds - old_min + new_min;
        }
        d.g_len = new_g;
        d.h_len = new_h;
    }

    fn saveDomState(self: *Search, di: u32) Allocator.Error!void {
        const d = self.doms.items[di];
        try self.dom_undo.append(self.arena, .{ .dom_state = .{
            .di = di,
            .g_len = d.g_len,
            .h_len = d.h_len,
            .was_active = d.active_pos != none,
        } });
    }

    fn swapG(self: *Search, p1: u32, p2: u32) Allocator.Error!void {
        if (p1 == p2) return;
        const b1 = self.g_bonds[p1];
        const b2 = self.g_bonds[p2];
        self.g_bonds[p1] = b2;
        self.g_bonds[p2] = b1;
        self.g_pos[b1] = p2;
        self.g_pos[b2] = p1;
        try self.dom_undo.append(self.arena, .{ .swap_g = .{ .p1 = p1, .p2 = p2 } });
    }

    fn swapH(self: *Search, p1: u32, p2: u32) Allocator.Error!void {
        if (p1 == p2) return;
        const b1 = self.h_bonds[p1];
        const b2 = self.h_bonds[p2];
        self.h_bonds[p1] = b2;
        self.h_bonds[p2] = b1;
        self.h_pos[b1] = p2;
        self.h_pos[b2] = p1;
        try self.dom_undo.append(self.arena, .{ .swap_h = .{ .p1 = p1, .p2 = p2 } });
    }

    fn setGDom(self: *Search, bond: u32, new_dom: u32) Allocator.Error!void {
        const old = self.g_dom[bond];
        if (old == new_dom) return;
        self.g_dom[bond] = new_dom;
        try self.dom_undo.append(self.arena, .{ .set_g_dom = .{ .bond = bond, .old_dom = old } });
    }

    fn setHDom(self: *Search, bond: u32, new_dom: u32) Allocator.Error!void {
        const old = self.h_dom[bond];
        if (old == new_dom) return;
        self.h_dom[bond] = new_dom;
        try self.dom_undo.append(self.arena, .{ .set_h_dom = .{ .bond = bond, .old_dom = old } });
    }

    fn removeBondG(self: *Search, b: u32) Allocator.Error!void {
        const di = self.g_dom[b];
        if (di == none) return;
        const d = &self.doms.items[di];
        if (d.active_pos == none) return;
        try self.saveDomState(di);
        const last_pos = d.g_start + d.g_len - 1;
        try self.swapG(self.g_pos[b], last_pos);
        try self.setGDom(b, none);
        self.updateDomLen(di, d.g_len - 1, d.h_len);
    }

    fn removeBondH(self: *Search, b: u32) Allocator.Error!void {
        const di = self.h_dom[b];
        if (di == none) return;
        const d = &self.doms.items[di];
        if (d.active_pos == none) return;
        try self.saveDomState(di);
        const last_pos = d.h_start + d.h_len - 1;
        try self.swapH(self.h_pos[b], last_pos);
        try self.setHDom(b, none);
        self.updateDomLen(di, d.g_len, d.h_len - 1);
    }

    fn undoDom(self: *Search, dom_mark: usize, undo_mark: usize) void {
        // Deactivate and discard domains created since `dom_mark`.
        var di = self.doms.items.len;
        while (di > dom_mark) {
            di -= 1;
            if (self.doms.items[di].active_pos != none) self.deactivateDom(@intCast(di));
        }
        self.doms.shrinkRetainingCapacity(dom_mark);
        while (self.dom_undo.items.len > undo_mark) {
            switch (self.dom_undo.pop().?) {
                .swap_g => |x| {
                    const b1 = self.g_bonds[x.p1];
                    const b2 = self.g_bonds[x.p2];
                    self.g_bonds[x.p1] = b2;
                    self.g_bonds[x.p2] = b1;
                    self.g_pos[b1] = x.p2;
                    self.g_pos[b2] = x.p1;
                },
                .swap_h => |x| {
                    const b1 = self.h_bonds[x.p1];
                    const b2 = self.h_bonds[x.p2];
                    self.h_bonds[x.p1] = b2;
                    self.h_bonds[x.p2] = b1;
                    self.h_pos[b1] = x.p2;
                    self.h_pos[b2] = x.p1;
                },
                .set_g_dom => |x| self.g_dom[x.bond] = x.old_dom,
                .set_h_dom => |x| self.h_dom[x.bond] = x.old_dom,
                .dom_state => |x| {
                    if (x.di >= dom_mark) continue;
                    const d = &self.doms.items[x.di];
                    if (x.was_active) {
                        if (d.active_pos == none) {
                            d.g_len = x.g_len;
                            d.h_len = x.h_len;
                            // Active and adjacent lists already have capacity.
                            d.active_pos = @intCast(self.active_doms.items.len);
                            self.active_doms.appendAssumeCapacity(x.di);
                            if (d.adjacent) {
                                d.adj_pos = @intCast(self.adj_doms.items.len);
                                self.adj_doms.appendAssumeCapacity(x.di);
                            }
                            self.sum_min_bonds += @min(x.g_len, x.h_len);
                        } else {
                            self.updateDomLen(x.di, x.g_len, x.h_len);
                        }
                    } else {
                        if (d.active_pos != none) self.deactivateDom(x.di);
                        d.g_len = x.g_len;
                        d.h_len = x.h_len;
                    }
                },
            }
        }
    }

    fn runPair(self: *Search, qi: usize, pi: usize) Error!void {
        const g = &self.graphs[qi];
        const h = &self.graphs[pi];
        self.qi = qi;
        self.pi = pi;
        self.g = g;
        self.h = h;
        const first_other: u32 = @intCast(pi + 1);
        self.others = try self.arena.alloc(u32, self.graphs.len - first_other);
        for (self.others, 0..) |*o, k| o.* = first_other + @as(u32, @intCast(k));
        self.need = self.required - 2;
        self.n_alive = self.others.len;
        for (self.others, 0..) |o, k| {
            self.alive[k] = true;
            @memset(self.emb[k][0..g.n_atoms], none);
            @memset(self.inv[k][0..self.graphs[o].n_atoms], none);
        }
        @memset(self.map_g[0..g.n_atoms], none);
        @memset(self.map_h[0..h.n_atoms], none);
        @memset(self.in_s[0..g.n_bonds], false);
        @memset(self.in_s_h[0..h.n_bonds], false);
        @memset(self.g_dom[0..g.n_bonds], none);
        @memset(self.h_dom[0..h.n_bonds], none);
        self.mapped.clearRetainingCapacity();
        self.matched_bonds.clearRetainingCapacity();
        self.n_matched = 0;
        self.n_matched_ring_bonds = 0;
        self.doms.clearRetainingCapacity();
        self.active_doms.clearRetainingCapacity();
        self.adj_doms.clearRetainingCapacity();
        self.dom_undo.clearRetainingCapacity();
        self.sum_min_bonds = 0;
        self.undo.clearRetainingCapacity();
        self.saved.clearRetainingCapacity();

        // Root domains: bonds grouped by bond class and the classes of
        // their ends (in direction for directed bonds).
        const Key = struct { label: u32, a: u32, b: u32 };
        var groups: std.AutoArrayHashMapUnmanaged(Key, struct { g: std.ArrayList(u32), h: std.ArrayList(u32) }) = .empty;
        const rootKey = struct {
            fn f(gr: *const Graph, b: u32) Key {
                const la = gr.atom_label[gr.begin[b]];
                const lb = gr.atom_label[gr.end[b]];
                if (gr.directed[b]) {
                    const acceptor = gr.other(b, gr.donor[b]);
                    return .{ .label = gr.bond_label[b] * 2 + 1, .a = gr.atom_label[gr.donor[b]], .b = gr.atom_label[acceptor] };
                }
                return .{ .label = gr.bond_label[b] * 2, .a = @min(la, lb), .b = @max(la, lb) };
            }
        }.f;
        for (0..g.n_bonds) |b| {
            const gop = try groups.getOrPut(self.arena, rootKey(g, @intCast(b)));
            if (!gop.found_existing) gop.value_ptr.* = .{ .g = .empty, .h = .empty };
            try gop.value_ptr.g.append(self.arena, @intCast(b));
        }
        for (0..h.n_bonds) |b| {
            if (groups.getPtr(rootKey(h, @intCast(b)))) |grp| try grp.h.append(self.arena, @intCast(b));
        }

        // Lay out root domains contiguously in `g_bonds` and `h_bonds`.
        var g_fill: u32 = 0;
        var h_fill: u32 = 0;
        for (groups.values()) |grp| {
            if (grp.h.items.len == 0) continue;
            const di: u32 = @intCast(self.doms.items.len);
            const g_start = g_fill;
            for (grp.g.items) |b| {
                self.g_bonds[g_fill] = b;
                self.g_pos[b] = g_fill;
                self.g_dom[b] = di;
                g_fill += 1;
            }
            const h_start = h_fill;
            for (grp.h.items) |b| {
                self.h_bonds[h_fill] = b;
                self.h_pos[b] = h_fill;
                self.h_dom[b] = di;
                h_fill += 1;
            }
            try self.doms.append(self.arena, .{
                .g_start = g_start,
                .g_len = @intCast(grp.g.items.len),
                .h_start = h_start,
                .h_len = @intCast(grp.h.items.len),
                .adjacent = false,
                .closure = false,
                .active_pos = none,
                .adj_pos = none,
            });
            try self.activateDom(di);
        }

        // Starting bonds: ring bonds first (as RDKit orders its seeds),
        // then the rarer kinds.
        var roots: std.ArrayList(u32) = .empty;
        for (0..g.n_bonds) |b| {
            if (self.g_dom[b] != none) try roots.append(self.arena, @intCast(b));
        }
        const RootCtx = struct {
            g: *const Graph,
            g_dom: []const u32,
            doms: []const Domain,
            fn lessThan(c: @This(), a: u32, b: u32) bool {
                if (c.g.weight[a] != c.g.weight[b]) return c.g.weight[a] > c.g.weight[b];
                const ha = c.doms[c.g_dom[a]].h_len;
                const hb = c.doms[c.g_dom[b]].h_len;
                if (ha != hb) return ha < hb;
                return a < b;
            }
        };
        std.mem.sort(u32, roots.items, RootCtx{ .g = g, .g_dom = self.g_dom, .doms = self.doms.items }, RootCtx.lessThan);

        for (roots.items) |e| {
            if (self.stopped) return;
            const left = self.sum_min_bonds;
            if (!self.canImprove(.{ .bonds = left, .atoms = left + 1 })) break;

            const di = self.g_dom[e];
            if (di == none or self.doms.items[di].active_pos == none) continue;
            const d = self.doms.items[di];
            const h_start = d.h_start;
            const h_len = d.h_len;
            const u = g.begin[e];
            const v = g.end[e];
            var hk: u32 = 0;
            while (hk < h_len) : (hk += 1) {
                const hb = self.h_bonds[h_start + hk];
                const x = h.begin[hb];
                const y = h.end[hb];
                if (g.atom_label[u] == h.atom_label[x] and g.atom_label[v] == h.atom_label[y] and
                    bondsCompatible(g, e, u, h, hb, x))
                {
                    try self.rootBranch(e, hb, u, v, x, y);
                }
                if (self.stopped or !self.canImprove(.{ .bonds = left, .atoms = left + 1 })) return;
                if (g.atom_label[u] == h.atom_label[y] and g.atom_label[v] == h.atom_label[x] and
                    bondsCompatible(g, e, u, h, hb, y))
                {
                    try self.rootBranch(e, hb, u, v, y, x);
                }
                if (self.stopped or !self.canImprove(.{ .bonds = left, .atoms = left + 1 })) return;
            }
            // Permanently exclude `e` from subsequent root trials; undo trail
            // stays bounded by clearing once the permanent edit is done.
            try self.removeBondG(e);
            self.dom_undo.clearRetainingCapacity();
        }
    }

    fn rootBranch(self: *Search, e: u32, hb: u32, u: u32, v: u32, x: u32, y: u32) Error!void {
        const dom_mark = self.doms.items.len;
        const dom_undo_mark = self.dom_undo.items.len;
        const undo_mark = self.undo.items.len;
        defer {
            self.undoDom(dom_mark, dom_undo_mark);
            self.undoTo(undo_mark);
        }
        self.map_g[u] = x;
        self.map_g[v] = y;
        self.map_h[x] = u;
        self.map_h[y] = v;
        self.in_s[e] = true;
        self.in_s_h[hb] = true;
        self.n_matched = 1;
        self.n_matched_ring_bonds = @intFromBool(self.g.bond_in_ring[e]);
        try self.mapped.append(self.arena, u);
        try self.mapped.append(self.arena, v);
        try self.matched_bonds.append(self.arena, e);
        defer {
            self.map_g[u] = none;
            self.map_g[v] = none;
            self.map_h[x] = none;
            self.map_h[y] = none;
            self.in_s[e] = false;
            self.in_s_h[hb] = false;
            self.n_matched = 0;
            self.n_matched_ring_bonds = 0;
            self.mapped.clearRetainingCapacity();
            self.matched_bonds.clearRetainingCapacity();
        }
        if (self.others.len > 0 and !try self.verify(e, null)) return;
        try self.refine(e, hb, &.{ u, v }, &.{ x, y });
        if (self.cro and !try self.applyCro()) return;
        // Force a fresh reachability bound at the root of each seed.
        self.steps_since_reach = self.g.n_bonds;
        try self.exploreIterative();
    }

    /// Iterative branch-and-bound search (no call-stack recursion).
    fn exploreIterative(self: *Search) Error!void {
        const g = self.g;
        const h = self.h;
        self.frames.clearRetainingCapacity();
        try self.frames.append(self.arena, .{});

        while (self.frames.items.len > 0) {
            const f = &self.frames.items[self.frames.items.len - 1];
            switch (f.phase) {
                .enter => {
                    if (self.tick()) {
                        try self.maybeRecord();
                        _ = self.frames.pop();
                        continue;
                    }
                    const limit = self.bound();
                    if (!self.canImprove(limit)) {
                        _ = self.frames.pop();
                        continue;
                    }
                    const need_eager_record = self.cro and self.n_matched_ring_bonds > 0;
                    if (need_eager_record) try self.maybeRecord();
                    const di = self.choose() orelse {
                        if (!need_eager_record) try self.maybeRecord();
                        _ = self.frames.pop();
                        continue;
                    };
                    const d = self.doms.items[di];
                    f.limit = limit;
                    f.di = di;
                    f.e = self.g_bonds[d.g_start];
                    f.h_start = d.h_start;
                    f.h_len = d.h_len;
                    f.closure = d.closure;
                    f.k = 0;
                    f.phase = .next_match;
                },
                .next_match => {
                    if (self.stopped) {
                        try self.maybeRecord();
                        _ = self.frames.pop();
                        continue;
                    }
                    if (!self.canImprove(f.limit)) {
                        _ = self.frames.pop();
                        continue;
                    }
                    if (f.k < f.h_len) {
                        const e = f.e;
                        const hb = self.h_bonds[f.h_start + f.k];
                        f.k += 1;
                        f.hb = hb;
                        f.dom_mark = @intCast(self.doms.items.len);
                        f.dom_undo_mark = @intCast(self.dom_undo.items.len);
                        f.undo_mark = @intCast(self.undo.items.len);
                        var z: ?u32 = null;
                        var t: u32 = none;
                        if (!f.closure) {
                            const u = if (self.map_g[g.begin[e]] != none) g.begin[e] else g.end[e];
                            z = g.other(e, u);
                            t = h.other(hb, self.map_g[u]);
                            self.map_g[z.?] = t;
                            self.map_h[t] = z.?;
                            try self.mapped.append(self.arena, z.?);
                        }
                        f.has_z = z != null;
                        f.z = z orelse none;
                        f.t = t;
                        self.in_s[e] = true;
                        self.in_s_h[hb] = true;
                        self.n_matched += 1;
                        self.n_matched_ring_bonds += @intFromBool(g.bond_in_ring[e]);
                        try self.matched_bonds.append(self.arena, e);
                        f.phase = .after_match;

                        if (self.others.len > 0 and !try self.verify(e, z)) continue;
                        if (z) |a| try self.refine(e, hb, &.{a}, &.{t}) else try self.refine(e, hb, &.{}, &.{});
                        if (self.cro and !try self.applyCro()) continue;
                        try self.frames.append(self.arena, .{});
                        continue;
                    }
                    // Between two molecules a closure is always worth taking;
                    // checked against more, leaving it out may let the rest fit.
                    if (f.closure and self.others.len == 0) {
                        _ = self.frames.pop();
                        continue;
                    }
                    f.dom_mark = @intCast(self.doms.items.len);
                    f.dom_undo_mark = @intCast(self.dom_undo.items.len);
                    f.phase = .after_exclude;
                    try self.removeBondG(f.e);
                    if (self.cro and !try self.applyCro()) continue;
                    try self.frames.append(self.arena, .{});
                },
                .after_match => {
                    const e = f.e;
                    const hb = f.hb;
                    self.in_s[e] = false;
                    self.in_s_h[hb] = false;
                    self.n_matched -= 1;
                    self.n_matched_ring_bonds -= @intFromBool(g.bond_in_ring[e]);
                    _ = self.matched_bonds.pop();
                    if (f.has_z) {
                        self.map_g[f.z] = none;
                        self.map_h[f.t] = none;
                        _ = self.mapped.pop();
                    }
                    self.undoDom(f.dom_mark, f.dom_undo_mark);
                    self.undoTo(f.undo_mark);
                    f.phase = .next_match;
                },
                .after_exclude => {
                    self.undoDom(f.dom_mark, f.dom_undo_mark);
                    _ = self.frames.pop();
                },
            }
        }
    }

    /// Splits only the domains that contain bonds touching the newly mapped
    /// atoms (`zs` in the first molecule, `ts` in the second), in place,
    /// leaving untouched bonds where they are.
    fn refine(self: *Search, skip_g: u32, skip_h: u32, zs: []const u32, ts: []const u32) Allocator.Error!void {
        try self.removeBondG(skip_g);
        try self.removeBondH(skip_h);
        if (zs.len == 0) return;

        const g = self.g;
        const h = self.h;
        self.epoch += 1;
        const ep = self.epoch;
        self.touched_g.clearRetainingCapacity();
        self.touched_h.clearRetainingCapacity();

        for (zs) |z| {
            for (g.nbrBonds(z)) |b| {
                if (self.g_bond_mark[b] == ep) continue;
                self.g_bond_mark[b] = ep;
                const di = self.g_dom[b];
                if (di == none or self.doms.items[di].active_pos == none) continue;
                try self.touched_g.append(self.arena, .{ .dom = di, .bond = b, .key = @intCast(keyOf(g, b, zs)) });
            }
        }
        for (ts) |t| {
            for (h.nbrBonds(t)) |b| {
                if (self.h_bond_mark[b] == ep) continue;
                self.h_bond_mark[b] = ep;
                const di = self.h_dom[b];
                if (di == none or self.doms.items[di].active_pos == none) continue;
                try self.touched_h.append(self.arena, .{ .dom = di, .bond = b, .key = @intCast(keyOf(h, b, ts)) });
            }
        }
        if (self.touched_g.items.len == 0 and self.touched_h.items.len == 0) return;

        const cmp = struct {
            fn lt(_: void, a: TouchedBond, b: TouchedBond) bool {
                if (a.dom != b.dom) return a.dom < b.dom;
                if (a.key != b.key) return a.key < b.key;
                return a.bond < b.bond;
            }
        }.lt;
        std.sort.insertion(TouchedBond, self.touched_g.items, {}, cmp);
        std.sort.insertion(TouchedBond, self.touched_h.items, {}, cmp);

        // Two-pointer merge over touched domains (in ascending domain index).
        var gi: usize = 0;
        var hi: usize = 0;
        const tg = self.touched_g.items;
        const th = self.touched_h.items;
        while (gi < tg.len or hi < th.len) {
            const di = if (gi < tg.len and hi < th.len)
                @min(tg[gi].dom, th[hi].dom)
            else if (gi < tg.len)
                tg[gi].dom
            else
                th[hi].dom;
            const gs_lo = gi;
            while (gi < tg.len and tg[gi].dom == di) gi += 1;
            const hs_lo = hi;
            while (hi < th.len and th[hi].dom == di) hi += 1;
            try self.splitDomain(di, tg[gs_lo..gi], th[hs_lo..hi]);
        }
    }

    fn splitDomain(self: *Search, di: u32, g_items: []const TouchedBond, h_items: []const TouchedBond) Allocator.Error!void {
        try self.saveDomState(di);
        const orig = self.doms.items[di];
        var cur_g = orig.g_len;
        var cur_h = orig.h_len;
        var gi: usize = 0;
        var hi: usize = 0;
        while (gi < g_items.len or hi < h_items.len) {
            const k = if (gi < g_items.len and hi < h_items.len)
                @min(g_items[gi].key, h_items[hi].key)
            else if (gi < g_items.len)
                g_items[gi].key
            else
                h_items[hi].key;
            const g_lo = gi;
            while (gi < g_items.len and g_items[gi].key == k) gi += 1;
            const h_lo = hi;
            while (hi < h_items.len and h_items[hi].key == k) hi += 1;

            const cg: u32 = @intCast(gi - g_lo);
            const ch: u32 = @intCast(hi - h_lo);
            for (g_items[g_lo..gi]) |item| {
                cur_g -= 1;
                try self.swapG(self.g_pos[item.bond], orig.g_start + cur_g);
            }
            for (h_items[h_lo..hi]) |item| {
                cur_h -= 1;
                try self.swapH(self.h_pos[item.bond], orig.h_start + cur_h);
            }
            if (cg > 0 and ch > 0) {
                const nd_idx: u32 = @intCast(self.doms.items.len);
                for (g_items[g_lo..gi]) |item| try self.setGDom(item.bond, nd_idx);
                for (h_items[h_lo..hi]) |item| try self.setHDom(item.bond, nd_idx);
                try self.doms.append(self.arena, .{
                    .g_start = orig.g_start + cur_g,
                    .g_len = cg,
                    .h_start = orig.h_start + cur_h,
                    .h_len = ch,
                    .adjacent = true,
                    .closure = orig.closure or orig.adjacent,
                    .active_pos = none,
                    .adj_pos = none,
                });
                try self.activateDom(nd_idx);
            } else if (cg > 0) {
                for (g_items[g_lo..gi]) |item| try self.setGDom(item.bond, none);
            } else if (ch > 0) {
                for (h_items[h_lo..hi]) |item| try self.setHDom(item.bond, none);
            }
        }
        self.updateDomLen(di, cur_g, cur_h);
    }

    fn keyOf(gr: *const Graph, b: u32, zs: []const u32) u32 {
        var k: u32 = 0;
        var mul: u32 = 1;
        for (zs) |z| {
            k += mul * gr.touchKey(b, z);
            mul *= 3;
        }
        return k;
    }

    /// Complete rings only: a bond in exactly one ring can only end up on a
    /// ring of the substructure together with the other bonds of that ring
    /// that are in no further ring. Once one of them is lost the rest are
    /// dropped, and a branch that already holds one of them ends.
    fn applyCro(self: *Search) Allocator.Error!bool {
        if (self.g.grouped_bonds.len == 0 and self.h.grouped_bonds.len == 0) return true;
        if (!self.croSide(self.g, self.in_s, self.g_bond_mark, self.dead_g, true)) return false;
        if (!self.croSide(self.h, self.in_s_h, self.h_bond_mark, self.dead_h, false)) return false;
        const ep = self.epoch;
        // Drop active bonds belonging to dead ring groups.
        self.cro_drop.clearRetainingCapacity();
        for (self.g.grouped_bonds) |b| {
            if (self.dead_g[self.g.group[b]] != ep) continue;
            const di = self.g_dom[b];
            if (di != none and self.doms.items[di].active_pos != none) try self.cro_drop.append(self.arena, b);
        }
        for (self.cro_drop.items) |b| try self.removeBondG(b);

        self.cro_drop.clearRetainingCapacity();
        for (self.h.grouped_bonds) |b| {
            if (self.dead_h[self.h.group[b]] != ep) continue;
            const di = self.h_dom[b];
            if (di != none and self.doms.items[di].active_pos != none) try self.cro_drop.append(self.arena, b);
        }
        for (self.cro_drop.items) |b| try self.removeBondH(b);
        return true;
    }

    /// Marks the dead ring groups of one side with the current epoch;
    /// false when a matched bond belongs to one. The first side starts a
    /// new epoch.
    fn croSide(self: *Search, gr: *const Graph, in_s: []const bool, bond_mark: []u32, dead: []u32, first: bool) bool {
        if (first) self.epoch += 1;
        if (gr.grouped_bonds.len == 0) return true;
        const ep = self.epoch;
        const bonds = if (first) self.g_bonds else self.h_bonds;
        for (self.active_doms.items) |di| {
            const d = self.doms.items[di];
            const lo = if (first) d.g_start else d.h_start;
            const len = if (first) d.g_len else d.h_len;
            for (bonds[lo..][0..len]) |b| bond_mark[b] = ep;
        }
        for (gr.grouped_bonds) |b| {
            if (bond_mark[b] != ep and !in_s[b]) dead[gr.group[b]] = ep;
        }
        for (gr.grouped_bonds) |b| {
            if (in_s[b] and dead[gr.group[b]] == ep) return false;
        }
        return true;
    }

    /// Upper bound on what any extension of the current mapping can reach.
    fn bound(self: *Search) Score {
        const g = self.g;
        const h = self.h;
        const n_mapped: u32 = @intCast(self.mapped.items.len);
        const quick_bonds = self.n_matched + self.sum_min_bonds;
        const quick: Score = .{
            .bonds = quick_bonds,
            .atoms = @min(n_mapped + self.sum_min_bonds, @min(g.n_atoms, h.n_atoms)),
        };
        if (!self.canImprove(quick)) return quick;

        // On huge molecules, amortize the O(N) reachability BFS so descending
        // a long chain stays O(1) amortized per step.
        if (g.n_bonds > exact_reach_limit) {
            self.steps_since_reach += 1;
            if (self.steps_since_reach < g.n_bonds) return quick;
            self.steps_since_reach = 0;
        }

        self.epoch += 1;
        const ep = self.epoch;
        for (self.active_doms.items) |di| {
            const d = self.doms.items[di];
            for (self.g_bonds[d.g_start..][0..d.g_len]) |b| self.g_bond_mark[b] = ep;
            for (self.h_bonds[d.h_start..][0..d.h_len]) |b| self.h_bond_mark[b] = ep;
        }
        // Only bonds connected to the mapped atoms through undecided bonds
        // can still join.
        var n_g: usize = 0;
        for (self.mapped.items) |a| {
            self.g_atom_mark[a] = ep;
            self.queue_g[n_g] = a;
            n_g += 1;
        }
        n_g = reach(g, self.g_bond_mark, self.g_atom_mark, self.queue_g, n_g, ep);
        var n_h: usize = 0;
        for (self.mapped.items) |a| {
            const t = self.map_g[a];
            self.h_atom_mark[t] = ep;
            self.queue_h[n_h] = t;
            n_h += 1;
        }
        n_h = reach(h, self.h_bond_mark, self.h_atom_mark, self.queue_h, n_h, ep);

        var bonds = self.n_matched;
        for (self.active_doms.items) |di| {
            const d = self.doms.items[di];
            var cg: u32 = 0;
            for (self.g_bonds[d.g_start..][0..d.g_len]) |b| cg += @intFromBool(self.g_atom_mark[g.begin[b]] == ep);
            var ch: u32 = 0;
            for (self.h_bonds[d.h_start..][0..d.h_len]) |b| ch += @intFromBool(self.h_atom_mark[h.begin[b]] == ep);
            bonds += @min(cg, ch);
        }

        var extra: u32 = 0;
        for (self.queue_g[n_mapped..n_g]) |a| self.count_g[g.atom_label[a]] += 1;
        for (self.queue_h[n_mapped..n_h]) |a| {
            const l = h.atom_label[a];
            if (self.count_g[l] > 0) {
                self.count_g[l] -= 1;
                extra += 1;
            }
        }
        for (self.queue_g[n_mapped..n_g]) |a| self.count_g[g.atom_label[a]] = 0;
        return .{ .bonds = bonds, .atoms = n_mapped + @min(extra, bonds - self.n_matched) };
    }

    fn reach(gr: *const Graph, bond_mark: []const u32, atom_mark: []u32, queue: []u32, n_start: usize, ep: u32) usize {
        var head: usize = 0;
        var tail = n_start;
        while (head < tail) : (head += 1) {
            const a = queue[head];
            for (gr.nbrAtoms(a), gr.nbrBonds(a)) |x, b| {
                if (bond_mark[b] != ep or atom_mark[x] == ep) continue;
                atom_mark[x] = ep;
                queue[tail] = x;
                tail += 1;
            }
        }
        return tail;
    }

    /// The domain to branch on: a closure if there is one (lowest index for
    /// determinism), else the smallest domain touching the mapped atoms.
    fn choose(self: *const Search) ?u32 {
        var best_closure: ?u32 = null;
        var best: ?u32 = null;
        var best_size: u32 = std.math.maxInt(u32);
        for (self.adj_doms.items) |di| {
            const d = self.doms.items[di];
            if (d.closure) {
                if (best_closure == null or di < best_closure.?) best_closure = di;
                continue;
            }
            if (best_closure != null) continue;
            const size = @max(d.g_len, d.h_len);
            if (size < best_size or (size == best_size and (best == null or di < best.?))) {
                best = di;
                best_size = size;
            }
        }
        return best_closure orelse best;
    }

    // ------------------------------------------------------------------
    // The further molecules

    /// Checks the substructure, just extended by bond `e` (and atom `z`
    /// when it brought one), against every molecule still in play.
    fn verify(self: *Search, e: u32, z: ?u32) Allocator.Error!bool {
        for (self.others, 0..) |_, k| {
            if (!self.alive[k]) continue;
            if (self.mapped.items.len > 2 and self.fastExtend(@intCast(k), e, z)) continue;
            if (try self.fullEmbed(@intCast(k))) continue;
            if (self.stopped) return false;
            self.alive[k] = false;
            self.n_alive -= 1;
            try self.undo.append(self.arena, .{ .kill = @intCast(k) });
            if (self.n_alive < self.need) return false;
        }
        return true;
    }

    fn fastExtend(self: *Search, k: u32, e: u32, z: ?u32) bool {
        const g = self.g;
        const t = &self.graphs[self.others[k]];
        const emb = self.emb[k];
        const inv = self.inv[k];
        const a = z orelse {
            const u = g.begin[e];
            const w = g.end[e];
            const tb = t.bondBetween(emb[u], emb[w]) orelse return false;
            return bondsCompatible(g, e, u, t, tb, emb[u]);
        };
        const u = g.other(e, a);
        const tu = emb[u];
        for (t.nbrAtoms(tu), t.nbrBonds(tu)) |w, tb| {
            if (inv[w] != none or t.atom_label[w] != g.atom_label[a]) continue;
            if (!bondsCompatible(g, e, u, t, tb, tu)) continue;
            emb[a] = w;
            inv[w] = a;
            self.undo.append(self.arena, .{ .extend = .{ .t = k, .z = a, .w = w } }) catch {
                emb[a] = none;
                inv[w] = none;
                return false;
            };
            return true;
        }
        return false;
    }

    /// Searches an embedding of the whole substructure from scratch
    /// (iterative backtracking, no call-stack recursion).
    fn fullEmbed(self: *Search, k: u32) Allocator.Error!bool {
        const g = self.g;
        const t = &self.graphs[self.others[k]];
        const offset: u32 = @intCast(self.saved.items.len);
        try self.saved.appendSlice(self.arena, self.emb[k][0..g.n_atoms]);
        try self.saved.appendSlice(self.arena, self.inv[k][0..t.n_atoms]);
        try self.undo.append(self.arena, .{ .full = .{ .t = k, .offset = offset } });
        @memset(self.emb[k][0..g.n_atoms], none);
        @memset(self.inv[k][0..t.n_atoms], none);

        // Breadth-first order over the substructure.
        for (self.mapped.items) |a| self.pos[a] = none;
        const n = self.mapped.items.len;
        self.ord[0] = self.mapped.items[0];
        self.pos[self.ord[0]] = 0;
        var tail: usize = 1;
        self.clo.clearRetainingCapacity();
        for (0..n) |i| {
            const a = self.ord[i];
            self.clo_start[i] = @intCast(self.clo.items.len);
            self.par_atom[i] = none;
            for (g.nbrAtoms(a), g.nbrBonds(a)) |x, b| {
                if (!self.in_s[b]) continue;
                if (self.pos[x] == none) {
                    self.pos[x] = @intCast(tail);
                    self.ord[tail] = x;
                    tail += 1;
                } else if (self.pos[x] < i) {
                    if (self.par_atom[i] == none) {
                        self.par_atom[i] = x;
                        self.par_bond[i] = b;
                    } else try self.clo.append(self.arena, .{ x, b });
                }
            }
        }
        self.clo_start[n] = @intCast(self.clo.items.len);

        const emb = self.emb[k];
        const inv = self.inv[k];
        var i: usize = 0;
        self.embed_idx[0] = 0;
        while (true) {
            if (i == n) return true;
            if (self.embed_idx[i] == 0 and self.tick()) return false;
            const z = self.ord[i];
            var advanced = false;
            if (self.par_atom[i] == none) {
                while (self.embed_idx[i] < t.n_atoms) {
                    const w = self.embed_idx[i];
                    self.embed_idx[i] += 1;
                    if (self.canPlaceEmbed(k, t, i, z, w)) {
                        emb[z] = w;
                        inv[w] = z;
                        i += 1;
                        if (i < n) self.embed_idx[i] = 0;
                        advanced = true;
                        break;
                    }
                }
            } else {
                const u = self.par_atom[i];
                const tu = emb[u];
                const nbrs = t.nbrAtoms(tu);
                const nbonds = t.nbrBonds(tu);
                while (self.embed_idx[i] < nbrs.len) {
                    const idx = self.embed_idx[i];
                    self.embed_idx[i] += 1;
                    const w = nbrs[idx];
                    if (inv[w] != none) continue;
                    if (!bondsCompatible(g, self.par_bond[i], u, t, nbonds[idx], tu)) continue;
                    if (self.canPlaceEmbed(k, t, i, z, w)) {
                        emb[z] = w;
                        inv[w] = z;
                        i += 1;
                        if (i < n) self.embed_idx[i] = 0;
                        advanced = true;
                        break;
                    }
                }
            }
            if (!advanced) {
                if (i == 0) return false;
                i -= 1;
                const prev_z = self.ord[i];
                const prev_w = emb[prev_z];
                emb[prev_z] = none;
                inv[prev_w] = none;
            }
        }
    }

    fn canPlaceEmbed(self: *const Search, k: u32, t: *const Graph, i: usize, z: u32, w: u32) bool {
        const g = self.g;
        const emb = self.emb[k];
        const inv = self.inv[k];
        if (inv[w] != none or t.atom_label[w] != g.atom_label[z]) return false;
        for (self.clo.items[self.clo_start[i]..self.clo_start[i + 1]]) |c| {
            const ty = emb[c[0]];
            const tb = t.bondBetween(w, ty) orelse return false;
            if (!bondsCompatible(g, c[1], z, t, tb, w)) return false;
        }
        return true;
    }

    fn undoTo(self: *Search, mark: usize) void {
        while (self.undo.items.len > mark) {
            switch (self.undo.pop().?) {
                .extend => |x| {
                    self.emb[x.t][x.z] = none;
                    self.inv[x.t][x.w] = none;
                },
                .full => |x| {
                    const ng = self.g.n_atoms;
                    const nt = self.graphs[self.others[x.t]].n_atoms;
                    @memcpy(self.emb[x.t][0..ng], self.saved.items[x.offset..][0..ng]);
                    @memcpy(self.inv[x.t][0..nt], self.saved.items[x.offset + ng ..][0..nt]);
                    self.saved.shrinkRetainingCapacity(x.offset);
                },
                .kill => |t| {
                    self.alive[t] = true;
                    self.n_alive += 1;
                },
            }
        }
    }

    // ------------------------------------------------------------------
    // Results

    fn maybeRecord(self: *Search) Allocator.Error!void {
        const score: Score = .{ .bonds = self.n_matched, .atoms = @intCast(self.mapped.items.len) };
        if (!self.better(score, self.best.score)) return;
        if (self.cro and self.n_matched_ring_bonds > 0 and !try self.ringsClosed()) return;
        const g = self.g;
        self.best.score = score;
        self.best.q = self.qi;
        self.best.n_bonds = self.matched_bonds.items.len;
        @memcpy(self.best.bonds_buf[0..self.best.n_bonds], self.matched_bonds.items);
        self.best.n_atoms = self.mapped.items.len;
        @memcpy(self.best.atoms_buf[0..self.best.n_atoms], self.mapped.items);
        @memset(self.best.has_map, false);
        const own = self.best.maps_buf[self.qi][0..g.n_atoms];
        for (own, 0..) |*o, i| o.* = @intCast(i);
        self.best.has_map[self.qi] = true;
        @memcpy(self.best.maps_buf[self.pi][0..g.n_atoms], self.map_g[0..g.n_atoms]);
        self.best.has_map[self.pi] = true;
        for (self.others, 0..) |o, k| {
            if (self.alive[k]) {
                @memcpy(self.best.maps_buf[o][0..g.n_atoms], self.emb[k][0..g.n_atoms]);
                self.best.has_map[o] = true;
            }
        }
    }

    /// Every matched bond that is a ring bond of the molecules lies on a
    /// cycle of the substructure.
    fn ringsClosed(self: *Search) Allocator.Error!bool {
        const g = self.g;
        try findBridgesInto(
            self.arena,
            g,
            self.in_s[0..g.n_bonds],
            self.mapped.items,
            self.bridge_flags[0..g.n_bonds],
            self.bridge_disc[0..g.n_atoms],
            self.bridge_low[0..g.n_atoms],
            &self.bridge_stack,
        );
        for (self.matched_bonds.items) |b| {
            if (g.bond_in_ring[b] and self.bridge_flags[b]) return false;
        }
        return true;
    }

    /// Without a common bond, a single common atom (RDKit reports one).
    fn singleAtom(self: *Search) Allocator.Error!void {
        const n = self.graphs.len;
        for (0..n) |qi| {
            const g = &self.graphs[qi];
            var chosen: ?u32 = null;
            for (0..g.n_atoms) |ai| {
                const a: u32 = @intCast(ai);
                if (self.cro and g.atom_in_ring[a]) continue;
                var count: usize = 0;
                for (self.graphs) |*t| {
                    if (self.firstAtomLike(g, a, t) != null) count += 1;
                }
                if (count < self.required) continue;
                if (chosen) |c| {
                    const dc = g.adj_start[c + 1] - g.adj_start[c];
                    const da = g.adj_start[a + 1] - g.adj_start[a];
                    if (da < dc or (da == dc and g.atomic_num[a] <= g.atomic_num[c])) continue;
                }
                chosen = a;
            }
            const a = chosen orelse continue;
            self.best.score = .{ .bonds = 0, .atoms = 1 };
            self.best.q = qi;
            self.best.n_bonds = 0;
            self.best.n_atoms = 1;
            self.best.atoms_buf[0] = a;
            @memset(self.best.has_map, false);
            for (self.graphs, 0..) |*t, ti| {
                const m = self.firstAtomLike(g, a, t) orelse continue;
                const map = self.best.maps_buf[ti][0..g.n_atoms];
                @memset(map, none);
                map[a] = m;
                self.best.has_map[ti] = true;
            }
            return;
        }
    }

    fn firstAtomLike(self: *const Search, g: *const Graph, a: u32, t: *const Graph) ?u32 {
        for (0..t.n_atoms) |w| {
            if (t.atom_label[w] != g.atom_label[a]) continue;
            if (self.cro and t.atom_in_ring[w]) continue;
            return @intCast(w);
        }
        return null;
    }

    fn result(self: *Search, allocator: Allocator, n_inputs: usize) Error!Result {
        const mappings = try allocator.alloc(?[]AtomIdx, n_inputs);
        @memset(mappings, null);
        errdefer {
            for (mappings) |m| if (m) |s| allocator.free(s);
            allocator.free(mappings);
        }
        if (self.best.score.atoms == 0) {
            return .{
                .allocator = allocator,
                .num_atoms = 0,
                .num_bonds = 0,
                .smarts = try allocator.alloc(u8, 0),
                .query = null,
                .canceled = self.canceled,
                .mappings = mappings,
            };
        }
        var writer: SmartsWriter = .{ .search = self, .q = &self.graphs[self.best.q] };
        const smarts = try writer.write(allocator);
        errdefer allocator.free(smarts);
        for (self.graphs, 0..) |*t, ti| {
            if (!self.best.has_map[ti]) continue;
            const m = self.best.maps_buf[ti];
            const out = try allocator.alloc(AtomIdx, writer.order.items.len);
            for (writer.order.items, out) |a, *o| o.* = t.orig_atom[m[a]];
            mappings[t.input] = out;
        }
        var query = smarts_mod.parse(allocator, smarts, null) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            error.InvalidSmarts => std.debug.panic("mcs: wrote invalid SMARTS {s}", .{smarts}),
        };
        errdefer query.deinit();
        return .{
            .allocator = allocator,
            .num_atoms = self.best.score.atoms,
            .num_bonds = self.best.score.bonds,
            .smarts = smarts,
            .query = query,
            .canceled = self.canceled,
            .mappings = mappings,
        };
    }
};

const BridgeFrame = struct { a: u32, parent_bond: u32, idx: usize };

/// Iterative Tarjan bridge finder into caller-provided buffers: flags bonds
/// of `in_sub` (over `atoms`) that lie on no cycle of the subgraph.
fn findBridgesInto(
    arena: Allocator,
    g: *const Graph,
    in_sub: []const bool,
    atoms: []const u32,
    bridges: []bool,
    disc: []u32,
    low: []u32,
    stack: *std.ArrayList(BridgeFrame),
) Allocator.Error!void {
    @memset(bridges, false);
    for (atoms) |a| disc[a] = none;
    var time: u32 = 0;
    stack.clearRetainingCapacity();
    for (atoms) |seed| {
        if (disc[seed] != none) continue;
        disc[seed] = time;
        low[seed] = time;
        time += 1;
        try stack.append(arena, .{ .a = seed, .parent_bond = none, .idx = 0 });
        while (stack.items.len > 0) {
            const top = &stack.items[stack.items.len - 1];
            const a = top.a;
            const nbrs = g.nbrAtoms(a);
            const nbonds = g.nbrBonds(a);
            if (top.idx < nbrs.len) {
                const x = nbrs[top.idx];
                const b = nbonds[top.idx];
                top.idx += 1;
                if (!in_sub[b] or b == top.parent_bond) continue;
                if (disc[x] == none) {
                    disc[x] = time;
                    low[x] = time;
                    time += 1;
                    try stack.append(arena, .{ .a = x, .parent_bond = b, .idx = 0 });
                } else {
                    low[a] = @min(low[a], disc[x]);
                }
            } else {
                const done = stack.pop().?;
                if (stack.items.len > 0) {
                    const parent = stack.items[stack.items.len - 1].a;
                    low[parent] = @min(low[parent], low[done.a]);
                    if (low[done.a] > disc[parent]) bridges[done.parent_bond] = true;
                }
            }
        }
    }
}

/// Bridges of the subgraph made of the bonds flagged in `in_sub` (over the
/// atoms `atoms`): bonds on no cycle of the subgraph.
fn findBridges(arena: Allocator, g: *const Graph, in_sub: []const bool, atoms: []const u32) Allocator.Error![]bool {
    const bridges = try arena.alloc(bool, g.n_bonds);
    const disc = try arena.alloc(u32, g.n_atoms);
    const low = try arena.alloc(u32, g.n_atoms);
    var stack: std.ArrayList(BridgeFrame) = .empty;
    try findBridgesInto(arena, g, in_sub, atoms, bridges, disc, low, &stack);
    return bridges;
}

/// Writes the best substructure as SMARTS, depth first from its lowest
/// numbered atom, neighbours in increasing order (iterative DFS).
const SmartsWriter = struct {
    search: *Search,
    q: *const Graph,
    out: std.ArrayList(u8) = .empty,
    /// Atoms in writing order.
    order: std.ArrayList(u32) = .empty,
    in_sub: []bool = &.{},
    visited: []bool = &.{},
    on_cycle: []bool = &.{},
    children: []std.ArrayList([2]u32) = &.{},
    opens: []std.ArrayList(u32) = &.{},
    closes: []std.ArrayList(u32) = &.{},
    closure_seen: []bool = &.{},
    digit_of: []u32 = &.{},
    /// Ring-closure digits in use; grows past 99 when that many are open.
    digit_used: std.ArrayList(bool) = .empty,

    fn write(self: *SmartsWriter, allocator: Allocator) Allocator.Error![]u8 {
        const arena = self.search.arena;
        const q = self.q;
        const best = &self.search.best;
        const best_bonds = best.bonds();
        const best_atoms = best.atoms();
        self.in_sub = try arena.alloc(bool, q.n_bonds);
        @memset(self.in_sub, false);
        for (best_bonds) |b| self.in_sub[b] = true;
        self.visited = try arena.alloc(bool, q.n_atoms);
        @memset(self.visited, false);
        self.closure_seen = try arena.alloc(bool, q.n_bonds);
        @memset(self.closure_seen, false);
        self.digit_of = try arena.alloc(u32, q.n_bonds);
        self.children = try arena.alloc(std.ArrayList([2]u32), q.n_atoms);
        self.opens = try arena.alloc(std.ArrayList(u32), q.n_atoms);
        self.closes = try arena.alloc(std.ArrayList(u32), q.n_atoms);
        for (self.children, self.opens, self.closes) |*c, *o, *x| {
            c.* = .empty;
            o.* = .empty;
            x.* = .empty;
        }
        const bridges = try findBridges(arena, q, self.in_sub, best_atoms);
        self.on_cycle = try arena.alloc(bool, q.n_atoms);
        @memset(self.on_cycle, false);
        for (best_bonds) |b| {
            if (bridges[b]) continue;
            self.on_cycle[q.begin[b]] = true;
            self.on_cycle[q.end[b]] = true;
        }

        var start = best_atoms[0];
        for (best_atoms) |a| start = @min(start, a);
        try self.plan(start);
        try self.emit(start);
        return allocator.dupe(u8, self.out.items);
    }

    fn plan(self: *SmartsWriter, start: u32) Allocator.Error!void {
        const arena = self.search.arena;
        const q = self.q;
        const PlanFrame = struct { a: u32, parent_bond: u32, idx: usize };
        var stack: std.ArrayList(PlanFrame) = .empty;
        self.visited[start] = true;
        try self.order.append(arena, start);
        try stack.append(arena, .{ .a = start, .parent_bond = none, .idx = 0 });
        while (stack.items.len > 0) {
            const top = &stack.items[stack.items.len - 1];
            const a = top.a;
            const nbrs = q.nbrAtoms(a);
            const nbonds = q.nbrBonds(a);
            if (top.idx >= nbrs.len) {
                _ = stack.pop();
                continue;
            }
            const x = nbrs[top.idx];
            const b = nbonds[top.idx];
            top.idx += 1;
            if (!self.in_sub[b] or b == top.parent_bond) continue;
            if (self.visited[x]) {
                if (self.closure_seen[b]) continue;
                self.closure_seen[b] = true;
                try self.opens[x].append(arena, b);
                try self.closes[a].append(arena, b);
            } else if (!self.closure_seen[b]) {
                try self.children[a].append(arena, .{ x, b });
                self.closure_seen[b] = true;
                self.visited[x] = true;
                try self.order.append(arena, x);
                try stack.append(arena, .{ .a = x, .parent_bond = b, .idx = 0 });
            }
        }
    }

    fn emitAtomHeader(self: *SmartsWriter, a: u32) Allocator.Error!void {
        const arena = self.search.arena;
        try self.atomExpr(a);
        for (self.closes[a].items) |b| {
            try self.bondExpr(b, a, true);
            try self.digit(self.digit_of[b]);
        }
        for (self.opens[a].items) |b| {
            var d: u32 = 1;
            while (true) : (d += 1) {
                while (d >= self.digit_used.items.len) try self.digit_used.append(arena, false);
                if (!self.digit_used.items[d] and !self.closingHere(a, d)) break;
            }
            self.digit_used.items[d] = true;
            self.digit_of[b] = d;
            try self.digit(d);
        }
        for (self.closes[a].items) |b| self.digit_used.items[self.digit_of[b]] = false;
    }

    fn emit(self: *SmartsWriter, start: u32) Allocator.Error!void {
        const arena = self.search.arena;
        const EmitFrame = struct { a: u32, idx: usize, close_paren: bool };
        var stack: std.ArrayList(EmitFrame) = .empty;
        try self.emitAtomHeader(start);
        try stack.append(arena, .{ .a = start, .idx = 0, .close_paren = false });
        while (stack.items.len > 0) {
            const top = &stack.items[stack.items.len - 1];
            const kids = self.children[top.a].items;
            if (top.idx < kids.len) {
                const c = kids[top.idx];
                const last = top.idx + 1 == kids.len;
                top.idx += 1;
                if (!last) try self.out.append(arena, '(');
                try self.bondExpr(c[1], top.a, false);
                try self.emitAtomHeader(c[0]);
                try stack.append(arena, .{ .a = c[0], .idx = 0, .close_paren = !last });
            } else {
                const done = stack.pop().?;
                if (done.close_paren) try self.out.append(arena, ')');
            }
        }
    }

    fn closingHere(self: *const SmartsWriter, a: u32, d: u32) bool {
        for (self.closes[a].items) |b| {
            if (self.digit_of[b] == d) return true;
        }
        return false;
    }

    fn digit(self: *SmartsWriter, d: u32) Allocator.Error!void {
        const arena = self.search.arena;
        if (d < 10) {
            try self.out.print(arena, "{d}", .{d});
        } else if (d < 100) {
            try self.out.print(arena, "%{d}", .{d});
        } else {
            try self.out.print(arena, "%({d})", .{d});
        }
    }

    fn atomExpr(self: *SmartsWriter, a: u32) Allocator.Error!void {
        const arena = self.search.arena;
        const s = self.search;
        const q = self.q;
        var prims: std.ArrayList(u8) = .empty;
        var n_prims: usize = 1;
        switch (s.opts.atom_compare) {
            .isotopes => try prims.print(arena, "{d}*", .{q.isotope[a]}),
            .elements, .any => {
                try prims.print(arena, "#{d}", .{q.atomic_num[a]});
                var seen: [256]bool = @splat(false);
                seen[q.atomic_num[a]] = true;
                for (s.graphs, 0..) |*t, ti| {
                    if (!s.best.has_map[ti]) continue;
                    const m = s.best.maps_buf[ti];
                    seen[t.atomic_num[m[a]]] = true;
                }
                for (seen, 0..) |on, z| {
                    if (!on or z == q.atomic_num[a]) continue;
                    try prims.print(arena, ",#{d}", .{z});
                    n_prims += 1;
                }
            },
        }
        try self.out.append(arena, '[');
        try self.out.appendSlice(arena, prims.items);
        if (s.opts.ring_matches_ring_only and !self.on_cycle[a]) {
            try self.out.appendSlice(arena, if (n_prims == 1) "&" else ";");
            try self.out.appendSlice(arena, if (q.atom_in_ring[a]) "R" else "!R");
        }
        try self.out.append(arena, ']');
    }

    /// The bond `b`, written from atom `from` towards its other atom.
    fn bondExpr(self: *SmartsWriter, b: u32, from: u32, closure: bool) Allocator.Error!void {
        const arena = self.search.arena;
        const s = self.search;
        const q = self.q;
        const to = q.other(b, from);
        var seen: [8]bool = @splat(false);
        var any = false;
        var direction_kept = true;
        const q_forward = q.donor[b] == from;
        seen[@backingInt(q.order[b])] = true;
        for (s.graphs, 0..) |*t, ti| {
            if (!s.best.has_map[ti]) continue;
            const m = s.best.maps_buf[ti];
            const tb = t.bondBetween(m[from], m[to]).?;
            seen[@backingInt(t.order[tb])] = true;
            if (t.order[tb] == .dative and (t.donor[tb] == m[from]) != q_forward) direction_kept = false;
        }
        if (seen[@backingInt(BondOrder.zero)]) any = true;
        if (seen[@backingInt(BondOrder.dative)]) {
            const only_dative = for (seen, 0..) |on, o| {
                if (on and o != @backingInt(BondOrder.dative)) break false;
            } else true;
            if (closure or !only_dative or !direction_kept) any = true;
        }
        var n_prims: usize = 0;
        if (any) {
            try self.out.append(arena, '~');
            n_prims = 1;
        } else {
            const first = q.order[b];
            try self.out.appendSlice(arena, bondSymbol(first, q_forward));
            n_prims = 1;
            for (seen, 0..) |on, o| {
                if (!on or o == @backingInt(first)) continue;
                try self.out.append(arena, ',');
                try self.out.appendSlice(arena, bondSymbol(@fromBackingInt(@intCast(o)), q_forward));
                n_prims += 1;
            }
        }
        if (s.opts.ring_matches_ring_only or s.opts.complete_rings_only) {
            try self.out.appendSlice(arena, if (n_prims == 1) "&" else ";");
            try self.out.appendSlice(arena, if (q.bond_in_ring[b]) "@" else "!@");
        }
    }

    fn bondSymbol(order: BondOrder, forward: bool) []const u8 {
        return switch (order) {
            .zero => "~",
            .single => "-",
            .double => "=",
            .triple => "#",
            .quadruple => "$",
            .aromatic => ":",
            .dative => if (forward) "->" else "<-",
        };
    }
};

const testing = std.testing;
const root = @import("root.zig");

const Expect = struct { atoms: u32, bonds: u32 };

fn mcsOf(smiles: []const []const u8, options: Options) !Result {
    var mols: std.ArrayList(Mol) = .empty;
    defer {
        for (mols.items) |*m| m.deinit();
        mols.deinit(testing.allocator);
    }
    for (smiles) |s| try mols.append(testing.allocator, try root.parseSmiles(testing.allocator, s, .{}));
    var ptrs: std.ArrayList(*Mol) = .empty;
    defer ptrs.deinit(testing.allocator);
    for (mols.items) |*m| try ptrs.append(testing.allocator, m);
    var res = try findMcs(testing.allocator, ptrs.items, options);
    errdefer res.deinit();
    // The SMARTS must match every molecule that has a mapping, and the
    // mapping must be one of its matches.
    if (res.query) |*q| {
        for (mols.items, res.mappings) |*m, map| {
            const mapping = map orelse continue;
            try testing.expectEqual(@as(usize, q.numAtoms()), mapping.len);
            var matches = try substructure.allMatches(testing.allocator, m, q, .{ .uniquify = false, .max_matches = 100000 });
            defer matches.deinit();
            var found = false;
            for (0..matches.len()) |i| {
                if (std.mem.eql(AtomIdx, matches.get(i), mapping)) found = true;
            }
            testing.expect(found) catch |err| {
                std.debug.print("mapping not a match of {s}\n", .{res.smarts});
                return err;
            };
        }
    }
    return res;
}

fn expectMcs(smiles: []const []const u8, options: Options, expected: Expect) !void {
    var res = try mcsOf(smiles, options);
    defer res.deinit();
    testing.expectEqual(expected.atoms, res.num_atoms) catch |err| {
        std.debug.print("{s}: {s}\n", .{ smiles[0], res.smarts });
        return err;
    };
    testing.expectEqual(expected.bonds, res.num_bonds) catch |err| {
        std.debug.print("{s}: {s}\n", .{ smiles[0], res.smarts });
        return err;
    };
    try testing.expect(!res.canceled);
}

test "pairs with known answers" {
    // Answers from RDKit's FindMCS with default options.
    try expectMcs(&.{ "c1ccccc1C", "CCCCCC" }, .{}, .{ .atoms = 6, .bonds = 5 });
    try expectMcs(&.{ "c1ccccc1C", "C1CCCCC1" }, .{}, .{ .atoms = 6, .bonds = 6 });
    // An aromatic bond counts as single, not double.
    try expectMcs(&.{ "c1ccccc1C", "C1=CCCCC1" }, .{}, .{ .atoms = 6, .bonds = 5 });
    try expectMcs(&.{ "CO", "CO" }, .{}, .{ .atoms = 2, .bonds = 1 });
    try expectMcs(&.{ "O", "O" }, .{}, .{ .atoms = 1, .bonds = 0 });
    try expectMcs(&.{ "O", "N" }, .{}, .{ .atoms = 0, .bonds = 0 });
    try expectMcs(&.{ "CC1CCC1", "CC(C)CC" }, .{}, .{ .atoms = 5, .bonds = 4 });
    try expectMcs(&.{ "N->[Cu]", "N->[Cu]" }, .{}, .{ .atoms = 2, .bonds = 1 });
    // Aspirin and salicylic acid share salicylic acid.
    try expectMcs(&.{ "CC(=O)Oc1ccccc1C(=O)O", "OC(=O)c1ccccc1O" }, .{}, .{ .atoms = 10, .bonds = 10 });
    try expectMcs(&.{ "c1ccccc1C", "c1ccccc1C" }, .{ .bond_compare = .order_exact }, .{ .atoms = 7, .bonds = 7 });
    try expectMcs(&.{ "c1ccccc1C", "C1CCCCC1C" }, .{ .bond_compare = .order_exact }, .{ .atoms = 2, .bonds = 1 });
    try expectMcs(&.{ "c1ccccc1C", "C1=CCCCC1C" }, .{ .bond_compare = .any }, .{ .atoms = 7, .bonds = 7 });
    try expectMcs(&.{ "NCO", "CCO" }, .{ .atom_compare = .any }, .{ .atoms = 3, .bonds = 2 });
    try expectMcs(&.{ "[13CH3]CO", "CCO" }, .{ .atom_compare = .isotopes }, .{ .atoms = 2, .bonds = 1 });
}

test "ring options" {
    const rmro: Options = .{ .ring_matches_ring_only = true };
    try expectMcs(&.{ "c1ccccc1CC", "C1CCCCC1CC" }, rmro, .{ .atoms = 8, .bonds = 8 });
    // A ring bond no longer stands in for a chain bond.
    try expectMcs(&.{ "C1CCCCC1", "CCCCCC" }, .{}, .{ .atoms = 6, .bonds = 5 });
    try expectMcs(&.{ "C1CCCCC1", "CCCCCC" }, rmro, .{ .atoms = 0, .bonds = 0 });
    const cro: Options = .{ .complete_rings_only = true };
    try expectMcs(&.{ "c1ccccc1CC", "CCC" }, cro, .{ .atoms = 3, .bonds = 2 });
    // Cyclohexane would fit into cyclohexene as a chain, but not whole.
    try expectMcs(&.{ "C1CCCCC1", "C1CCCCC1" }, cro, .{ .atoms = 6, .bonds = 6 });
    try expectMcs(&.{ "CC1CCCCC1", "CC1CCCC=C1" }, cro, .{ .atoms = 2, .bonds = 1 });
    try expectMcs(&.{ "CC1CCCCC1", "CC1CCCC=C1" }, .{}, .{ .atoms = 7, .bonds = 6 });
    // Naphthalene against decalin with any bond: the whole ring system.
    try expectMcs(&.{ "c1ccc2ccccc2c1", "C1CCC2CCCCC2C1" }, .{ .complete_rings_only = true, .bond_compare = .any }, .{ .atoms = 10, .bonds = 11 });
    // Indane against tetralin: the benzene ring and its two substituents,
    // but neither second ring.
    try expectMcs(&.{ "c1ccc2CCCc2c1", "c1ccc2CCCCc2c1" }, cro, .{ .atoms = 6, .bonds = 6 });
    try expectMcs(&.{ "c1ccc2CCCc2c1", "c1ccc2CCCCc2c1" }, .{}, .{ .atoms = 9, .bonds = 9 });
}

test "threshold" {
    const mols = [_][]const u8{ "CCCO", "CCCN", "OCCC", "C" };
    try expectMcs(&mols, .{}, .{ .atoms = 1, .bonds = 0 });
    try expectMcs(&mols, .{ .threshold = 0.75 }, .{ .atoms = 3, .bonds = 2 });
    try expectMcs(&mols, .{ .threshold = 0.5 }, .{ .atoms = 4, .bonds = 3 });
    var res = try mcsOf(&mols, .{ .threshold = 0.5 });
    defer res.deinit();
    try testing.expect(res.mappings[0] != null);
    try testing.expect(res.mappings[1] == null);
    try testing.expect(res.mappings[2] != null);
    try testing.expect(res.mappings[3] == null);
    // Found in every molecule containing it, not only those searched.
    var three = try mcsOf(&.{ "CCCO", "CCCN", "C1CCC1", "OCCC", "CCCCO" }, .{ .threshold = 0.4 });
    defer three.deinit();
    try testing.expectEqual(@as(u32, 4), three.num_atoms);
    try testing.expect(three.mappings[0] != null and three.mappings[3] != null and three.mappings[4] != null);
    try testing.expectError(error.InvalidThreshold, mcsOf(&mols, .{ .threshold = 1.5 }));
    try testing.expectError(error.TooFewMolecules, mcsOf(mols[0..1], .{}));
}

test "maximize atoms instead of bonds" {
    // Cyclopropane plus a methyl (4 bonds, 4 atoms) against butane: three
    // bonds either way, but the chain has four atoms.
    try expectMcs(&.{ "CC1CC1", "CCCCC" }, .{}, .{ .atoms = 4, .bonds = 3 });
    // A fused ring system with few atoms against a long chain.
    try expectMcs(&.{ "C1CC2CCC1C2CCO", "C1CC2CCC1C2.CCCCCCCO" }, .{}, .{ .atoms = 7, .bonds = 8 });
    try expectMcs(&.{ "C1CC2CCC1C2CCO", "C1CC2CCC1C2.CCCCCCCO" }, .{ .maximize_bonds = false }, .{ .atoms = 8, .bonds = 7 });
}

test "several molecules" {
    try expectMcs(&.{ "c1ccccc1CCN", "c1ccccc1CCO", "c1ccccc1CC(=O)O" }, .{}, .{ .atoms = 8, .bonds = 8 });
    try expectMcs(&.{ "c1ccccc1CCN", "c1ccccc1CCO", "Cc1ccccc1" }, .{}, .{ .atoms = 7, .bonds = 7 });
    // The ring closure of the first two is missing from the third.
    try expectMcs(&.{ "C1CCCCC1", "C1CCCCC1C", "CCCCCCC" }, .{}, .{ .atoms = 6, .bonds = 5 });
}

test "independent of atom order and molecule order" {
    const sets = [_][]const []const u8{
        &.{ "CC(=O)Oc1ccccc1C(=O)O", "OC(=O)c1ccccc1O", "c1ccccc1C(=O)OC" },
        &.{ "CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "CN1C=NC2=C1C(=O)NC(=O)N2C", "O=C1NC(=O)c2[nH]cnc2N1" },
        &.{ "c1ccc2ccccc2c1CCN", "c1ccc2ccccc2c1OCCN", "NCCc1ccc(O)cc1" },
    };
    for (sets) |set| {
        var reference = try mcsOf(set, .{});
        defer reference.deinit();
        var shuffled: [3][]u8 = undefined;
        for (0..4) |seed| {
            for (set, 0..) |s, i| {
                var m = try root.parseSmiles(testing.allocator, s, .{});
                defer m.deinit();
                shuffled[i] = try root.writeSmiles(testing.allocator, &m, .{ .shuffle_seed = seed * 7 + i });
            }
            defer for (shuffled) |s| testing.allocator.free(s);
            // Rotate the molecule order as well.
            const r = seed % 3;
            const order = [3][]const u8{ shuffled[r], shuffled[(r + 1) % 3], shuffled[(r + 2) % 3] };
            var res = try mcsOf(&order, .{});
            defer res.deinit();
            try testing.expectEqual(reference.num_atoms, res.num_atoms);
            try testing.expectEqual(reference.num_bonds, res.num_bonds);
            try testing.expectEqualStrings(reference.smarts, res.smarts);
        }
    }
}

test "the work limit cuts the search short" {
    const pair = [_][]const u8{
        "CCCCCCCCCCCCCCCCC(=O)OCC(COP(=O)(O)OCCN)OC(=O)CCCCCCCC=CCCCCCCCC",
        "CCCCCCCCCCCCCCCC(=O)OCC(COP(=O)(O)OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC",
    };
    var full = try mcsOf(&pair, .{});
    defer full.deinit();
    try testing.expect(!full.canceled);
    var cut = try mcsOf(&pair, .{ .max_steps = 10 });
    defer cut.deinit();
    try testing.expect(cut.canceled);
    try testing.expect(cut.num_bonds <= full.num_bonds);
    // The same limit gives the same answer.
    var again = try mcsOf(&pair, .{ .max_steps = 10 });
    defer again.deinit();
    try testing.expectEqualStrings(cut.smarts, again.smarts);

    const Flag = struct {
        fn always() bool {
            return true;
        }
    };
    var interrupt: Interrupt = .{ .requested = Flag.always, .interrupted = true };
    var stopped = try mcsOf(&pair, .{ .interrupt = &interrupt });
    defer stopped.deinit();
    try testing.expect(stopped.canceled);
}

test "a mapping search cut short marks the result canceled" {
    var arena_state = std.heap.ArenaAllocator.init(testing.allocator);
    defer arena_state.deinit();
    const arena = arena_state.allocator();
    const smiles = [_][]const u8{ "CCCO", "CCCN", "OCCC", "C" };
    var mols: [smiles.len]Mol = undefined;
    for (&mols, smiles) |*m, s| m.* = try root.parseSmiles(arena, s, .{});
    const options: Options = .{ .threshold = 0.5 };
    var labels: std.AutoHashMapUnmanaged(u32, u32) = .empty;
    var graphs: [smiles.len]Graph = undefined;
    for (&mols, &graphs, 0..) |*m, *g, i| g.* = try Graph.build(arena, m, i, options, &labels);
    std.mem.sort(Graph, &graphs, {}, Graph.lessThan);
    var search = try Search.init(arena, &graphs, options, 2, labels.count());
    try search.run();
    try testing.expect(!search.canceled);
    // Forget a mapping, then look for it again with an interrupt pending:
    // the molecule is left without one, and the result must say why.
    var dropped = false;
    for (search.best.has_map, 0..) |has, i| {
        if (has and i != search.best.q) {
            search.best.has_map[i] = false;
            dropped = true;
            break;
        }
    }
    try testing.expect(dropped);
    const Flag = struct {
        fn always() bool {
            return true;
        }
    };
    var interrupt: Interrupt = .{ .requested = Flag.always, .interrupted = true };
    search.opts.interrupt = &interrupt;
    try search.mapRest();
    try testing.expect(search.canceled);
}

test "SMARTS with more than 99 ring closures open at once" {
    // A wheel: every spoke but one closes a ring at the hub.
    var text: std.ArrayList(u8) = .empty;
    defer text.deinit(testing.allocator);
    const n = 105;
    try text.append(testing.allocator, '*');
    for (1..n) |i| try text.print(testing.allocator, "%({d})", .{i});
    try text.appendSlice(testing.allocator, "C%(500)");
    for (1..n) |i| try text.print(testing.allocator, "C%({d})", .{i});
    try text.appendSlice(testing.allocator, "%(500)");
    var res = try mcsOf(&.{ text.items, text.items }, .{});
    defer res.deinit();
    try testing.expectEqual(@as(u32, n + 1), res.num_atoms);
    try testing.expectEqual(@as(u32, 2 * n), res.num_bonds);
    try testing.expect(std.mem.indexOf(u8, res.smarts, "%(100)") != null);
}

test "SMARTS spells out the alternatives" {
    var res = try mcsOf(&.{ "c1ccccc1C", "C1CCCCC1" }, .{});
    defer res.deinit();
    try testing.expectEqualStrings("[#6]1-,:[#6]-,:[#6]-,:[#6]-,:[#6]-,:[#6]-,:1", res.smarts);
    var any = try mcsOf(&.{ "NCO", "CCO" }, .{ .atom_compare = .any });
    defer any.deinit();
    try testing.expect(std.mem.indexOf(u8, any.smarts, "[#6,#7]") != null);
    var ring = try mcsOf(&.{ "c1ccccc1CC", "C1CCCCC1CC" }, .{ .ring_matches_ring_only = true });
    defer ring.deinit();
    try testing.expect(std.mem.indexOf(u8, ring.smarts, "&!R") != null);
    try testing.expect(std.mem.indexOf(u8, ring.smarts, ";@") != null);
    var iso = try mcsOf(&.{ "[13CH3]CO", "CCO" }, .{ .atom_compare = .isotopes });
    defer iso.deinit();
    try testing.expectEqualStrings("[0*]-[0*]", iso.smarts);
}

test "very large chains stay iterative and bounded in memory" {
    const a = testing.allocator;
    // 40,000-atom chains (previously overflowed the stack and blew up memory).
    const n: usize = 40_000;
    const smi = try a.alloc(u8, n);
    defer a.free(smi);
    @memset(smi, 'C');
    var m1 = try root.parseSmiles(a, smi, .{});
    defer m1.deinit();
    var m2 = try root.parseSmiles(a, smi, .{});
    defer m2.deinit();

    var res = try findMcs(a, &.{ &m1, &m2 }, .{});
    defer res.deinit();
    try testing.expect(!res.canceled);
    try testing.expectEqual(@as(u32, n), res.num_atoms);
    try testing.expectEqual(@as(u32, n - 1), res.num_bonds);
    try testing.expectEqual(n, res.mappings[0].?.len);
    try testing.expectEqual(n, res.mappings[1].?.len);

    // Work limit cancels cleanly on a 40,000-atom chain.
    var cut = try findMcs(a, &.{ &m1, &m2 }, .{ .max_steps = 200 });
    defer cut.deinit();
    try testing.expect(cut.canceled);
    try testing.expect(cut.num_bonds > 0 and cut.num_bonds < n - 1);

    // Three 5,000-atom chains exercise iterative `fullEmbed` too.
    const n3: usize = 5_000;
    var a1 = try root.parseSmiles(a, smi[0..n3], .{});
    defer a1.deinit();
    var a2 = try root.parseSmiles(a, smi[0..n3], .{});
    defer a2.deinit();
    var a3 = try root.parseSmiles(a, smi[0..n3], .{});
    defer a3.deinit();
    var res3 = try findMcs(a, &.{ &a1, &a2, &a3 }, .{});
    defer res3.deinit();
    try testing.expect(!res3.canceled);
    try testing.expectEqual(@as(u32, n3), res3.num_atoms);
    try testing.expectEqual(@as(u32, n3 - 1), res3.num_bonds);
}
