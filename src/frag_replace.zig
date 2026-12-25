//! Context-keyed fragment replacement (`mutate`, `grow`, `link`) in the
//! manner of CReM (Polishchuk, *J. Cheminform.* 2020, 12, 28).
//!
//! A `Database` is built from a corpus of molecules by fragmenting acyclic
//! heavy-heavy single bonds (`[!#1]!@!=!#[!#1]`, 1 to 3 cuts via `mmpa`) and
//! indexing each replaceable core fragment under its canonical local context
//! environment at bond radius `r` (`0` for attachment-count class `R0A1`..
//! `R0A3`, or `r >= 1` for the `r`-bond neighborhood around each attachment
//! point capped with unlabelled boundary dummies `*`).
//!
//! Attachment points are standardized in canonical order of their context
//! components (and intra-component canonical symmetry ranks), and all
//! within-orbit attachment-point permutations of the core are stored so
//! symmetric contexts match every valid orientation without atom-order
//! dependence.
//!
//! Three structure-generation operations query a `Database` and splice
//! matching fragments onto the query context via `molzip.zip`:
//!
//! - `mutate`: replace a 1-, 2-, or 3-cut fragment (or hydrogen when
//!   `min_size == 0`) with context-compatible fragments from the database;
//! - `grow`: replace a hydrogen (or explicit `[*:1]` attachment point) with
//!   a 1-cut substituent whose local context matches;
//! - `link`: join two molecules (at any hydrogen position, or at explicit
//!   `[*:1]` attachment points) through a 2-cut linker matching the combined
//!   context.

const std = @import("std");
const Allocator = std.mem.Allocator;
const Io = std.Io;
const mol_mod = @import("mol.zig");
const query_mod = @import("query.zig");
const smarts = @import("smarts.zig");
const mmpa = @import("mmpa.zig");
const rgroup = @import("rgroup.zig");
const molzip = @import("molzip.zig");
const canon = @import("canon.zig");
const hydrogens = @import("hydrogens.zig");
const sanitize_mod = @import("sanitize.zig");
const stereo = @import("stereo.zig");
const smiles_writer = @import("smiles_writer.zig");
const root = @import("root.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;
const BondIdx = mol_mod.BondIdx;
const Query = query_mod.Query;

pub const Error = error{
    BadOptions,
    InvalidFormat,
    InvalidSmarts,
} || root.ParseError || Allocator.Error;

/// Default CReM heavy-heavy acyclic single-bond cut SMARTS.
pub const default_cut_pattern = "[!#1]!@!=!#[!#1]";

pub const BuildOptions = struct {
    min_radius: u32 = 1,
    max_radius: u32 = 3,
    max_cuts: u32 = 3,
    max_cut_bonds: u32 = 30,
    /// Maximum heavy atoms in an indexed core fragment (0 = unlimited).
    max_heavy_atoms: u32 = 20,
    keep_stereo: bool = false,
};

pub const MutateOptions = struct {
    radius: u32 = 3,
    /// Minimum heavy atoms of the fragment removed from the input molecule (0 includes H).
    min_size: u32 = 0,
    /// Maximum heavy atoms of the fragment removed from the input molecule.
    max_size: u32 = 10,
    /// Minimum heavy-atom count change (`replacement - removed`).
    min_inc: i32 = -2,
    /// Maximum heavy-atom count change (`replacement - removed`).
    max_inc: i32 = 2,
    /// Minimum heavy atoms of the replacement fragment.
    min_replace_size: u32 = 0,
    /// Maximum heavy atoms of the replacement fragment (0 = unlimited).
    max_replace_size: u32 = 0,
    min_freq: u32 = 1,
    max_cuts: u32 = 3,
    max_cut_bonds: u32 = 30,
    /// Maximum number of unique products returned (0 = unlimited).
    max_replacements: usize = 0,
    keep_stereo: bool = false,
};

pub const GrowOptions = struct {
    radius: u32 = 3,
    min_atoms: u32 = 1,
    max_atoms: u32 = 10,
    min_freq: u32 = 1,
    max_replacements: usize = 0,
    keep_stereo: bool = false,
};

pub const LinkOptions = struct {
    radius: u32 = 3,
    min_atoms: u32 = 1,
    max_atoms: u32 = 10,
    min_freq: u32 = 1,
    max_replacements: usize = 0,
    keep_stereo: bool = false,
};

pub const Entry = struct {
    core: []const u8,
    heavy_atoms: u32,
    freq: u32,
};

const RadiusEnvKey = struct {
    radius: u32,
    env: []const u8,
};

/// Context-keyed fragment database.
pub const Database = struct {
    arena: std.heap.ArenaAllocator,
    /// Key is `"{radius}\x00{env}"` -> slice of `Entry` sorted by `(-freq, core)`.
    table: std.StringHashMapUnmanaged([]Entry) = .empty,
    /// All `(radius, env)` keys in deterministic sorted order for serialization.
    keys: []RadiusEnvKey = &.{},

    pub fn deinit(self: *Database) void {
        self.arena.deinit();
        self.* = undefined;
    }

    pub fn lookup(self: *const Database, allocator: Allocator, radius: u32, env: []const u8) Allocator.Error![]const Entry {
        const key = try std.fmt.allocPrint(allocator, "{d}\x00{s}", .{ radius, env });
        defer allocator.free(key);
        return self.table.get(key) orelse &.{};
    }

    pub fn numEnvs(self: *const Database) usize {
        return self.keys.len;
    }

    pub fn numEntries(self: *const Database) usize {
        var total: usize = 0;
        var it = self.table.valueIterator();
        while (it.next()) |v| total += v.len;
        return total;
    }

    /// Writes the database as a deterministic TSV (`radius\tenv\tcore\theavy_atoms\tfreq`).
    pub fn writeTsv(self: *const Database, allocator: Allocator, out: *Io.Writer) (Allocator.Error || Io.Writer.Error)!void {
        try out.writeAll("radius\tenv\tcore\theavy_atoms\tfreq\n");
        for (self.keys) |rk| {
            const entries = try self.lookup(allocator, rk.radius, rk.env);
            for (entries) |e| {
                try out.print("{d}\t{s}\t{s}\t{d}\t{d}\n", .{ rk.radius, rk.env, e.core, e.heavy_atoms, e.freq });
            }
        }
    }

    /// Loads a database previously written by `writeTsv`.
    pub fn readTsv(allocator: Allocator, text: []const u8) Error!Database {
        var arena_state = std.heap.ArenaAllocator.init(allocator);
        errdefer arena_state.deinit();
        const arena = arena_state.allocator();

        var work = std.heap.ArenaAllocator.init(allocator);
        defer work.deinit();
        const wa = work.allocator();

        const Acc = struct {
            radius: u32,
            env: []const u8,
            entries: std.ArrayList(Entry) = .empty,
        };
        var acc_map: std.StringHashMapUnmanaged(Acc) = .empty;
        var acc_keys: std.ArrayList([]const u8) = .empty;

        var lines = std.mem.splitScalar(u8, text, '\n');
        var first = true;
        while (lines.next()) |raw| {
            const line = std.mem.trimEnd(u8, raw, "\r");
            if (line.len == 0) continue;
            if (first) {
                first = false;
                if (std.mem.eql(u8, line, "radius\tenv\tcore\theavy_atoms\tfreq")) continue;
            }
            var cols = std.mem.splitScalar(u8, line, '\t');
            const r_str = cols.next() orelse return error.InvalidFormat;
            const env_str = cols.next() orelse return error.InvalidFormat;
            const core_str = cols.next() orelse return error.InvalidFormat;
            const h_str = cols.next() orelse return error.InvalidFormat;
            const f_str = cols.next() orelse return error.InvalidFormat;
            const radius = std.fmt.parseInt(u32, r_str, 10) catch return error.InvalidFormat;
            const heavy = std.fmt.parseInt(u32, h_str, 10) catch return error.InvalidFormat;
            const freq = std.fmt.parseInt(u32, f_str, 10) catch return error.InvalidFormat;

            const k = try std.fmt.allocPrint(arena, "{d}\x00{s}", .{ radius, env_str });
            const gop = try acc_map.getOrPut(wa, k);
            if (!gop.found_existing) {
                gop.value_ptr.* = .{ .radius = radius, .env = try arena.dupe(u8, env_str) };
                try acc_keys.append(wa, k);
            }
            try gop.value_ptr.entries.append(wa, .{
                .core = try arena.dupe(u8, core_str),
                .heavy_atoms = heavy,
                .freq = freq,
            });
        }

        var table: std.StringHashMapUnmanaged([]Entry) = .empty;
        const keys = try arena.alloc(RadiusEnvKey, acc_keys.items.len);
        for (acc_keys.items, 0..) |k, i| {
            const acc = acc_map.getPtr(k).?;
            const slice = try arena.dupe(Entry, acc.entries.items);
            sortEntries(slice);
            try table.put(arena, k, slice);
            keys[i] = .{ .radius = acc.radius, .env = acc.env };
        }
        sortKeys(keys);
        return .{ .arena = arena_state, .table = table, .keys = keys };
    }
};

fn sortEntries(entries: []Entry) void {
    std.mem.sort(Entry, entries, {}, struct {
        fn less(_: void, a: Entry, b: Entry) bool {
            if (a.freq != b.freq) return a.freq > b.freq;
            return std.mem.order(u8, a.core, b.core) == .lt;
        }
    }.less);
}

fn sortKeys(keys: []RadiusEnvKey) void {
    std.mem.sort(RadiusEnvKey, keys, {}, struct {
        fn less(_: void, a: RadiusEnvKey, b: RadiusEnvKey) bool {
            if (a.radius != b.radius) return a.radius < b.radius;
            return std.mem.order(u8, a.env, b.env) == .lt;
        }
    }.less);
}

pub const ProductList = struct {
    arena: std.heap.ArenaAllocator,
    items: [][]const u8,

    pub fn deinit(self: *ProductList) void {
        self.arena.deinit();
        self.* = undefined;
    }
};

// ---------------------------------------------------------------------------
// Context extraction & canonicalization (CReM `mol_context.py`)

fn countHeavyAtoms(mol: *const Mol) u32 {
    var n: u32 = 0;
    for (mol.atoms.items) |at| {
        if (at.atomic_num > 1) n += 1;
    }
    return n;
}

fn stripStereoAndIsotopes(mol: *Mol) void {
    for (mol.atoms.items) |*at| {
        at.chiral_tag = .none;
        at.nontet = .{};
        at.isotope = 0;
    }
    for (mol.bonds.items) |*b| {
        b.stereo = .none;
        b.dir = .none;
        b.atrop = .none;
    }
    mol.stereo_groups.clearRetainingCapacity();
}

/// Extracts the `radius`-bond neighborhood around all `[*:m]` attachment
/// dummies in `context_mol`, capping cut boundary bonds with unlabelled `*`
/// dummies (matching CReM's `__get_context_env`). Uses `rgroup.extract` and
/// `rgroup.finish` so neighbor bond order, tetrahedral chirality, double-bond
/// stereo, atropisomer/non-tetrahedral marks, and stereo groups are preserved
/// independently of input atom order.
fn extractContextEnvMol(allocator: Allocator, context_mol: *const Mol, radius: u32) Error!Mol {
    var m = try context_mol.clone(allocator);
    defer m.deinit();
    try hydrogens.removeHs(&m);

    const n_atoms = m.numAtoms();
    const n_bonds = m.numBonds();

    const atom_in = try allocator.alloc(bool, n_atoms);
    defer allocator.free(atom_in);
    @memset(atom_in, false);

    // BFS `radius` bonds from every attachment dummy (`atomic_num == 0 and atom_map > 0`).
    var frontier: std.ArrayList(AtomIdx) = .empty;
    defer frontier.deinit(allocator);
    var next_frontier: std.ArrayList(AtomIdx) = .empty;
    defer next_frontier.deinit(allocator);
    const visited = try allocator.alloc(bool, n_atoms);
    defer allocator.free(visited);

    for (m.atoms.items, 0..) |at, i| {
        if (at.atomic_num == 0 and at.atom_map > 0) {
            @memset(visited, false);
            frontier.clearRetainingCapacity();
            visited[i] = true;
            atom_in[i] = true;
            try frontier.append(allocator, @intCast(i));

            var r: u32 = 0;
            while (r < radius) : (r += 1) {
                next_frontier.clearRetainingCapacity();
                for (frontier.items) |u| {
                    for (m.bondsOf(u)) |bi| {
                        const v = m.neighbor(u, bi);
                        atom_in[v] = true;
                        if (!visited[v]) {
                            visited[v] = true;
                            try next_frontier.append(allocator, v);
                        }
                    }
                }
                std.mem.swap(std.ArrayList(AtomIdx), &frontier, &next_frontier);
                if (frontier.items.len == 0) break;
            }
        }
    }

    // Boundary atoms: atoms outside `atom_in` adjacent to at least one atom in
    // `atom_in`. Replace each boundary atom in-place with an unlabelled `*`
    // dummy and drop bonds that do not touch `atom_in`. `rgroup.extract` then
    // keeps every `atom_in` atom's adjacency list in its exact original order,
    // preserving chiral parity and E/Z reference atoms.
    const keep = try allocator.alloc(bool, n_atoms);
    defer allocator.free(keep);
    for (0..n_atoms) |i| {
        if (atom_in[i]) {
            keep[i] = true;
            continue;
        }
        var touches_in = false;
        for (m.bondsOf(@intCast(i))) |bi| {
            if (atom_in[m.neighbor(@intCast(i), bi)]) {
                touches_in = true;
                break;
            }
        }
        keep[i] = touches_in;
        if (touches_in) {
            m.atoms.items[i] = .{ .atomic_num = 0, .atom_map = 0, .explicit_hs = 0, .implicit_hs = 0 };
        }
    }

    const drop_bond = try allocator.alloc(bool, n_bonds);
    defer allocator.free(drop_bond);
    for (m.bonds.items, 0..) |b, bi| {
        drop_bond[bi] = !(atom_in[b.begin] or atom_in[b.end]);
    }

    var edited = try rgroup.extract(allocator, &m, keep, drop_bond, &.{});
    errdefer edited.deinit();
    try rgroup.finish(allocator, &edited.mol);
    return edited.takeMol();
}

const AttKey = struct {
    comp_smi: []u8,
    rank: u32,
    orig_map: u32,
};

fn attKeyLess(_: void, a: AttKey, b: AttKey) bool {
    const o = std.mem.order(u8, a.comp_smi, b.comp_smi);
    if (o != .eq) return o == .lt;
    if (a.rank != b.rank) return a.rank < b.rank;
    return a.orig_map < b.orig_map;
}

const AttMapping = struct {
    n_att: usize,
    orig_maps: [3]u32,
    new_maps: [3]u32,
    /// Orbit id (0..n_att-1) for each standardized position `0..n_att-1`.
    orbit_of: [3]u8,

    fn mapOf(self: AttMapping, orig: u32) ?u32 {
        for (0..self.n_att) |i| {
            if (self.orig_maps[i] == orig) return self.new_maps[i];
        }
        return null;
    }
};

fn applyMapRenumbering(mol: *Mol, mapping: AttMapping) void {
    for (mol.atoms.items) |*at| {
        if (at.atomic_num == 0 and at.atom_map > 0) {
            if (mapping.mapOf(at.atom_map)) |nm| at.atom_map = nm;
        }
    }
}

/// Computes canonical attachment keys, standardizes `env` map numbers to `1..k`,
/// and returns the `orig_map -> new_map` mapping plus symmetry orbits.
fn standardizeEnvAttachments(allocator: Allocator, env: *Mol, keep_stereo: bool) Error!AttMapping {
    const comp = try rgroup.components(allocator, env);
    defer allocator.free(comp);
    var n_comp: u32 = 0;
    for (comp) |c| n_comp = @max(n_comp, c + 1);

    var keys: std.ArrayList(AttKey) = .empty;
    defer {
        for (keys.items) |k| allocator.free(k.comp_smi);
        keys.deinit(allocator);
    }

    const keep = try allocator.alloc(bool, env.numAtoms());
    defer allocator.free(keep);

    for (0..n_comp) |ci| {
        for (comp, keep) |c, *k| k.* = (c == ci);
        var ed = try rgroup.extract(allocator, env, keep, null, &.{});
        defer ed.deinit();
        var sub = &ed.mol;

        var star_indices: [3]AtomIdx = undefined;
        var star_maps: [3]u32 = undefined;
        var n_stars: usize = 0;
        for (sub.atoms.items, 0..) |*at, ai| {
            if (at.atomic_num == 0 and at.atom_map > 0) {
                if (n_stars >= 3) return error.BadOptions;
                star_indices[n_stars] = @intCast(ai);
                star_maps[n_stars] = at.atom_map;
                // Uniform sentinel keeps attachment dummies distinct from
                // boundary dummies (`atom_map == 0`) without biasing order by
                // original map numbers.
                at.atom_map = 1;
                n_stars += 1;
            }
        }
        if (n_stars == 0) continue;
        if (keep_stereo) try stereo.cleanup(allocator, sub);

        const comp_smi = try smiles_writer.write(allocator, sub, .{
            .isomeric = keep_stereo,
            .all_bonds_explicit = true,
        });
        defer allocator.free(comp_smi);

        if (n_stars == 1) {
            try keys.append(allocator, .{
                .comp_smi = try allocator.dupe(u8, comp_smi),
                .rank = 0,
                .orig_map = star_maps[0],
            });
        } else {
            const info = try sub.ringInfo();
            const ranks = try canon.rankAtoms(allocator, sub, info, .{ .break_ties = false, .stereo = keep_stereo });
            defer allocator.free(ranks);
            for (0..n_stars) |si| {
                try keys.append(allocator, .{
                    .comp_smi = try allocator.dupe(u8, comp_smi),
                    .rank = ranks[star_indices[si]],
                    .orig_map = star_maps[si],
                });
            }
        }
    }

    if (keys.items.len == 0 or keys.items.len > 3) return error.BadOptions;
    std.mem.sort(AttKey, keys.items, {}, attKeyLess);

    var mapping: AttMapping = .{
        .n_att = keys.items.len,
        .orig_maps = .{ 0, 0, 0 },
        .new_maps = .{ 1, 2, 3 },
        .orbit_of = .{ 0, 0, 0 },
    };
    var orbit: u8 = 0;
    for (keys.items, 0..) |k, i| {
        if (i > 0) {
            const prev = keys.items[i - 1];
            if (!std.mem.eql(u8, k.comp_smi, prev.comp_smi) or k.rank != prev.rank) {
                orbit += 1;
            }
        }
        mapping.orig_maps[i] = k.orig_map;
        mapping.new_maps[i] = @intCast(i + 1);
        mapping.orbit_of[i] = orbit;
    }

    applyMapRenumbering(env, mapping);
    return mapping;
}

const ContextEnvResult = struct {
    env_smi: []u8,
    mapping: AttMapping,
};

/// Computes the standardized canonical environment SMILES and attachment
/// renumbering map for `context_mol` at `radius`.
fn computeContextEnv(allocator: Allocator, context_mol: *const Mol, radius: u32, keep_stereo: bool) Error!ContextEnvResult {
    // Count attachment points.
    var orig_maps: [3]u32 = .{ 0, 0, 0 };
    var n_att: usize = 0;
    for (context_mol.atoms.items) |at| {
        if (at.atomic_num == 0 and at.atom_map > 0) {
            if (n_att >= 3) return error.BadOptions;
            orig_maps[n_att] = at.atom_map;
            n_att += 1;
        }
    }
    if (n_att == 0) return error.BadOptions;

    if (radius == 0) {
        std.mem.sort(u32, orig_maps[0..n_att], {}, std.sort.asc(u32));
        const env_smi = try std.fmt.allocPrint(allocator, "R0A{d}", .{n_att});
        return .{
            .env_smi = env_smi,
            .mapping = .{
                .n_att = n_att,
                .orig_maps = orig_maps,
                .new_maps = .{ 1, 2, 3 },
                // All attachment points share orbit 0 at radius 0.
                .orbit_of = .{ 0, 0, 0 },
            },
        };
    }

    var env_mol = try extractContextEnvMol(allocator, context_mol, radius);
    defer env_mol.deinit();
    if (!keep_stereo) stripStereoAndIsotopes(&env_mol);

    const mapping = try standardizeEnvAttachments(allocator, &env_mol, keep_stereo);
    const env_smi = try smiles_writer.write(allocator, &env_mol, .{
        .isomeric = keep_stereo,
        .all_bonds_explicit = true,
    });
    return .{ .env_smi = env_smi, .mapping = mapping };
}

/// Generates all within-orbit permutations of `1..n_att` (at most 6 for `n_att <= 3`).
fn orbitPermutations(n_att: usize, orbit_of: [3]u8, out: *[6][3]u32) usize {
    const all3 = [6][3]u8{
        .{ 0, 1, 2 }, .{ 0, 2, 1 }, .{ 1, 0, 2 },
        .{ 1, 2, 0 }, .{ 2, 0, 1 }, .{ 2, 1, 0 },
    };
    const all2 = [2][3]u8{ .{ 0, 1, 2 }, .{ 1, 0, 2 } };
    const candidates: []const [3]u8 = switch (n_att) {
        1 => &.{.{ 0, 1, 2 }},
        2 => &all2,
        3 => &all3,
        else => return 0,
    };
    var count: usize = 0;
    for (candidates) |p| {
        var valid = true;
        for (0..n_att) |i| {
            if (orbit_of[i] != orbit_of[p[i]]) {
                valid = false;
                break;
            }
        }
        if (valid) {
            out[count] = .{ @as(u32, p[0]) + 1, @as(u32, p[1]) + 1, @as(u32, p[2]) + 1 };
            count += 1;
        }
    }
    return count;
}

/// Writes canonical SMILES of `core` with its map numbers permuted by `perm`
/// (mapping old standardized map `1..n_att` -> `perm[old - 1]`).
fn writePermutedCore(allocator: Allocator, core: *const Mol, perm: [3]u32, keep_stereo: bool) Error![]u8 {
    var copy = try core.clone(allocator);
    defer copy.deinit();
    if (!keep_stereo) stripStereoAndIsotopes(&copy);
    for (copy.atoms.items) |*at| {
        if (at.atomic_num == 0 and at.atom_map >= 1 and at.atom_map <= 3) {
            at.atom_map = perm[at.atom_map - 1];
        }
    }
    return try smiles_writer.write(allocator, &copy, .{ .isomeric = keep_stereo });
}

// ---------------------------------------------------------------------------
// Database builder

pub const Builder = struct {
    gpa: Allocator,
    work: std.heap.ArenaAllocator,
    options: BuildOptions,
    pattern: Query,
    /// Key: `"{radius}\x00{env}\x00{core}"` -> `{ heavy_atoms, freq }`.
    counts: std.StringHashMapUnmanaged(CountRec) = .empty,
    keys: std.ArrayList(KeyMeta) = .empty,

    const CountRec = struct {
        heavy_atoms: u32,
        freq: u32,
    };

    const KeyMeta = struct {
        full_key: []const u8,
        radius: u32,
        env: []const u8,
        core: []const u8,
    };

    pub fn init(gpa: Allocator, options: BuildOptions) Error!Builder {
        if (options.min_radius > options.max_radius or options.max_cuts < 1 or options.max_cuts > 3) {
            return error.BadOptions;
        }
        const pattern = smarts.parse(gpa, default_cut_pattern, null) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => return error.InvalidSmarts,
        };
        return .{
            .gpa = gpa,
            .work = std.heap.ArenaAllocator.init(gpa),
            .options = options,
            .pattern = pattern,
        };
    }

    pub fn deinit(self: *Builder) void {
        self.pattern.deinit();
        self.work.deinit();
        self.* = undefined;
    }

    fn recordPair(self: *Builder, sa: Allocator, context_mol: *const Mol, core_mol: *const Mol) Error!void {
        const heavy = countHeavyAtoms(core_mol);
        if (heavy == 0) return;
        if (self.options.max_heavy_atoms > 0 and heavy > self.options.max_heavy_atoms) return;

        var core_std = try core_mol.clone(sa);
        defer core_std.deinit();
        if (!self.options.keep_stereo) stripStereoAndIsotopes(&core_std);

        const wa = self.work.allocator();
        var r = self.options.min_radius;
        while (r <= self.options.max_radius) : (r += 1) {
            const ctx_env = computeContextEnv(sa, context_mol, r, self.options.keep_stereo) catch continue;
            var core_mapped = try core_std.clone(sa);
            defer core_mapped.deinit();
            applyMapRenumbering(&core_mapped, ctx_env.mapping);

            var perms: [6][3]u32 = undefined;
            const n_perms = orbitPermutations(ctx_env.mapping.n_att, ctx_env.mapping.orbit_of, &perms);
            var seen_cores: [6][]const u8 = undefined;
            var n_seen: usize = 0;

            for (0..n_perms) |pi| {
                const csmi = try writePermutedCore(sa, &core_mapped, perms[pi], self.options.keep_stereo);
                var dup = false;
                for (seen_cores[0..n_seen]) |prev| {
                    if (std.mem.eql(u8, prev, csmi)) {
                        dup = true;
                        break;
                    }
                }
                if (dup) continue;
                seen_cores[n_seen] = csmi;
                n_seen += 1;

                const full_key = try std.fmt.allocPrint(wa, "{d}\x00{s}\x00{s}", .{ r, ctx_env.env_smi, csmi });
                const gop = try self.counts.getOrPut(wa, full_key);
                if (!gop.found_existing) {
                    gop.value_ptr.* = .{ .heavy_atoms = heavy, .freq = 1 };
                    try self.keys.append(wa, .{
                        .full_key = full_key,
                        .radius = r,
                        .env = try wa.dupe(u8, ctx_env.env_smi),
                        .core = try wa.dupe(u8, csmi),
                    });
                } else {
                    gop.value_ptr.freq += 1;
                }
            }
        }
    }

    /// Fragments `mol` and adds all resulting `(env, core)` pairs to the builder.
    pub fn addMol(self: *Builder, mol: *Mol) Error!void {
        var scratch = std.heap.ArenaAllocator.init(self.gpa);
        defer scratch.deinit();
        const sa = scratch.allocator();

        var res = try mmpa.fragmentMol(sa, mol, .{
            .min_cuts = 1,
            .max_cuts = self.options.max_cuts,
            .max_cut_bonds = self.options.max_cut_bonds,
            .pattern = &self.pattern,
        });
        defer res.deinit();

        for (res.items) |frag| {
            if (frag.core == null) {
                var chains = try root.parseSmiles(sa, frag.chains, .{});
                defer chains.deinit();
                const comp = try rgroup.components(sa, &chains);
                var n_comp: u32 = 0;
                for (comp) |c| n_comp = @max(n_comp, c + 1);
                if (n_comp != 2) continue;
                var pieces: [2]Mol = undefined;
                const keep = try sa.alloc(bool, chains.numAtoms());
                for (0..2) |pi| {
                    for (comp, keep) |c, *k| k.* = (c == pi);
                    var ed = try rgroup.extract(sa, &chains, keep, null, &.{});
                    pieces[pi] = ed.takeMol();
                }
                defer pieces[0].deinit();
                defer pieces[1].deinit();
                try self.recordPair(sa, &pieces[0], &pieces[1]);
                try self.recordPair(sa, &pieces[1], &pieces[0]);
            } else {
                var core_mol = try root.parseSmiles(sa, frag.core.?, .{});
                defer core_mol.deinit();
                var ctx_mol = try root.parseSmiles(sa, frag.chains, .{});
                defer ctx_mol.deinit();
                try self.recordPair(sa, &ctx_mol, &core_mol);
            }
        }
    }

    /// Finalizes the accumulated counts into a compact, deterministically
    /// ordered `Database`.
    pub fn finish(self: *Builder) Error!Database {
        var arena_state = std.heap.ArenaAllocator.init(self.gpa);
        errdefer arena_state.deinit();
        const arena = arena_state.allocator();

        const wa = self.work.allocator();
        const EnvAcc = struct {
            radius: u32,
            env: []const u8,
            entries: std.ArrayList(Entry) = .empty,
        };
        var by_env: std.StringHashMapUnmanaged(EnvAcc) = .empty;
        var env_keys: std.ArrayList([]const u8) = .empty;

        for (self.keys.items) |km| {
            const rec = self.counts.get(km.full_key).?;
            const ek = try std.fmt.allocPrint(arena, "{d}\x00{s}", .{ km.radius, km.env });
            const gop = try by_env.getOrPut(wa, ek);
            if (!gop.found_existing) {
                gop.value_ptr.* = .{ .radius = km.radius, .env = try arena.dupe(u8, km.env) };
                try env_keys.append(wa, ek);
            }
            try gop.value_ptr.entries.append(wa, .{
                .core = try arena.dupe(u8, km.core),
                .heavy_atoms = rec.heavy_atoms,
                .freq = rec.freq,
            });
        }

        var table: std.StringHashMapUnmanaged([]Entry) = .empty;
        const keys = try arena.alloc(RadiusEnvKey, env_keys.items.len);
        for (env_keys.items, 0..) |ek, i| {
            const acc = by_env.getPtr(ek).?;
            const slice = try arena.dupe(Entry, acc.entries.items);
            sortEntries(slice);
            try table.put(arena, ek, slice);
            keys[i] = .{ .radius = acc.radius, .env = acc.env };
        }
        sortKeys(keys);
        return .{ .arena = arena_state, .table = table, .keys = keys };
    }
};

/// Builds a `Database` from a slice of sanitized corpus molecules.
pub fn buildDatabase(allocator: Allocator, mols: []const *Mol, options: BuildOptions) Error!Database {
    var b = try Builder.init(allocator, options);
    defer b.deinit();
    for (mols) |m| try b.addMol(m);
    return b.finish();
}

// ---------------------------------------------------------------------------
// Splicing & structure generation (`mutate`, `grow`, `link`)

/// Joins `context_mol` and `core_smi` at matching `[*:k]` dummies via `molzip`,
/// sanitizes the product, and returns its canonical SMILES (or null if invalid).
fn spliceProduct(allocator: Allocator, context_mol: *const Mol, core_smi: []const u8, keep_stereo: bool) Allocator.Error!?[]u8 {
    var core = root.parseSmiles(allocator, core_smi, .{}) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => return null,
    };
    defer core.deinit();

    var prod = molzip.zip(allocator, &.{ context_mol, &core }, .{}) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => return null,
    };
    defer prod.deinit();

    try hydrogens.removeHs(&prod);
    sanitize_mod.sanitize(allocator, &prod, null) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => return null,
    };
    try stereo.cleanup(allocator, &prod);
    try hydrogens.removeHs(&prod);

    // Reject products that still contain leftover attachment dummies.
    for (prod.atoms.items) |at| {
        if (at.atomic_num == 0 and at.atom_map > 0) return null;
    }
    return try smiles_writer.write(allocator, &prod, .{ .isomeric = keep_stereo });
}

/// Generates 1-cut context molecules obtained by replacing each single hydrogen
/// on `mol` with `[*:1]` (or using the molecule as-is if it already carries a
/// single `[*:1]` attachment point). Deduplicates by canonical context SMILES.
fn generateHContexts(allocator: Allocator, mol: *Mol, target_map: u32, keep_stereo: bool) Error![]Mol {
    // Check if the molecule already has an explicit attachment dummy.
    var dummy_count: usize = 0;
    for (mol.atoms.items) |at| {
        if (at.atomic_num == 0 and at.atom_map > 0) dummy_count += 1;
    }
    if (dummy_count == 1) {
        var copy = try mol.clone(allocator);
        errdefer copy.deinit();
        for (copy.atoms.items) |*at| {
            if (at.atomic_num == 0 and at.atom_map > 0) at.atom_map = target_map;
        }
        const out = try allocator.alloc(Mol, 1);
        out[0] = copy;
        return out;
    }

    var with_hs = try mol.clone(allocator);
    defer with_hs.deinit();
    try hydrogens.addHs(&with_hs);

    var out: std.ArrayList(Mol) = .empty;
    errdefer {
        for (out.items) |*m| m.deinit();
        out.deinit(allocator);
    }
    var seen: std.StringHashMapUnmanaged(void) = .empty;
    defer {
        var it = seen.keyIterator();
        while (it.next()) |k| allocator.free(k.*);
        seen.deinit(allocator);
    }

    for (with_hs.atoms.items, 0..) |at, hi| {
        if (at.atomic_num != 1 or at.isotope != 0) continue;
        const bonds = with_hs.bondsOf(@intCast(hi));
        if (bonds.len != 1) continue;
        const nb = with_hs.neighbor(@intCast(hi), bonds[0]);
        if (with_hs.atoms.items[nb].atomic_num <= 1) continue;

        var ctx = try with_hs.clone(allocator);
        errdefer ctx.deinit();
        ctx.atoms.items[hi].atomic_num = 0;
        ctx.atoms.items[hi].atom_map = target_map;
        ctx.atoms.items[hi].explicit_hs = 0;
        ctx.atoms.items[hi].implicit_hs = 0;
        try hydrogens.removeHs(&ctx);
        if (!keep_stereo) {
            stripStereoAndIsotopes(&ctx);
        } else {
            try stereo.cleanup(allocator, &ctx);
        }

        const smi = try smiles_writer.write(allocator, &ctx, .{ .isomeric = keep_stereo });
        if (seen.contains(smi)) {
            allocator.free(smi);
            ctx.deinit();
            continue;
        }
        try seen.put(allocator, smi, {});
        try out.append(allocator, ctx);
    }

    return out.toOwnedSlice(allocator);
}

fn finalizeProducts(
    allocator: Allocator,
    arena_state: *std.heap.ArenaAllocator,
    products: *std.ArrayList([]const u8),
    max_replacements: usize,
) Allocator.Error!ProductList {
    _ = allocator;
    std.mem.sort([]const u8, products.items, {}, struct {
        fn less(_: void, a: []const u8, b: []const u8) bool {
            return std.mem.order(u8, a, b) == .lt;
        }
    }.less);
    const keep_len = if (max_replacements > 0 and products.items.len > max_replacements)
        max_replacements
    else
        products.items.len;
    return .{
        .arena = arena_state.*,
        .items = products.items[0..keep_len],
    };
}

/// Replaces fragments of `mol` with context-compatible fragments from `db`
/// (CReM's `mutate_mol`).
pub fn mutate(allocator: Allocator, db: *const Database, mol: *Mol, options: MutateOptions) Error!ProductList {
    if (options.min_size > options.max_size or options.min_inc > options.max_inc or
        options.max_cuts < 1 or options.max_cuts > 3)
    {
        return error.BadOptions;
    }

    var arena_state = std.heap.ArenaAllocator.init(allocator);
    errdefer arena_state.deinit();
    const arena = arena_state.allocator();

    var work = std.heap.ArenaAllocator.init(allocator);
    defer work.deinit();
    const wa = work.allocator();

    const input_smi = try smiles_writer.write(wa, mol, .{ .isomeric = options.keep_stereo });

    var products: std.ArrayList([]const u8) = .empty;
    var seen_products: std.StringHashMapUnmanaged(void) = .empty;
    try seen_products.put(wa, input_smi, {});

    const applyContext = struct {
        fn call(
            wa_in: Allocator,
            arena_in: Allocator,
            db_in: *const Database,
            opts: MutateOptions,
            ctx_mol: *const Mol,
            orig_core: ?*const Mol,
            orig_heavy: u32,
            prods: *std.ArrayList([]const u8),
            seen: *std.StringHashMapUnmanaged(void),
        ) Error!void {
            if (orig_heavy < opts.min_size or orig_heavy > opts.max_size) return;

            const ctx_env = computeContextEnv(wa_in, ctx_mol, opts.radius, opts.keep_stereo) catch return;
            const entries = try db_in.lookup(wa_in, opts.radius, ctx_env.env_smi);
            if (entries.len == 0) return;

            var ctx_renum = try ctx_mol.clone(wa_in);
            defer ctx_renum.deinit();
            if (!opts.keep_stereo) stripStereoAndIsotopes(&ctx_renum);
            applyMapRenumbering(&ctx_renum, ctx_env.mapping);

            var orig_core_smi: ?[]const u8 = null;
            if (orig_core) |oc| {
                var oc_copy = try oc.clone(wa_in);
                defer oc_copy.deinit();
                if (!opts.keep_stereo) stripStereoAndIsotopes(&oc_copy);
                applyMapRenumbering(&oc_copy, ctx_env.mapping);
                orig_core_smi = try smiles_writer.write(wa_in, &oc_copy, .{ .isomeric = opts.keep_stereo });
            }

            for (entries) |e| {
                if (e.freq < opts.min_freq) continue;
                if (e.heavy_atoms < opts.min_replace_size) continue;
                if (opts.max_replace_size > 0 and e.heavy_atoms > opts.max_replace_size) continue;
                const inc: i32 = @as(i32, @intCast(e.heavy_atoms)) - @as(i32, @intCast(orig_heavy));
                if (inc < opts.min_inc or inc > opts.max_inc) continue;
                if (orig_core_smi) |ocs| {
                    if (std.mem.eql(u8, e.core, ocs)) continue;
                }
                const prod_smi = (try spliceProduct(wa_in, &ctx_renum, e.core, opts.keep_stereo)) orelse continue;
                if (seen.contains(prod_smi)) continue;
                const owned = try arena_in.dupe(u8, prod_smi);
                try seen.put(wa_in, owned, {});
                try prods.append(arena_in, owned);
            }
        }
    }.call;

    // 1. Heavy-heavy fragmentations.
    var pattern = smarts.parse(allocator, default_cut_pattern, null) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => return error.InvalidSmarts,
    };
    defer pattern.deinit();

    var frags = try mmpa.fragmentMol(wa, mol, .{
        .min_cuts = 1,
        .max_cuts = options.max_cuts,
        .max_cut_bonds = options.max_cut_bonds,
        .pattern = &pattern,
    });
    defer frags.deinit();

    for (frags.items) |frag| {
        if (frag.core == null) {
            var chains = try root.parseSmiles(wa, frag.chains, .{});
            defer chains.deinit();
            const comp = try rgroup.components(wa, &chains);
            var n_comp: u32 = 0;
            for (comp) |c| n_comp = @max(n_comp, c + 1);
            if (n_comp != 2) continue;
            var pieces: [2]Mol = undefined;
            const keep = try wa.alloc(bool, chains.numAtoms());
            for (0..2) |pi| {
                for (comp, keep) |c, *k| k.* = (c == pi);
                var ed = try rgroup.extract(wa, &chains, keep, null, &.{});
                pieces[pi] = ed.takeMol();
            }
            defer pieces[0].deinit();
            defer pieces[1].deinit();
            try applyContext(wa, arena, db, options, &pieces[0], &pieces[1], countHeavyAtoms(&pieces[1]), &products, &seen_products);
            try applyContext(wa, arena, db, options, &pieces[1], &pieces[0], countHeavyAtoms(&pieces[0]), &products, &seen_products);
        } else {
            var core_mol = try root.parseSmiles(wa, frag.core.?, .{});
            defer core_mol.deinit();
            var ctx_mol = try root.parseSmiles(wa, frag.chains, .{});
            defer ctx_mol.deinit();
            try applyContext(wa, arena, db, options, &ctx_mol, &core_mol, countHeavyAtoms(&core_mol), &products, &seen_products);
        }
    }

    // 2. Hydrogen replacements when `min_size == 0`.
    if (options.min_size == 0) {
        const h_ctxs = try generateHContexts(wa, mol, 1, options.keep_stereo);
        defer {
            for (h_ctxs) |*m| m.deinit();
            wa.free(h_ctxs);
        }
        for (h_ctxs) |*ctx| {
            try applyContext(wa, arena, db, options, ctx, null, 0, &products, &seen_products);
        }
    }

    return finalizeProducts(allocator, &arena_state, &products, options.max_replacements);
}

/// Grows `mol` by attaching context-compatible 1-cut fragments at hydrogen
/// positions (or at an explicit `[*:1]` attachment point) (CReM's `grow_mol`).
pub fn grow(allocator: Allocator, db: *const Database, mol: *Mol, options: GrowOptions) Error!ProductList {
    if (options.max_atoms > 0 and options.min_atoms > options.max_atoms) return error.BadOptions;

    var arena_state = std.heap.ArenaAllocator.init(allocator);
    errdefer arena_state.deinit();
    const arena = arena_state.allocator();

    var work = std.heap.ArenaAllocator.init(allocator);
    defer work.deinit();
    const wa = work.allocator();

    var products: std.ArrayList([]const u8) = .empty;
    var seen: std.StringHashMapUnmanaged(void) = .empty;

    const h_ctxs = try generateHContexts(wa, mol, 1, options.keep_stereo);
    defer {
        for (h_ctxs) |*m| m.deinit();
        wa.free(h_ctxs);
    }

    for (h_ctxs) |*ctx| {
        const ctx_env = computeContextEnv(wa, ctx, options.radius, options.keep_stereo) catch continue;
        const entries = try db.lookup(wa, options.radius, ctx_env.env_smi);
        if (entries.len == 0) continue;

        var ctx_renum = try ctx.clone(wa);
        defer ctx_renum.deinit();
        applyMapRenumbering(&ctx_renum, ctx_env.mapping);

        for (entries) |e| {
            if (e.freq < options.min_freq) continue;
            if (e.heavy_atoms < options.min_atoms) continue;
            if (options.max_atoms > 0 and e.heavy_atoms > options.max_atoms) continue;
            const prod_smi = (try spliceProduct(wa, &ctx_renum, e.core, options.keep_stereo)) orelse continue;
            if (seen.contains(prod_smi)) continue;
            const owned = try arena.dupe(u8, prod_smi);
            try seen.put(wa, owned, {});
            try products.append(arena, owned);
        }
    }

    return finalizeProducts(allocator, &arena_state, &products, options.max_replacements);
}

/// Combines two single-attachment context molecules into one disconnected
/// 2-attachment context (`m1` with `[*:1]` and `m2` with `[*:2]`).
fn combineTwoContexts(allocator: Allocator, m1: *const Mol, m2: *const Mol, keep_stereo: bool) Allocator.Error!Mol {
    var out = try m1.clone(allocator);
    errdefer out.deinit();
    const atom_off: AtomIdx = @intCast(out.atoms.items.len);
    for (m2.atoms.items) |at| _ = try out.addAtom(at);
    for (m2.bonds.items) |b| {
        const new_bi = try out.addBond(b.begin + atom_off, b.end + atom_off, b.order);
        var nb = out.bonds.items[new_bi];
        nb.is_aromatic = b.is_aromatic;
        if (keep_stereo) {
            nb.dir = b.dir;
            nb.stereo = b.stereo;
            if (b.stereo != .none) {
                nb.stereo_atoms = .{ b.stereo_atoms[0] + atom_off, b.stereo_atoms[1] + atom_off };
            }
            nb.atrop = b.atrop;
        }
        out.bonds.items[new_bi] = nb;
    }
    if (keep_stereo and m2.stereo_groups.items.len > 0) {
        const tmp_atoms = try allocator.alloc(AtomIdx, m2.numAtoms());
        defer allocator.free(tmp_atoms);
        for (m2.stereo_groups.items) |g| {
            for (g.atoms, 0..) |ai, k| tmp_atoms[k] = ai + atom_off;
            try out.addStereoGroup(g.kind, g.id, tmp_atoms[0..g.atoms.len]);
        }
    }
    return out;
}

/// Links `mol1` and `mol2` using context-compatible 2-cut linkers from `db`
/// (CReM's `link_mols`). Uses explicit `[*:1]` dummies if present, otherwise
/// tries every replaceable hydrogen position on each molecule.
pub fn link(allocator: Allocator, db: *const Database, mol1: *Mol, mol2: *Mol, options: LinkOptions) Error!ProductList {
    if (options.max_atoms > 0 and options.min_atoms > options.max_atoms) return error.BadOptions;

    var arena_state = std.heap.ArenaAllocator.init(allocator);
    errdefer arena_state.deinit();
    const arena = arena_state.allocator();

    var work = std.heap.ArenaAllocator.init(allocator);
    defer work.deinit();
    const wa = work.allocator();

    const ctxs1 = try generateHContexts(wa, mol1, 1, options.keep_stereo);
    defer {
        for (ctxs1) |*m| m.deinit();
        wa.free(ctxs1);
    }
    const ctxs2 = try generateHContexts(wa, mol2, 2, options.keep_stereo);
    defer {
        for (ctxs2) |*m| m.deinit();
        wa.free(ctxs2);
    }

    var products: std.ArrayList([]const u8) = .empty;
    var seen: std.StringHashMapUnmanaged(void) = .empty;
    var seen_combined: std.StringHashMapUnmanaged(void) = .empty;

    for (ctxs1) |*c1| {
        for (ctxs2) |*c2| {
            var combined = try combineTwoContexts(wa, c1, c2, options.keep_stereo);
            defer combined.deinit();

            const ctx_env = computeContextEnv(wa, &combined, options.radius, options.keep_stereo) catch continue;
            applyMapRenumbering(&combined, ctx_env.mapping);

            const comb_smi = try smiles_writer.write(wa, &combined, .{ .isomeric = options.keep_stereo });
            if (seen_combined.contains(comb_smi)) continue;
            try seen_combined.put(wa, comb_smi, {});

            const entries = try db.lookup(wa, options.radius, ctx_env.env_smi);
            if (entries.len == 0) continue;

            for (entries) |e| {
                if (e.freq < options.min_freq) continue;
                if (e.heavy_atoms < options.min_atoms) continue;
                if (options.max_atoms > 0 and e.heavy_atoms > options.max_atoms) continue;
                const prod_smi = (try spliceProduct(wa, &combined, e.core, options.keep_stereo)) orelse continue;
                if (seen.contains(prod_smi)) continue;
                const owned = try arena.dupe(u8, prod_smi);
                try seen.put(wa, owned, {});
                try products.append(arena, owned);
            }
        }
    }

    return finalizeProducts(allocator, &arena_state, &products, options.max_replacements);
}

// ---------------------------------------------------------------------------
// Tests

const testing = std.testing;

test "CReM build, mutate, grow, link and TSV roundtrip" {
    const a = testing.allocator;
    const corpus_smis = [_][]const u8{
        "c1ccccc1",
        "Cc1ccccc1",
        "CCc1ccccc1",
        "Oc1ccccc1",
        "COc1ccccc1",
        "Fc1ccccc1",
        "Clc1ccccc1",
        "Nc1ccccc1",
        "c1ccc(Cc2ccccc2)cc1",
        "c1ccc(Oc2ccccc2)cc1",
        "c1ccc(Nc2ccccc2)cc1",
        "c1ccc(CCc2ccccc2)cc1",
        "c1ccc(COc2ccccc2)cc1",
    };

    var builder = try Builder.init(a, .{ .min_radius = 0, .max_radius = 2 });
    defer builder.deinit();
    for (corpus_smis) |s| {
        var m = try root.parseSmiles(a, s, .{});
        defer m.deinit();
        try builder.addMol(&m);
    }
    var db = try builder.finish();
    defer db.deinit();
    try testing.expect(db.numEnvs() > 0);
    try testing.expect(db.numEntries() > 0);

    // TSV roundtrip preserves exact database contents.
    var tsv: Io.Writer.Allocating = .init(a);
    defer tsv.deinit();
    try db.writeTsv(a, &tsv.writer);
    var db2 = try Database.readTsv(a, tsv.written());
    defer db2.deinit();
    try testing.expectEqual(db.numEnvs(), db2.numEnvs());
    try testing.expectEqual(db.numEntries(), db2.numEntries());

    // Mutate toluene at radius 1 (`min_size=1, max_size=5, min_inc=-5, max_inc=5`).
    var toluene = try root.parseSmiles(a, "Cc1ccccc1", .{});
    defer toluene.deinit();
    var mut = try mutate(a, &db2, &toluene, .{ .radius = 1, .min_size = 1, .max_size = 5, .min_inc = -5, .max_inc = 5 });
    defer mut.deinit();
    try expectProductSet(a, mut.items, &.{ "CCc1ccccc1", "COc1ccccc1", "Clc1ccccc1", "Fc1ccccc1", "Nc1ccccc1", "Oc1ccccc1" });

    // Grow benzene at radius 1.
    var benzene = try root.parseSmiles(a, "c1ccccc1", .{});
    defer benzene.deinit();
    var gr = try grow(a, &db2, &benzene, .{ .radius = 1, .min_atoms = 1, .max_atoms = 5 });
    defer gr.deinit();
    try expectProductSet(a, gr.items, &.{ "CCc1ccccc1", "COc1ccccc1", "Cc1ccccc1", "Clc1ccccc1", "Fc1ccccc1", "Nc1ccccc1", "Oc1ccccc1" });

    // Link two benzenes at radius 1.
    var lnk = try link(a, &db2, &benzene, &benzene, .{ .radius = 1, .min_atoms = 1, .max_atoms = 5 });
    defer lnk.deinit();
    try expectProductSet(a, lnk.items, &.{
        "c1ccc(CCc2ccccc2)cc1",
        "c1ccc(COc2ccccc2)cc1",
        "c1ccc(Cc2ccccc2)cc1",
        "c1ccc(Nc2ccccc2)cc1",
        "c1ccc(Oc2ccccc2)cc1",
    });
}

fn expectProductSet(allocator: Allocator, got: []const []const u8, want_raw: []const []const u8) !void {
    try testing.expectEqual(want_raw.len, got.len);
    const want = try allocator.alloc([]u8, want_raw.len);
    var built: usize = 0;
    defer {
        for (want[0..built]) |w| allocator.free(w);
        allocator.free(want);
    }
    for (want_raw, 0..) |s, i| {
        var m = try root.parseSmiles(allocator, s, .{});
        defer m.deinit();
        want[i] = try smiles_writer.write(allocator, &m, .{ .isomeric = false });
        built = i + 1;
    }
    std.mem.sort([]u8, want, {}, struct {
        fn less(_: void, x: []u8, y: []u8) bool {
            return std.mem.order(u8, x, y) == .lt;
        }
    }.less);
    for (want, got) |w, g| try testing.expectEqualStrings(w, g);
}

test "CReM fragment replacement is independent of input atom order" {
    const a = testing.allocator;
    const corpus = [_][]const u8{ "Cc1ccc(O)cc1", "Fc1ccc(O)cc1", "Clc1ccc(O)cc1", "Cc1ccc(N)cc1" };
    var b = try Builder.init(a, .{ .min_radius = 1, .max_radius = 2 });
    defer b.deinit();
    for (corpus) |s| {
        var m = try root.parseSmiles(a, s, .{});
        defer m.deinit();
        try b.addMol(&m);
    }
    var db = try b.finish();
    defer db.deinit();

    var m1 = try root.parseSmiles(a, "Cc1ccc(O)cc1", .{});
    defer m1.deinit();
    var m2 = try root.parseSmiles(a, "Oc1ccc(C)cc1", .{});
    defer m2.deinit();

    var r1 = try mutate(a, &db, &m1, .{ .radius = 1, .min_size = 1, .max_size = 3, .min_inc = -3, .max_inc = 3 });
    defer r1.deinit();
    var r2 = try mutate(a, &db, &m2, .{ .radius = 1, .min_size = 1, .max_size = 3, .min_inc = -3, .max_inc = 3 });
    defer r2.deinit();

    try testing.expectEqual(r1.items.len, r2.items.len);
    for (r1.items, r2.items) |s1, s2| try testing.expectEqualStrings(s1, s2);
}

test "CReM keep_stereo is invariant to input atom order and drops bogus boundary chirality" {
    const a = testing.allocator;
    // Corpus with chiral center and E/Z double bond.
    const corpus = [_][]const u8{
        "CC[C@H]1OC(=O)C1C",
        "CC[C@H]1OC(=O)C1F",
        "C/C=C/c1ccccc1",
        "F/C=C/c1ccccc1",
        "C[C@H](O)c1ccc(Oc2ccc([C@H](O)C)cc2)cc1",
    };

    var b = try Builder.init(a, .{ .min_radius = 1, .max_radius = 2, .keep_stereo = true });
    defer b.deinit();
    for (corpus) |s| {
        var m = try root.parseSmiles(a, s, .{});
        defer m.deinit();
        try b.addMol(&m);
    }
    var db = try b.finish();
    defer db.deinit();

    // Every radius-1 environment with two identical boundary dummies `*` must
    // not retain a bogus chiral mark (`@`).
    for (db.keys) |rk| {
        if (rk.radius == 1 and std.mem.indexOf(u8, rk.env, "*-[C@") != null) {
            return error.TestUnexpectedResult;
        }
    }

    // Reproducer from verifier: all 14 random shuffles of `CC[C@H]1OC(=O)C1`
    // must produce identical `grow` results at radius 2 with `keep_stereo = true`.
    var base = try root.parseSmiles(a, "CC[C@H]1OC(=O)C1", .{});
    defer base.deinit();
    var ref_grow = try grow(a, &db, &base, .{ .radius = 2, .min_atoms = 1, .max_atoms = 3, .keep_stereo = true });
    defer ref_grow.deinit();
    try testing.expect(ref_grow.items.len >= 2);
    for (1..15) |seed| {
        const shuf_smi = try smiles_writer.write(a, &base, .{ .shuffle_seed = @intCast(seed) });
        defer a.free(shuf_smi);
        var shuf = try root.parseSmiles(a, shuf_smi, .{});
        defer shuf.deinit();
        var got = try grow(a, &db, &shuf, .{ .radius = 2, .min_atoms = 1, .max_atoms = 3, .keep_stereo = true });
        defer got.deinit();
        try testing.expectEqual(ref_grow.items.len, got.items.len);
        for (ref_grow.items, got.items) |w, g| try testing.expectEqualStrings(w, g);
    }

    // Also check `mutate` with `keep_stereo = true` across shuffles of `CC[C@H]1OC(=O)C1C`
    // and `C/C=C/c1ccccc1`, and `link` across shuffles of `C[C@H](O)c1ccccc1`.
    var mut_base = try root.parseSmiles(a, "CC[C@H]1OC(=O)C1C", .{});
    defer mut_base.deinit();
    var ref_mut = try mutate(a, &db, &mut_base, .{ .radius = 2, .min_size = 1, .max_size = 3, .min_inc = -2, .max_inc = 2, .keep_stereo = true });
    defer ref_mut.deinit();
    try testing.expect(ref_mut.items.len >= 1);
    for (1..8) |seed| {
        const shuf_smi = try smiles_writer.write(a, &mut_base, .{ .shuffle_seed = @intCast(seed) });
        defer a.free(shuf_smi);
        var shuf = try root.parseSmiles(a, shuf_smi, .{});
        defer shuf.deinit();
        var got = try mutate(a, &db, &shuf, .{ .radius = 2, .min_size = 1, .max_size = 3, .min_inc = -2, .max_inc = 2, .keep_stereo = true });
        defer got.deinit();
        try testing.expectEqual(ref_mut.items.len, got.items.len);
        for (ref_mut.items, got.items) |w, g| try testing.expectEqualStrings(w, g);
    }

    var lnk_base = try root.parseSmiles(a, "C[C@H](O)c1ccccc1", .{});
    defer lnk_base.deinit();
    var ref_lnk = try link(a, &db, &lnk_base, &lnk_base, .{ .radius = 1, .min_atoms = 1, .max_atoms = 3, .keep_stereo = true });
    defer ref_lnk.deinit();
    try testing.expect(ref_lnk.items.len >= 1);
    for (1..6) |seed| {
        const shuf_smi = try smiles_writer.write(a, &lnk_base, .{ .shuffle_seed = @intCast(seed) });
        defer a.free(shuf_smi);
        var shuf = try root.parseSmiles(a, shuf_smi, .{});
        defer shuf.deinit();
        var got = try link(a, &db, &shuf, &shuf, .{ .radius = 1, .min_atoms = 1, .max_atoms = 3, .keep_stereo = true });
        defer got.deinit();
        try testing.expectEqual(ref_lnk.items.len, got.items.len);
        for (ref_lnk.items, got.items) |w, g| try testing.expectEqualStrings(w, g);
    }
}
