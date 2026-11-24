//! RDKit's path-based ("Daylight-like") fingerprint: `Chem.RDKFingerprint`
//! and `rdFingerprintGenerator.GetRDKitFPGenerator`.
//!
//! Every connected subgraph of `min_path` to `max_path` bonds, branched ones
//! included, is hashed from its bonds: each bond by its type, the
//! (element, aromaticity) of its two atoms and how they are connected inside
//! the subgraph. The hash sets one bit and seeds a small Mersenne twister
//! that picks the remaining `bits_per_feature - 1` bits.
//!
//! The result is identical to RDKit's, bit for bit, for molecules both
//! toolkits perceive the same way. Linear paths only (`branchedPaths=False`),
//! restricting to paths from given atoms, custom atom invariants and count
//! simulation are not supported.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const fingerprint = @import("fingerprint.zig");

const Mol = mol_mod.Mol;
const BondIdx = mol_mod.BondIdx;
const hashCombine = fingerprint.hashCombine;

/// Longest subgraph `Options.max_path` may ask for.
pub const max_path_limit = 16;

pub const Options = struct {
    /// Smallest and largest subgraph, in bonds. RDKit's defaults.
    min_path: u32 = 1,
    max_path: u32 = 7,
    /// Bits set per subgraph (RDKit `nBitsPerHash`, `numBitsPerFeature`).
    bits_per_feature: u32 = 2,
    /// Include bonds to hydrogen atoms that are part of the graph.
    use_hs: bool = true,
    /// Distinguish bond types. Without it only connectivity is hashed.
    use_bond_order: bool = true,
};

/// RDKit's default size.
pub const default_size = 2048;

/// The generator RDKit seeds with each subgraph hash: a Mersenne twister
/// with the tempering of MT19937 but a state of four words, so that seeding
/// is cheap (`boost::random::mersenne_twister<uint32_t, 32, 4, 2, 31, ...>`).
const Twister = struct {
    state: [n]u32,
    next: usize,

    const n = 4;
    const m = 2;
    const a: u32 = 0x9908b0df;
    const upper: u32 = 0x80000000;
    const lower: u32 = 0x7fffffff;

    fn init(seed: u32) Twister {
        var x: [n]u32 = undefined;
        x[0] = seed;
        for (1..n) |i| {
            x[i] = 1812433253 *% (x[i - 1] ^ (x[i - 1] >> 30)) +% @as(u32, @intCast(i));
        }
        // Boost replaces the low bits of the first word by what the
        // recurrence run backwards says they were, and refuses an all-zero
        // state.
        var y0 = x[m - 1] ^ x[n - 1];
        y0 = if (y0 & upper != 0) ((y0 ^ a) << 1) | 1 else y0 << 1;
        x[0] = (x[0] & upper) | (y0 & lower);
        if (x[0] == 0 and x[1] == 0 and x[2] == 0 and x[3] == 0) x[0] = upper;
        return .{ .state = x, .next = n };
    }

    fn twist(self: *Twister) void {
        const x = &self.state;
        for (0..n) |j| {
            const following = x[(j + 1) % n];
            const y = (x[j] & upper) | (following & lower);
            x[j] = x[(j + m) % n] ^ (y >> 1) ^ ((following & 1) *% a);
        }
        self.next = 0;
    }

    fn word(self: *Twister) u32 {
        if (self.next == n) self.twist();
        var z = self.state[self.next];
        self.next += 1;
        z ^= z >> 11;
        z ^= (z << 7) & 0x9d2c5680;
        z ^= (z << 15) & 0xefc60000;
        z ^= z >> 18;
        return z;
    }

    /// `boost::uniform_int<>(0, INT_MAX)`: with a 32-bit source that is the
    /// upper 31 bits of one word.
    fn draw(self: *Twister) u32 {
        return self.word() >> 1;
    }
};

/// What is hashed for one bond, apart from its position in a subgraph.
const BondKey = struct {
    begin: mol_mod.AtomIdx,
    end: mol_mod.AtomIdx,
    begin_invariant: u32,
    end_invariant: u32,
    bond_type: u32,
};

/// RDKit's default atom invariant for this fingerprint.
fn atomInvariant(a: mol_mod.Atom) u32 {
    return (@as(u32, a.atomic_num % 128) << 1) | @intFromBool(a.is_aromatic);
}

const Walker = struct {
    options: Options,
    keys: []const BondKey,
    /// Bonds sharing an atom with bond `i`:
    /// `adjacent[offsets[i]..offsets[i + 1]]`.
    offsets: []const u32,
    adjacent: []const BondIdx,
    /// One set of bonds per recursion level, `words_per_set` words each:
    /// the bonds that may no longer be added below that level.
    forbidden: []u64,
    words_per_set: usize,
    /// Bonds that could extend the subgraph, one stack per level.
    candidates: []std.ArrayList(BondIdx),
    allocator: Allocator,
    /// Zero outside `hash`.
    atom_degree: []u8,
    path: [max_path_limit]BondIdx = undefined,

    fn level(self: *Walker, depth: usize) []u64 {
        return self.forbidden[depth * self.words_per_set ..][0..self.words_per_set];
    }

    fn isSet(set: []const u64, bond: BondIdx) bool {
        return (set[bond / 64] >> @intCast(bond % 64)) & 1 == 1;
    }

    fn mark(set: []u64, bond: BondIdx) void {
        set[bond / 64] |= @as(u64, 1) << @intCast(bond % 64);
    }

    /// Enumerates every connected subgraph once: subgraphs grow one bond at
    /// a time from a root bond, and a bond that has had its turn at some
    /// level is forbidden in everything grown from that level afterwards.
    fn run(self: *Walker, sink: anytype) Allocator.Error!void {
        const root = self.level(0);
        for (0..self.keys.len) |i| {
            const bond: BondIdx = @intCast(i);
            if (isSet(root, bond)) continue;
            mark(root, bond);
            self.path[0] = bond;
            if (self.options.max_path > 1) {
                @memcpy(self.level(1), root);
                const cands = &self.candidates[1];
                cands.clearRetainingCapacity();
                try cands.appendSlice(self.allocator, self.adjacent[self.offsets[bond]..self.offsets[bond + 1]]);
            }
            try self.extend(1, sink);
        }
    }

    /// `len` bonds are on the path; `level(len)` and `candidates[len]`
    /// belong to this call.
    fn extend(self: *Walker, len: usize, sink: anytype) Allocator.Error!void {
        if (len >= self.options.min_path) try sink.subgraph(self, self.path[0..len]);
        if (len == self.options.max_path) return;
        const forbidden = self.level(len);
        const cands = &self.candidates[len];
        while (cands.pop()) |next| {
            if (isSet(forbidden, next)) continue;
            mark(forbidden, next);
            self.path[len] = next;
            if (len + 1 < self.options.max_path) {
                @memcpy(self.level(len + 1), forbidden);
                const child = &self.candidates[len + 1];
                child.clearRetainingCapacity();
                try child.appendSlice(self.allocator, cands.items);
                for (self.adjacent[self.offsets[next]..self.offsets[next + 1]]) |b| {
                    if (!isSet(forbidden, b)) try child.append(self.allocator, b);
                }
            }
            try self.extend(len + 1, sink);
        }
    }

    /// Hash of a subgraph, independent of the order of its bonds.
    fn hash(self: *Walker, path: []const BondIdx) u32 {
        const degree = self.atom_degree;
        for (path) |b| {
            degree[self.keys[b].begin] += 1;
            degree[self.keys[b].end] += 1;
        }
        var hashes: [max_path_limit + 1]u32 = undefined;
        var n_atoms: u32 = 0;
        for (path, 0..) |b, i| {
            const key = self.keys[b];
            var inv1 = key.begin_invariant;
            var inv2 = key.end_invariant;
            var deg1: u32 = degree[key.begin];
            var deg2: u32 = degree[key.end];
            // Bonds of the subgraph sharing an atom with this one.
            const neighbors = deg1 + deg2 - 2;
            if (inv1 < inv2) {
                std.mem.swap(u32, &inv1, &inv2);
                std.mem.swap(u32, &deg1, &deg2);
            } else if (inv1 == inv2 and deg1 < deg2) {
                std.mem.swap(u32, &deg1, &deg2);
            }
            var h = neighbors;
            h = hashCombine(h, key.bond_type);
            h = hashCombine(h, inv1);
            h = hashCombine(h, deg1);
            h = hashCombine(h, inv2);
            h = hashCombine(h, deg2);
            hashes[i] = h;
        }
        for (path) |b| {
            const key = self.keys[b];
            n_atoms += @intFromBool(degree[key.begin] != 0);
            degree[key.begin] = 0;
            n_atoms += @intFromBool(degree[key.end] != 0);
            degree[key.end] = 0;
        }
        if (path.len == 1) return hashes[0];
        std.mem.sort(u32, hashes[0..path.len], {}, std.sort.asc(u32));
        // The number of atoms tells a ring from a branched chain with the
        // same bonds.
        hashes[path.len] = n_atoms;
        var seed: u32 = 0;
        for (hashes[0 .. path.len + 1]) |h| seed = hashCombine(seed, h);
        return seed;
    }
};

/// Calls `sink.subgraph(walker, bonds)` for every subgraph.
fn enumerate(allocator: Allocator, mol: *const Mol, options: Options, sink: anytype) Allocator.Error!void {
    std.debug.assert(options.min_path >= 1 and options.min_path <= options.max_path);
    std.debug.assert(options.max_path <= max_path_limit);
    std.debug.assert(options.bits_per_feature >= 1);
    const n_bonds = mol.numBonds();
    if (n_bonds == 0) return;

    var arena = std.heap.ArenaAllocator.init(allocator);
    defer arena.deinit();
    const scratch = arena.allocator();

    const keys = try scratch.alloc(BondKey, n_bonds);
    const words_per_set = (n_bonds + 63) / 64;
    const forbidden = try scratch.alloc(u64, words_per_set * options.max_path);
    @memset(forbidden, 0);
    for (mol.bonds.items, keys, 0..) |b, *key, i| {
        const begin = mol.atoms.items[b.begin];
        const end = mol.atoms.items[b.end];
        key.* = .{
            .begin = b.begin,
            .end = b.end,
            .begin_invariant = atomInvariant(begin),
            .end_invariant = atomInvariant(end),
            .bond_type = if (options.use_bond_order) fingerprint.bondTypeCode(b) else 1,
        };
        if (!options.use_hs and (begin.atomic_num == 1 or end.atomic_num == 1)) {
            Walker.mark(forbidden[0..words_per_set], @intCast(i));
        }
    }

    const offsets = try scratch.alloc(u32, n_bonds + 1);
    var total: u32 = 0;
    for (mol.bonds.items, 0..) |b, i| {
        offsets[i] = total;
        total += mol.degree(b.begin) + mol.degree(b.end) - 2;
    }
    offsets[n_bonds] = total;
    const adjacent = try scratch.alloc(BondIdx, total);
    for (mol.bonds.items, 0..) |b, i| {
        var at = offsets[i];
        for ([2]mol_mod.AtomIdx{ b.begin, b.end }) |atom| {
            for (mol.bondsOf(atom)) |other| {
                if (other == i) continue;
                adjacent[at] = other;
                at += 1;
            }
        }
    }

    const candidates = try scratch.alloc(std.ArrayList(BondIdx), options.max_path);
    @memset(candidates, .empty);
    const atom_degree = try scratch.alloc(u8, mol.numAtoms());
    @memset(atom_degree, 0);

    var walker: Walker = .{
        .options = options,
        .keys = keys,
        .offsets = offsets,
        .adjacent = adjacent,
        .forbidden = forbidden,
        .words_per_set = words_per_set,
        .candidates = candidates,
        .allocator = scratch,
        .atom_degree = atom_degree,
    };
    try walker.run(sink);
}

/// Calls `visitor.subgraph(bonds)` once for every connected subgraph of
/// `options.min_path` to `options.max_path` bonds (RDKit
/// `findAllSubgraphsOfLengthsMtoN`); without `options.use_hs` bonds to
/// hydrogen atoms are left out. `bonds` is only valid during the call.
/// The other options are ignored.
pub fn forEachSubgraph(allocator: Allocator, mol: *const Mol, options: Options, visitor: anytype) Allocator.Error!void {
    const Adapter = struct {
        inner: @TypeOf(visitor),
        fn subgraph(self: *@This(), _: *Walker, path: []const BondIdx) Allocator.Error!void {
            try self.inner.subgraph(path);
        }
    };
    var adapter: Adapter = .{ .inner = visitor };
    try enumerate(allocator, mol, options, &adapter);
}

const BitSink = struct {
    words: []u64,
    n_bits: usize,

    fn set(self: *BitSink, code: u32) void {
        const bit = code % self.n_bits;
        self.words[bit / 64] |= @as(u64, 1) << @intCast(bit % 64);
    }

    fn subgraph(self: *BitSink, walker: *Walker, path: []const BondIdx) Allocator.Error!void {
        const seed = walker.hash(path);
        const bits_per_feature = walker.options.bits_per_feature;
        self.set(seed);
        if (bits_per_feature == 1) return;
        var rng = Twister.init(seed);
        for (1..bits_per_feature) |_| self.set(rng.draw());
    }
};

const CountSink = struct {
    allocator: Allocator,
    counts: std.AutoHashMapUnmanaged(u32, u32) = .empty,

    fn add(self: *CountSink, code: u32) Allocator.Error!void {
        const gop = try self.counts.getOrPut(self.allocator, code);
        if (!gop.found_existing) gop.value_ptr.* = 0;
        gop.value_ptr.* += 1;
    }

    fn subgraph(self: *CountSink, walker: *Walker, path: []const BondIdx) Allocator.Error!void {
        const seed = walker.hash(path);
        const bits_per_feature = walker.options.bits_per_feature;
        try self.add(seed);
        if (bits_per_feature == 1) return;
        var rng = Twister.init(seed);
        for (1..bits_per_feature) |_| try self.add(rng.draw());
    }
};

/// Computes the fingerprint of the sanitized molecule folded into `n_bits`
/// bits (RDKit `RDKFingerprint(mol, fpSize=n_bits)`). `words` must hold
/// `fingerprint.wordCount(n_bits)` words and is overwritten.
pub fn bits(allocator: Allocator, mol: *const Mol, options: Options, n_bits: usize, words: []u64) Allocator.Error!void {
    std.debug.assert(n_bits > 0 and words.len == fingerprint.wordCount(n_bits));
    @memset(words, 0);
    var sink: BitSink = .{ .words = words, .n_bits = n_bits };
    try enumerate(allocator, mol, options, &sink);
}

const AtomBitSink = struct {
    mol: *const Mol,
    words: []u64,
    n_bits: usize,
    per_atom: usize,

    fn set(self: *AtomBitSink, path: []const BondIdx, code: u32) void {
        const bit = code % self.n_bits;
        for (path) |bi| {
            const b = self.mol.bonds.items[bi];
            for ([2]mol_mod.AtomIdx{ b.begin, b.end }) |atom| {
                self.words[atom * self.per_atom + bit / 64] |= @as(u64, 1) << @intCast(bit % 64);
            }
        }
    }

    fn subgraph(self: *AtomBitSink, walker: *Walker, path: []const BondIdx) Allocator.Error!void {
        const seed = walker.hash(path);
        const bits_per_feature = walker.options.bits_per_feature;
        self.set(path, seed);
        if (bits_per_feature == 1) return;
        var rng = Twister.init(seed);
        for (1..bits_per_feature) |_| self.set(path, rng.draw());
    }
};

/// The bits each atom takes part in (RDKit `RDKFingerprint(mol, atomBits=...)`):
/// every bit set by a subgraph that contains the atom. `words` holds
/// `fingerprint.wordCount(n_bits)` words per atom, one atom after the other,
/// and is overwritten.
pub fn atomBits(allocator: Allocator, mol: *const Mol, options: Options, n_bits: usize, words: []u64) Allocator.Error!void {
    const per_atom = fingerprint.wordCount(n_bits);
    std.debug.assert(n_bits > 0 and words.len == per_atom * mol.numAtoms());
    @memset(words, 0);
    var sink: AtomBitSink = .{ .mol = mol, .words = words, .n_bits = n_bits, .per_atom = per_atom };
    try enumerate(allocator, mol, options, &sink);
}

/// Fingerprint of a size fixed at compile time.
pub fn bitVector(comptime n_bits: usize, allocator: Allocator, mol: *const Mol, options: Options) Allocator.Error!fingerprint.BitVector(n_bits) {
    var out: fingerprint.BitVector(n_bits) = .{};
    try bits(allocator, mol, options, n_bits, &out.words);
    return out;
}

/// Unfolded count fingerprint (RDKit `GetSparseCountFingerprint` of the
/// RDKit fingerprint generator): how often each 32-bit code is produced.
pub fn counts(allocator: Allocator, mol: *const Mol, options: Options) Allocator.Error!fingerprint.CountFingerprint {
    var sink: CountSink = .{ .allocator = allocator };
    defer sink.counts.deinit(allocator);
    try enumerate(allocator, mol, options, &sink);

    const items = try allocator.alloc(fingerprint.CountFingerprint.Item, sink.counts.count());
    var it = sink.counts.iterator();
    var i: usize = 0;
    while (it.next()) |entry| : (i += 1) {
        items[i] = .{ .code = entry.key_ptr.*, .count = entry.value_ptr.* };
    }
    const lessThan = struct {
        fn lessThan(_: void, a: fingerprint.CountFingerprint.Item, b: fingerprint.CountFingerprint.Item) bool {
            return a.code < b.code;
        }
    }.lessThan;
    std.mem.sort(fingerprint.CountFingerprint.Item, items, {}, lessThan);
    return .{ .allocator = allocator, .items = items };
}

// ---------------------------------------------------------------------------

const testing = std.testing;
const parseSmiles = @import("root.zig").parseSmiles;

fn expectBits(smiles: []const u8, options: Options, expected: []const u8) !void {
    errdefer std.debug.print("smiles: {s}\n", .{smiles});
    var m = try parseSmiles(testing.allocator, smiles, .{});
    defer m.deinit();
    const fp = try bitVector(128, testing.allocator, &m, options);
    var on: std.ArrayList(u8) = .empty;
    defer on.deinit(testing.allocator);
    for (0..128) |bit| {
        if (fp.isSet(bit)) try on.append(testing.allocator, @intCast(bit));
    }
    try testing.expectEqualSlices(u8, expected, on.items);
}

// Chem.RDKFingerprint(mol, fpSize=128, ...) of RDKit 2026.09.2.
test "bits agree with RDKit" {
    try expectBits("CCO", .{}, &.{ 28, 31, 50, 59, 64, 108 });
    try expectBits("c1ccccc1", .{}, &.{ 2, 7, 24, 33, 38, 66, 74, 97, 103, 115, 120 });
    try expectBits("C1CC1N", .{}, &.{ 13, 14, 16, 21, 23, 28, 34, 69, 70, 81, 108, 112, 127 });
    try expectBits("[2H]O[2H]", .{}, &.{ 40, 72, 92, 113 });
    // No bonds, no bits.
    try expectBits("[Na+].[Cl-]", .{}, &.{});
    try expectBits("C", .{}, &.{});
    try expectBits("", .{}, &.{});
}

test "options" {
    const aspirin = "CC(=O)Oc1ccccc1C(=O)O";
    try expectBits(aspirin, .{ .max_path = 3 }, &.{
        1,  2,  9,  13, 21, 23,  24,  25,  28,  31,  33,  34,  36,  38,  41,
        44, 50, 51, 58, 59, 60,  62,  63,  64,  69,  70,  74,  76,  78,  79,
        81, 83, 86, 91, 97, 104, 108, 112, 114, 115, 117, 118, 120, 126,
    });
    try expectBits(aspirin, .{ .min_path = 2, .max_path = 4, .bits_per_feature = 1 }, &.{
        9,  13, 21, 23, 29, 32, 33, 38, 41, 44,  51,  58,  60,  63,  64,  66,  69,  70,
        77, 80, 81, 83, 87, 92, 96, 97, 99, 100, 104, 106, 107, 112, 115, 120, 121, 124,
    });
    try expectBits(aspirin, .{ .bits_per_feature = 4, .max_path = 2 }, &.{
        2,  4,  9,  15, 16, 21, 22, 25,  28,  31,  33,  34,  36,  38,  41,  44,
        45, 50, 51, 56, 59, 61, 62, 63,  64,  65,  66,  67,  70,  73,  74,  76,
        83, 85, 87, 91, 93, 97, 98, 100, 101, 104, 108, 112, 115, 117, 120, 126,
    });
    try expectBits(aspirin, .{ .use_bond_order = false, .max_path = 3 }, &.{
        3,  6,  7,  8,  12, 14, 20, 21, 27,  28,  31,  34,  36,  37,  42,  44,  50,  58,
        59, 64, 67, 69, 73, 83, 91, 95, 102, 103, 104, 107, 108, 114, 118, 119, 120, 121,
    });
    try expectBits("[2H]C([2H])O", .{ .use_hs = true }, &.{ 8, 16, 50, 59, 60, 68, 83, 92, 106, 125 });
    try expectBits("[2H]C([2H])O", .{ .use_hs = false }, &.{ 50, 59 });
}

fn expectCounts(smiles: []const u8, expected: []const fingerprint.CountFingerprint.Item) !void {
    errdefer std.debug.print("smiles: {s}\n", .{smiles});
    var m = try parseSmiles(testing.allocator, smiles, .{});
    defer m.deinit();
    var fp = try counts(testing.allocator, &m, .{});
    defer fp.deinit();
    try testing.expectEqualSlices(fingerprint.CountFingerprint.Item, expected, fp.items);
}

// rdFingerprintGenerator.GetRDKitFPGenerator().GetSparseCountFingerprint.
test "unfolded counts agree with RDKit" {
    // Three subgraphs (two bonds and the pair), two codes each.
    try expectCounts("CCO", &.{
        .{ .code = 54413874, .count = 1 },   .{ .code = 986785516, .count = 1 },
        .{ .code = 1135572127, .count = 1 }, .{ .code = 1524090560, .count = 1 },
        .{ .code = 4274652475, .count = 1 }, .{ .code = 4275705116, .count = 1 },
    });
    // Three single bonds, three pairs and the ring.
    try expectCounts("C1CC1", &.{
        .{ .code = 986785516, .count = 3 },  .{ .code = 1433230021, .count = 3 },
        .{ .code = 1509327429, .count = 1 }, .{ .code = 1940446997, .count = 3 },
        .{ .code = 2172292514, .count = 1 }, .{ .code = 4275705116, .count = 3 },
    });
}

test "subgraphs are enumerated once each" {
    const Counter = struct {
        n: usize = 0,
        fn subgraph(self: *@This(), _: *Walker, _: []const BondIdx) Allocator.Error!void {
            self.n += 1;
        }
    };
    const cases = [_]struct { smi: []const u8, max_path: u32, expected: usize }{
        // A chain of n bonds has n - k + 1 sub-chains of k bonds.
        .{ .smi = "CCCCCC", .max_path = 7, .expected = 5 + 4 + 3 + 2 + 1 },
        // Neopentane: any subset of the four bonds is connected.
        .{ .smi = "CC(C)(C)C", .max_path = 7, .expected = 15 },
        // A ring of six bonds: six connected subsets of each size below six,
        // and the ring itself.
        .{ .smi = "C1CCCCC1", .max_path = 7, .expected = 5 * 6 + 1 },
        .{ .smi = "C1CCCCC1", .max_path = 2, .expected = 12 },
    };
    for (cases) |c| {
        var m = try parseSmiles(testing.allocator, c.smi, .{});
        defer m.deinit();
        var counter: Counter = .{};
        try enumerate(testing.allocator, &m, .{ .max_path = c.max_path }, &counter);
        try testing.expectEqual(c.expected, counter.n);
    }
}

test "fingerprint does not depend on atom order" {
    const spellings = [_][]const u8{ "CC(=O)Oc1ccccc1C(=O)O", "OC(=O)c1ccccc1OC(C)=O", "c1ccc(OC(=O)C)c(c1)C(O)=O" };
    var first = try parseSmiles(testing.allocator, spellings[0], .{});
    defer first.deinit();
    const reference = try bitVector(2048, testing.allocator, &first, .{});
    for (spellings[1..]) |smi| {
        var m = try parseSmiles(testing.allocator, smi, .{});
        defer m.deinit();
        const fp = try bitVector(2048, testing.allocator, &m, .{});
        try testing.expectEqualSlices(u64, &reference.words, &fp.words);
    }
}

test "twister follows boost" {
    // More draws than the state has words, so that a second twist is
    // covered. The last seed is the hash of a C-C single bond, whose first
    // draw is the other code RDKit reports for ethane.
    const cases = [_]struct { seed: u32, draws: [6]u32 }{
        .{ .seed = 42, .draws = .{ 941989602, 688576677, 593658773, 1512393823, 310686971, 1806571483 } },
        .{ .seed = 0, .draws = .{ 1496176932, 2105222867, 660608917, 1451901304, 1928877777, 474653706 } },
        .{ .seed = 4275705116, .draws = .{ 986785516, 1101930808, 100920919, 1121667437, 1998816498, 1282995050 } },
    };
    for (cases) |c| {
        var rng = Twister.init(c.seed);
        for (c.draws) |expected| try testing.expectEqual(expected, rng.draw());
    }
}
