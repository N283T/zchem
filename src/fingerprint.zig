//! Morgan (circular, ECFP-like) fingerprints and similarity measures.
//!
//! The fingerprints are meant to be identical to those of RDKit's
//! `rdFingerprintGenerator.GetMorganGenerator(radius, fpSize)` with default
//! settings: same atom invariants, same hash function, same handling of
//! duplicate environments. That makes fingerprints interchangeable between
//! the toolkits wherever both perceive the molecule the same way.
//!
//! Chirality (`includeChirality`) is not supported: RDKit folds CIP labels
//! into the hash, and zchem does not assign CIP labels.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const element = @import("element.zig");
const descriptors = @import("descriptors.zig");

const Mol = mol_mod.Mol;
const AtomIdx = mol_mod.AtomIdx;

// ---------------------------------------------------------------------------
// Hashing.

/// `boost::hash_combine` as vendored by RDKit (`RDGeneral/hash/hash.hpp`),
/// where the seed is 32 bits wide on every platform and overflow wraps.
fn hashCombine(seed: u32, value: u32) u32 {
    return seed ^ (value +% 0x9e3779b9 +% (seed << 6) +% (seed >> 2));
}

fn hashRange(values: []const u32) u32 {
    var seed: u32 = 0;
    for (values) |v| seed = hashCombine(seed, v);
    return seed;
}

/// Numeric value of RDKit's `Bond::BondType`, which is what its Morgan
/// generator hashes for a bond.
fn bondInvariant(order: mol_mod.BondOrder) u32 {
    return switch (order) {
        .single => 1,
        .double => 2,
        .triple => 3,
        .quadruple => 4,
        .aromatic => 12,
        .dative => 17,
        .zero => 21,
    };
}

/// Ring membership the way RDKit perceives it: dative and zero-order bonds
/// do not close rings, so the atoms of a chelate ring are not ring atoms.
/// zchem's own ring perception counts such rings; the fingerprint follows
/// RDKit here to keep the bits interchangeable.
fn covalentRingAtoms(allocator: Allocator, mol: *Mol, in_ring: []bool) Allocator.Error!void {
    var any_excluded = false;
    for (mol.bonds.items) |b| any_excluded = any_excluded or b.order == .dative or b.order == .zero;
    if (!any_excluded) {
        const info = try mol.ringInfo();
        for (in_ring, 0..) |*r, i| r.* = info.isAtomInRing(@intCast(i));
        return;
    }
    // Rare (metal complexes): perceive rings again on the covalent skeleton.
    var skeleton = Mol.init(allocator);
    defer skeleton.deinit();
    for (0..mol.numAtoms()) |_| _ = try skeleton.addAtom(.{});
    for (mol.bonds.items) |b| {
        if (b.order != .dative and b.order != .zero) _ = try skeleton.addBond(b.begin, b.end, .single);
    }
    const info = try skeleton.ringInfo();
    for (in_ring, 0..) |*r, i| r.* = info.isAtomInRing(@intCast(i));
}

/// Initial atom identifiers (RDKit `getConnectivityInvariants`): a hash of
/// atomic number, number of neighbours including hydrogens, hydrogen count,
/// formal charge, isotope mass difference and ring membership. The caller
/// owns the result.
pub fn connectivityInvariants(allocator: Allocator, mol: *Mol) Allocator.Error![]u32 {
    const in_ring = try allocator.alloc(bool, mol.numAtoms());
    defer allocator.free(in_ring);
    try covalentRingAtoms(allocator, mol, in_ring);

    const out = try allocator.alloc(u32, mol.numAtoms());
    for (mol.atoms.items, out, in_ring, 0..) |a, *inv, ring, i| {
        const atom: AtomIdx = @intCast(i);
        var h_neighbors: u32 = 0;
        for (mol.bondsOf(atom)) |bi| {
            h_neighbors += @intFromBool(mol.atoms.items[mol.neighbor(atom, bi)].atomic_num == 1);
        }
        // Truncated towards zero like the C++ cast, so 13C gives 0 and 14C
        // gives 1.
        const delta_mass: i32 = @intFromFloat(descriptors.atomMass(a) - element.atomicWeight(a.atomic_num));
        const components: [6]u32 = .{
            a.atomic_num,
            mol.degree(atom) + a.totalHs(),
            a.totalHs() + h_neighbors,
            @bitCast(@as(i32, a.formal_charge)),
            @bitCast(delta_mass),
            1,
        };
        // Ring atoms hash one more component; other atoms do not hash a 0
        // in its place.
        const len: usize = if (ring) 6 else 5;
        inv.* = hashRange(components[0..len]);
    }
    return out;
}

// ---------------------------------------------------------------------------
// Environments.

pub const MorganOptions = struct {
    /// Number of growth rounds: 2 corresponds to ECFP4, 3 to ECFP6.
    radius: u32 = 2,
};

/// One feature of a Morgan fingerprint: the hash of the environment of
/// `atom` up to `radius` bonds away.
pub const Environment = struct {
    code: u32,
    atom: AtomIdx,
    radius: u32,
};

const NeighborKey = struct {
    bond: u32,
    invariant: u32,

    fn lessThan(_: void, a: NeighborKey, b: NeighborKey) bool {
        // RDKit sorts pairs of (int32 bond type, uint32 invariant); bond
        // types are small positive numbers, so unsigned order is the same.
        if (a.bond != b.bond) return a.bond < b.bond;
        return a.invariant < b.invariant;
    }

    fn hash(self: NeighborKey) u32 {
        return hashCombine(hashCombine(0, self.bond), self.invariant);
    }
};

/// The set of bonds covered by each atom's environment, one fixed-width
/// bit set per atom.
const BondSets = struct {
    words_per_set: usize,
    words: []u64,

    fn init(allocator: Allocator, n_sets: usize, n_bonds: usize) Allocator.Error!BondSets {
        const words_per_set = (n_bonds + 63) / 64;
        const words = try allocator.alloc(u64, n_sets * words_per_set);
        @memset(words, 0);
        return .{ .words_per_set = words_per_set, .words = words };
    }

    fn deinit(self: *BondSets, allocator: Allocator) void {
        allocator.free(self.words);
    }

    fn get(self: BondSets, i: usize) []u64 {
        return self.words[i * self.words_per_set ..][0..self.words_per_set];
    }
};

const Candidate = struct {
    atom: AtomIdx,
    code: u32,

    /// Among atoms covering the same bonds, the smallest code comes first.
    /// How different bond sets compare does not matter, as long as equal
    /// ones end up next to each other.
    fn lessThan(sets: *const BondSets, a: Candidate, b: Candidate) bool {
        switch (std.mem.order(u64, sets.get(a.atom), sets.get(b.atom))) {
            .lt => return true,
            .gt => return false,
            .eq => {},
        }
        if (a.code != b.code) return a.code < b.code;
        return a.atom < b.atom;
    }
};

/// Enumerates the atom environments of a Morgan fingerprint: one per atom
/// at radius 0, then one per atom and round as long as the environment
/// covers a set of bonds not seen before. The caller owns the result.
pub fn morganEnvironments(allocator: Allocator, mol: *Mol, options: MorganOptions) Allocator.Error![]Environment {
    const n_atoms = mol.numAtoms();
    const n_bonds = mol.numBonds();

    const current = try connectivityInvariants(allocator, mol);
    defer allocator.free(current);
    const next = try allocator.alloc(u32, n_atoms);
    defer allocator.free(next);
    @memset(next, 0);

    var result: std.ArrayList(Environment) = .empty;
    errdefer result.deinit(allocator);
    try result.ensureTotalCapacity(allocator, n_atoms);
    for (current, 0..) |code, i| {
        result.appendAssumeCapacity(.{ .code = code, .atom = @intCast(i), .radius = 0 });
    }
    if (options.radius == 0 or n_bonds == 0) return result.toOwnedSlice(allocator);

    // Bonds within reach of each atom after the previous round and after
    // this one.
    var reach = try BondSets.init(allocator, n_atoms, n_bonds);
    defer reach.deinit(allocator);
    var grown = try BondSets.init(allocator, n_atoms, n_bonds);
    defer grown.deinit(allocator);

    // Bond sets that already produced a feature. An atom whose environment
    // repeats one of them is dead: it would only repeat it again.
    var seen: std.StringHashMapUnmanaged(void) = .empty;
    defer seen.deinit(allocator);
    const dead = try allocator.alloc(bool, n_atoms);
    defer allocator.free(dead);
    @memset(dead, false);

    var neighbors: std.ArrayList(NeighborKey) = .empty;
    defer neighbors.deinit(allocator);
    var candidates: std.ArrayList(Candidate) = .empty;
    defer candidates.deinit(allocator);
    try candidates.ensureTotalCapacity(allocator, n_atoms);
    // Keys of `seen`; preallocated because the map keeps pointers into it.
    var seen_sets: std.ArrayList(u64) = .empty;
    defer seen_sets.deinit(allocator);
    try seen_sets.ensureTotalCapacity(allocator, @as(usize, options.radius) * n_atoms * reach.words_per_set);

    for (0..options.radius) |layer| {
        candidates.clearRetainingCapacity();
        for (0..n_atoms) |i| {
            if (dead[i]) continue;
            const atom: AtomIdx = @intCast(i);
            if (mol.degree(atom) == 0) {
                dead[i] = true;
                continue;
            }
            neighbors.clearRetainingCapacity();
            const set = grown.get(i);
            for (mol.bondsOf(atom)) |bi| {
                const nbr = mol.neighbor(atom, bi);
                set[bi / 64] |= @as(u64, 1) << @intCast(bi % 64);
                for (set, reach.get(nbr)) |*w, r| w.* |= r;
                try neighbors.append(allocator, .{
                    .bond = bondInvariant(mol.bonds.items[bi].order),
                    .invariant = current[nbr],
                });
            }
            std.mem.sort(NeighborKey, neighbors.items, {}, NeighborKey.lessThan);

            var code = hashCombine(@intCast(layer), current[i]);
            for (neighbors.items) |key| code = hashCombine(code, key.hash());
            next[i] = code;
            candidates.appendAssumeCapacity(.{ .atom = atom, .code = code });
        }

        std.mem.sort(Candidate, candidates.items, &grown, Candidate.lessThan);
        for (candidates.items) |c| {
            const key = std.mem.sliceAsBytes(grown.get(c.atom));
            if (seen.contains(key)) {
                dead[c.atom] = true;
                continue;
            }
            try result.append(allocator, .{ .code = c.code, .atom = c.atom, .radius = @intCast(layer + 1) });
            const start = seen_sets.items.len;
            seen_sets.appendSliceAssumeCapacity(grown.get(c.atom));
            try seen.put(allocator, std.mem.sliceAsBytes(seen_sets.items[start..]), {});
        }

        // Atoms that were already dead keep a zero identifier from here on,
        // which their neighbours hash; RDKit does the same.
        @memcpy(current, next);
        @memset(next, 0);
        @memcpy(reach.words, grown.words);
    }
    return result.toOwnedSlice(allocator);
}

// ---------------------------------------------------------------------------
// Count fingerprints.

/// Sparse count fingerprint: feature codes in increasing order with the
/// number of times each occurs.
pub const CountFingerprint = struct {
    allocator: Allocator,
    items: []Item,

    pub const Item = struct {
        code: u32,
        count: u32,
    };

    pub fn deinit(self: *CountFingerprint) void {
        self.allocator.free(self.items);
        self.* = undefined;
    }

    /// Sum of all counts.
    pub fn total(self: CountFingerprint) u64 {
        var sum: u64 = 0;
        for (self.items) |item| sum += item.count;
        return sum;
    }

    /// Sum over all codes of the smaller of the two counts.
    pub fn common(a: CountFingerprint, b: CountFingerprint) u64 {
        var sum: u64 = 0;
        var i: usize = 0;
        var j: usize = 0;
        while (i < a.items.len and j < b.items.len) {
            const x = a.items[i];
            const y = b.items[j];
            if (x.code < y.code) {
                i += 1;
            } else if (x.code > y.code) {
                j += 1;
            } else {
                sum += @min(x.count, y.count);
                i += 1;
                j += 1;
            }
        }
        return sum;
    }

    pub fn tanimoto(a: CountFingerprint, b: CountFingerprint) f64 {
        return tanimotoFrom(a.total(), b.total(), a.common(b));
    }

    pub fn dice(a: CountFingerprint, b: CountFingerprint) f64 {
        return diceFrom(a.total(), b.total(), a.common(b));
    }
};

/// Morgan count fingerprint without folding (RDKit
/// `GetSparseCountFingerprint`).
pub fn morganCounts(allocator: Allocator, mol: *Mol, options: MorganOptions) Allocator.Error!CountFingerprint {
    const envs = try morganEnvironments(allocator, mol, options);
    defer allocator.free(envs);
    const codes = try allocator.alloc(u32, envs.len);
    defer allocator.free(codes);
    for (envs, codes) |env, *code| code.* = env.code;
    std.mem.sort(u32, codes, {}, std.sort.asc(u32));

    var items: std.ArrayList(CountFingerprint.Item) = .empty;
    errdefer items.deinit(allocator);
    for (codes) |code| {
        if (items.items.len > 0 and items.items[items.items.len - 1].code == code) {
            items.items[items.items.len - 1].count += 1;
        } else {
            try items.append(allocator, .{ .code = code, .count = 1 });
        }
    }
    return .{ .allocator = allocator, .items = try items.toOwnedSlice(allocator) };
}

// ---------------------------------------------------------------------------
// Bit fingerprints.

// Both measures are 0 for two empty fingerprints, as in RDKit.

fn tanimotoFrom(a: u64, b: u64, both: u64) f64 {
    const either = a + b - both;
    if (either == 0) return 0;
    return @as(f64, @floatFromInt(both)) / @as(f64, @floatFromInt(either));
}

fn diceFrom(a: u64, b: u64, both: u64) f64 {
    if (a + b == 0) return 0;
    return 2.0 * @as(f64, @floatFromInt(both)) / @as(f64, @floatFromInt(a + b));
}

/// Number of 64-bit words needed for `n_bits`.
pub fn wordCount(n_bits: usize) usize {
    return (n_bits + 63) / 64;
}

pub fn popCount(words: []const u64) u64 {
    var n: u64 = 0;
    for (words) |w| n += @popCount(w);
    return n;
}

/// Number of bits set in both vectors, which must have the same length.
pub fn commonBits(a: []const u64, b: []const u64) u64 {
    std.debug.assert(a.len == b.len);
    var n: u64 = 0;
    for (a, b) |x, y| n += @popCount(x & y);
    return n;
}

pub fn tanimoto(a: []const u64, b: []const u64) f64 {
    return tanimotoFrom(popCount(a), popCount(b), commonBits(a, b));
}

pub fn dice(a: []const u64, b: []const u64) f64 {
    return diceFrom(popCount(a), popCount(b), commonBits(a, b));
}

/// Bit vector of a size fixed at compile time. Plain data without pointers:
/// it can be copied, hashed, compared and stored as is.
///
/// Bit `i` is bit `i % 64` of word `i / 64`. Bits past `n_bits` in the last
/// word are always zero.
pub fn BitVector(comptime n_bits: usize) type {
    return struct {
        words: [word_count]u64 = @splat(0),

        const Self = @This();
        pub const bit_count = n_bits;
        pub const word_count = wordCount(n_bits);

        pub fn set(self: *Self, bit: usize) void {
            std.debug.assert(bit < n_bits);
            self.words[bit / 64] |= @as(u64, 1) << @intCast(bit % 64);
        }

        pub fn isSet(self: *const Self, bit: usize) bool {
            std.debug.assert(bit < n_bits);
            return (self.words[bit / 64] >> @intCast(bit % 64)) & 1 == 1;
        }

        pub fn popCount(self: *const Self) u64 {
            return fingerprint.popCount(&self.words);
        }

        pub fn tanimoto(self: *const Self, other: *const Self) f64 {
            return fingerprint.tanimoto(&self.words, &other.words);
        }

        pub fn dice(self: *const Self, other: *const Self) f64 {
            return fingerprint.dice(&self.words, &other.words);
        }
    };
}

const fingerprint = @This();

/// Folds a Morgan fingerprint into `n_bits` bits (RDKit `GetFingerprint`
/// with `fpSize = n_bits`): each feature sets bit `code % n_bits`.
/// `words` must hold `wordCount(n_bits)` words and is overwritten.
pub fn morganBits(allocator: Allocator, mol: *Mol, options: MorganOptions, n_bits: usize, words: []u64) Allocator.Error!void {
    std.debug.assert(n_bits > 0 and words.len == wordCount(n_bits));
    const envs = try morganEnvironments(allocator, mol, options);
    defer allocator.free(envs);
    @memset(words, 0);
    for (envs) |env| {
        const bit = env.code % n_bits;
        words[bit / 64] |= @as(u64, 1) << @intCast(bit % 64);
    }
}

/// Folded Morgan fingerprint of a size fixed at compile time.
pub fn morganBitVector(comptime n_bits: usize, allocator: Allocator, mol: *Mol, options: MorganOptions) Allocator.Error!BitVector(n_bits) {
    var out: BitVector(n_bits) = .{};
    try morganBits(allocator, mol, options, n_bits, &out.words);
    return out;
}

/// Writes a bit vector as lower-case hexadecimal, two digits per byte, with
/// bit 0 the lowest bit of the first byte. This is the byte order of the
/// FPS format (and of RDKit's `BitVectToFPSText`).
pub fn writeHex(writer: *std.Io.Writer, words: []const u64, n_bits: usize) std.Io.Writer.Error!void {
    std.debug.assert(words.len == wordCount(n_bits));
    const digits = "0123456789abcdef";
    for (0..(n_bits + 7) / 8) |i| {
        const byte: u8 = @truncate(words[i / 8] >> @intCast(8 * (i % 8)));
        try writer.writeByte(digits[byte >> 4]);
        try writer.writeByte(digits[byte & 0xf]);
    }
}

// ---------------------------------------------------------------------------

const testing = std.testing;
const parseSmiles = @import("root.zig").parseSmiles;

fn expectCounts(smiles: []const u8, radius: u32, expected: []const CountFingerprint.Item) !void {
    var m = try parseSmiles(testing.allocator, smiles, .{});
    defer m.deinit();
    var fp = try morganCounts(testing.allocator, &m, .{ .radius = radius });
    defer fp.deinit();
    testing.expectEqualSlices(CountFingerprint.Item, expected, fp.items) catch |err| {
        std.debug.print("smiles: {s}\n", .{smiles});
        return err;
    };
}

// Reference values computed with RDKit 2026.09.2:
// rdFingerprintGenerator.GetMorganGenerator(radius, fpSize).

test "count fingerprints agree with RDKit" {
    try expectCounts("CCO", 2, &.{
        .{ .code = 864662311, .count = 1 },  .{ .code = 1535166686, .count = 1 },
        .{ .code = 2245384272, .count = 1 }, .{ .code = 2246728737, .count = 1 },
        .{ .code = 3542456614, .count = 1 }, .{ .code = 4018048386, .count = 1 },
    });
    // All six atoms are equivalent, and at radius 2 every environment
    // already covers the whole ring, so only one of them is reported.
    try expectCounts("c1ccccc1", 2, &.{
        .{ .code = 98513984, .count = 6 },
        .{ .code = 2763854213, .count = 6 },
        .{ .code = 3218693969, .count = 6 },
    });
    try expectCounts("CC(=O)O", 0, &.{
        .{ .code = 864662311, .count = 1 },  .{ .code = 864942730, .count = 1 },
        .{ .code = 2246699815, .count = 1 }, .{ .code = 2246728737, .count = 1 },
    });
    try expectCounts("C[C@H](N)C(=O)O", 3, &.{
        .{ .code = 847957139, .count = 1 },  .{ .code = 864662311, .count = 1 },
        .{ .code = 864942730, .count = 1 },  .{ .code = 1510328189, .count = 1 },
        .{ .code = 1533864325, .count = 1 }, .{ .code = 2245273601, .count = 1 },
        .{ .code = 2246699815, .count = 1 }, .{ .code = 2246728737, .count = 1 },
        .{ .code = 2599973650, .count = 1 }, .{ .code = 2625182169, .count = 1 },
        .{ .code = 2655406212, .count = 1 }, .{ .code = 3537119515, .count = 1 },
        .{ .code = 3855312692, .count = 1 },
    });
    // Isotope and charge enter the atom invariants.
    try expectCounts("[13CH3][NH3+]", 2, &.{
        .{ .code = 847694221, .count = 1 },
        .{ .code = 2246728737, .count = 1 },
        .{ .code = 2567926842, .count = 1 },
    });
    // Atoms without bonds only have their radius-0 feature.
    try expectCounts("[Na+].[Cl-]", 2, &.{
        .{ .code = 3737048253, .count = 1 },
        .{ .code = 3855292234, .count = 1 },
    });
    // Hydrogens kept as atoms count as neighbours and as hydrogens.
    try expectCounts("[2H]O[2H]", 2, &.{
        .{ .code = 864666390, .count = 1 },  .{ .code = 3071830765, .count = 2 },
        .{ .code = 3852459292, .count = 1 }, .{ .code = 4277593707, .count = 2 },
    });
    try expectCounts("", 2, &.{});
}

test "environments record atom and radius" {
    var m = try parseSmiles(testing.allocator, "CCO", .{});
    defer m.deinit();
    const envs = try morganEnvironments(testing.allocator, &m, .{ .radius = 2 });
    defer testing.allocator.free(envs);
    // Three atoms at radius 0 and 1. At radius 2 the two ends cover both
    // bonds, which the middle atom already did at radius 1.
    try testing.expectEqual(@as(usize, 6), envs.len);
    var per_radius: [3]u32 = @splat(0);
    for (envs) |env| per_radius[env.radius] += 1;
    try testing.expectEqualSlices(u32, &.{ 3, 3, 0 }, &per_radius);
}

fn expectOnBits(comptime n_bits: usize, smiles: []const u8, expected: []const u16) !void {
    var m = try parseSmiles(testing.allocator, smiles, .{});
    defer m.deinit();
    const fp = try morganBitVector(n_bits, testing.allocator, &m, .{});
    var n: usize = 0;
    for (0..n_bits) |bit| {
        if (!fp.isSet(bit)) continue;
        try testing.expect(n < expected.len);
        try testing.expectEqual(@as(usize, expected[n]), bit);
        n += 1;
    }
    try testing.expectEqual(expected.len, n);
    try testing.expectEqual(@as(u64, expected.len), fp.popCount());
}

test "bit fingerprints agree with RDKit" {
    try expectOnBits(64, "CCO", &.{ 2, 16, 30, 33, 38, 39 });
    try expectOnBits(64, "c1ccccc1", &.{ 0, 5, 17 });
    try expectOnBits(2048, "CC(=O)Oc1ccccc1C(=O)O", &.{
        389,  456,  650,  695,  807,  909,  1017, 1035, 1047, 1057, 1088, 1199,
        1380, 1410, 1447, 1468, 1616, 1729, 1750, 1775, 1873, 1917, 1970, 1991,
    });
    // A size that is not a multiple of 64.
    try expectOnBits(1000, "CCO", &.{ 272, 311, 386, 614, 686, 737 });
}

test "fingerprint does not depend on atom order" {
    const spellings = [_][]const u8{ "CC(=O)Oc1ccccc1C(=O)O", "OC(=O)c1ccccc1OC(C)=O", "c1ccc(OC(=O)C)c(c1)C(O)=O" };
    var first = try parseSmiles(testing.allocator, spellings[0], .{});
    defer first.deinit();
    var reference = try morganCounts(testing.allocator, &first, .{ .radius = 3 });
    defer reference.deinit();
    for (spellings[1..]) |smi| {
        var m = try parseSmiles(testing.allocator, smi, .{});
        defer m.deinit();
        var fp = try morganCounts(testing.allocator, &m, .{ .radius = 3 });
        defer fp.deinit();
        try testing.expectEqualSlices(CountFingerprint.Item, reference.items, fp.items);
    }
}

test "similarity" {
    var aspirin = try parseSmiles(testing.allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer aspirin.deinit();
    var salicylic = try parseSmiles(testing.allocator, "OC(=O)c1ccccc1O", .{});
    defer salicylic.deinit();

    const a = try morganBitVector(2048, testing.allocator, &aspirin, .{});
    const b = try morganBitVector(2048, testing.allocator, &salicylic, .{});
    try testing.expectEqual(@as(u64, 24), a.popCount());
    try testing.expectEqual(@as(u64, 18), b.popCount());
    try testing.expectApproxEqAbs(0.4482758620689655, a.tanimoto(&b), 1e-12);
    try testing.expectApproxEqAbs(0.6190476190476191, a.dice(&b), 1e-12);
    try testing.expectEqual(@as(f64, 1.0), a.tanimoto(&a));

    var ca = try morganCounts(testing.allocator, &aspirin, .{});
    defer ca.deinit();
    var cb = try morganCounts(testing.allocator, &salicylic, .{});
    defer cb.deinit();
    try testing.expectApproxEqAbs(0.5121951219512195, ca.tanimoto(cb), 1e-12);
    try testing.expectApproxEqAbs(0.6774193548387096, ca.dice(cb), 1e-12);
    try testing.expectEqual(@as(f64, 1.0), cb.dice(cb));
}

test "similarity of empty fingerprints is zero" {
    const empty: BitVector(128) = .{};
    try testing.expectEqual(@as(f64, 0), empty.tanimoto(&empty));
    try testing.expectEqual(@as(f64, 0), empty.dice(&empty));
    const none: CountFingerprint = .{ .allocator = testing.allocator, .items = &.{} };
    try testing.expectEqual(@as(f64, 0), none.tanimoto(none));
    try testing.expectEqual(@as(f64, 0), none.dice(none));
}

test "bit vector" {
    var v: BitVector(100) = .{};
    try testing.expectEqual(@as(usize, 2), @TypeOf(v).word_count);
    v.set(0);
    v.set(63);
    v.set(64);
    v.set(99);
    try testing.expect(v.isSet(63) and v.isSet(64) and !v.isSet(1));
    try testing.expectEqual(@as(u64, 4), v.popCount());
}

test "hex output starts with bit 0" {
    var m = try parseSmiles(testing.allocator, "CCO", .{});
    defer m.deinit();
    const fp = try morganBitVector(64, testing.allocator, &m, .{});
    var buffer: [16]u8 = undefined;
    var writer: std.Io.Writer = .fixed(&buffer);
    try writeHex(&writer, &fp.words, 64);
    // RDKit: DataStructs.BitVectToFPSText.
    try testing.expectEqualStrings("04000140c2000000", writer.buffered());

    var odd: BitVector(12) = .{};
    odd.set(0);
    odd.set(11);
    writer = .fixed(&buffer);
    try writeHex(&writer, &odd.words, 12);
    try testing.expectEqualStrings("0108", writer.buffered());
}
