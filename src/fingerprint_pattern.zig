//! Pattern fingerprint for substructure screening (RDKit
//! `Chem.PatternFingerprint`, `PatternFingerprints.cpp`).
//!
//! A handful of generic SMARTS patterns (chains, branches, small rings) is
//! matched against the molecule. Every mapping of a pattern sets one bit
//! that hashes the elements and bond types it landed on, and one bit that
//! only counts mappings. If A is a substructure of B, every bit of A's
//! fingerprint is set in B's, so a failed bit test rules a candidate out
//! without a substructure search.
//!
//! The bits are identical to RDKit's for molecules both toolkits perceive
//! the same way. Query features (RDKit hashes molecules carrying query
//! atoms differently) and the tautomer variant are not supported.

const std = @import("std");
const Allocator = std.mem.Allocator;
const mol_mod = @import("mol.zig");
const query_mod = @import("query.zig");
const smarts = @import("smarts.zig");
const substructure = @import("substructure.zig");
const fingerprint = @import("fingerprint.zig");

const Mol = mol_mod.Mol;
const Query = query_mod.Query;

/// RDKit's `pqs`, in order: the position of a pattern is hashed.
pub const patterns = [_][]const u8{
    "[*]~[*]",
    "[*]~[*]~[*]",
    "[R]~1~[R]~[R]~1",
    "[*]~[*](~[*])~[*]",
    "[R]~1[R]~[R]~[R]~1",
    "[*]~[*]~[*](~[*])~[*]",
    "[R]~1~[R]~[R]~[R]~[R]~1",
    "[R]~1~[R]~[R]~[R]~[R]~[R]~1",
    "[R](@[R])(@[R])~[R]~[R](@[R])(@[R])",
    "[R](@[R])(@[R])~[R]@[R]~[R](@[R])(@[R])",
    "[*]~[R](@[R])@[R](@[R])~[*]",
    "[*]~[R](@[R])@[R]@[R](@[R])~[*]",
    "[*]",
};

/// RDKit's default size.
pub const default_size = 2048;

/// The compiled patterns. Immutable once built; one generator serves any
/// number of molecules.
pub const Generator = struct {
    queries: [patterns.len]Query,

    pub fn init(allocator: Allocator) Allocator.Error!Generator {
        var self: Generator = undefined;
        var done: usize = 0;
        errdefer for (self.queries[0..done]) |*q| q.deinit();
        for (patterns, &self.queries) |text, *q| {
            q.* = smarts.parse(allocator, text, null) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                error.InvalidSmarts => unreachable,
            };
            done += 1;
        }
        return self;
    }

    pub fn deinit(self: *Generator) void {
        for (&self.queries) |*q| q.deinit();
        self.* = undefined;
    }

    /// Computes the fingerprint of the sanitized molecule into `words`,
    /// which must hold `fingerprint.wordCount(n_bits)` words and is
    /// overwritten.
    pub fn bits(self: *const Generator, allocator: Allocator, mol: *Mol, n_bits: usize, words: []u64) Allocator.Error!void {
        return self.bitsInterruptible(allocator, mol, n_bits, words, null);
    }

    /// `bits` with a way out: an atom with very many neighbours has more
    /// mappings of the branched patterns than anyone wants to wait for.
    /// When `interrupt.interrupted` is set afterwards, `words` is garbage.
    pub fn bitsInterruptible(
        self: *const Generator,
        allocator: Allocator,
        mol: *Mol,
        n_bits: usize,
        words: []u64,
        interrupt: ?*substructure.Interrupt,
    ) Allocator.Error!void {
        std.debug.assert(n_bits > 0 and words.len == fingerprint.wordCount(n_bits));
        @memset(words, 0);
        var target = try substructure.Target.init(allocator, mol);
        defer target.deinit();

        for (&self.queries, 1..) |*q, number| {
            // Every mapping counts, symmetric ones included.
            var matches = try target.allMatches(allocator, q, .{
                .uniquify = false,
                .max_matches = std.math.maxInt(usize),
                .interrupt = interrupt,
            });
            if (interrupt) |i| {
                if (i.interrupted) return;
            }
            defer matches.deinit();

            const pattern_id: u32 = @intCast(number);
            var count_id: u32 = pattern_id + q.numAtoms() + q.numBonds();
            for (0..matches.len()) |i| {
                const map = matches.get(i);
                // One bit per occurrence: the hash is chained, so the n-th
                // mapping of a pattern always sets the same bit.
                count_id = fingerprint.hashCombine(count_id, 0xBEEF);
                setBit(words, count_id % n_bits);

                var id = pattern_id;
                for (map) |atom| id = fingerprint.hashCombine(id, mol.atoms.items[atom].atomic_num);
                for (q.pattern.bonds) |qbond| {
                    const bond = mol.bonds.items[mol.bondBetween(map[qbond.begin], map[qbond.end]).?];
                    id = fingerprint.hashCombine(id, fingerprint.bondTypeCode(bond));
                }
                setBit(words, id % n_bits);
            }
        }
    }

    /// Fingerprint of a size fixed at compile time.
    pub fn bitVector(self: *const Generator, comptime n_bits: usize, allocator: Allocator, mol: *Mol) Allocator.Error!fingerprint.BitVector(n_bits) {
        var out: fingerprint.BitVector(n_bits) = .{};
        try self.bits(allocator, mol, n_bits, &out.words);
        return out;
    }
};

fn setBit(words: []u64, bit: usize) void {
    words[bit / 64] |= @as(u64, 1) << @intCast(bit % 64);
}

/// Whether every bit of `sub` is set in `super`: the screening test. False
/// means the molecule behind `sub` cannot be a substructure of the one
/// behind `super`.
pub fn isSubset(sub: []const u64, super: []const u64) bool {
    std.debug.assert(sub.len == super.len);
    for (sub, super) |a, b| {
        if (a & ~b != 0) return false;
    }
    return true;
}

// ---------------------------------------------------------------------------

const testing = std.testing;
const parseSmiles = @import("root.zig").parseSmiles;

fn expectPattern(generator: *const Generator, smiles: []const u8, expected: []const u16) !void {
    errdefer std.debug.print("smiles: {s}\n", .{smiles});
    var m = try parseSmiles(testing.allocator, smiles, .{});
    defer m.deinit();
    const fp = try generator.bitVector(256, testing.allocator, &m);
    var on: std.ArrayList(u16) = .empty;
    defer on.deinit(testing.allocator);
    for (0..256) |bit| {
        if (fp.isSet(bit)) try on.append(testing.allocator, @intCast(bit));
    }
    try testing.expectEqualSlices(u16, expected, on.items);
}

// Chem.PatternFingerprint(mol, fpSize=256) of RDKit 2026.09.2.
test "bits agree with RDKit" {
    var generator = try Generator.init(testing.allocator);
    defer generator.deinit();
    try expectPattern(&generator, "CCO", &.{ 9, 10, 15, 37, 54, 106, 110, 173, 178, 199, 212, 217, 247, 254 });
    try expectPattern(&generator, "c1ccccc1", &.{
        9,   11,  15,  21,  29,  37,  38,  71,  105, 107, 110, 130, 131, 133, 134,
        136, 137, 138, 140, 141, 151, 154, 155, 158, 169, 173, 178, 185, 190, 195,
        199, 204, 209, 212, 213, 217, 227, 228, 230, 235, 239, 251, 254,
    });
    try expectPattern(&generator, "C1CC1N", &.{
        9,   10,  14,  15,  20,  37,  84,  86,  92,  97,  99,  105, 110,
        134, 136, 137, 141, 155, 158, 161, 167, 169, 173, 177, 186, 190,
        195, 197, 199, 203, 209, 212, 213, 217, 219, 227, 235, 254,
    });
    // Atoms without bonds only match the single-atom pattern.
    try expectPattern(&generator, "[Na+].[Cl-]", &.{ 0, 10, 37, 212 });
    try expectPattern(&generator, "C", &.{ 15, 37 });
    // Hydrogens kept as atoms take part like any other atom.
    try expectPattern(&generator, "[2H]O[2H]", &.{ 9, 37, 110, 127, 173, 199, 204, 212, 217, 240, 242, 254 });
    try expectPattern(&generator, "", &.{});
}

test "a substructure's bits are a subset" {
    var generator = try Generator.init(testing.allocator);
    defer generator.deinit();
    var aspirin = try parseSmiles(testing.allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer aspirin.deinit();
    const whole = try generator.bitVector(2048, testing.allocator, &aspirin);
    const parts = [_][]const u8{ "c1ccccc1", "CC(=O)O", "OC(=O)c1ccccc1O", "CC(=O)Oc1ccccc1" };
    for (parts) |smi| {
        var m = try parseSmiles(testing.allocator, smi, .{});
        defer m.deinit();
        const part = try generator.bitVector(2048, testing.allocator, &m);
        try testing.expect(isSubset(&part.words, &whole.words));
        try testing.expect(!isSubset(&whole.words, &part.words));
    }
    var other = try parseSmiles(testing.allocator, "c1ccncc1", .{});
    defer other.deinit();
    const pyridine = try generator.bitVector(2048, testing.allocator, &other);
    try testing.expect(!isSubset(&pyridine.words, &whole.words));
}
