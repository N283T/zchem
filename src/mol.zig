//! Molecular graph: atoms, bonds and adjacency.
//!
//! Atoms and bonds are addressed by dense `u32` indices. Each atom keeps the
//! list of its bonds in insertion order; that order is significant because
//! tetrahedral chirality tags are defined relative to it.

const std = @import("std");
const Allocator = std.mem.Allocator;
const element = @import("element.zig");
const rings = @import("rings.zig");

pub const AtomIdx = u32;
pub const BondIdx = u32;
/// Cartesian position (x, y, z) in angstroms.
pub const Coord = [3]f64;

/// Tetrahedral chirality relative to the atom's bond order.
///
/// Looking from the first neighbour towards the atom, the remaining
/// neighbours run counter-clockwise (`ccw`, SMILES `@`) or clockwise (`cw`,
/// SMILES `@@`). The neighbour order is the atom's bond list, followed by an
/// implicit hydrogen if the atom has one, followed by a lone pair if that
/// still leaves fewer than four positions.
pub const ChiralTag = enum(u2) {
    none,
    ccw,
    cw,

    pub fn flipped(self: ChiralTag) ChiralTag {
        return switch (self) {
            .none => .none,
            .ccw => .cw,
            .cw => .ccw,
        };
    }
};

pub const BondOrder = enum(u4) {
    zero,
    single,
    double,
    triple,
    quadruple,
    aromatic,
    /// Dative bond from `begin` (donor) to `end` (acceptor).
    dative,

    /// Contribution to the valence of an atom, in half-bond units, so that
    /// aromatic bonds (1.5) stay exact.
    pub fn valenceTwice(self: BondOrder) u8 {
        return switch (self) {
            .zero, .dative => 0,
            .single => 2,
            .double => 4,
            .triple => 6,
            .quadruple => 8,
            .aromatic => 3,
        };
    }
};

/// Direction of a single bond next to a stereo double bond, read from
/// `begin` to `end`: `up` is SMILES `/`, `down` is SMILES `\`.
pub const BondDir = enum(u2) { none, up, down };

/// Double-bond stereo, relative to `Bond.stereo_atoms`.
pub const BondStereo = enum(u2) { none, cis, trans };

pub const Atom = struct {
    atomic_num: u8 = 0,
    formal_charge: i8 = 0,
    /// Mass number, 0 when unspecified.
    isotope: u16 = 0,
    /// Hydrogens given explicitly in the input (bracket atom H count), not
    /// represented as graph atoms.
    explicit_hs: u8 = 0,
    /// When set, no hydrogens are added beyond `explicit_hs`.
    no_implicit: bool = false,
    is_aromatic: bool = false,
    chiral_tag: ChiralTag = .none,
    radical_electrons: u8 = 0,
    /// Atom-map number (`[C:1]`), 0 when absent.
    atom_map: u32 = 0,

    // Derived by `valence.update`.
    /// Sum of bond orders plus `explicit_hs`; -1 until computed.
    explicit_valence: i8 = -1,
    /// Hydrogens implied by the valence model; -1 until computed.
    implicit_hs: i8 = -1,

    pub fn totalHs(self: Atom) u8 {
        const implicit: u8 = if (self.implicit_hs > 0) @intCast(self.implicit_hs) else 0;
        return self.explicit_hs + implicit;
    }

    pub fn symbol(self: Atom) []const u8 {
        return element.symbol(self.atomic_num);
    }
};

pub const Bond = struct {
    begin: AtomIdx,
    end: AtomIdx,
    order: BondOrder = .single,
    is_aromatic: bool = false,
    dir: BondDir = .none,
    stereo: BondStereo = .none,
    /// Reference neighbours for `stereo`: one attached to `begin`, one to `end`.
    stereo_atoms: [2]AtomIdx = .{ 0, 0 },

    pub fn other(self: Bond, atom: AtomIdx) AtomIdx {
        std.debug.assert(atom == self.begin or atom == self.end);
        return if (atom == self.begin) self.end else self.begin;
    }

    /// Valence contribution for `atom`, in half-bond units.
    pub fn valenceTwiceFor(self: Bond, atom: AtomIdx) u8 {
        if (self.order == .dative) return if (atom == self.end) 2 else 0;
        return self.order.valenceTwice();
    }
};

pub const Mol = struct {
    allocator: Allocator,
    atoms: std.ArrayList(Atom) = .empty,
    bonds: std.ArrayList(Bond) = .empty,
    /// Per-atom bond indices in insertion order.
    adjacency: std.ArrayList(std.ArrayList(BondIdx)) = .empty,
    /// Ring perception cache; see `ringInfo`. Dropped when atoms or bonds are
    /// added. Code that turns a bond into a dative or zero-order bond (or
    /// back) must call `invalidateRings` itself, since such bonds do not
    /// close rings.
    ring_cache: ?rings.RingInfo = null,
    /// One position per atom, or null when the molecule has none. A single
    /// set of coordinates, not a conformer list. Adding an atom drops them,
    /// since a partial set would describe a different molecule.
    coords: ?[]Coord = null,
    /// Whether `coords` is a 3D geometry rather than a 2D depiction (z = 0).
    coords_3d: bool = false,

    pub fn init(allocator: Allocator) Mol {
        return .{ .allocator = allocator };
    }

    pub fn deinit(self: *Mol) void {
        self.invalidateRings();
        self.clearCoords();
        for (self.adjacency.items) |*list| list.deinit(self.allocator);
        self.adjacency.deinit(self.allocator);
        self.bonds.deinit(self.allocator);
        self.atoms.deinit(self.allocator);
        self.* = undefined;
    }

    pub fn clone(self: *const Mol, allocator: Allocator) Allocator.Error!Mol {
        var out = Mol.init(allocator);
        errdefer out.deinit();
        try out.atoms.appendSlice(allocator, self.atoms.items);
        try out.bonds.appendSlice(allocator, self.bonds.items);
        try out.adjacency.ensureTotalCapacity(allocator, self.adjacency.items.len);
        for (self.adjacency.items) |list| {
            var copy: std.ArrayList(BondIdx) = .empty;
            errdefer copy.deinit(allocator);
            try copy.appendSlice(allocator, list.items);
            out.adjacency.appendAssumeCapacity(copy);
        }
        if (self.coords) |c| {
            out.coords = try allocator.dupe(Coord, c);
            out.coords_3d = self.coords_3d;
        }
        return out;
    }

    /// Stores a copy of `coords`, one position per atom.
    pub fn setCoords(self: *Mol, coords: []const Coord, is_3d: bool) Allocator.Error!void {
        std.debug.assert(coords.len == self.atoms.items.len);
        const copy = try self.allocator.dupe(Coord, coords);
        self.clearCoords();
        self.coords = copy;
        self.coords_3d = is_3d;
    }

    pub fn clearCoords(self: *Mol) void {
        if (self.coords) |c| self.allocator.free(c);
        self.coords = null;
        self.coords_3d = false;
    }

    /// Ring information, computed on first use and cached until the graph
    /// changes.
    pub fn ringInfo(self: *Mol) Allocator.Error!*const rings.RingInfo {
        if (self.ring_cache == null) self.ring_cache = try rings.find(self.allocator, self);
        return &self.ring_cache.?;
    }

    pub fn invalidateRings(self: *Mol) void {
        if (self.ring_cache) |*info| info.deinit();
        self.ring_cache = null;
    }

    pub fn numAtoms(self: *const Mol) u32 {
        return @intCast(self.atoms.items.len);
    }

    pub fn numBonds(self: *const Mol) u32 {
        return @intCast(self.bonds.items.len);
    }

    pub fn addAtom(self: *Mol, atom: Atom) Allocator.Error!AtomIdx {
        try self.adjacency.ensureUnusedCapacity(self.allocator, 1);
        try self.atoms.append(self.allocator, atom);
        self.invalidateRings();
        self.clearCoords();
        self.adjacency.appendAssumeCapacity(.empty);
        return @intCast(self.atoms.items.len - 1);
    }

    pub fn addBond(self: *Mol, begin: AtomIdx, end: AtomIdx, order: BondOrder) Allocator.Error!BondIdx {
        std.debug.assert(begin != end);
        std.debug.assert(begin < self.numAtoms() and end < self.numAtoms());
        const idx: BondIdx = @intCast(self.bonds.items.len);
        try self.adjacency.items[begin].ensureUnusedCapacity(self.allocator, 1);
        try self.adjacency.items[end].ensureUnusedCapacity(self.allocator, 1);
        try self.bonds.append(self.allocator, .{
            .begin = begin,
            .end = end,
            .order = order,
            .is_aromatic = order == .aromatic,
        });
        self.adjacency.items[begin].appendAssumeCapacity(idx);
        self.adjacency.items[end].appendAssumeCapacity(idx);
        self.invalidateRings();
        return idx;
    }

    /// Bond indices of `atom`, in insertion order.
    pub fn bondsOf(self: *const Mol, atom: AtomIdx) []const BondIdx {
        return self.adjacency.items[atom].items;
    }

    pub fn degree(self: *const Mol, atom: AtomIdx) u32 {
        return @intCast(self.adjacency.items[atom].items.len);
    }

    pub fn bondBetween(self: *const Mol, a: AtomIdx, b: AtomIdx) ?BondIdx {
        for (self.bondsOf(a)) |bi| {
            if (self.bonds.items[bi].other(a) == b) return bi;
        }
        return null;
    }

    pub fn neighbor(self: *const Mol, atom: AtomIdx, bond: BondIdx) AtomIdx {
        return self.bonds.items[bond].other(atom);
    }

    /// True when the atom is flagged aromatic or has an aromatic bond.
    pub fn isAromaticAtom(self: *const Mol, atom: AtomIdx) bool {
        if (self.atoms.items[atom].is_aromatic) return true;
        for (self.bondsOf(atom)) |bi| {
            const b = self.bonds.items[bi];
            if (b.is_aromatic or b.order == .aromatic) return true;
        }
        return false;
    }
};

test "build ethanol" {
    var m = Mol.init(std.testing.allocator);
    defer m.deinit();
    const c1 = try m.addAtom(.{ .atomic_num = 6 });
    const c2 = try m.addAtom(.{ .atomic_num = 6 });
    const o = try m.addAtom(.{ .atomic_num = 8 });
    _ = try m.addBond(c1, c2, .single);
    const b = try m.addBond(c2, o, .single);
    try std.testing.expectEqual(@as(u32, 3), m.numAtoms());
    try std.testing.expectEqual(@as(u32, 2), m.degree(c2));
    try std.testing.expectEqual(@as(?BondIdx, b), m.bondBetween(o, c2));
    try std.testing.expectEqual(@as(?BondIdx, null), m.bondBetween(o, c1));

    var copy = try m.clone(std.testing.allocator);
    defer copy.deinit();
    try std.testing.expectEqual(@as(u32, 2), copy.numBonds());
}

test "coordinates are copied and dropped with the atoms they describe" {
    var m = Mol.init(std.testing.allocator);
    defer m.deinit();
    _ = try m.addAtom(.{ .atomic_num = 6 });
    _ = try m.addAtom(.{ .atomic_num = 8 });
    try m.setCoords(&.{ .{ 0, 0, 0 }, .{ 1.2, 0, 0.5 } }, true);

    var copy = try m.clone(std.testing.allocator);
    defer copy.deinit();
    try std.testing.expect(copy.coords_3d);
    try std.testing.expectEqual(@as(f64, 1.2), copy.coords.?[1][0]);
    try std.testing.expect(copy.coords.?.ptr != m.coords.?.ptr);

    _ = try m.addAtom(.{ .atomic_num = 7 });
    try std.testing.expectEqual(@as(?[]Coord, null), m.coords);
}
