//! Periodic table lookups.
//!
//! The numeric data lives in `element_data.zig`, generated from RDKit's
//! `atomic_data.cpp` so that valence handling can be compared one to one.

const std = @import("std");
const data = @import("element_data.zig");

pub const Element = data.Element;
pub const max_atomic_num: u8 = data.count - 1;

pub fn get(atomic_num: u8) *const Element {
    std.debug.assert(atomic_num <= max_atomic_num);
    return &data.table[atomic_num];
}

pub fn symbol(atomic_num: u8) []const u8 {
    return get(atomic_num).symbol;
}

/// Allowed valences in increasing order. A trailing -1 means higher valences
/// are tolerated; a lone -1 means the element has no valence model at all.
pub fn valences(atomic_num: u8) []const i8 {
    return get(atomic_num).valences;
}

pub fn defaultValence(atomic_num: u8) i8 {
    return get(atomic_num).valences[0];
}

pub fn outerElectrons(atomic_num: u8) u8 {
    return get(atomic_num).n_outer;
}

/// Looks up an element by its case-sensitive symbol ("Cl", not "CL").
pub fn fromSymbol(sym: []const u8) ?u8 {
    if (sym.len == 0 or sym.len > 2) return null;
    // Linear scan: the table is tiny and this is only used by parsers on
    // bracket atoms, where the cost is negligible next to allocation.
    for (data.table, 0..) |e, i| {
        if (std.mem.eql(u8, e.symbol, sym)) return @intCast(i);
    }
    return null;
}

/// Elements to the left of carbon, which lose rather than gain valence when
/// they carry a positive charge. Mirrors RDKit's `isEarlyAtom`.
pub fn isEarly(atomic_num: u8) bool {
    return switch (atomic_num) {
        3...5, 11...13, 19...22, 30...32, 37...41, 48...51, 55...61, 72...73, 80...83, 87...93, 104...118 => true,
        else => false,
    };
}

/// Metals in the sense used for SMILES output (Marvin's "M" query): every
/// element except hydrogen, the nonmetals, the metalloids B, Si, As, Se, Te
/// and At, the noble gases and the dummy atom.
pub fn isMetal(atomic_num: u8) bool {
    return switch (atomic_num) {
        0...2, 5...10, 14...18, 33...36, 52...54, 85, 86 => false,
        else => true,
    };
}

test "symbol round trip" {
    try std.testing.expectEqual(@as(?u8, 6), fromSymbol("C"));
    try std.testing.expectEqual(@as(?u8, 17), fromSymbol("Cl"));
    try std.testing.expectEqual(@as(?u8, 0), fromSymbol("*"));
    try std.testing.expectEqual(@as(?u8, null), fromSymbol("Xx"));
    try std.testing.expectEqualStrings("Og", symbol(118));
}

test "valence lists" {
    try std.testing.expectEqualSlices(i8, &.{ 2, 4, 6 }, valences(16));
    try std.testing.expectEqual(@as(i8, 3), defaultValence(7));
    try std.testing.expectEqual(@as(i8, -1), defaultValence(26));
}
