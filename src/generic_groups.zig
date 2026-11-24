//! Generic groups: Markush-style labels on dummy atoms (`ARY`, `ALK`, ...)
//! that stand for "a group of this kind is attached here". A port of
//! RDKit's `GenericGroups` (`Code/GraphMol/GenericGroups/`).
//!
//! Only the labels are here so far: the Mol block readers keep them on
//! dummy atoms (`molfile_query.QueryMol.labels`). The matchers of
//! `adjustQueryPropertiesWithGenericGroups` and `genericAtomMatcher` are
//! not implemented.

const std = @import("std");

/// The labels RDKit knows (`GenericGroups::genericMatchers`), long and short
/// forms.
pub const names = [_][]const u8{
    "Group",              "G",   "GroupH",           "GH",  "Group*",            "G*",
    "GroupH*",            "GH*", "Alkyl",            "ALK", "AlkylH",            "ALH",
    "Alkenyl",            "AEL", "AlkenylH",         "AEH", "Alkynyl",           "AYL",
    "AlkynylH",           "AYH", "Carbocyclic",      "CBC", "CarbocyclicH",      "CBH",
    "Carbocycloalkyl",    "CAL", "CarbocycloalkylH", "CAH", "Carbocycloalkenyl", "CEL",
    "CarbocycloalkenylH", "CEH", "Carboaryl",        "ARY", "CarboarylH",        "ARH",
    "Cyclic",             "CYC", "CyclicH",          "CYH", "Acyclic",           "ACY",
    "AcyclicH",           "ACH", "Carboacyclic",     "ABC", "CarboacyclicH",     "ABH",
    "Heteroacyclic",      "AHC", "HeteroacyclicH",   "AHH", "Alkoxy",            "AOX",
    "AlkoxyH",            "AOH", "Heterocyclic",     "CHC", "HeterocyclicH",     "CHH",
    "Heteroaryl",         "HAR", "HeteroarylH",      "HAH", "NoCarbonRing",      "CXX",
    "NoCarbonRingH",      "CXH",
};

pub fn isLabel(text: []const u8) bool {
    for (names) |l| {
        if (std.mem.eql(u8, l, text)) return true;
    }
    return false;
}
