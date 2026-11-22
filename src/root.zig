//! zchem: cheminformatics toolkit in Zig.

pub const element = @import("element.zig");
pub const mol = @import("mol.zig");
pub const smiles_parser = @import("smiles_parser.zig");
pub const valence = @import("valence.zig");
pub const rings = @import("rings.zig");
pub const kekulize = @import("kekulize.zig");
pub const aromaticity = @import("aromaticity.zig");

pub const Mol = mol.Mol;
pub const Atom = mol.Atom;
pub const Bond = mol.Bond;

test {
    @import("std").testing.refAllDecls(@This());
}
