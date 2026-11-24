//! RDKit's 217 descriptors, mordred's 2D descriptors and the 3D descriptors.

const std = @import("std");
const zchem = @import("zchem");

test "RDKit's descriptor list" {
    const allocator = std.testing.allocator;

    // region: rdkit
    var calculator = try zchem.rdkit_descriptors.Calculator.init(allocator);
    defer calculator.deinit();

    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();

    // One value per entry of `names`, in RDKit's order; NaN where RDKit has
    // none.
    const values = try calculator.calcAll(allocator, &mol);
    defer allocator.free(values);
    const mol_wt = values[zchem.rdkit_descriptors.indexOf("MolWt").?];
    // endregion

    try std.testing.expectEqual(@as(usize, 217), zchem.rdkit_descriptors.names.len);
    try std.testing.expectApproxEqAbs(@as(f64, 180.159), mol_wt, 0.001);
}

test "mordred's 2D descriptors" {
    const allocator = std.testing.allocator;

    // region: mordred
    var calculator = try zchem.mordred.Calculator.init(allocator);
    defer calculator.deinit();

    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();

    // A Value is a number or `.missing` with the reason mordred has none.
    const values = try calculator.calcAll(allocator, &mol);
    defer allocator.free(values);
    const n_atoms = values[zchem.mordred.indexOf("nAtom").?];
    // endregion

    try std.testing.expectEqual(@as(usize, 1613), zchem.mordred.names.len);
    try std.testing.expectEqual(@as(f64, 21), n_atoms.get().?);
}

test "3D shape descriptors of a conformer" {
    const allocator = std.testing.allocator;

    // region: three_d
    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();

    // A new molecule with explicit hydrogens and coordinates.
    var conformer = try zchem.embed.embed(allocator, &mol, .{ .seed = 42 });
    defer conformer.deinit();

    const d = try zchem.descriptors3d.compute(&conformer, .{});
    // d.pmi1, d.npr1, d.radius_of_gyration, d.pbf, ...
    // endregion

    try std.testing.expect(d.pmi1 > 0 and d.pmi1 <= d.pmi2 and d.pmi2 <= d.pmi3);
    try std.testing.expect(d.npr1 >= 0 and d.npr1 <= 1);
}
