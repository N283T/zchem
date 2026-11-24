//! 3D descriptor vectors, surface areas and volumes.

const std = @import("std");
const zchem = @import("zchem");

test "descriptor vectors of a conformer" {
    const allocator = std.testing.allocator;

    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();
    var conformer = try zchem.embed.embed(allocator, &mol, .{ .seed = 42 });
    defer conformer.deinit();

    // region: vectors
    const v = zchem.descriptors3d_vectors;

    // Each descriptor has a fixed length; the arrays are filled in place.
    var rdf: [v.rdf_len]f64 = undefined; // 210 values
    try v.rdf(allocator, &conformer, &rdf);
    var autocorr: [v.autocorr3d_len]f64 = undefined; // 80 values
    try v.autocorr3d(allocator, &conformer, &autocorr);

    // The Coulomb matrix: n * n values, row by row.
    const coulomb = try v.coulombMatrix(allocator, &conformer);
    defer allocator.free(coulomb);

    // The 2D autocorrelation needs no coordinates (192 values).
    var autocorr2d: [zchem.autocorr2d.len]f64 = undefined;
    try zchem.autocorr2d.compute(allocator, &mol, &autocorr2d);
    // endregion

    try std.testing.expectEqual(@as(usize, conformer.numAtoms() * conformer.numAtoms()), coulomb.len);
    try std.testing.expect(std.math.isFinite(rdf[0]));
    try std.testing.expect(std.math.isFinite(autocorr[0]));
}

test "surface area and volume" {
    const allocator = std.testing.allocator;

    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();
    var conformer = try zchem.embed.embed(allocator, &mol, .{ .seed = 42 });
    defer conformer.deinit();

    // region: surface
    // Shrake-Rupley accessible area with the periodic-table radii.
    const radii = try zchem.sasa.vdwRadii(allocator, &conformer);
    defer allocator.free(radii);
    var area = try zchem.sasa.compute(allocator, &conformer, radii, .{});
    defer area.deinit();
    // area.total, area.polar, area.apolar, and area.atoms (one per atom).

    // Double cubic lattice: area, volume, van der Waals volume, ...
    const lattice = try zchem.dclv.compute(allocator, &conformer, null, .{});
    // lattice.surface_area, .volume, .vdw_volume, .compactness,
    // .packing_density, .polar_surface_area, .polar_volume
    // endregion

    try std.testing.expect(area.total > 200 and area.total < 450);
    try std.testing.expectApproxEqAbs(area.polar + area.apolar, area.total, 1e-6);
    try std.testing.expect(lattice.volume > lattice.vdw_volume);
}
