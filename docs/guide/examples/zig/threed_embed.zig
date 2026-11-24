//! 3D: embedding, force fields and conformer sets.

const std = @import("std");
const zchem = @import("zchem");

test "embed one conformer and read its UFF energy" {
    const allocator = std.testing.allocator;

    // region: embed
    var mol = try zchem.parseSmiles(allocator, "C[C@H](N)C(=O)O", .{});
    defer mol.deinit();

    // A new molecule: hydrogens as atoms, 3D coordinates, the stereo of the
    // input. error.EmbedFailed when no conformer with that stereo is found.
    var info: zchem.embed.Diagnostic = .{};
    var conformer = try zchem.embed.embed(allocator, &mol, .{ .seed = 7, .diagnostic = &info });
    defer conformer.deinit();

    const energy = try zchem.forcefield.uff.energy(allocator, &conformer, .{});
    // endregion

    try std.testing.expectEqual(@as(u32, 13), conformer.numAtoms());
    try std.testing.expect(conformer.coords_3d);
    try std.testing.expect(energy < 50);
}

test "optimize with MMFF94 and read the energy terms" {
    const allocator = std.testing.allocator;

    var mol = try zchem.parseSmiles(allocator, "CCCC(=O)OCC", .{});
    defer mol.deinit();
    var conformer = try zchem.embed.embed(allocator, &mol, .{ .seed = 7 });
    defer conformer.deinit();

    // region: mmff
    const result = try zchem.forcefield.mmff.optimize(allocator, &conformer, .{ .max_iterations = 500 });
    const terms = try zchem.forcefield.mmff.energyTerms(allocator, &conformer, .{ .variant = .mmff94s });
    const charges = try zchem.forcefield.mmff.partialCharges(allocator, &conformer);
    defer allocator.free(charges);
    // endregion

    try std.testing.expect(result.converged);
    try std.testing.expect(std.math.isFinite(terms.total()));
    try std.testing.expectEqual(@as(usize, conformer.numAtoms()), charges.len);
}

test "a pruned conformer set" {
    const allocator = std.testing.allocator;

    // region: conformers
    var mol = try zchem.parseSmiles(allocator, "CCCC(=O)OCC", .{});
    defer mol.deinit();

    var set = try zchem.embed.embedMultiple(
        allocator,
        &mol,
        .{ .seed = 7 },
        .{ .num_conformers = 8, .prune_rms_thresh = 0.3 },
    );
    defer set.deinit();

    // Lowest energy first. set.mol has the hydrogens and no coordinates;
    // select copies one conformer into it.
    try set.select(0);
    const lowest = set.conformers[0].energy.?;
    // endregion

    try std.testing.expect(set.conformers.len >= 1);
    try std.testing.expect(set.mol.coords_3d);
    try std.testing.expect(lowest < 50);
}

test "ETKDG torsion preferences" {
    const allocator = std.testing.allocator;

    // region: etkdg
    var mol = try zchem.parseSmiles(allocator, "CCCC(=O)OCC", .{});
    defer mol.deinit();

    var conformer = try zchem.embed.embed(allocator, &mol, .{
        .seed = 7,
        .torsions = .etkdg_v3, // default .zchem; also .sr_etkdg_v3
    });
    defer conformer.deinit();
    // endregion

    try std.testing.expect(conformer.coords_3d);
}
