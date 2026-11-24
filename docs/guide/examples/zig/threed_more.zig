//! Conformer ensembles, scans, rotor search and constrained embedding.

const std = @import("std");
const zchem = @import("zchem");

test "cluster conformers and weigh them" {
    const allocator = std.testing.allocator;

    var mol = try zchem.parseSmiles(allocator, "CCCC(=O)OCC", .{});
    defer mol.deinit();
    var set = try zchem.embed.embedMultiple(allocator, &mol, .{ .seed = 7 }, .{ .num_conformers = 8 });
    defer set.deinit();

    // region: cluster
    // Heavy-atom RMSD between every pair of conformers, symmetry-aware: a
    // condensed matrix (n * (n - 1) / 2 values).
    const matrix = try zchem.conformers.setRmsdMatrix(allocator, null, &set, .{});
    defer allocator.free(matrix);

    // The energy of each conformer in kcal/mol, then Butina clusters within
    // 0.5 angstrom; the representative of a cluster is its lowest energy.
    const values = try zchem.conformers.energies(allocator, &set);
    defer allocator.free(values);
    var clusters = try zchem.conformers.cluster(allocator, set.conformers.len, matrix, 0.5, values);
    defer clusters.deinit();

    // Populations at room temperature; the weights sum to 1.
    const weights = try zchem.conformers.boltzmannWeights(allocator, values, 298.15);
    defer allocator.free(weights);
    // endregion

    try std.testing.expect(clusters.len() >= 1);
    try std.testing.expectEqual(clusters.len(), clusters.representatives.len);
    var total: f64 = 0;
    for (weights) |w| total += w;
    try std.testing.expectApproxEqAbs(@as(f64, 1), total, 1e-9);
}

test "scan a torsion and search rotors" {
    const allocator = std.testing.allocator;

    var mol = try zchem.parseSmiles(allocator, "CCCC(=O)OCC", .{});
    defer mol.deinit();
    var conformer = try zchem.embed.embed(allocator, &mol, .{ .seed = 7 });
    defer conformer.deinit();

    // region: scan
    // Turn the dihedral of atoms 0-1-2-3 in 60 degree steps, holding it with a
    // constraint and relaxing the rest (MMFF94 unless .force_field says
    // otherwise). Atoms are numbered as in the molecule with hydrogens.
    var scan = try zchem.conformers.torsionScan(allocator, &conformer, .{ 0, 1, 2, 3 }, .{ .step = 60 });
    defer scan.deinit();
    // scan.angles, scan.achieved, scan.energies (no constraint term),
    // scan.converged, and scan.geometry(point) for the coordinates.
    // endregion

    try std.testing.expectEqual(@as(usize, 7), scan.angles.len);
    try std.testing.expect(scan.converged[0]);
}

test "rotor search" {
    const allocator = std.testing.allocator;

    var mol = try zchem.parseSmiles(allocator, "CCCCO", .{});
    defer mol.deinit();

    // region: rotors
    // Every combination of -60, 60 and 180 degrees on each rotatable bond
    // (at most max_rotors of them), minimized; the distinct minima, lowest
    // energy first.
    var set = try zchem.conformers.rotorSearch(allocator, &mol, .{ .seed = 42 }, .{ .max_rotors = 3 });
    defer set.deinit();
    // endregion

    try std.testing.expect(set.conformers.len > 1);
}

test "embed with constraints" {
    const allocator = std.testing.allocator;

    var mol = try zchem.parseSmiles(allocator, "OCCCCO", .{});
    defer mol.deinit();

    // region: constrained
    // The two oxygens (atoms 0 and 5) 3 to 4 angstrom apart. With
    // constraints the atom numbers are those of the result: the input's atoms,
    // then the hydrogens.
    var conformer = try zchem.embed.embed(allocator, &mol, .{
        .seed = 5,
        .distance_constraints = &.{.{ .i = 0, .j = 5, .min = 3.0, .max = 4.0 }},
    });
    defer conformer.deinit();

    // The bounds the embedder works from, to read or to change and pass back
    // as .bounds (RDKit's GetMoleculeBoundsMatrix).
    var bounds = try zchem.embed.boundsMatrix(allocator, &mol, .{});
    defer bounds.deinit();
    // endregion

    const a = conformer.coords.?[0];
    const b = conformer.coords.?[5];
    const d = std.math.sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
    try std.testing.expect(d < 4.3);
}
