//! 3D: RMSD, alignment, torsion fingerprints, shape, geometry edits.

const std = @import("std");
const zchem = @import("zchem");

fn embedSeed(allocator: std.mem.Allocator, smiles: []const u8, seed: u64) !zchem.Mol {
    var mol = try zchem.parseSmiles(allocator, smiles, .{});
    defer mol.deinit();
    return zchem.embed.embed(allocator, &mol, .{ .seed = seed });
}

test "best RMSD between two conformers" {
    const allocator = std.testing.allocator;
    var ref = try embedSeed(allocator, "CC(=O)Oc1ccccc1C(=O)O", 1);
    defer ref.deinit();
    var probe = try embedSeed(allocator, "CC(=O)Oc1ccccc1C(=O)O", 2);
    defer probe.deinit();

    // region: rms
    // Minimum over the symmetry-equivalent maps of probe onto ref, after
    // superposition; probe is left superimposed. RDKit: rdMolAlign.GetBestRMS.
    const rmsd = try zchem.alignment.bestRms(allocator, &probe, &ref, .{ .heavy_atoms_only = true });
    // endregion

    try std.testing.expect(rmsd >= 0 and rmsd < 3);
}

test "Open3DAlign with MMFF types" {
    const allocator = std.testing.allocator;
    var ref = try embedSeed(allocator, "CC(=O)Oc1ccccc1C(=O)O", 1);
    defer ref.deinit();
    var probe = try embedSeed(allocator, "CC(=O)Oc1ccccc1C(=O)O", 2);
    defer probe.deinit();

    // region: o3a
    var result = try zchem.o3a.computeMmff(allocator, &probe, &ref, .{});
    defer result.deinit();
    // Moves the probe onto the reference; returns the RMSD of the matched atoms.
    const rmsd = try result.apply(&probe, &ref);
    // endregion

    try std.testing.expect(result.score > 0);
    try std.testing.expect(rmsd < 3);
}

test "TFD, shape and USR of two conformers" {
    const allocator = std.testing.allocator;
    var a = try embedSeed(allocator, "CC(=O)Oc1ccccc1C(=O)O", 1);
    defer a.deinit();
    var b = try embedSeed(allocator, "CC(=O)Oc1ccccc1C(=O)O", 2);
    defer b.deinit();

    // region: compare
    // Torsion fingerprint deviation between two instances of one molecule.
    const tfd = try zchem.tfd.tfdBetweenMolecules(allocator, &a, &b, .{});

    // Shape Tanimoto distance of the molecules as placed (RDKit: ShapeTanimotoDist).
    const shape = try zchem.shape.tanimotoDist(allocator, &a, &b, .{});

    // USR descriptors (12 numbers) and their similarity.
    const ua = try zchem.usr.usr(allocator, &a);
    const ub = try zchem.usr.usr(allocator, &b);
    const similarity = try zchem.usr.score(&ua, &ub, null);
    // endregion

    try std.testing.expect(tfd >= 0 and tfd <= 1);
    try std.testing.expect(shape >= 0 and shape <= 1);
    try std.testing.expect(similarity > 0 and similarity <= 1);
}

test "3D descriptors, geometry setters and hydrogens" {
    const allocator = std.testing.allocator;
    var mol = try embedSeed(allocator, "CCCC(=O)OCC", 7);
    defer mol.deinit();

    // region: geometry
    const d = try zchem.descriptors3d.compute(&mol, .{});
    // d.pmi1, d.npr1, d.radius_of_gyration, d.pbf, ...

    // Atoms are numbered from 0; the far side of the bond moves.
    try zchem.mol_transforms.setDihedralDeg(allocator, &mol, 0, 1, 2, 3, 60);
    const angle = try zchem.mol_transforms.dihedralDeg(&mol, 0, 1, 2, 3);

    // Principal axes at the origin (RDKit: CanonicalizeConformer).
    try zchem.mol_transforms.canonicalizeConformer(&mol, .{});
    // endregion

    try std.testing.expect(d.pmi1 > 0);
    try std.testing.expectApproxEqAbs(@as(f64, 60), angle, 0.01);
}

test "hydrogens placed on existing coordinates" {
    const allocator = std.testing.allocator;
    var mol = try embedSeed(allocator, "CCO", 3);
    defer mol.deinit();

    // region: addhs
    // Drop the hydrogens (the coordinates of the others stay), then put them
    // back from the geometry of their neighbours.
    try zchem.hydrogens.removeHs(&mol);
    const heavy = mol.numAtoms();
    try zchem.hydrogens.addHsWithCoords(&mol);
    // endregion

    try std.testing.expectEqual(@as(u32, 3), heavy);
    try std.testing.expectEqual(@as(u32, 9), mol.numAtoms());
    try std.testing.expectEqual(@as(usize, 9), mol.coords.?.len);
}
