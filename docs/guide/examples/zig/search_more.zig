//! Query Mol blocks, aromaticity models and graph utilities.

const std = @import("std");
const zchem = @import("zchem");

test "a query Mol block as the pattern" {
    const allocator = std.testing.allocator;

    // region: query_mol
    // A V2000 block with MDL query features: an atom list (N or O) and an
    // "any atom". Read from a file in practice.
    const block =
        \\carbonyl_with_N_or_O
        \\  zchem
        \\
        \\  3  2  0  0  0  0  0  0  0  0999 V2000
        \\    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        \\    1.0000    0.0000    0.0000 L   0  0  0  0  0  0  0  0  0  0  0  0
        \\    0.0000    1.0000    0.0000 A   0  0  0  0  0  0  0  0  0  0  0  0
        \\  1  2  1  0
        \\  1  3  2  0
        \\M  ALS   2  2 F N   O
        \\M  END
        \\
    ;
    var qm = try zchem.molfile_query.parseQueryMol(allocator, block, .{});
    defer qm.deinit();

    // The query is an ordinary Query: write it as SMARTS, or search with it.
    const smarts = try zchem.writeSmarts(allocator, &qm.query);
    defer allocator.free(smarts); // "[#6](-[#7,#8])=[!#1]"

    var mol = try zchem.parseSmiles(allocator, "CC(=O)Nc1ccc(O)cc1", .{});
    defer mol.deinit();
    const found = try zchem.hasSubstructMatch(allocator, &mol, &qm.query, .{});
    // endregion

    try std.testing.expect(found);
    try std.testing.expectEqualStrings("[#6](-[#7,#8])=[!#1]", smarts);
}

test "aromaticity models" {
    const allocator = std.testing.allocator;

    // region: aromaticity
    // Azulene, written with alternating bonds and read without perception.
    var mol = try zchem.parseSmiles(allocator, "C1=CC=C2C=CC=C2C=C1", .{});
    defer mol.deinit();

    // Re-perceive with one of RDKit's models: .rdkit (the default of
    // parseSmiles), .simple, .mdl or .mmff94.
    try zchem.aromaticity_models.apply(allocator, &mol, .mdl);
    const text = try zchem.writeSmiles(allocator, &mol, .{});
    defer allocator.free(text);
    // endregion

    try std.testing.expect(text.len > 0);
}

test "graph utilities" {
    const allocator = std.testing.allocator;

    var mol = try zchem.parseSmiles(allocator, "c1ccccc1O", .{});
    defer mol.deinit();

    // region: graph
    // Topological distances, row by row (n * n values).
    const d = try zchem.graph.distanceMatrix(allocator, &mol, .{});
    defer allocator.free(d);
    const n = mol.numAtoms();
    const across = d[0 * n + 3]; // atoms 0 and 3 are three bonds apart

    // Paths of two bonds, as lists of bond indices.
    var paths = try zchem.graph.findAllPaths(allocator, &mol, 2, .{});
    defer paths.deinit();

    // The symmetry of the graph: every automorphism, and the orbit of each atom.
    var auts = try zchem.graph.automorphisms(allocator, &mol, 5000);
    defer auts.deinit();
    const orbits = try zchem.graph.orbits(allocator, &auts);
    defer allocator.free(orbits);
    // endregion

    try std.testing.expectEqual(@as(f64, 3), across);
    try std.testing.expect(paths.len() > 0);
    try std.testing.expectEqual(@as(usize, 2), auts.len());
    // The two ortho carbons (atoms 0 and 4) share an orbit.
    try std.testing.expectEqual(orbits[0], orbits[4]);
}
