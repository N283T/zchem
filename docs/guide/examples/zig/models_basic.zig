//! Property models: NP-likeness, ESOL, complexity, efficiency, rules.

const std = @import("std");
const zchem = @import("zchem");

test "natural-product likeness" {
    const allocator = std.testing.allocator;

    // region: npscore
    // The model is a table of 266,104 environments built into the library;
    // build it once and score many molecules.
    var model = try zchem.npscore.Model.init(allocator);
    defer model.deinit();

    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();

    // null for a molecule without atoms. confidence is the fraction of the
    // molecule's environments the model knows.
    const result = (try model.scoreMolWithConfidence(allocator, &mol)).?;
    // endregion

    try std.testing.expectApproxEqAbs(@as(f64, 0.1218), result.score, 0.0001);
    try std.testing.expectApproxEqAbs(@as(f64, 0.96), result.confidence, 0.0001);
}

test "solubility, complexity and flatness" {
    const allocator = std.testing.allocator;

    // region: esol
    var crippen = try zchem.crippen.Model.init(allocator);
    defer crippen.deinit();

    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();

    const logs = try zchem.property_models.esolMol(allocator, &crippen, &mol);

    // The general solubility equation takes a logP and a melting point in
    // degrees Celsius.
    const gse = zchem.property_models.generalSolubility(1.31, 135);

    // Boettcher complexity; null where it is undefined (methane, metals).
    const complexity = try zchem.bottcher.complexity(allocator, &mol);

    const flat = try zchem.property_models.flatness(allocator, &mol);
    // endregion

    try std.testing.expectApproxEqAbs(@as(f64, -1.9919), logs, 0.0001);
    try std.testing.expectApproxEqAbs(@as(f64, -1.9101), gse, 0.0001);
    try std.testing.expectApproxEqAbs(@as(f64, 148.5293), complexity.?, 0.0001);
    try std.testing.expectEqual(@as(u32, 1), flat.aromatic_rings);
}

test "ligand efficiency and rules" {
    const allocator = std.testing.allocator;

    // region: efficiency
    // Metrics of one activity (pIC50, pKi or pKd) and a molecule's size.
    const le = zchem.property_models.ligandEfficiency(6.2, 13); // heavy atoms
    const lle = zchem.property_models.lipophilicEfficiency(6.2, 1.31); // logP
    const bei = zchem.property_models.bindingEfficiencyIndex(6.2, 180.159); // MW
    const sei = zchem.property_models.surfaceEfficiencyIndex(6.2, 63.6); // TPSA
    // endregion

    try std.testing.expectApproxEqAbs(@as(f64, 0.6547), le, 0.0001);
    try std.testing.expectApproxEqAbs(@as(f64, 4.89), lle, 0.0001);
    try std.testing.expectApproxEqAbs(@as(f64, 34.414), bei, 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 9.7484), sei, 0.0001);

    // region: rules
    var crippen = try zchem.crippen.Model.init(allocator);
    defer crippen.deinit();
    var mol = try zchem.parseSmiles(allocator, "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O", .{});
    defer mol.deinit();

    // Every rule at once: lipinski, veber, ghose, egan, muegge, lead_like and
    // rule_of_three.
    const report = try zchem.rules.check(allocator, &crippen, &mol);
    const lead_like = report.get(.lead_like);

    // The Pfizer 3/75 and GSK 4/400 rules take the same properties.
    const pfizer = zchem.rules.evaluateExtended(.pfizer_3_75, report.properties);
    // endregion

    try std.testing.expect(report.get(.lipinski).passes);
    try std.testing.expect(!lead_like.passes);
    try std.testing.expect(lead_like.fails(.mol_weight));
    try std.testing.expect(!pfizer.passes);
}
