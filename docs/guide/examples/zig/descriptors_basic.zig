//! Basic descriptors, Crippen, TPSA, QED, SA score and the drug-likeness rules.

const std = @import("std");
const zchem = @import("zchem");

test "single descriptors" {
    const allocator = std.testing.allocator;

    // region: single
    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();

    const weight = zchem.descriptors.molWeight(&mol);
    const donors = zchem.descriptors.hBondDonorCount(&mol);
    const tpsa = try zchem.descriptors.tpsa(&mol, .{});
    const rings = try zchem.descriptors.ringCount(&mol);
    const formula = try zchem.descriptors.formula(allocator, &mol);
    defer allocator.free(formula);
    // endregion

    try std.testing.expectApproxEqAbs(@as(f64, 180.159), weight, 0.001);
    try std.testing.expectEqual(@as(u32, 1), donors);
    try std.testing.expectApproxEqAbs(@as(f64, 63.6), tpsa, 0.01);
    try std.testing.expectEqual(@as(u32, 1), rings);
    try std.testing.expectEqualStrings("C9H8O4", formula);
}

test "all basic descriptors at once" {
    const allocator = std.testing.allocator;

    // region: calc_all
    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();

    var d = try zchem.descriptors.calcAll(allocator, &mol);
    defer d.deinit();
    // d.formula, d.mol_weight, d.rotatable_bonds, d.tpsa, d.ring_kinds, ...
    // endregion

    try std.testing.expectEqual(@as(u32, 13), d.heavy_atoms);
    try std.testing.expectEqual(@as(u32, 1), d.aromatic_rings);
}

test "models that are built once" {
    const allocator = std.testing.allocator;

    // region: models
    var crippen = try zchem.crippen.Model.init(allocator);
    defer crippen.deinit();
    var qed_model = try zchem.qed.Model.init(allocator);
    defer qed_model.deinit();
    var sa = try zchem.sascore.Model.init(allocator);
    defer sa.deinit();

    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();

    const logp = (try crippen.calc(allocator, &mol)).logp;
    const qed = try qed_model.calc(allocator, &mol, &crippen, zchem.qed.weights_mean);
    const sa_score = try sa.calc(allocator, &mol); // null when no score exists
    // endregion

    try std.testing.expectApproxEqAbs(@as(f64, 1.3101), logp, 0.001);
    try std.testing.expect(qed > 0.5 and qed < 0.6);
    try std.testing.expectApproxEqAbs(@as(f64, 1.58004), sa_score.?, 0.0001);
}

test "drug-likeness rules" {
    const allocator = std.testing.allocator;

    // region: rules
    var crippen = try zchem.crippen.Model.init(allocator);
    defer crippen.deinit();

    var mol = try zchem.parseSmiles(allocator, "Cn1cnc2c1c(=O)n(C)c(=O)n2C", .{});
    defer mol.deinit();

    const report = try zchem.rules.check(allocator, &crippen, &mol);
    const lipinski = report.get(.lipinski);
    const ghose = report.get(.ghose);
    // endregion

    try std.testing.expect(lipinski.passes);
    try std.testing.expect(!ghose.passes);
    try std.testing.expect(ghose.fails(.logp));
}
