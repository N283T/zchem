//! Formulas, isotope patterns, adducts and formula search.

const std = @import("std");
const zchem = @import("zchem");

test "formula masses and RDBE" {
    const allocator = std.testing.allocator;

    // region: formula
    var f = try zchem.formula.Formula.parse(allocator, "C6H12O6");
    defer f.deinit();

    const mono = f.monoisotopicMass(); // 180.0634
    const nominal = f.nominalMass(); // 180
    const rdbe = f.rdbe(); // null for an element without a valence rule
    const hill = try f.toString(allocator); // "C6H12O6"
    defer allocator.free(hill);

    // The formula of a molecule, hydrogens included.
    var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
    defer mol.deinit();
    var aspirin = try zchem.formula.Formula.fromMol(allocator, &mol);
    defer aspirin.deinit();
    // endregion

    try std.testing.expectApproxEqAbs(@as(f64, 180.0634), mono, 0.0001);
    try std.testing.expectEqual(@as(u64, 180), nominal);
    try std.testing.expectEqual(@as(f64, 1.0), rdbe.?);
    try std.testing.expectEqualStrings("C6H12O6", hill);
    try std.testing.expectEqual(@as(u32, 9), aspirin.elementCount(6));
}

test "an isotope pattern" {
    const allocator = std.testing.allocator;

    // region: isotopes
    var f = try zchem.formula.Formula.parse(allocator, "C6H12O6");
    defer f.deinit();

    // Peaks closer than half the FWHM (m/z over the resolution) merge.
    var pattern = try zchem.isotope_pattern.calculate(allocator, &f, .{
        .resolution = 10000,
        .min_abundance = 0.001,
    });
    defer pattern.deinit();
    // pattern.peaks is sorted by m/z; intensities are relative to the
    // base peak.
    const first = pattern.peaks[0];
    // endregion

    try std.testing.expectEqual(@as(usize, 3), pattern.peaks.len);
    try std.testing.expectApproxEqAbs(@as(f64, 180.0634), first.mz, 0.0001);
    try std.testing.expectEqual(@as(f64, 1), first.intensity);
}

test "adducts" {
    const allocator = std.testing.allocator;

    // region: adduct
    var f = try zchem.formula.Formula.parse(allocator, "C6H12O6");
    defer f.deinit();

    var proton = try zchem.adduct.Adduct.parse(allocator, "[M+H]+");
    defer proton.deinit();
    const mz = try proton.mz(&f); // 181.0707

    // The inverse: the neutral mass behind an observed m/z.
    const neutral = proton.neutralMass(181.0707);

    // The names of the default tables, for either mode.
    const names = zchem.adduct.defaultAdducts(.positive);
    // endregion

    try std.testing.expectApproxEqAbs(@as(f64, 181.0707), mz, 0.0001);
    try std.testing.expectApproxEqAbs(@as(f64, 180.0634), neutral, 0.0001);
    try std.testing.expect(names.len > 5);
}

test "formulas for an accurate mass" {
    const allocator = std.testing.allocator;

    // region: search
    // Within 2 ppm of 180.0634, CHNOPS, the seven golden rules.
    var result = try zchem.formula_search.search(allocator, 180.0634, 2, .{
        .rules = zchem.formula_search.Rules.all,
        .max_results = 10,
    });
    defer result.deinit();

    const best = result.candidates[0]; // best first (smallest error)
    const best_text = try best.formula.toString(allocator);
    defer allocator.free(best_text);
    // endregion

    try std.testing.expectEqualStrings("C6H12O6", best_text);
    try std.testing.expect(@abs(best.ppm) < 2);
    try std.testing.expect(!result.truncated);
}
