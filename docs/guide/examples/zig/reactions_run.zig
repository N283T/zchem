//! Running a reaction and enumerating a library.

const std = @import("std");
const zchem = @import("zchem");

const amide = "[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]";

test "run a reaction" {
    const allocator = std.testing.allocator;

    // region: run
    var rxn = try zchem.reaction.Reaction.parse(allocator, amide, null);
    defer rxn.deinit();

    var acid = try zchem.parseSmiles(allocator, "CC(=O)O", .{});
    defer acid.deinit();
    var amine = try zchem.parseSmiles(allocator, "NCc1ccccc1", .{});
    defer amine.deinit();

    // One molecule per reactant template, in the order of the templates.
    var sets = try rxn.runReactants(allocator, &.{ &acid, &amine }, .{});
    defer sets.deinit();

    // Products are not sanitized, as in RDKit.
    const product = &sets.get(0)[0];
    try zchem.reaction.sanitizeProduct(allocator, product);
    const smiles = try zchem.writeSmiles(allocator, product, .{});
    defer allocator.free(smiles);
    // endregion

    try std.testing.expectEqual(@as(usize, 1), sets.len());
    try std.testing.expectEqualStrings("CC(=O)NCc1ccccc1", smiles);
}

test "enumerate a library" {
    const allocator = std.testing.allocator;

    // region: library
    var rxn = try zchem.reaction.Reaction.parse(allocator, amide, null);
    defer rxn.deinit();

    var acid1 = try zchem.parseSmiles(allocator, "CC(=O)O", .{});
    defer acid1.deinit();
    var acid2 = try zchem.parseSmiles(allocator, "OC(=O)c1ccccc1", .{});
    defer acid2.deinit();
    var amine1 = try zchem.parseSmiles(allocator, "NCc1ccccc1", .{});
    defer amine1.deinit();
    var amine2 = try zchem.parseSmiles(allocator, "CCN", .{});
    defer amine2.deinit();

    // One list of building blocks per reactant template.
    var library = try zchem.reaction_enumerate.enumerateLibraryFromReaction(
        allocator,
        &rxn,
        &.{ &.{ &acid1, &acid2 }, &.{ &amine1, &amine2 } },
        .{},
    );
    defer library.deinit();
    // library.len() product sets; library.reactantsOf(i) are the indices of
    // the building blocks, library.get(i) the (unsanitized) products.
    // endregion

    try std.testing.expectEqual(@as(usize, 4), library.len());
    try std.testing.expectEqualSlices(u32, &.{ 1, 0 }, library.reactantsOf(2));
}

test "read a reaction as ChemicalReaction" {
    const allocator = std.testing.allocator;

    // region: io
    var rxn = try zchem.reaction_io.parseSmarts(allocator, amide, null);
    defer rxn.deinit();

    const text = try zchem.reaction_io.writeSmiles(allocator, &rxn, .{});
    defer allocator.free(text);
    // endregion

    try std.testing.expectEqualStrings("[N:3].[O:2]=[C:1]O>>[N:3][C:1]=[O:2]", text);
}
