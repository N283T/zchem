//! Axial stereo: allenes and atropisomers.

const std = @import("std");
const zchem = @import("zchem");

test "an allene keeps its configuration" {
    const allocator = std.testing.allocator;

    // region: allene
    var a = try zchem.parseSmiles(allocator, "CC=[C@]=CC", .{});
    defer a.deinit();
    var b = try zchem.parseSmiles(allocator, "CC=[C@@]=CC", .{});
    defer b.deinit();

    // The mark sits on the middle atom as a tetrahedral tag; the two
    // configurations are different molecules with different canonical SMILES.
    const tagged = a.atoms.items[2].chiral_tag != .none;
    const text_a = try zchem.writeSmiles(allocator, &a, .{});
    defer allocator.free(text_a);
    const text_b = try zchem.writeSmiles(allocator, &b, .{});
    defer allocator.free(text_b);
    // endregion

    try std.testing.expect(tagged);
    try std.testing.expectEqualStrings("CC=[C@]=CC", text_a);
    try std.testing.expectEqualStrings("CC=[C@@]=CC", text_b);
}

test "an atropisomer from CXSMILES wedges" {
    const allocator = std.testing.allocator;

    // region: atrop
    // The wedge on bond 7, narrow end at atom 7, marks the hindered biaryl axis; plain SMILES
    // cannot carry the mark, CXSMILES can (wU: wedge up, wD: wedge down).
    var up = try zchem.parseSmiles(allocator, "Cc1cccc(Cl)c1-c1c(Br)cccc1I |wU:7.7|", .{});
    defer up.deinit();
    var down = try zchem.parseSmiles(allocator, "Cc1cccc(Cl)c1-c1c(Br)cccc1I |wD:7.7|", .{});
    defer down.deinit();

    // Bond.atrop is .cw or .ccw on the axis, .none elsewhere.
    var marked = false;
    for (up.bonds.items) |bond| {
        if (bond.atrop != .none) marked = true;
    }

    const text_up = try zchem.writeSmiles(allocator, &up, .{ .cx = true });
    defer allocator.free(text_up);
    const text_down = try zchem.writeSmiles(allocator, &down, .{ .cx = true });
    defer allocator.free(text_down);
    // endregion

    try std.testing.expect(marked);
    try std.testing.expect(!std.mem.eql(u8, text_up, text_down));
}
