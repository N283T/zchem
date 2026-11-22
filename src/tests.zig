//! End-to-end tests of the SMILES round trip.

const std = @import("std");
const testing = std.testing;
const zchem = @import("root.zig");

fn canon(smiles: []const u8) ![]u8 {
    var m = try zchem.parseSmiles(testing.allocator, smiles, .{});
    defer m.deinit();
    return zchem.writeSmiles(testing.allocator, &m, .{});
}

fn expectCanon(expected: []const u8, smiles: []const u8) !void {
    const got = try canon(smiles);
    defer testing.allocator.free(got);
    try testing.expectEqualStrings(expected, got);
}

/// All inputs must give the same canonical SMILES.
fn expectSame(inputs: []const []const u8) !void {
    const first = try canon(inputs[0]);
    defer testing.allocator.free(first);
    for (inputs[1..]) |smi| {
        const got = try canon(smi);
        defer testing.allocator.free(got);
        testing.expectEqualStrings(first, got) catch |err| {
            std.debug.print("inputs: {s} vs {s}\n", .{ inputs[0], smi });
            return err;
        };
    }
    // Canonical output must be a fixed point.
    const again = try canon(first);
    defer testing.allocator.free(again);
    try testing.expectEqualStrings(first, again);
}

test "simple molecules" {
    try expectCanon("CCO", "OCC");
    try expectCanon("CCO", "C(O)C");
    try expectCanon("", "");
    try expectCanon("C", "[CH4]");
    try expectCanon("[Cl-].[Na+]", "[Na+].[Cl-]");
}

test "aromatic output" {
    try expectCanon("c1ccccc1", "C1=CC=CC=C1");
    try expectSame(&.{ "c1ccccc1O", "Oc1ccccc1", "C1=CC=CC=C1O", "OC1=CC=CC=C1" });
    try expectSame(&.{ "c1ccc2ccccc2c1", "C1=CC=C2C=CC=CC2=C1", "c1cccc2ccccc12" });
    try expectSame(&.{ "c1cc[nH]c1", "C1=CNC=C1", "[H]n1cccc1" });
}

test "brackets only where needed" {
    try expectCanon("[NH4+]", "[NH4+]");
    try expectCanon("[CH3]", "[CH3]");
    try expectCanon("[13CH4]", "[13CH4]");
    try expectCanon("C[N+]([O-])=O", "CN(=O)=O");
    try expectCanon("[Fe]", "[Fe]");
}

test "invariance under atom order" {
    try expectSame(&.{ "CC(=O)Oc1ccccc1C(=O)O", "OC(=O)c1ccccc1OC(C)=O", "c1ccc(OC(C)=O)c(c1)C(O)=O" });
    try expectSame(&.{ "Cn1cnc2c1c(=O)n(C)c(=O)n2C", "CN1C=NC2=C1C(=O)N(C)C(=O)N2C", "O=c1n(C)c(=O)c2n(C)cnc2n1C" });
    try expectSame(&.{ "C1CC1C1CCCCC1", "C1CCCCC1C1CC1", "C1(C2CC2)CCCCC1" });
}

test "tetrahedral stereo" {
    // L-alanine in several spellings.
    try expectSame(&.{ "N[C@@H](C)C(=O)O", "C[C@H](N)C(=O)O", "OC(=O)[C@H](C)N", "[H][C@](N)(C)C(=O)O", "N[C@@]([H])(C)C(O)=O" });
    // The enantiomer is different.
    const l = try canon("N[C@@H](C)C(=O)O");
    defer testing.allocator.free(l);
    const d = try canon("N[C@H](C)C(=O)O");
    defer testing.allocator.free(d);
    try testing.expect(!std.mem.eql(u8, l, d));
    // Not a stereocentre: the mark is dropped.
    try expectCanon("CC(C)O", "C[C@H](C)O");
}

test "stereo with ring closures" {
    try expectSame(&.{ "C[C@H]1CCCCO1", "O1CCCC[C@@H]1C", "C1CC[C@H](C)OC1" });
}

test "double bond stereo" {
    try expectSame(&.{ "F/C=C/F", "F\\C=C\\F", "C(\\F)=C/F", "[H]/C(F)=C(/[H])F" });
    try expectSame(&.{ "F/C=C\\F", "F\\C=C/F", "C(/F)=C/F" });
    const e = try canon("F/C=C/F");
    defer testing.allocator.free(e);
    const z = try canon("F/C=C\\F");
    defer testing.allocator.free(z);
    try testing.expect(!std.mem.eql(u8, e, z));
    // No geometry possible: marks are dropped.
    try expectCanon("C=CF", "C=C/F");
    try expectCanon("CC(C)=CF", "C/C(C)=C/F");
    try expectSame(&.{ "C/C=C/C=C/C", "C\\C=C\\C=C\\C", "C(/C=C/C)=C\\C" });
}

test "errors" {
    try testing.expectError(error.InvalidSmiles, canon("C1CC"));
    try testing.expectError(error.InvalidValence, canon("C(C)(C)(C)(C)C"));
    try testing.expectError(error.CannotKekulize, canon("c1cccc1"));
    var diag: zchem.Diagnostic = .{};
    try testing.expectError(error.InvalidSmiles, zchem.parseSmiles(testing.allocator, "CC(", .{ .diagnostic = &diag }));
    try testing.expect(diag.pos != null);
}
