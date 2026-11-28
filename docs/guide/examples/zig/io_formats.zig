//! Reading and writing: SD files, Molfiles, XYZ, Mol2, JSON, SELFIES, CXSMILES.

const std = @import("std");
const zchem = @import("zchem");

const sd_text =
    \\ethanol
    \\
    \\
    \\  3  2  0  0  0  0  0  0  0  0999 V2000
    \\    0.0000    0.0000    0.0000 C   0  0
    \\    1.5000    0.0000    0.0000 C   0  0
    \\    2.2500    1.3000    0.0000 O   0  0
    \\  1  2  1  0
    \\  2  3  1  0
    \\M  END
    \\> <ID>
    \\E-1
    \\
    \\$$$$
    \\
;

test "read an SD file record by record" {
    const allocator = std.testing.allocator;

    // region: sdf_read
    var input: std.Io.Reader = .fixed(sd_text);
    var reader = zchem.SdfReader.init(allocator, &input, .{});
    defer reader.deinit();

    while (true) {
        var record = reader.next() catch |err| switch (err) {
            error.ReadFailed, error.StreamTooLong, error.OutOfMemory => return err,
            else => continue, // a bad record: reader.diagnostic says why
        } orelse break;
        defer record.deinit();

        const smiles = try zchem.writeSmiles(allocator, &record.mol, .{});
        defer allocator.free(smiles);
        // record.name, record.fields, record.get("ID")
        try std.testing.expectEqualStrings("ethanol", record.name);
        try std.testing.expectEqualStrings("CCO", smiles);
        try std.testing.expectEqualStrings("E-1", record.get("ID").?);
    }
    // endregion
}

test "write an SD file with data fields" {
    const allocator = std.testing.allocator;

    // region: sdf_write
    var mol = try zchem.parseSmiles(allocator, "C[C@H](N)C(=O)O", .{});
    defer mol.deinit();

    var out: std.Io.Writer.Allocating = .init(allocator);
    defer out.deinit();
    var writer = zchem.SdfWriter.init(allocator, &out.writer);
    try writer.write(&mol, "alanine", &.{.{ .name = "SOURCE", .value = "guide" }});
    // endregion

    try std.testing.expect(std.mem.endsWith(u8, out.written(), "$$$$\n"));
    try std.testing.expect(std.mem.indexOf(u8, out.written(), "<SOURCE>") != null);
}

test "a Molfile from a molecule, and back" {
    const allocator = std.testing.allocator;

    // region: molfile
    var mol = try zchem.parseSmiles(allocator, "c1ccccc1O", .{});
    defer mol.deinit();

    // A molecule without coordinates is drawn in 2D first.
    const block = try zchem.writeMolfile(allocator, &mol, .{ .name = "phenol" });
    defer allocator.free(block);

    var back = try zchem.parseMolfile(allocator, block, .{});
    defer back.deinit();
    // endregion

    const smiles = try zchem.writeSmiles(allocator, &back, .{});
    defer allocator.free(smiles);
    try std.testing.expectEqualStrings("Oc1ccccc1", smiles);
}

test "XYZ has no bonds: they are found from the distances" {
    const allocator = std.testing.allocator;

    // region: xyz
    const text =
        \\6
        \\methanol
        \\C   -0.047   0.664   0.000
        \\O   -0.047  -0.758   0.000
        \\H   -1.087   0.987   0.000
        \\H    0.438   1.070   0.890
        \\H    0.438   1.070  -0.890
        \\H    0.865  -1.079   0.000
    ;
    // `.charge` is the net charge of the frame (null: as few charges as possible).
    var mol = try zchem.xyz.parse(allocator, text, .{ .charge = 0 }, null);
    defer mol.deinit();
    // endregion

    const smiles = try zchem.writeSmiles(allocator, &mol, .{});
    defer allocator.free(smiles);
    try std.testing.expectEqualStrings("CO", smiles);
}

test "Mol2 and PDB are written from a molecule with coordinates" {
    const allocator = std.testing.allocator;

    var mol = try zchem.parseSmiles(allocator, "CCO", .{});
    defer mol.deinit();
    _ = try zchem.compute2DCoords(allocator, &mol, .{});

    // region: mol2
    const mol2_text = try zchem.mol2.writeAlloc(allocator, &mol, .{ .name = "ethanol" });
    defer allocator.free(mol2_text);

    var back = try zchem.mol2.parse(allocator, mol2_text, .{}, null);
    defer back.deinit();
    // endregion

    const smiles = try zchem.writeSmiles(allocator, &back, .{});
    defer allocator.free(smiles);
    try std.testing.expectEqualStrings("CCO", smiles);

    // region: pdb
    const pdb_text = try zchem.pdb.writeAlloc(allocator, &mol, "ethanol");
    defer allocator.free(pdb_text);
    // endregion
    try std.testing.expect(std.mem.indexOf(u8, pdb_text, "HETATM") != null);
}

test "JSON interchange" {
    const allocator = std.testing.allocator;

    var mol = try zchem.parseSmiles(allocator, "C[C@H](N)C(=O)O", .{});
    defer mol.deinit();

    // region: json
    var buffer: std.Io.Writer.Allocating = .init(allocator);
    defer buffer.deinit();
    var writer: zchem.json.Writer = .{ .out = &buffer.writer };
    try writer.begin();
    try writer.add(allocator, &mol, "alanine");
    try writer.end();

    var doc = try zchem.json.parse(allocator, buffer.written(), .{});
    defer doc.deinit();
    // doc.entries[i].mol and doc.entries[i].name
    // endregion

    try std.testing.expectEqual(@as(usize, 1), doc.entries.len);
    try std.testing.expectEqualStrings("alanine", doc.entries[0].name.?);
}

test "SELFIES and DeepSMILES" {
    const allocator = std.testing.allocator;

    // region: selfies
    const selfies = try zchem.selfies.encodeSmiles(allocator, "C=CC", null);
    defer allocator.free(selfies);

    const smiles = try zchem.selfies.decodeToSmiles(allocator, selfies, null);
    defer allocator.free(smiles);

    const deep = try zchem.deepsmiles.encode(allocator, "OC(=O)c1ccccc1", .{}, null);
    defer allocator.free(deep);
    // endregion

    try std.testing.expectEqualStrings("[C][=C][C]", selfies);
    try std.testing.expectEqualStrings("C=CC", smiles);
    try std.testing.expect(deep.len > 0);
}

test "CXSMILES carries enhanced stereo groups" {
    const allocator = std.testing.allocator;

    // region: cxsmiles
    var mol = try zchem.parseSmiles(allocator, "C[C@H](O)[C@H](C)F |&1:1,3|", .{});
    defer mol.deinit();

    const group = mol.stereo_groups.items[0];
    // group.kind is .@"and", group.atoms are the centres [1, 3]

    const cx = try zchem.writeSmiles(allocator, &mol, .{ .cx = true });
    defer allocator.free(cx);
    // endregion

    try std.testing.expectEqual(@as(usize, 2), group.atoms.len);
    try std.testing.expectEqualStrings("C[C@@H](O)[C@@H](C)F |&1:1,3|", cx);
}

test "InChI is optional" {
    const allocator = std.testing.allocator;

    var mol = try zchem.parseSmiles(allocator, "CCO", .{});
    defer mol.deinit();

    // region: inchi
    if (zchem.inchi.available) {
        var result = try zchem.inchi.fromMol(allocator, &mol, .{});
        defer result.deinit(allocator);
        // result.inchi is "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
    } else {
        // Built without -Dinchi: every call returns this error.
        try std.testing.expectError(error.InchiNotAvailable, zchem.inchi.fromMol(allocator, &mol, .{}));
    }
    // endregion
}

test "lenient reading keeps what sanitization rejects" {
    const allocator = std.testing.allocator;

    // region: lenient
    // Five bonds on a carbon: refused by default, kept with .lenient.
    try std.testing.expectError(error.InvalidValence, zchem.parseSmiles(allocator, "CC(C)(C)(C)C", .{}));
    var mol = try zchem.parseSmiles(allocator, "CC(C)(C)(C)C", .{ .lenient = true });
    defer mol.deinit();

    const warnings = mol.warnings(); // every atom's marks together
    try std.testing.expect(warnings.over_valence);
    try std.testing.expect(mol.atoms.items[1].warnings.over_valence);
    try std.testing.expect(!mol.atoms.items[0].warnings.any());
    // endregion
}
