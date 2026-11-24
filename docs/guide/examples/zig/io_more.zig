//! CDXML, Marvin documents and sequences (peptides, nucleic acids).

const std = @import("std");
const zchem = @import("zchem");

test "CDXML and Marvin documents" {
    const allocator = std.testing.allocator;

    // region: documents
    const cdxml =
        \\<?xml version="1.0"?>
        \\<CDXML BondLength="14.4"><page><fragment id="1">
        \\<n id="2" p="100 100"/><n id="3" p="114 108"/>
        \\<n id="4" p="114 92" Element="8"/><n id="5" p="128 100" Element="8"/>
        \\<b id="6" B="2" E="3"/><b id="7" B="3" E="4" Order="2"/><b id="8" B="3" E="5"/>
        \\</fragment></page></CDXML>
    ;
    // The molecules of the document, in document order, with their names.
    var doc = try zchem.cdxml.parse(allocator, cdxml, .{});
    defer doc.deinit();
    const smiles = try zchem.writeSmiles(allocator, &doc.entries[0].mol, .{});
    defer allocator.free(smiles); // "CC(=O)O"

    // Marvin documents: read the same way with zchem.mrv.parse, and write one
    // molecule per document (a molecule without coordinates is drawn).
    var out: std.Io.Writer.Allocating = .init(allocator);
    defer out.deinit();
    try zchem.mrv.write(allocator, &out.writer, &doc.entries[0].mol, .{});
    var again = try zchem.mrv.parse(allocator, out.written(), .{});
    defer again.deinit();
    // endregion

    try std.testing.expectEqualStrings("CC(=O)O", smiles);
    try std.testing.expectEqual(@as(usize, 1), again.entries.len);
    try std.testing.expectEqual(@as(usize, 4), again.entries[0].mol.numAtoms());
}

test "peptide sequences" {
    const allocator = std.testing.allocator;

    // region: sequence
    // Flavor 0 is protein (1: lower case for D amino acids, 2 to 5 RNA, 6 to
    // 9 DNA); the molecule has one residue row per atom.
    var seq = try zchem.sequence.fromSequence(allocator, "ACDEFG", 0, .{});
    defer seq.deinit();

    const letters = try seq.toSequence(allocator); // "ACDEFG"
    defer allocator.free(letters);
    const fasta = try seq.toFasta(allocator);
    defer allocator.free(fasta);
    const helm = try seq.toHelm(allocator); // "PEPTIDE1{A.C.D.E.F.G}$$$$"
    defer allocator.free(helm);

    // And back from HELM.
    var from_helm = try zchem.sequence.fromHelm(allocator, helm, .{});
    defer from_helm.deinit();
    // endregion

    try std.testing.expectEqualStrings("ACDEFG", letters);
    try std.testing.expectEqualStrings("PEPTIDE1{A.C.D.E.F.G}$$$$", helm);
    try std.testing.expectEqual(seq.mol.numAtoms(), from_helm.mol.numAtoms());
}
