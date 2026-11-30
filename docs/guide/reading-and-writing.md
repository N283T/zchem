# Reading and writing molecules

zchem reads and writes SMILES, CXSMILES, MDL Molfiles and SD files, XYZ,
Tripos Mol2, PDB (small molecules), RDKit's JSON interchange, SELFIES,
DeepSMILES and, if built with it, InChI. On the command line `zchem convert`
moves between them; in Zig each format has a parser and a writer.

Whatever the format, a reader ends in the same pipeline: the marks the input
carries (wedges, directions, coordinates) are read, hydrogens that are not
needed are folded into counts, the molecule is sanitized (valences,
aromaticity) and stereo is cleaned up. `.sanitize = false` stops after the
first step and gives the bare graph.

## Molecules sanitization rejects

An atom with more bonds than its element allows, an aromatic ring that has
no Kekulé structure (`c1ccnc1`, a pyrrole without its hydrogen) or an
aromatic atom outside every ring make sanitization fail, and the molecule is
refused. A collection that has to hold every record of its source, right or
wrong, reads with `--lenient` (`.lenient = true` in Zig) instead: such
molecules are kept as written and the atoms marked. An atom over its valence
gets no hydrogens, an aromatic system without a Kekulé structure stays
aromatic (the molecule's other rings are perceived as usual), and an aromatic
atom that can be in no aromatic system (outside every ring, or a `c` in a
ring of aliphatic atoms) is read as aliphatic. Syntax errors are still errors.

```console
$ printf 'CC(C)(C)(C)C pentamethyl\nc1ccnc1 pyrrole_without_h\nC1CC broken\n' | zchem canon --lenient 2>errors.txt
CC(C)(C)(C)C pentamethyl
c1ccnc1 pyrrole_without_h
 broken
$ cat errors.txt
line 3: InvalidSmiles at position 5: unclosed ring: C1CC
```

A molecule that strict reading accepts comes out the same either way. The
marks are on the atoms (`Atom.warnings`, `Mol.warnings()` for all of them)
and travel with them, through `serialize` too. What then reads the molecule
works on it as on any other: search, descriptors, fingerprints, drawing.
Operations that build a new molecule and sanitize it again (standardization,
tautomers, BRICS, generic scaffolds) can still refuse it.

<!-- zig: examples/zig/io_formats.zig#lenient -->
```zig
// Five bonds on a carbon: refused by default, kept with .lenient.
try std.testing.expectError(error.InvalidValence, zchem.parseSmiles(allocator, "CC(C)(C)(C)C", .{}));
var mol = try zchem.parseSmiles(allocator, "CC(C)(C)(C)C", .{ .lenient = true });
defer mol.deinit();

const warnings = mol.warnings(); // every atom's marks together
try std.testing.expect(warnings.over_valence);
try std.testing.expect(mol.atoms.items[1].warnings.over_valence);
try std.testing.expect(!mol.atoms.items[0].warnings.any());
```

## SMILES and CXSMILES

Every line command reads one SMILES per line and copies what follows the
first blank (a name) through. A [CXSMILES](https://github.com/rdkit/rdkit/blob/master/Docs/Book/RDKit_Book.rst)
block `|...|` right after the SMILES belongs to the molecule: coordinates,
radicals, enhanced stereo groups, coordinate and zero-order bonds, wedges.
`canon` writes plain SMILES, which keeps the two marks but cannot say that
they belong to a group; `canon --cx` writes the block too.

```console
$ echo 'C[C@H](O)[C@H](C)F |&1:1,3| racemate' | zchem canon
C[C@H](O)[C@H](C)F racemate
$ echo 'C[C@H](O)[C@H](C)F |&1:1,3| racemate' | zchem canon --cx
C[C@@H](O)[C@@H](C)F |&1:1,3| racemate
```

The second molecule says "these two centres are one racemic pair" (an AND
group). The canonical form tells molecules apart by their groups.

<!-- zig: examples/zig/io_formats.zig#cxsmiles -->
```zig
var mol = try zchem.parseSmiles(allocator, "C[C@H](O)[C@H](C)F |&1:1,3|", .{});
defer mol.deinit();

const group = mol.stereo_groups.items[0];
// group.kind is .@"and", group.atoms are the centres [1, 3]

const cx = try zchem.writeSmiles(allocator, &mol, .{ .cx = true });
defer allocator.free(cx);
```

The writer options of RDKit's `MolToSmiles` are options of `canon`:

```console
$ echo 'C/C=C/[C@H](N)C(=O)[18OH] labelled' | zchem canon --no-isomeric
CC=CC(N)C(=O)O labelled
$ echo 'c1ccccc1O phenol' | zchem canon --kekule
OC1=CC=CC=C1 phenol
$ echo 'c1ccccc1O phenol' | zchem canon --rooted-at 6
Oc1ccccc1 phenol
$ echo 'OCC' | zchem canon --no-canonical
OCC
$ echo 'c1ccccc1O phenol' | zchem canon --atom-order
Oc1ccccc1	6,5,0,1,2,3,4 phenol
$ echo 'CC(=O)Oc1ccccc1C(=O)O' | zchem canon --shuffle 3
O=C(C)Oc1c(cccc1)C(O)=O
```

`--atom-order` appends the input index of every atom in the order it was
written (RDKit's `_smilesAtomOutputOrder`), `--shuffle SEED` is `doRandom`.
In Zig these are fields of `zchem.WriteOptions` (`canonical`, `isomeric`,
`kekule`, `rooted_at_atom`, `shuffle_seed`, `cx`, ...), and
`writeSmilesWithOrder` returns the atom order with the text.

RDKit equivalent: `Chem.MolFromSmiles`, `Chem.MolToSmiles`,
`Chem.MolToCXSmiles`. SMILES written by RDKit sometimes needs
`--smiles-dialect rdkit`; see
[canonical SMILES and stereo](canonical-smiles-and-stereo.md#smiles-dialects).

## Mol and SD files

`convert` picks the format from the file extension (`.smi`, `.sdf`, `.mol`,
`.xyz`, `.mol2`, `.pdb`, `.json`) or from `--in` and `--out`. A molecule read
from SMILES has no coordinates; for SD output it is drawn in 2D, with wedge
bonds for its stereocentres. Names travel both ways (the first line of the
Molfile is the name), and SD data fields are kept from SD file to SD file.

```console
$ zchem convert drugs.smi -o drugs2.sdf
$ zchem convert drugs2.sdf | head -3
CC(=O)Oc1ccccc1C(=O)O	aspirin
Cn1cnc2c1c(=O)n(C)c(=O)n2C	caffeine
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	ibuprofen
$ zchem convert --in smi --out sdf --v3000 drugs.smi | head -8
aspirin
  zchem             2D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 13 13 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 6.0220 -3.8576 0.0000 0
```

A record that cannot be read is reported on standard error and left out, and
the exit status is 2; the rest of the file is still converted.

```console
$ printf 'CCO ethanol\nC(C)(C)(C)(C)C bad\nCC(=O)O acid\n' | zchem convert --in smi --out smi 2>errors.txt; echo "exit status $?"
CCO	ethanol
CC(=O)O	acid
exit status 2
$ cat errors.txt
line 2: InvalidValence at atom 1: atom has more bonds than its valence allows: C(C)(C)(C)(C)C
```

In Zig, `parseMolfile` and `writeMolfile` handle one block, and `SdfReader`
and `SdfWriter` a file. The reader takes any `std.Io.Reader`; after a bad
record the next call continues with the following one.

<!-- zig: examples/zig/io_formats.zig#sdf_read -->
```zig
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
```

<!-- zig: examples/zig/io_formats.zig#sdf_write -->
```zig
var mol = try zchem.parseSmiles(allocator, "C[C@H](N)C(=O)O", .{});
defer mol.deinit();

var out: std.Io.Writer.Allocating = .init(allocator);
defer out.deinit();
var writer = zchem.SdfWriter.init(allocator, &out.writer);
try writer.write(&mol, "alanine", &.{.{ .name = "SOURCE", .value = "guide" }});
```

<!-- zig: examples/zig/io_formats.zig#molfile -->
```zig
var mol = try zchem.parseSmiles(allocator, "c1ccccc1O", .{});
defer mol.deinit();

// A molecule without coordinates is drawn in 2D first.
const block = try zchem.writeMolfile(allocator, &mol, .{ .name = "phenol" });
defer allocator.free(block);

var back = try zchem.parseMolfile(allocator, block, .{});
defer back.deinit();
```

V3000 is written when V2000 cannot say it (more than 999 atoms, enhanced
stereo groups) or with `--v3000` / `WriteOptions.force_v3000`.

RDKit equivalent: `Chem.MolFromMolBlock`, `Chem.MolToMolBlock`,
`Chem.SDMolSupplier`, `Chem.SDWriter`.

## XYZ, Mol2 and PDB

These formats are mostly coordinates. XYZ has no bonds at all: zchem finds
them from the distances and solves bond orders and charges for the net charge
you give with `--charge` (default 0; `auto` for as few charges as possible),
as RDKit's `rdDetermineBonds` does. Mol2 aromatic bonds and charged groups
and PDB files without bond orders go through the same solver. Stereo comes
from the geometry.

To write every hydrogen, keep them with `--keep-hs`:

```console
$ echo 'CC(=O)O acetic_acid' | zchem embed > acid.sdf
$ zchem convert --keep-hs acid.sdf -o acid.xyz
$ head -4 acid.xyz
8
acetic_acid
C         0.996100       0.044600      -0.015900
C        -0.460700      -0.271000       0.023400
$ zchem convert acid.xyz
CC(=O)O	acetic_acid
$ zchem convert --keep-hs acid.sdf -o acid.mol2
$ head -8 acid.mol2
@<TRIPOS>MOLECULE
acetic_acid
 8 7 1 0 0
SMALL
GASTEIGER

@<TRIPOS>ATOM
      1 C1          0.9961    0.0446   -0.0159 C.3      1  UNL1       0.0338
$ zchem convert acid.mol2
CC(=O)O	acetic_acid
$ zchem convert --keep-hs acid.sdf -o acid.pdb
$ zchem convert acid.pdb
CC(=O)O	acetic_acid
```

The XYZ example reads `acid.xyz` back without a charge option because the
molecule is neutral; for an ion say so:

```console
$ echo '[NH4+] ammonium' | zchem embed | zchem convert --in sdf --out xyz --keep-hs > nh4.xyz
$ zchem convert --charge 1 nh4.xyz
[NH4+]	ammonium
```

<!-- zig: examples/zig/io_formats.zig#xyz -->
```zig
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
```

<!-- zig: examples/zig/io_formats.zig#mol2 -->
```zig
const mol2_text = try zchem.mol2.writeAlloc(allocator, &mol, .{ .name = "ethanol" });
defer allocator.free(mol2_text);

var back = try zchem.mol2.parse(allocator, mol2_text, .{}, null);
defer back.deinit();
```

`zchem.xyz`, `zchem.mol2` and `zchem.pdb` each have `parse` and `writeAlloc`
(Mol2 and PDB writers need coordinates). Their read options differ a little:
XYZ takes `.charge`, Mol2 `.cleanup`. See also `zchem.determine_bonds`,
which works on any atom list with coordinates.

RDKit equivalent: `Chem.MolFromXYZBlock` and `rdDetermineBonds.DetermineBonds`,
`Chem.MolFromMol2Block`, `Chem.MolFromPDBBlock`.

## JSON

`--out json` writes RDKit's commonchem-based `MolInterchange` document with
any number of molecules; `--in json` reads one.

```console
$ zchem convert drugs.smi --out json -o drugs.json
$ zchem convert drugs.json | head -3
CC(=O)Oc1ccccc1C(=O)O	aspirin
Cn1cnc2c1c(=O)n(C)c(=O)n2C	caffeine
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	ibuprofen
```

<!-- zig: examples/zig/io_formats.zig#json -->
```zig
var buffer: std.Io.Writer.Allocating = .init(allocator);
defer buffer.deinit();
var writer: zchem.json.Writer = .{ .out = &buffer.writer };
try writer.begin();
try writer.add(allocator, &mol, "alanine");
try writer.end();

var doc = try zchem.json.parse(allocator, buffer.written(), .{});
defer doc.deinit();
// doc.entries[i].mol and doc.entries[i].name
```

RDKit equivalent: `rdMolInterchange.MolsToJSON`, `JSONToMols`.

## SELFIES and DeepSMILES

```console
$ echo 'c1ccccc1O phenol' | zchem selfies
[O][C][=C][C][=C][C][=C][Ring1][=Branch1] phenol
$ echo '[C][C][=Branch1][C][=O][O]' | zchem selfies --decode
CC(=O)O
$ echo 'c1ccccc1O' | zchem deepsmiles
Occcccc6
$ echo 'Occcccc6' | zchem deepsmiles --decode
Oc1ccccc1
$ zchem convert --out selfies drugs.smi | head -2
[C][C][=Branch1][C][=O][O][C][=C][C][=C][C][=C][Ring1][=Branch1][C][=Branch1][C][=O][O]	aspirin
[C][N][C][=N][C][=C][Ring1][Branch1][C][=Branch1][C][=O][N][Branch1][C][C][C][=Branch1][C][=O][N][Ring1][=Branch2][C]	caffeine
```

<!-- zig: examples/zig/io_formats.zig#selfies -->
```zig
const selfies = try zchem.selfies.encodeSmiles(allocator, "C=CC", null);
defer allocator.free(selfies);

const smiles = try zchem.selfies.decodeToSmiles(allocator, selfies, null);
defer allocator.free(smiles);

const deep = try zchem.deepsmiles.encode(allocator, "OC(=O)c1ccccc1", .{}, null);
defer allocator.free(deep);
```

These are ports of the selfies and deepsmiles Python packages, not of
RDKit; see [docs/other-tools-differences.md](../other-tools-differences.md).

## InChI

InChI is opt-in at build time because it compiles the IUPAC InChI library
from a source tree of your own (release 1.07.2 or later, tested with
1.07.5):

```bash
git clone --branch v1.07.5 https://github.com/IUPAC-InChI/InChI ~/src/InChI
zig build -Doptimize=ReleaseFast -Dinchi=$HOME/src/InChI
```

Without it `zchem inchi` fails and `zchem.inchi.fromMol` returns
`error.InchiNotAvailable`. The commands below are only run by `check-docs`
when the binary was built with InChI.

```console inchi
$ echo 'C[C@H](N)C(=O)O alanine' | zchem inchi --key
InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1	QNAYBMKLOCPYGJ-REOHCLBHSA-N alanine
$ echo 'InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3 ethanol' | zchem convert --in inchi
CCO	ethanol
$ echo 'CC(=O)O acid' | zchem inchi --options "-FixedH"
InChI=1/C2H4O2/c1-2(3)4/h1H3,(H,3,4)/f/h3H acid
```

<!-- zig: examples/zig/io_formats.zig#inchi -->
```zig
if (zchem.inchi.available) {
    var result = try zchem.inchi.fromMol(allocator, &mol, .{});
    defer result.deinit(allocator);
    // result.inchi is "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
} else {
    // Built without -Dinchi: every call returns this error.
    try std.testing.expectError(error.InchiNotAvailable, zchem.inchi.fromMol(allocator, &mol, .{}));
}
```

`inchi.keyFromMol` gives the key, `inchi.toMol` reads an InChI string.
RDKit equivalent: `Chem.MolToInchi`, `Chem.MolToInchiKey`,
`Chem.MolFromInchi`.

## ChemDraw, Marvin and sequences

`convert` reads and writes three more kinds of file.

- **CDXML** (ChemDraw) is read only: `--in cdxml` (or the extension) gives
  the molecules of the document in document order, with their coordinates.
  Centres ChemDraw marks only with their CIP label (no wedge drawn) get the
  configuration that label says. `zchem rxn convert --from cdxml` reads the
  reactions of the document, one per step of its reaction schemes.
- **Marvin documents** (`mrv`) are read and written; a file of several
  molecules is one `cml` element with an `MDocument` for each (the reader
  gives one molecule for each document), and a molecule without coordinates
  is drawn first. S-groups are read as RDKit reads them: contracted
  superatoms are expanded into atoms, multiple groups replicated. From
  Marvin to Marvin (`--in mrv --out mrv`) the groups are written again as
  RDKit writes them: superatoms and multiple groups contracted, SRU, data
  and the other groups with their atoms; converting to another format
  drops them. Reactions are Marvin documents too:
  `zchem rxn convert --from mrv --to smarts` reads them, `--to mrv` writes
  them.

Query bonds and atoms of CDXML and Marvin files (`any`, single or double,
element lists, `A`, `Q`, ...) are bonds of unspecified type (`~`) in a
molecule. `zchem smarts --from-mol FILE.cdxml` (or `.mrv`) writes the file's
molecules as queries in SMARTS, and `zchem match --query-mol FILE.cdxml`
searches with the first one.
- **Sequences** read peptides and nucleic acids as molecules and write them
  back: `seq` (one letter per residue), `fasta` and `helm` (simple
  polymers only). `--flavor N` picks the alphabet: 0 protein (the default),
  1 protein with lower case D amino acids, 2 to 5 RNA, 6 to 9 DNA. A molecule
  can be written as a sequence only when it was read from one.

```console
$ zchem convert acetic_acid.cdxml
CC(=O)O
$ echo 'CC(=O)Oc1ccccc1C(=O)O aspirin' | zchem convert --out mrv -o aspirin.mrv
$ zchem convert aspirin.mrv
CC(=O)Oc1ccccc1C(=O)O
$ echo 'ACDEFG hexapeptide' | zchem convert --in seq --out helm
PEPTIDE1{A.C.D.E.F.G}$$$$
$ echo 'ACGU rna' | zchem convert --in seq --flavor 2 --out helm
RNA1{R(A)P.R(C)P.R(G)P.R(U)}$$$$
$ echo 'PEPTIDE1{A.C.D}$$$$' | zchem convert --in helm
C[C@H](N)C(=O)N[C@@H](CS)C(=O)N[C@@H](CC(=O)O)C(=O)O
$ printf '>x a short peptide\nACD\n' | zchem convert --in fasta
C[C@H](N)C(=O)N[C@@H](CS)C(=O)N[C@@H](CC(=O)O)C(=O)O	x a short peptide
$ echo 'ACDEFG hexapeptide' | zchem convert --in seq --out fasta
>hexapeptide
ACDEFG
$ echo 'ACDEFG hexapeptide' | zchem convert --in seq --out smi | zchem convert --out seq
record 1: NoResidues: a sequence can only be written for a molecule read from a sequence: hexapeptide
```

The last command shows the rule: SMILES carry no residues, so there is no
sequence to write. The FASTA writer uses the molecule's name as the header,
as RDKit's `MolToFASTA` does: the FASTA title, or the name after a sequence
or HELM line (an empty header `>` when there is none).

<!-- zig: examples/zig/io_more.zig#documents -->
```zig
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
```

<!-- zig: examples/zig/io_more.zig#sequence -->
```zig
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
```

RDKit equivalent: `Chem.MolsFromCDXMLFile`, `MolFromMrvBlock`, `MolToMrvBlock`,
`MolFromSequence`, `MolFromFASTA`, `MolFromHELM` and `MolToSequence`,
`MolToFASTA`, `MolToHELM`.

## Formats at a glance

| Format | Read | Write | Zig | `convert` name |
|---|---|---|---|---|
| SMILES, CXSMILES | yes | yes | `parseSmiles`, `writeSmiles` | `smi` |
| Molfile V2000/V3000, SD | yes | yes | `parseMolfile`, `writeMolfile`, `SdfReader`, `SdfWriter` | `sdf`, `mol` |
| XYZ | yes | yes | `xyz.parse`, `xyz.writeAlloc` | `xyz` |
| Mol2 | yes | yes | `mol2.parse`, `mol2.writeAlloc` | `mol2` |
| PDB (small molecules) | yes | yes | `pdb.parse`, `pdb.writeAlloc` | `pdb` |
| JSON (MolInterchange) | yes | yes | `json.parse`, `json.Writer` | `json` |
| SELFIES | yes | yes | `selfies.decode`, `selfies.encode` | `--out selfies`, `selfies` |
| DeepSMILES | yes | yes | `deepsmiles.decode`, `deepsmiles.encode` | `deepsmiles` |
| InChI (needs `-Dinchi`) | yes | yes | `inchi.toMol`, `inchi.fromMol` | `inchi` |
| Compact binary (storage) | yes | yes | `serialize.read`, `serialize.write` | |
| CDXML (ChemDraw) | yes | no | `cdxml.parse` | `cdxml` |
| Marvin (MRV) | yes | yes | `mrv.parse`, `mrv.write` | `mrv` |
| Peptide and nucleic acid sequences, FASTA, HELM | yes | yes | `sequence.fromSequence`, `fromFasta`, `fromHelm`, `toSequence`, `toFasta`, `toHelm` | `seq`, `fasta`, `helm` |
| CCD components (wwPDB) | yes | no | `ccd` | `ccd` |
| Reactions (RXN, RD file, reaction SMILES, Marvin; CDXML read only) | yes | yes | `reaction_io`, `reaction_mdl`, `mrv.parseReaction`, `mrv_reaction`, `cdxml.parseReactions` | `rxn convert` |

Reactions are covered in
[fragmentation and enumeration](fragmentation-and-enumeration.md#reactions).
