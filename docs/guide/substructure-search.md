# Substructure search

This page covers finding a pattern inside molecules: SMARTS patterns, a
molecule used as the pattern, adjusted queries, tautomer-insensitive search,
maximum common substructure, and the two pattern libraries that ship with
zchem (filter catalogs and chemical features).

Patterns are read in RDKit's SMARTS dialect, including recursive SMARTS and
ranges. Matching follows RDKit's definitions of the primitives; where the two
disagree on a ring-perception case, see
[rdkit-differences.md](../rdkit-differences.md).

## Find the molecules that contain a group

`zchem match` filters a file the way `grep` does: the lines whose molecule
contains the SMARTS are printed, with whatever followed the SMILES.

```console
$ zchem match '[CX3](=O)[OX2H1]' drugs.smi
CC(=O)Oc1ccccc1C(=O)O aspirin
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O ibuprofen
C[C@H](N)C(=O)O alanine
OC(=O)c1ccccc1O salicylic_acid
$ zchem match -v 'a' drugs.smi
C[C@H](N)C(=O)O alanine
CCO ethanol
```

`-v` inverts the selection. `--count` prints every line preceded by its
number of matches (distinct sets of atoms; `--no-uniquify` counts every
mapping, `--max-matches N` stops counting at N). With `-f` the patterns come
from a file, one per line, and `--count` writes one column per pattern:

```console
$ cat search_groups.txt
# functional groups, one SMARTS per line (text after a blank is a name)
[CX3](=O)[OX2H1] carboxylic_acid
c[OX2H] phenol
[NX3][CX3](=O) amide
$ zchem match --count -f search_groups.txt drugs.smi | head -4
1	0	0	CC(=O)Oc1ccccc1C(=O)O aspirin
0	0	0	Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine
1	0	0	CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O ibuprofen
0	1	1	CC(=O)Nc1ccc(O)cc1 paracetamol
```

In Zig, parse the SMILES and the SMARTS, then ask. A `MatchList` holds one
row per match, with the molecule's atom index for each atom of the pattern,
in the pattern's order:

<!-- zig: examples/zig/search_basic.zig#smarts -->
```zig
var aspirin = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer aspirin.deinit();

var acid = try zchem.parseSmarts(allocator, "[CX3](=O)[OX2H1]", .{});
defer acid.deinit();

const found = try zchem.hasSubstructMatch(allocator, &aspirin, &acid, .{});

var matches = try zchem.getSubstructMatches(allocator, &aspirin, &acid, .{});
defer matches.deinit();
// Each match lists the molecule's atom for every atom of the pattern.
const first = matches.get(0);
```

`getSubstructMatch` returns the first match only and `countSubstructMatches`
a number. `zchem.MatchOptions` has `uniquify` (default on, as RDKit's),
`use_chirality`, `max_matches` (default 1000) and an `interrupt` hook: a
search can take exponential time on a hostile pattern, so a program that runs
patterns it did not write should set one (see `substructure.Interrupt`).

RDKit equivalent: `mol.HasSubstructMatch`, `GetSubstructMatches`,
`Chem.MolFromSmarts`.

When the same pattern is run against many molecules, parse it once and reuse
it; the CLI does that for you.

## Use a molecule as the pattern

`--smiles` reads the pattern as SMILES and uses it as RDKit uses a molecule
as a query: element, charge and bond order must agree, and the pattern's
atoms may carry any substituents in the target.

```console
$ zchem match --smiles 'C(=O)O' drugs.smi
CC(=O)Oc1ccccc1C(=O)O aspirin
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O ibuprofen
C[C@H](N)C(=O)O alanine
OC(=O)c1ccccc1O salicylic_acid
```

Stereo written in the pattern is only checked with `--chirality`:

```console
$ zchem match --smiles 'C[C@H](N)C(=O)O' search_stereo.smi
C[C@H](N)C(=O)O L-alanine
C[C@@H](N)C(=O)O D-alanine
CC(N)C(=O)O unspecified
$ zchem match --smiles --chirality 'C[C@H](N)C(=O)O' search_stereo.smi
C[C@H](N)C(=O)O L-alanine
```

<!-- zig: examples/zig/search_basic.zig#molecule -->
```zig
var target = try zchem.parseSmiles(allocator, "C[C@H](N)C(=O)O", .{});
defer target.deinit();
var pattern_mol = try zchem.parseSmiles(allocator, "C[C@@H](N)C(=O)O", .{});
defer pattern_mol.deinit();

// The molecule is used the way RDKit uses one: element, charge and
// bond order must agree.
var pattern = try zchem.queryFromMol(allocator, &pattern_mol);
defer pattern.deinit();

const ignoring_stereo = try zchem.hasSubstructMatch(allocator, &target, &pattern, .{});
const with_stereo = try zchem.hasSubstructMatch(allocator, &target, &pattern, .{ .use_chirality = true });
```

RDKit equivalent: `mol.HasSubstructMatch(query_mol, useChirality=True)`.

### A query written as a Mol block

A Mol block with MDL query features (atom lists, "any atom" and the other
query atoms, query bond types, ring bond counts, substitution and unsaturation
counts, generic groups) is also a pattern. `zchem match --query-mol FILE.mol`
reads it (V2000 or V3000) and prints the lines that match;
`--count`, `--matches` (atom indices of each match in query atom order),
`--chirality`, `--no-uniquify` and `--max-matches` work as for `match`.
`zchem smarts --from-mol FILE.mol` writes the query as SMARTS, and
`--write-smarts`, `--write-mol` and `--write-v3000` write it back.

`query_carbonyl.mol` is a carbon with a double bond to any atom and a single
bond to an atom that is N or O:

```console
$ zchem smarts --from-mol query_carbonyl.mol
[#6](-[#7,#8])=[!#1]
$ zchem match --query-mol query_carbonyl.mol --count drugs.smi
2	CC(=O)Oc1ccccc1C(=O)O aspirin
0	Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine
1	CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O ibuprofen
1	CC(=O)Nc1ccc(O)cc1 paracetamol
1	C[C@H](N)C(=O)O alanine
1	OC(=O)c1ccccc1O salicylic_acid
0	c1ccccc1 benzene
0	CCO ethanol
$ zchem match --query-mol query_carbonyl.mol --matches drugs.smi | head -3
1,3,2;10,12,11	CC(=O)Oc1ccccc1C(=O)O aspirin
	Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine
12,14,13	CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O ibuprofen
$ zchem match --query-mol query_carbonyl.mol --write-v3000 | grep 'V30 [123] '
M  V30 1 C 0.000000 0.000000 0.000000 0
M  V30 2 [N,O] 1.000000 0.000000 0.000000 0
M  V30 3 A 0.000000 1.000000 0.000000 0
M  V30 1 1 1 2
M  V30 2 2 1 3
```

`--write-mol` and `--write-v3000` keep the coordinates the query was read
with; a query read without coordinates gets a 2D layout.

Bond types are part of the query: the aromatic carbonyl of caffeine does not
match a single bond to an aromatic nitrogen.

<!-- zig: examples/zig/search_more.zig#query_mol -->
```zig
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
```

RDKit equivalent: `Chem.MolFromMolBlock` of a query block, and
`Chem.MolToSmarts`.

## Look at a pattern as SMARTS, and adjust it

`zchem smarts` writes molecules as SMARTS (RDKit's `MolToSmarts`), and with
`--smarts` reads SMARTS and writes each back as zchem understands it:

```console
$ echo 'c1ccccc1O' | zchem smarts
[#6]1:[#6]:[#6]:[#6]:[#6]:[#6]:1-[#8]
$ echo '[CX3](=O)[OH]' | zchem smarts --smarts
[C&X3](=O)[O&H1]
```

`--adjust` applies RDKit's `AdjustQueryProperties`. `default` is RDKit's
default parameters (every ring atom keeps its degree); otherwise give
`name=value` pairs with RDKit's names, such as
`adjustDegree=0,adjustRingCount=1`. Here the unsubstituted benzene carbons
get a degree, which is why a substituted ring will not match the result:

```console
$ echo 'c1ccccc1' | zchem smarts --adjust default
[#6&D2]1:[#6&D2]:[#6&D2]:[#6&D2]:[#6&D2]:[#6&D2]:1
$ echo 'c1ccccc1' | zchem smarts --adjust adjustDegree=0
[#6]1:[#6]:[#6]:[#6]:[#6]:[#6]:1
```

<!-- zig: examples/zig/search_variants.zig#adjust -->
```zig
var core_mol = try zchem.parseSmiles(allocator, "c1ccccc1", .{});
defer core_mol.deinit();
// The defaults of RDKit's AdjustQueryProperties: adjustDegree is on.
var core = try zchem.query_adjust.adjust(allocator, &core_mol, .{});
defer core.deinit();

var toluene = try zchem.parseSmiles(allocator, "Cc1ccccc1", .{});
defer toluene.deinit();
var benzene = try zchem.parseSmiles(allocator, "c1ccccc1", .{});
defer benzene.deinit();

// Every ring atom of the pattern has degree 2, so a substituted ring
// does not match; the plain molecule query matches both.
const toluene_hit = try zchem.hasSubstructMatch(allocator, &toluene, &core, .{});
const benzene_hit = try zchem.hasSubstructMatch(allocator, &benzene, &core, .{});
```

`query_adjust.Parameters` has a field for each RDKit parameter (snake case);
`parseParameters` reads the text form the CLI uses, and `adjustQuery` adjusts
a query that was read from SMARTS instead of a molecule.

RDKit equivalent: `Chem.AdjustQueryProperties(mol, params)`.

## Match any tautomer

`--tautomer` reads the pattern as SMILES and matches it against any of its
tautomers (RDKit's `TautomerQuery`). Hydroxypyridine is not found in the
pyridone form unless the tautomers are asked for:

```console
$ echo 'O=c1cccc[nH]1 pyridone' | zchem match --smiles 'Oc1ncccc1'
$ echo 'O=c1cccc[nH]1 pyridone' | zchem match --tautomer 'Oc1ncccc1'
O=c1cccc[nH]1 pyridone
```

<!-- zig: examples/zig/search_variants.zig#tautomer -->
```zig
var hydroxypyridine = try zchem.parseSmiles(allocator, "Oc1ncccc1", .{});
defer hydroxypyridine.deinit();
var pyridone = try zchem.parseSmiles(allocator, "O=c1cccc[nH]1", .{});
defer pyridone.deinit();

var tq = try zchem.tautomer_query.TautomerQuery.init(allocator, &hydroxypyridine);
defer tq.deinit();
const tautomer_hit = try tq.hasMatch(allocator, &pyridone);

var plain = try zchem.queryFromMol(allocator, &hydroxypyridine);
defer plain.deinit();
const plain_hit = try zchem.hasSubstructMatch(allocator, &pyridone, &plain, .{});
```

RDKit equivalent: `rdTautomerQuery.TautomerQuery`.

## Find what a set of molecules has in common

`zchem mcs` writes the maximum common substructure of all molecules of the
file as one line: SMARTS, number of atoms, number of bonds. The options
follow `rdFMCS.FindMCS`:

```console
$ printf 'CC(=O)Oc1ccccc1C(=O)O\nOC(=O)c1ccccc1O\nOC(=O)c1ccccc1OC\n' | zchem mcs
[#8]=[#6](-[#8])-[#6]1:[#6]:[#6]:[#6]:[#6]:[#6]:1-[#8]	10	10
$ printf 'CC(=O)Oc1ccccc1C(=O)O\nOC(=O)c1ccccc1O\nOC(=O)c1ccccc1OC\n' | zchem mcs --threshold 0.5 --complete-rings-only
[#6]-&!@[#8]-&!@[#6]1:&@[#6]:&@[#6]:&@[#6]:&@[#6]:&@[#6]:&@1-&!@[#6](=&!@[#8])-&!@[#8]	11	11
```

The SMARTS is the same for any order of the atoms and of the molecules. With
nothing in common it is empty and both counts are 0. `--max-steps N` bounds
the search and marks a cut-off answer `canceled`.

<!-- zig: examples/zig/search_variants.zig#mcs -->
```zig
var a = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer a.deinit();
var b = try zchem.parseSmiles(allocator, "OC(=O)c1ccccc1O", .{});
defer b.deinit();

var result = try zchem.mcs.findMcs(allocator, &.{ &a, &b }, .{});
defer result.deinit();
// result.smarts is the substructure, result.mappings the atoms of each
// molecule that correspond to it.
```

RDKit equivalent: `rdFMCS.FindMCS(mols, ...)`; `mcs.Options` has
`atom_compare`, `bond_compare`, `ring_matches_ring_only`,
`complete_rings_only`, `maximize_bonds`, `threshold` and `max_steps`.

### Two molecules: RASCAL

`mcs` finds a connected substructure common to a whole set. `zchem rascal`
instead compares pairs of molecules by their maximum common *edge* subgraph
(RDKit's `rdRascalMCES.FindMCES`): the common bonds may form several
fragments, and the result carries the Johnson similarity of the pair. The
input has two SMILES per line; the output has a header and one line per pair
with the similarity, the number of bonds, atoms and fragments, the largest
fragment, the screening similarities, a SMARTS for both molecules and the bond
and atom matches.

```console
$ printf 'c1ccccc1CCc1ccncc1 c1ccccc1Cc1ccncc1\nCC(=O)Oc1ccccc1C(=O)O OC(=O)c1ccccc1O\n' > pairs.smi
$ zchem rascal --threshold 0.5 pairs.smi | cut -f1-7
pair	result	similarity	bonds	atoms	fragments	largest_fragment
1	1	0.863346	13	13	2	7
2	1	0.769231	10	10	1	10
```

A pair below `--threshold` (default 0.7) writes `-` where it has no value;
`--all-best` lists every MCES of the best size, `--ring-matches-ring-only`,
`--complete-smallest-rings`, `--ignore-bond-orders` and the other switches are
those of `RascalOptions`, and `--time-limit` (default 60 s, as RDKit) and
`--max-steps` bound the search. `--canonical` makes the answer independent of
the input atom order. `--equivalent-atoms '[F,Cl,Br,I]'` lets the atoms each
SMARTS matches stand in for each other.

`zchem rascal-cluster` clusters a whole file by these MCESs (RDKit's
`RascalCluster`): one line per cluster with the line numbers of its members.
A molecule can be in several clusters; the last line lists the molecules with
no neighbour. `--butina` gives RDKit's `RascalButinaCluster` instead, where
each molecule is in one cluster and the first member is its centroid.

```console
$ printf 'c1ccccc1CCN\nc1ccccc1CCO\nc1ccccc1CCCN\nc1ccccc1CCS\nCCCCCCCCCC\nCCCCCCCCCO\nOC(=O)C1CCCC1\n' > set.smi
$ zchem rascal-cluster set.smi
1 2 4 3
5 6
7
$ zchem rascal-cluster --butina set.smi
4 1 2 3
6 5
7
```

<!-- zig: examples/zig/structure_more.zig#rascal -->
```zig
var a = try zchem.parseSmiles(allocator, "c1ccccc1CCc1ccncc1", .{});
defer a.deinit();
var b = try zchem.parseSmiles(allocator, "c1ccccc1Cc1ccncc1", .{});
defer b.deinit();

var mces = try zchem.rascal.findMces(allocator, &a, &b, .{ .similarity_threshold = 0.5 });
defer mces.deinit();
// Each result has the bonds and atoms matched, a SMARTS for both
// molecules and the Johnson similarity.
const best = mces.items[0];
const johnson = best.similarity; // 0.863
```

## Flag structural alerts

`zchem filter` runs RDKit's built-in filter catalogs (PAINS, BRENK, NIH, ZINC
and the seven ChEMBL sets) and writes the names of the entries each molecule
matches, separated by `|`, then a tab, the input SMILES and the name.
`--catalog` takes
one or more set names (`pains`, `brenk`, `chembl_glaxo`, ... or `all`).

```console
$ echo 'CC(=O)C=C methyl_vinyl_ketone' | zchem filter --catalog brenk
Michael_acceptor_1	CC(=O)C=C	methyl_vinyl_ketone
$ zchem filter --catalog pains,brenk drugs.smi | head -4
phenol_ester	CC(=O)Oc1ccccc1C(=O)O	aspirin
	Cn1cnc2c1c(=O)n(C)c(=O)n2C	caffeine
	CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	ibuprofen
hydroquinone	CC(=O)Nc1ccc(O)cc1	paracetamol
```

<!-- zig: examples/zig/search_filters.zig#filter -->
```zig
// The patterns are compiled once, here, and used for every molecule.
var catalog = try zchem.filter_catalog.Catalog.init(allocator, &zchem.filter_catalog.all);
defer catalog.deinit();

var mol = try zchem.parseSmiles(allocator, "CC(=O)C=C", .{});
defer mol.deinit();

var hits = try catalog.matches(allocator, &mol);
defer hits.deinit();
var michael = false;
for (hits.items) |hit| {
    // hit.entry.name is the entry's name, hit.atoms(0) its first match.
    if (std.mem.eql(u8, hit.entry.name, "Michael_acceptor_1")) michael = true;
}
```

RDKit equivalent: `FilterCatalog.FilterCatalog(FilterCatalogParams.FilterCatalogs.ALL)`.
The entry names matched by every molecule are identical to RDKit's for all 13
sets on the comparison described in the [README](../validation.md).

## Abbreviations

`zchem abbreviate` condenses common groups into labelled dummy atoms, as RDKit's
`rdAbbreviations` does: the output is CXSMILES with the labels
(`*c1ccccc1* |$OAc;...$|`). `--linkers` also condenses linkers (PEG3, ...),
`--label` writes the groups instead as `LABEL:ATOMS` separated by vertical
bars, and `--max-coverage X` limits the fraction of the atoms one group may
cover (default 0.4).

```console
$ zchem abbreviate drugs.smi | head -3
*c1ccccc1* |$OAc;;;;;;;CO2H$| aspirin
Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine
*Cc1ccc(cc1)[C@@H](*)C |$iPr;;;;;;;;;CO2H;$| ibuprofen
$ zchem abbreviate --label drugs.smi | head -3
CO2H:10,11,12|OAc:3,1,2,0	aspirin
	caffeine
iPr:1,0,2|CO2H:12,13,14	ibuprofen
```

RDKit equivalent: `rdAbbreviations.CondenseMolAbbreviations` and
`LabelMolAbbreviations` (Zig: `zchem.abbreviations.condense`).

## Chemical features

`zchem features` lists the pharmacophoric features of each molecule from RDKit's
`BaseFeatures.fdef` (or your own definitions with `--fdef FILE`) as
`FAMILY/TYPE:ATOMS`, atoms numbered from 0:

```console
$ echo 'OC(=O)c1ccccc1O salicylic_acid' | zchem features --family Aromatic
Aromatic/Arom6:3,4,5,6,7,8	OC(=O)c1ccccc1O	salicylic_acid
```

<!-- zig: examples/zig/search_filters.zig#features -->
```zig
var factory = try zchem.features.Factory.initBase(allocator);
defer factory.deinit();

var mol = try zchem.parseSmiles(allocator, "OC(=O)c1ccccc1O", .{});
defer mol.deinit();

var list = try factory.features(allocator, &mol, .{ .family = "Aromatic" });
defer list.deinit();
// One six-membered aromatic ring: list.items[0].atoms has its six atoms.
```

RDKit equivalent: `ChemicalFeatures.BuildFeatureFactory` and
`factory.GetFeaturesForMol`.

## Substructure search over a large file

For millions of molecules, screen with a pattern fingerprint first; the
[fingerprint index](fingerprints-and-similarity.md#search-a-large-collection)
does that with `zchem index search --substructure`.

`zchem sublib` is RDKit's `SubstructLibrary` on the command line: `build`
reads a SMILES file, fingerprints every molecule with the pattern fingerprint on
all threads and writes a library file; `search` screens with the fingerprints
and confirms the hits with the matcher, writing the index, label and SMILES of
each hit in library order (the order does not depend on the number of threads).
Building once and searching many times beats `zchem match` when the queries
change and the file does not.

```console
$ zchem sublib build drugs.smi -o drugs.lib
zchem sublib build: 8 lines, 8 molecules, 0 failed
$ zchem sublib search drugs.lib --smarts 'C(=O)O'
index	label	smiles
0	aspirin	CC(=O)Oc1ccccc1C(=O)O
2	ibuprofen	CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O
4	alanine	C[C@H](N)C(=O)O
5	salicylic_acid	O=C(O)c1ccccc1O
$ zchem sublib search drugs.lib --smarts 'c1ccccc1' --count
5
$ zchem sublib search drugs.lib --smarts 'C#N' --has
false
```

`--holder smiles` stores canonical SMILES instead of the compact binary form,
`--bits` sets the fingerprint size, `--max N` stops after N hits and
`--chirality` matches stereo.

<!-- zig: examples/zig/structure_more.zig#sublib -->
```zig
var library = try zchem.substruct_library.Library.init(allocator, .{});
defer library.deinit();
_ = try library.addSmiles("CC(=O)Oc1ccccc1C(=O)O", "aspirin");
_ = try library.addSmiles("c1ccccc1", "benzene");
_ = try library.addSmiles("CCO", "ethanol");

var query = try zchem.parseSmarts(allocator, "C(=O)O", .{});
defer query.deinit();
var pool = try zchem.parallel.Pool.init(allocator, std.testing.io, 1);
defer pool.deinit();

// Indices of the molecules that contain the pattern, in library order;
// the pattern fingerprints screen before the matcher runs.
const hits = try library.getMatches(allocator, &pool, &query, .{});
defer allocator.free(hits);
```

## Graph utilities

`zchem graph` writes the molecular graph quantities RDKit's `Chem` module
computes, one line per molecule starting with its name: `distances` (the
topological distance matrix, or `--bond-order`, or `--3d` from an SD file's
coordinates), `paths` (`--mode paths|subgraphs|unique|env|shortest`,
`--length N` bonds), `rings` (the rings of each molecule, `:s` for an SSSR ring
and `:r` for another relevant cycle), `symmetry` (the symmetry class of every
atom), `automorphisms` (their number and the orbit of every atom) and
`atoms` (the values RDKit's atom and bond getters report, with RDKit's enum
numbers: for every atom the atomic number, total degree, charge, chiral tag
in RDKit's bond order, total hydrogens, hybridization, aromatic flag and
mass, then for every bond its type, conjugation, ring flag and E/Z label;
`--smiles-dialect rdkit` reads lone-pair centres as `MolFromSmiles` does,
and `--rdkit-marks` reports the tetrahedral marks RDKit keeps instead of
zchem's).

```console
$ echo 'CC(C)O isopropanol' | zchem graph symmetry
isopropanol	0 2 0 1
$ echo 'C1CC2CCC1C2 norbornane' | zchem graph rings
norbornane	2	2,3,4,5,6:s;0,1,2,6,5:s
$ echo 'c1ccccc1 benzene' | zchem graph automorphisms
benzene	12	1	0 0 0 0 0 0
$ echo 'CCO ethanol' | zchem graph paths --length 2 --bond-atoms
ethanol	1	0-1,1-2
$ echo 'CCCO propanol' | zchem graph distances
propanol	4	0.00000000 1.00000000 2.00000000 3.00000000 1.00000000 0.00000000 1.00000000 2.00000000 2.00000000 1.00000000 0.00000000 1.00000000 3.00000000 2.00000000 1.00000000 0.00000000
$ echo 'O[C@@]21CCCC[C@@H]2CCC1 decalinol' | zchem graph atoms
decalinol	8,2,0,0,1,4,0,15.999;6,4,0,2,0,4,0,12.011;6,4,0,0,2,4,0,12.011;6,4,0,0,2,4,0,12.011;6,4,0,0,2,4,0,12.011;6,4,0,0,2,4,0,12.011;6,4,0,2,1,4,0,12.011;6,4,0,0,2,4,0,12.011;6,4,0,0,2,4,0,12.011;6,4,0,0,2,4,0,12.011	0-1,1,0,0,0;1-2,1,0,1,0;2-3,1,0,1,0;3-4,1,0,1,0;4-5,1,0,1,0;5-6,1,0,1,0;1-6,1,0,1,0;6-7,1,0,1,0;7-8,1,0,1,0;8-9,1,0,1,0;1-9,1,0,1,0
```

<!-- zig: examples/zig/search_more.zig#graph -->
```zig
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
```

RDKit equivalent: `Chem.GetDistanceMatrix`, `FindAllPathsOfLengthN`,
`FindAllSubgraphsOfLengthN`, `CanonicalRankAtoms(breakTies=False)` and
`ring_info.AtomRings()`.
