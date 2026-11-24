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
sets on the comparison described in the [README](../../README.md#validation).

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
