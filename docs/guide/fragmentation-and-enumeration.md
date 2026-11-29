# Fragmentation and enumeration

Taking molecules apart (scaffolds, BRICS, RECAP, R groups, matched pairs),
and making new ones from them (stereoisomers, resonance structures,
reactions and libraries). Tautomer enumeration is on the
[standardization](standardization.md#tautomers) page.

The examples use `drugs.smi` (shared with the other pages), a small series
`fragments_series.smi` of four benzamides and an unrelated compound, and
`fragments_rings.smi`:

```console
$ cat fragments_series.smi
Cc1ccc(cc1)C(=O)NCC amide_methyl
Clc1ccc(cc1)C(=O)NCC amide_chloro
COc1ccc(cc1)C(=O)NC amide_methoxy
c1ccc(cc1)C(=O)NCCO amide_hydroxyethyl
c1ccccc1CC unrelated
```

## Murcko scaffolds

`zchem scaffold` writes the Murcko scaffold of each molecule: ring systems,
the linkers between them, and exocyclic double bonds. A molecule without
rings has an empty scaffold. `--generic` makes every atom carbon and every
bond single.

```console
$ zchem scaffold drugs.smi
c1ccccc1 aspirin
O=c1[nH]c(=O)c2[nH]cnc2[nH]1 caffeine
c1ccccc1 ibuprofen
c1ccccc1 paracetamol
 alanine
c1ccccc1 salicylic_acid
c1ccccc1 benzene
 ethanol
$ zchem scaffold --generic drugs.smi | head -3
C1CCCCC1 aspirin
CC1CC(C)C2CCCC2C1 caffeine
C1CCCCC1 ibuprofen
```

<!-- zig: examples/zig/fragments_scaffolds.zig#murcko -->
```zig
var mol = try zchem.parseSmiles(allocator, "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O", .{});
defer mol.deinit();

var scaffold = try zchem.scaffold.murckoScaffold(allocator, &mol);
defer scaffold.deinit();
var generic = try zchem.scaffold.genericScaffold(allocator, &scaffold);
defer generic.deinit();
```

RDKit equivalent: `MurckoScaffold.GetScaffoldForMol`, `MakeScaffoldGeneric`.
Both scaffold kinds agree with RDKit on all but metal complexes and one ring
carbon (README, "Validation").

### Scaffold networks

`zchem network` builds RDKit's scaffold network of all the molecules of the
input and writes one line per node (`node`, index, SMILES, count, number of
molecules) and per edge (`edge`, begin, end, edge type), tab-separated.
`--brics` cuts at BRICS bonds instead of ring-to-chain bonds; `--names`
appends the molecule names; the other switches are those of RDKit's
`ScaffoldNetworkParams` (`zchem network --help`).

```console
$ zchem network fragments_rings.smi | head -8
node	0	c1ccc(cc1)CCc1ccncc1	1	1
node	1	*c1ccccc1	3	3
node	2	**:1:*:*:*:*:*1	5	3
node	3	c1ccccc1	3	3
node	4	*:1:*:*:*:*:*1	5	3
node	5	*c1ccncc1	2	2
node	6	c1ccncc1	2	2
node	7	c1ccc(cc1)Cc1ccncc1	1	1
$ zchem network fragments_rings.smi | grep -c "^edge"
15
```

<!-- zig: examples/zig/fragments_enumeration.zig#network -->
```zig
var a = try zchem.parseSmiles(allocator, "c1ccccc1CCc1ccncc1", .{});
defer a.deinit();
var b = try zchem.parseSmiles(allocator, "c1ccccc1Cc1ccncc1", .{});
defer b.deinit();

var net = try zchem.scaffold_network.createDefault(allocator, &.{
    .{ .mol = &a },
    .{ .mol = &b },
});
defer net.deinit();
// net.nodes (SMILES), net.counts, net.edges
```

RDKit equivalent: `rdScaffoldNetwork.CreateScaffoldNetwork`. The Zig API has
`scaffold_network.Params` and a reusable `Generator` for non-default
parameters (`Params.brics()` is `getBRICSNetworkParams`).

### Scaffold tree

`zchem scaffold-tree` takes each Murcko scaffold apart ring by ring, as in
the scaffold tree of Schuffenhauer et al.: one line per molecule with a ring,
with the name, the number of levels, the scaffolds from the molecule's own
down to a single ring, and the rule that chose each step (`last` or the
number of one of the rules of the paper). With `--tree` it writes the tree of
the whole file instead: one line per scaffold with its id, the id of its
parent (-1 for a single ring), the rings, the rule, the number of molecules
whose chain contains it and the number whose scaffold it is. `--rule7`
applies the paper's rule 7, which ScaffoldGraph leaves out.

```console
$ zchem scaffold-tree fragments_rings.smi
phenethyl_pyridine	2	c1ccc(cc1)CCc1ccncc1 c1ccncc1	08
benzyl_pyridine	2	c1ccc(cc1)Cc1ccncc1 c1ccncc1	08
amide_cyclopropyl	2	O=C(Cc1ccccc1)NC1CC1 c1ccccc1	10
$ zchem scaffold-tree --tree fragments_rings.smi
id	parent	rings	rule	molecules	direct	smiles
0	-1	1	-	2	0	c1ccncc1
1	0	2	08	1	1	c1ccc(cc1)CCc1ccncc1
2	0	2	08	1	1	c1ccc(cc1)Cc1ccncc1
3	-1	1	-	1	0	c1ccccc1
4	3	2	10	1	1	O=C(Cc1ccccc1)NC1CC1
```

<!-- zig: examples/zig/structure_more.zig#scaffold_tree -->
```zig
var mol = try zchem.parseSmiles(allocator, "c1ccccc1CC(=O)NC1CC1", .{});
defer mol.deinit();

// The molecule's scaffold first, then one ring fewer at each level.
const levels = try zchem.scaffold_tree.tree(allocator, &mol);
defer zchem.scaffold_tree.freeScaffolds(allocator, levels);
// levels[0].smiles is "O=C(Cc1ccccc1)NC1CC1", levels[1] a single ring;
// levels[i].rule is the rule of Schuffenhauer et al. that chose it.
```

`zchem.scaffold_tree.ScaffoldTree` collects the chains of many molecules into
one tree (`add` per molecule). This is not RDKit functionality: RDKit has no
scaffold tree (the `ScaffoldGraph` package does).

## Ring systems and functional groups

`zchem rings` lists the ring systems of each molecule: the number of rings,
the kind (monocyclic, spiro, fused, fused-spiro, bridged), atoms, ring-fusion
atoms and bonds, the largest ring, whether every ring is aromatic, whether an
aromatic ring has a hetero atom, and the system as SMILES. `--pucker` reads an
SD file with 3D coordinates and writes one line per ring instead: its size,
the Cremer-Pople amplitude and angles, the deviation from the mean plane and
the conformation (chair, boat, envelope, ...) with its notation.

```console
$ zchem rings fragments_rings.smi
name	system	rings	kind	atoms	fusion_atoms	fusion_bonds	largest_ring	aromatic	heteroaromatic	hetero_atoms	smiles
phenethyl_pyridine	0	1	monocyclic	6	0	0	6	1	0	0	c1ccccc1
phenethyl_pyridine	1	1	monocyclic	6	0	0	6	1	1	1	c1ccncc1
benzyl_pyridine	0	1	monocyclic	6	0	0	6	1	0	0	c1ccccc1
benzyl_pyridine	1	1	monocyclic	6	0	0	6	1	1	1	c1ccncc1
amide_cyclopropyl	0	1	monocyclic	6	0	0	6	1	0	0	c1ccccc1
amide_cyclopropyl	1	1	monocyclic	3	0	0	3	0	0	0	C1CC1
$ echo 'C1CCCCC1 cyclohexane' | zchem embed --seed 1 | zchem rings --pucker | cut -f1,3,11,12
name	size	conformation	notation
cyclohexane	6	chair	1C4
```

`zchem ifg` finds functional groups by the algorithm of Ertl (2017), which is
not a list of SMARTS: heteroatoms with their attached multiple bonds and the
carbon atoms next to them. One line per group (molecule, atom indices, atoms as
SMILES, group with its carbon environment), or with `--table` the counts for
the whole file, most frequent first.

```console
$ zchem ifg drugs.smi | head -4
aspirin	1 2 3	O=CO	CC(=O)Oc
aspirin	10 11 12	O=CO	O=C(O)c
caffeine	1	n	Cn(c)c
caffeine	3	n	cnc
$ zchem ifg --table drugs.smi | head -4
type	atoms	count	molecules
Cn(c)c	n	3	1
O=C(O)C	O=CO	2	2
O=C(O)c	O=CO	2	2
```

<!-- zig: examples/zig/structure_more.zig#rings -->
```zig
const systems = try zchem.ring_analysis.ringSystems(allocator, &mol);
defer zchem.ring_analysis.freeRingSystems(allocator, systems);
// One fused system of two rings: kind, fusion atoms, hetero atoms.
const kind = systems[0].kind; // .fused
const hetero = systems[0].n_hetero_atoms;
```

<!-- zig: examples/zig/structure_more.zig#ifg -->
```zig
var finder = try zchem.functional_groups.Finder.init(allocator);
defer finder.deinit();
const groups = try finder.identify(allocator, &mol);
defer zchem.functional_groups.freeGroups(allocator, groups);
// Each group has its atoms and a SMILES of the group in its carbon
// environment, groups[i].type.
```

`ring_analysis.pucker` and `classify` take coordinates and a ring directly.
`zchem.functional_groups.Table` counts groups over many molecules.

## BRICS and RECAP

`brics` writes the BRICS fragments of each molecule as sorted canonical
SMILES, the dummy atoms labelled with their environment (`[16*]c1ccccc1`).
`--break` writes the molecule with every BRICS bond cut as one SMILES,
`--all-nodes` also the molecule and every intermediate fragment,
`--single-pass` cuts one bond at a time, and `--min-size N` skips cuts that
leave fragments smaller than N atoms.

```console
$ zchem brics drugs.smi
[1*]C(C)=O [16*]c1ccccc1[16*] [3*]O[3*] [6*]C(=O)O	aspirin
Cn1cnc2c1c(=O)n(C)c(=O)n2C	caffeine
[16*]c1ccc([16*])cc1 [8*]CC(C)C [8*][C@H](C)C(=O)O	ibuprofen
[1*]C(C)=O [16*]c1ccc(O)cc1 [5*]N[5*]	paracetamol
C[C@H](N)C(=O)O	alanine
[16*]c1ccccc1O [6*]C(=O)O	salicylic_acid
c1ccccc1	benzene
CCO	ethanol
$ zchem brics --break drugs.smi | head -2
[1*]C(C)=O.[16*]c1ccccc1[16*].[3*]O[3*].[6*]C(=O)O	aspirin
Cn1cnc2c1c(=O)n(C)c(=O)n2C	caffeine
$ echo 'c1ccccc1CC' | zchem brics --single-pass
CCc1ccccc1 [16*]c1ccccc1 [8*]CC
```

<!-- zig: examples/zig/fragments_scaffolds.zig#brics -->
```zig
// The compiled BRICS reactions are built once and reused.
var brics = try zchem.brics.Brics.init(allocator);
defer brics.deinit();

var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer mol.deinit();

const fragments = try brics.decompose(allocator, &mol, .{});
defer zchem.brics.freeSmiles(allocator, fragments);
// fragments: sorted canonical SMILES with labelled dummy atoms
```

`recap` writes the leaves of the RECAP hierarchy (`--all`: every fragment)
with `*` for the cut bonds:

```console
$ zchem recap drugs.smi | head -4
*C(=O)c1ccccc1* *C(C)=O *O *Oc1ccccc1C(*)=O	aspirin
	caffeine
*C(=O)[C@@H](C)c1ccc(cc1)CC(C)C *O	ibuprofen
*C(C)=O *Nc1ccc(O)cc1	paracetamol
$ zchem recap --all drugs.smi | head -2
*C(=O)c1ccccc1* *C(=O)c1ccccc1OC(C)=O *C(C)=O *O *Oc1ccccc1C(*)=O *Oc1ccccc1C(=O)O *c1ccccc1C(=O)O	aspirin
	caffeine
```

<!-- zig: examples/zig/fragments_scaffolds.zig#recap -->
```zig
var recap = try zchem.recap.Recap.init(allocator);
defer recap.deinit();

var mol = try zchem.parseSmiles(allocator, "CC(=O)Nc1ccc(O)cc1", .{});
defer mol.deinit();

var hierarchy = try recap.decompose(allocator, &mol, .{});
defer hierarchy.deinit();
const leaves = try hierarchy.leaves(allocator);
defer zchem.brics.freeSmiles(allocator, leaves);
```

Both compile their reaction patterns in `init`; build a `Brics` or `Recap`
once and use it for every molecule. RDKit equivalent: `BRICS.BRICSDecompose`
(`keepNonLeafNodes` is `--all-nodes`), `BRICS.FindBRICSBonds`,
`BreakBRICSBonds`, `Recap.RecapDecompose`. The fragments agree with RDKit's
on the CCD organic set; see README, "Validation".

## Cut chosen bonds

`zchem.fragment.fragmentOnBonds` is RDKit's `FragmentOnBonds`: it cuts the
bonds you name and puts a dummy atom on each side. There is no command for
it; the CLI cuts by rule (BRICS, RECAP, MMPA, scaffold) instead.

<!-- zig: examples/zig/fragments_scaffolds.zig#on_bonds -->
```zig
var mol = try zchem.parseSmiles(allocator, "CCOC", .{});
defer mol.deinit();

// Bond 1 is the C-O bond of the ethyl group. Atoms keep their indices,
// two dummy atoms are added; by default they are labelled with the
// index of the atom they replace.
var cut = try zchem.fragment.fragmentOnBonds(allocator, &mol, &.{1}, .{});
defer cut.deinit();
```

## Replace a core, keep the side chains

`replace` is RDKit's `ChemTransforms`. QUERY is SMARTS (`--smiles` reads it
as a molecule). `core` removes what the query matches and leaves the side
chains with numbered dummies (`[1*]`, `[2*]`), `sidechains` keeps the match
and replaces the side chains by dummies, `delete` removes every match, and
`substructs` puts `--with SMILES` in its place, one product per match.

```console
$ zchem replace core 'c1ccccc1' fragments_series.smi
[1*]C(=O)NCC.[2*]C	amide_methyl
[1*]C(=O)NCC.[2*]Cl	amide_chloro
[1*]C(=O)NC.[2*]OC	amide_methoxy
[1*]C(=O)NCCO	amide_hydroxyethyl
[1*]CC	unrelated
$ zchem replace sidechains 'c1ccccc1' fragments_series.smi | head -2
[1*]c1ccc([2*])cc1	amide_methyl
[1*]c1ccc([2*])cc1	amide_chloro
$ zchem replace delete 'C(=O)N' fragments_series.smi | head -2
CC.Cc1ccccc1	amide_methyl
CC.Clc1ccccc1	amide_chloro
$ zchem replace substructs --with 'S(=O)(=O)N' 'C(=O)N' fragments_series.smi | head -2
CC.Cc1ccc(cc1)S(N)(=O)=O	amide_methyl
CC.NS(=O)(=O)c1ccc(Cl)cc1	amide_chloro
```

A molecule the core does not match writes nothing for `core` (`echo CCO |
zchem replace core 'c1ccccc1'` prints nothing). Options for `core`:
`--keep-dummies`, `--label-by-index`, `--require-dummy-match`.

<!-- zig: examples/zig/fragments_series.zig#replace_core -->
```zig
var mol = try zchem.parseSmiles(allocator, "Cc1ccc(cc1)C(=O)NCC", .{});
defer mol.deinit();
var core = try zchem.parseSmarts(allocator, "c1ccccc1", .{});
defer core.deinit();

// null when the core does not match
var chains = (try zchem.rgroup.replaceCore(allocator, &mol, &core, .{})).?;
defer chains.deinit();
```

RDKit equivalent: `Chem.ReplaceCore`, `ReplaceSidechains`,
`DeleteSubstructs`, `ReplaceSubstructs`.

## R-group decomposition

`rgd CORE FILE` decomposes the molecules of the file around one core
(SMILES, or SMARTS with `--smarts`, where `[*:n]` marks attachment points).
It writes a header line and, for each molecule, its core and R groups, then
the name; a molecule the core does not match gets empty
fields.

```console
$ zchem rgd 'c1ccccc1C(=O)N' fragments_series.smi
Core	R1	R2	name
[*:1]NC(=O)c1ccc([*:2])cc1	[*:1]CC	[*:2]C	amide_methyl
[*:1]NC(=O)c1ccc([*:2])cc1	[*:1]CC	[*:2]Cl	amide_chloro
[*:1]NC(=O)c1ccc([*:2])cc1	[*:1]C	[*:2]OC	amide_methoxy
[*:1]NC(=O)c1ccc([*:2])cc1	[*:1]CCO	[*:2][H]	amide_hydroxyethyl
			unrelated
$ zchem rgd --smarts 'c1ccc([*:1])cc1C(=O)N[*:2]' fragments_series.smi
Core	R2	R3	name
[*:2]NC(=O)c1ccc([*:3])cc1	[*:2]CC	[*:3]C	amide_methyl
[*:2]NC(=O)c1ccc([*:3])cc1	[*:2]CC	[*:3]Cl	amide_chloro
[*:2]NC(=O)c1ccc([*:3])cc1	[*:2]C	[*:3]OC	amide_methoxy
[*:2]NC(=O)c1ccc([*:3])cc1	[*:2]CCO	[*:3][H]	amide_hydroxyethyl
			unrelated
```

A hydrogen R group is written `[*:2][H]`; a label that is hydrogen in every
molecule is dropped unless `--keep-hydrogen-rgroups`. With
`--only-match-at-rgroups`, substituents are only accepted at the labelled
points of the core.

<!-- zig: examples/zig/fragments_series.zig#decompose -->
```zig
var core_mol = try zchem.parseSmiles(allocator, "c1ccccc1C(=O)N", .{});
defer core_mol.deinit();
var core = try zchem.rgroup_decomp.Core.fromMol(allocator, &core_mol);
defer core.deinit();

var a = try zchem.parseSmiles(allocator, "Cc1ccc(cc1)C(=O)NCC", .{});
defer a.deinit();
var b = try zchem.parseSmiles(allocator, "Clc1ccc(cc1)C(=O)NCC", .{});
defer b.deinit();

var table = try zchem.rgroup_decomp.decompose(allocator, &core, &.{ &a, &b }, .{});
defer table.deinit();
// table.labels are the R numbers; each row has the core and one
// optional SMILES per label; table.unmatched lists input indices.
```

RDKit equivalent: `rdRGroupDecomposition.RGroupDecompose` with its default
strategy and score. Ties are broken by RDKit's match order and may differ;
the README ("Validation") gives the measured agreement.

## Matched molecular pairs

`mmpa` writes one line per way of cutting one to three acyclic single bonds
(RDKit's `rdMMPA.FragmentMol`): the core (empty for a single cut), then the
side chains, with `[*:n]` attachment points, then the name.

```console
$ zchem mmpa drugs.smi | head -5
	[*:1]C.[*:1]C(=O)Oc1ccccc1C(=O)O	aspirin
[*:1]C(=O)O[*:2]	[*:1]C.[*:2]c1ccccc1C(=O)O	aspirin
[*:1]C(=O)Oc1ccccc1[*:2]	[*:1]C.[*:2]C(=O)O	aspirin
	[*:1]OC(C)=O.[*:1]c1ccccc1C(=O)O	aspirin
[*:1]c1ccccc1[*:2]	[*:1]C(=O)O.[*:2]OC(C)=O	aspirin
$ echo 'CCc1ccccc1 x' | zchem mmpa --min-cuts 2 --max-cuts 2
[*:1]C[*:2]	[*:1]C.[*:2]c1ccccc1	x
$ echo 'c1ccccc1OC' | zchem mmpa --pattern '[#6]-!@[#8]'
	[*:1]C.[*:1]Oc1ccccc1
[*:1]O[*:2]	[*:1]C.[*:2]c1ccccc1
	[*:1]OC.[*:1]c1ccccc1
```

<!-- zig: examples/zig/fragments_series.zig#mmpa -->
```zig
var mol = try zchem.parseSmiles(allocator, "c1ccccc1OC", .{});
defer mol.deinit();

// One cut (core empty) up to three cuts; here exactly two.
var result = try zchem.mmpa.fragmentMol(allocator, &mol, .{ .min_cuts = 2, .max_cuts = 2 });
defer result.deinit();
const first = result.items[0]; // .core is null for a single cut
```

## Enumerate stereoisomers

`stereoisomers` writes the stereoisomers of each molecule as sorted
canonical SMILES. By default only unassigned centres and double bonds, and
OR/AND stereo groups, are enumerated; `--all-centres` enumerates assigned
ones too. `--max-isomers N` (default 1024, 0 for no limit) bounds the
output and `--not-unique` keeps duplicates.

```console
$ echo 'CC(O)C(F)C' | zchem stereoisomers
C[C@@H](O)[C@@H](C)F C[C@@H](O)[C@H](C)F C[C@H](O)[C@@H](C)F C[C@H](O)[C@H](C)F
$ echo 'C[C@H](O)C(F)C' | zchem stereoisomers
C[C@H](O)[C@@H](C)F C[C@H](O)[C@H](C)F
$ echo 'C[C@H](O)C(F)C' | zchem stereoisomers --all-centres
C[C@@H](O)[C@@H](C)F C[C@@H](O)[C@H](C)F C[C@H](O)[C@@H](C)F C[C@H](O)[C@H](C)F
$ echo 'C[C@H](O)[C@H](F)C |o1:1,3|' | zchem stereoisomers
C[C@@H](O)[C@H](C)F C[C@H](O)[C@@H](C)F
```

<!-- zig: examples/zig/fragments_enumeration.zig#stereoisomers -->
```zig
var mol = try zchem.parseSmiles(allocator, "CC(O)C(F)C", .{});
defer mol.deinit();

var isomers = try zchem.stereoisomers.enumerate(allocator, &mol, .{});
defer isomers.deinit();
// isomers.mols and isomers.smiles, sorted by SMILES
```

RDKit equivalent: `EnumerateStereoisomers` with `onlyUnassigned`, `unique`
and `maxIsomers`. The isomers do not depend on the atom order; RDKit's
enumeration of cage bridgeheads differs (README, "Validation").

## Resonance structures

`resonance` writes the resonance structures of each molecule, most important
first. The default rules are RDKit's: no charge-separated structure when one
without charge separation exists. Structures that are the same molecule (the two oxygens of a
carboxylate, the two Kekule forms of benzene) are written once, which RDKit
does not do. The flags are those of RDKit's `ResonanceMolSupplier`:
`--allow-incomplete-octets`, `--allow-charge-separation`,
`--unconstrained-cations`, `--unconstrained-anions`, `--max-structs N`.
`--max-steps N` bounds the search itself (2^24 steps by default, a few
seconds): for a few large charged systems it would otherwise run for
minutes or hours, as RDKit's does. A molecule that reaches the limit gets
the structures found so far and a message on standard error.

```console
$ echo 'CC(=O)[O-]' | zchem resonance
CC([O-])=O
$ echo 'CC=CC=CC=O' | zchem resonance
CC=CC=CC=O
$ echo 'CC=CC=CC=O' | zchem resonance --unconstrained-cations
CC=CC=CC=O C[CH+]C=CC=C[O-] CC=C[CH+]C=C[O-]
```

<!-- zig: examples/zig/fragments_enumeration.zig#resonance -->
```zig
var mol = try zchem.parseSmiles(allocator, "CC=CC=CC=O", .{});
defer mol.deinit();

var result = try zchem.resonance.enumerate(allocator, &mol, .{ .unconstrained_cations = true });
defer result.deinit();
// result.smiles: canonical SMILES, most important first
```

RDKit equivalent: `Chem.ResonanceMolSupplier`; `KEKULE_ALL` is not
implemented. See "Resonance structures" in
[docs/rdkit-differences.md](../rdkit-differences.md).

## Reactions

`react REACTION_SMARTS [FILE]` applies a reaction to the molecules of each
line and writes one line per product set, the products joined by `.`.
A reaction with several reactant templates reads that many SMILES per line,
separated by blanks or tabs; the rest of the line is copied after each
product set.

```console
$ echo 'CC(=O)OCC ester' | zchem react '[C:1](=[O:2])[O:3][C:4]>>[C:1](=[O:2])O.[O:3][C:4]'
CC(=O)O.CCO ester
$ zchem react '[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]' reactions_pairs.smi
CC(=O)NCc1ccccc1 acetic_benzylamine
CCNC(=O)c1ccccc1 benzoic_ethylamine
$ echo 'C[C@H](Br)CC' | zchem react '[C@:1][Br]>>[C@@:1]O'
CC[C@@H](C)O
```

Each combination of matches gives a product set, so a symmetric reactant
gives the same set more than once unless `--unique` is given. Products are
sanitized; `--no-sanitize` writes them as the reaction leaves them, and
`--check` only reads the reaction and reports the number of templates and
RDKit-style validation errors and warnings (exit status 1 on errors).

```console
$ echo 'OCC(O)CO glycerol' | zchem react '[CH2:1][OH]>>[CH2:1]Cl'
OCC(O)CCl glycerol
OCC(O)CCl glycerol
$ echo 'OCC(O)CO glycerol' | zchem react --unique '[CH2:1][OH]>>[CH2:1]Cl'
OCC(O)CCl glycerol
$ zchem react --check '[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]'
reactants=2 products=1 agents=0 errors=0 warnings=0
```

<!-- zig: examples/zig/reactions_run.zig#run -->
```zig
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
```

RDKit equivalent: `AllChem.ReactionFromSmarts`, `RunReactants`,
`SanitizeMol` on each product. As in RDKit, `runReactants` does not sanitize the
products; the CLI does. Where RDKit's stereo result depends on atom
order, zchem's does not ("Reactions" in
[docs/rdkit-differences.md](../rdkit-differences.md)).

## Reaction files and tools: `zchem rxn`

`zchem rxn COMMAND` works on reactions rather than molecules; `zchem rxn
--help` lists everything. Reactions are read as reaction SMARTS, one per
line (the text after the first blank is a name), or with `--from
smiles|rxn|rdf`.

| Command | What it does |
|---|---|
| `convert --to smarts\|smiles\|engine\|rxn\|rxn3000\|rdf\|rdf3000` | Write the reaction in another format |
| `reacting-atoms` | Template atoms the reaction changes (RDKit's `GetReactingAtoms`) |
| `roles` | `REACTION<TAB>SMILES`: the templates the molecule matches |
| `has-match` | `REACTION<TAB>QUERY_REACTION`: 1 when the query's templates are found in the reaction's |
| `fp` | Difference fingerprint (`index:value`) or `--structural` bits |
| `enumerate` | Library enumeration |
| `side-chains` | The side chains of every product |
| `extract` | Atom-mapped reaction SMILES: the retro template rdchiral's extractor gives |
| `retro` | `TEMPLATE<TAB>SMILES`: the outcomes of the template, with rdchiral's stereo rules |

```console
$ echo 'CC(=O)O.O>>CC(=O)N' | zchem rxn convert --from smiles --to smarts
[#6]-[#6](=[#8])-[#8].[#8]>>[#6]-[#6](=[#8])-[#7]
$ echo '[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3] amide' | zchem rxn convert --to smiles
[N:3].[O:2]=[C:1]O>>[N:3][C:1]=[O:2]
$ echo '[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3] amide' | zchem rxn reacting-atoms
0,2;0
$ printf '%s\t%s\n' '[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]' 'CCN' | zchem rxn roles
r=1 p=
$ printf '%s\t%s\t%s\n' '[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]' 'CC(=O)O' 'NCc1ccccc1' | zchem rxn side-chains
{[*:1]C.[*:3]Cc1ccccc1}
$ echo '[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3] amide' | zchem rxn fp
367:10 399:-10 497:10 1731:-10
```

`extract` and `retro` follow rdchiral (Coley's template extractor and
`rdchiralRun`): the template of a mapped reaction is written retro,
products first, with rdchiral's generalized atoms and map numbers
renumbered, and `retro` writes the distinct outcomes, tab-separated, with
enantiomers rdchiral would merge merged.

```console
$ echo '[CH3:1][C:2](=[O:3])[OH:4].[NH2:5][CH3:6]>>[CH3:1][C:2](=[O:3])[NH:5][CH3:6]' | zchem rxn extract
[C;D1;H3:1]-[C;H0;D3;+0:2](=[O;D1;H0:3])-[NH;D2;+0:6]-[C;D1;H3:5]>>[C;D1;H3:1]-[C;H0;D3;+0:2](=[O;D1;H0:3])-[OH;D1;+0:4].[C;D1;H3:5]-[NH2;D1;+0:6]
$ printf '%s\t%s\n' '[C:1]-[C;H0;D3;+0:2](=[O;D1;H0:3])-[NH;D2;+0:4]-[C:5]>>[C:1]-[C;H0;D3;+0:2](=[O;D1;H0:3])-[OH;D1;+0].[C:5]-[NH2;D1;+0:4]' 'O=C(N[C@@H](C)c1ccccc1)C1CCCCC1' | zchem rxn retro
C[C@H](N)c1ccccc1.O=C(O)C1CCCCC1
```

`reacting-atoms` writes template atom indices, comma-separated, templates
separated by `;`. `rxn convert` also reads and writes MDL RXN (V2000 and
V3000), RD files and Marvin documents (`--from mrv`, `--to mrv`; a reaction
with a bond query Marvin has no word for, such as `-` in SMARTS, is reported
and left out of the file), reads the reaction steps of ChemDraw documents
(`--from cdxml`), and can move unmapped templates to the agents
(`--remove-unmapped T`), drop agents, or run `SanitizeRxn` (`--sanitize`).
The fingerprints are RDKit's reaction fingerprints, bit-identical to its
defaults.

<!-- zig: examples/zig/reactions_run.zig#io -->
```zig
var rxn = try zchem.reaction_io.parseSmarts(allocator, amide, null);
defer rxn.deinit();

const text = try zchem.reaction_io.writeSmiles(allocator, &rxn, .{});
defer allocator.free(text);
```

## Library enumeration

`rxn enumerate --reaction SMARTS FILE...` takes one file of building blocks
per reactant template (first column SMILES) and writes one line per
product set: the step, the building block indices (from 0, comma-separated)
and the sanitized products, tab-separated. The first list varies slowest.

```console
$ zchem rxn enumerate --reaction '[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]' reactions_acids.smi reactions_amines.smi
0	0,0	CC(=O)NCc1ccccc1
0	0,1	CCNC(C)=O
0	1,0	O=C(NCc1ccccc1)c1ccccc1
0	1,1	CCNC(=O)c1ccccc1
```

The third amine of `reactions_amines.smi` is tertiary and never reacts, so
it contributes nothing.

<!-- zig: examples/zig/reactions_run.zig#library -->
```zig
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
```

RDKit equivalent: `EnumerateLibraryFromReaction`. The `Enumerator` type in
`zchem.reaction_enumerate` gives RDKit's `EnumerateLibrary` strategies
(`cartesian`, `random`, `random_all_bbs`) without materializing every
product.

## Build molecules from fragments

The opposite direction of BRICS and MMPA: join pieces at labelled dummy atoms.

`zchem brics-build` is RDKit's `BRICSBuild` (without shuffling): the first
field of each input line is a fragment with BRICS-labelled dummies (`[4*]CCC`),
and the output is the molecules that can be built from them, one SMILES per
line. `--max-depth N` says how many times an incomplete molecule is extended
(default 3), `--limit N` stops after N molecules, `--partial` also writes
molecules that still have dummies and `--no-uniquify` keeps duplicates.

```console
$ printf '[4*]CCC\n[8*]C(=O)c1ccccc1\n[3*]OC\n' | zchem brics-build --max-depth 1
CCCOC
```

`zchem molzip` is `Chem.molzip`: it joins the fragments of each input line (a
SMILES with several components) at dummies that carry the same label, by atom
map number (`--label mapnum`, the default), isotope or the numbering of
`fragmentOnBonds`. A line that cannot be joined is reported and written with an
empty first field.

```console
$ printf 'c1ccccc1[*:1].[*:1]CC(=O)O phenylacetic\n' | zchem molzip
O=C(O)Cc1ccccc1 phenylacetic
```

`zchem enumerate` is RDKit's `MolEnumerator` for the Molfile features that
stand for several molecules: position variation bonds (`ENDPTS=` with
`ATTACH=ANY`), link nodes (`LINKNODE`, V2000 `M  LIN`) and repeat units (SRU
S-groups, V3000 or V2000). It reads an SD file and writes one SMILES per
molecule, then the record's name and number. `--max N` limits the number per
operation (default 1000). The stereo of the drawing is kept.

```console
$ zchem enumerate position_variation.sdf
COc1ccncc1	methoxypyridine	1
COc1ccccn1	methoxypyridine	1
COc1cccnc1	methoxypyridine	1
$ zchem enumerate --max 2 position_variation.sdf
COc1ccncc1	methoxypyridine	1
COc1ccccn1	methoxypyridine	1
```

With `--smiles` the features come from a CXSMILES block (`LN:`, `m:` and
`Sg:n`), and `zchem convert --cx` writes them back:

```console
$ printf 'C[C@@H](CN)C(=O)O |Sg:n:2:1-2:ht| amine\n' | zchem enumerate --smiles
C[C@@H](CN)C(=O)O	amine	1
C[C@@H](CCN)C(=O)O	amine	1
$ printf 'C[C@@H](CN)C(=O)O |Sg:n:2:1-2:ht| amine\n' | zchem convert --cx
C[C@@H](CN)C(=O)O |Sg:n:2:1-2:ht:1:2:|	amine
```

<!-- zig: examples/zig/structure_more.zig#brics_build -->
```zig
var rules = try zchem.brics_build.Rules.init(allocator);
defer rules.deinit();

var fragments = [_]zchem.Mol{
    try zchem.parseSmiles(allocator, "[4*]CCC", .{}),
    try zchem.parseSmiles(allocator, "[3*]OC", .{}),
};
defer for (&fragments) |*f| f.deinit();

var builder = try zchem.brics_build.Builder.init(allocator, &rules, &fragments, null, .{ .max_depth = 1 });
defer builder.deinit();
var first = (try builder.next()).?; // the caller owns each molecule
defer first.deinit();
```

<!-- zig: examples/zig/structure_more.zig#molzip -->
```zig
// Join two parts at the dummies with the same atom map number.
var left = try zchem.parseSmiles(allocator, "c1ccccc1[*:1]", .{});
defer left.deinit();
var right = try zchem.parseSmiles(allocator, "[*:1]CC(=O)O", .{});
defer right.deinit();
var joined = try zchem.molzip.zip(allocator, &.{ &left, &right }, .{});
defer joined.deinit();
```

`mol_enumerator.enumerate` takes a parsed V3000 record (`molfile.parseRaw`) and
returns the molecules; its result also counts those that could not be
sanitized.
