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
`ScaffoldNetworkParams` (`zchem --help`).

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

## BRICS and RECAP

`brics` writes the BRICS fragments of each molecule as sorted canonical
SMILES, the dummy atoms labelled with their environment (`[16*]c1ccccc1`).
`--break` writes the molecule with every BRICS bond cut as one SMILES,
`--all-nodes` also the molecule and every intermediate fragment,
`--single-pass` cuts one bond at a time, and `--min-size N` skips cuts that
leave fragments smaller than N atoms.

```console
$ zchem brics drugs.smi
[1*]C(C)=O [16*]c1ccccc1[16*] [3*]O[3*] [6*]C(=O)O aspirin
Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine
[16*]c1ccc([16*])cc1 [8*]CC(C)C [8*][C@H](C)C(=O)O ibuprofen
[1*]C(C)=O [16*]c1ccc(O)cc1 [5*]N[5*] paracetamol
C[C@H](N)C(=O)O alanine
[16*]c1ccccc1O [6*]C(=O)O salicylic_acid
c1ccccc1 benzene
CCO ethanol
$ zchem brics --break drugs.smi | head -2
[1*]C(C)=O.[16*]c1ccccc1[16*].[3*]O[3*].[6*]C(=O)O aspirin
Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine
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
*C(=O)c1ccccc1* *C(C)=O *O *Oc1ccccc1C(*)=O aspirin
 caffeine
*C(=O)[C@@H](C)c1ccc(cc1)CC(C)C *O ibuprofen
*C(C)=O *Nc1ccc(O)cc1 paracetamol
$ zchem recap --all drugs.smi | head -2
*C(=O)c1ccccc1* *C(=O)c1ccccc1OC(C)=O *C(C)=O *O *Oc1ccccc1C(*)=O *Oc1ccccc1C(=O)O *c1ccccc1C(=O)O aspirin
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
[1*]C(=O)NCC.[2*]C amide_methyl
[1*]C(=O)NCC.[2*]Cl amide_chloro
[1*]C(=O)NC.[2*]OC amide_methoxy
[1*]C(=O)NCCO amide_hydroxyethyl
[1*]CC unrelated
$ zchem replace sidechains 'c1ccccc1' fragments_series.smi | head -2
[1*]c1ccc([2*])cc1 amide_methyl
[1*]c1ccc([2*])cc1 amide_chloro
$ zchem replace delete 'C(=O)N' fragments_series.smi | head -2
CC.Cc1ccccc1 amide_methyl
CC.Clc1ccccc1 amide_chloro
$ zchem replace substructs --with 'S(=O)(=O)N' 'C(=O)N' fragments_series.smi | head -2
CC.Cc1ccc(cc1)S(N)(=O)=O amide_methyl
CC.NS(=O)(=O)c1ccc(Cl)cc1 amide_chloro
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
the rest of the input line; a molecule the core does not match gets empty
fields.

```console
$ zchem rgd 'c1ccccc1C(=O)N' fragments_series.smi
Core	R1	R2
[*:1]NC(=O)c1ccc([*:2])cc1	[*:1]CC	[*:2]C amide_methyl
[*:1]NC(=O)c1ccc([*:2])cc1	[*:1]CC	[*:2]Cl amide_chloro
[*:1]NC(=O)c1ccc([*:2])cc1	[*:1]C	[*:2]OC amide_methoxy
[*:1]NC(=O)c1ccc([*:2])cc1	[*:1]CCO	[*:2][H] amide_hydroxyethyl
		 unrelated
$ zchem rgd --smarts 'c1ccc([*:1])cc1C(=O)N[*:2]' fragments_series.smi
Core	R2	R3
[*:2]NC(=O)c1ccc([*:3])cc1	[*:2]CC	[*:3]C amide_methyl
[*:2]NC(=O)c1ccc([*:3])cc1	[*:2]CC	[*:3]Cl amide_chloro
[*:2]NC(=O)c1ccc([*:3])cc1	[*:2]C	[*:3]OC amide_methoxy
[*:2]NC(=O)c1ccc([*:3])cc1	[*:2]CCO	[*:3][H] amide_hydroxyethyl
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
side chains, with `[*:n]` attachment points, then the rest of the input line.

```console
$ zchem mmpa drugs.smi | head -5
	[*:1]C.[*:1]C(=O)Oc1ccccc1C(=O)O aspirin
[*:1]C(=O)O[*:2]	[*:1]C.[*:2]c1ccccc1C(=O)O aspirin
[*:1]C(=O)Oc1ccccc1[*:2]	[*:1]C.[*:2]C(=O)O aspirin
	[*:1]OC(C)=O.[*:1]c1ccccc1C(=O)O aspirin
[*:1]c1ccccc1[*:2]	[*:1]C(=O)O.[*:2]OC(C)=O aspirin
$ echo 'CCc1ccccc1 x' | zchem mmpa --min-cuts 2 --max-cuts 2
[*:1]C[*:2]	[*:1]C.[*:2]c1ccccc1 x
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

`reacting-atoms` writes template atom indices, comma-separated, templates
separated by `;`. `rxn convert` also reads and writes MDL RXN (V2000 and
V3000) and RD files, and can move unmapped templates to the agents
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
