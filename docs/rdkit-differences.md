# Differences from RDKit

zchem uses RDKit as its reference and test oracle, but does not copy
behaviour that looks accidental. This file records where the two are known to
disagree and why. Checked against RDKit 2026.09.2.

Ring perception follows RDKit in one point that is easy to trip over: dative
and zero-order bonds do not close rings, so the chelate ring of a metal
complex is not a ring. Ring-based properties (SMARTS `R` and `@`, rotatable
bonds, fingerprints, where cis/trans stereo is possible) therefore agree with
RDKit for coordination compounds.

## Deliberate differences

### Canonical SMILES strings differ

zchem's canonical SMILES is canonical for zchem only. Atom ranking and
traversal follow the same ideas as RDKit (invariants, refinement, tie
breaking) but not the same code, so the strings are not comparable across
toolkits. Compare molecules by canonicalizing both with the same toolkit.

### Lone-pair stereocentres with a ring-closure digit

For a three-coordinate stereocentre without hydrogen (phosphine, sulfonium),
zchem treats the lone pair as the last neighbour, whatever else is written on
the atom. RDKit agrees except when the atom carries exactly one ring-closure
digit and no multiple bond; then it reads the opposite configuration
(`Canon::chiralAtomNeedsTagInversion`). As a result RDKit considers these two
spellings different molecules, although they list the same neighbours in the
same order:

    c1ccc(cc1)[P@@]2CCCC(C2)C
    c1ccc(cc1)[P@@](CC1C)CCC1

zchem reads both the same way. SMILES written by RDKit for such atoms are
therefore read by zchem with the other configuration. Sulfoxides are not
affected (the S=O bond exempts them in RDKit).

RDKit does not make this exception when the fourth position is a hydrogen
(`C[P@H+]1CCC(C)C1` and `C[P@H+](C1)CCC1C` are the same molecule for it), so
it reads a lone pair and a hydrogen in the same place differently. The
Chemical Component Dictionary settles which reading describes the molecule:
for sulfonium and selenonium centres in rings, the configuration zchem reads
from the 3D coordinates is the one it reads from the OpenEye SMILES of the
component (all 10 components where the digit is on the centre and the two
can be compared), and the opposite of what it reads from most CACTVS SMILES
(11 of 15). Without a digit on the centre all three agree. So OpenEye writes the reading zchem uses, and RDKit
and usually CACTVS the other.

Because readers disagree, zchem does not write the construct: the SMILES
writer arranges the ring closures so that such a centre carries no digit
(`C[S@+](C1)CCC1C`, not `C[S@+]1CCC(C)C1`). Its output is then read the same
way by both camps: with it, RDKit derives the InChI stored in the CCD for all
11 sulfonium and selenonium components where it did not before. Where two
such centres share a neighbour or a small ring, one of them can still end up
with a digit; among the CCD components that happens in two (FSO and the
metal cluster 82N).

`scripts/compare_rdkit.py` counts inputs that RDKit reads differently for
this reason as `lonepair`: 28 of the OpenEye SMILES of the CCD and 33 of the
CACTVS ones.

The other direction needs the caller's help. RDKit's writer does put a digit
on such centres, and in its own reading, so by default zchem reads those
strings with the opposite configuration from the one RDKit meant. A caller
who knows that a SMILES was written by RDKit can say so:
`ParseOptions.smiles_dialect = .rdkit` in the library, `--smiles-dialect
rdkit` on the command line. The reader then applies RDKit's extra inversion
to exactly the atoms RDKit applies it to, judged on the SMILES as written:

- the atom has a tetrahedral mark (`@`, `@@`, `@TH1`, `@TH2`),
- it has three neighbours, counting a hydrogen written as an atom (`[H]`),
- its bracket hydrogen count is not 1,
- it carries exactly one ring-closure digit, opening or closing,
- none of its bonds is double, triple, quadruple or aromatic.

Nothing else changes; in particular the hydrogen case stays as it is in
RDKit, read like OpenSMILES. The option is off by default and the writer
does not have one: zchem's output avoids the digit and reads the same in
both dialects (with the two exceptions named above).
`scripts/compare_smiles_dialect.py` checks the option on SMILES RDKit writes
for the molecules of a file, canonical and in random atom orders: RDKit
reads zchem's output back and its InChI must be that of the molecule RDKit
wrote, as must RDKit's canonical SMILES. Of the 147,804 strings RDKit
writes for the OpenEye set of the CCD (three per molecule), 71 have such a
centre. Without the option all 71 come back as another molecule by RDKit's
canonical SMILES and 27 by InChI (the rest are amine nitrogens in ring
systems, which InChI does not treat as stereocentres), and each of them
matches once the lone-pair centres are inverted; with the option none
differs. For the CACTVS set the numbers are 87 and 36, and again none with
the option. (Ten more strings of that set differ in both dialects: an
iron-sulfur cluster with marks on the iron atoms, and three adamantanes
substituted at two opposite CH2 positions, see below.)

An adamantane with different substituents at positions 2 and 6
(`C[C@]1(F)C2CC3CC1CC(C2)[C@H]3O`) is chiral in the way an allene is, and so
is a 2,6-disubstituted spiro[3.3]heptane. Marks on the two substituted atoms
alone do not say which enantiomer is meant: that takes the hand of the cage
itself, a mark on a bridgehead (or on the spiro atom). RDKit writes only
the two marks and, of the four ways of setting them, tells apart only the
two settings of one of the atoms; InChI gives all four the same string. zchem
drops marks that do not determine anything, so RDKit's SMILES for these
comes back without stereo. Read from 3D coordinates, where the bridgeheads
get their marks, zchem writes the two enantiomers as two SMILES and reads
each back unchanged.

### Allenes

RDKit has no allene stereo: `CC=[C@]=CC` reads as `CC=C=CC`, from SMILES,
Molfiles and 3D coordinates alike, and its CIP labeler has no rule for
allenes. zchem keeps the mark on the middle atom of an allene, or of a
longer cumulene with an even number of double bonds (`CC=C=[C@@]=C=CC`),
reading it as OpenSMILES describes and CDK implements it: the four
substituents of the two terminals in the order they appear in the string,
a terminal's implicit hydrogen at the place of the terminal itself, then
`@` or `@@` as for a tetrahedral centre with those four neighbours
(`allene.zig`). The mark is kept when each terminal has two different
substituents (ring substituents are judged by inverting the mark, as for
ring stereo at a tetrahedral centre: `CC=[C@]=C1C[C@H](C)C1` keeps both
marks, `CC=[C@]=C1CC(C)C1` neither) and no cumulated bond is in a ring of
fewer than eight atoms. The writer, the canonical ranking, Molfiles (a wedge
on a substituent bond of a terminal, narrow end at the terminal, as CDK and
ChemDraw draw it; or 3D coordinates), CXSMILES coordinates and `zchem embed`
(a chiral-volume constraint on the four substituents and, during the force
field minimization, a torsion restraint that keeps the terminals at right
angles, since neither UFF nor MMFF has a term for that) all handle it.

The mark is relative to the bond lists of the terminals, so code that
changes a terminal's substituents expresses it again for the result
(`allene.carryMarks`, `allene.carriedTag`): hydrogen removal and addition,
reaction products (and through them the normalizer, BRICS and RECAP),
`fragmentOnBonds`, scaffolds, the R-group and MMP tools. A dummy atom at a
cut, a hydrogen left by a removed substituent, or a template atom that
replaces one takes the place of what it replaces; a terminal has no other
place for it. The mark is dropped only when a terminal keeps neither of its
substituents and nothing says which new one stands for which old one (a
reaction template that replaces both).

So for an allene with a mark zchem's canonical SMILES carries `[C@]` or
`[C@@]` where RDKit's has none; RDKit reads zchem's output back as the same
graph. A 3D structure of an allene, like that of a tetrahedral centre, always
shows a configuration, and zchem reads it from there. `zchem cip` gives an
allene no label, as RDKit's labeler does not. RDKit's legacy CIP code and
the fingerprints with chirality ignore the mark, as before.

From the 3D coordinates of the CCD (`zchem ccd`, `scripts/compare_ccd.py`)
ten components get an allene mark (A1EAB, A1EB1, A1EB4, A1L1F, A1L1G,
A1L6D, A86, NEX, PID, UIX: carotenoid allenes and one small amide). Their
category in `compare_ccd.py` does not change. Where the InChI library's own
reading of the ideal coordinates could be had (seven of them, through RDKit),
it equals zchem's; for five (A1EAB, A1EB1, A1EB4, A1L6D, UIX) that is the
opposite of the allene configuration in the stored InChI, which the model
coordinates of A1EAB and A1EB1 agree with instead.

`scripts/compare_stereo_extended.py --parts allene` checks this on generated
allenes and cumulenes: several hand-derived layouts of each configuration,
zchem's shuffled output, the chiral volume of the substituents in the
embedded 3D structure against RDKit's reading of a tetrahedral `@`, InChI
of that structure, and 2D and 3D Molfile round trips.

### Atropisomers

zchem reads, keeps and writes RDKit's atropisomer marks
(`STEREOATROPCW` / `STEREOATROPCCW`, `Code/GraphMol/Atropisomers.cpp`) as
`Bond.atrop` (`atrop.zig`). RDKit refers the mark to the lowest-numbered
neighbour of each end; zchem to the first neighbour in each end's bond
list, as for chiral tags, so that it survives renumbering. `cw` is a
positive dihedral angle between the two references, which is RDKit's CW.

Reading follows RDKit: only a single bond next to a wedge or hash whose
narrow end is at one of its atoms is a candidate (a Molfile, or CXSMILES
`wU:`/`wD:`); in 2D the wedged substituents are lifted out of the plane,
in 3D the geometry decides and the wedge is only a marker, and in CXSMILES
without coordinates RDKit's convention for wedges without a drawing
(`getBondDirForAtropisomerNoConf`: the bond's first atom below, the
lower-numbered substituent on the left) applies. A 3D structure without
wedges gives no atropisomer, unlike a tetrahedral centre, whose geometry
zchem always reads: every ortho-substituted biaryl of a 3D file would
otherwise get a mark. `stereo.cleanup` keeps a mark on a single bond
between two sp2 atoms (a conjugated nitrogen with a lone pair counts, as
RDKit's hybridization makes it SP2) with one or two substituents per end,
outside rings smaller than eight atoms (RDKit's rule), and:

- Deliberately not RDKit: only when on each end the two substituents are
  in different symmetry classes. RDKit has no such check and keeps a mark
  on 2,6-dimethylphenyl or on a succinimide nitrogen, where turning the
  end by 180 degrees gives the same molecule; the mark could then be read
  either way and canonical output would depend on atom order. Ring ties
  are not examined further (a mark that is real only relative to another
  axis through a symmetric ring is dropped too).
- zchem requires the narrow end of a wedge to be at the end it describes;
  RDKit's `getBondDir` takes a wedge on a substituent bond whatever its
  direction, so a wedge RDKit writes on a ring bond for one axis of a
  terphenyl also changes its reading of the other.

The canonical ranking takes the mark relative to the higher-ranked
substituent of each end, as for a double bond, so the two atropisomers get
different canonical CXSMILES and each is independent of atom order. Plain
SMILES cannot carry the mark. Writers: Molfiles, MRV files, the Mol
blocks of RXN files and drawings (`zchem depict`, `svg.zig`) get one wedge
per marked bond (chosen and read back on the drawing in 2D, a marker in
3D), on a single bond of the Kekule structure; CXSMILES gets `wU:`/`wD:`
fields, for the drawing or geometry when there are coordinates and by
RDKit's convention without; MolInterchange JSON writes `atrop_cw` or
`atrop_ccw` relative to the lowest-numbered neighbours, as RDKit does, and
reads them back. In canonical CXSMILES ties between equally good wedge
positions are broken by the written atom order, so the text does not
depend on the input order. CXSMILES bond numbers are
in parse order (a ring bond at its closing digit), which is what RDKit
2026.09.2 writes and reads (`_cxsmilesBondIdx`), although its `Mol` numbers
ring-closure bonds last. A wedge is kept off an end where it would also
make another single bond between two unsaturated atoms (the C-N bond of an
anilide) a candidate for RDKit. RDKit's own CXSMILES without coordinates
refers the marks to the molecule's atom numbers rather than the order it
writes, so its text means the right atropisomer only for some atom orders;
zchem reads each text as RDKit reads it. That convention draws the bond's
begin atom below, and RDKit begins a ring-closure bond at the closing
atom unless a bond order is written at the opening digit (`C1CC1` and
`C1CC-1` begin at atom 2, `C-1CC1` at atom 0); an axis inside a ring
(a bridged biphenyl, `c1ccc2c(c1)CCCCCc1cccc-2c1 |wU:3.2|`) can be written
as such a closure. zchem reads and writes those closures as RDKit begins
them (`smiles_parser.Options.closing_begins`, `OutBond.closing_begins`);
before, it took the lower-numbered atom as the begin atom and read every
RDKit text of that scaffold as the other atropisomer. Serialized molecules
keep the marks behind flag 64.

`zchem embed` gives a marked bond its configuration in three ways. RDKit's
ETKDG adds a chiral volume over the substituents of both ends to distance
geometry (`Embedder.cpp`, "now do atropisomers", bounds 1 to 100); zchem
does that only for a bond in a ring (eight atoms or more), which cannot
be turned. Deliberately not RDKit: a bond outside rings gets no volume,
and one side of it is turned by 180 degrees when distance geometry gave
the other atropisomer. With the volume, the two ends are pulled through
the plane, and the conformer ends up nearly flat (2 to 17 degrees between
the references) a good part of the time; the turned one is as twisted as
the one distance geometry found. During the UFF or MMFF optimization a
flat-bottomed torsion restraint keeps the dihedral of the references
between 30 and 150 degrees on its side: UFF's conjugation term flattens a
hindered biaryl now and then (a 2,6-disubstituted biaryl ended at 3
degrees), on a bond that flat RDKit's reading of the 3D structure
(lowest-numbered references) and zchem's (bond-list references) can
disagree. A conformer whose references are less than 15 degrees from the
plane is rejected like one with the wrong configuration. On RDKit's
atropisomer test files plus the generated biaryls (117 marked molecules,
seeds 1 to 10) this took the attempts from 1,548 to 1,416, the conformers
rejected for their stereo from 370 to 192, and the conformers RDKit reads
as the other atropisomer from 2 (both flattened by UFF) to 0
(`compare_stereo_extended.py --parts atrop` counts `embed_files_attempts`
and `embed_attempts` for one seed). A molecule without marks embeds as
before.

RDKit's 3D Mol block of a terphenyl keeps only one of its two marks
(`rdkit_self` of the generated `Cc1cccc(F)c1-c1c(Cl)cccc1-c1c(C)cccc1F`).
That is RDKit's writer: `WedgeBondFromAtropisomerOneBond3d` turns every
candidate bond so that it starts at the axis atom while looking for one to
wedge, a bond already wedged for another axis included. The ring bond of
the middle ring between the two axis atoms is the first axis's wedge; for
the second axis it is turned round, found to be wedged already ("Wedge or
hash bond found on atropisomer where not expected") and no wedge of its
own is written. The block has one wedge, now starting at the second
axis's atom, and in 3D a wedge only says which bond to read from the
geometry, so RDKit reads the second axis alone. The 2D writer turns only
the bond it picks and keeps both. zchem writes one wedge per axis and
reads both back; nothing to match.

The mark is relative to the bond lists of the bond's two atoms, so code
that changes the substituents of an end expresses it again for the result
(`atrop.carryMarks`, `atrop.carriedMark`), as for allenes: hydrogen
removal, `fragmentOnBonds`, scaffolds, the R-group and MMP tools (`extract`,
`replaceSubstructs`, `deleteSubstructs`), standardization (bond removal of
the metal disconnector, components), abbreviations, molzip, the side
chains of a reaction product, reaction templates split into fragments,
and reaction products (and through them the normalizer, BRICS and RECAP).
On each end the image of the reference substituent decides; when it is
gone, a dummy at a cut, a hydrogen or a template atom takes its place and
the other substituent decides. The mark is dropped only when an end keeps
neither substituent. Deliberately not RDKit for reactions: RDKit copies the
mark of a reactant bond to the product as it is, although it refers to the
lowest-numbered neighbours and the product numbers the atoms differently
(template atoms first), so its product can carry the other atropisomer.
So do the molecular hashes (`molhash.zig`) that remove atoms or cut bonds
(Murcko scaffolds, the regioisomer hash), a dummy taking the place of a cut
substituent; the hashes that turn an aryl into radicals with single bonds
(mesomer, the v1 tautomer and protomer hashes, redox pair) judge the ends
by the conjugation of the molecule they started from, so the mark stays,
as in RDKit, which copies the mark and checks nothing. `zchem standardize
--no-stereo` (`removeStereo`) and the registration hash's no-stereo layer
clear it, as RDKit's `RemoveStereochemistry` does.
`compare_molhash.py --parts atrop` compares the hashes with CXSMILES of
the 116 molecules of RDKit's atropisomer test files. Apart from the
counted classes, `differ` lists only `AtropManyChiralsEnhanced` (its OR and
AND groups written inverted, 2 for ElementGraph and the mesomer family),
the glutarimide of `atropWedgeTest` (the mesomer family; zchem's symmetry
rule on the imide end) and three sulfinamides whose sulfur mark the
regioisomer hash inverts in RDKit and not in zchem (no atropisomer; the
CCD comparison counts such cases as `rd_order`). `symmetric` (28 Murcko,
21 extended Murcko) are marks zchem drops because the scaffold lost what
told an end's two substituents apart; RDKit keeps a mark even on an
unsubstituted biphenyl scaffold. `rd_text` (30 Murcko, 30 regioisomer,
8 v2 tautomer hashes, 2 canonical SMILES) are hashes whose RDKit text
means the other atropisomer in other atom orders: the bridged biphenyls,
where RDKit's writer without coordinates gives the axis as a ring closure
and refers the mark to its atom numbers. On those zchem's hash agrees with
RDKit's own molecule: RDKit's in-place removal of the substituents, drawn
in 2D, has the M/P of zchem's hash and not of RDKit's hash text.

`zchem cip` labels atropisomers M/P (`AtropisomerBond`), and the M/P of an atropisomer serves as an
auxiliary descriptor for the other units (rules 4a to 5), as in RDKit. As
there, the digraph of an atropisomer expands the multiple bonds of its
root like those of any other atom (`d_atropisomerMode`): a tetrahedral
centre's `>S=O` stays three-ligand, but an aryl end's ortho carbons are
told apart by the duplicate of the focus that the Kekule double bond back
to it gives (RP-6306, ZM374979 and `atropWedgeError.mol` of RDKit's test
files depend on it). All CIP labels of the 116 molecules of those files
agree with RDKit's labeler.

Atropisomer bonds can be members of enhanced stereo groups, as in RDKit
(`StereoGroup` bonds). zchem keeps groups as atom lists: an atom of a group
at either end of a marked bond puts the bond in the group, which is how
RDKit reads the atoms of CXSMILES groups and V3000 collections
(`cleanupAtropisomerStereoGroups`). `stereo.cleanup` keeps such atoms in
their group and adds the other end of the bond, so a group lists a bond
the same way whichever end it was read with, and the writers (CXSMILES,
Molfile V3000, MRV, JSON) list both atoms; RDKit reads either. Inverting a
group (the canonical CXSMILES of OR and AND groups, stereoisomer
enumeration) inverts its atropisomer bonds with its centres. RDKit's own
writer lists only the atom at the wedge.

`scripts/compare_stereo_extended.py --parts atrop` checks this on RDKit's
atropisomer test files (`Code/GraphMol/FileParsers/test_data/atropisomers`
of Release_2026_09_2, extracted to `work/atrop_data/atropisomers`) and on
generated biaryls, N-aryl amides and imides in both configurations: zchem's
Mol block and CXSMILES with coordinates, and its canonical CXSMILES of
RDKit's text without coordinates in four atom orders, read back by RDKit,
must give the atropisomer of RDKit's reading of the input; zchem's output
must not depend on the atom order; symmetric cases get no mark; the two
configurations stay distinct; `zchem embed` gives a conformer RDKit reads
as the input's atropisomer; `zchem cip` against RDKit's labeler.

### Bond directions on ring-closure digits

A `/` or `\` may be written before a ring-closure digit at the opening atom,
at the closing atom, or at both. zchem reads the mark at the opening atom as
written (opening atom to closing atom); a mark at the closing atom alone is
read from the closing atom, i.e. reversed. When both are present the opening
one is used.

RDKit uses the closing one when both are present. CACTVS writes the same
symbol at both ends, meaning the direction seen from the opening atom, so
RDKit reads such SMILES with the double bond inverted:

    FC(F)(F)c1cccc(\C=C\2SC(=O)NC\2=O)c1    CCD component 0FS, CACTVS

The InChI stored in the CCD for this component has `/b8-5-`; RDKit derives
`/b8-5+` from the SMILES above, zchem derives `/b8-5-`. Over the whole CCD
(`scripts/compare_ccd_inchi.py`, CACTVS SMILES, 46,478 components compared)
there are 193 components where only zchem's reading matches the stored InChI
and none where only RDKit's does.

### Ring stereo is canonicalized exactly

When a stereocentre has two equivalent ring neighbours (cis/trans ring
substitution, spiro atoms), zchem explores every way of breaking the symmetry
and keeps the smallest result, so equivalent spellings always give one
canonical SMILES. It also uses that machinery to decide whether a mark means
anything: a mark is dropped if inverting it never changes the molecule,
whatever the other doubtful marks are set to. (Inverting it once is not
enough: in r-1,c-3,t-5-cyclohexanetriol either cis centre can be inverted
without changing the molecule, yet without both marks the all-cis isomer
could not be told apart.)

RDKit uses heuristics here. Known consequences:

- RDKit's randomized SMILES can describe the enantiomer for all-ring-stereo
  molecules such as hexachlorocyclohexane isomers (InChI confirms the change).
- RDKit keeps a redundant mark in some dispiro compounds; zchem and InChI
  agree on the smaller set. In the cyclic peroxides of antimalarial series
  (1,2,4-trioxolanes such as arterolane and artefenomel, 1,2,4,5-tetraoxanes,
  1,2,4-trioxepanes, spiro to an adamantane or a cyclohexane) InChI keeps
  the mark too: the spiro carbon on the adamantane side (or on a
  4-piperidine) has two neighbours that the peroxide ring's mirror plane
  exchanges, so its mark says nothing, and RDKit's own canonical SMILES and
  InChI are the same for both settings of it. zchem drops it; RDKit writes
  it, so `compare_rdkit.py` counts such a molecule in `rt` and `inchi`.
- RDKit drops cis/trans marks on exocyclic double bonds whose ring end has two
  equivalent neighbours, e.g. `C/C=C1/CC/C(=C/C)CC1`. zchem keeps them: the
  two isomers are different molecules.
- RDKit (legacy and new perception) and InChI drop the mark of a spiro atom
  that joins two identical rings when each ring has different atoms on the
  two sides of the spiro atom, e.g. 1,7-dioxaspiro[5.5]undecane (olean,
  `C1CC[C@]2(CCCCO2)OC1`). It is a stereocentre: the two spiro rings are
  perpendicular and each has its oxygen on one side, so the molecule has no
  mirror plane (the enantiomers of olean are known natural products), and
  the two 3D structures zchem embeds for `@` and `@@` are mirror images that
  no rotation or atom renumbering superimposes (best RMSD 1.42 A, 0.00 A
  after a reflection). zchem keeps the mark; RDKit's canonical SMILES of
  both enantiomers is the same.

### Cage bridgeheads

The two bridgeheads of a small bicycle cannot be inverted one at a time.
In norbornane, adamantane, a tropane or cubane each bridgehead points out
of the cage, and the configuration of one fixes the others: the marks on
all the bridgeheads of such a cage have two possible settings, the cage
and its mirror image, not two to the power of their number. A test that
inverts one mark at a time cannot see that (the other settings describe no
molecule, but each looks like a different one), so zchem collects these
constraints first (`src/cage_locks.zig`): two rings sharing one path of
bonds form a bicycle, and its two ends are locked when every ring of it has
at most eight atoms (in/out isomers need larger rings), or when two rings
fused at a bond both have at most four. For the out-out arrangement the
three bridges turn one way seen from the outside of one bridgehead and the
other way from the other; for fused rings this is the cis fusion. The
constraints chain through shared bridgeheads into one component per cage.
Not every such bicycle is a pair of rings of the ring set: in
hexaazaisowurtzitane (the cage of CL-20) the bridgeheads C3 and C9 are
joined by the six-membered ring and by a path of five bonds outside it, a
bicycle with two rings of eight atoms that are sums of smaller rings and
so in no ring set. Without it the two halves of the cage were separate
components, and marks read from 3D coordinates stayed (two canonical
SMILES for one molecule, and a second "stereoisomer" no cage can have).
So each ring is also paired with the shortest path between two of its
atoms that runs outside it, under the same size rule.

`stereo.cleanup` then inverts the marks of a component together, with the
bridgeheads the given marks leave out filled in for the test: when that
gives the same molecule, the cage is achiral and the marks on it say
nothing, so they all go. A chiral cage (an adamantane with different
substituents at 2 and 6) keeps them. Marks that contradict the constraints
(no cage could have them all) are left alone, judged one by one as before.
Of 20,629 CCD molecules with a bridgehead that RDKit embeds, read back from
the 3D coordinates, one has such marks: RDKit's conformer of A1AW3 has an
inward-pointing bridgehead hydrogen in a bicyclo[3.3.1]nonane.

A molecule with an OR or AND stereo group is judged mark by mark, as
before, cages and all. Such a group stands for two settings of its
members, and the canonical CXSMILES writer writes whichever gives the
smaller text; the cage test only sees the setting written. With a
bridgehead in the group, the other setting inverts some of the cage's
bridgeheads and not the others, which no cage can do, and even with the
group elsewhere (the imide hydrogens next to a hexachloronorbornene cage)
the cage can mean nothing in one setting and something in the other. The
result then depended on the setting written, and so on the atom order
(`compare_cxsmiles.py` found three such molecules, `self` 3).

Consequences:

- Marks on the bridgeheads of an achiral cage are dropped where the rest
  of the molecule does not tell the cage's two faces apart: a tropane or a
  2-substituted adamantane whose substituted carbon has no mark (endo or
  exo not given), memantine, 3,8-diazabicyclo[3.2.1]octanes. RDKit and
  InChI keep them (InChI writes the bridgeheads as defined and the
  substituted carbon as undefined). `compare_rdkit.py` counts these as
  `cage` (139 on the OpenEye set): the round trip matches once the marks
  on the locked bridgeheads of the input are removed. The counts of the
  other comparisons below predate the ear rule above, which added three
  (two chlordecones, 27E and A1AQV, and A1BD9, a tetramethyl cage) to
  `compare_rdkit.py`'s 136; they count the same class apart: `compare_molfile.py` `cage`
  (136 of the 2D blocks; 7 of the 3D ones, where every bridgehead was read
  from the geometry), `compare_cxsmiles.py` `cage` (11 without
  coordinates, 11 in 2D and 1 in 3D: the molecules whose random groups are all
  absolute; with an OR or AND group the marks stay), `compare_inchi.py`
  `cage` (134) and `only_rdkit_cage` (44 components whose stored InChI,
  computed from the model, keeps the bridgeheads), `compare_cip.py`
  `rdkit_only_cage` (276 units; `rdkit_only` 0). Every molecule so counted was checked
  independently: some automorphism of the constitution keeps every other
  mark and inverts all the dropped ones together, so the dropped marks say
  nothing in RDKit's and InChI's own model either once they are taken
  as one cage.
- Every other comparison that sees stereo marks either gives RDKit (or the
  other tool) the input without those marks, or counts the results that
  agree with it in a `cage` column. `compare_rdkit.cage_input_texts` writes
  that input from the original text with the marks taken out, every atom
  in its place: RDKit's chiral fingerprints and legacy stereocentre counts
  depend on the atom order, and a renumbered molecule keeps stale stereo
  flags. On the OpenEye set: `compare_descriptor_list.py` `cage` (87
  `NumAtomStereoCenters`, 112 `NumUnspecifiedAtomStereoCenters`, 2 `SPS`),
  the `compare_descriptors.py` stereocentre and chiral fingerprint columns (see
  "Fingerprints with chirality"), `compare_features.py` `sa_score_cage`
  (87), `compare_scaffold.py` `cage` (175 Murcko scaffolds),
  `compare_fingerprints.py` `cage` (129 MHFP and SECFP),
  `compare_fingerprints_extra.py` `cage` (MAP4 129, chiral Morgan 112,
  chiral atom pairs 122 and torsions 105 with atom subsets),
  `compare_writers.py` `abbrev_cage` and `linkers_cage` (36 each),
  `compare_smiles_dialect.py` `cage` (408 strings), `compare_depict.py`
  `rdkit_inchi_cage` (136). `compare_rgroups.py`, `compare_substruct.py`
  (with `--chirality`) and `compare_protonation_selfies.py` give both
  sides the molecule without the marks. Informational only: in the CCD
  part of `compare_cip.py` the components whose descriptor counts match the
  atom tables go from 45,473 to 45,370 (the tables label the bridgeheads),
  and the systematic names from 10,638 to 10,634 (ACDLabs) and 17,337 to
  17,250 (OpenEye) of the names with as many descriptors as the SMILES
  has marks; `compare_property_models.py` `sps` is 0 of 5,000 (it was 70 before
  the cage change and 80 after, until `SPS` followed RDKit's new stereo
  perception), and the Boettcher classes shift between `rank`
  and `s+rank` for seven molecules with the same totals.
- `compare_standardize.py` leaves out molecules whose plain round trip
  already differs, so these now drop out of it: 49,094 CCD molecules
  compared instead of 49,230, 36,561 salts instead of 36,726. Tautomer
  ties grow by 11 (CCD; norbornane imides and oxanorbornanes whose
  tautomer loses the marks that made the bridgeheads mean something, so
  zchem's tie-break by stereo marks counts fewer). The `self` entries
  that change between that run and one of `main` are all order
  dependences `main`'s binary has as well (a titanium citrate, two
  geldanamycins, a bilin, a tungsten pterin, tautomer enumerations that
  stop at a limit); which of them a run shows depends on the shuffles, and
  those shift with the lines left out.
- A drawn double bond next to such a cage: ZQH, a 2-alkylidene adamantane
  whose double bond RDKit writes as "either" in its Mol block. With the
  bridgehead marks gone the double bond has no stereo in zchem's reading
  (its two ring neighbours are equivalent), so zchem writes it without
  the flag, and the InChI library reads a cis/trans configuration from
  the drawing (`compare_molfile.py` `cage_inchi`, 1 in 2D).
- Read from 3D coordinates, where every bridgehead gets a mark, an achiral
  cage now gives the same canonical SMILES as the unmarked SMILES: of the
  20,629 molecules above, the canonical SMILES from the 3D block and from
  the CCD SMILES differ for 1,074 instead of 1,234 (none newly), the rest
  being centres the CCD SMILES leaves unspecified and RDKit's embedding
  sets.
- `stereoisomers` sets the unmarked bridgeheads of a cage as one element
  with two settings, and sets them to match where the cage already has a
  mark (see "Fragmentation and stereoisomers").

### Values of RDKit's atom and bond getters

`rdkit_props.zig` (`zchem graph atoms`) gives what RDKit's `GetAtomicNum`,
`GetTotalDegree`, `GetFormalCharge`, `GetChiralTag`, `GetTotalNumHs`,
`GetHybridization`, `GetIsAromatic`, `GetMass`, `GetBondType`,
`GetIsConjugated`, `IsInRing` and `GetStereo` report on the molecule
`MolFromSmiles` builds, with RDKit's enum numbers.
`scripts/compare_rdkit_props.py` compares them value by value.

RDKit stores a tetrahedral tag relative to the atom's bonds in the order its
SMILES reader numbers them: the bonds as written, then the ring closures,
which `SmilesParseOps::CloseMolRings` makes after the whole string is read,
by ring number and, for a number used again, from left to right. zchem
makes a ring-closure bond where the ring closes. The two orders differ when
rings close in another order than their numbers (`O[C@@]21CCCC[C@@H]2CCC1`:
zchem's bond list of atom 1 has the ring-2 bond before the ring-1 bond,
RDKit's the other way round, so the same configuration has the opposite
tag). `ParseOptions.rdkit_bond_order` gives RDKit's index of every bond,
and `rdkit_props.chiralTag` the tag relative to it. (Before, the rdchiral
template extractor ordered ring closures by where they close, and wrote `@@`
where rdchiral writes `@` for such atoms.)

On the OpenEye SMILES of the CCD (49,150 molecules of non-metals, 889 with
a metal) and 20,000 ChEMBL molecules, read with `--smiles-dialect rdkit`,
every value agrees except:

- Chiral tags of bridgeheads of an achiral cage, which zchem drops ("Cage
  bridgeheads"; 141 CCD molecules, 1 of them with a metal, and 8 ChEMBL),
  and marks RDKit's own canonical SMILES ignores (4 ChEMBL molecules: the
  spiro[3.3]heptanes of "Lone-pair stereocentres with a ring-closure digit"
  and a cyclic peroxide of "Ring stereo is canonicalized exactly").
- A nitrogen made four-coordinate by a dative bond to a metal keeps its mark
  in zchem: the bond holds the lone pair, so the nitrogen cannot invert.
  RDKit 2026.09.2's `MolFromSmiles` drops the mark (`C[N@@](CC)(CCC)->[Cu]`
  and `CC[N@@H](CCC)[Cu+2]` come out unmarked), treating the atom like a
  three-coordinate amine; 3 CCD molecules (a copper cyclam, two iron
  complexes).
- Bonds to metals that one toolkit makes dative and the other leaves single
  ("Dative bonds to metals are assigned until the valence fits"; 12 CCD
  molecules), and with them ring membership, since a dative bond closes no
  ring (9 of those).
- A cobalt complex of a phthalocyanine-like macrocycle written with aromatic
  atoms and direction marks (A1L9L): RDKit keeps four E/Z labels on the
  Kekule C=N bonds of the macrocycle; zchem keeps no cis/trans mark there.
  RDKit's own InChI of the molecule has no double-bond layer, and without
  the metal RDKit perceives the macrocycle as aromatic (see "Molfile:
  cis/trans labels RDKit keeps but does not write").

With the default dialect the tags of lone-pair centres with one ring-closure
digit are RDKit's inverted ("Lone-pair stereocentres with a ring-closure
digit"; `chiral_tag_opensmiles`, 174 CCD and 14 ChEMBL molecules).

The marks themselves are a deliberate difference, but a model trained on
RDKit's features needs RDKit's. `ParseOptions.rdkit_chiral_tags` (`zchem
graph atoms --rdkit-marks`) gives them without changing the molecule
returned: on a copy of the molecule with its marks as read (sanitized,
before `stereo.cleanup`), `legacy_cip.cleanupLikeRdkit` does what
`MolFromSmiles` does in Release_2026_09_2 with legacy stereo perception,
the default: `cleanupChirality` (no tetrahedral mark on an atom that is not
SP3, with the hybridization perceived while the mark is there), then
`legacyStereoPerception` with `cleanIt`, which keeps a mark when the atom
gets a legacy CIP label (`isAtomPotentialChiralCenter`, all neighbours of
different rank, ranks refined with the labels found) or is paired with
another marked ring stereo candidate by `findChiralAtomSpecialCases`.
`ParseOptions.rdkit_hybridizations` gives the hybridization from the marks
as read, including marks zchem's reader cannot read (`[S@@H2]`, five
places), which RDKit's hybridization sees: a marked four-coordinate atom is
SP3 even where the mark goes later.

With both, every chiral tag and hybridization agrees on the ChEMBL 37 subset
of the benchmarks (1,000,000 molecules), 20,000 ChEMBL molecules and the
CCD, also with random `@`/`@@` on half the atoms of 20,000 molecules of each
(`--stress marks`, three variants each: 551 tags in 308 ChEMBL molecules and
348 + 154 tags in 228 CCD molecules differ with zchem's own marks) and in
RDKit's randomized atom orders (`--stress order`). One kind is left: a mark
on an atom with five places, one of them a dative bond it donates (a carbon
of a cyclopentadienyl bound to iridium, `[C@H]->[Ir]` with three more
bonds). zchem's reader drops a mark it cannot read as tetrahedral; RDKit
keeps it, does not count the dative bond, and labels the atom from the four
others. Only the random marks produce it (2 of 14,877 stressed CCD molecules
and 2 of 59,538 in a larger run, none in any corpus as written); matching it
would need the reader to keep a mark without a tetrahedral meaning.

RDKit's hybridization (`rdkit_props.hybridization`) is assigned during
sanitization, before stereo perception drops marks; a four-coordinate atom
whose tetrahedral mark zchem's clean-up dropped and that has five or six
bonds plus lone pairs (hypervalent sulfur, a metal) is `SP3` in RDKit and
`SP3D`/`SP3D2` or unspecified from `rdkit_props.hybridization`. None of the
corpora as written has one; with random marks 25 + 86 atoms of the CCD do,
and `rdkit_hybridizations` gives RDKit's value for all of them. SMARTS `^n`
(`topological.hybridization`) is unchanged: it has no number for `SP2D`.

### Dative bonds to metals are assigned until the valence fits

Both toolkits turn a single bond from an overvalent non-metal to a metal into
a dative bond (`[OH2][Ca+2]` becomes `[OH2]->[Ca+2]`). RDKit converts one bond
per atom each time the molecule is sanitized, so reading its own output again
can convert another. zchem converts as many as needed in one pass, which
makes the result stable. Some metal clusters RDKit rejects as overvalent are
accepted by zchem for this reason. When several metals qualify, the choice
depends on canonical rank, which differs between the toolkits.

zchem also converts two cases RDKit rejects as valence errors, both common in
the Chemical Component Dictionary:

- an anion with a closed shell bonded to a metal: `[Br-][Pt]` becomes
  `[Br-]->[Pt]` (fluoride is left alone, as RDKit never lets fluorine donate);
- a double or triple bond from an overvalent atom to a metal, when the atom
  is over by at least the order of that bond: a pyridine nitrogen drawn as
  `N=[V]` becomes `N->[V]`. The bond loses any cis/trans mark.

A double bond whose only substituent on one end is held by a dative bond
(`CC(N)=[O]->[Fe]`) has no cis/trans in zchem: SMILES has no way to put a
direction on a dative bond.

A dative bond does not count as a neighbour when aromaticity perception
asks whether an atom has two multiple bonds (an allene-like carbon is
never aromatic). RDKit counts it, so a cyclopentadiene with a cumulated
carbon bound to a metal through every atom,
`[Ru]7891([CH]2=[CH]7[CH]8=C9=[CH]12)` (a `scripts/fuzz_dummies.py` mutant
of HB1), becomes in RDKit an aromatic ring of five `[cH]`, the C gaining a
hydrogen, which neither toolkit can kekulize when it reads the SMILES
again. zchem keeps it in its Kekule form,
`[C]=1->2=[CH]->3[CH]->4=[CH]->5[CH]1->[Ru]2345`, which reads back.

### Building from the CCD

`zchem ccd` and `ccd.Component.toMol` build a component from its atom and
bond tables, with stereo from the ideal coordinates. ccd2rdmol does the same
on top of RDKit. `scripts/compare_ccd.py` compares the two with each other
and with the InChI stored for the component (49,613 components, CCD of
2026-02-28; ccd2rdmol 0.2.2, which runs on RDKit 2025.09.6):

| | components |
| --- | ---: |
| both match the stored InChI | 46,863 |
| both give the same InChI, which is not the stored one | 1,848 |
| only ccd2rdmol matches, zchem dropped cage bridgehead marks (`only_rd_cage`) | 205 |
| only ccd2rdmol matches, other reasons | 23 |
| only zchem matches | 18 |
| all three differ, zchem dropped cage bridgehead marks (`differ_cage`) | 18 |
| all three differ, other reasons | 8 |
| zchem builds it, ccd2rdmol does not sanitize it | 53 |
| ccd2rdmol sanitizes it, zchem rejects it | 2 |
| neither builds it | 213 |
| no standard InChI stored | 362 |

The two components only ccd2rdmol accepts (SIK, UFU) have a nitrogen with
two single bonds and a double bond to the metal. It is over by one bond, and
making the double bond dative would take two away; ccd2rdmol does that and
is left with a divalent nitrogen radical, zchem reports the valence error.
`zchem ccd --keep-invalid` writes such components as drawn. Where both
agree with each other but not with the stored InChI, the coordinates and the
descriptor of the component say different things (stereo present in one and
not the other, another protonation state, a metal complex).

Where only ccd2rdmol matches:

- 205 (`only_rd_cage`) are cage atoms. InChI and RDKit keep every mark the
  geometry gives a bridgehead of an adamantane, a tropane, a
  bicyclo[1.1.1]pentane; zchem drops those of an achiral cage that the rest
  of the molecule does not tell apart (see "Cage bridgeheads"): zchem's
  InChI is RDKit's of the ccd2rdmol molecule without those marks. Before
  cages were judged as a whole there were 121 such components (15 of them
  counted by the same rule, the rest bridgeheads judged one at a time);
  of the 18 `differ_cage` the same holds with a stored InChI that matches
  neither. Every one of the 223 was checked as in "Cage bridgeheads".
  KNM (an adamantylacetamide) moved the other way, to "only zchem": its
  stored InChI leaves the bridgeheads out too.
- 5 are fragments such as `CH2` and `NH2`. A component lists all of its
  hydrogens, so zchem reads a carbon with two hydrogens as `[CH2]`. ccd2rdmol
  lets RDKit add hydrogens to any atom that already has one, which turns
  these into methane and ammonia, as the stored InChI does.

Other points:

- zchem reads stereo only from atoms that have coordinates. When a component
  has positions for some atoms and not for others, ccd2rdmol puts the others
  at the origin and reads stereo from the result.
- Chirality marks on aromatic atoms are dropped. A ring carbon of a
  cyclopentadienyl ligand has four neighbours, one of them the metal, and
  the geometry gives it a handedness that only says on which face the metal
  is. RDKit drops these as well.

### SMARTS chirality reads the same wherever it is written

A chirality mark in a SMARTS is read as in SMILES: relative to the neighbours
in the order written, an explicit `H` taking its place right after the
preceding atom and any other unlisted position coming last. RDKit applies two
exceptions that zchem does not:

- The ring-closure rule above also applies to patterns, so for a query atom
  with three neighbours, no `H` and one ring-closure digit RDKit reads the
  opposite configuration. With `useChirality`, `C[C@]1CCCO1` matches
  `C[C@@H]1CCCO1` in RDKit and `C[C@H]1CCCO1` in zchem. In zchem, leaving the
  hydrogen out of a pattern never changes which enantiomer it describes.
- Inside a recursive environment RDKit skips the adjustment for a leading
  atom with a hydrogen, so `[C@H](F)(Cl)Br` and `[$([C@H](F)(Cl)Br)]` select
  opposite enantiomers. zchem reads both the same way.

### Recursive SMARTS are evaluated exactly

RDKit enumerates the matches of a `$(...)` environment up front and stops at
`max(maxRecursiveMatches, maxMatches)` mappings (1000 by default), so on a
large molecule a loose environment such as `[$(C.O)]` silently misses atoms.
zchem decides each target atom separately and has no such limit.

### Ring primitives count relevant cycles

`R<n>`, `@{n}`, `r<n>` and `k<n>` refer to zchem's ring set, the relevant
cycles, not to one SSSR: cubane atoms are `[R3]`, as in RDKit, whose
symmetrized SSSR is the same set for all but pathological ring systems. An
SSSR would make these primitives depend on atom order. (Measured on 4000 CCD
molecules against 2364 patterns: counting the SSSR subset instead disagrees
with RDKit on 38 further molecules.)

### Smaller SMARTS differences

- `[k0]` matches nothing. In RDKit it matches every atom, an artefact of how
  the query encodes "no such ring" (`[r0]` and `[R0]` mean "not in a ring"
  in both).
- A dative bond in a pattern (`->`, `<-`) must be matched donor to donor.
  RDKit only checks that the atoms at each end are compatible, so `*->*`
  maps onto a dative bond in both directions.
- `[#n]` beyond the periodic table is rejected; RDKit accepts `[#200]`.
### Ring counts

RDKit's ring set (`symmetrizeSSSR`, what `CalcNumRings`, `GetSymmSSSR`,
the ring counts of the `Lipinski` module and the new stereo perception
read) is, since the 2024.03 release, the set of relevant cycles that the
RingDecomposerLib enumerates: every cycle that is not a sum of strictly
shorter cycles, every member of every relevant cycle family. zchem's
`rings.find` reports the relevant cycles reachable from Horton's
candidates with one shortest path each, the same set except for families
with many members of one size: the macrocycle of a beta-cyclodextrin can be
traced 2^7 ways around its pyranoses, all equally long and all relevant
(RDKit: 135 rings), and some cyclic peptides and cages are alike.
`relevant_cycles.zig` completes the set (every pair of shortest paths from
the lowest atom of a cycle to the edge or atom opposite it, then a test by
length over GF(2)) and is what RDKit-defined counts use:
`descriptors.relevantRingCount` (`CalcNumRings`, `RingCount`, the ring
limit of Muegge's rule), `descriptors.ringKinds` (the `Lipinski` ring
kinds), the SMARTS of RDKit's fragment descriptors (`fr_bicyclic` is
`[R2][R2]`), mordred's ring counts and the ring stereo of `SPS`. Canonical
ranking, aromaticity and SMARTS in general keep `rings.find`'s set.

`descriptors.ringCount` (`zchem desc`'s `rings`) is still the size of a
smallest set of smallest rings, a number that does not depend on which
rings are picked; RDKit's `GetSSSR` agrees with it. Cubane has 5 there and
6 relevant cycles.

`descriptors.aromaticRingCount` counts over zchem's relevant cycles; a
family with several members of one size is never aromatic in the test
molecules, so the two sets agree there.

With the complete set the ring-kind columns of
`scripts/compare_descriptors.py` list only 6 of the 49,268 CCD molecules,
all metal clusters (polyoxometalates, iron-sulfur clusters), where the ring
set depends on which bonds are dative; the macrocycles they listed before
agree. `spiroAtomCount` and `bridgeheadAtomCount` read `rings.find`'s
cycles and agree with RDKit except for metal clusters and complexes (ring sets that
depend on which bonds are dative, and radical electrons on atoms next to
metals). Everything else (the amide, spiro and bridgehead counts, the
topological indices, QED, Labute ASA and the VSA families) agrees to the
printed four decimals.

### Scaffolds and the new descriptors

`scaffold.murckoScaffold` follows `MurckoDecompose` and the repairs of
`GetScaffoldForMol`, and `scaffold.genericScaffold` `MakeScaffoldGeneric`.

- RDKit 2026.09.2 cannot be the oracle for the Murcko scaffold: its
  `MurckoDecompose` raises "bad any cast" for every molecule that has atoms
  (it asks the molecule for a path matrix that `getDistanceMat` no longer
  caches under that name). `scripts/compare_scaffold.py` takes the RDKit
  scaffolds from release 2025.9.1, whose code is the same, and canonicalizes
  them with the newer toolkit.
- Scaffolds of metal complexes can differ (25 of the 49,268 molecules of
  the Chemical Component Dictionary; 15 of their generic scaffolds). RDKit
  keeps every atom on a shortest path between two rings, taken from the first
  atom of each ring and with Floyd-Warshall tie-breaking, over all bonds,
  dative ones included. A metal that bonds to several atoms of one ring
  (metal clusters, porphyrin-type complexes, a cyclopentadienyl bound to
  `[Rh+]`) is in no ring, since dative bonds close none, but is as
  close to a ring atom as the ring neighbours are, so whether it is on the
  path depends on which ring atom is first in RDKit's list. zchem takes the
  lowest atom of each ring system and the first path of a breadth-first
  search. Neither answer is better: the scaffold of such a complex is not
  defined by the algorithm. Which bonds are dative at all also differs, see
  "Dative bonds to metals are assigned until the valence fits". Without its
  metal the scaffold of one of them (a chlorophyll) is an aromatic ring
  system RDKit cannot kekulize, so RDKit cannot read the SMILES back.
- A stereocentre RDKit's legacy perception keeps in a scaffold and zchem's
  `stereo.cleanup` does not: the ring carbon carrying the substituent of a
  bicyclo[3.1.1]heptane whose bridgeheads are marked
  (`N[C@H]1C[C@H]3C[C@H](C3)C1`). The two bridges are equivalent, so zchem
  takes the mark for meaningless. This is a difference of stereo perception
  rather than of scaffolds, and is not specific to them.
- The marks on the bridgeheads of an achiral cage (see "Cage
  bridgeheads"): RDKit keeps them in the scaffold, zchem drops them, both
  where the input's cage is achiral and where only the scaffold's is (the
  substituent that made the cage chiral is cut off). `compare_scaffold.py`
  counts these as `cage` (175 Murcko scaffolds, none generic: the generic
  scaffold has no marks): RDKit's scaffold without those marks is zchem's.

`topological.zig` implements `BalabanJ`, `BertzCT`, `Chi0` to `Chi4` (all
three forms), `HallKierAlpha`, `Kappa1` to `3`, `Phi`, `Ipc` and `AvgIpc`
(see "RDKit's descriptor list"). Balaban J
and Bertz CT build an all-pairs distance matrix, so they need time and memory
quadratic to cubic in the number of atoms; a molecule of several thousand
atoms is slow. The valence indices give NaN where RDKit does, for an atom
with more hydrogens than outer electrons (`[BH4-]`).

### Stereocentre counts

`descriptors.stereocenterCount` counts what zchem's stereo perception keeps or
would keep. It differs from RDKit's `CalcNumAtomStereoCenters` (legacy stereo
perception) in these cases:

- RDKit does not count ring stereo (`C[C@H]1CC[C@H](C)CC1` has two marked
  atoms and zero stereocentres); zchem counts the marks it keeps.
- RDKit counts four-coordinate metal atoms (the iron of a heme) as possible
  tetrahedral centres, as well as three-coordinate `[P+]`(=O) and `[PH2]`,
  `[AsH2]` groups, which have no or two equal substituents. zchem does not.
  This is most of the 112 differences on the Chemical Component Dictionary.
- zchem counts arsenic like phosphorus, and nitrogen atoms made
  four-coordinate by a dative bond to a metal; RDKit keeps marks on such
  atoms but does not count unmarked ones.
- In hexaazaisowurtzitane every bridgehead carbon has three neighbours in
  different symmetry classes, and zchem counts four unspecified centres
  (C3, C5, C9, C11; C1 and C7 lie on a mirror plane). RDKit counts none:
  every carbon of the cage has two nitrogen and one carbon neighbour and
  every nitrogen two carbons, so its legacy ranks, refined from the
  neighbours, never tell the atoms apart. The cage has one configuration
  ("Cage bridgeheads"), so neither count is a stereoisomer count; zchem
  counts these like the bridgeheads of a tropane, as RDKit does there.
- RDKit counts a three-coordinate aromatic sulfur, selenium or tellurium
  (thiophene and benzothiophene S-oxides, 1,2,5-thiadiazole 1-oxides,
  `c1ccc2c(c1)ccc[s+]2[O-]`, an S-methyl benzothiazolium) as a possible
  centre, although both toolkits (and InChI) drop a mark written on it;
  zchem does not count it. RDKit also counts four-coordinate S(IV), Se(IV)
  and Te(IV) with a lone pair (sulfuranes and selenuranes such as
  `CNS1(O)CC(C)(c2ccccc2)NC(=N)N1C`, which have a see-saw shape, not a
  tetrahedral one); zchem does not. On the ChEMBL 37 subset of the
  benchmarks these are 76 of the 81 molecules where RDKit's count is the
  larger (the other 5 are `[PH2]` and `PH3` again). The 11,089 where
  zchem's is the larger have marked ring stereo, which the legacy count
  leaves out. For 10,672 of them zchem's count equals the tetrahedral
  centres of RDKit's new perception (`FindPotentialStereo`); the other 417
  differ from that too, by what the new perception counts and zchem does
  not (the bridgeheads of a cage, unmarked ring stereo: 400) or the other
  way round (marked spiro centres of small rings: 17).

An atom whose two branches differ only in which atom of an aromatic ring
carries a formal charge (`C1n2cnc[n+]2CC1` substituted on the middle carbon,
the side chain of biapenem) is not a centre for either toolkit: the charge
belongs to the ring, and which nitrogen it is written on depends on the
Kekule form. zchem's stereo perception ranks the atoms of a charged aromatic
system by the system's charges (`canon.Options.aromatic_charges`); the
canonical ranking for output keeps each atom's own charge.

Unmarked ring stereo is not counted by either toolkit.

### CIP descriptors

`cip.assign` is a port of RDKit's new labeler (`rdCIPLabeler.AssignCIPLabels`,
the hierarchical-digraph algorithm of Hanson et al. 2018 with sequence rules
1a to 6), not of the legacy code that sets `_CIPCode` when RDKit parses a
SMILES. On the same stereo marks the two give the same descriptor: over the
Chemical Component Dictionary (`scripts/compare_cip.py`) there is no stereo
unit where one toolkit finds a descriptor and the other finds a different one
or none for a reason that lies in the sequence rules.

| SMILES of the CCD | molecules | same | different | both unknown | zchem only | RDKit only | RDKit only, cage |
|---|---|---|---|---|---|---|---|
| OpenEye | 49,268 | 85,757 | 31 | 79 | 7 | 0 | 276 |
| CACTVS | 49,154 | 86,448 | 323 | 2 | 16 | 6 | |

The CACTVS set is the stronger test: it marks pseudo-asymmetric centres
(921 `r`/`s` descriptors), which OpenEye leaves unmarked. Every entry under
"different" comes from reading the SMILES, not from ranking ligands:

- 31 atoms of the OpenEye set and 35 of the CACTVS set are three-coordinate
  N, S+, Se+ or As centres with a ring-closure digit, which RDKit reads with
  the opposite configuration (see "Lone-pair stereocentres with a
  ring-closure digit").
- The 288 double bonds of the CACTVS set all carry a direction mark on a
  ring-closure digit, which RDKit reads the other way round (see "Bond
  directions on ring-closure digits").

(The CACTVS row predates "Cage bridgeheads" and was not run again.)

"Both unknown" are marks that mean something to stereo perception but not to
CIP: phosphorus centres such as `[P@](=O)([O-])`. The multiple bonds of the
centre itself are not expanded into duplicate atoms (in RDKit and in Centres
alike), which leaves `=O` and `O-` the same ligand. "zchem only" and "RDKit
only" are marks one toolkit keeps and the other drops (nitrogen bound to a
metal, cage atoms; see "Stereocentre counts"). The script counts apart, as
`rdkit_only_cage`, 276 units (136 molecules) that are bridgeheads of achiral
cages whose marks zchem drops; `rdkit_only` itself is 0
(see "Cage bridgeheads"): RDKit labels the bridgeheads of a tropane
`(1R,5S)` whether or not the 3-position is given; zchem keeps the marks,
and so labels them, only when the rest of the molecule needs them.

Deliberate differences from RDKit:

- An implicit hydrogen is ranked like any other ligand. Both toolkits follow
  the 2018 proposal for rule 2, in which hydrogen of natural abundance
  (1.008) outranks protium (1.0078). RDKit applies that to double bonds but
  not to centres, where it always counts the implicit hydrogen as lowest:
  `[1H][C@H](F)Cl` is `R` for RDKit and `S` for zchem, whose ranking is
  Cl > F > H > 1H in both places.
- Rules 4b and 5 walk a branch in the order of all the rules before them.
  To compare two branches by their like and unlike descriptor pairs, both
  toolkits order the ligands of every node with the earlier rules followed
  by a stand-in rule ("like the reference descriptor first"). When that
  stand-in has to look below two ligands, RDKit lets it order what it finds
  there by itself alone, and like/unlike is no ordering for ligands without
  a descriptor: they stay as the bond list has them, and the comparison then
  pairs a CH2 of one branch with a stereocentre of the other. The descriptor
  of the same atom comes out as `R`, `r` or `S` depending on how the SMILES
  is written: for the carbon with N and S in
  `N[C@]1(S)[C@@H]2[C@@H]3C[C@@H]2[C@@H]31` RDKit gives `R`, and `S` when
  the same molecule is written `C1[C@H]2[C@H]3[C@]([C@H]2[C@@H]13)(N)S`.
  zchem orders the lower ligands with the whole reference sorter and gives
  `r` for every atom order: the two cage neighbours of that carbon are `R`
  and `S` with the same pairs behind them, so rule 4b cannot tell them apart
  and rule 5 does. It takes a fused cage to get there (the stand-in must
  meet two ligands of the same constitution and the same descriptor whose
  own ligands differ); no descriptor of the CCD changes, and of 120,000
  random fused and bridged ring systems with a chirality mark on every ring
  atom, three had a descriptor that changed with the atom order.
- More rings count as mancude. RDKit averages the atomic number of the
  duplicate atoms in a ring of alternating bonds only if every atom of the
  ring is in its table of C, N and O+ environments (and Si, Ge, P, As). A
  ring through an aromatic `[s+]`, `[se+]`, boron or `*` falls outside, and
  its duplicates are those of one Kekule structure: with `*` (atomic number
  0, below hydrogen) the phenyl-like ring of `CC[C@H](C)c1*cc(O)cc1` ranks
  above or below the ethyl group depending on where the double bonds were
  put. RDKit 2026.09 puts them in a canonical place, zchem's kekulization
  depends on the atom order. zchem therefore treats any other
  aromatic atom that received a double bond as a member of the mancude
  system, like `[o+]`. A ring of carbon and aromatic Si or Ge is averaged
  too; RDKit types Si and Ge as carbon and then skips the ring as
  carbocyclic. No descriptor of the CCD changes.
- A limit costs one descriptor, not the molecule. When the digraph of a mark
  outgrows 100,000 nodes (RDKit's limit too) RDKit raises an exception and
  labels nothing further; zchem reports that mark as unknown and goes on.
  RDKit has no limit on the number of comparisons unless the caller passes
  one (its documentation calls some cages "pseudo-infinite"). zchem gives
  every mark 2,000 comparisons of its own and the marks of a molecule
  10 million more to share (about a second). The marks that need them get
  equal shares, and those that needed more are tried again with what the
  others left over, as long as that at least doubles their share; what is
  still open then is unknown. `Labels.gave_up` counts them. (One budget
  handed out in atom order would let the first hopeless mark of a cage
  starve the ones after it, and which ones those are depends on the atom
  order. The price is that marks which all need a little more than their
  share all stay unknown, where the first few would have been labelled.)
  The work a mark needs varies somewhat with the atom order, so a
  mark close to its share can be unknown in one order and labelled in
  another; a descriptor that is given is the same in every order. On the
  CCD the comparison budget is never used up (the costliest organic
  molecule needs 2.9 million) and the node limit is hit for four marks of
  the CACTVS set and two of the OpenEye set, all in polyoxometalate clusters
  for which RDKit has no descriptor either. RDKit with a limit of 5 million
  comparisons gives up on one molecule, an iron-sulfur cluster.
- Allenes get no axial descriptor (M/P), as in RDKit; atropisomer bonds
  are labelled (see "Atropisomers").

The descriptors stored in the CCD itself are a weaker oracle than they look.
Its atom and bond tables (`pdbx_stereo_config`) disagree with zchem on 356
of the 73,688 units both label, counting only components whose OpenEye and
CACTVS SMILES describe the same molecule (and with RDKit on 365). The tables
are the odd one out: for the 282 molecules concerned, the systematic names
in the same dictionary entries agree with zchem in 154 of 155 cases (OpenEye
names) and 116 of 119 (ACDLabs names), counting names with one descriptor
per stereo mark. The differences are carbons in rings (101 at ring fusions,
61 in three-membered rings, 87 in other rings), 54 phosphorus centres, most
of them `P(=O)`, 46 acyclic carbons, one nitrogen and 6 double bonds. Some
look like another treatment of duplicate atoms, others contradict the
structure outright (S-acyl-L-cysteine `MCS` is listed as `S`). Over all
17,350 OpenEye names with one descriptor per mark, the counts of R, S, E and
Z agree with zchem's in 17,339. Of the 11 others, six name no descriptor for an
amidine C=N bond, one (`1KV`) belongs to an entry whose SMILES and
coordinates are different stereoisomers, and four related glycosides (`BV1`
to `BV4`) have not been examined.

RDKit's legacy descriptors are another matter. They differ from its own new
labeler on 484 of 49,268 CCD molecules: 427 centres with R and S exchanged
(sulfoxides and other three-coordinate centres among them:
`C[S@](=O)c1ccccc1` is `R` by the legacy code and `S` by the new one), 79
centres labelled by only one of the two, and 9 double bonds. `cip.assign`
does not reproduce them; `legacy_cip.assign` does, for the fingerprints that
hash them (see "Fingerprints with chirality").

### Fingerprints of metal complexes

Morgan fingerprints (bits and counts, any radius and size) are identical to
RDKit's for every molecule of the NCI sample and for all but 9 of the 49,268
Chemical Component Dictionary molecules both toolkits read. Those 9 are metal
complexes in which the toolkits place dative bonds differently (see above).

The other fingerprints differ on the same molecules and for the same reason:

- The pattern fingerprint (`fingerprint.pattern`, RDKit `PatternFingerprint`)
  differs for those 9 and no others.
- The hashed-subgraph fingerprint (`fingerprint.rdkit`, RDKit
  `RDKFingerprint`, folded bits and unfolded counts) differs for those 9 and
  for one polyoxovanadate, in which the toolkits choose a different vanadium
  as the acceptor for two of sixteen three-coordinate oxygens. Its Morgan
  fingerprint happens to agree because no environment of radius 2 tells the
  two placements apart; subgraphs of up to seven bonds do.
- MACCS keys (`fingerprint.maccs`) differ for 3 of the 9: the dative bonds
  decide which rings exist, and with them the ring keys.
- Feature Morgan fingerprints (`MorganOptions.features`, FCFP; RDKit
  `GetMorganFeatureAtomInvGen`) differ for the same 9, bits and counts.
- Atom-pair and topological-torsion fingerprints (`fingerprint.atom_pair`,
  `fingerprint.torsion`; bits with count simulation, and unfolded counts)
  agree on all 49,268: their atom codes see element, degree and pi
  electrons, not where a dative bond points.

RDKit's feature patterns are matched with its default limit of 1000 matches
per pattern, so in a molecule with more than 1000 aromatic atoms (say) only
the first 1000 get the feature. zchem does the same.

### Fingerprints with chirality

With `includeChirality` RDKit's Morgan, atom-pair and torsion generators hash
the stereo labels of the molecule: the Morgan fingerprint adds R, S or
"unlabelled" to the identifier of a marked atom once its neighbours all
differ, and gives double bonds labelled E or Z bond types of their own; the
atom codes of pairs and torsions get two bits for R or S. Under RDKit's
default (legacy) stereo perception those labels are not CIP descriptors but
what the legacy code (`Chirality::assignAtomCIPRanks` and friends) sets when
a SMILES is parsed: `_CIPCode` on atoms, `STEREOE`/`STEREOZ` on bonds. They
differ from real CIP descriptors on about one molecule in a hundred (see
"CIP descriptors"). `legacy_cip.zig` is a port of that ranking and labelling,
and the fingerprints use it (`MorganOptions.include_chirality`,
`include_chirality` of the atom-pair and torsion options, `zchem fp
--chirality`). It labels the stereo marks zchem's own clean-up kept, so it
cannot agree where the marks differ.

On the 49,268 CCD molecules the Morgan fingerprint with chirality (bits and
counts) differs for 32: the 9 metal complexes above, 23 molecules with a
three-coordinate N, S+, Se+ or As centre that carries a ring-closure digit,
which RDKit reads with the opposite configuration (see "Lone-pair
stereocentres with a ring-closure digit"; with `--smiles-dialect rdkit` all
23 agree). The atom pairs
with chirality differ for 31 (28 ring-closure readings, 3 metal complexes
with different marks on nitrogen) and the torsions for 32 (29 and the same
3). Without these causes the legacy labels agree everywhere.
`compare_descriptors.py` counts apart (`cage`) the inputs whose cage
bridgehead marks zchem drops (see "Cage bridgeheads"): RDKit labels those
bridgeheads R and S from the marks of its input, and given the input
without them, atoms in the same order, it agrees with zchem (Morgan 114,
atom pairs and torsions 139). The atom order matters: RDKit's torsions
with chirality of an unmarked 5-hydroxy-2-adamantyl amide differ between
two atom orders of the same SMILES, and zchem's follow RDKit's in each.
RDKit switches
to real CIP labels when legacy stereo perception is turned off
(`Chem.SetUseLegacyStereoPerception(False)`); that mode is not reproduced.

MACCS key 125 (more than one aromatic ring) counts rings over zchem's relevant
cycles, like `descriptors.aromaticRingCount`, where RDKit counts over its
symmetrized ring set. No test molecule tells them apart.

### Crippen logP and MR of very large molecules

`crippen.Model.calc` assigns every atom the first Wildman-Crippen type whose
pattern matches it. RDKit does the same through `SubstructMatch` with its
default limit of 1000 matches per pattern, counting every mapping (the
central carbon of neopentane uses up 24). Whatever comes after the first
1000 mappings of a pattern falls through to a later, more generic type, or
to none at all: for the alkane with 1200 carbon atoms RDKit types 502 atoms
as C1, 499 as generic carbon and leaves 199 without a contribution, and the
same happens to its hydrogens. Already 1001 hydrogens on carbon are enough,
so `MolLogP` of the alkane C502 is 195.34 in RDKit and 196.08 in zchem. zchem
has no such limit. Nothing in the Chemical Component Dictionary is large
enough to show the difference: logP and MR agree for all 49,268 molecules.
The ChEMBL 37 subset of the benchmarks (1,000,000 compounds) has four:
triterpenoid dendrimers of about 500 heavy atoms with twelve oleanane
units, where the many gem-dimethyl groups give RDKit's `C2` pattern 1,296
mappings. logP and MR differ by about 1 there, and with MR the `SMR_VSA4`
and `SMR_VSA7` bins.

Below that size the values are RDKit's to the last bit of the double: the
contributions are added in the same order. `zchem desc` prints four
decimals; see the note on rounding under known gaps.

### Dummy atoms in aromatic rings

A dummy atom (`*`) has no valence, so nothing says whether it carries a
double bond, and an aromatic ring through one has Kekule structures that
differ in more than the usual way. RDKit kekulizes in atom order, counts a
dummy that received a double bond as one electron and at most one other
dummy per ring as one or two, and so reads the same molecule differently
from different SMILES: `*1cnccc1c2*nc*2`, written by RDKit in random atom
orders and read again, comes back as `*1cn*c1-c1*cncc1`,
`*1=CN=*C1c1*cncc1` or `*1C=N*C1c1*cncc1`. zchem did the same. Its rules now
depend on the molecule alone:

- **Reading.** A bond without a symbol between `*` and an aromatic atom is
  aromatic, like one between two aromatic atoms (RDKit reads a single bond
  and lets kekulization change it). The carbon of `*c*` in a ring therefore
  has one hydrogen, not two: `*1c*ccc1` is an aromatic ring in zchem and
  `*1C=CC=*C1`, with a CH2 group, in RDKit (and `*n*` is `[nH]` there).
  Outside a ring the bond becomes single, as in `*c1ccccc1`. A bond between
  two dummies is single unless written `:`.
- **Kekulization.** Only aromatic bonds can become double. A dummy takes a
  double bond when the other atoms cannot be paired up among themselves,
  and never on top of a multiple bond it already has. RDKit instead decides
  by the rings a dummy is in whether it may take one, and rejects some
  SMILES zchem reads (`*1*c2c3c(*1)CCN3C(=O)CC2`; 61 of 40,000 mutated CCD
  SMILES, none the other way round). No SMILES of that set that zchem read
  before is rejected now.
- **Aromaticity.** A dummy counts as one electron if it has a ring double
  bond in every Kekule structure (the atoms with a ring double bond cannot
  be paired up without it), and as one or two, whichever fits, otherwise,
  however many such dummies a ring has. Which dummy has the double bond in
  the structure at hand is not looked at. With one dummy in the molecule
  this gives RDKit's result (the same number of aromatic atoms in each of
  19,403 CCD SMILES with one aromatic atom replaced by `*`). With more,
  zchem finds aromatic rings RDKit leaves alone: `C1=C*C=C*1` is
  `*1cc*cc1`, and the middle ring of `c1ccc2*c3ccccc3*c2c1` is aromatic. Of
  20,597 such SMILES with two or three dummies, 6,465 have more aromatic
  atoms in zchem and 3 fewer (two of them through RDKit's `[nH]` between
  two dummies, which completes a ring there).
- **Writing.** A single bond in a ring between a dummy and an aromatic atom
  is written `-` (`*-1CCc2ccccc12`), since it would be read as aromatic
  otherwise.

What is still not decided by the molecule is which Kekule structure a
lower-case SMILES gets where its ring turns out not to be aromatic and has
several (`Cc1ccc*c*1`, a seven-membered ring); that is no different for a
ring without dummies, such as a substituted pentalene. Once written by
zchem the double bonds are explicit.

### Aromatic rings that could not be read back

RDKit's rules for which atoms are aromatic (`isAtomCandForArom`) and its
rules for which aromatic atoms take a double bond (`markDbondCands`) disagree
on a few atoms no ordinary molecule has, and zchem follows both. RDKit then
writes SMILES it cannot read:

- an element of the first three rows without an aromatic symbol: the
  aluminium of `C1=CC=CC=[Al]1` is aromatic and is written
  `c1c[cH][Al][cH]c1`, five aromatic carbons that cannot be kekulized (also
  Be and Mg);
- charges the kekulizer has another valence for: `C1=CC=CC=[N+2]1` gives
  `c1cc[n+2]cc1`, `C1=CC=CC=[B-2]1` gives `[b-2]1ccccc1`,
  `C1=CC=C[BH-2]1` gives `[bH-2]1cccc1` and `[SiH+]1C=CC=CC=C1` gives
  `c1ccc[siH+]cc1`; RDKit reads none of them.

zchem checks, for a molecule with a ring atom other than C, N, O and S or
with a charge beyond one (`isUnusualAromatic` in `sanitize.zig`), that the
aromatic form it perceived kekulizes again as a reader of its SMILES would
have it and gives the same aromatic atoms and hydrogens. If not, the unusual
atoms of the systems that fail are not aromatic and perception runs again
(`keepReadable`), so the rings above stay in the Kekule form they were
written in (`C=1C=[CH][Al]=[CH]C1`, `C=1C=C[N+2]=CC1`) while a benzene ring
fused to them is aromatic as usual. No molecule of the CCD is affected.

### Phosphorus oxides written with aromatic ring bonds

RDKit's clean-up turns `C=P(=O)X` into `C=[P+]([O-])X`, and looks for the
double bond to carbon or nitrogen before it kekulizes. A phosphorus written
aromatic has none yet, so RDKit reads `O=p1ccccc1` as `O=P1=CC=CC=C1` and
that, its own output, as `[O-][p+]1ccccc1`. zchem counts an aromatic bond to
carbon or nitrogen as the double bond it has to become (five valences on
three neighbours leave no other Kekule structure) and gives
`[O-][p+]1ccccc1` for both. No molecule of the CCD is affected.

### CXSMILES and enhanced stereo

`src/cxsmiles.zig` lists what is read, skipped and refused. Where the
toolkits differ:

- **Strictness.** RDKit's strict mode (its default, and zchem's) only fails
  on text it cannot parse. It silently ignores atom and bond numbers out of
  range, puts an atom named in two groups into both, pads a coordinate list
  that is too short with zeros and drops the surplus of one that is too
  long. zchem refuses all of these: each means the block does not describe
  the SMILES it is attached to. Query features (`u:`, `s:`, `rb:`, `LN:`,
  `m:`), S-groups and hydrogen bonds, which RDKit turns into query atoms,
  substance groups and bonds of type `HYDROGEN`, are refused in strict mode;
  in lenient mode `LN:`, `m:` and S-groups are stepped over (the fields
  after them are read) and the others end the block. `LN:`, `m:` and `Sg:n`
  are read for enumeration and conversion by
  `mol_enumerator.rawFromCxsmiles` and `parseSmilesWithFeatures` (see
  "Building, joining and enumerating"). Atom labels (`$...$`) are read
  into `Mol.atom_labels` and written back by `canon --cx`; they take no
  part in canonical ranking. Atom values (`$_AV:`) are skipped. RDKit
  turns some labels into query atoms or R-group numbers.
- **Ring double bonds** `c:`, `t:` and `ctu:` are read past and ignored,
  the `/` and `\` of the SMILES decide. RDKit does not apply them either in
  the cases tested (`C1CCCCCC=CCCC1 |t:7|` loses the mark there too).
- **Coordinates and stereo**, as RDKit: a 3D geometry decides the
  chirality of every atom (with the reading differences of "Molfile:
  chirality from 3D coordinates"), a wedge in a 2D drawing decides that of
  its atom, cis/trans comes from the SMILES alone, and a wavy bond clears
  both kinds at its atoms. A bond that carries a wedge and also a `/` or
  `\` keeps its cis/trans mark in zchem; RDKit drops the mark when it reads
  its own output for an epoxide next to a double bond
  (`C1O[C@@]1([C@@H](O)C)/C=C/C(O)=O` with a 2D drawing).
- **Writing.** zchem writes coordinates (four decimals; RDKit six
  significant digits), radicals and stereo groups. It writes no wedges: the
  `@` and `@@` say the same, and RDKit keeps them when a drawing has no
  wedges. A hydrogen written out to carry a cis/trans mark has an empty
  coordinate entry. Group numbers are assigned afresh, per kind in the
  order of each group's first atom; RDKit numbers them the same way by
  default. Absolute groups are merged into one. Link nodes, position
  variation and repeat units (`WriteFields.features`; `zchem convert --cx`
  keeps them from a Mol file or a CXSMILES line) are written as RDKit
  writes `LN:` (before the stereo groups) and `Sg:n` (after), with atoms in
  output order; RDKit's writer puts input atom numbers there (its
  `get_linknodes_block` uses `atomOrder` where it needs the reverse map), so
  its own canonical CXSMILES of such molecules is wrong unless the order
  does not change. RDKit writes no `m:`; zchem writes the field as RDKit
  reads it (`m:dummy:a1.a2...`). An `Sg:n` field always lists its crossing
  bonds (head, then tail), where RDKit lists them only for ladder polymers
  and otherwise leaves the reader to take the bonds leaving the first and
  the last atom. The bond numbers are RDKit's for a molecule read from
  SMILES, ring closures last (RDKit reads the crossing bonds of `Sg:` that
  way, unlike the bonds of `wU:` and the other fields), and zchem reads them
  so too.
- **Canonical form of OR and AND groups.** A group stands for the
  configuration drawn and the one with all of its marks inverted. RDKit
  ranks the atoms of such a group without their chirality and inverts the
  group if its lowest-ranked atom is not `@` in the output. zchem ranks with
  the chirality, tries every combination of inverted groups (up to 10
  groups, see "Limits on large input") and keeps the smallest text, so the
  two toolkits draw different representatives and their strings differ.
  Both take the kind of group and the classes of the other members into
  the ranking. RDKit's `MolToCXSmiles` is not canonical for every molecule
  with groups; after its `CanonicalizeStereoGroups` its strings for zchem's
  output and for the original agree (`scripts/compare_cxsmiles.py`, columns
  `groups` and `rdcx`).
- **Absolute groups** stay distinct from marks outside any group, in the
  ranking and in the output, as in RDKit: `C[C@H](O)F |a:1|` and
  `C[C@H](O)F` are written differently although they mean the same
  configuration.
- **Malformed RDKit output.** RDKit writes a radical count above three
  without its `^n:` prefix, as a bare list of atom numbers
  (`[OH2][Mg+2] |1,C:0.0|`; RDKit gives that magnesium seven radical
  electrons). Its own reader steps over characters it does not know, so it
  reads the block back without the radicals. zchem refuses the block in
  strict mode ("unknown extension field"). This is the `zfail` column of
  `scripts/compare_cxsmiles.py`: 11 CCD molecules, magnesium and gallium
  complexes and sodium sulfonates written with dative bonds.

`scripts/compare_cxsmiles.py` on the CCD: the rows left in the `smiles` and
`groups` columns are cases described elsewhere in this document. RDKit
places dative bonds in iron and tungsten clusters differently when it reads
zchem's SMILES ("Dative bonds to metals are assigned until the valence
fits"). From 3D coordinates, zchem keeps a ring centre RDKit drops (an
exo/endo bicyclo[3.1.0]hexane substituent, see "Ring stereo is canonicalized
exactly"), RDKit's canonical SMILES of a meso 3,5-dimethylpiperidine
depends on how the ring was written, a magnesium porphyrin gets a
different tetrahedral tag in RDKit depending on how its dative bonds are
written, and RDKit rearranges the stereo groups of an inositol phosphate
when it adds the centres it perceives from 3D (zchem's output keeps the
groups of the input). The `rdkit_loss` column counts molecules RDKit reads
back from its own CXSMILES with other stereo than it wrote: in 2D, wedges at
metals and bridgeheads that it does not read, and a cis/trans mark next to a
wedged bond (above); in 3D, centres the SMILES left open that the geometry
decides. Apart from the four 3D molecules above, zchem's output agrees with
one of the two in every such case.

### Non-tetrahedral stereo

Square planar (`@SP1` to `@SP3`), trigonal bipyramidal (`@TB1` to `@TB20`)
and octahedral (`@OH1` to `@OH30`) centres are read and written as RDKit
does (`NontetrahedralStereo.cpp`, `AdjustAtomChiralityFlags`,
`canonicalizeFragment`; `nontetrahedral.zig` holds RDKit's swap tables):
the permutation number is stored for the atom's bond list followed by empty
places up to four, five or six positions (`Atom.nontet`, kept apart from the
tetrahedral `chiral_tag`), and the hydrogens and missing ligands of a
written centre take the places right after the preceding atom, or the first
places when no atom precedes. Which marks stay is RDKit's
`cleanupChirality`: two to four, five or six neighbours, hydrogens counted,
whatever the neighbours are (`[Pt@SP1](Cl)(Cl)(Cl)Cl` keeps its mark, as in
RDKit). Hydrogen atoms on such a centre stay atoms (RDKit's `removeHs`
keeps them too). Differences:

- **Canonical SMILES.** RDKit ranks atoms without looking at the
  permutation numbers and writes the number its traversal gives, so two
  equal ligands (the chlorides of cisplatin, the nitrogens of an
  ethylenediamine) can come out in either order and the same molecule gets
  different SMILES from different atom orders: 1,056 of the 1,336
  generated molecules of `scripts/compare_nontetrahedral.py` (`rd_order`).
  zchem's ranking has the arrangement in its invariants (relative to the
  neighbours' classes) and settles ties between neighbours with the
  exhaustive search used for tetrahedral ring stereo. Equal monodentate
  ligands (the same ligand hanging off the centre alone, no stereo in it)
  trade places freely: the search does not branch on them and the smallest
  number over their exchanges is written, as for empty places. The text
  therefore often differs from RDKit's (`[NH3]->[Pt@SP1](<-[NH3])([Cl])[Cl]`
  where RDKit may write `@SP3`), always for the same centre.
- **No number.** `@SP`, `@TB` and `@OH` without a number (or with 0) say
  that the centre has that shape but not the arrangement. RDKit keeps them
  as such and writes them back; zchem drops the mark. A number beyond the
  shape's last is an error in both.
- **From 3D coordinates.** RDKit's `assignNontetrahedralChiralTypeFrom3D`
  runs when it reads a 3D Mol block; zchem runs the same function in
  `coord_stereo.assignChiralTagsFrom3D`, which every reader with 3D
  coordinates goes through (Molfile and SD, XYZ, PDB, Mol2, the CCD's
  coordinates), before it looks for a tetrahedral centre. RDKit's other
  readers do not all do this.
- **Not carried everywhere.** Code that builds a molecule from another
  re-expresses the marks where it does so for atropisomers (`carryMarks`:
  fragments, scaffolds, R-groups, standardization, molecular hashes,
  `molzip`, reaction templates, abbreviations; a lost neighbour leaves an
  empty place). Reaction products, the embedder (which builds no
  non-tetrahedral geometry), enhanced stereo groups, CIP labels, InChI,
  CXSMILES fields and Molfile output ignore them: a 2D Mol block cannot
  say anything about them in either toolkit.

`scripts/compare_nontetrahedral.py`: Pt and Pd with four or three ligands,
P and As with five, Co, Fe, Ru, Rh and Ir with six or five, every
permutation number with several ligand sets (all different, repeated,
chelates), pairs of centres joined through ethylenediamine and centres with
two or three chelates (1,336 molecules), each written by RDKit in four
random atom orders; and 1,800 ideal geometries (square planar, T-shape,
trigonal bipyramid, see-saw, octahedron, square pyramid; disturbed,
rotated) written by RDKit as 3D Mol blocks. The stereo is compared as the
permutation numbers relative to RDKit's canonical ranks, the smallest over
the automorphisms of the constitution. `zfail`, `self` (order dependence
of zchem's canonical SMILES), `rfail`, `graph` and `stereo` are 0 for both
parts.

### Stricter SMILES syntax

zchem rejects an aromatic bond written with `:` outside a ring (`CC:C`),
which RDKit keeps as an aromatic bond between non-aromatic atoms. A bond that
is aromatic only by default, as between the two rings of `c1ccccc1c1ccccc1`,
is read as single by both.

### Zero-order bonds

A zero-order bond (`BondOrder.zero`) joins two atoms without adding to the
valence of either and without closing a ring. No file format zchem reads
has one: they come from `buildMol`, from `Mol.addBond`, and from SMILES.
(A Molfile cannot express one; RDKit stores them in data Sgroups named
`ZBO`, which zchem neither reads nor writes, and `writeMolfile` reports
`UnsupportedBondOrder`.)

Both toolkits write such a bond as `~`, the SMARTS symbol for any bond.
zchem's SMILES reader takes `~` as a zero-order bond, so that what it
writes it can read (the SMARTS reader is unchanged). RDKit reads `~` in
SMILES as a query bond that matches any bond, with unspecified type; that
bond adds no valence either and is written as `~` again, so hydrogen counts
and SMILES round-trip there too, but the bond is a zero-order bond again
only when the string comes with RDKit's CXSMILES extension (`|Z:0|`). zchem
reads that extension too; it does not write it, since its `~` already says
the same.

One case differs: RDKit ignores a `~` written before a ring-closure digit
and reads a single bond (`C~1CC1` is cyclopropane), zchem reads the
zero-order bond (propane with a zero-order bond between its ends). zchem's
writer can put a zero-order bond on a digit when it closes a cycle, as in a
chelate written with zero-order bonds to the metal, and RDKit then reads
that string with a single bond in its place.

### Halogen oxoacids with implicit hydrogen

RDKit separates charges in halogen oxoacids when the halogen's explicit
valence is 3, 5 or 7. `COI(=O)O` has valence 4, is left alone, and is written
back as `CO[IH](=O)O`, which on the next read has valence 5 and is rewritten
to `CO[IH+]([O-])O`. zchem counts the hydrogen the valence model is about to
add, so both spellings give the charge-separated form at once.

### Molfile: chirality from 3D coordinates

Both toolkits read tetrahedral centres from the sign of the volume spanned by
an atom's bonds. RDKit only considers three-coordinate atoms when they are S
or Se, so a phosphine or arsine is a stereocentre when read from a wedged 2D
drawing or from SMILES, but not from 3D coordinates. zchem reads P and As
from 3D too, which keeps the three input routes consistent and matches what
InChI reads from the same Mol block. Nitrogen is read from 3D only in a
three-membered ring (aziridines), again as InChI does; elsewhere every amine
is pyramidal in a 3D structure without that being a configuration. RDKit
reads no nitrogen lone-pair centre from 3D, so a bridgehead nitrogen written
`[N@]` in SMILES loses its mark on the way through 3D coordinates in both
toolkits.

Both classify atoms from phosphorus on as square planar, trigonal
bipyramidal or octahedral (`@SP`, `@TB`, `@OH`) when two neighbours are on
opposite sides, first (see "Non-tetrahedral stereo"). Otherwise zchem gives
a four-coordinate metal a tetrahedral tag only when no two ligands are
further apart than about 135 degrees, and no tag otherwise. In a 2D drawing a wedge at a four-coordinate metal is read as
tetrahedral even when some of its bonds are dative; RDKit ignores it.

### Molfile: cis/trans labels RDKit keeps but does not write

When RDKit reads a Mol block it stores a cis/trans label for every double
bond outside small rings, including bonds its SMILES writer then leaves
unmarked: Kekule bonds of an aromatic macrocycle, and exocyclic double bonds
on a ring whose two sides are equivalent (see "Ring stereo is canonicalized
exactly"). These labels still reach InChI. zchem drops them on aromatic
bonds and keeps the exocyclic ones only where they distinguish isomers,
writing them in SMILES when it does; RDKit does not read them back from
there. The `read_inchi` column of `scripts/compare_molfile.py` therefore
reports double-bond layer differences for such molecules although both
toolkits read the same geometry.

A related case: RDKit does not flag such an exocyclic double bond as "either"
when it draws a molecule in which it was unspecified, since it does not
regard it as a stereo bond. zchem reads the drawn geometry as given when a
second such bond across the ring makes the pair a real cis/trans
relationship (1,4-cyclohexanedione dihydrazones, quinone methides).

The converse happens when RDKit flags one bond of such a pair "either" and
writes the other plain. IG5 (a 19-nor vitamin D with a 2-alkylidene A ring,
`...C=C3C[C@H](C(=CCCO)[C@@H](C3)O)O`) has an exocyclic double bond at C2
and one at C5; the two ring paths between them differ only by the
configurations of C1 and C3, which a twofold axis through C2 and C5 maps
onto each other, so each bond alone has no configuration and only the pair
has (zchem keeps `C/C=C1/C[C@@H](O)/C(=C/CCO)[C@H](O)C1` and its `/C(=C\`
isomer apart, and drops a mark on one bond of the two). The SMILES leaves
both unspecified; RDKit regards only the C2 bond as a stereo bond and writes
it "either" in its 3D block, the C5 bond plain. zchem reads the block with
the C2 bond unknown, so it drops the geometry of the C5 bond as well and
writes that bond "either" too. InChI given RDKit's block reads the C5
bond's geometry (`/b23-15-`), given zchem's block or the SMILES it reports
it unknown (`/b23-15?`). This is the one 3D `write_inchi` entry of
`scripts/compare_molfile.py` (and one of its 3D `read_inchi` entries);
RDKit's own round trip of its block keeps `23-15-`.

### Molfile: smaller points

- Charge code 4 in the V2000 atom block is read as a doublet radical, as
  the format defines it. RDKit ignores it.
- `R1`, `R2`, ... atoms become plain dummy atoms. RDKit stores the number as
  the isotope.
- Query features (atom lists, `A`/`Q`/`X`/`M` atoms, bond types 5 to 8,
  multi-centre bonds) are rejected with `UnsupportedMolfile`. RDKit turns
  them into query atoms and bonds.
- Of the hydrogen-count query field only `H0` (V3000 `HCOUNT=-1`) is used,
  as "no implicit hydrogens". RDKit takes every value of the V2000 field to
  mean that.
- A hydrogen on a double-bonded nitrogen next to four-coordinate sulfur or
  phosphorus (`[H]N=S(C)(C)=O`) is folded into the hydrogen count. RDKit
  keeps it as an atom, as it would for an imine with cis/trans isomers.
- The valence field is written where the hydrogen count would otherwise be
  read differently and for atoms given an unusual valence explicitly. RDKit
  writes it for every atom outside the organic subset.
- Centres RDKit does not treat as stereocentres get no wedge in its Mol
  blocks, so they cannot be read from them even where zchem's SMILES reader
  accepts them: a nitrogen with a dative bond to a metal, or a ring carbon
  whose two ring neighbours differ only by where a charge is drawn.

### SD files: data fields

Both readers keep a value line that only begins with `$$$$` (`$$$$100`) or
with `>` (`> comparison x < y`). They differ where a file leaves out the
blank line that ends a value, and in what their writers do with a value the
format cannot hold (checked by hand against RDKit 2026.09.2, not by a
comparison script):

- A line of `$$$$` alone (blanks or a carriage return may follow) ends the
  record wherever it stands, so a record whose last value has no blank line
  after it reads as that value. RDKit reads a value up to the next empty
  line: there the `$$$$` line becomes text of the value and the record ends
  at a later one.
- Inside a value, a well-formed data header (`> <NAME>`, with nothing but
  field numbers and registry numbers around the name) begins the next
  field. RDKit keeps it as text of the value. Any other line that begins
  with `>` is text for both.
- A line of blanks ends a value. RDKit ends it only at an empty line.
- Between fields zchem takes every line that begins with `>` for a header,
  named by what follows the `>` when there are no angle brackets (`> DT12`).
  RDKit skips such a field.
- Writing: a value line that would read as the delimiter or as a data
  header is written with a space before it, and blank lines of a value are
  dropped, so the record keeps its fields and both toolkits read the same
  text back. RDKit writes such lines as they are (its own reader takes them
  back, zchem's and other tools' do not) and leaves out a property that
  has an empty line.

### 2D coordinates

`compute2DCoords` is zchem's own layout, written to the same recipe as
RDKit's depictor (regular polygons for rings, ring systems assembled ring by
ring, zigzag chains, substituents in the widest free angle, a clean-up pass
that flips and rotates substituents) but not from its code. The coordinates
are not RDKit's and are not meant to be; what is checked is that the drawing
carries the molecule. Differences worth knowing:

- No template library. RDKit draws many bridged and caged ring systems from
  stored coordinates; zchem places the atoms of a bridge on an arc inside or
  outside the ring it spans, compares the result with a stress-majorized
  layout when it has overlaps, and knows one special case, the adamantane
  skeleton. Bridged systems and cages are valid drawings rather than the
  familiar ones.
- A trans double bond in a ring of eight or more atoms is drawn by folding
  one of its atoms into the ring. RDKit has its own machinery for
  macrocycles.
- Choices between equivalent atoms are made from a graph invariant, not from
  atom indices, so that the drawing does not depend on the order of the
  atoms. This holds for most molecules, not all: 95% of 2,974 CCD molecules
  written as two random SMILES gave the same drawing up to rotation and
  reflection. The clean-up pass breaks ties by atom index.
- Where more neighbours meet at an atom than fit at one bond length (more
  than ten), every second or third bond is drawn longer.
- Each fragment is turned so that its long axis is horizontal; fragments are
  set side by side, largest first, and wrapped into rows when there are more
  than eight.

`scripts/compare_depict.py` sends every SMILES through the drawing and back.
Over the CCD (49,324 molecules zchem reads): zchem reads all but 4 of its own
blocks back as the molecule it drew, and reports those 4 when writing. RDKit
reads every block; for 91 it arrives at an InChI other than the one it gets
from the SMILES, in the stereo layers only, and all 91 fall into classes
described elsewhere in this document:

- 79 are molecules for which RDKit's own depiction does not survive the same
  round trip in RDKit (see "Molfile: cis/trans labels RDKit keeps but does
  not write": porphyrins, quinone methides and the like);
- 14 are molecules the two toolkits read differently from the SMILES
  already, so that zchem reads RDKit's drawing as a different molecule too
  (see "Lone-pair stereocentres with a ring-closure digit": sulfonium,
  selenonium and arsine centres in rings, and one corrin);
- 1 is among the 4 that zchem reports.

The 4 are stereocentres zchem accepts in SMILES but no reader takes from a
wedge: a selenoxide and three metal centres with a double bond to oxygen
(`C[Se@@](=O)CC[C@@H](C(=O)O)N`). A wedge at an atom with a double bond is
read for phosphorus and sulfur only, by RDKit and by zchem's Molfile reader
alike.

### UFF

`forcefield.uff` is a port of RDKit's UFF: the atom typer, the terms the
builder sets up and their energy expressions, including what RDKit adds to
the published field. On the same molecule and coordinates the energies agree
(`scripts/compare_embed.py`: 3,348 CCD molecules embedded by RDKit,
4 of them differ by more than 10^-3 kcal/mol, see below). What
differs is around it:

- **Hybridization is that of the molecule as it stands.** The atom types
  depend on RDKit's hybridization, and RDKit takes any atom that carries a
  tetrahedral chirality tag and has four neighbours for sp3 without looking
  further. It computes hybridization during sanitization, and when it reads
  a 3D Mol block every non-planar four-coordinate atom carries a tag at
  that moment (the tags of atoms that are no stereocentres are removed
  afterwards, the hybridization stays). So RDKit types some four-coordinate
  atoms differently depending on where the molecule came from: the
  phosphorus of `CC[P-](CC)(CC)[Au+]` and the sulfur of
  `OS([O-])([O-])[O-]` are sp3d from SMILES (five electron pairs) and sp3
  from a Mol block. zchem derives the hybridization from the molecule when
  it is asked, with the tags of real stereocentres only, which is RDKit's
  answer for the molecule from SMILES. `compare_embed.py` counts the
  molecules for which RDKit's two answers differ as `rdkit_reread`
  (9 of 3,348) and compares zchem with the SMILES one.
  The same rule has a second consequence: a stereocentre the SMILES leaves
  open has no tag in the molecule from SMILES but gets one when zchem reads
  a 3D block, so for such an atom with other than four electron pairs
  zchem's type from a block differs from RDKit's type from SMILES. The
  4 molecules that differ are all of this kind: iron-sulfur
  clusters whose four-coordinate sulfur atoms are sp3d from SMILES and
  stereocentres in 3D (and whose iron atoms have no UFF type at all, so the
  energy means little either way). Embedding from SMILES with zchem types
  them as RDKit does.
- **A zero-order bond** is `error.UnsupportedBond`. UFF has no rest length
  for it; RDKit fails a precondition.
- **Rings of three and four atoms** (which switch on RDKit's special angle
  terms for sp2 atoms) are taken from zchem's relevant cycles, RDKit's from
  its symmetrized SSSR. No difference was seen.
- **Atoms without a type** take part in no bond, angle, torsion or van der
  Waals term, as in RDKit, which logs a warning for each. The energy of such
  a molecule says nothing about the surroundings of that atom, and
  minimizing it lets the bonds to that atom stretch freely. `zchem uff`
  marks the types it has no parameters for with `?`.
- `optimize` runs the same BFGS as RDKit (`ForceField::minimize`, with its
  scaling of the gradient), 200 iterations unless told otherwise. From the
  same start it reaches the same minimum: the reference molecules of the
  unit tests end within 0.02 kcal/mol of RDKit's optimized energy.
- No electrostatics (RDKit's UFF has none either), no constraints, no fixed
  atoms. MMFF94 is `forcefield.mmff` (next section).

### MMFF94

`forcefield.mmff` is a port of RDKit's MMFF94 and MMFF94s: the MMFF
aromaticity model (`setMMFFAromaticity`), the typer and the charges of
`AtomTyper.cpp` (with its empirical rules for missing bond, angle,
stretch-bend and torsion parameters), the terms `Builder.cpp` sets up and
the energy expressions of `Code/ForceField/MMFF`. The parameter tables are
generated from RDKit's `Params.cpp`, with RDKit's lookups reproduced
(binary searches over the columns in RDKit's order, the equivalence levels
of the atom types, the retry of a torsion lookup with the secondary
torsion type). Results:

- **The MMFF94 validation suite** (RDKit's copy: `MMFF94_dative.sdf`,
  `MMFF94_hypervalent.sdf`, 761 molecules each, and the 265 of each
  `MMFF94s_*.sdf`): atom types, partial charges (10^-4) and the energy of
  every kind of term (10^-3 kcal/mol) agree with RDKit's for every
  molecule. Against the suite's reference log the totals agree within
  0.01 kcal/mol (the SD files keep four decimals of the coordinates; RDKit
  is off from the log by the same amounts).
- **CCD molecules** (`scripts/compare_mmff.py`, a sample of ordinary
  organic molecules, 2,991 of them embedded by RDKit): for each variant
  types, charges and every kind of term agree except for 5 molecules, all
  explained below: 3 indolocarbazoles (staurosporine and relatives) whose
  types depend on the Kekule structure, and 2 with a four-coordinate
  hypervalent sulfur, whose torsions depend on how RDKit read the molecule.
  Minimized from the same start (2,000 iterations at most), the same 5
  end apart, and 1 more under MMFF94 (a carbohydrate with 43 heavy atoms)
  reaches another local minimum, 1.4 kcal/mol above RDKit's; every other
  molecule ends within 0.05 kcal/mol of RDKit's energy.

What differs is around it:

- **Hybridization is that of the molecule as it stands**, as for UFF
  (above): the aromaticity model and the torsion terms look at RDKit's
  hybridization, and zchem computes it from the molecule when asked. RDKit
  takes a four-coordinate hypervalent sulfur (`CS(O)(O)C`, `C[SH](C)C`)
  read from a 3D block for sp3 and gets torsions about its bonds; from
  SMILES it is sp3d, with no torsions, which is zchem's answer from either.
  `compare_mmff.py` counts these as `rdkit_reread` (2 of 2,991).
- **The Kekule structure** that MMFF's aromaticity starts from is zchem's
  (`kekulize`), which can be another one than RDKit's where there are
  several. The aromaticity model counts exocyclic double bonds to rings
  found aromatic before, so that for most fused systems any Kekule
  structure gives the same result, but not for all: in an indolocarbazole
  RDKit itself gives the pyrrole rings aromatic types (NPYL, C5A, C5B) for
  some of its Kekule structures and benzene-like ones (NC=C, CB) for others.
  zchem's matching and RDKit's backtracking pick different structures for 3
  of 2,991 CCD molecules (`compare_mmff.py` marks such molecules `kekule`).
  Neither answer is more right than the other.
- **Rings** are zchem's relevant cycles, RDKit's its symmetrized SSSR, in
  another order. The order matters only for the charge of N5M nitrogens (an
  aromatic five-membered anion), shared among the N5M atoms of the first
  ring through the atom. No difference was seen.
- **Hydrogen counts are not adjusted.** RDKit's `setMMFFAromaticity` ends by
  turning the implicit hydrogens of aromatic heteroatoms into explicit
  counts; with hydrogens as atoms there are none, and zchem leaves the
  counts alone.
- **A molecule MMFF cannot type** gets no field (`error.MissingAtomTypes`);
  RDKit returns no properties (`MMFFGetMoleculeProperties` gives `None`).
  `zchem mmff` writes its types, with 0 for the atoms without one.
- **Corner cases of RDKit's code**: where RDKit's torsion lookup, retried
  with the secondary torsion type of a five-membered ring, reads past the
  four equivalence levels of an atom type, zchem stops (no parameters, so
  the empirical rule). When two atoms of a non-bonded pair sit on the same
  point RDKit's gradient returns at once, leaving out every pair after it;
  zchem pushes the pair apart and goes on.
- `optimize` and `ForceField.minimize` use the same BFGS as RDKit; from
  the same start they reach the same minimum (`compare_mmff.py --optimize`
  compares the final energies at 0.05 kcal/mol, the unit tests at 0.02).
- No constraints, no fixed atoms, no custom parameter files, no verbose
  output (RDKit's `MMFFVerbosity`).
- `embed.embed` can optimize with MMFF instead of UFF
  (`Options.force_field`, `zchem embed --force-field mmff94`). A molecule
  MMFF cannot type is then not optimized at all (RDKit's users choose UFF
  themselves in that case); the default stays UFF.

### 3D coordinates

`embed.embed` does what `EmbedMolecule` followed by `UFFOptimizeMolecule`
does, by the same route (distance bounds, triangle smoothing, metric-matrix
embedding in four dimensions, minimization of the distance and chirality
violations) and with RDKit's constants, but it is not ETKDG and not a
translation of RDKit's embedder. The coordinates are not RDKit's for any
seed. By design:

- **No torsion-angle preferences.** ETKDG biases torsions with terms fitted
  to crystal structures. zchem has three rules instead, applied in a
  minimization in 3D that follows the embedding: a saturated six-membered
  ring that is not bridged and not fused to a three- or four-membered ring
  is pulled to the chair nearer to its embedded shape (torsions of 55
  degrees with alternating signs); a single bond between sp3 atoms outside
  rings is staggered, and anti when the torsion is one between heavy atoms;
  three-coordinate sp2 atoms are flat. Secondary amides come out trans and
  esters Z through the distance bounds, as in RDKit. Everything else
  (biaryl twists, the conformation of tertiary amides, five- and
  seven-membered rings, macrocycles) is left to distance geometry and UFF.
  Stretched chains are a choice of conformer, not a claim about the best
  one: RDKit's conformers of long chains are more varied. RDKit's torsion
  terms are available as a mode of their own (see "3D coordinates with
  ETKDG torsion preferences").
- **Which chair** a ring ends up in (which substituents are axial) is
  decided by the random start. `Options.conformers` (`--conformers N`)
  embeds several times and keeps the conformer with the lowest UFF energy.
- **The 3D stage** restrains every pair of atoms to its distance bounds in
  angstroms, bonds and angles ten times as firmly as the rest, and keeps
  the chirality terms; RDKit's 3D stage has distance constraints for bonds
  and angles, improper terms for sp2 atoms and its torsion terms.
- **Every pair of atoms** is in the error function of the embedding stages.
  RDKit leaves out pairs whose bounds are more than 5 A apart there (its
  `basinThresh`), which is most pairs of a large molecule.
- **A distance matrix that gives no metric matrix** is replaced by random
  positions in a box for that attempt; RDKit counts the attempt as failed
  (unless `useRandomCoords` is set). This is why zchem embeds long chains
  (lipids) that RDKit's default settings give up on.
- **The stereo check** is a reading of the result: chirality tags and
  cis/trans marks are perceived from the coordinates with the functions of
  the Molfile reader and compared with the input, after the embedding and
  again after UFF. RDKit tests signed volumes and the dihedral angle of
  each stereo bond. A conformer whose stereo UFF changed is thrown away and
  the molecule embedded again, up to five times; then the unoptimized
  conformer is returned.
- **Three-coordinate nitrogen with a mark** (`C[C@H]1C[N@]2CC[C@@H]1C2`,
  the bridgehead nitrogen of vinblastine) is embedded with the handedness
  the mark asks for, and that is checked on the signed volume, because
  neither zchem nor RDKit reads such a centre from 3D coordinates: reading
  the conformer back gives the molecule without that mark.
- **A broken geometry is not returned.** A minimization can end with a bond
  far from its length or an sp3 atom pulled out straight (a chain caught on
  a ring, a restraint that could only be satisfied by collapsing an angle),
  and UFF can leave the ligands of a metal centre pushed into each other
  with an energy of millions. After the 3D stage and after UFF every bond
  has to be within 0.75 to 1.3 times its rest length and no two neighbours
  of an atom within 25 degrees of each other; at an sp2 or sp3 atom that is
  not a metal every angle has to lie between 40 and 155 degrees (135 at an
  sp3 atom, 170 at an atom in a three- or four-membered ring, where the
  nitrogen of a bicyclic beta-lactam or a spiro atom opens that far); and
  the UFF energy has to stay below 1,000 kcal/mol per atom. A conformer
  that fails is thrown away. RDKit has no such check; its UFF step returns
  what the minimizer ends in.
- **Looser bounds on failure.** When the bounds contradict each other, or a
  quarter of the attempts failed, the chairs and staggered bonds are given
  up; after half of them, every torsion restriction except marked double
  bonds. RDKit retries with the same bounds.
- **Attempts** are limited to ten per atom of a fragment, at most 200
  (RDKit: ten per atom). A molecule that cannot be embedded costs all of
  them, which takes minutes for a large one.
- **Fragments** are embedded separately, as in RDKit, and then placed side
  by side along x with 4 A between them. RDKit leaves them on top of each
  other at the origin.
- **Molecules with an atom UFF cannot type** (most metal centres with more
  than four or an odd number of electron pairs, dummy atoms) are returned
  as the 3D stage leaves them, and `Diagnostic.optimized` is false:
  optimizing would let the bonds to that atom stretch freely. RDKit
  optimizes what it can type.
- **Coordination centres** (five or more neighbours, or three or four with
  a hybridization other than sp, sp2, sp3) get wide bounds on the distances
  between and across their neighbours, angles from 80 degrees to straight,
  instead of RDKit's 105 or 135 degrees. Their geometry is whatever
  satisfies that; square-planar, trigonal-bipyramidal and octahedral
  stereo marks are not built (RDKit sets ideal angles from them).
- **Random numbers** are xoshiro256** seeded through SplitMix64, defined in
  `embed.zig`, and nothing depends on the order of a hash map. The same
  seed gives the same coordinates. To keep that true across platforms the
  embedder and the force field take sine, cosine, exponential and logarithm
  from `forcefield/detmath.zig` (series evaluated with additions and
  multiplications, accurate to a few units in the last place) instead of
  the C library, whose rounding differs between systems; square roots and
  the arithmetic are IEEE operations. `scripts/check_linux.py` compares
  the coordinates written on macOS (arm64) with those of Linux builds for
  aarch64 and x86_64 (musl, in a container): identical. Windows has not
  been run. The other functions of the C library zchem used to call
  (descriptors, layouts) now come from `src/libm.zig` for the same
  reason.
- Not there: several conformers as output, pruning by RMSD, coordinate
  maps and fixed atoms, the macrocycle and small-ring torsion sets,
  atropisomer marks.

`scripts/compare_embed.py` on 3,400 CCD molecules (3,000 at random
with up to 60 heavy atoms, and 400 harder ones: macrocycles, bridged ring
systems, eight or more stereocentres, three or more stereo double bonds),
against RDKit 2026.09.2 (ETKDGv3, then UFF with 1,000 iterations):

- **UFF energies.** 3,348 of RDKit's conformers have an energy to compare.
  zchem's differs by more than 10^-3 kcal/mol for 4, the iron-sulfur
  clusters described under "UFF"; for 9 (those 4 among them) RDKit gets a
  different energy from its own Mol block than from the SMILES.
- **Embedding.** RDKit embeds 3,353 molecules, zchem 3,399: every molecule
  RDKit embeds and 46 it gives up on (18 metal complexes and clusters, about
  20 lipids and other long chains, a few large flexible molecules). The one
  zchem failed as well, a Dewar pyrimidinone
  (`C1[C@@H]([C@H](O[C@H]1N2[C@@H]3C=CN3C2=O)COP(=O)(O)O)O`), is now
  embedded: an sp2 atom whose ring angles leave more than 170 degrees for
  its third angle (the nitrogen shared by two four-membered rings) is
  taken as pyramidal (125 degrees, no planarity constraint) instead of flat
  with two bonds on one line. Atoms in three-membered rings or bonded to a
  metal (pi complexes drawn with bonds, which embed as they are) keep the
  old rule. A fragment whose attempts fail the chirality check 40 times in
  a row is given up (`Diagnostic.gave_up`): on the CCD no molecule that
  embeds has more than 8 such failures, and the molecules that reach 40
  (marks that cannot be had together, some metal clusters) would fail all
  200 attempts. Other failures (geometry, tetrahedral centres) do not stop
  the attempts: molecules that embed after 180 geometry failures exist.
  Over all 49,540 OpenEye SMILES of the CCD (`zchem embed --verbose`, seed
  42) both changes leave every molecule that embedded with the same
  attempts and energy; two more embed (the Dewar pyrimidinone and a
  bicyclic azetidinone urea with the same nitrogen), 19 fail instead of
  21, and six of those stop after 40 attempts instead of 70 to 200.
- **Without UFF.** 43 of zchem's conformers are returned as distance
  geometry leaves them: 41 with an atom UFF cannot type, and 2 iron
  porphyrins with a tetrahedral mark on the iron (`[Fe@@]`), which UFF
  flattens every time.
- **Stereo.** RDKit reads all 3,399 conformers back, stereo from 3D, as the
  molecule it reads from the SMILES (centres and double bonds the SMILES
  leaves open not compared). zchem reads its own blocks back to the
  canonical SMILES of the input wherever the input has as many stereo marks
  as the geometry shows (3,148); 247 inputs leave something open and 4
  differ only in a three-coordinate nitrogen.
- **Energy.** Scored with RDKit's UFF, zchem's conformer and RDKit's own
  (3,316 molecules that both embed and UFF can type) differ per heavy atom
  by -0.43, -0.12, -0.01, 0.02, 0.20 and 0.39 kcal/mol at the 5th, 25th,
  50th, 75th, 95th and 99th percentile: half of zchem's conformers are
  lower than RDKit's. Five are more than 1 kcal/mol per heavy atom higher
  and five more than 1 lower. The high ones are other conformers, not
  broken ones: a pyranose in the chair with two axial substituents instead
  of one, two macrocycles in another fold, a vinblastine analogue, and a
  manganese-molybdenum cluster (877 against 405 kcal/mol).
- **Convergence.** RDKit's optimizer gains nothing on zchem's conformers
  (median and 99th percentile 0.0000 kcal/mol per heavy atom).
- **Bonds and angles.** The mean deviation from the UFF rest length is
  0.0105 A (RDKit 0.0107), from the UFF angle 1.81 degrees (RDKit 1.87). A
  bond more than 0.1 A off occurs in 9 molecules (RDKit 5), an angle more
  than 20 degrees off in 12 (RDKit 11), a contact below 1.5 A between
  atoms three or more bonds apart in none (RDKit 1).
- **Time.** 350 to 440 s for zchem and 660 to 770 s for RDKit on the 3,400
  molecules, single thread, in three runs with other work going on on the
  machine; both figures include the molecules that fail.
- **Determinism.** Two runs with the same seed write the same bytes.

### 3D coordinates with ETKDG torsion preferences

`embed.Options.torsions = .etkdg_v3` (`zchem embed --torsions etkdg_v3`;
`.sr_etkdg_v3` for srETKDGv3) replaces zchem's chair and staggering terms
by RDKit's: the experimental torsion preferences (`embed_torsions.zig`,
the tables of `torsionPreferences_v2.in` and `_macrocycles.in`, or
`_smallrings.in` for srETKDGv3, generated by `scripts/gen_torsion_prefs.py`)
and the basic-knowledge terms, in RDKit's 3D force field
(`construct3DForceField`: the torsion terms, UFF inversions at three-coordinate
sp2 C, N and O scaled by 10, flat-ring torsions of 100 kcal/mol on
cos 2 phi, bonds and angles held within 0.01 A of their current lengths,
angles at sp2 centres within their bounds, triple bonds and allenes held
straight, every other pair within its bounds at force constant 10), one
round of 300 minimizer steps, and RDKit's planarity check (the inversion
and linear-angle energy at most 0.7 per sp2 centre). The 4D stages, the
bounds (at zchem's `standard` tier) and the checks are zchem's.

`scripts/compare_torsions.py` (part `prefs`): on 2,000 organic molecules
with their hydrogens as atoms, `zchem embed --exp-torsions` assigns the
same pattern to the same bonds as `rdDistGeom.GetExperimentalTorsions`
with the ETKDGv3 and the srETKDGv3 parameters (12,336 and 18,860 torsions,
none missing or extra, parameters identical). Differences:

- **End atoms of a torsion.** RDKit takes the first match of a pattern
  through a bond, in the order its matcher finds matches; zchem's matcher
  finds them in another order, so for 296 of the 12,336 torsions (1,470
  of 18,860 with the small-ring patterns) the term is measured from other
  end atoms the pattern also matches (another substituent of an sp3
  carbon, the other neighbour on a double bond). Neither choice is RDKit's
  intent; the term is the same.
- **Forced amides and esters** (RDKit's `path14Configs` with `isForced`)
  come from zchem's own test of secondary amides and esters on bonds
  outside rings (`chainTorsion`); RDKit also forces trans amides inside
  macrocycles (`useMacrocycle14config`), which zchem's bounds do not, so
  those get only the macrocycle patterns.
- **Rings** for the bridged-system exclusion and the flat-ring terms are
  zchem's relevant cycles.
- **No chirality terms in 3D**, as in RDKit's `minimizeWithExpTorsions`;
  the chirality checks follow it as in the default mode.
- **The rest of the embedder** is zchem's (bounds, 4D stages, random
  numbers, checks, UFF afterwards by default), so the coordinates are not
  RDKit's.

Quality (part `quality`, 2,000 molecules; RDKit's reference is the lowest
UFF energy of 20 ETKDGv3 conformers, each UFF-optimized): with the default
UFF step both modes give the same failures (2 bridgehead nitrogens with a
mark no geometry has, which RDKit cannot embed either) and no stereo
mismatch; median energy above the reference 0.041 (default) and 0.067
kcal/mol per heavy atom (ETKDG), median TFD to it 0.18 and 0.20, heavy-atom
RMSD 1.58 and 1.60 A. Straight from distance geometry (`--no-optimize`)
the ETKDG mode is where RDKit's ETKDGv3 is: median UFF energy 0.04
kcal/mol per heavy atom above RDKit's first conformer (the default mode
0.95), median TFD to the reference 0.233 (RDKit's own first conformer
0.231, the default mode 0.385).

### Standardization

`zchem.standardize` follows `rdMolStandardize` throughout. The parts
described in this section are the fragment chooser, the uncharger and the
two compositions built from them without RDKit's clean-up; the other parts
(metal disconnection, reionization, fragment removal, `Cleanup` and the
parents built on it) and the tautomers have sections of their own below.
The correspondence is:

| zchem | RDKit |
| --- | --- |
| `fragments` | `Chem.GetMolFrags(mol, asMols=True)` |
| `largestFragment` | `LargestFragmentChooser(...).choose(mol)` |
| `Uncharger.uncharge` | `Uncharger(...).uncharge(mol)` |
| `fragmentParent` | `FragmentParent(mol, skipStandardize=True)` |
| `chargeParent` | `Uncharger().uncharge(LargestFragmentChooser().choose(mol))` |
| `Normalizer.normalize` | `Normalizer().normalize(mol)` |
| `Normalizer.normalizeInPlace` | `Normalizer().normalizeInPlace(mol)` |
| `MetalDisconnector.disconnect` | `MetalDisconnector(options).Disconnect(mol)` |
| `Reionizer.reionize` | `Reionizer().reionize(mol)` |
| `FragmentRemover.remove` | `FragmentRemover(...).remove(mol)` |
| `Standardizer.cleanup` | `Cleanup(mol)` |
| `Standardizer.parent(.fragment, skip)` | `FragmentParent(mol, skipStandardize=skip)` |
| `Standardizer.parent(.charge, skip)` | `ChargeParent(mol, skipStandardize=skip)` |
| `Standardizer.parent(.isotope, skip)` | `IsotopeParent(mol, skipStandardize=skip)` |
| `Standardizer.parent(.stereo, skip)` | `StereoParent(mol, skipStandardize=skip)` |
| `Standardizer.parent(.tautomer, skip)` | `TautomerParent(mol, skipStandardize=skip)` |
| `Standardizer.parent(.super, skip)` | `SuperParent(mol, skipStandardize=skip)` |
| `Standardizer.standardizeSmiles` | `StandardizeSmiles(smiles)` |
| `tautomer.TautomerEnumerator.enumerate` | `TautomerEnumerator().Enumerate(mol)` |
| `tautomer.TautomerEnumerator.canonicalize` | `TautomerEnumerator().Canonicalize(mol)` |
| `removeStereo` | `Chem.RemoveStereochemistry(mol)` |
| `removeIsotopes` | `IsotopeParent(mol, skipStandardize=True)` |
| `clearAtomMaps` | `atom.SetAtomMapNum(0)` on every atom |

`ChargeParent(mol, skipStandardize=True)` is that composition followed by
`cleanup`. On the first 6,000 molecules of the salt set described below the
composition gives the same molecule as `ChargeParent(mol,
skipStandardize=True)` for 5,943 of 5,996 and as `ChargeParent(mol)` for
5,920; the rest are molecules RDKit's normalizer or reionizer rewrites.

Within that scope the two agree except in the following points.

- **Results are sanitized.** RDKit's `Uncharger` changes charges and
  hydrogen counts and returns the molecule as it is: aromatic flags stay on
  a ring that is no longer aromatic (cyclopentadienide `c1ccc[cH-]1` comes
  back as `c1cccc1`, a SMILES nothing can read), and a chiral tag stays on
  an atom that is no longer a centre (`C[N@H+](CC)C(C)C` comes back as
  `CC[N@](C)C(C)C`). Written as SMILES in that state a molecule can even
  lose an atom's hydrogen: `[Mo@@-]` neutralized to `[Mo@@H]` is written
  `[Mo]` when the molecule has other fragments. zchem runs the tail of its
  reader pipeline after every change (sanitization, stereo clean-up), so
  the result is cyclopentadiene and the amine has no mark. RDKit arrives at
  the same molecules once `SanitizeMol` and `AssignStereochemistry(cleanIt,
  force)` have run, which is what the comparison does to its results.
- **A site whose neutral form would break the valence rules stays
  charged.** RDKit gives hexafluorophosphate a hydrogen
  (`F[P-](F)(F)(F)(F)F` to `F[PH](F)(F)(F)(F)F`), likewise
  hexafluoroarsenate and a pentacoordinate silicate, and then cannot
  sanitize or read back what it made. zchem checks the valence first and
  counts such a site as one that cannot be neutralized, both when it
  decides how many anions have to stay and when it protonates them: the
  salt of a betaine with hexafluorophosphate,
  `F[P-](F)(F)(F)(F)F.C[N+](C)(C)CC(=O)[O-]`, becomes the hexafluorophosphate
  of the acid.
- **Cations are chosen by canonical rank too.** With `canonicalOrder` RDKit
  ranks the anions it protonates, so that the ones left to balance a
  quaternary nitrogen do not depend on the atom order. The cations are
  taken in atom order, and that matters as well: when the molecule turns
  neutral before all of them are deprotonated (two ammonium groups and one
  anion that stays, such as a borate `[B-]`), RDKit's result depends on
  which is written first. zchem ranks both lists.
  `UnchargeOptions.canonical_order = false` uses atom order for both and
  then agrees with `Uncharger(canonicalOrder=False)`.
- **Choices by canonical rank fall differently.** Which sites keep their
  charge is decided by canonical atom rank in both toolkits, and the ranks
  are not the same (see "Canonical SMILES strings differ"). They mostly
  fall the same way (both keep the carboxylate nearer the nitrogen in
  `C[N+](C)(C)CC(C(=O)[O-])CCC(=O)[O-]`), but not always: of the three
  alkoxides in `[Li+].[NH3+][C@H]1C=C(C[O-])C[C@H]([O-])[C@H]1[O-]` RDKit
  keeps the ring alkoxide further from the amine and zchem the one next to
  it. Each result is independent of the input order within its toolkit,
  but a registration system must not mix the two. The same holds for the last tie-break of the
  largest fragment, the SMILES of the fragment: of two fragments with the
  same number of atoms and the same weight (isomers; the two enantiomers of
  a racemate written as two fragments) each toolkit keeps the one whose
  SMILES sorts first in its own canonical form.
- **The weight of a fragment is summed exactly.** RDKit adds
  `100 * Z + isotope - 0.1 * charge` per atom in doubles and compares the
  sums for equality before it falls back on the SMILES. zchem sums tenths
  as integers, so that fragments of the same composition tie whatever the
  order of their atoms. No molecule was found where this changes the
  result.

Kept as RDKit has them, although they may surprise:

- The largest fragment is the one with the most atoms *including
  hydrogens*, then the highest "weight" by the formula above. Ethylamine
  (10 atoms) beats trifluoroacetic acid (8), methylammonium beats sulfate.
  `LargestFragmentOptions.heavy_atoms_only` is RDKit's
  `largestFragmentChooserCountHeavyAtomsOnly`.
- The number of anions the uncharger neutralizes is the number of anionic
  sites minus the positive charge that cannot be removed. When that is
  negative (`[Fe+3].CC(=O)[O-]`) every anion is neutralized, not none; when
  it is zero (`[Na+].CC(=O)[O-]`) none is.
- Only charges of -1 are neutralized: `[O-2]` and `[S-2]` stay.
- Hydrides count: `[BH4-]` becomes `B`, a carbocation takes up a hydride,
  and a metal anion gets a hydrogen (`[Fe-]` to `[FeH]`) unless
  `protonation_only` is set.

Not reproduced: RDKit collects the charged sites with `SubstructMatch`,
which stops at 1,000 matches, so a molecule with more than 1,000 sites of
one kind is only partly neutralized. zchem has no such limit.

`scripts/compare_standardize.py` runs every operation in both toolkits and
compares RDKit canonical SMILES of the results; it also repeats every zchem
operation on two shuffled atom orders. Over the CCD (49,230 molecules both
toolkits read the same way) and over a set of 36,726 salts and charged
variants made from it (`scripts/gen_salt_set.py`: counter-ions, acids and
solvents added, acidic and basic groups ionized, amines quaternized or
oxidized, racemates), no operation gives a different molecule except in the
classes above:

| operation | CCD: invalid in RDKit | CCD: rank | salts: invalid in RDKit | salts: rank |
| --- | --- | --- | --- | --- |
| fragments | 0 | 0 | 0 | 0 |
| largest fragment (also with `preferOrganic`), fragment parent | 0 | 0 | 0 | 53 |
| uncharge (also with `protonationOnly`) | 1 | 4 | 264 | 331 |
| uncharge with `force` | 1 | 0 | 309 | 0 |
| uncharge with `canonicalOrder=False` | 1 | 0 | 269 | 0 |
| charge parent | 1 | 4 | 4 | 154 |
| stereo, isotopes, atom maps removed | 0 | 0 | 0 | 0 |

"Invalid in RDKit" are results RDKit cannot sanitize (the second point
above; in the CCD one molecule, O5W, with `[P-](=O)(=O)` groups). "Rank" are the choices of the
third and fourth point: the 53 are racemates and the like, where the two
toolkits keep different fragments of the same size. With `force` and with
`canonicalOrder=False` nothing is left to choose, and the results are the
same throughout. No zchem result depends on the atom order.

### Reactions

`zchem.reaction` is a port of RDKit's reaction SMARTS parser and of
`RunReactants`: the same templates give the same product sets, with the
same multiplicity (every mapping of a reactant template counts, symmetric
ones included). What a mapped product atom inherits, which bonds are kept,
which atoms are carried over or deleted, and the validation of a reaction
follow RDKit rule by rule. The differences are all in stereochemistry, in
the places where RDKit's result depends on the order in which atoms happen
to be written, and in what a "sanitized product" is.

**A stereocentre that loses a neighbour keeps its geometry.** When a
matched centre goes from four neighbours to three, RDKit keeps the chirality
tag after striking the lost bond from the atom's bond list. The tag is
relative to that list with the implicit hydrogen last, so the hydrogen ends
up where the lost neighbour was only if that neighbour stood at an even
distance from the end of the list. With `[C:1][Br]>>[C:1]`, RDKit turns
`F[C@](Cl)(Br)I` into `F[C@H](Cl)I` for 60 of the 120 orders its five atoms
can be written in and into `F[C@@H](Cl)I` for the other 60. zchem puts the
hydrogen where the neighbour was: `F[C@@H](Cl)I` for every order. The same
holds when the neighbour is cut off into another product
(`[C:1][Br:2]>>[C:1].[Br:2]`) or when a ring is opened at a stereocentre.

**A stereocentre that gains a neighbour keeps its geometry.** In the
opposite case, a centre with three neighbours and a hydrogen that gets a
fourth, RDKit strikes the new bond from the product atom's list and keeps
the tag. Where the new bond stands in that list is decided by how the
product template is written: `[C:1][O:2]>>[C:1](N)[O:2]` turns `F[C@H](Cl)O`
into `N[C@](O)(F)Cl`, and the same reaction written
`[C:1][O:2]>>[C:1]([O:2])N` into `N[C@@](O)(F)Cl`. zchem puts the new
neighbour where the hydrogen was, `N[C@@](O)(F)Cl`, however the template is
written. A reaction that means inversion has to say so with marks on both
sides, as for any other centre.

**A centre the template creates is configured only as far as the template
determines it.** A chirality mark on a product template atom that has none
on the reactant side creates a centre. The mark is relative to the template
atom's neighbours; the product atom then gets the reactant's unmatched
neighbours as well.

- With two or more neighbours the template does not mention, their order
  in the reactant decides the configuration in RDKit:
  `[C:1]=[O:2]>>[C@:1]([OH:2])C#N` gives one enantiomer of
  `N#CC(O)(F)Cl` for half of the atom orders of `FC(=O)Cl` and the other
  for the other half. zchem gives the product without a configuration.
  Map the neighbours (`[C:1](=[O:2])([#6:3])[#6:4]>>[C@:1]([OH:2])([#6:3])([#6:4])C#N`)
  to get one; that form agrees with RDKit.
- With one such neighbour the two agree: it comes after the template's
  neighbours, and an implicit hydrogen after it.
- A hydrogen written in the bracket takes its place in the order as in
  SMILES (see "SMARTS chirality reads the same wherever it is written").
  RDKit only accounts for it on atoms with three template neighbours, so
  on an atom with two it gives `[C@H:1]([OH:2])C#N` and
  `N#C[C@H:1][OH:2]`, which describe the same arrangement, opposite
  products: `C[C@H](O)C#N` and `C[C@@H](O)C#N` from acetaldehyde. zchem
  gives `C[C@@H](O)C#N` for both, which is what the SMARTS says with the
  methyl group in the one place left.

**A double bond keeps its configuration when any of its substituents
does.** RDKit stores the configuration of a double bond relative to one
neighbour on each end. When that neighbour is not in the product it falls
back on the other substituent of the same end, which is on the opposite
side; when the neighbour is in the product but no longer attached, it gives
up. So `[C:2]-[N:1]>>[N:1].[C:2]` (two products) turns `CC(/N)=N/C` into
`C/C=N/C`, and `[C:2]-[N:1]>>([N:1].[C:2])` (the same pieces as one product)
into `CC=NC`; and whether cutting off a substituent costs the configuration
depends on which of the two substituents RDKit had picked as reference.
zchem falls back on the other substituent in both cases.

**"No directions written" means unspecified for every reactant.** A double
bond in a product template with a neighbour written on each end and no `/`
or `\` gets no configuration (`[C:1][C:2]=[C:3][C:4]>>[C:1][C:2]=[C:3][C:4]`
turns `C/C=C/CO` into `CC=CCO`; write `[C:2]=[C:3]` without neighbours to
keep it). RDKit clears a flag on the bond the first time it looks at it,
which is while it adds the first reactant; if the bond's atoms come from a
later reactant, the reactant's configuration is copied after all.
`[C:1][OH:2].[C:5][C:3]=[C:4][C:6]>>[C:1][O:2].[C:5][C:3]=[C:4][C:6]` on
methanol and `C/C=C/C` keeps the configuration in RDKit, and loses it when
the two reactant templates are swapped. zchem applies the rule whichever
reactant the bond comes from.

**Sanitized products are what a reader would give.** `runReactants`
returns products as RDKit does: not sanitized, template atoms first.
`sanitizeProduct` (and `zchem react` without `--no-sanitize`) then runs the
tail of the reader pipeline, not just `SanitizeMol`: hydrogen atoms a
template created are folded into counts (`[C:1]=[O:2]>>[C:1]([H])[O:2][H]`
gives `CCO` with three atoms), and stereo marks that describe nothing are
removed (a tag left on a centre that now has two identical neighbours).
RDKit's `SanitizeMol` keeps both until the molecule is written and read
again.

**A bond without an order becomes a zero-order bond.** A product template
bond that names no order (`@`, or `~` between atoms that were not bonded
in the reactant) has type `UNSPECIFIED` in RDKit, which is written `~` and
does not survive a round trip. zchem makes it a zero-order bond (see
"Zero-order bonds"). Such products are not compared.

Not reproduced, because the result is an error or arbitrary in RDKit:

- RDKit raises an exception out of `RunReactants` for some inconsistent
  templates (a map number that occurs twice in the products with
  neighbours that occur once, so that there are fewer copies of one end of
  a bond than of the other). zchem adds the bonds it has both ends for.
- Where a product atom writes two different charges, hydrogen counts or
  isotopes (`[N+,N-:1]`), both count one validation warning and take the
  first; which one is first is decided by walking the expression tree
  breadth first, and zchem's tree need not have the shape of RDKit's.
- A product atom whose bracket starts with a bare isotope (`[13&C:1]`) has
  no element in RDKit and takes the reactant's; zchem reads it like
  `[13C:1]`.

Kept as RDKit has them, although they may surprise:

- An atom keeps the hydrogen count it was written with when the reaction
  does not change its number of bonds in the templates. `[C@:1][OH:2]>>[C:1]=[O:2]`
  fails on `C[C@H](O)CC` (the carbon keeps its one hydrogen and has five
  bonds), and an unmatched atom written in brackets that loses a matched
  neighbour becomes a radical. Write the count in the product template
  (`[CH0:1]`) or leave the hydrogens to the valence model by changing the
  number of template bonds.
- The hydrogen count, charge and isotope a product atom writes are
  collected from anywhere in its expression, negation ignored: `[N;!H0:1]`
  in a product sets the count to zero.
- `[#6:1]`, `[C:1]` and `[c:1]` in a product name an element and an
  aromaticity; `[*:1]`, `[C,N:1]`, `[!C:1]` and `[D2C:1]` (anything whose
  bracket does not start with an element) take both from the reactant.
  Nothing is inherited when the element changes.
- An aromatic bond makes its atoms aromatic, so a ring atom matched as
  `[#6:1]` is aromatic again in the product through the ring bonds that
  are carried over.
- Chirality marks on template atoms with fewer than three neighbours are
  compared as written (`@` against `@@`), without regard to the order of
  the neighbours.
- At most 1,000 matches per reactant and 1,000 product sets
  (`RunOptions.max_products`).

One more thing is the same in both and looks like a difference when
results are compared: a reaction can leave aromatic bonds on a ring system
that has no aromatic form (`([#6:1].[#6:2])>>[#6:1]-[#6:2]` bonds two atoms
of a benzene ring to each other). Sanitization then has several Kekule
structures to choose from that are different molecules, and both toolkits
choose by atom order.

`scripts/compare_reactions.py` runs 524 reaction SMARTS in both
toolkits: named reactions written for the test (amide coupling, ester
hydrolysis, Suzuki coupling, reductive amination, SN2 with inversion and
retention, Diels-Alder, deprotections, ring closures and openings),
RDKit's normalization transforms, the RECAP, BRICS and heterocycle
enumeration reactions of its Python package, and every reaction SMARTS in
its reaction tests. The reactants are CCD molecules that match, and product
sets are compared as multisets of RDKit canonical SMILES.

Of the 524, both toolkits reject 64 (strings from the tests that are not
valid reaction SMARTS) and read 460; they count the same validation errors
and warnings for every one, 6 of them invalid. 326 have matching molecules
in the CCD. With up to 40 reactant tuples each:

| | reaction/reactant pairs |
| --- | --- |
| compared (175,392 product sets) | 11,707 |
| same multiset of product sets | 11,293 |
| differ in stereo RDKit sets by one of the order-dependent rules above (`rd_rule`) | 373 |
| RDKit's result changes when the reactant's atoms are renumbered (`rd_order`) | 3 |
| a product RDKit cannot sanitize (`rd_unreadable`) | 38 |
| anything else (`differ`, `stereo`, `z_fail`) | 0 |

For the 373 the script checks the explanation: it inverts or clears, in
RDKit's product, exactly the centres and bonds the rules above are about
(a matched centre whose number of neighbours changes, and so on) and
requires zchem's product among the results. All of them are centres that
gain or lose a neighbour, mostly through test reactions that join or cut
arbitrary carbon atoms (`[C:1].[C:2]>>[C:1][C:2]`), and a few double bonds
that lose their reference. The 3 are polyenes in which the reaction makes
one double bond unspecified while its neighbours keep their configuration;
RDKit gives different products for different atom orders of the same
reactant there (the script tries six), so it is no reference. The 38 are
one test reaction, `[O:1].[H+]>>[O:1]->[H+]`: a dative bond to a
proton, which RDKit does not accept and zchem does.

Left out are 86 pairs for which RDKit stops at its limit of 1,000 product
sets (which sets it has by then depends on the order of the matches) and
400 with a product bond of unspecified order. No zchem result changes when
the reactants are written in another atom order, except in the Kekule
structure of 4 products of the kind described above.

### Reaction files, utilities, fingerprints and enumeration

`zchem.reaction_io`, `reaction_mdl`, `reaction_utils`,
`reaction_fingerprint` and `reaction_enumerate`, checked by
`scripts/compare_reaction_extras.py`.

- **Numbers wider than the V2000 columns.** A template with an atom-map
  number, mass number or R-group number above 999 is written as V3000
  (a Mol block with a mass number above 9999 likewise): RDKit writes them
  into V2000 columns they overflow, and the block reads back with other
  numbers.
- **Reaction SMARTS text.** `writeSmarts` keeps each atom's and bond's
  SMARTS as it was read (`[N;!H0:3]`, not RDKit's `[N&!H0:3]`) and walks
  each template depth-first from atom 0. The text differs from
  `ReactionToSmarts`; RDKit reads it back into the same templates (460 of
  460 reactions). Multi-fragment agents are written without parentheses:
  RDKit writes `>(C.N)>` but cannot read it, and reads agents as one
  molecule split into fragments anyway.
- **Reaction SMILES** are canonical per template in zchem's canonical
  SMILES, so the templates sort in another order than in RDKit's
  `ReactionToSmiles` (the reactions are the same: 125 of 125). Reactant
  order matters when the reaction is run; it follows the sort.
- **RD files.** RDKit has no RD file reader; zchem reads and writes
  `$RDFILE` with `$RFMT`, `$DTYPE` and `$DATUM` (molecule records are
  skipped).
- **What RDKit's own round trip loses.** RDKit writes a radical on a query
  atom of a V3000 template as a SMARTSQ group `[#6&*]` that reads back
  without the radical. zchem's copy reads like RDKit's original
  (`rd_loss`, one test file).
- **Running reactions read from RXN files.** RDKit turns off "implicit
  properties" for RXN templates: a product atom takes charge, isotope and
  hydrogen count from the template, and query atoms (`R#`, `*`, lists)
  have no implicit hydrogens, so RDKit's products are often radicals
  (`[C]Br`), cumulenes or cannot be sanitized. zchem's engine sets charge
  and isotope from the template but keeps the reactant's hydrogens as for
  SMARTS reactions (its reaction engine has no other mode). Product bonds
  of RXN query types 5 to 8 take the reactant's order, as in RDKit. The
  `run` part of the script reports these as informational counts.
- **SanitizeRxn on SMARTS templates.** RDKit perceives aromaticity on the
  SMARTS templates as if their query atoms had no hydrogens, so
  `[C:1]1[C:2]O1` or a diketopiperazine product ring becomes aromatic and
  the products change (an oxirene). zchem aromatizes only plain atoms and
  bonds (SMILES and RXN templates) and leaves SMARTS templates alone
  (`rd_aromatized`, 2 reactions).
- **ReduceProductToSideChains.** RDKit removes the template atoms and
  appends the bond to the dummy atom at the end of a centre's bond list
  without fixing its chiral tag, so the configuration it reports depends on
  where the template bond was; it also drops a double bond's configuration
  when its reference atom was a template atom. zchem puts the dummy in the
  place of the template atom for both (`dummy_stereo`: 68 of 475 product
  sets; equal once the stereo next to dummies is left out).
- **Fingerprint types other than the defaults.** The defaults (atom pairs
  for the difference fingerprint, the pattern fingerprint for the
  structural one) and the atom-pair and torsion options are bit- and
  count-identical. Morgan and RDKit path fingerprints of templates are
  not: zchem has no bond type for RDKit's `UNSPECIFIED` (`~`, `@`), and the
  path fingerprint does not treat query atoms and bonds as RDKit does.
- **Structural fingerprint sizes.** Each part is folded at its own size
  (reactants and products half of what is left after the agents' share),
  and with atom pairs and torsions every part needs at least 5 bits for
  count simulation. RDKit raises in the middle of a reaction whose part is
  too small; zchem checks every part before it starts (`zchem rxn fp`
  names the smallest size that works). Without agents (`--no-agents`,
  `include_agents = false`) an odd size leaves one bit for the agents:
  RDKit fingerprints the agents into it anyway, zchem leaves it empty.
- **Enumeration.** `EvenSamplePairsStrategy` is not implemented. The other
  strategies use RDKit's generator and agree step by step.
- **Molfile query features** read: atom lists, `A`, `Q`, `X`, `M` (and the
  `H` forms, approximated), `*`, `R`, `R#` with `M  RGP`, query bond types 5
  to 8, ring/chain topology, `HCOUNT` and the hydrogen-count column,
  V3000 SMARTSQ groups and Marvin's `M  MRV SMA`. Substitution, ring-bond
  and unsaturation counts (`M  SUB`, `M  RBC`, `M  UNS`) are ignored.

### Standardization: the normalizer

`standardize.Normalizer` is RDKit's `Normalizer` with its 22 default
transforms, run through `zchem.reaction` by RDKit's procedure
(`Normalizer::normalize`): fragment by fragment, the first transform that
changes the fragment into something new is applied and the list started
over, up to 200 times; applying a transform means running it up to 20 times
on its own product. Two points differ:

- **The result is sanitized**, as for the uncharger (see "Standardization").
- **Where a transform fits at several places with different results, each
  toolkit takes the product whose own canonical SMILES sorts first.** The
  transform is then applied again to that product, so places that do not
  compete are all rewritten whichever comes first. Places that compete for
  the same atoms are not: a guanidine written as a carbocation,
  `NC(=O)[C@@H](N)CCCN[C+](N)N`, fits "C/S+N to C/S=N+" with any of its
  three nitrogens taking the double bond, and RDKit ends at
  `NC(=O)[C@@H](N)CCC[NH+]=C(N)N` where zchem ends at
  `NC(=[NH2+])NCCC[C@H](N)C(N)=O`: two forms of the same cation, each a
  fixed point of the other toolkit's normalizer. Neither result depends on
  the atom order.

`scripts/compare_reactions.py` compares the two normalizers on the CCD
(49,230 molecules) and on 2,003 inputs made for the purpose: a list of
charged and odd forms, and CCD molecules in which a group was rewritten
into a form the normalizer changes back (pentavalent nitro groups,
sulfoxides and sulfones in either form, N-oxides, azides, zwitterionic
amides and vinylogous amides, cations moved to the other nitrogen of an
amidine, carbocations next to nitrogen). RDKit's normalizer changes 1,614
of the 51,233; zchem gives the same molecule for all but 2, which are the
guanidine above and a cyclic one of the same kind.

### Standardization: metals, reionization, salts, clean-up and parents

`standardize.MetalDisconnector`, `Reionizer` and `FragmentRemover` are
RDKit's (`Metal.cpp`, `Charge.cpp`, `Fragment.cpp`) with their default
patterns, acid-base pairs, charge corrections and salt list, and
`Standardizer` composes them as `MolStandardize.cpp` does: `cleanup` is
hydrogen removal, metal disconnection, normalization, reionization and
stereo clean-up; every parent runs it first unless `skip_standardize` is
set; the charge, tautomer and super parents run it once more at the end.
They differ from RDKit in these points.

- **Results are sanitized**, as for the uncharger. RDKit's metal
  disconnector, reionizer and fragment remover hand back what they edited.
- **The clean-up normalizes one place at a time**, as RDKit's
  `normalizeInPlace` does (the first transform that fits is applied at one
  match and the list is started over, without the memory of products
  `Normalizer.normalize` has). Of several places zchem takes the one whose
  product's canonical SMILES sorts first, RDKit its first match. A transform
  none of whose products can be kekulized is passed over; RDKit applies it,
  fails to sanitize the result, logs that and goes on with it. For three
  CCD molecules (7JI, 7OB, MZP: a 1,3-separated charge recombined into a
  pyrimidinedione) that leaves RDKit with a ring it can neither write as a
  SMILES it reads back nor sanitize as it is: sanitized anyway, it comes
  back saturated, with six hydrogens more (C19H12 to C19H18 for 7JI). The
  comparison counts these as `rd_unreadable`, also for the parents RDKit
  makes from such a clean-up result: its charge and super parents sanitize
  on the way and are the saturated molecule (for MZP an imidazolidinone,
  `NC(=O)C1NCN(...)C1=O`, where zchem gives the hydroxyimidazole).
- **Molecules are sanitized between the steps of the clean-up**, which RDKit
  does not do. It matters for metallocenes written with a bond from the
  metal to each ring carbon: once those bonds are cut, RDKit's reionizer
  sees the rings in the Kekule form of the input, as aliphatic carbons, and
  moves protons onto and off them by the aliphatic patterns of its table
  (`sp3-carbon hydrogen`, `alpha-carbon-hydrogen-keto group`); zchem sees
  cyclopentadienide rings and uses the `cyclopentadiene` pair. The results
  are different protomers. The comparison checks this by composing RDKit's
  own steps with `SanitizeMol` between them (`unsanitized` when that gives
  zchem's result).
- **Choices RDKit makes in atom order are made by canonical rank.** The
  reionizer takes, of the places an acid or base pattern fits, the atom in
  the lowest symmetry class, and among equivalent atoms the one that took
  part in the latest proton move (RDKit takes its first match). The metal
  disconnector hands out the charge of a ligand bound to several metals in
  the order of the metals' canonical ranks and works through the ligands in
  that order (RDKit uses atom indices): which atoms of an iron-sulfur
  cluster end up `[Fe+2]` and which `[Fe+3]` depends on how RDKit's input is
  written, and 27 CCD molecules gave different results in different atom
  orders before this. `ReionizeOptions.canonical_order` and
  `MetalDisconnectorOptions.canonical_order` (`--no-canonical-order`) go by
  atom order instead; the comparison reruns zchem that way for every result
  that differs, and counts it as `rank` when that gives RDKit's.
- **A cut bond at a stereocentre keeps the geometry**: the lone pair takes
  the place of the lost neighbour. RDKit's `removeBond` leaves the tag as it
  is, relative to the shortened list.
- **Haptic dummy atoms** (`removeHapticDummies`) are not looked for: zchem's
  Molfile reader rejects multi-centre bonds, so no molecule has them.
- **Whether an atom gets implicit hydrogens after losing its bond to a
  metal depends on how it was written**, in both toolkits: a ring carbon of
  a ferrocene written `C` gets its hydrogen back, one written `[C]` (as
  canonical SMILES write a carbon bound to a metal without hydrogens)
  becomes a radical. The self check therefore compares shuffled spellings
  of zchem's canonical SMILES with that SMILES, not with the input.

Kept as RDKit has them: the charge corrections apply only to lone,
uncharged alkali and alkaline earth atoms and chlorine; the reionizer moves
a proton from the strongest protonated acid to the weakest ionized base only
while the acid is the stronger, and never swaps the same two atoms twice;
the fragment remover leaves the last fragments when a pattern would remove
all of them (`leave_last`) and stops there, and only removes a fragment
whose atom and bond counts equal the pattern's, so aromatic pyridine is not
removed by the Kekule pattern of the list.

**Enhanced stereo groups** go with their atoms through every step, as in
RDKit: fragments split a group, the normalizer's products (through
`reaction.zig`, RDKit's `copyEnhancedStereoGroups`), the uncharger,
reionizer, metal disconnector and fragment remover keep them, the stereo
and super parents drop them. A member whose chirality a step removes leaves
its group; RDKit leaves it in (the tautomer canonicalization strips the
chirality of atoms that move hydrogens but not their group membership), and
the comparison prunes RDKit's groups the same way before it compares.

`scripts/compare_standardize.py` compares every operation; the results are
in the table below (CCD: 49,230 molecules; salts: 36,726; metals: the 839
CCD molecules with a metal that `MetalDisconnector` knows; stereo: 3,790
CCD molecules with stereocentres given AND, OR and absolute groups, compared
as CXSMILES with `--cx`). Columns not shown are 0.

| operation | CCD | salts | metals | stereo groups |
| --- | --- | --- | --- | --- |
| metal disconnection (also with `splitGrignards`, `splitAromaticC`) | rank 17 | rank 4, both fail 24 | rank 17 | 0 |
| reionization | rank 2 | rank 452 | rank 1 | 0 |
| reionization in input order | rank 1 | rank 42 | 0 | 0 |
| fragment removal | 0 | 0 | 0 | 0 |
| clean-up | unreadable 3, rank 79 | unreadable 19, rank 479, both fail 24 | rank 77 | rank 3 |
| fragment parent | differ 3, unreadable 3, rank 48, unsanitized 10 | differ 10, unreadable 19, rank 454, unsanitized 10, both fail 24 | differ 3, rank 46, unsanitized 10 | rank 3 |
| charge parent, `skipStandardize` | unreadable 3, rank 82 | unreadable 4, rank 181, self 1 | rank 77 | rank 3 |
| charge parent | unreadable 4, rank 11 | unreadable 23, rank 151, both fail 24 | rank 6 | 0 |
| isotope parent | unreadable 3, rank 79 | unreadable 19, rank 479, both fail 24 | rank 77 | rank 3 |
| stereo parent | unreadable 3, rank 79 | unreadable 19, rank 472, both fail 24 | rank 77 | rank 3 |

The operations of the section "Standardization" give the numbers given
there, unchanged; in the metal set they agree throughout, and in the stereo
set, compared with their groups, too. The stereo set shows `self` 2 for
every operation that keeps groups: two glycosides with 18 and 20 OR groups,
more than canonical CXSMILES settle exactly (see "Limits on large input").

- `rank`: the choices above; zchem in input order gives RDKit's result,
  or the result is RDKit's with the protons or charges on other atoms. In
  the clean-up rows this includes metallocene protomers of the next point
  (same skeleton, protons elsewhere): of the 79 in the CCD, 28 are what
  RDKit's own steps give with sanitization between them.
- `unsanitized`: the metallocene point above.
- `rd_unreadable`: the normalization point above, and hexafluorophosphate
  and the like from the uncharger (section "Standardization").
- `both_fail`: salts made by the test set generator that neither toolkit
  can disconnect (a protonated nitrogen that coordinates a metal).
- `differ`: in the CCD and metal sets LSI, RMD (ruthenocene and
  rhodocene amides) and PTT (a molybdopterin), whose largest fragment
  after the clean-up carries the protons the metallocene point above puts
  elsewhere, here in a way the composed check does not reproduce; in the
  salts, 9 salts with phosphate (55N, 7O9, A1CMG, A1H1V, CP1, LGG, LPI, PCD,
  V1C) where the clean-up moves a proton from one of two carboxylic acids
  of different fragments to the phosphate (`rank` in the clean-up row), so
  that the largest fragment keeps a different charge, and one racemate
  (WUH) whose two enantiomers tie.
- UW8, titanium tris(citrate), is a `rank` case. After disconnection its
  three citrates are equivalent, and the reionizer moves protons between
  them until a pair of atoms comes up a second time. Of equivalent atoms
  the reionizer takes the one moved last, then the one with the lowest
  canonical rank, the acid and the base from one canonical numbering, so
  which citrate gives a proton to which does not depend on the atom order:
  zchem's three citrates end with two negative charges each, RDKit's, which
  takes the first match in atom order, with one, two and three (the same
  for every order, since its first acid keeps giving until it has none
  left). Before, zchem's result depended on the order.

### Tautomers

`tautomer.TautomerEnumerator` is RDKit's `TautomerEnumerator` with its 37
transforms and its scoring (aromatic rings, the 12 substructure terms, minus
one for each hydrogen on P, S, Se and Te). The enumeration works through a
table of tautomers ordered by canonical SMILES, as RDKit's `std::map` does,
with the same limits (`max_tautomers`, `max_transforms`, both 1,000), the
same stripping of stereo at atoms and bonds that tautomerism touches, and
the same pass that strips tautomers found before an atom was known to be
involved. The differences:

- **Every mapping of a transform is applied.** RDKit takes one mapping per
  set of atoms, the first its search finds; when a pattern maps onto the
  same atoms from either end, which end gives up the hydrogen depends on
  the atom order, and so does RDKit's set: it finds 9 tautomers for some
  spellings of 05B and 11 for others. zchem finds all 11 for every spelling.
  `Options.all_mappings = false` (`--unique-matches`) does what RDKit does.
- **Each toolkit matches the transforms against its own canonical Kekule
  structure** of each tautomer. Where a transform fits only one of the
  Kekule structures, the sets differ: RDKit reaches
  `CNC(C(=O)O)C1=CC(O)C(=O)C=C1` from the catechol of
  `CN[C@@H](c1ccc(O)c(O)c1)C(=O)O` because its Kekule structure has the
  double bond between the two hydroxylated carbons, zchem's does not. Both
  choices are arbitrary; neither set is "the" set. `--all-kekule` enumerates
  over every Kekule structure (flipping alternating rings); the comparison
  counts a difference as `kekule` when both sets lie in that enumeration.
  The canonical tautomer can differ with it. For the 2-hydroxypyrimidinium
  of 5ZL (`C[n+]1ccc(OP(=O)(O)O)nc1O` without the sugar) RDKit's Kekule
  structure has the double bond from the hydroxylated carbon to the
  quaternary nitrogen, where no transform fits, so RDKit returns the
  input, the only tautomer it finds (score 103). zchem's has it to the
  other ring nitrogen, the 1,3 shift fits, and the result is the lactam
  `C[n+]1ccc(OP(=O)(O)O)[nH]c1=O` (score 105 by RDKit's own
  `ScoreTautomer`). Given the lactam, RDKit finds both and returns the
  lactam as well: its canonical tautomer depends on the tautomer it is
  given, zchem's does not.
- **Ties are broken by zchem's canonical SMILES.** Of tautomers with the
  best score and the same number of stereo marks RDKit takes the one whose
  RDKit SMILES sorts first, zchem the one whose zchem SMILES does (the two
  tautomers of 4-methylimidazole score the same; there both happen to take
  `Cc1c[nH]cn1`). The number of stereo marks is counted on cleaned-up
  stereo in zchem and on the marks the transforms left in RDKit, so that a
  centre that is none in one tautomer still counts in RDKit (DQA). The
  comparison counts these as `tie`: zchem's tautomer, stereo aside, is in
  RDKit's set and has RDKit's score.
- **A truncated enumeration** depends on the order of the table, which is
  the order of each toolkit's SMILES, and on the order of the matches; RDKit
  and zchem stop at different tautomers (`truncated`).
- **Each tautomer's stereo is cleaned up** (`reassignStereo` has no
  effect): tautomers are told apart by canonical SMILES, which need it.
- **Products are kekulized and perceived in canonical atom order**, so that
  whether a hydrogen can sit in an aromatic ring does not depend on the
  numbering (RDKit kekulizes canonically too).
- **Rings are zchem's relevant cycles** for the ring score; RDKit scores its
  symmetrized SSSR. They differ for cages only.
- Isotopic hydrogens are atoms in zchem, which no transform moves:
  `remove_isotopic_hs` has nothing to do.

RDKit's canonical tautomer can invert a stereocentre that tautomerism does
not touch: for 6IL (`O=C(N[C@H]1CC=C(...)CC1)C1CC1`, R) it returns the S
centre. zchem keeps it; the comparison counts such cases as `rd_stereo`.

The comparison runs on the tautomer set (`scripts/gen_standardize_sets.py
--set tautomer`: 7,005 CCD molecules of up to 40 heavy atoms with amides,
ketones and enols, ring NH, guanidines and amidines, oximes and nitroso
groups, lactams, each also as up to two other tautomers RDKit enumerates for
it, 19,429 in all), on the first 10,000 CCD molecules and on the metal set.
Results that differ are checked again (`kekule`, `mappings`, `tie` as
above); `differ` is what no check explains. The CCD column is from a later
run than the other two: without the molecules whose cage bridgehead marks
zchem drops, and with canonical tautomers whose InChI agree (as those of
any two tautomers do) checked for `kekule` like the rest.

| | tautomer set | CCD (first 10,000) | metals |
| --- | --- | --- | --- |
| compared | 19,429 | 9,942 | 839 |
| canonical tautomer: same as RDKit's | 19,182 | 9,833 | 826 |
| canonical tautomer: tie | 232 | 92 | 4 |
| canonical tautomer: truncated | 5 | 14 | 9 |
| canonical tautomer: kekule | 7 | 3 | 0 |
| canonical tautomer: RDKit inverts a centre | 3 | 0 | 0 |
| set: same as RDKit's | 18,900 | 9,562 | 804 |
| set: kekule | 433 | 194 | 3 |
| set: mappings | 6 | 64 | 0 |
| set: RDKit or zchem stopped at a limit | 90 | 122 | 31 |
| set: differ | 0 | 0 | 1 |

Enumerations stopped at a limit: RDKit's for 94 molecules of the tautomer
set, zchem's for 112, the same set came out for 22 of them; in the CCD
sample 171, 175 and 54. Within zchem no set, truncated or not, changes
with the atom order: the matches of a transform are applied in the
canonical order of their atoms. (Before, each product's stereo was
stripped at the atoms the matches applied so far had modified, which
decided its key, the order of the table and where a truncated enumeration
stopped; 9 truncated sets of the tautomer set changed with the atom
order, and GG4's canonical tautomer did.)
The one remaining set difference is BCL, a magnesium bacteriochlorophyll
with coordinate bonds: RDKit finds tautomers of the chlorin that neither of
zchem's wider enumerations reaches. RDKit's set has 130 tautomers, zchem's
20 (12 shared, compared without stereo); 80 of RDKit's put a hydrogen on a
ring nitrogen that still donates to the magnesium (`[NH]->[Mg+2]`, the
ring no longer aromatic), which no tautomer of zchem's has. Small models
(2-hydroxypyridine, an acetylpyrrolide and a dipyrrin bound to
`[Mg+2]`) give the same sets in both toolkits, so the step that leads
there was not found.

The parents built on the canonical tautomer differ in the same classes, plus
the `rank`, `unsanitized` and `unreadable` ones of the clean-up they run.
For the tautomer set: tautomer parent 15 rank, 232 tie, 5 truncated, 3
RDKit inverts a centre (with `skipStandardize`: 229 tie), 3 unreadable;
super parent 9 rank, 262 tie, 9 truncated (with `skipStandardize`: 17
rank, 259 tie). For the CCD sample the super parent has 4 rank, 144 tie,
32 truncated and 2 unreadable (7JI and 7OB, above), for the metal set 7
rank, 21 tie and 72 truncated. Nothing else differs.

On the stereo-group set, compared as CXSMILES, the canonical tautomer of
the 3,790 molecules is RDKit's, enhanced stereo groups included, except for
32 ties and 12 truncated enumerations. One result changes with the atom
order: 6ZL, whose 20 OR groups are more than canonical CXSMILES settle
exactly. (GG4, whose truncated enumeration changed with the atom order,
is settled by applying the matches in canonical order, above.) The
tautomer parent differs in 9 `rank`, 32 `tie` and 9 `truncated`
molecules, the super parent in 3, 48 and 27; nothing else differs.

### Maximum common substructure

`zchem.mcs.findMcs` answers the question `rdFMCS.FindMCS` answers, with the
same comparison options, but by a different search (a branch and bound over
bond correspondences in the style of McSplit instead of RDKit's seed
growing) and with a few definitions made symmetric. Where both searches
finish, the sizes agree except in these points (`scripts/compare_mcs.py`):

- **Maximizing atoms.** With `maximizeBonds=False` RDKit takes the result
  with most atoms, but prunes its search by the number of bonds a seed can
  still reach, as it does when maximizing bonds. A substructure with more
  atoms and fewer bonds than the best found so far (a chain against a ring
  system) is then never looked at, and RDKit reports one with fewer atoms.
  zchem bounds by atoms first. `C1CC2CCC1C2CCO` against
  `C1CC2CCC1C2.CCCCCCCO`: RDKit 7 atoms and 8 bonds (the bicycle), zchem 8
  atoms and 7 bonds (the chain).
- **Complete rings only.** RDKit checks that rings are closed in its query
  molecule only (the one with fewest bonds), and there a bond in two rings
  of RDKit's ring set may stay in the substructure while neither ring is
  complete. zchem requires every bond of the substructure that is a ring
  bond in the molecules to lie on a ring of the substructure itself, which
  is the same in every molecule. RDKit's answer then has ring bonds that
  close no ring of the substructure: one bond hanging off a closed ring, or
  a whole open stretch of a macrocycle (two macrocyclic lactams sharing 29
  atoms by RDKit's count, an anisole of 8 atoms by zchem's). On 2,467 cases
  of CCD molecules this happens in 6 (5 a ring bond hanging off a closed
  ring, one the open stretch of an ansamycin macrocycle). In 5 more RDKit
  finds no bond at all where zchem's answer is a single chain bond from a
  ring atom (and reports one atom, or nothing, as below).
- **Single atom.** When no bond is shared, RDKit reports one atom found in
  all molecules. With `completeRingsOnly` it wants a chain atom, but tests
  only the first atom of each other molecule that matches, so a ring
  nitrogen listed before a chain nitrogen makes it report nothing. zchem
  reports the atom if every molecule has a chain atom of that element.
- **Threshold.** RDKit sorts the molecules by number of bonds and starts
  from the smallest; if that molecule shares no bond with enough others it
  stops, without trying the next. `CCCO`, `CCCN`, `OCCC` and `C` with
  threshold 0.5 give RDKit a single carbon, zchem `OCCC`. zchem tries every
  pair of molecules that can be the first two of a set large enough.
- **Dative bonds** must agree in direction (donor to donor), so that the
  SMARTS, which writes `->`, matches every molecule. RDKit compares bond
  types only.
- **Ring membership** (`ringMatchesRingOnly`, `completeRingsOnly`) is the
  topological one in both. zchem's ring set (relevant cycles, see "Ring
  primitives count relevant cycles") only enters the pruning of complete
  rings, where a bond in exactly one ring can only be on a ring of the
  substructure together with the other bonds of that ring that are in no
  other ring; this holds for any ring set made of relevant cycles.

The SMARTS follows RDKit's style (`[#6]`, alternatives such as `[#6,#7]`
and `-,:` from the atoms and bonds actually matched, `R`/`!R` and `@`/`!@`
with the ring options) but is written from zchem's canonical numbering, so
the strings differ; zchem's is the same for any atom order and molecule
order, RDKit's is not. Which of several substructures of equal size is
reported can differ as well. Not available: `matchChiralTag`,
`matchValences`, `matchFormalCharge`, ring fusion (`ringCompare`),
`AnyHeavy`, an initial seed and `StoreAll`. RDKit's wall-clock `timeout`
is a step count (`max_steps`), so a cut-short result is reproducible.

### Filter catalogs, MaxMin picking and Butina clustering

`filter_catalog.zig`: the tables are RDKit's (`src/filter_data`, converted
from the sources of the working tree checked out in `~/ghq/github.com/rdkit/rdkit`;
`scripts/compare_filters.py` checks the entry names of every set against
RDKit 2026.09.2 first). Every pattern parses.

- RDKit reads the patterns with `mergeHs`: `[#1]` atoms written as
  neighbours (PAINS writes them everywhere) are removed and the neighbour
  gets an "at least n hydrogens" test. `smarts.parseWith(.{ .merge_hs = true })`
  does the same, except that a pattern with chirality marks is left as
  written (none of the tables has one), so the atoms of a match are numbered
  without the hydrogens, as in RDKit.
- An entry with a count limit (ZINC: `carbons` 40, `Fluorines` 7, ...) matches
  when the pattern has at least limit + 1 distinct (atom-set) matches; the
  count stops at 1000 matches, RDKit's default. For an entry without a
  limit, `Catalog.matches` reports the first match only (RDKit does the
  same), otherwise all distinct ones.
- The molecule is zchem's sanitized one, so anything that differs in
  aromaticity or ring perception between the toolkits (see the sections
  above) can flip an entry. None did on the organic test set (see the
  validation numbers in the README).
- The description of an entry is its name, as in RDKit's built-in tables;
  RDKit's entry properties (`Reference`, `Scope`) are not kept. Hierarchical
  catalogs (`FunctionalGroupHierarchy`), custom catalogs from files and
  serialized catalogs are not implemented, and neither are `ExclusionList`,
  `And`, `Or` and `Not` matchers.
- The command line separates entry names with `|` because one ChEMBL LINT
  name contains a semicolon.

`diversity.zig`:

- MaxMin follows `MaxMinPicker::lazyPick` step by step, including the
  linked-list pool and the strict `>` comparisons, so ties go to the lowest
  index exactly as in RDKit. The random first pick uses a Mersenne Twister
  (`mt19937`, seeded with the seed) and Boost's `uniform_int` bucket method,
  RDKit's generator, so the same seed gives the same first pick; this was
  checked with five seeds and with given first picks. RDKit's negative seed
  ("seed from the system") does not exist: the seed is a `u32` and defaults
  to 0, which keeps the library deterministic. Asked for no picks (and given
  no first picks), zchem returns none; RDKit returns its random first pick.
- `PickOptions.threshold` is RDKit's `LazyPickWithThreshold` without the
  returned final threshold.
- Butina follows `ClusterData` (distance data): neighbours are items with
  distance <= cutoff, each item is its own neighbour, candidates are sorted
  by neighbour count and then by larger index (Python sorts the tuples in
  reverse), a centroid whose neighbours were all taken before still forms a
  cluster of one while the stale count is above one, and `reordering`
  recounts only the affected unassigned items. Distances come from a
  function (1 - Tanimoto of the same fingerprints as RDKit, computed the
  same way) instead of RDKit's dense matrix, so no n by n array is kept;
  the neighbour lists are what grows with the cutoff.
- The distance function must be symmetric; `Distance.at(i, j)` is only ever
  asked for `i != j` apart from the zero self-distance, which Butina does
  not ask for.

### Alignment, RMSD, conformer sets and 3D descriptors

`align.zig`, `descriptors3d.zig`, `embed.embedMultiple` and
`hydrogens.addHsWithCoords` against RDKit's `rdMolAlign`, `Descriptors3D`,
`EmbedMultipleConfs` and `AddHs(addCoords=True)`
(`scripts/compare_3d.py`). On RDKit's own conformers (ETKDGv3, read back
from SD files by both) the eleven descriptors, `GetBestRMS`, `CalcRMS`,
`AlignMol` with an atom map and the hydrogen positions agree to the
rounding of the file. Differences:

- **Hydrogens on non-tetrahedral centres.** Both toolkits keep a hydrogen
  atom on an atom whose non-tetrahedral stereo they perceived from 3D
  coordinates (a hydrogen on a five-coordinate phosphorus written as
  `P(O)(O)(O)O`, read as trigonal bipyramidal P(V)), so the heavy-atom
  files and maps agree (before zchem had non-tetrahedral stereo it folded
  that hydrogen into a count: one molecule in 1,995).
- **Symmetrized terminal groups.** RDKit replaces the bonds of conjugated
  terminal O and N atoms in the probe by "single or double" query bonds and
  drops their charges. zchem has no such bond on a molecule used as a
  pattern: it makes those bonds single in both molecules and drops the
  charges in the probe. For a molecule against itself (pruning, two
  conformers) the maps are the same; between different molecules a
  symmetrized probe bond no longer matches a double bond the reference
  does not symmetrize itself.
- **Eigenvalue solver.** Both the 4 x 4 matrix of the superposition and the
  inertia and gyration tensors go through `small_eigen.zig` (Jacobi
  rotations) instead of RDKit's copy of `quatfit`'s Jacobi routine and
  Eigen's solver. Values agree to rounding; for exactly degenerate tensors
  the eigenvector PBF uses can differ, which does not change its value
  unless the smallest eigenvalue itself is degenerate.
- **Pruning of conformer sets.** RDKit prunes `EmbedMultipleConfs` output
  on the distance-geometry coordinates, in the order the conformers were
  generated, and leaves optimization to the caller. `embedMultiple`
  optimizes every conformer with UFF first and prunes the optimized ones
  in order of increasing energy, so the conformer kept for a group is its
  lowest; the kept set is returned sorted by energy. The criterion is
  RDKit's: heavy atoms, symmetry-aware (at most 1,000 self-matches,
  terminal groups symmetrized), dropped when the RMSD after superposition
  is below the threshold.
- **Seeds.** Conformer k comes from round k of the embedder (the seed mixed
  with k), the same random numbers `embed` uses for its k-th attempt at a
  whole molecule; RDKit draws all conformers from one generator. A
  conformer whose stereo the UFF step spoils is dropped, and generation
  goes on for at most five more rounds than conformers asked for.
- **Diversity.** The embedder stretches chains and pulls saturated rings to
  chairs (see "3D coordinates"), and UFF brings many starts to the same
  minimum, so a set pruned at 0.5 A is smaller than ETKDG's for flexible
  molecules.
- **Hydrogens on planar centres.** `setTerminalAtomCoords` puts the
  hydrogen of a nearly planar three-coordinate stereocentre on the side the
  chirality tag asks for only when the atom has a CIP label; zchem uses the
  tag alone. A hydrogen on an atom with five or more neighbours goes one
  bond length along z from it; RDKit leaves it at the origin.

### Torsion fingerprints (TFD)

`tfd.zig` against `rdkit/Chem/TorsionFingerprints.py`
(`scripts/compare_torsions.py`, part `tfd`): on pairs of RDKit conformers
(ETKDGv3, hydrogens as atoms, the second record with its atoms shuffled)
of 2,000 organic molecules, the torsion lists, the normalizations, the
weights, the angles and the TFD agree to 1e-4 under the defaults,
`maxDev='spec'` without weights, `symmRadius=1` and
`ignoreColinearBonds=False`, and `GetTFDMatrix` over five conformers of 100
molecules. The Morgan invariants that pick reference neighbours are
RDKit's unhashed identifiers (the order of neighbours sorted by them is
RDKit's), and the most central atom is found with numpy's pairwise
summation in the standard deviation, so that exact ties between atoms round
alike. Differences:

- **Which match maps the probe.** `GetTFDBetweenMolecules` puts the
  probe's coordinates in the reference's atom order through the first
  substructure match; RDKit's matcher and zchem's enumerate matches in
  different orders, and in a symmetric molecule the first ones can pair
  different bonds (23 molecules in 1,995, all with another match that gives
  zchem's value in RDKit). Neither is more right: the TFD of a symmetric
  molecule depends on the match in both.
- **Stereo read from 3D.** The two records must have the same canonical
  SMILES. RDKit perceives stereo on four-coordinate sulfur and phosphorus
  from coordinates, so two conformers of a molecule with such a centre can
  differ for it and it raises; zchem's canonical SMILES has no stereo
  there and computes the TFD (3 molecules). `zchem tfd FILE` compares the
  records without stereo, as `GetTFDMatrix` takes the conformers of one
  molecule without any check.
- **Rings** are zchem's relevant cycles rather than RDKit's symmetrized
  SSSR; they differ only for some cages (see "Ring counts").

### Open3DAlign

`o3a.zig` is a function-by-function port of `O3AAlignMolecules.cpp`
(`computeMmff` is `GetO3A`, `computeCrippen` is `GetCrippenO3A`,
`Result.apply` is `O3A.Align`). On 294 pairs of similar organic molecules
(Morgan Tanimoto 0.4 to 0.95, MMFF-optimized ETKDGv3 conformers with
hydrogens; `scripts/compare_torsions.py`, part `o3a`) the matched atoms,
the score (to 1e-5 relative) and the RMSD after `Align` (to 1e-4 A) agree
with RDKit for MMFF94 and Crippen properties, with `reflect`, with
accuracy 1 and 3 and with `O3_LOCAL_ONLY`: every pair. The cost matrix is
integer, so the agreement rests on MMFF charges and Crippen contributions
being RDKit's to well below the rounding of `lround(... * 1000)`.
Differences:

- **No state left on the molecules.** After `GetO3A` (which sets up MMFF
  properties on the molecules it is given), a `GetCrippenO3A` on the same
  reference object gives another alignment and score than on a fresh copy
  (9 of 58 pairs in a first test; the same call on a fresh copy agrees
  with zchem). The comparison uses fresh copies; zchem never changes its
  inputs.
- **`maxIters`** is not an option: zchem's superposition solves the 4 x 4
  eigenproblem with Jacobi rotations to convergence (see "Alignment, RMSD,
  conformer sets and 3D descriptors").
- **Not ported:** `getO3AForProbeConfs` (several probe conformers, in
  threads; `zchem align` takes one record per conformer instead),
  `randomTransform`, and user-supplied property objects
  (`compute` takes the per-atom properties directly).

### Bonds from 3D coordinates; XYZ, Mol2 and PDB files

`determine_bonds` solves the problem of RDKit's `DetermineBonds` (xyz2mol)
with a different search, and the readers built on it differ from RDKit's
where RDKit's results depend on atom order or are plainly wrong.

- Connectivity. The default rule is RDKit's `ConnectTheDots` (distance at
  most the sum of the covalent radii plus 0.45 A); a hydrogen left with
  several bonds keeps the one to its nearest heavy atom, decided for all
  hydrogens at once (RDKit removes one H-H bond, the last it finds, then
  keeps the nearest). Two repairs RDKit does not make: a bond that closes
  a triangle with an angle above 80 degrees at the third atom is the
  diagonal of a small ring, not a bond (squaric acid amides, where the
  rule joins opposite corners of the ring), and an atom with more
  neighbours than any of its valence states allows loses its longest bond
  relative to the radii until it fits (the sulfur and the far carbon of a
  thietane dioxide).
- Bond orders. xyz2mol walks the Cartesian product of the valence lists in
  atom order, fills in double bonds by repeated maximum matchings and
  takes the first combination whose charge adds up. zchem gives each atom
  states (valence and charge, from the valence lists of zchem's own model
  for the isoelectronic element, so that whatever it returns passes
  sanitization) with costs, and finds the cheapest assignment by iterative
  deepening in canonical atom order, with an exact b-matching per
  conjugated system. A charge costs 10 (more on carbon, on oxygen as a
  cation and on nitrogen as an anion), a charge without an opposite charge
  next to it 3 more, an unpaired electron 30; among the assignments within
  30 of the cheapest, the one with the fewest double bonds leaving a ring
  of up to seven atoms wins, which stands in for aromaticity (an amidinium
  phenolate rather than a neutral quinoid form through two rings). The
  result does not depend on the atom order (RDKit's does: a nitro group
  or a carboxylate gets its charge on whichever oxygen comes first, and
  which zwitterion is found first changes with the order), and the search
  stops after `max_steps` with an error instead of running for minutes.
  Carbon has no special charge rules (RDKit's `checkCharge` lets a
  three-coordinate carbon take a charge when the sum falls short).
- Stereo that depends on a resonance choice is dropped: a mark on an atom
  two of whose neighbours the bare graph cannot tell apart but the chosen
  orders and charges can (the phosphorus of a phosphate with one oxygen
  `=O` and the other `[O-]`, a carbon between the two nitrogens of an
  imidazolium). RDKit keeps such marks, so its labels depend on which
  oxygen took the charge.
- XYZ: as RDKit, a frame is the atoms only with `Bonds.none`; by default
  the reader goes on to `determineBonds` and perception.
- Mol2: RDKit repairs carboxylates (`O.co2`), guanidinium (`C.cat`) and
  ammonium (`N.4`) by rules and then guesses charges from valences, so a
  ring typed with `ar` bonds and a charged atom inside it can come out
  wrong (its own comment: "this whole thing has problems with positively
  charged pyridines"). zchem keeps the orders and charges the file states
  and leaves `ar` bonds, `O.co2` and `C.cat` bonds and unknown charges to
  the solver, with as few charges as the hydrogens allow. Partial charges
  are not used for the net charge: Open Babel's Gasteiger charges add up
  to 1 for some neutral molecules. Charges are read from `charge N` in
  `UNITY_ATOM_ATTR` (Open Babel's and zchem's) as well as RDKit's
  `AtomExpr N`.
- PDB: RDKit adds bonds by distance to every file, CONECT or not. zchem
  does so only when the `CONECT` records list no single bond (none at all,
  or only the repeated entries of bonds of higher order, as RDKit writes
  with flavor 2); otherwise they are taken to be complete, so that atoms
  across a small ring are not joined. Where no bond has an order and the
  file has hydrogens, the orders come from the solver (RDKit keeps every
  bond single), with the charges of columns 79-80 when there are any.
- PDB files with models: the format gives the connectivity once, after the
  last `ENDMDL`, for every model. RDKit reads the later models as conformers of the
  first and uses only the `CONECT` records inside the first model: two
  atoms 3 Å apart with `CONECT    1    2` after the models (or before the
  first `MODEL`) stay unbonded with `proximityBonding=False`. zchem reads each model as a molecule and gives every model
  up to the next `END` the `CONECT` records outside the models (after the
  last `ENDMDL`, or before the first `MODEL`) that name its serial numbers;
  records inside a model are that model's alone, and a bond listed inside
  and outside is one bond. `zchem convert --in pdb` holds the lines up to
  the next `END` in memory for this (all the models of such a file; one
  record of a file of `END`-terminated records, as before).
- Files without hydrogens are read as written, with implied hydrogens:
  bond orders cannot be told from heavy atoms alone. An inorganic ion
  written without its orders (phosphate, sulfate, nitrite, cyanide in a PDB
  file without repeated `CONECT` entries) is then read wrongly.
- Hydrogen isotopes: XYZ and the element column of PDB files have none
  beyond `D` and `T`, so a deuterated molecule written by RDKit as `H`
  loses its labels.

`scripts/compare_formats.py` on 3,904 molecules of the CCD file (3,000
neutral and 904 charged, up to 40 heavy atoms of H, B, C, N, O, F, Si, P,
S, Cl, Br, I; 96 more cannot be embedded) gives, by InChI against the
embedded molecule:

```
format           n   fail   diff  diff_const  resonance  diff_stereo  cage
xyz           3904      0     40          18         16           22    14
xyz_rdkit     3904    154    166         154        151           12     0
pdb           3904      0     17           1          1           16    14
pdb_conect    3904      1     30          14          1           16    14
pdb_bare      3904      1     32          16          1           16    14
mol2          3904      1     17           1          1           16    14
mol2_ob       3904      1     17           1          1           16    14
xyz cross: z_right 300, rd_right 20 (cage 13), both_wrong 20 (cage 1); self 1
```

- `diff_stereo` 16 in every format, 14 of them `cage`: bridgeheads of
  achiral cages (adamantanes, bicyclo[2.2.2]octanes, an
  8-oxa-3-azabicyclo[3.2.1]octane), which RDKit reads from the geometry
  and zchem drops ("Cage bridgeheads"; one of them also has a nitrogen
  mark RDKit does not read from 3D). The other two are a vitamin D triene
  and a spiro borate. The six more for XYZ are double bonds of a neutral
  resonance form (a thiazolium ylide written as a carbanion, a cyanine)
  whose geometry then gives them E/Z. (The run before zchem dropped the
  marks of achiral cages had `diff_stereo` 10, `diff` 6 lower, `rd_right`
  15 and `z_right` 301: the extra entries are this class.)
- `resonance`: another resonance form of the same species (same atoms,
  hydrogens and net charge): protonated cytosines and imidazoles with the
  charge on another nitrogen, quinoid iminium phenolates written by the
  CCD in the quinoid form, two amidinium phenolate dicarboxylates. The one
  in the PDB and Mol2 lines is the deuterated polyamine (isotopes lost).
- Remaining XYZ differences: a molecule whose embedding puts a bromine
  1.9 A from an oxygen, a P-H hydrogen nearer to an oxygen than to its
  phosphorus, and perchlorate, which needs Cl(VII) (zchem's valence model
  only has it as `[Cl+3]`; RDKit gets it right).
- `pdb_conect` and `pdb_bare` add 13 molecules without hydrogens (sulfur
  monoxide and inorganic ions: phosphate, sulfate, nitrate, nitrite,
  cyanide, thiocyanate, carbon monoxide and the like), whose orders the
  files do not give; `pdb_bare` adds the two bad embeddings above, whose
  distances also decide the bonds there.
- The one failure (`fail`) in PDB and Mol2 is `C[S-](Ar)O`, a sulfuranide
  no valence state covers; the one order-dependent XYZ result (`self`) is
  the same molecule, read as a sulfur ylide whose exocyclic C=S bond takes
  E/Z from the ring atom the solver chose to charge.
- RDKit's `DetermineBonds` fails on 154, mostly on connectivity: the
  diagonal of a four-membered ring (oxetanes, thietane dioxides,
  squaramides) taken for a bond leaves an atom with no valid valence. Of
  its 166 differences, 151 are charges placed elsewhere, nearly all a
  thiophene or thiazole sulfur made a cation next to a carboxylate or
  amide oxygen made an anion. zchem is right and RDKit wrong on 300
  molecules, the reverse on 20: 13 cage bridgehead cases, and the
  resonance, perchlorate, vitamin D and borate cases above.

### Fragmentation and stereoisomers

`zchem.brics` and `zchem.recap` follow `BRICS.py` and `Recap.py` step by
step: the same environments, bond types and reactions (run through
`reaction.zig`), the same pools of fragments keyed by canonical SMILES and
the same order of reaction groups. `scripts/compare_fragmentation.py`
compares them, and `zchem.stereoisomers` against `EnumerateStereoisomers`,
on the organic molecules of the CCD (elements H, B, C, N, O, F, Si, P, S,
Cl, Br, I; at most 60 heavy atoms). The deliberate differences:

- **BRICS labels of a bond whose atoms both fit both environments.** A ring
  carbon with ring neighbours C, C and N is both `L13` and `L15`; joined to
  another such carbon, the bond is type 13-15 read either way round. RDKit
  labels it by whichever mapping its matcher finds first, so
  `BreakBRICSBonds` of `C1CCN2CCCC2(C1)C34CCCN3CCC(C)C4` puts `[13*]` on
  one ring or the other depending on the atom order (16 and 24 of 40
  shuffles). zchem gives `L13` to the atom of lower canonical rank.
  `BRICSDecompose` is not affected: its reactions apply both mappings.
- **Fragments RDKit cannot sanitize.** `BRICSDecompose` and
  `RecapDecompose` skip such a product and then fail on it (the product
  has no SMILES); zchem leaves the product (BRICS) or the cut (RECAP) out.
- **RECAP's small-fragment rule** is a test on RDKit's SMILES text (with
  `*` and then `()` removed, the text is `C`, `CC` or `CCC`), which
  depends on where RDKit starts writing. zchem tests the structure, with
  the four placements of dummies on a three-carbon chain that RDKit writes
  as `*C(C)C...` taken from RDKit 2026.09.2.
- **`FragmentOnBonds` without dummies.** The atoms of the cut bond get a
  hydrogen; zchem puts it where the partner was. RDKit gives the mirror
  image: `CC[C@](F)(Cl)Br` cut between the carbons is `F[C@H](Cl)Br` in
  RDKit and `F[C@@H](Cl)Br` (the same as `[H][C@](F)(Cl)Br`) in zchem.
  With dummies (the default, and what BRICS uses) both keep the
  configuration.

Like RDKit, a fragment keeps the stereo marks of its parent while it is
cut further, even where they mean nothing for the fragment itself (the
glycerol carbon of a diester after both esters are cut): the next cut can
make them mean something again. Only the SMILES written for a fragment
leaves them out.

Stereoisomers: RDKit finds the stereo elements with `FindPotentialStereo`
and cleans each isomer with the legacy `AssignStereochemistry`; zchem takes
every atom that `stereo.isPotentialCenter` allows and every double bond
outside small rings whose neighbours are distinct, tied through rings, or
tied through branches that hold stereo, and cleans each isomer with
`stereo.cleanup`. Elements are ordered and set relative to canonical ranks,
so the isomers, and the subset `max_isomers` keeps, are the same for any
atom order; RDKit draws a random subset past `maxIsomers` and yields in an
order that depends on the input. Differences, which also show as different
sets of standard InChI:

- **Cages.** RDKit enumerates the bridgeheads of a cage one by one, as if
  each could be inverted alone, so it reports two to sixteen times as many
  isomers (norbornane 2, a 1,3-diphenyladamantane-5-carboxamide 16), and
  many of its strings describe no molecule. zchem sets the bridgeheads of
  a small cage together (see "Cage bridgeheads"): the cage both ways round,
  or, where one bridgehead is marked, the others to match. A cubane
  carboxamide gives one isomer (RDKit 24), a 4-amino spiro
  adamantane-cyclohexane one (RDKit 8), 5-fluoroadamantan-2-ol two.
  RDKit's InChI of its extra isomers also differ: InChI treats the
  bridgeheads as independent centres too.
- **Pseudo-asymmetric centres and double bonds.** The middle carbon of
  2,3,4-trihydroxyglutaric acid is a centre (r or s) when the ends are R
  and S, and not when they are R and R. RDKit's legacy perception has it
  the other way round: with the ends given it writes the meso forms
  without the mark and the chiral pair with one, and with every centre
  enumerated (`onlyUnassigned=False`) it finds 3 isomers where there are
  4. The same holds for a double bond whose ends are tied through
  branches of opposite configuration (the exocyclic double bond of
  vitamin D's A ring with its 1,3-diol enumerated: RDKit 96 isomers,
  zchem 128, all with distinct InChI).
- **Ring stereo of bridged systems** (9-substituted
  bicyclo[3.3.1]nonanes, noradamantanes, phosphorylated inositols): the
  same isomers, written with marks on different atoms (see "Ring stereo is
  canonicalized exactly").

On the 47,490 organic molecules of the CCD (2026-11), with at most 256
isomers by RDKit's count: BRICS (leaves, `--break`), RECAP (leaves and all
nodes) agree everywhere; BRICS with every node differs for 3 molecules
(inositol phosphates, ring stereo written differently, same InChI once the
dummies are replaced). The script gives RDKit the input without the
bridgehead marks zchem drops on reading (`cage inputs`, 20 of a sample of
5,000) and counts products that differ only by such marks as `cage` (one
BRICS fragment of that sample, a 2,3-diazabicyclo[2.2.1]heptene).
Stereoisomers, on a sample of 5,000 (two shuffles each): 50 differ (45 by
InChI), all cages where RDKit counts more isomers; with every centre
enumerated 104 of 4,844 (97 by InChI), the same plus 7 pseudo-asymmetric
cases where zchem finds more. (Before cages were set as a whole: 22 and
25 on the same sample. The rest are cages whose impossible combinations
both toolkits used to count alike: norbornane, tropanes, 2-substituted
adamantanes.) No result depends on the atom order.

Not implemented: `tryEmbedding`, `onlyStereoGroups`, the `rand` option,
atropisomers and non-tetrahedral stereo, `BRICSBuild`.

### RDKit's descriptor list

`rdkit_descriptors` (`src/descriptor_list.zig`, `zchem desc --rdkit`) gives
the 217 descriptors of `Descriptors.CalcMolDescriptors` of RDKit 2026.09.2
under their names and in the order of `Descriptors._descList`; 88 of them
existed before (one by one, in `descriptors`, `crippen`, `topological`, `qed`
and `surface`) and 129 are new: the 85 `fr_*` counts, `MaxEStateIndex` and
its three relatives, `EState_VSA1` to `11`, `VSA_EState1` to `10`,
`BCUT2D_*`, the four partial-charge extremes, `FpDensityMorgan1` to `3`,
`Ipc`, `AvgIpc`, `Phi` and `SPS`. A descriptor RDKit cannot compute (it
raises, and `CalcMolDescriptors` returns `None`) is NaN, an empty cell in the
table.

`scripts/compare_descriptor_list.py` compares all of them on the ordinary
organic molecules of the CCD (47,892: H, B, C, N, O, F, Si, P, S, Cl, Br, I,
at most 70 heavy atoms) with a relative tolerance of 1e-6. 214 of 217 agree
on every molecule. The rest:

- `SPS` (2 molecules). RDKit's `FindMolChiralCenters` is called with
  `useLegacyImplementation=False`, the new stereo perception, which flags
  ring and bridgehead atoms that are centres only together with another
  atom of the ring (1,4-disubstituted cyclohexanes, the CH and the
  substituted atoms of an adamantane, the fusion atoms of a decalin).
  `potential_stereo.zig` ports that perception (`FindStereo.cpp`) on
  RDKit's ring set (`relevant_cycles.zig`), for `SPS` only; zchem's own
  perception is unchanged. Potential stereo double bonds
  (`FindPotentialStereoBonds`) are found from symmetry classes where RDKit
  compares CIP ranks, and no difference shows. The two molecules left
  are ones where RDKit's own value depends on the atom order: a C2
  symmetric seven-membered cyclic aminal (the N-C(OH)-N carbon between two
  homochiral halves) and a phosphate between two equal glucoses. RDKit
  starts a specified centre with its parity relative to the atom
  indices, which can tell two equivalent centres apart in the first
  ranking; zchem starts every specified centre alike and takes the parity
  relative to the ranks (see the header of `potential_stereo.zig`), and
  its value is one of the two RDKit gives over 30 atom orders. RDKit also
  makes every unmarked atom of the third row or below with four
  neighbours and hydrogens a candidate (`getAllowNontetrahedralChirality`),
  so the Si of `C[SiH2]CC` counts; the port does the same for `SPS`.
- `NumAtomStereoCenters` (3) and `NumUnspecifiedAtomStereoCenters` (3):
  `[PH2]`, `[P+]` groups and the ring atoms of "Stereocentre counts". The
  script counts apart (`cage`, 87 and 112) the inputs whose cage bridgehead
  marks zchem drops ("Cage bridgeheads"): RDKit's legacy count depends on
  the marks in its input (5 centres, 3 of them unspecified, for a
  5-hydroxy-2-adamantyl amide with two bridgehead marks; 2 and 2 without
  them, which is zchem's count for both), and RDKit
  given the input without the marks agrees with zchem on every one. `SPS`
  has two such molecules.

Notes on single descriptors:

- `BCUT2D_*` run on the heavy atoms only: hydrogen atoms that zchem's reader
  keeps (the geometry of a double bond, an isotope, a lone `[H]` or `[H+]`)
  are removed before the Burden matrix is built, as `removeAllHs` does.

- `Ipc` and `AvgIpc` expand the characteristic polynomial of the adjacency
  matrix from its eigenvalues, multiplied out in order of increasing
  magnitude, which is what RDKit 2026.09.2 does (the older Faddeev-LeVerrier
  recursion lost every digit beyond about 80 atoms and is gone). The
  eigenvalues come from `mordred/eigen.zig`, not LAPACK; the coefficients agree
  to better than 1e-9 relative on all molecules tried, chains of 120 and 200
  atoms included.
- `MaxPartialCharge` and friends take Python's `min` and `max` over the
  Gasteiger charges, which lets a NaN charge through only when it comes last
  (boron compounds).
- `BCUT2D` raises in RDKit for bonds that are not single, double, triple or
  aromatic (dative, zero-order); zchem returns NaN for the eight values.
- `fr_*` counts are unique matches limited to 1000 per pattern, as
  `GetSubstructMatches` does by default.
- `FpDensityMorgan` is the number of distinct environments of the unfolded
  Morgan count fingerprint over the heavy atoms.
- `qed`, `MolLogP` and the VSA families are the ones the `desc` command
  already had; the E-state indices use the same breadth-first distances
  RDKit takes from `GetDistanceMatrix`, with hydrogens as counts.

### Core replacement

`rgroup.zig` (`ReplaceCore`, `ReplaceSidechains`, `DeleteSubstructs`,
`ReplaceSubstructs`); `scripts/compare_rgroups.py --only replace` checks
them.

- RDKit's `ReplaceCore` and `ReplaceSidechains` use the first match its
  search finds, and number the dummies of several side chains on one core
  atom in atom order; both depend on the atom order. zchem tries every
  match and keeps the result with the smallest canonical SMILES, and
  orders side chains on one core atom by canonical rank. The script
  accepts any result RDKit gives for some match or some renumbering of the
  molecule; the rest (the `core` and `sidechains` columns) are results with
  the same pieces but other label numbers, mostly gem substituents and
  symmetric cores whose other labellings no renumbering tried produced
  (`core_nolabel` is 0, `sidechains_nolabel` lists matches of a symmetric
  core that put a charged side chain on another ring position).
- `ReplaceSubstructs` bonds the replacement's connection point to the
  neighbours of the first matched atom. RDKit appends that bond to each
  neighbour's bond list, which inverts a stereocentre whenever the old bond
  was not the neighbour's last; zchem puts the new bond where the old one
  was, so the configuration is kept (`[C@H](Cl)` replaced by `*` stays the
  same centre). The script's `subst_all_stereo` and `subst_stereo` are
  these; where an RDKit reaction can express the same replacement it agrees
  with zchem (`subst_all_stereo_confirmed`), except for a few methoxy
  replacements where the reaction itself loses the configuration. Of
  several mappings of one set of matched atoms, zchem uses the one whose
  first atom has the lowest canonical rank (RDKit: the first found), and
  products are sorted by SMILES.
- A bracket atom (hydrogen count fixed) that loses a neighbour keeps its
  hydrogens and gets an unpaired electron, as in RDKit (`[C@H]` without its
  chlorine is `[CH]`). Cis/trans marks whose reference atom is removed are
  dropped, as RDKit's `removeAtom` drops them; a reference atom replaced by
  a dummy keeps the mark.
- The results are not sanitized (as in RDKit): an aromatic atom cut out of
  its ring stays aromatic. zchem's writer leaves the bond between such an
  atom and a dummy unmarked, which zchem reads back as aromatic and RDKit
  as single.

### R-group decomposition

`rgroup_decomp.zig` follows RDKit's `RGroupDecompose` with its defaults
(automatic labels, `GreedyChunks` with chunks of five, `Match` score,
`removeAllHydrogenRGroups`, chirality used in matching): the candidate
matches (the fewest new labels first), the score of `RGroupScorer::
matchScore` including its linker term and the way its statistics carry
from chunk to chunk, the tie breaks of `breakTies` (user labels filled,
fewest new labels, heavy groups at the earlier labels, including RDKit's
reading of its per-label counts in map order), and the final numbering of
new labels. `scripts/compare_rgroups.py --only rgd` runs both on groups of
molecules that share a Murcko scaffold, the scaffold being the core.

- RDKit's last tie break prefers the combination of matches its search
  found last, which depends on the atom order of the molecules (RDKit puts
  O at R1 for `OC1CCC(N)C1` but at R2 for `NC1CCC(O)C1`). zchem takes the
  combination whose R groups, as canonical SMILES label by label, sort
  first. The script's `rd_order` lists groups where RDKit changes its
  answer when its molecules are renumbered; most of the remaining `rows`
  differences are ties of the same kind that renumbering did not show
  (symmetric cores, which substituent goes to which of two equivalent
  positions). `rgroups`, the R groups of each molecule without their
  labels, is 0.
- Identical decompositions from different matches are merged, but RDKit's
  count of matches is kept for its decisions (when a chunk is processed
  early, whether there is a tie).
- The fragments of one R group are scored in the order of their SMILES,
  not in the order RDKit's fragment search returns them.
- The core in each row is built from the molecule's atoms. A cis/trans mark
  of a core double bond is kept relative to a core atom (or a user
  attachment point) on each side, whichever is present; RDKit keeps it only
  if its own reference atom is such an atom, which depends on how the SMILES
  was written (`core_stereo` in the script).
- Molecules are matched without explicit hydrogens; an attachment point on
  a core atom with several hydrogens has one way to take one. A substituent
  bonded twice to the same core atom keeps one label (RDKit adds labels).
  Atom maps on core atoms other than terminal dummies are ignored, unlabelled
  terminal dummies are numbered after the labelled ones, and the bond to an
  attachment point is not checked. Multiple cores, tautomer cores, MCS
  alignment, the `Exhaustive` and `GA` strategies and the fingerprint
  variance score are not implemented.

### Matched molecular pairs

`mmpa.zig` follows `rdMMPA.FragmentMol` (`MMPA.cpp`);
`scripts/compare_rgroups.py --only mmpa` compares the sets of (core, side
chains) per molecule, with labels renamed so that each attachment point is
named by its side chain.

- RDKit drops a fragmentation whose pieces (by a hash of atoms and bonds,
  without labels or stereo) equal those of one found before, even when the
  pieces are joined differently (in `CC(=O)C(F)(F)C(F)(F)F` with two
  fluorines cut, the acyl group on the CF2 or on the CF carbon). It keeps
  whichever came first, which depends on the atom order. zchem keeps both
  (`rd_dedup` in the script: zchem has more, and nothing RDKit lacks).
- Labels are numbered in the order of zchem's canonical SMILES of the side
  chains (RDKit: its own canonical order), so `[*:1]` and `[*:2]` can be
  swapped, on core and side chains alike.
- Dummy atoms of the input (`[*:2]C`, an R-group fragment) keep their map
  numbers, and the cut labels are numbered from one above the largest of
  them: `[*:2]C` gives `C[*:3].[*:2][*:3]`. RDKit renumbers every mapped
  dummy as if it were a cut point, so input and cut labels collide
  (`[*:1]C` gives `C[*:1].[*:1][*:1]`, `[*:2]C` gives `C[*:2].[*:1][*:2]`),
  and it raises `map::at` on `[*:5]CC(C[*:6])c1ccccc1`. Molecules without
  mapped dummies are numbered as before.
- The remaining differences are stereo marks on phosphorus and sulfur
  (`stereo`): marks RDKit writes on tetrahedral P and S of phosphates and
  sulfinic acids, which the two toolkits read back differently.

### Resonance structures

`resonance.zig` is a port of `ResonanceMolSupplier` (`Resonance.cpp`):
conjugated groups, the walk over bond orders with RDKit's octet and charge
rules (`canAddBondWithOrder`, `finalizeAtom`), the placement of non-bonded
electrons, `checkChargesAndBondOrders` and the metric filters, with the
four flags. `scripts/compare_rgroups.py --only resonance` compares the sets
of structures as canonical SMILES.

- RDKit starts its walk at one atom of each group, and updates the
  statistics behind its filters (is there a structure without charge
  separation, without a cation right of N) as structures come, never taking
  them back when the structure that set them is later dropped for an
  incomplete octet. Both make the result depend on the atom order: RDKit
  gives no structure at all for `[N-]=[N+]=CC(C)=O` and two for
  `CC(=O)C=[N+]=[N-]`. zchem walks from every atom and applies the filters
  once all structures are known, so it gives the two for either.
- When no structure survives (RDKit returns none for diazomethane), zchem
  returns the molecule itself.
- Structures that are the same molecule (the two oxygens of a carboxylate)
  are returned once, aromaticity perceived again; they are sorted by
  RDKit's measures (missing electrons, number of charges, charges weighted
  by electronegativity, distances between charges) and then by SMILES,
  not by RDKit's sums of atom and bond indices. A structure whose rings are
  aromatic in no form (a charged fused system) is written in the Kekulé
  form the walk stored first; that form, and so its SMILES, can still
  depend on the atom order (one CCD molecule in 20,000). `KEKULE_ALL` is not
  implemented, and beyond `max_structs` combinations the first in that
  order are kept instead of RDKit's breadth-first selection.
- The search stops after `max_steps` steps (`--max-steps`, 2^24 by
  default; see "Limits on large input"). RDKit has no such limit: the
  octamer L0T of the CCD keeps its `ResonanceMolSupplier` busy for more
  than two minutes.

### USR, shape comparison, molecule transforms and scaffold networks

`zchem.usr`, `zchem.shape`, `zchem.mol_transforms` and
`zchem.scaffold_network` follow `USRDescriptor.cpp`, `ShapeHelpers`
(with `UniformGrid3D.cpp` and `GridUtils.cpp`), `MolTransforms.cpp` and
`ScaffoldNetwork.cpp`. `scripts/compare_shape.py` compares them with RDKit
on 1,500 organic molecules (conformers embedded by RDKit, hydrogens as
atoms, both toolkits reading the same SD files) and on 400 sets of five
molecules. The deliberate differences and what the comparison still shows:

- **USR skewness of nearly constant distributions.** The third moment is
  the cube root of `m3 / s^3`. When the standard deviation `s` is below
  about 0.01 (a feature class of two atoms at nearly the same distance from
  a reference point) the value is rounding noise divided by `s`, and RDKit,
  built with fused multiply-add, and zchem round differently: they differ
  by up to 1e-3 in such entries. The script counts them apart
  (`usr_ill_conditioned`, `usrcat_ill_conditioned`).
- **USRCAT and a sulfur with four single bonds.** RDKit sets hybridization
  while it sanitizes a Mol block, when the chiral tag that the 3D geometry
  gave the atom is still there, and keeps it afterwards; a neutral sulfur
  with three substituents and a hydrogen (or four substituents, all single
  bonds) is then `SP3` and the `S^3` of the hydrophobic pattern matches it.
  zchem computes hybridization from the finished molecule, where the mark
  is gone and such a sulfur is `SP3D`. It only matters for these sulfurs
  read from 3D files (`usrcat_hypervalent_s`).
- **Van der Waals radii** come from the table in `element_data.zig`, stored
  as single precision; `shape` rounds them to the decimals of the table so
  the doubles are those of RDKit (a radius of 1.55 would otherwise be
  1.5499999523 and move a grid point).
- **`ShapeProtrudeDist` always uses a grid spacing of 0.5**, as RDKit's
  molecule overload does (it assigns `gridSpacing = 0.5` before the call).
- **The principal axes of `computeCanonicalTransform`** are the
  eigenvectors of Eigen's `SelfAdjointEigenSolver` in RDKit; the sign of
  each axis is whatever that algorithm produces. `mol_transforms.zig` repeats
  it (Householder tridiagonalization of the 3 x 3 matrix, implicit QL
  steps with Wilkinson shifts), so the transformed coordinates agree with
  RDKit's to the 4 decimals of an SD file (largest difference 5e-5 over
  1,499 molecules, with and without hydrogens), signs included. The grids
  of the shape comparison depend on the same transform. RDKit builds
  without Eigen use a power iteration and may differ.
- **Setters** (`setBondLength`, `setAngleDeg`, `setDihedralDeg`) move the
  atoms on the far side of the bond, as RDKit does: the side of `j` for a
  length, of `k` for an angle and of `k` for a dihedral, whatever its
  size. They raise on bonds in rings in the same cases.
- **`shape.orientedTanimotoDist`**, putting each molecule on its principal
  axes first, has no RDKit counterpart.
- **Scaffold networks** are compared with RDKit 2025.9.1: `MurckoDecompose`
  of 2026.09.2 raises ("bad any cast"), which breaks every network that
  prunes before fragmenting. Nodes are compared as RDKit-canonical SMILES
  (zchem writes its own canonical text), with counts, molCounts and the
  edge multiset: the default, BRICS, generic bond, no-prune, attachments
  only, without attachments only and all-fragments parameter sets agree for
  every set. What differs:
  - With `generic_bonds`, RDKit sometimes holds one all-dummy molecule
    under two spellings (its canonical SMILES of such a molecule depends on
    how it was made), which makes two nodes where zchem has one:
    `network_rdkit_two_spellings` (4 of 50 sets).
  - With `flattenChirality = false` the Murcko step of zchem
    (`scaffold.murckoScaffold`) ends with `stereo.cleanup`, which drops
    marks that say nothing and leaves the hydrogen the mark came with as
    an explicit one; RDKit keeps both, and `MolToSmiles` later removes the
    mark and the hydrogen. A ring atom that was `[C@H]` in the input can
    therefore be written `[CH]` by zchem (1 of 50 sets). Nothing differs
    with the default `flattenChirality = true`.
  - `LargestFragmentChooser` is zchem's (its weight is summed exactly, see
    "Standardization").
  - `includeNames` takes the name from `Generator.Input.name` (there is no
    molecule name property); `zchem network --names` reads it from the text
    after the SMILES.
  - Generic nodes are written with their dummy atoms aromatic and with
    `:` bonds (`*:1:*:*:*:*:*1`), which RDKit reads back as the same
    molecule.

Not implemented: the grid operators (`|`, `&`, `+`, `-`), grid pickles
and the grid file writer, `findGridTerminalPoints`; Gaussian shape overlays
and `O3A`; the Boost serialization of `ScaffoldNetwork`.

### Molecular hashes, registration hash and JSON interchange

`zchem.molhash` ports RDKit's `rdMolHash` (all 19 functions), `zchem.reghash`
`rdkit.Chem.RegistrationHash`, `zchem.json` `MolInterchange`. The hashes are
text: for most functions the canonical SMILES of a simplified molecule (with
a `_hydrogens_charge` suffix for the tautomer hashes). The text is zchem's
canonical SMILES, not RDKit's, so the strings differ as strings and RDKit's
SHA1 over the registration layers differs from zchem's. What is meant to
carry over is the equivalence: two molecules have the same zchem hash exactly
when RDKit gives them the same one. `scripts/compare_molhash.py` checks it in
two ways: the strings are read by RDKit (without sanitization, they are
radicals with explicit hydrogens) and compared in RDKit's canonical form, and
over the input plus generated variants (other atom orders, tautomers from
`TautomerEnumerator`, protomers, stereoisomers, enhanced stereo groups) the
partition into classes by zchem's hash is compared with RDKit's.

Where zchem deliberately does not do what RDKit does:

- **Order-dependent results.** RDKit's hash of one molecule changes with the
  order its atoms are written in, in these places, and zchem's must not:
  - A chirality tag outlives the replacement of a neighbour. `MurckoScaffold`
    and `ExtendedMurcko` (terminal atoms removed, a hydrogen where they were),
    `Regioisomer` (bonds cut, a dummy atom or a hydrogen where the other side
    was) leave the tag as it was while the neighbour moves to the end of the
    atom's bond list, so the tag then means the other configuration whenever
    the replaced neighbour was an odd number of places from the end (a
    quaternary carbon that loses its methyl group in a steroid: the mirror
    image, depending on whether the methyl was written first or last). zchem
    puts the new neighbour in the place of the old one and a hydrogen at the
    implicit-hydrogen position, which keeps the geometry. Of 15,000
    molecules, the MurckoScaffold hash of RDKit changes with the atom order
    for 420 and its Regioisomer hash for 422; zchem's do not change.
  - An E/Z mark whose reference atom is cut off (`MurckoScaffold` of a
    polyene with methyl groups) is moved to the other substituent of that end
    of the bond, as `scaffold.zig` does; if there is none the mark goes.
    RDKit keeps the label (E or Z), which then names the other geometry once
    the CIP ranks have changed.
  - `HetAtomTautomerv2` joins a neighbour that carries a hydrogen to a
    tautomeric system in a single pass over the bonds, so it depends on how
    the bonds are numbered (and zchem numbers ring-closure bonds where they
    close, RDKit at the end). zchem repeats the pass until nothing joins.
    Which of two start bonds that compete for one system (two thiol groups
    on a ring: only one `S` joins the aromatic system) wins is also a matter
    of numbering in RDKit; zchem takes the start bonds in the order of the
    canonical ranks of their atoms.
  - The SMARTS that flag carboxyl-like bonds are run with every mapping
    (`uniquify` off), RDKit takes one mapping per atom set, which for
    `*=[SD4](*)*` flags one of the two S=O bonds of a sulfone, whichever was
    found first.
- **Stereo of dummy atoms.** Readers drop a tetrahedral mark on a dummy atom
  and so does zchem's `stereo.cleanup`. The hashes turn atoms into dummy
  atoms after the marks were read, and RDKit keeps there what the legacy
  perception keeps: a mark on a dummy atom with four distinguishable
  neighbours, and cis/trans ring stereo on dummy atoms with three (the
  missing neighbour is the hydrogen that was there), judged by ties of the
  ring neighbours in the graph without the marks. `stereo.cleanupWith(.{
  .dummy_centers = true })` does the same and only the hashes use it. The
  test that a centre can be one at all reads the conjugation flags the bonds
  had when the molecule was sanitized, not those of the simplified molecule
  (a sulfoxide whose S=O becomes an aromatic bond keeps its stereo in RDKit);
  `CleanupOptions.conjugated` carries them.
- **Radicals and hydrogens** are written the way RDKit writes them: every
  hydrogen is explicit, an atom that lost a bond is a radical in brackets,
  and the v2 tautomer hashes write all bonds and hydrogens (`allBondsExplicit`,
  `allHsExplicit`, the new `all_bonds_explicit` and `all_hs_explicit` of the
  SMILES writer).

Where the text of RDKit's own hash is the problem, and what that does to the
comparison:

- RDKit's hash text is not canonical. After the bonds of a double bond with
  stereo become single, their directions stay, and they change the atom order
  of the SMILES RDKit writes (`AnonymousGraph` of two molecules that differ
  only in the E/Z of a double bond comes out as two different strings of the
  same graph). The script compares the text read and written again by RDKit.
- A nitrogen with four bonds and a hydrogen (`ElementGraph` of a quaternary
  ammonium: the charge goes, the hydrogen is added) is written `N` without
  its hydrogen, from a stale valence. zchem writes `[NH]`.
- In `HetAtomTautomerv2` the exocyclic double bonds that keep their E/Z
  stay double while the ring bonds become aromatic, and a direction mark on
  an aromatic bond is read as a single bond: the text drops the aromaticity
  of whichever bond carries the mark, and the two toolkits mark different
  ones. The script counts those apart (`dir_text`).
- The legacy stereo perception of RDKit and zchem's differ for atoms in
  cages (bridgeheads of adamantane and bicyclo[2.2.2]octane with all
  four-bond neighbours on rings, a sulfoxide bridging a bicyclo[2.2.1]
  system): RDKit keeps marks that no geometry allows. This is the difference
  of the canonical SMILES described under "Stereocentre counts" and not a
  property of the hashes. In the partitions, the molecules whose canonical
  SMILES already disagree (plus, per function, those whose RDKit hash
  depends on the atom order) are left out.
- `ExtendedMurcko` of the inositol phosphates (a ring of six carbons with
  six identical `*` substituents, one centre left without a mark) comes out
  with other marks in the two toolkits: 20 of 15,000 molecules. Each toolkit
  maps the same molecules to the same classes (the partition is the same).

Numbers (`scripts/compare_molhash.py`; 15,000 organic CCD molecules of up to
60 heavy atoms for the per-function comparison, 8,000 of them with 2,500
sets of variants, 26,542 molecules in all, for the partitions). Per
function, zchem's hash read and written by RDKit, against RDKit's: no
difference for MolFormula, AtomBondCounts, DegreeVector, NetCharge, both
small-world indices and the Arthor order. The rest differ for a handful of
molecules, all of them with a stereocentre that the two canonical SMILES
already disagree on (a bridgehead nitrogen of a cage, a spiro centre
with two identical rings that zchem rightly keeps, see "Ring stereo is
canonicalized exactly"): CanonicalSmiles
3, Mesomer and RedoxPair 2, HetAtomTautomer and Protomer 3, ElementGraph 9
(5 of them the ammonium text), AnonymousGraph 1, MurckoScaffold 4,
Regioisomer 7, ExtendedMurcko 27 (the inositols), the v2 hashes 4 and 19 more
whose text carries direction marks. In the partitions the molecules whose
canonical SMILES differ are left out, and so are those whose RDKit hash
depends on the atom order (for MurckoScaffold 255 of 8,000 origins, for
Regioisomer 349): the partitions are then identical for 14 of the 19
functions, and differ for AnonymousGraph (6 molecules), MurckoScaffold
(10), Regioisomer (11) and the two v2 hashes (9), cage and ring stereo
again. Origins where zchem drops the bridgehead marks of an achiral cage
from the molecule or one of its variants are left out as well (33, see
"Cage bridgeheads"), and in the per-function comparison such molecules
count as `cage` (49 per function). zchem's hash is the same for every atom order of every molecule
tested. The registration hash: the partitions
by the three schemes are identical for v1 (the stereo-insensitive, the
tautomer-insensitive and the full one, with 1,441 variants that carry
enhanced stereo groups); for v2 they differ for 2, 2 and 7 molecules.
JSON: 2,000 molecules (667 with 2D and 663 with 3D coordinates), RDKit to
zchem and back: the InChI is unchanged for all and the coordinates agree
within 1e-4 for all; SMILES to zchem's JSON to RDKit: the InChI differs for 3
of 2,000, macrocycles whose double-bond geometry is given by explicit
hydrogens, which zchem's SMILES reader already reads another way; 150
molecules with enhanced stereo groups: the CXSMILES is unchanged for 148
(the others gain a `c:` or `t:` field for a macrocycle's ring double bond:
bond stereo read from JSON is cis/trans, which RDKit writes that way, where
the molecule it started from had E/Z; the InChI is the same).

**Registration hash.** Layers are as RDKit's: canonical CXSMILES with the
enhanced stereo groups (zchem canonicalizes them by drawing every group both
ways and keeping the smallest text, `CanonicalizeEnhancedStereo` does it by
its own rule; an absolute group is written, as RDKit does), formula, SMILES
and tautomer hash without stereo, tautomer hash with the groups. The
tautomer layers are computed on a molecule without any hydrogen atom, also
those that define the geometry of a double bond, which then has none
(`RemoveHs(removeDefiningBondStereo=True)`). Not covered: substance groups
(the layer is always `[]`, so SRU, COP and atropisomer data groups play no
part), atom labels and atropisomers in the CXSMILES layer, and the SHA1 is
over zchem's text.

**JSON.** Only the first conformer is kept (a `Mol` has one set of
coordinates). Properties, substance groups, partial charges, queries and
`cipRanks`/`atomRings` are not read or written; the aromatic atoms and bonds
of the RDKit extension are written and not used when reading (zchem perceives
aromaticity itself from the Kekule bonds, which gives the same atoms for the
molecules compared). Hydrogen atoms in the file are folded into counts,
coordinates follow the atoms that stay. A stereo mark `"other"` and bond
stereo `either` and the atropisomer values are ignored. Bond stereo is
`cis`/`trans` relative to `stereoAtoms`, which zchem writes as stored, RDKit
as CIP-ranked references; both read each other's.

### Drawing: reference depictions, annotations, grids and reactions

There is no oracle for drawings: RDKit's `MolDraw2D` has its own layout and
text engine and zchem does not reproduce either. What is checked is
structure (`svg.zig` tests, `scripts/compare_depict_align.py`) and what
looks wrong when rendered.

- Matching a reference (`depict_align`, `depict.Options.fixed`): atoms
  paired with reference atoms get exactly the reference coordinates. A ring
  system that contains some of them is moved as a rigid body, fitted to
  them by least squares (a mirror image allowed), so the fit is exact only
  where the reference has the shape of the ring system; RDKit places ring
  atoms one by one from the coordinate map. The rest of the fragment is
  laid out around the fixed atoms by zchem's own assembly, so the
  coordinates of the substituents differ from RDKit's. Where the reference
  shows a double bond of the core the other way round than the molecule
  has it, RDKit keeps the reference geometry (the stereo is then wrong in
  the drawing); `zchem depict --align-to` instead draws that molecule with
  its own layout and says so. The pairs come from the first match of the
  reference read as a pattern (`Query.fromMol`, no chirality); RDKit takes
  a match the caller supplies or the first one of `GetSubstructMatch`.
- `alignDepiction` allows a mirror image by default (`allow_mirror`): a
  depiction is coordinates plus wedges drawn from the chiral tags, so a
  mirrored drawing is the same molecule. `AlignDepict` is a rigid
  alignment.
- `straighten` turns the depiction by the smallest rotation that puts the
  bonds on multiples of 30 degrees, by the circular mean over all bonds
  (RDKit's `StraightenDepiction` has the option `minimizeRotation`; zchem
  always minimizes).
- Labels: CIP labels use zchem's new labeler (`cip.zig`), as RDKit's
  `addStereoAnnotation` does in recent releases; enhanced stereo groups are
  written `abs`, `or1`, `and1`, numbered by their id or in order. Notes are placed by a simple search over 24 directions that
  avoids bonds, labels and other notes; RDKit's annotation placement
  differs and may overlap where zchem's does not (and the reverse).
- A fixed image size scales the drawing, text included, and keeps the legend
  in a band of constant size below it; `MolsToGridImage` scales molecules to
  one common size, zchem leaves small molecules at their natural size
  (`GridOptions.scale_up`).
- Reactions are drawn from their components' SMILES: query-only features of
  reaction SMARTS (`[C;H2:1]`, `~`, `*` with logic) cannot be drawn. Agents
  are written above the arrow at 0.7 of the size; atom maps are off unless
  asked for.
- `weightHighlights` draws a circle per atom (radius and opacity grow with
  the weight); RDKit's `GetSimilarityMapFromWeights` draws a contour plot
  over the whole molecule.

### InChI

`zchem.inchi` (built with `-Dinchi=PATH`) does what RDKit's
`External/INCHI-API/inchi.cpp` does: it hands the IUPAC library a Kekule
copy of the molecule with stereo as 0D parities, and reads the library's
reconstructed structure back. zchem builds InChI 1.07.5; the RDKit
2026.09.2 wheel used as oracle bundles 1.07.3. Between the two releases
the changes are bug fixes (memory, fuzzer findings, polymers); no
difference on the test set comes from the version. Deliberate differences
in the translation:

- No coordinates: zchem's chirality tags and cis/trans marks decide, always
  as 0D parities. RDKit also passes the coordinates of a conformer, and the
  library then reads double-bond and some tetrahedral stereo from the
  geometry, which can disagree with the molecule's own marks.
- Hydrogen counts: RDKit passes -1 ("library, add hydrogens") for C, N, O
  and the halogens and its own count for other elements and radicals;
  zchem passes its own count for every atom. No difference on the test set.
- Isotopes go in as mass numbers, not as RDKit's shift from its own rounded
  average mass (which is only right where that rounding agrees with the
  library's table). Isotopes coming back are taken relative to the library's
  own average mass (`get_atomic_mass`); RDKit drops an isotope whose mass
  equals the rounded average (`[12C]`).
- An atom with more than 20 bonds to higher-numbered atoms has the bond
  listed at the other atom instead of failing.
- Isotopic hydrogens of the reconstructed structure become atoms for all
  three isotopes on one atom (RDKit keeps only the first).
- The reconstruction clean-up (`src/inchi_cleanup.zig`) ports RDKit's
  `cleanUp` except `_Valence5NCleanUp6` to `9` (four substructure patterns
  from PubChem); none is needed on the test set.
- Standard InChI by default; options go through as text, with `/` and `-`
  both accepted as the option prefix on every platform.

`scripts/compare_inchi.py` on the 47,890 organic molecules (no metals, up to
70 heavy atoms) of the OpenEye CCD set:

| check | result |
| --- | --- |
| InChI and InChIKey equal to RDKit's `MolToInchi` of the same SMILES | 47,747 |
| lone-pair centres with a ring-closure digit (`lonepair`) | 9 |
| bridgehead marks of achiral cages zchem drops (`cage`, "Cage bridgeheads") | 134 |
| InChI to molecule to InChI unchanged | 47,869 |
| not reconstructed by the library, RDKit's round trip gives the same | 21 |
| different InChI for shuffled atom orders | 0 |

The 9 are the SMILES reading difference of "Lone-pair stereocentres with a
ring-closure digit": with `--smiles-dialect rdkit` zchem agrees with RDKit
on all of them, and against the InChI stored in the CCD, zchem's default
reading is the right one for the 8 that have one (sulfonium centres of
thiosugars, BJ1, KTL, NR3, ...).

The 21 round-trip cases are the library's: InChIs from which
`GetStructFromINCHI` rebuilds a structure whose InChI has a different
mobile-hydrogen layer (15: pyridoxal phosphate imines, tetrazoles and
oximes next to a charged nitrogen, flavin dinucleotides, bromic acid, a
boronate) or one that no valence model accepts (6: chlorate, periodate and
four sulfonium thiosugars). RDKit's `InchiToMol` and `MolToInchi` give the
same result for every one of them.

Against the InChI stored in the CCD (45,178 of the organic components store
a standard InChI): from the OpenEye SMILES, zchem's InChI equals the stored
one for 42,712 and RDKit's for 42,748 (the 8 sulfonium centres above go
to zchem; 44 components go to RDKit, `only_rdkit_cage`: the stored InChI,
computed from the model, defines the bridgeheads of an achiral cage that
zchem drops, see "Cage bridgeheads").
From the component's own atom table and ideal coordinates (`zchem ccd`,
then `zchem inchi`), 43,665 match. Of the 1,513 that do not, 4 are
components `zchem ccd` does not build, and for 1,503 RDKit's InChI of the
SMILES zchem built is zchem's InChI: the molecule differs from the stored
descriptor, not the InChI step (protonation, stereo the descriptor does not
have, and the cases of "Building from the CCD"; 102 of them differ only in
the `/t` layer, bridgehead marks of achiral cages read from the model,
each checked as in "Cage bridgeheads"). The other 6 (AFI, GVD,
HQP, NHH, S02, VDB) are 4-substituted cyclohexylidenes and
cyclohexadienylidenes, where a ring carbon and the exocyclic double bond
are stereogenic only together. RDKit drops both marks when it reads
zchem's SMILES; the stored InChI has a different `/m` or `/b` or lacks the
centre; the InChI the library computes from the 3D coordinates (RDKit's
`MolToInchi` of the ccd2rdmol molecule, conformer passed) is zchem's in
all six, so zchem's 0D parities say what the geometry says.

Checked the same way against the InChI the library reads from the 3D
coordinates itself, zchem differs from both it and the stored one for
about 120 components, in three classes:

- Cage bridgeheads (adamantanes, bicyclo[1.1.1]pentanes,
  bicyclo[2.2.2]octanes, about 100): zchem drops these marks on purpose
  (see "Building from the CCD"), and the library, which counts them as
  stereocentres, writes them as undefined (`/t...,21?`) or leaves out a
  relative `/t` layer. From coordinates it reads them. Not an InChI fault.
- Conjugated double bonds inside porphyrin-like macrocycles (8): zchem
  keeps no cis/trans mark on them; the library treats double and
  alternating bonds in rings of eight or more as stereogenic and writes
  them as undefined (`/b...?`).
- A few imines whose 3D geometry the library considers too close to linear
  to read (I21, MCI): zchem's mark from the same coordinates goes in as a
  0D parity and appears in the InChI.

No translation fault of zchem's (atom, bond, charge, hydrogen or parity
mapping) was found: every InChI that differs from RDKit's of the same
molecule traces back to the molecule.

### Fingerprint index searches

`zchem index search` (`fpindex.zig`, `docs/fpindex.md`) has no RDKit
counterpart; `scripts/bench_index.py check` compares it with RDKit's bulk
functions over the same bit vectors. Tanimoto and Dice hits and scores are
the same doubles, for threshold and k-nearest searches (k-nearest ties are
broken by input line). Tversky scores can differ in the last bits: the
RDKit 2026.09.2 wheel for arm64 computes the denominator
a·y + b·z + (1 − a − b)·x with fused multiply-adds (every difference on a
grid of bit counts matches `fma((1 − a − b), x, fma(a, y, b·z))`), zchem
rounds each operation, as `fingerprint.tversky` always has. Targets whose
scores differ only there can swap places or fall on either side of a k
cut-off.

### 3D pharmacophores and feature maps

`pharm3d.zig` ports the matching half of `Pharm3D/EmbedLib.py`
(`MatchPharmacophoreToMol`, the `CombiEnum` order, `GetAtomMatch`,
`Check2DBounds`, `CoarseScreenPharmacophore`). Where RDKit checks a combination
of molecule features against the distance-geometry bounds matrix of the
molecule (screen, then triangle smoothing), zchem checks the distances between
the positions of the features as the molecule is placed: the test "does this
conformer satisfy the pharmacophore". The bounds are inclusive.
`coarseScreen` is the screen over a bounds matrix, for a caller that has one.

`embedPharmacophore` (`zchem pharm3d embed`) is `EmbedPharmacophore` on
zchem's embedder: `pharmacophoreBounds` writes the pharmacophore into
`embed.boundsMatrix` of the molecule with its hydrogens (`ReplaceGroup` for
features of several atoms, `addCentroid`), and attempt i embeds with the
seed `seed + 10 * i`, as RDKit numbers them. Deliberate differences: the
pharmacophore's range and the molecule's are intersected (RDKit overwrites
the molecule's bounds, so a wide pharmacophore range can loosen a bond),
pairs the pharmacophore leaves open are not touched, the extra point of a
ring is pulled to the centroid of its atoms (its distances to the atoms
alone let it sit a third of an Angstrom off the ring plane, so a distance
met by the point was missed by the ring centre), and the conformers are
optimized with UFF, the pharmacophore's pairs held as restraints, unless
`optimize` is off (RDKit returns distance-geometry coordinates and never
checks the distances). RDKit's chiral-volume filter is the embedder's own
stereo check. `compare_pharm3d.py` part (d) embeds pharmacophores of 2 to 4
features (bounds the distances of an RDKit conformer +- 0.5 A) onto every
third of its 1,000 molecules (331) with both toolkits, five attempts each:
RDKit returns 585 conformers, 526 of which keep every feature-centroid
distance within 0.1 A of its bounds; zchem 1,655, all of which do (1,633
without the optimization). `emb_z_worse` (RDKit has a conforming conformer
and zchem none), `emb_z_fail` and `emb_z_smooth` are 0. With bounds +- 0.2
A (`--embed-margin 0.2`, 299 molecules) zchem's bounds do not smooth for
one: a `ZnBinder` feature of four atoms (carboxylate and the ring carbon),
which `ReplaceGroup` treats as a square, so its point is not held at a
centre; RDKit smooths the bounds but has no conformer that meets the
pharmacophore either.

Features of one definition (two imidazole rings for `BasicGroup`, several
`ZnBinder` groups) come in the order the SMARTS matcher finds them, which
is not always RDKit's, so assignments can be listed in another order
(`pharm_order`, 6 of 23,816 comparisons in the 1,000-molecule run) and a
feature map built from the features has its points in another order. The
set of assignments, and every score, is the same.

The atoms of a feature are listed in the order of the SMARTS match, which
for some patterns (the ring atoms of an imidazole in `BasicGroup`) differs
from RDKit's; the sets are the same, and the feature map scores, which use
positions, agree. `scripts/compare_pharm3d.py` counts them as
`pharm_atom_order` and compares assignments as sets of atoms.

`featmap.zig` follows `FeatMaps.py`, `FeatMapPoint.py`, `FeatMapParser.py`
and `FeatMapUtils.py`, with these departures:

- `ScoreFeats` in the `Closest` mode scores each probe feature against a
  stale loop variable, `sFeat`, left over from the loops above it (the last
  map point of the last probe feature that had a matching family) instead of
  the closest map point it just found. zchem scores against the closest
  point, as the code intends. For a single map point per family the two
  agree; otherwise RDKit's total depends on the order of the probe's
  features. The comparison script runs RDKit's function with that line
  fixed and counts the probes for which RDKit's own differs
  (`map_closest_rdkit`).
- A map point without a weight is `None` in RDKit (scoring it raises); in
  zchem the weight is 0 unless given.
- `MergeFeatPoints` keeps RDKit's behaviour that its neighbour lists are never
  pruned after a merge (`nbrList.remove(fi)` looks for an integer in a list of
  tuples), so that merging is decided with the original distance matrix and
  only the `featsInPlay` bookkeeping excludes merged points. The distance
  metric compares squared distances against the tolerance in the list
  construction, as RDKit does: `GetFeatFeatDistMatrix` keeps squared
  distances below `tol^2` and `MergeFeatPoints` then keeps those below
  `tol`, so the distance tolerance is effectively compared against the
  squared distance (with `--tol 4`, two points 2.7 apart do not merge:
  7.29 > 4). zchem keeps this and `featmap --help` says so.
- The text format writer (`featmap.write`) has no RDKit counterpart (RDKit
  has no writer); numbers are written in the shortest form that reads back
  exactly. The reader keeps RDKit's quirks (a backslash continuation keeps
  the backslash, a keyword with several `=` uses the first two parts).

### Conformer tools (constraints, L-BFGS, scans, ensembles)

`scripts/compare_conformers.py` (RDKit 2026.09.2; ordinary organic molecules
of the OpenEye CCD set with at most 40 heavy atoms, ETKDG geometries).

- Constraints (`forcefield/constraints.zig`) are ports of RDKit's
  `ForceField` distance, angle, torsion and position constraints and fixed
  points, with RDKit's energies and gradients. On 100 molecules (99 for
  torsions) for each of five constraint types and both force fields the energy at the input
  coordinates agrees to 5e-7 kcal/mol and at zchem's minimized coordinates
  (rounded to 4 decimals by the Molfile) to 1e-4 for distances, positions
  and fixed atoms and 1e-2 for angles and torsions, except where a
  constraint forces atoms into
  a clash (UFF van der Waals terms of 10^3 to 10^11 kcal/mol, where 4
  decimals of the coordinates change the energy), and where a torsion
  constraint ends with one of its angles at 180 degrees: 8MS (an MMFF
  torsion H-C-C-N turned from 65 to -174.6 degrees) ends with the H-C-C
  angle at 179.98 degrees, where the dihedral is degenerate; zchem's own
  coordinates have the target torsion, but on the 4-decimal coordinates of
  the SD file RDKit measures -176.6 degrees, 2 degrees off, and with the
  force constant 100 its constraint term adds about 400 kcal/mol: a
  rounding artefact of the file, not a difference of the field). Constrained quantities
  after minimization agree with RDKit's. Where the constraint asks for what
  the molecule cannot do (a ring torsion turned by 120 degrees, a
  bonded atom pair pulled 0.6 A) the two minimizers end in different
  states.
- A torsion constraint over a straight angle (i-j-k or j-k-l collinear, or
  j and k in one place) has no defined dihedral, and RDKit's gradient
  (`TorsionConstraint.cpp`) divides 0 by 0 there: NaN, also when the
  constraint is satisfied. zchem adds no gradient for a satisfied
  constraint and none from a degenerate side, so the gradient stays
  finite. For any other geometry the values are the same bits as before.
- L-BFGS (`forcefield/lbfgs.zig`, `bfgs.Options.method = .lbfgs`) is not in
  RDKit. It is a two-loop recursion with a strong-Wolfe line search and
  reaches a minimum of the same field as the dense BFGS port, but
  not the same minimum from an unminimized start: of 560 molecules, 6 to
  10% end in a lower and 4 to 8% in a higher minimum (the gradient
  threshold is the same). It takes about three times the iterations and
  1.2 to 2.5 times the time of dense BFGS up to 150 atoms (median ratios
  1.8 to 2.6 in the last run, on a shared machine), where the force
  field costs more than the inverse Hessian; it is there for memory (linear
  in the number of coordinates), and dense BFGS stays the default.
- Torsion scans (`conformers.torsionScan`, `zchem torsion-scan`) follow
  the scan one writes with RDKit: turn the dihedral
  (`SetDihedralDeg`), add `MMFFAddTorsionConstraint(a, a, 100)`, minimize
  from the previous point. 102 of 105 scans (butane, biphenyl, 1,2-dichloroethane,
  an ester, benzamide and 100 random rotatable bonds, 37 points) agree with
  RDKit's profile to 0.1 kcal/mol (median of the largest difference 0.0000,
  90th percentile 0.0000); the other three land in a different basin at one
  point (up to 12 kcal/mol) and stay there, as scans started from
  the previous point do.
- RMSD matrices equal `GetBestRMS` (heavy atoms, symmetry,
  `symmetrizeConjugatedTerminalGroups`) to 2e-6 over 1,680 pairs; the
  symmetries are limited to 100,000 maps (RDKit: 1,000,000). Butina clusters
  of the matrix equal `rdkit.ML.Cluster.Butina` for 60 of 60 molecules. A
  cluster's representative is its member of lowest energy (RDKit has no
  such function). Boltzmann weights use k = 0.0019872041 kcal/(mol K) and
  agree with numpy to 2e-16.
- The rotor search (`conformers.rotorSearch`) has no RDKit counterpart.
  Rotatable bonds are those of `descriptors.rotatableBondCount` (RDKit's
  strict definition: no terminal, CH3, CF3, tert-butyl, amide-like or ring
  bonds). Conformers are deduplicated by RMSD without reflection, so two
  mirror-image gauche conformers of an achiral chain stay as two.

### Building, joining and enumerating

`zchem.brics_build`, `zchem.molzip` and `zchem.mol_enumerator`
(`scripts/compare_build.py`). Where RDKit's result depends on atom order,
zchem's does not.

- `BRICSBuild`: the joins are RDKit's 43 reverse reactions, run in its
  order and with its loop, quirks included: when a fragment fits both sides
  of a bond type only the join with the fragment as second reactant is made
  (RDKit overwrites the first), and `uniquify` remembers molecules per
  level. Shuffling (`scrambleReagents`) is not implemented, so the order of
  the molecules is RDKit's with it off. The generator works one seed at a
  time. Molecules are compared as canonical SMILES of the sanitized join
  (RDKit's are unsanitized); a join that does not sanitize is left out. The
  double bond of BRICS type 7 is made as a double bond, as the reverse
  reaction's product says.
- `molzip`: a label that occurs once stays in the result with its dummy; a
  join of two atoms that are bonded already is an error (RDKit: an
  invariant failure). RDKit's `FragmentOnBonds` mode keeps one record per
  label (the dummy's isotope) and dummies that share an isotope overwrite
  each other's record, so a cut bond can stay open when its atoms have other
  cuts (RDKit restored the molecule in 2,813 of 2,924 random multi-cut
  cases of the CCD sample, zchem in 2,866, the rest being cut double
  bonds); zchem pairs every dummy with the dummy on the atom it names. A
  dummy labelled 0 (the first atom) is one RDKit does not join in one case
  of the sample. In the
  command line, `--label fragment` counts the atoms that are not dummies in
  the order written (the dummies of `FragmentOnBonds` come after the atoms
  of the molecule, which a SMILES cannot express); the library does that
  with `real_atom_labels`. The atom type label is given `atom_symbols`,
  the atom property label the labels of the atoms (zchem molecules have no
  properties). Coordinates, enhanced stereo groups and atom labels are not
  carried over.
- `MolEnumerator`: position variation, link nodes with two bonds and
  structural repeat units (head to tail, head to head, ladder polymers
  through `XBCORR`), in RDKit's order, with `maxPerOperation`. The files'
  query atoms (`A`, `Q`, ...) are not read (the Molfile reader rejects
  them). V2000 files are read too: `M  LIN` (one to the given count, as
  RDKit translates it) and SRU S-groups (`M  STY`, `SAL`, `SBL`, `SCN`,
  `SMT`, and `CRS` for ladders, which RDKit's reader refuses). Both work on
  the parent as RDKit's reader leaves it, sanitized and aromatic. The bonds
  of a link node's atom to its neighbours are single in every copy, as in
  RDKit's reaction, and every copy carries a copy of the atoms hanging on
  it. A link node in a ring can crash RDKit's `Enumerate` (segmentation
  fault); zchem enumerates it.

  **Stereo.** RDKit keeps the parent's chiral tags as they are on every
  atom, while the operations change bond lists: the bond to the dummy of a
  variable bond is replaced by a bond added at the end, and so are the
  crossing bonds of a repeat unit. A centre whose replaced bond was not its
  last comes out inverted: for a repeat unit next to a stereocentre, the
  product with one repeat, which is the molecule as drawn, has the other
  configuration (`C[C@@H](CN)C(=O)O |Sg:n:2:1-2:ht|` gives
  `C[C@H](CN)C(=O)O`). zchem gives each bond of a product, at each end, the
  bond of the parent it stands for and re-expresses the marks for the new
  bond lists; a mark it cannot carry is dropped. RDKit also loses cis/trans
  marks whose reference atom is replaced, and drops the mark of the copies
  of a link node between the first and the last; zchem keeps both. Stereo
  groups follow their atoms. `scripts/compare_build.py` checks this on the
  generated files (stereo kept; `--sample 1000`: 263 V3000, 342 V2000 and
  216 CXSMILES inputs compared, 9, 14 and 23 differing): every difference
  is a product set where RDKit lacks the molecule as drawn (`parent
  lacking`, 8, 13 and 21) or the same inversion with a count range that
  leaves the drawn molecule out, except one CXSMILES whose block has a
  wedge: RDKit then drops the cis/trans mark of an imine that the SMILES
  gives (it does so for the molecule itself, without any enumeration), so
  zchem's products keep a mark RDKit's lack. Order independence holds
  (`order_dep` 0). The CXSMILES round trip (`cx_roundtrip`: zchem writes,
  RDKit reads back) gives RDKit's products for every input; its `mol`
  column is that imine.

  **Aromatic heteroatoms.** A variable bond that lands on an aromatic
  heteroatom takes its hydrogen; one without (the pyridine-type nitrogen of
  imidazole, RDKit github 4381) takes the hydrogen of another aromatic
  heteroatom among the endpoints in the same ring system (both give
  1-methylimidazole, as in RDKit). RDKit clears the hydrogens of every
  aromatic heteroatom among the endpoints in every product, so a pyrrole
  whose substituent may sit on N or on C gives products that do not
  sanitize when it sits on C; zchem keeps the NH there (the `only zchem`
  count of `compare_build.py`). RDKit's Mol reader also leaves explicit
  hydrogen counts on stereocentres, so a variable bond onto a chiral ring
  carbon gives a pentavalent carbon in RDKit; zchem replaces the hydrogen.

### RASCAL, Fraggle and the substructure library

`scripts/compare_rascal.py` runs the three against RDKit 2026.09.2.

**RASCAL (`rascal.zig`, `zchem rascal`).** A port of `RascalMCES.cpp`,
`PartitionSet.cpp` and the result handling of `RascalResult.cpp`: the
screens, the modular product, the partition search and the choice among
equal cliques follow RDKit step by step. The number of bonds of the MCES, the
screening similarities and, with the same bond order, the fragment counts
agree. Where zchem differs:

- Which of several equal-sized MCESs is found first depends on the order of
  the bonds. RDKit's SMILES reader numbers ring-closure bonds after all the
  chain bonds; zchem's numbers them where the closing digit is written. For
  the same SMILES the two search in different orders, and when more than one
  MCES has the maximum size the atom count, fragment count or largest
  fragment can differ (about 1 comparison in 90 over the option sets of
  `compare_rascal.py`, every one of them reproduced exactly by RDKit when
  its molecules are renumbered the way zchem numbers the bonds; the
  similarity screens never differ; one pair of the 300 in the default
  options keeps a different one of the equal MCESs even then, an open
  question). `Options.canonical_order` (`--canonical`) renumbers atoms and
  bonds by canonical rank first, which makes the answer independent of the
  input order, at the price of being a different one of the equal MCESs from
  RDKit's.
- The search is bounded by `max_steps` and an `Interrupt`, not by a timeout
  in seconds. A cut-short result is flagged `timed_out`, as in RDKit.
- `completeAromaticRings` and `completeSmallestRings` compare rings by
  RDKit's ring SMILES, ported (`ringSmiles`): RDKit deletes every atom
  outside the ring that ends a bond (its `extractRings` tests
  `hasProp("ORIG_INDEX)")`, with a stray parenthesis, so the bonds between
  ring atoms that are not ring bonds stay too, and so do atoms without any
  bond, as fragments of their own), writes the canonical SMILES of what is
  left and turns `[nH]` and `[pH]` into `n` and `p`. The copy is not
  sanitized again, but the SMILES writer recomputes implicit hydrogens:
  an atom that lost a substituent gets a hydrogen in its place unless it
  was written in brackets, the stereo clean-up drops the tetrahedral marks
  and with them a lone bracket hydrogen on an uncharged, non-aromatic atom.
  zchem builds the same fragment and writes it with its port of RDKit's
  canonical ranking and writer (`fingerprint_mhfp_smiles.zig`), so the
  strings are RDKit's. The approximation this replaced (zchem's own
  canonical order, hydrogen counts of the whole molecule) gave another MCES
  size for 4 of 300 pairs (16 with `completeSmallestRings`); none remain.
  One difference is left: the E/Z mark of a double bond in a ring of eight
  or more atoms is written for every such bond, where RDKit keeps it only
  when the reference atoms the input's `/` and `\` gave are in the ring
  (see "Layered, ErG, 2D pharmacophore and MinHash fingerprints").
  Rings are the relevant cycles, a superset of RDKit's
  symmetrized SSSR for cage molecules. With `completeSmallestRings` and
  without `completeAromaticRings` RDKit compares strings it never made
  (undefined behaviour); zchem makes them.
- `equivalentAtoms` (`EquivalentAtoms.compile`, `--equivalent-atoms`): the
  atoms each SMARTS matches get the atomic numbers 110, 111, ... on copies of
  the molecules before anything else, as in RDKit, so every step (screens,
  labels, ring SMILES, which then contain `[Ds]` and the like) sees them as
  RDKit does. In the result's SMARTS such an atom is the recursive SMARTS of
  its class (`[$([F,Cl,Br,I])]`); RDKit pastes the class's text over its
  `[#110&A]`, which breaks for patterns of several atoms.
- `doEquivBondPruning` (`do_equiv_bond_pruning`, `--equiv-bond-pruning`) is
  a port of `findEquivalentBonds`, `checkEquivalentsAllowed` and
  `equivalentRootAlreadyDone`, with zchem's symmetry classes
  (`graph.canonicalRanks` without tie breaking) in place of RDKit's. RDKit's
  Python wrapper does not expose the option, so `compare_rascal.py` checks
  that the pruned search finds MCESs of the same number of bonds as RDKit's
  full one (it does for every pair; which of the equal MCESs comes back may
  change, as the option's purpose implies).
- `maxFragSeparation` pairs fragment k of the first molecule with fragment k
  of the second, each numbered by its lowest atom, as RDKit does; these are
  not always the same part of the MCES.
- The SMARTS is zchem's own (`[#6&a]:[#6&a]-[#6&A]` style, `D` for
  `exactConnectionsMatch`, explicit bond symbols, `@` with
  `ringMatchesRingOnly`) and matches both molecules; RDKit's text differs
  and the final tie-break between otherwise equal results compares it.
- A modular product with more than `maxBondMatchPairs` vertices returns no
  result without a log message.
- The linear assignment of the tier 2 screen is a Hungarian solver (RDKit
  uses a copy of scipy's); only the optimal total enters the screen, so the
  values agree.

**RASCAL clustering (`rascal_cluster.zig`, `zchem rascal-cluster`).** A port
of `RascalCluster.cpp` and `RascalButinaCluster.cpp` with
`RascalClusterOptions`' defaults: the proximity graph (MCES of every pair,
`trimSmallFrags`, `largestFragsOnly`, Johnson similarity), its connected
parts, `makeSubClusters` with `g_ij` on the MCES molecules
(`rascal.mcesMol`, a port of `getMcesMol`), `mergeClusters`, the singletons
and the members' order by mean similarity; Butina's neighbour lists and
cluster formation. `compare_rascal.py` part d clusters 30 sets of 40 CCD
molecules (a molecule, its nearest neighbours and some unrelated ones) with
both. Where zchem differs:

- RDKit sorts with `std::sort`, which orders equal elements as the C++
  library pleases; zchem's sorts are stable. Where the order of equal
  elements changes the clusters (initial clusters of the same size and
  first member: they decide which clusters `mergeClusters` compares while
  they grow), keeping the order they were made in gives RDKit's clusters in
  every set of the test. Where it only changes the order of members (equal
  mean similarities, often 0 in the singletons) or of clusters of the same
  size, RDKit's order can differ (about 12 of 30 sets for the fuzzy clusters, 2 to 5
  for Butina's; the script counts these as information). RDKit's order
  there may also depend on the platform its C++ library comes from.
- The similarity of a pair depends on which of several equal MCESs the
  search finds (see the first item above): after small fragments are
  dropped two equal MCESs can score differently, and an edge of the graph
  can appear or go. One or two sets of 30 differ this way, and RDKit gives
  zchem's clusters when its molecules are renumbered the way zchem numbers
  the bonds (the script checks this). `Options.search.canonical_order`
  (`--canonical`) makes the clusters independent of the atom order; they
  always depend on the order of the molecules, as RDKit's do.
- `getMcesMol` builds the MCES of a pair from a Kekule form of the first
  molecule. Where the MCES cuts through an aromatic system (an indole of
  which only the pyrrole ring is matched), which of its bonds stay double
  decides whether the remaining ring is aromatic again or saturated
  (`c1cc[nH]c1` against `C1CNC=C1`), and RDKit's canonical Kekule form is
  not zchem's. The MCES molecules then differ, and so can the MCESs between
  them that decide the sub-clusters: 2 of 30 fuzzy sets in one run of the
  script (traced pair by pair against a Python emulation of RDKit's code,
  which reproduces RDKit's clusters; every MCES molecule that differs is
  such a cut). Butina clustering does not use these molecules.
- An MCES that cannot be sanitized as a molecule of its own makes RDKit
  raise; zchem keeps the pair as an edge and leaves it out of the
  comparisons of `makeSubClusters`.
- The per-search limit is `--time-limit` (60 seconds by default, as
  RDKit's `RascalOptions.timeout` the clustering uses) or `--max-steps`.
  `--graph` writes the proximity graph, which RDKit does not expose.
- RDKit's Python `RascalClusterOptions.b` reads and writes `a` (the wrapper
  binds both names to the same member), so `b` cannot be changed from
  Python; the C++ default 2 is used. zchem's `--b` sets `b`.

**Fraggle (`fraggle.zig`, `zchem fraggle`).** A port of `FraggleSim.py`. The
similarities equal RDKit's to 1e-6. The text of a part is zchem's canonical
SMILES, which is not RDKit's string (see "Canonical SMILES strings differ"):
the parts are the same molecules, and so are the best parts, except that
when several parts have exactly the same similarity RDKit takes the first in
the sort order of its own strings and zchem the first in the order of its
own, so the reported part can be another of the tied ones (the script
counts these as ties; about 1 pair in 6 of the test set, mostly pairs where no part beats the plain fingerprint similarity, which every part then ties at). The pieces of a part (`*A.*B`) are joined in sorted
order; RDKit joins them in the order of their lowest atom, so its text
depends on how the molecule was numbered and zchem's does not. A part that cannot be read back as SMILES makes
RDKit raise; zchem returns `error.UnreadableFragment` (the CLI reports the
pair and goes on). Atoms are replaced without sanitizing the result: the
fingerprint only needs element, aromaticity and bond types, and RDKit's
sanitization (which would fall back to the unaltered molecule if it failed)
fails for no molecule in the test sets.

**Substructure library (`substruct_library.zig`, `zchem sublib`).** Modelled
on `rdSubstructLibrary` but with zchem's own file format and no pickling:
molecules are stored as `serialize` bytes or canonical SMILES, with a label,
and always screened with pattern fingerprints (RDKit's `PatternHolder`).
Hits equal a plain loop of substructure matches for any thread count and
come back in index order.

**Aromaticity models and graph utilities (`aromaticity_models.zig`,
`graph.zig`, `zchem aromaticity`, `zchem graph`).**
`scripts/compare_aromaticity_graph.py` compares them with RDKit 2026.09.2 on
the 47,624 ordinary organic molecules (no metals, at most 60 heavy atoms) of
the OpenEye CCD set.

- `aromaticity_models.apply` is `Chem.SetAromaticity` on a sanitized
  molecule, in place; the readers still use the default model, and `custom`
  has no counterpart. After `Kekulize(clearAromaticFlags=True)`, the aromatic
  atoms and bonds of `simple`, `mdl` and `rdkit` equal RDKit's on all of
  them. `mmff94` equals RDKit's on all but 21 (0.04%): the rule reads the
  double bonds of the Kekule structure, the two toolkits choose different
  Kekule structures of large fused systems (indolocarbazoles and the like),
  and for 20 of them zchem gives RDKit's answer when the same molecule is
  written in another atom order (the 21st is a system where RDKit's answer
  itself depends on the atom order). The rings are zchem's relevant cycles
  and RDKit's the symmetrized SSSR, which differ for 6 of the 47,624
  molecules; none of those changes an aromatic set of any model.
- Distance matrices (topological, `1/bond order` weighted, 3D of an
  RDKit-embedded conformer, 1e8 between fragments), shortest paths (equal
  length and valid; which of several shortest paths comes out is not
  RDKit's choice), `FindAllPathsOfLengthN` for N = 2 to 6,
  `FindAllSubgraphsOfLengthN` for N = 2 to 5, `FindAtomEnvironmentOfRadiusN`
  for radius 1 to 3, and the number of `FindUniqueSubgraphsOfLengthN` (with
  zchem's own hash for the discriminator, the classes are the same)
  agree on every molecule tested (all for distances, 300 conformers, 2,500 for paths, 1,761
  of at most 30 atoms for the rest). Bond indices are not those of RDKit for
  molecules with ring closures (RDKit adds the ring-closing bond at a
  different place), so the script compares bonds by their end atoms; the CLI
  has `--bond-atoms`. Paths and subgraphs longer than 8 and 16 bonds are not
  enumerated. Zero-order and dative bonds weigh 1 in the bond-order matrix.
- Symmetry classes (`CanonicalRankAtoms(breakTies=False)`) give the same
  partition on all 47,624 molecules, except those with marks on the
  bridgeheads of an achiral cage, which zchem drops ("Cage bridgeheads"):
  there zchem's partition is RDKit's of the molecule without them (19 of
  the 8,000 of the default sample, the script's `cage` column). Automorphisms are found by the
  substructure matcher with the molecule as the query, like
  `GetSubstructMatches(m, m, uniquify=False)`, so their counts equal RDKit's
  (two molecules reach the cap of 5,000) and, as there, they ignore stereo
  and hydrogen counts: the orbit of an atom can join atoms of different
  symmetry classes (578 molecules, for example tautomeric tetrazoles and
  triazoles, where the position of the `[nH]` is not part of the match).
- The ring accessors take a `RingSet`: `relevant` (zchem's rings, every
  smallest ring where several tie) or `sssr` (the subset chosen as the SSSR).
**Bounds matrix and constrained embedding (`embed.boundsMatrix`,
`Options.coord_map`, `distance_constraints`, `torsion_constraints`).** `boundsMatrix` is the matrix the embedder
uses, not a port of RDKit's `BoundsMatrixBuilder`. Bonds (UFF rest lengths,
±0.01) and angles (±0.035 rad, doubled at large sp2 atoms) follow RDKit's
rules and agree with `GetMoleculeBoundsMatrix` to the printed digits on
organic molecules. 1-4 pairs differ by design: zchem's tiers (`Tier.chair`
holds saturated six-membered rings near chair torsions and chains between
sp3 atoms staggered; `standard` keeps flat ring systems, small rings and
secondary amides/esters; `relaxed` only marked double bonds) raise lower
bounds by up to 0.3 A (95th percentile on the CCD sample) where RDKit
allows any torsion. Further pairs: lower bounds from van der Waals radii
(scaled for 1-5 and 1-6 pairs) and 1.8 A for N/O-H...N/O pairs, as RDKit,
but without RDKit's 1-5 bounds through angles; after smoothing the 5 %
quantile is 1.3 A below RDKit's lower bound. RDKit's own ETKDG conformers
(which do not keep RDKit's bounds either: its 3D stage replaces 1-4 bounds
by torsion terms) leave zchem's 1-4 bounds in most molecules, mostly
because of the chair and staggering tier. A matrix passed back through
`Options.bounds` is smoothed again and never loosened to another tier.

With fixed coordinates the distances among the fixed atoms are pinned and
smoothed with a tolerance of 0.05, as RDKit does; then, unlike RDKit's
`EmbedMolecule(coordMap=...)`, a distance-geometry conformer whose fixed
atoms superpose with an RMSD above 0.3 A (as a rule their mirror image,
which pinned distances allow) is thrown away, and the conformer is
superposed onto the positions and optimized with tethers (k = 100, as
`ConstrainedEmbed` with `useTethers`) in one step. Distance ranges are held
in the optimization with k = 1000, steeper than RDKit's usual 100, so that
strained ranges are missed by hundredths of an Angstrom rather than tenths.
Constrained molecules are embedded as one piece, fragments included (RDKit
ignores a `coordMap` on several fragments). `BoundsMatrix.addCentroid` is
RDKit's `EmbedLib.ReplaceGroup`; its point is held to its atoms as firmly
as a bond in the 3D stage and pulled to their centroid in both stages, and
restrained pairs with such a point are held between the atoms' centroids
during the optimization. With any constraint, the 3D stage takes chain
torsions between sp3 atoms to the nearest staggered arrangement instead of
anti (constraints that bring the ends of a chain together need gauche
torsions, which distance geometry has found).

`coordMapFromCore(.substructure)` takes the first match of the core, as
`ConstrainedEmbed` does, unless it would invert a stereocentre the core
fixes (the centre and three of its references placed): then the first
match that does not, out of 256 (a cyclopropane core mapped onto a
1,2-disubstituted cyclopropane either way round). Bonds and angles of the
fixed atoms that fail the geometry check at the caller's own positions (a
straight sp3 carbon in an RDKit conformer used as the core) are not held
against the conformer. `compare_constrained_embed.py` (232 scaffold cores,
RDKit's conformers): zchem embeds all (`z_only_fail` 0, was 2), core RMSD
quantiles 0.003/0.028/0.246 A against RDKit's 0.002/0.169/1.277, 5 above
0.1 A (RDKit 17).

## Known gaps (not intended)

- Standardization: no `Validate` (RDKit's validation checks), no
  `Pipeline`, no reading of RDKit's catalogue files (transforms, pairs and
  patterns are given as tables), and no tautomer enumeration callback or
  protected atoms.
- Reactions: products have no coordinates, non-tetrahedral stereo is not
  carried, enhanced stereo groups of reaction templates are not read (those
  of the reactants are carried as RDKit carries them), there is no reaction
  SMILES or RXN file reader, no reaction writer, and no counterpart of RDKit's
  in-place `RunReactantInPlace`, of protected atoms, of
  `ReduceProductToSideChains` or of the enumeration tools built on
  reactions.
- Allene stereo written as `@AL1`/`@AL2` is rejected (`@`/`@@` on the
  middle atom works, see "Allenes"). Non-tetrahedral stereo has no CIP
  labels, does not go through reactions or the embedder, and `@SP`, `@TB`
  or `@OH` without a number is dropped (see "Non-tetrahedral stereo").
- CIP descriptors exist for tetrahedral centres, double bonds and
  atropisomers (M/P) only: no descriptors for other geometries (allenes get
  none in RDKit either).
- The `zchem cip` command reads SMILES only.
- Reaction SMILES are not parsed (reaction SMARTS are, see "Reactions"). Of
  the CXSMILES extensions, query features, link nodes, S-groups and hydrogen
  bonds are refused, and atom labels and values skipped (see "CXSMILES and
  enhanced stereo").
- SMARTS: component-level grouping (`(C).(C)`) is only supported for the
  templates of a reaction (RDKit does not support it outside reactions
  either). Non-tetrahedral chirality
  classes in a pattern are accepted and ignored. Explicit `[#1]` atoms in a
  pattern only match hydrogens that are atoms of the target; there is no
  equivalent of RDKit's `mergeQueryHs` yet, which patterns written that way
  (the PAINS filters) rely on.
- Substructure search has no counterpart of RDKit's `useQueryQueryMatches`,
  `aromaticMatchesConjugated`, generic groups or enhanced stereo.
- For the macrocycles described in the next item, `R<n>` and `@{n}` count
  only the rings that are reported, so they come out lower than in RDKit.
- Ring perception returns the relevant cycles found from Horton's candidate
  set. Where a molecule has many equally small rings to choose from (the
  macrocycle of a cyclodextrin can be traced 2^n ways) only some are
  reported. Canonicalization does not depend on this, but aromaticity
  perception of such macrocycles could in principle depend on atom order.
  The counts RDKit defines on its ring set use the complete set
  (`relevant_cycles.zig`, see "Ring counts"); SMARTS ring primitives
  outside RDKit's fragment descriptors do not.
- Stereo perception of three-coordinate nitrogen follows RDKit's rules
  approximately (bridgehead and three-membered ring nitrogens only).
- Atom-mapped explicit hydrogens are kept as atoms; RDKit folds them.
- Of RDKit's other fingerprint options these are missing: the tautomer
  variant of the pattern fingerprint (for screening with a SMARTS, zchem
  derives the bits every match must have from the query itself,
  `fingerprint.pattern.QueryScreen`, where RDKit fingerprints the query
  molecule);
  for the hashed-subgraph fingerprint linear paths only
  (`branchedPaths=False`), custom atom invariants and density-driven
  folding (paths from given atoms and count simulation were added, see
  "RDKit-path fingerprint" below); for Morgan fingerprints count
  simulation, custom invariants and redundant environments; for atom pairs
  and torsions 3D distances, `onlyShortestPaths`, paths from or around given
  atoms and custom invariants. Layered and Avalon fingerprints do not exist.
  `zchem sim` compares Morgan fingerprints only.
- `zchem desc` prints floating-point columns by rounding the shortest decimal
  that identifies the double, not the double itself. A logP of
  2.51544999999999996 (shortest form 2.51545) is printed as 2.5155 where
  Python's `'%.4f'` gives 2.5154. One Crippen value in the Chemical Component
  Dictionary is affected; the numbers themselves are equal.

- Contradictory bond directions (`C\C(=C/F)/C`, both substituents on the same
  side) are resolved by taking the first mark on each atom, without a
  warning. RDKit resolves them differently.
- Very large or very symmetric input is bounded by the limits listed under
  "Limits on large input" below; past them the result is still a valid
  molecule but can be incomplete or depend on atom order.
- Refinement cannot separate every pair of non-equivalent atoms. Where it
  fails (the 24 atoms of a D6d C24 cage form two orbits but one class),
  canonical SMILES can depend on atom order.
- With more than eight doubtful ring-stereo marks in one fragment that each
  look removable on their own, all are kept without the joint test.
- A double bond left unspecified between specified ones cannot always be
  written so that every reader agrees. zchem moves marks to other bonds, and
  as a last resort onto a hydrogen written as an atom (`C(/[H])`). RDKit
  moves such a hydrogen's mark onto the neighbouring bond again, so in a few
  densely conjugated molecules it reads the unspecified bond as specified
  from zchem's output; zchem reads its own output correctly.
- 2D drawings of bridged ring systems, cages and metal clusters are valid
  but crowded: an atom lies on top of a bond it does not belong to (closer
  than 0.15 bond lengths) in 334 of 49,324 CCD molecules, most of them
  bridged bicycles, metal clusters and spiro centres next to a ring fusion.
  No two atoms come closer than 0.3 bond lengths in any of them; 14
  metal-oxo clusters have bonds shorter than half or longer than twice the
  normal length.
- Molecules that cannot be drawn without overlap at one bond length (a
  dendrimer of several thousand atoms, forty ligands on one atom) get a
  drawing with atoms on top of each other; the clean-up pass stops after a
  fixed amount of work.
- Bridgeheads are only locked together (see "Cage bridgeheads") in small
  bicycles: rings of up to eight atoms, or two fused rings of up to four.
  A bicyclo[4.3.1]decane or two fused cyclopentanes are judged mark by
  mark, so such a ring system read from 3D coordinates can keep redundant
  marks, and its canonical SMILES can differ from the one read from an
  unmarked SMILES. Trans-fused rings of five atoms and more, and in/out
  isomers of large bicycles, exist, so locking them would be wrong; a
  geometric test would be needed.
- A chiral centre is written as a wedge only if some single bond at it can
  carry one in the given drawing; with a neighbour drawn on top of another
  the centre is written without stereo. `molfile.WriteOptions.diagnostic`
  counts such centres, and `zchem convert` reports them.
- Enhanced stereo (V3000 `STERAC`/`STEREL` collections), atropisomers, the
  atom parity field, S-groups and atom aliases are not read; the first means
  every wedge is read as absolute configuration.
- With 3D coordinates there is no way to write an unspecified centre: the
  geometry always shows one configuration. This can also bring back stereo
  that was unspecified on reading: a double bond marked "either" next to a
  spiro atom is read without stereo, the spiro atom alone then means nothing
  and is dropped, but zchem's own 3D block shows both and reading it again
  finds a pair of marks that do mean something. Seen once in 1,861 embedded
  CCD molecules.
- 3D embedding: a non-aromatic sp2 atom shared by two small rings (the
  nitrogen of a bicyclic beta-lactam, of a Dewar pyrimidinone) is taken for
  flat in the distance bounds, as in RDKit. Where a five-membered ring is
  involved UFF pulls it into its pyramid afterwards; with two four-membered
  rings no conformer passes the geometry check and embedding fails. A
  molecule that cannot be embedded costs every attempt, each with dense
  BFGS minimizations whose cost per step grows with the square of the
  number of atoms, so a failure on 200 atoms takes minutes. There is no
  limited-memory minimizer yet.

## Limits on large input

Time and memory grow close to linearly with the size of the input for
chains, trees, peptides, polyenes, any number of fragments, and fused ring
systems made of small rings (polyacenes, graphene flakes, nanotubes, diamond
lattices); `scripts/stress.py` measures this. What is left is bounded by
fixed limits. No molecule of the CCD comes near any of them: the largest
has 200 heavy atoms, and no ranking search there examines even 64 rankings.

- **Ring perception** of one ring system stops after about 10^9 steps (a few
  seconds) or 2^25 stored numbers (a few hundred MB). The rings smaller than the
  size being worked on are reported, that size and all larger ones are not,
  and `RingInfo.truncated` is set. Which bonds are ring bonds is found
  separately and stays right. What reaches the limit is a system with rings
  of many thousand atoms that are not sums of smaller ones: a prism or belt
  of some 5,000 four-rings, a cycloparaphenylene of some 1,700 benzene
  rings. Finding such a ring means a search of the whole system from every
  atom, which is quadratic. Since the count of steps depends on how the
  atoms are numbered, a system close to the limit can be cut off at
  different sizes for different atom orders. RDKit has no such limit.
- **Aromaticity** in a fused system of more than 300 rings is only tested
  for single rings and pairs of rings, not for combinations of up to six.
  This is RDKit's limit and gives RDKit's result. Below it zchem only
  generates connected combinations, where RDKit goes through all of them: a
  graphene flake of 145 rings with one cyclopentadienone ring fused to it
  takes RDKit 16 s and zchem 4 ms.
- **SMARTS** may nest `$(` 32 deep, negate 32 times in a row and hold 1,024
  primitives in one atom or bond expression; more is a syntax error.
  Expressions are evaluated recursively, and without a bound a long enough
  pattern overflows the stack. RDKit has no such limits.
- **Canonical ranking** with stereo that the symmetry classes do not settle
  (cis/trans ring substitution and the like) tries every way of breaking the
  ties, per fragment, up to 4,096 complete rankings, or fewer for a fragment
  of more than 2,048 atoms (2^23 divided by the number of atoms, at least
  16). Past that the first choice is taken at every tie and the canonical
  SMILES can depend on atom order. It takes thousands of symmetry-related
  centres in one fragment to get there, a ring of 2,000 `CH(OH)` groups;
  1,000 molecules of 1,4-dimethylcyclohexane in one SMILES are 1,000 small
  searches.
- **Canonical CXSMILES** of a molecule with k OR and AND stereo groups
  writes the molecule 2^k times, once for each combination of inverted
  groups, and keeps the smallest text. Up to 10 groups (1,024 writes); with
  more, the groups are settled one at a time in their stored order, and the
  result can depend on how the groups were numbered on input.
- **Stereo clean-up** tests each doubtful ring-stereo mark by inverting it
  and ranking the fragment again. When marks times rankings times atoms of a
  fragment exceeds 2^22 the test is skipped and the marks are kept, also
  those that mean nothing; two descriptions of such a molecule that differ
  in a meaningless mark then get different canonical SMILES. A ring of
  about 130 `CH(OH)` centres is where this starts.
- **Atom-pair fingerprints** have no fixed limit either. They take every
  pair of atoms at most 30 bonds apart, found by a search from each atom
  that stops at that distance: time grows with the atoms times the size of
  their 30-bond neighbourhoods (quadratic for a compact molecule, as in
  RDKit, which also stores the whole distance matrix), memory with the
  number of pairs (4 bytes each for bits, 8 for unfolded counts). Torsions
  grow with the number of paths of four atoms, linearly for bounded degree.
- **Morgan fingerprints** have no fixed limit; what they cost follows the
  size of the atom environments, not the size of the molecule. Up to 512
  bonds every atom keeps a bit per bond. Above that an atom keeps only the
  bonds that entered its environment in the last three rounds, and every
  environment reported leaves a 16-byte reference in a hash table. 100,000
  atoms in a chain take 20 MB and 10 ms at radius 2, and 150 MB and 0.2 s at
  radius 32, where there are 3.2 million environments; in a graphene flake
  290 MB and 1.1 s at radius 32. In a diamond lattice the outermost shell of
  an environment grows with the square of the radius: 260 MB at radius 8,
  2.8 GB and 16 s at radius 32. What stays quadratic is a graph whose
  environments are most of the molecule after a few rounds, which nothing
  that fits into space is: a random graph of 100,000 atoms with three bonds
  each takes 300 MB at radius 8 and 1.1 GB at radius 10, and twice as much
  with every round until the environments meet. RDKit keeps a bit per bond
  for every atom, and for every environment, whatever the size.
- **Marvin multiple groups** (`MultipleSgroup`, whose `title` is the number
  of copies) may expand a molecule to at most 10,000 atoms
  (`mrv_sgroup.max_multiple_atoms`); a larger count is an error ("MultipleSgroup
  expands the molecule to more than 10000 atoms"). Each copy is inserted
  into the atom lists after the previous one, as RDKit does, which takes
  quadratic time: without a bound a title of 10^8 in a file of a few hundred
  bytes runs until memory is gone. RDKit has no such limit.
- **Resonance structures** (`resonance.enumerate`, `zchem resonance`): the
  walk over the bond orders of a conjugated group and the ways of placing
  its non-bonded electrons is RDKit's, and for a large group with many
  charged atoms it grows exponentially while finding nothing new. It stops
  after `Options.max_steps` steps (2^24, a few seconds; `--max-steps N`),
  returns the structures found so far and sets `Result.truncated`; the
  command says so on standard error. Six molecules of the CCD get there
  (a fullerene, a phthalocyanine, oligomers of charged aromatic units such
  as L0T), and a limit 60 times as high finds no further structure for any
  of them. A result cut off this way can depend on the order of the atoms.
  RDKit has no such limit.
- **Enumeration** (`mol_enumerator`, `zchem enumerate`) refuses a
  molecule description of which one product would have more than 10,000
  atoms (`max_atoms`), checked before it is built: a repeat unit with the
  count `1000000` or a link node repeated 5,000 times. A repeat count too
  large for a 64-bit number is read as the largest one, so the limit
  decides. RDKit builds whatever the counts say (and wraps such a count
  around).
- **PDB output** (`pdb.write`, `zchem convert --out pdb`) refuses a
  molecule of more than 99,999 atoms (`max_atoms`, what the 5-column serial
  numbers can count) or with a coordinate outside -999.999 to 9999.999
  after rounding (the 8 columns of `x`, `y`, `z`): such a record is
  reported and left out, and nothing of it is written. RDKit does not
  check, and numbers that need more columns shift the ones after them.


### Chemical features, drug-likeness rules and the SA score

`features.zig` reads RDKit's feature definition format (`FeatureParser.cpp`:
`AtomType` combination by `,$(...)` and `[!$(...);`, `DefineFeature`
blocks, `Weights` normalized to sum one, line continuation) and keeps its
matching rules: definitions in file order, distinct atom sets (at most 1000
per definition), and a match is dropped when an earlier feature of the same
family contains its atoms. The embedded file is `Data/BaseFeatures.fdef` of
RDKit 2026.09.2 (27 definitions; the working tree's copy differs only in how
two SMARTS are spelled). On the organic test set (47,892 molecules, 764,442
features) the (family, type, sorted atom ids) multisets agree with RDKit for
every molecule, and a random atom order gives the same features.

- Not implemented: `FeatureFactory` serialization, `GetFeatureFamilies` and
  `GetFeatureDefs` listings, and the other conformers (a molecule has one
  coordinate set in zchem). A feature's position is null instead of an error
  when the molecule has no coordinates or the number of weights differs from
  the number of pattern atoms (RDKit raises when asked for the position).
- The atoms of a feature are in the order of the pattern atoms. For a pattern
  with several automorphisms (`tButyl`) the mapping kept for an atom set may
  differ from RDKit's; the set, and positions where the weights agree, do
  not.

`rules.zig` has no RDKit counterpart: the limits are the published ones, as
SwissADME applies them where the paper leaves room, and are listed in the
module header. Choices that matter:

- logP is Wildman-Crippen everywhere; the papers use ClogP, ALogP98 and XLogP.
- The rule of five passes with one violation; every other rule passes with
  none. Veber is rotatable bonds and TPSA only (not the alternative of at most
  12 hydrogen-bond donors and acceptors). Lead-like is 250 <= MW <= 350,
  logP <= 3.5 and at most 7 rotatable bonds.
- `scripts/compare_features.py` recomputes every rule from RDKit's
  descriptors and compares the verdicts and the failed criteria; all agree
  on the 47,892 molecules. Muegge's ring limit counts every relevant cycle
  (`descriptors.relevantRingCount`), as RDKit's `CalcNumRings` does, not
  the size of an SSSR, which is one smaller for adamantane and similar
  cages (see "Ring counts").

`sascore.zig` follows `sascorer.py` (RDKit's `Contrib/SA_Score`, including the
version 1.1 density term and the one-term macrocycle penalty). The fragment
table is the unfolded Morgan radius-2 scores of `fpscores.pkl.gz` (705,292
identifiers, 3,549 distinct scores), stored by `scripts/gen_sa_scores.py` as a
2.9 MB file; every score has four decimals and is kept exactly. Morgan counts
are bit-identical to RDKit's, so the fragment term is exact. On the organic
test set 47,889 of 47,892 scores agree to 1e-4 (largest difference 5e-7); the
remaining 3 differ only in the stereocentre count (`FindMolChiralCenters`
with `includeUnassigned`, RDKit's legacy perception, as in `descriptors`):
three small phosphorus compounds such as `[O-][PH2]=O` that RDKit counts as a
stereocentre and zchem does not (score 0.42 lower in zchem). 87 more
(`sa_score_cage`) are inputs whose cage bridgehead marks zchem drops (see
"Cage bridgeheads"): RDKit's legacy stereocentre count, and so its score,
depends on those marks, and its score of the input without them is zchem's.
A macrocycle is a ring of the SSSR zchem picked with more than eight atoms.

### Layered, ErG, 2D pharmacophore and MinHash fingerprints

`scripts/compare_fingerprints.py` compares these with RDKit 2026.09.2 on the
organic molecules of the CCD (47,892; no metals, at most 70 heavy atoms),
which both toolkits read from the same SMILES in the same atom order.

- **Layered** (`fingerprint.layered`, `Chem.LayeredFingerprint`, 2048 bits):
  identical for every molecule. Layer 5 hashes the size of the smallest ring
  through each bond, taken from zchem's relevant cycles where RDKit uses its
  symmetrized SSSR; the SSSR can miss the smallest ring through a bond only
  in cages, and none of the test set shows it. Linear paths only
  (`branchedPaths=False`), `fromAtoms`, `atomCounts`, `setOnlyBits` and query
  molecules are not supported. `branchedPaths=False` is left out on
  purpose: without `fromAtoms`, RDKit 2026.09.2 asks
  `findAllPathsOfLengthsMtoN` for paths with `useBonds=false`, gets paths
  of atom indices, and hashes them as bond indices (reading past its bond
  table for the last atom of a chain), so there is no meaningful result to
  reproduce.
- **ErG** (`fingerprint.erg`, `rdReducedGraphs.GetErGFingerprint`, 315
  values): identical for every molecule (within 1e-6). The ring nodes come
  from the relevant cycles, RDKit's from the symmetrized SSSR: one node per
  ring of fewer than eight atoms, so a cage where the two sets differ would
  get a different number of nodes (none in the test set). Custom atom types
  are not supported.
- **2D pharmacophores** (`fingerprint.pharm2d`, `Generate.Gen2DFingerprint`):
  Gobbi-Poppinger (`Gobbi_Pharm2D.factory`, 39,972 bits) identical for every
  molecule, as bits and as counts; the factory over `BaseFeatures.fdef`
  (bins (0,2), (2,5), (5,8), no pruning) identical as well. Bit ids are RDKit's numbering (family combinations of
  the sorted family names, then scaffolds of distance bins). One deliberate
  difference: with features of several atoms (`Aromatic`,
  `LumpedHydrophobe`), the shortest distances between three features need
  not satisfy the triangle inequality, and with `trianglePruneBins` (the
  default) their scaffold may have no bit. RDKit then raises `IndexError` for
  the whole molecule (the RDKit Book's example factory, bins (0,2), (2,5),
  (5,8), fails on dopamine); zchem leaves that one pharmacophore out.
  `pharm2d.base` therefore builds the `BaseFeatures` factory without pruning,
  and the comparison uses `trianglePruneBins=False` on both sides.
  Only shortest-path distances exist (RDKit has no other). With bond
  orders (`includeBondOrder`, `zchem fp --bond-order`; a bond is `1 / bond
  order` long, an aromatic one 2/3) both factories are identical for every
  molecule too. The distances are cut to integers, and three aromatic bonds
  sum to 2 or to just under 2 depending on the order of the additions, so
  zchem computes that matrix with RDKit's Floyd-Warshall in RDKit's loop
  order (`graph.distanceMatrix`, whose last bits can differ, is not used).
- **MHFP and SECFP** (`fingerprint.mhfp`, `rdMHFPFingerprint.MHFPEncoder`):
  these hash SMILES strings (rings, and atom environments of radius 1 to 3
  written from their centre atom), so they agree only if every string is
  RDKit's character for character. zchem's own canonical SMILES are not
  (see "Canonical SMILES strings differ"); `fingerprint_mhfp_smiles.zig`
  ports RDKit's canonical ranking (`new_canon`), canonical traversal and atom
  and bond writers for these fragments, with RDKit's fragment conventions:
  atoms keep stale properties (a bracket hydrogen stays explicit, other
  hydrogen counts are recomputed for the fragment), aromatic flags stay on
  atoms whose ring was cut, and charges compare as unsigned numbers in the
  ranking. RDKit's fragment SMILES are not independent of atom order: the
  ranking ignores aromaticity, so a `C` and a `c` that are otherwise alike
  tie and are told apart by their position in the fragment, which is their
  position in RDKit's copy of the molecule renumbered by its own canonical
  ranks (with chirality and legacy E/Z labels). zchem reproduces that order.
  Ring shingles are isomeric: a double bond with an E/Z mark in a ring of
  eight or more atoms is written with `/` and `\` (`C1=C\CCCCCCC/1`).
  `fingerprint_mhfp_smiles.zig` ports `Canon::canonicalizeDoubleBonds` for
  that (for fragments whose atoms have at most two neighbours, which every
  ring fragment is), and ranks the fragment's atoms with the marks as RDKit
  does. RDKit's marks in a ring fragment, however, depend on how the input
  was written: its copy keeps the bond's mark (moving a reference atom
  outside the ring to the ring neighbour), but the legacy stereo perception
  that `MolToSmiles` then runs on the copy throws the marks away and reads
  them again from the `/` and `\` the input put on the copied bonds. A mark
  survives only if the input put directions on the ring bonds at both ends
  (`C1=C\CCCCCCC/1` keeps it, `C/C1=C/CCCCCCC1` loses it), and a double bond
  without a mark gains one if the input's directions for its neighbours
  happen to surround it. zchem keeps no input directions and writes every
  mark of the molecule, as RDKit does for a SMILES that marks the ring
  bonds; on the CCD's OpenEye SMILES that agrees for all 401 molecules with
  such a ring but 6. Remaining differences, by class (MHFP: 7 of 47,892
  molecules, SECFP 5):
  - Input directions (6 molecules: corrinoid and porphyrinoid
    macrocycles). A C=N or C=C bond that lies in a five-membered ring of the
    molecule has no mark, but in the fragment of the 16-membered macrocycle
    it is in a large ring, and the input's `/` and `\` for the marked
    methine bridges on both sides make RDKit's perception give it one. Its
    configuration is whatever the input's arbitrary choice of directions
    implies, so no reading of the molecule can reproduce it.
  - Atoms whose stereo marks RDKit and zchem treat differently, through the
    hydrogen convention: RDKit's clean-up makes the bracket hydrogen of a
    removed mark implicit (`C[C@H](C)C` reads as `CC(C)C`). zchem does not
    keep that distinction, so MHFP treats every unmarked uncharged,
    non-aromatic atom with exactly one bracket hydrogen and no radical that
    way, which also catches a `[CH]` written without a mark (RDKit keeps
    that one in brackets). Elements outside the organic subset keep their
    bracket hydrogens (`[SiH]`). Where the two toolkits kept different
    marks the shingles would differ; on this set they keep the same ones.
  - Rings: the ring shingles come from the relevant cycles, RDKit's from the
    symmetrized SSSR. One molecule, a cyclodextrin whose macrocycle has
    many alternative rings of the same size.
  Isomeric and Kekule shingles and `min_radius` 0 are not supported.
- **Similarity**: Tversky, cosine, Kulczynski, McConnaughey, Sokal, Russel
  and Braun-Blanquet on bit vectors and Tversky on counts agree with
  `DataStructs` within 1e-9 on every pair of the comparison (each molecule
  against the first, Morgan radius 2, 2048 bits and unfolded counts). RDKit
  defines no other measure on count vectors. The count Tversky returns 0
  for a (nearly) zero denominator where the bit version returns 1, as in
  RDKit.

### Writers, query adjustment and abbreviations

`scripts/compare_writers.py` checks these against RDKit 2026.09.2 on the
organic molecules of the CCD (46,353; H, B, C, N, O, F, Si, P, S, Cl, Br,
I, at most 60 heavy atoms, no explicit hydrogen atoms or radicals).

- **SMILES variants** (`smiles_writer.Options`). Every variant (Kekule,
  all bonds explicit, all hydrogens explicit, input order, Kekule in input
  order, rooted at a random atom, five random traversals) of 10,000
  molecules reads back in RDKit as the molecule of zchem's canonical SMILES,
  by RDKit canonical SMILES and by InChI; every random string canonicalizes
  back to zchem's canonical SMILES; no Kekule string has an aromatic atom.
  Deliberate differences:
  - Kekule output places the double bonds on a copy of the molecule with
    its atoms in canonical order, so `kekule` with `canonical` is canonical
    too. RDKit kekulizes the molecule as it is numbered; its Kekule strings
    can differ from zchem's (same molecule, other double bonds).
  - Random SMILES (`shuffle_seed`, RDKit's `doRandom`) come from zchem's
    own random numbers: the strings for a seed differ from RDKit's.
  - Fragment SMILES (`atoms`, `bonds`, RDKit's `MolFragmentToSmiles`): atoms
    keep the hydrogen counts and bracket decisions of the whole molecule, as
    in RDKit (`CC=O` for the acetyl part of an amide). A stereocentre with a
    neighbour outside the fragment loses its mark; RDKit writes one for the
    neighbours it has. The 10,000 random connected fragments agree with
    RDKit's as graphs (both written without stereo).
  - `rooted_at_atom` puts the root's fragment first and sorts the others;
    output atom order (`writeWithOrder`) leaves out hydrogens written out to
    carry a `/` or `\`.
- **SMARTS writer** (`smarts_writer`). Each of the 2,364 patterns of the
  collections `compare_substruct.py` uses (RDKit's data files and filter
  catalogs) is read by zchem and written back; RDKit matches the same atom
  sets with the written pattern as with the original in 2,000 molecules
  (931 patterns match somewhere). Differences in form, not in meaning:
  - Primitives are always joined with `&` (`[#7&+]`; RDKit writes
    `[#7+]`), and a subexpression no precedence level can hold (an `or`
    inside an `and` inside an `or`) is written as a one-atom recursive
    environment (`[$([C,N;H1,-]),O]`). Ranges SMARTS cannot state are
    rewritten (a hydrogen count of at least two as `!H0&!H1`, a charge from
    -1 to 1 as `-,+{0-1}`).
  - Unpaired electrons have no SMARTS primitive and are left out, as in
    RDKit's `MolToSmarts`.
  - A molecule written as SMARTS (`writeMol`) gets `/` and `\` on one
    single bond at each end of a cis/trans double bond, as RDKit's
    `MolToSmarts` writes them; read back, such a bond is single or
    aromatic, so the pattern can match one more way than the molecule did
    (1 of 300 small molecules in 2,000 targets, `direction`). A bond with
    another expression (`~`, `@`) gets no mark.
  - A dative primitive that is not the first of its bond expression cannot
    be turned round by `<-`; such a bond written from its acceptor reads
    back reversed. Zero-order bonds have no SMARTS and are written `~`.
- **Query adjustment** (`query_adjust.adjust`): 18 parameter sets (the
  defaults; degree, ring count, heavy degree and ring/chain with several
  flag sets; generic atoms and bonds; conjugated five-rings; single bonds
  next to aromatic atoms; and combinations) on 300 molecules of up to 10
  heavy atoms against 2,000 molecules: the same match sets as RDKit's
  `AdjustQueryProperties` for every query (2,916 query-parameter pairs with
  matches). Deliberate differences:
  - Ring counts (`adjustRingCount`) are those of zchem's relevant cycles,
    RDKit's of its symmetrized SSSR; they differ for cages and macrocycles
    with many equivalent rings (as for `R` in SMARTS, see `substructure`).
  - `aromatizeIfPossible` has nothing to do: zchem's molecules are
    perceived when read. `useStereoCareForBonds` drops every cis/trans
    mark, since zchem keeps no stereo-care flags; `setMDLFiveRingAromaticity`
    (for `A` atoms of a CTAB query) is not implemented.
  - On a query read from SMARTS (`adjustQuery`, used for abbreviations), an
    atom is a dummy when its expression names no element, as RDKit's
    atomic number of a query atom is 0 then; the bond adjustments that need
    bond orders (conjugated five-rings, single bonds next to aromatic atoms)
    are not applied there.
- **Abbreviations** (`abbreviations`): condensed CXSMILES (as RDKit
  canonical CXSMILES) and the label lists agree with
  `CondenseMolAbbreviations` and `LabelMolAbbreviations` for 10,000
  molecules (5,840 with a condensed group) with the default abbreviations
  and with the default linkers (183 condensed), except four molecules each
  whose input has a lone-pair stereocentre with a ring-closure digit (the
  reading difference of `compare_rdkit.py`), and 24 molecules for which
  RDKit's own linker condensation fails an internal check (`bondMapping
  mismatch`) where zchem condenses. Deliberate differences:
  - RDKit takes a pattern's matches in the order its search finds them;
    zchem takes them sorted by the matched atoms, query atom by query atom,
    which gives RDKit's choice wherever matches overlap in the test set.
  - A stereocentre or cis/trans bond left with two dummy neighbours that
    are equal but for their labels loses its mark (`stereo.cleanup`; labels
    do not take part in ranking). RDKit keeps the tag and its writer drops
    it.
  - The dummy keeps the bracket hydrogens of the atom it replaces
    (`[NH2+]` becomes `[*H2]`, as in RDKit) and loses its chiral tag. RDKit
    keeps the tag, and its writer then leaves out the hydrogens of a
    dummy that was a stereocentre (`[C@H]` becomes `*`); the comparison
    clears that tag first.
  - Atom labels do not take part in canonical ranking: the CXSMILES of a
    molecule with two differently labelled dummies that are otherwise
    equivalent can depend on the atom order.
  - `CondenseAbbreviationSubstanceGroups` is not implemented (zchem has no
    substance groups); `label` returns the groups instead of adding `SUP`
    groups to the molecule.
- **Tautomer queries** (`tautomer_query.TautomerQuery`): 300 molecules of
  up to 10 heavy atoms with N, O or S, matched with `zchem match
  --tautomer --count` against 2,000 molecules, give the same match counts
  as RDKit's `TautomerQuery`. The tautomers are zchem's (`tautomer.zig`),
  so its documented differences in enumeration carry over.

### 3D descriptor vectors, accessible surface area and DCLV

`scripts/compare_desc3d_vectors.py` embeds one ETKDGv3 conformer (hydrogens
as atoms) of 1,500 organic molecules of the CCD (H, B, C, N, O, F, Si, P,
S, Cl, Br, I; one fragment; at most 50 heavy atoms; seeds 1 and 2) and
compares every element of `desc3d-vec` (AUTOCORR3D 80, RDF 210, MORSE 224,
WHIM 114, GETAWAY 273, AUTOCORR2D 192 on the SMILES with and without
hydrogen atoms, the Coulomb matrix), `sasa` (total and per atom, probe 1.4
and 0.8) and `dclv` (area, volume, vdW volume, compactness, packing
density, polar area and volume) with RDKit 2026.09.2 on the same Mol
block, at 1e-5 relative or 1e-6 absolute. No element differs: the vectors
are equal to the last of their three decimals, the areas and volumes to
the eight decimals `zchem` prints. Twenty-five small, highly symmetric
molecules (methane, cubane, adamantane, SF6, benzene, ...) give one
difference, described below. Deliberate differences and limits:

- **Sums on a rounding boundary.** RDKit rounds every value to three
  decimals; a value that is exactly a boundary in exact arithmetic
  (0.9375, 1.6875: ratios of small integers) is rounded either way
  by the last bit of floating-point noise. AUTOCORR2D accumulates
  `x += a * b`, which RDKit's compiler on arm64 contracts into a fused
  multiply-add; zchem uses `@mulAdd` there and agrees on the 1,500 + 1,500
  molecules (without it 12 molecules differ by 0.001 in one or two
  elements). A build of RDKit without contraction (x86-64 wheels) can
  fall on the other side of those ties. In GETAWAY the same happens for
  hydrogen peroxide (every leverage is 0.75, so HATS1u is exactly
  3 * 0.5625 = 1.6875; RDKit 1.687, zchem 1.688). The other families have
  no such cases in the test sets.
- **WHIM and GETAWAY decompositions.** RDKit takes singular values and
  vectors from Eigen's JacobiSVD, zchem eigenvalues from a Jacobi
  rotation solver (`small_eigen`) and, for the largest eigenvalue of the
  GETAWAY R matrix, the Householder/QL solver of `mordred/eigen.zig`. WHIM
  values depend on the axes only through squares and sums of opposite
  scores, so the signs of the vectors do not matter; a degenerate pair of
  moments (symmetric tops) could, and RDKit's own result then depends on
  Eigen. The test molecules, symmetric tops included, show no such case.
  GETAWAY's leverage matrix uses a pseudo-inverse that drops singular
  values below 1e-3, which does not depend on the basis.
- **GETAWAY clustering.** ITH and ISH come from RDKit's `clusterArray2` and
  `IsClose2`, which compare the digits of the leverages as a C++ stream
  writes them (six significant digits, text after the decimal point, `atoi`).
  zchem ports them literally, including that a run of equal leverages
  is counted more than once; `formatG` reproduces `%g`. Exact decimal ties in
  `sprintf("%.2g")` (0.125) are rounded half away from zero by Zig and half
  to even by glibc and Apple's libc; leverages are never that round.
- **Custom properties.** The `customAtomPropName` variants of every vector
  (and `CustomProp_VSA`) are not ported.
- **Solvent accessible surface area.** RDKit's `CalcSASA` hands the
  work to the FreeSASA library and defaults to Lee-Richards with 20
  slices; zchem has the Shrake-Rupley algorithm (golden-spiral test points,
  100 by default, probe 1.4) and no Lee-Richards. FreeSASA's source is
  not part of the RDKit tree, so the test-point lattice and the
  neighbour test are zchem's reading of the method; they agree with
  `SASAOpts` set to Shrake-Rupley to the last printed digit on every atom.
  Radii are `ptable.GetRvdw` (the radii a script passes for a small
  molecule: `classifyAtoms` only classifies protein atoms and gives
  radius 0 to everything else); atoms of radius 0 are left out. RDKit has no
  polar/apolar class for such molecules; zchem's `polar` is N, O and the
  hydrogens bonded to them.
- **DCLV.** The method is RDKit's (320 dots in single precision, the area
  and volume formulas, the 1.4 probe). RDKit finds neighbours in a 16-cell
  grid; zchem tests all pairs, which gives the same sets, so
  the numbers agree to rounding. The protein options (`isProtein`,
  `includeLigand`: residue names to leave out), the surface points and
  the partial sums over atom sets are not ported (`zchem dclv` reports the
  polar area and volume with sulfur, phosphorus and hydrogens).

### MQN, Morgan generator options and additional output

`scripts/compare_fingerprints_extra.py` compares these with RDKit 2026.09.2
on the organic molecules of the CCD (no metals, at most 60 heavy atoms), read
from the same SMILES in the same atom order.

- **MQN** (`fingerprint.mqn`, `rdMolDescriptors.MQNs_`, 42 counts):
  identical except for molecules where a macrocycle has a different set of
  rings: index 39 (rings of ten or more atoms) counts zchem's relevant
  cycles where RDKit counts its symmetrized SSSR (one molecule in the first
  10,000, a macrocycle with several equivalent large rings: RDKit counts 8
  where zchem finds 4). Everything else,
  including the polarity counts RDKit defines differently from the paper,
  is RDKit's.
- **Morgan generator options** (`fingerprint.morgan_generator`,
  `GetMorganGenerator`): `useBondTypes=False`, `includeRingMembership=False`
  (the atom-invariant generator), `onlyNonzeroInvariants` (with the feature
  invariants), `includeRedundantEnvironments`, `fromAtoms`, custom atom and
  bond invariants, `includeChirality` together with these, and count
  simulation. This is a line-by-line port of `MorganGenerator.cpp` with a
  bit set per atom over the bonds, so memory grows with atoms times bonds;
  the fast search of `fingerprint.morganBits` stays the default and is used
  by every command that does not ask for one of these options.
  `ignoreAtoms` does nothing in RDKit's Morgan generator and is not
  offered. Not offered either: `confId`, custom `AtomInvariantsGenerator`
  objects other than the two RDKit ships.
- **Atom pairs and torsions**: `fromAtoms`, `ignoreAtoms` and custom atom
  invariants were missing and are added, and so is `use2D=False`
  (`atom_pair.Options.coords`, `zchem fp --type atompair3d` on an SD file:
  the distance between the atoms rounded down to whole angstroms; the
  unfolded counts agree with RDKit's for 1,000 conformers RDKit embedded,
  half with hydrogens). Not offered: `atomInvariantsGenerator` objects
  other than the default.
- **RDKit-path fingerprint** (`fingerprint.rdkit`, `GetRDKitFPGenerator`):
  `fromAtoms`, `ignoreAtoms`, count simulation (`Options.count_bounds`) and
  the additional output (`rdkit.additionalOutput`; `zchem fp --type rdkit
  --from-atoms-field --ignore-atoms-field --count-simulation --additional
  TABLE`). `fromAtoms` is RDKit's rooted enumeration: the subgraphs with a
  bond at the atom, once per listed atom, so a subgraph through two of them
  is found twice (this changes counts, count simulation and `atomCounts`;
  it is why `bitPaths` lists such a path twice). `ignoreAtoms` removes
  every bond at the atoms. Each subgraph is reported once per bit it sets
  (the hash and the draws of its Mersenne twister), as RDKit does, so
  `atomCounts` count a subgraph `bitsPerFeature` times. `bitInfoMap` is
  empty, as in RDKit. The tables are compared as sets per bit and per atom,
  with `bitPaths` as sets of bonds (RDKit lists them in the order it
  walked them; zchem sorts them). The bonds are numbered as zchem numbers
  them: a ring-closure bond comes where the ring closes in zchem and after
  the bonds of the branches that follow in RDKit, so the script compares
  `bitPaths` by the atom pair of each bond. Not offered: `minPath`,
  `maxPath`, `numBitsPerFeature`, `branchedPaths=False` and custom atom
  invariants on the command line (`Options` has the first three).
- **Additional output** (`fingerprint.output`, `AdditionalOutput`):
  `bitInfoMap` (Morgan: atom and radius; atom pairs: the two atoms),
  `atomToBits`, `atomCounts`, `bitPaths` and `atomsPerBit` (torsions),
  under count simulation too (RDKit's `duplicateAdditionalOutputBit`). The
  tables are compared as sets per bit and per atom, and the torsion paths
  without their direction (RDKit walks a path from either end).

## CDXML, Marvin and sequence formats

`scripts/compare_more_formats.py` (`--only cdxml,mrv,seq`) compares
`src/cdxml.zig`, `src/mrv.zig` and `src/sequence.zig` with RDKit 2026.09.2.

- **Sequences** (`MolFromSequence` flavors 0 to 9, `MolFromFASTA`,
  `MolFromHELM`, and the three writers): 1,840 random records (peptides of 1
  to 30 residues with L or D residues, FASTA records, HELM with D residues,
  caps, several chains, cyclic bonds and disulfide bridges, RNA and DNA in
  all flavors and as HELM) give the InChI of RDKit's molecule and the input
  string back from the writer, 0 differences. Where RDKit's writers
  give up (D-isoleucine, D-threonine, Abu, Glp and Sar have no HELM monomer
  name there) zchem does the same (`error.NotWritable`). Quirks kept:
  `MolToSequence` never writes the `.` between chains (the chain it compares
  with is never set), blanks end a chain without an `OXT`, and the residue
  `NAL` of HELM builds nothing. The per-atom residue information that RDKit
  keeps in `AtomPDBResidueInfo` is a side table (`sequence.AtomInfo`, one row
  per atom of `Sequence.mol`), not part of `Mol`, so only a molecule read by
  these readers can be written as a sequence.
- **Marvin** (`MolToMrvBlock` for 3,000 ordinary molecules in 2D with
  wedges and 500 in 3D; zchem reads, writes and RDKit reads that back; and
  RDKit's own test files): 0 differences in the reading of 3,500 files, and
  in the 3,500 written back. The exceptions are known stereo-perception
  differences (see the cage and spiro entries above): two adamantanes read
  from 3D coordinates (zchem marks the bridgeheads, RDKit does not), and
  `NewChiralTestNoChiral.mrv` with its copies (RDKit keeps the marks of a
  spiro ring pair). Of RDKit's 286 readable molecule test files (the 30
  files with a reaction are compared below) 4 differ for that reason.
  - *S-groups.* The nested `molecule` elements with a `role` are read as
    RDKit's `prepSgroupsForRDKit` leaves them (`mrv_sgroup.zig`, a port of
    the reading side of `MarvinDefs.cpp`): a contracted `SuperatomSgroup`
    replaces the atom that carries its `sgroupRef` with its own atoms
    (appended after the others, shifted to the dummy atom's position, the
    bonds of the dummy atom redirected to the attachment atoms), a
    `MultipleSgroup` is replicated after its last atom with the two bonds to
    the outside redirected, a `MulticenterSgroup` loses its dummy atom, and
    groups that sit under a group they do not belong to are promoted, as in
    RDKit, which finds a group by its `id` (the first with that `id`, also
    among copies that share one). The 64 files with such molecules that RDKit
    reads (superatoms contracted and expanded, multiple, multicenter, SRU,
    data, generic, monomer, copolymer and modification groups, alone and
    nested in each other) give RDKit's molecule, 0 differences beyond the 4
    above. The 35 files RDKit cannot read (missing ids and titles, a bad
    role or `connect`, attachment points that do not fit, ...) are refused
    by zchem as well (`files_z_accepts` 0). Two malformed nestings are
    errors in zchem where RDKit's code indexes past the end of its atoms or
    keeps a bond to an atom that is gone: a `MultipleSgroup` in a molecule
    a superatom without atoms has emptied, and a bond whose atom the
    expansion removed or never made. A hydrogen atom at a bond that
    crosses the boundary of an S-group (the `H` of `H-[His]-...`, the end
    of a multiple group) stays an atom, as in RDKit, whose `removeHs` keeps
    the caps of a substance group; the molecule is the same either way.
    A `Mol` has nowhere to carry
    S-groups: `mrv.parse` gives the molecule, `mrv.parseRaw` the repeat
    units as `molfile.Features.sru` (atoms, crossing bonds
    from `bondList`, `connect`, `title` as the count): `zchem enumerate
    FILE.mrv` enumerates them (RDKit's reader keeps `CONNECT` as `ht` and its
    enumerator wants `HT`, so RDKit cannot enumerate a Marvin repeat unit,
    and there is nothing to compare), and `mrv.parseWithSgroups` the
    molecule with every group RDKit keeps as a substance group (kind,
    title, `connect`, atoms, crossing bonds, the parent atoms of a multiple
    group, the fields of a data group), as indices of the molecule.
  - *Writing S-groups.* `mrv.WriteOptions.sgroups` writes those groups
    (`zchem convert --in mrv --out mrv` passes them on), as RDKit's
    `MolToMrvBlock` writes substance groups (`mrv_sgroup_write.zig`, a port
    of `processSgroupsFromRDKit`): an expanded superatom is contracted to
    an `R` atom at the centre of its attachment points and a molecule of
    its own with an `AttachmentPointArray`, a multiple group to the atoms
    of one copy with the bonds between copies joined again, a group inside
    a superatom or a multiple group becomes its child, and molecules,
    groups, atoms and bonds are numbered in the order they are written. Of
    the 64 files with S-groups, RDKit reads from zchem's output the
    molecule and the substance groups it read from the original in all 64
    (`sgroup_write_same`), and 46 of them have the very elements and
    attributes of RDKit's own block (`sgroup_write_identical`; the others
    differ in the molecule: `mrvValence` on a metal, the Kekule structure
    written, `R` with `rgroupRef="0"` against `*`). Three deliberate
    differences, each where RDKit cannot read the block it wrote
    (`sgroup_write_rd_own_unreadable`, 6 files): an SRU, copolymer or data
    group that holds a superatom lists the superatom's `R` atom, where
    RDKit goes on listing the atoms that moved into the superatom's
    molecule ("AtomRef specification ... was not found in any parent": its
    test for this asks about the `R` atom it has just made); a generic
    group is written with `charge="onAtoms"`, which RDKit sets and does not
    write ("Expected onAtoms or onBracket"); a monomer group is written
    with its atoms, where RDKit writes `atomRefs=""`. A multiple group
    whose copies cannot be told apart again (other than 0, 2 or 4 bonds
    between a copy and the rest) is left out, as in RDKit. Not written:
    S-groups of a molecule that did not come from a Marvin file (the
    repeat units of a Molfile are `molfile.Features`, which the Marvin
    writer does not take).
  - *Query bonds.* `queryType` SD, SA, DA and Any in a molecule are bonds of
    unspecified type (`~`), as RDKit's SMILES shows them. `mrv.parseQuery`
    reads the molecule as the query of `molfile_query` (`zchem smarts
    --from-mol FILE.mrv`, `zchem match --query-mol FILE.mrv`), and the SMARTS
    of the 6 files with query bonds are RDKit's `MolToSmarts` of its
    molecule (without chirality, which `molfile_query` does not write) in 4;
    the other two (`marvin12.mrv` and RDKit's copy of it) have an aromatic
    bond to a substituent outside any ring, which RDKit's sanitization
    leaves aromatic and zchem's makes a single bond (`zchem convert` refuses
    the file with `AromaticOutsideRing`). The MDL conventions of `bondStereo`
    override the order, as in RDKit: 3 is a double bond and 4 a single one.
  - Deliberate differences: the attribute-list form of `bondArray`
  (`atomRef1`, `atomRef2`, `order`) is read, which RDKit does not do; `x3`,
  `y3` and `z3` are read in the list form of `atomArray` as well (RDKit
  reads 3D coordinates only from `<atom>` elements); a molecule with 2D and
  3D coordinates keeps one set (2D with wedges, else 3D); hydrogen bonds
  are zero-order bonds. A file of several molecules is one `cml` element
  with an `MDocument` for each (`convert --out mrv`; RDKit writes one
  molecule per file, and Marvin's own multi-record files cannot be
  checked here, so the layout follows the XML schema's `MDocument`
  list rather than a reference); `convert --in mrv` gives one molecule for
  each `MDocument`, where RDKit reads the first only.
- **Marvin reactions** (`mrv.parseReaction`, `mrv_reaction.writeReaction`,
  `rxn convert --from|--to mrv`; `compare_reaction_extras.py --parts mrv`):
  RDKit's 30 test files with a `<reaction>` (inputs and RDKit's own
  expected outputs): all 30 are read and give RDKit's reaction (compared as
  SMARTS, as SMILES and through zchem's own writer, 0 differences); the 7
  with a contracted superatom S-group (`role="SuperatomSgroup"`: `PdPPh3`,
  `NaOH`, ...) have it expanded into atoms as RDKit does (see the S-groups
  of Marvin molecules above; they failed with a message about the `R` atom
  before). RDKit's documents written from 166 reaction
  SMARTS, 125 reaction SMILES and 20 RXN files are read with 0 differences.
  zchem's documents for the same reactions are byte for byte RDKit's in
  165 of 166 (SMARTS), 122 of 125 (SMILES) and 19 of 20 (RXN) cases, and
  RDKit reads the others as the same reaction; the 294 SMARTS reactions
  RDKit cannot write (a bond written `-`, `=`, `@`, `-,#` or any other
  query than SD, SA, DA and Any) are refused by zchem as well. What
  differs: the order of ring-closure bonds when ring-closure digits are
  reused or a ring closes across a `.` (RDKit lists them by digit; zchem
  rebuilds the digits from the atom order); the wedge zchem chooses for a
  centre of a template read from an RXN file (one case; RDKit keeps the
  wedge of the file); and the S-groups (data S-groups and superatoms are
  not written: RDKit writes an expanded superatom contracted again and
  keeps data S-groups). Details that follow RDKit: reactant and product
  atoms are query atoms in RDKit (atomic number) and plain atoms with the
  same matching rules in zchem, as for an RXN file; agents stay plain, so
  non-organic agent atoms get `mrvValence` or `hydrogenCount` and query
  atoms never do; aromatic bonds are written `A` (no kekulization); `*`
  and R atoms are `*` and `R` with `rgroupRef`, the generic atoms `Q`,
  `X`, `M`, `AH`, `QH`, `XH`, `MH` of Molfiles are refused; no
  coordinates, no wedges and an arrow with no type and zero coordinates for
  a template without coordinates; plus signs and arrow placed by RDKit's
  rules, bugs included (rows are not sorted, an agent that overlaps a row
  is not added to it); numbers as `%g` with six digits, rounded from the
  exact binary value as C does (Zig's own formatting rounds the shortest
  text, which differs in the last digit now and then). The arrow, plus
  signs and text boxes are not read, as in RDKit. Hydrogen bonds are
  zero-order bonds, so a reaction with one cannot be written back (RDKit
  writes `cxn:hydrogen`); 3D templates get no wedges.
- **CDXML**: the Python wheel used as the oracle is built with the ChemDraw
  library (`Chem.HasChemDrawCDXSupport()`), so `MolsFromCDXMLFile` is not the
  open `CDXMLParser.cpp` that zchem started from but the reader in
  `External/ChemDraw` (RDKit's code on top of the ChemDraw library), which
  zchem follows where the two differ. Of the 75 files in RDKit's
  `test_data/CDXML`, 69 agree completely (every molecule, by InChI; 6 of
  them have query bonds and 2 query atoms, which agreed in none before),
  one has a different number of molecules (below), and 5 differ in 37 of
  394 molecules (`rd_drops_cip`), all in stereo, all for the reason given
  next. Before zchem read the CIP labels and the `NeedsClean` hydrogen
  counts, 9 files differed in 51 molecules. The 57 molecules with query
  atoms or bonds are also compared as queries, 0 differences (below).
  - *CIP labels.* ChemDraw often marks a centre only with its CIP label
    (`AS="R"` with `Geometry="Tetrahedral"`) and draws no wedge
    (`chemdraw_template1`, `2`, `4`, `7`, `9`). Like the ChemDraw reader
    (`checkChemDrawTetrahedralGeometries`), zchem gives every such centre
    without a configuration from the drawing a first guess and inverts it
    when the CIP labeler gives the other letter, centre after centre with
    the labels recomputed each time. RDKit starts from a tag read from the
    clockwise order of the atom's `BondOrdering` in the plane
    (`getChirality`); once one atom got such a tag, a later atom whose tag
    cannot be read that way, because a bond made when a nickname was joined
    has no CDX id, gets none at all, so its label is lost and labels that
    depend on it may come out otherwise. Which labels survive depends on
    the order of the atoms in the file, so zchem uses every label: in the
    37 molecules zchem's molecule carries as many CIP labels as the
    drawing, RDKit's fewer (the script checks this). A port of RDKit's
    rule gave 0 differences on these files.
  - *Hydrogens.* The ChemDraw reader takes `NumHydrogens` as it is, except
    on an element atom ChemDraw marks `NeedsClean` with a count of zero and
    no radical: that one gets its hydrogens from its valence (a `B` drawn
    that way is BH3, a `D` stays `[2H]`). zchem does the same; it reads
    `Radical` too.
  - Other differences from the ChemDraw reader: a bond order that is not a
    number is a single bond there, as in zchem (the open parser drops the
    fragment); `bad-cdxml.cdxml` has three `R`, `A` and `Q` fragments, of
    which RDKit reads two and zchem one (in the `A` fragment a ring nitrogen
    has an explicit hydrogen atom next to its two ring bonds, one of them
    double, which zchem cannot sanitize; RDKit's molecule is the pyridine). A nickname's fragment is joined as
    `replaceFragments` and `molzip` do; the coordinates of the joined
    fragment are the ones in the file, as in RDKit.
  - *Queries.* Query atoms (`A`, `Q`, `X`, `M`, `MH` labels, element lists
    with or without `NOT`) have no implicit hydrogens, as RDKit's query
    atoms (this was the difference in `element-list` and `qatom_notlist`);
    in a molecule they are dummy atoms, an element list its first element.
    Query bonds (`any`, `1 2`, `1 1.5`, `2 1.5`) are bonds of unspecified
    type, `~` in SMILES as in RDKit's; ring and chain topology adds a query
    to an ordinary bond and changes nothing in a molecule. `cdxml.parseQueries`
    reads the molecules as queries (`molfile_query`, with `reaction_mdl`'s
    atom and bond features: the generic atoms, atom lists, `-,=`, `-,:`,
    `=,:`, `~` and `@` / `!@`), after the same sanitization and removal of
    hydrogens, and drops a fragment that does not sanitize as the molecule
    reader does: `zchem smarts --from-mol FILE.cdxml` is RDKit's `MolToSmarts`
    of each molecule (the script normalizes what the two SMARTS writers
    write differently without meaning: `[Y]` and `[#39]`, the default bond
    of `SA` bonds, and chirality, which queries do not carry).
    `parseQueries` also reads ChemDraw's atom restrictions, which RDKit
    reads when asked (`CDXMLParserParams.parseQueries`), as RDKit's
    `applyAtomQueryRestrictions` does: `ImplicitHydrogens` (`h0`),
    `RingBondCount` (`x0`, `x2`, `x3`, `x{4-}`, and the ring bonds as
    drawn), `SubstituentsExactly` (`D2`), `SubstituentsUpTo` (`D{0-2}`),
    `FreeSites` (from the degree as drawn to that many more) and
    `UnsaturatedBonds` (`$(*=,:,#*)` or its negation). The seven files of
    `test_data/CDXML/queries` with such a property and one with a spiro
    carbon give RDKit's SMARTS (`queries_restricted` 8; a range of one
    value is `D1` here and `D{1-1}` in RDKit). Two things RDKit does with
    `parseQueries` are left out. It makes queries of the atoms next to
    explicit hydrogen atoms (`mergeQueryHs`: `[#6&!H0]`); zchem removes
    those hydrogens as in a molecule, so the script compares a file
    without restrictions with RDKit's default reading. And an element atom
    with a restriction has no implicit hydrogens in RDKit; in zchem it
    keeps them, because sanitization would otherwise make it a radical
    that the query then asks for. Reaction stereo and reaction change
    flags, variable attachment (`qvarattach.cdxml`: RDKit's bond to a
    dummy atom with a list of end points) and link nodes are not read.
    Reaction templates keep their query features, and so reactions with
    query atoms or bonds have them.
  - *Reactions* (`cdxml.parseReactions`, `zchem rxn convert --from cdxml`;
    RDKit's `ReactionsFromCDXMLFile`): one reaction per step of a scheme,
    reactants, products and agents from the step's lists (a group of
    fragments is one template), atom maps from the pairs of
    `ReactionStepAtomMap`; templates are read as RDKit reads them for
    reactions (no sanitization, hydrogen atoms kept, stereo from the
    wedges, the CIP labels and `NeedsClean` not applied) and have no
    implicit properties. The 15 files with schemes have 104 steps with
    molecules; zchem's reaction of every one has the templates of the step
    as drawn, read from RDKit's molecules (`rxn_differ` 0). Only 8 of
    RDKit's own reactions are the steps as drawn, and zchem's are identical
    to those, atom maps included; the other 96 (`rxn_rd_quirk`) are
    deliberate differences, reproduced exactly by a model of RDKit's code in
    the script (`rxn_rd_model` 0): RDKit gives each molecule the role (and
    atom maps) of the last step that names it, so a molecule in several
    steps is only in the last, with a reactant role winning over the
    others; it never clears its templates between reactions, so each
    reaction also holds the templates of the ones before it, joined to
    those with the same index; and the ChemDraw reader drops the objects
    above the arrow (a copy of the step loses them), so only those below
    are agents (the open parser takes both, as zchem does).

## Query Mol blocks

`molfile_query.parseQuery` reads a Mol block with MDL query features as
RDKit's `MolFromMolBlock` builds the query molecule; the template reader of
`reaction_mdl.zig` does the reading, so RXN templates and query Mol blocks
share it. Compared by `scripts/compare_query_features.py` (RDKit's test
files with query features, generated queries, and zchem's own V2000, V3000
and SMARTS output read back by RDKit). Differences:

- **Generic groups** (`ARY`, `ALK`, ... as atom symbols or SUP labels) are
  read as RDKit reads them without `setGenericQueriesFromProperties`: a
  dummy atom that only matches dummy atoms, the label kept
  (`QueryMol.labels`). `generic_groups.prepareQuery` and `zchem match
  --generic` then match them as RDKit does with the labels set and
  `useGenericMatchers`; see "Generic groups" below.
- **Explicit hydrogens** are removed as RDKit's `removeHs` removes them
  from the query molecule (`ParseOptions.remove_hs`), with its default
  rules: hydrogens that are query atoms, have no bond or several, carry an
  isotope or a charge of -1, sit on a dummy or query atom or on another
  hydrogen, or fix the geometry of a double bond (a neighbour with no other
  substituent, a double bond outside rings of fewer than eight atoms whose
  other end has another neighbour, not drawn crossed, and coordinates in the
  block: RDKit's `detectBondStereochemistry` gives the bond a direction
  then) stay and match only hydrogen atoms. zchem keeps a hydrogen on a
  double (or higher) bond, which RDKit would remove.
- **Query bonds in rings**: a bond of type 5 to 8 is a bond of unspecified
  type in RDKit, which closes rings and can be part of an aromatic ring.
  zchem reads it as a zero-order bond marked as a query bond
  (`mol.Bond.query`), with RDKit's rules: it adds nothing to the valence;
  a bond-order query (types 5 to 7, `hasComplexBondTypeQuery`) leaves its
  atoms without implicit hydrogens and counts towards their degree when
  aromaticity counts electrons (`countAtomElec`), an any bond (type 8) does
  neither. Whether a ring through such a bond is aromatic then depends, as
  in RDKit, on which Kekule bond the query bond replaced. A bond that has
  an order and a bond-order query (the either-or bonds of a CDXML file are
  single or double bonds in RDKit) is marked too, keeps its order for the
  valence and counts once towards the degree.
- **Sanitization** of the query is zchem's (`sanitize` without the valence
  check); a query RDKit cannot sanitize RDKit does not read, zchem reads
  with the bond types of the file.
- **Writing** (`molfile_query.write`): element sets with an MDL form become
  generic atoms or (NOT) lists of at most ten elements, the counts become
  `RBC`/`SUB`/`UNS`/hydrogen-count fields, everything else a SMARTSQ data
  S-group (in V2000 with an `M  SDT` line so that RDKit reads it as a
  query, which RDKit's own V2000 writer leaves out). Bond tests that are not
  a type 1 to 9 combined with ring or chain topology (ring counts) cannot be
  written. Chirality is not written. Aromatic bonds are written as single
  and double bonds, as RDKit's writer kekulizes (`QueryMol.kekule`: the
  file's own Kekule structure when it had one, else a kekulization of the
  query molecule); with type 4 bonds next to query atoms or nitrogens
  whose hydrogen is not drawn, RDKit could not kekulize what it read. A
  query that never had a Mol block (SMARTS) still gets type 4 bonds. With
  the coordinates the block was read with, double bonds are drawn crossed
  only where the block drew them so (`QueryMol.crossed`), so that RDKit
  reads the same configuration from the coordinates and keeps the same
  hydrogens; a fresh layout crosses every double bond that could have a
  configuration. Generic-group labels (`WriteOptions.labels`) are written
  as the atom symbols of their dummy atoms, which both toolkits read back
  as the labels.
- **Lenient molecules** (`molfile.ParseOptions.query_features = .lenient`):
  generic atoms and atom lists become dummy atoms without implicit
  hydrogens and query bonds zero-order bonds. RDKit keeps query atoms on
  the molecule (a V2000 list keeps its first element as atomic number);
  its SMILES writer writes them as `*`, as zchem does.
- Not read: CXSMILES link nodes and variable attachments as query
  features (they are read for enumeration, see "Enumerating from
  CXSMILES"), the query features of Marvin and CDXML files.

## Enumerating from CXSMILES

`mol_enumerator.rawFromCxsmiles` reads the `LN:`, `m:` and `Sg:n` fields
of a CXSMILES block into the side table the V3000 reader fills, so that
`zchem enumerate --smiles` enumerates what RDKit's
`Enumerate(MolFromSmiles(cxsmiles))` does. Compared by
`scripts/compare_build.py --items enumerate_cx_files,enumerate_cx_gen`
(RDKit's CXSMILES of its test Mol blocks and of generated ones, plus the
literals of its tests): the same sets everywhere RDKit reads its own text.
Differences and remarks:

- A position-variation bond attached to an atom with a hydrogen count
  written in the SMILES (`[nH]`) keeps that count in zchem, which makes
  the product unsanitizable; RDKit's product comes out without the
  hydrogen (`c1cnc[nH]1.*C |m:5:4.2|`, one case of `enumerator_catch.cpp`).
- RDKit's canonical `MolToCXSmiles` writes the atom numbers of `LN:` and
  the crossing bonds of `Sg:` without renumbering them to the output order,
  so its canonical text often names other atoms than it should and RDKit
  cannot read it back. The comparison writes with `canonical=False`.
  RDKit's writer has no `m:` field; the script adds it.
- The features are checked whichever reader made them: a link node with
  `min < 1` or `max < min` is an error (RDKit: "bad counts in LINKNODE";
  the CXSMILES reader used to give a product without the atom, or overflow
  for `LN:1:3.1`), an `Sg:` field whose head and tail crossing bonds are
  the same bond is an error (RDKit fails a self-bond precondition), and so
  is a product of more than 10,000 atoms (see "Limits on large input").
- Without crossing bonds in an `Sg:` field, the bonds leaving the first
  and the last atom of the list are the head and tail (RDKit's
  `setupUnmarkedPolymerSGroup`). Writing the fields back is not
  implemented.

## Generic groups

`generic_groups.zig` ports RDKit's `GenericGroups.cpp`: every matcher of
`genericMatchers` (34 groups, long and short labels) and the final check
`genericAtomMatcher` that `SubstructMatch` runs with `useGenericMatchers`.
The check runs through `substructure.Options.filter` on each complete
mapping, before uniquifying, as RDKit's final check does. Labels come from
Mol block atom symbols and SUP S-groups (`parseQueryMol`) and from
CXSMILES `$...$` labels, with RDKit's removal of `_p` from labels longer
than four characters. Compared by `scripts/compare_query_features.py
--parts generic`: RDKit's cases of `generic_tests.cpp` all agree (1,295
counts as CXSMARTS, SUP blocks and generic atom symbols), and so do the
chain groups on generated queries. Differences:

- **Ring systems.** The ring groups (`CBC`, `CAL`, `CEL`, `ARY`, `CYC`,
  `CHC`, `HAR`, `CXX` and their `H` forms) test the ring system at the
  attachment atom. RDKit's `FusedRingMatch` starts from the first ring
  through the atom in its ring list and adds, in one pass over the list,
  each ring that shares two atoms with the rings so far. The result then
  depends on the ring order twice: a ring fused only to a ring listed
  after it is missed (in a phenanthrene-like system the third ring may or
  may not be tested), and at a spiro atom only one of the two ring
  systems is tested, whichever comes first. zchem starts from every ring
  through the atom and repeats the pass until nothing is added, so the
  whole fused system (both systems at a spiro atom) is tested whatever the
  order. The comparison counts these pairs as `ring_order`.
- **Ring sets.** zchem's rings are its relevant cycles, RDKit's the
  symmetrized SSSR. The fused system they span is the same, and rings
  that add no new atom are not tested in either, so this only matters
  together with the order effects above. Ring membership of atoms and
  bonds (`Acyclic`, `Alkyl`, `Group*` ...) does not depend on the ring
  set.
- **SMILES queries.** RDKit's `setGenericQueriesFromProperties` turns a
  labelled atom whose query is "atomic number 0" into an any-atom query,
  which covers Mol block generic atoms and SMARTS `[#0]`; a `*` read from
  SMILES has no query there and keeps matching only dummy atoms. zchem
  treats a molecule used as a query (`zchem match --generic --smiles`) like
  the Mol block case, so that `*C=O |$ARY_p;;$|` is useful as SMILES too.
