# Differences from RDKit

zchem uses RDKit as its reference and test oracle, but does not copy
behaviour that looks accidental. This file records where the two are known to
disagree and why. Checked against RDKit 2026.09.2.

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
anything: a mark is dropped iff inverting it gives the same molecule.

RDKit uses heuristics here. Known consequences:

- RDKit's randomized SMILES can describe the enantiomer for all-ring-stereo
  molecules such as hexachlorocyclohexane isomers (InChI confirms the change).
- RDKit keeps a redundant mark in some dispiro compounds; zchem and InChI
  agree on the smaller set.
- RDKit drops cis/trans marks on exocyclic double bonds whose ring end has two
  equivalent neighbours, e.g. `C/C=C1/CC/C(=C/C)CC1`. zchem keeps them: the
  two isomers are different molecules.

### Dative bonds to metals are assigned until the valence fits

Both toolkits turn a single bond from an overvalent non-metal to a metal into
a dative bond (`[OH2][Ca+2]` becomes `[OH2]->[Ca+2]`). RDKit converts one bond
per atom each time the molecule is sanitized, so reading its own output again
can convert another. zchem converts as many as needed in one pass, which
makes the result stable. Some metal clusters RDKit rejects as overvalent are
accepted by zchem for this reason. When several metals qualify, the choice
depends on canonical rank, which differs between the toolkits.

### Rings closed by dative bonds are rings

RDKit leaves dative and zero-order bonds out of ring perception, so the
chelate ring of a metal complex is not a ring to it. zchem's ring perception
uses every bond. The descriptors follow zchem's rings:

- the ring count includes chelate rings;
- a single bond inside a chelate ring is not rotatable;
- the acceptor rule "nitrogen next to an acyclic C=O, C=N, ..." treats such a
  double bond as cyclic when a dative bond closes the ring.

On the Chemical Component Dictionary this accounts for every difference in
ring count (250 of 49,268 molecules), and for all but one of the 108
differences in rotatable bonds and all but two of the 17 in hydrogen-bond
acceptors. The remaining three come from the placement of dative bonds and
from aromaticity in metal complexes (see below).

Morgan fingerprints are the exception: their atom invariants use RDKit's
notion of ring membership, without dative bonds, so that fingerprints stay
interchangeable between the toolkits.

### Ring counts

`descriptors.ringCount` is the size of a smallest set of smallest rings, a
number that does not depend on which rings are picked. RDKit's `CalcNumRings`
counts its symmetrized ring set instead, which has extra rings for cages
(cubane: 6 instead of 5). RDKit's `GetSSSR` agrees with zchem.

`descriptors.aromaticRingCount` counts over zchem's relevant cycles, like
RDKit counts over its symmetrized set. The two agree on all test molecules
apart from metal complexes.

### Stereocentre counts

`descriptors.stereocenterCount` counts what zchem's stereo perception keeps or
would keep. It differs from RDKit's `CalcNumAtomStereoCenters` (legacy stereo
perception) in these cases:

- RDKit does not count ring stereo (`C[C@H]1CC[C@H](C)CC1` has two marked
  atoms and zero stereocentres); zchem counts the marks it keeps.
- RDKit counts four-coordinate metal atoms (the iron of a heme) as possible
  tetrahedral centres, as well as three-coordinate `[P+]`(=O) and `[PH2]`,
  `[AsH2]` groups, which have no or two equal substituents. zchem does not.
  This is most of the 116 differences on the Chemical Component Dictionary.
- zchem counts arsenic like phosphorus, and nitrogen atoms made
  four-coordinate by a dative bond to a metal; RDKit keeps marks on such
  atoms but does not count unmarked ones.
- An atom whose two branches differ only in where a formal charge is drawn
  (`C1n2cnc[n+]2CC1` substituted on the middle carbon) is a centre for zchem
  and not for RDKit. Four molecules.

Unmarked ring stereo is not counted by either toolkit.

### Fingerprints of metal complexes

Morgan fingerprints (bits and counts, any radius and size) are identical to
RDKit's for every molecule of the NCI sample and for all but 18 of the 49,268
Chemical Component Dictionary molecules both toolkits read. Those 18 are
metal complexes that the toolkits perceive differently before any
fingerprinting: a different number or placement of dative bonds (see above),
or a ring that only RDKit finds aromatic (see known gaps).

`includeChirality` is not implemented: RDKit hashes CIP labels, which zchem
does not assign.

### Stricter SMILES syntax

zchem rejects an aromatic bond written with `:` outside a ring (`CC:C`),
which RDKit keeps as an aromatic bond between non-aromatic atoms. A bond that
is aromatic only by default, as between the two rings of `c1ccccc1c1ccccc1`,
is read as single by both.

### Halogen oxoacids with implicit hydrogen

RDKit separates charges in halogen oxoacids when the halogen's explicit
valence is 3, 5 or 7. `COI(=O)O` has valence 4, is left alone, and is written
back as `CO[IH](=O)O`, which on the next read has valence 5 and is rewritten
to `CO[IH+]([O-])O`. zchem counts the hydrogen the valence model is about to
add, so both spellings give the charge-separated form at once.

## Known gaps (not intended)

- Non-tetrahedral stereo (`@SP`, `@TB`, `@OH`, `@AL`) is rejected.
- CXSMILES extensions, reaction SMILES and SMARTS are not parsed.
- Ring perception returns the relevant cycles found from Horton's candidate
  set. Where a molecule has many equally small rings to choose from (the
  macrocycle of a cyclodextrin can be traced 2^n ways) only some are
  reported. Canonicalization does not depend on this, but aromaticity
  perception of such macrocycles could in principle depend on atom order.
- Stereo perception of three-coordinate nitrogen follows RDKit's rules
  approximately (bridgehead and three-membered ring nitrogens only).
- Atom-mapped explicit hydrogens are kept as atoms; RDKit folds them.
- An arene pi-bonded to a metal through dative bonds (the benzene of
  `[CH]12=[CH]3[Ru]1456[CH]2=[CH]4[CH]5=[CH]63`) and the macrocycle of some
  metalloporphyrins are aromatic for RDKit and not for zchem.
- Descriptors that need substructure patterns beyond the hand-ported ones
  (Crippen logP and molar refractivity, feature-based Morgan invariants) are
  not available.

- Contradictory bond directions (`C\C(=C/F)/C`, both substituents on the same
  side) are resolved by taking the first mark on each atom, without a
  warning. RDKit resolves them differently.
- Canonical ranking is quadratic for long symmetric chains: a 20,000-atom
  alkane takes about six seconds.
