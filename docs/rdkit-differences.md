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
