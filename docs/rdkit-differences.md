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

## Known gaps (not intended)

- Non-tetrahedral stereo (`@SP`, `@TB`, `@OH`, `@AL`) is rejected.
- CXSMILES extensions, reaction SMILES and reaction SMARTS are not parsed.
- SMARTS: component-level grouping (`(C).(C)`) is not supported (RDKit does
  not support it outside reactions either). Non-tetrahedral chirality
  classes in a pattern are accepted and ignored. Explicit `[#1]` atoms in a
  pattern only match hydrogens that are atoms of the target; there is no
  equivalent of RDKit's `mergeQueryHs` yet, which patterns written that way
  (the PAINS filters) rely on.
- Substructure search has no counterpart of RDKit's `useQueryQueryMatches`,
  `aromaticMatchesConjugated`, generic groups or enhanced stereo.
- Ring perception includes dative bonds; RDKit's leaves them out. For metal
  chelates the ring primitives therefore differ: in a magnesium porphyrin
  RDKit sees the sixteen-membered macrocycle (`[r{8-14}]`-style filters
  fire) and no ring through the metal, zchem sees the chelate rings. All
  but one of the 184 disagreements in the 9.2 million pattern-molecule
  pairs of the validation run are of this kind.
- For the macrocycles described in the next item, `R<n>` and `@{n}` count
  only the rings that are reported, so they come out lower than in RDKit.
- Ring perception returns the relevant cycles found from Horton's candidate
  set. Where a molecule has many equally small rings to choose from (the
  macrocycle of a cyclodextrin can be traced 2^n ways) only some are
  reported. Canonicalization does not depend on this, but aromaticity
  perception of such macrocycles could in principle depend on atom order.
- Stereo perception of three-coordinate nitrogen follows RDKit's rules
  approximately (bridgehead and three-membered ring nitrogens only).
- Atom-mapped explicit hydrogens are kept as atoms; RDKit folds them.
