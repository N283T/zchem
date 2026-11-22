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

RDKit classifies metal centres from 3D as square planar, trigonal
bipyramidal or octahedral (`@SP`, `@TB`, `@OH`). zchem has no
non-tetrahedral stereo; it gives a four-coordinate metal a tetrahedral tag
only when no two ligands are further apart than about 135 degrees, and no
tag otherwise. In a 2D drawing a wedge at a four-coordinate metal is read as
tetrahedral even when some of its bonds are dative; RDKit ignores it.

### Molfile: double bonds in rings closed through a metal

RDKit leaves dative bonds out of ring perception. The C=N bond of a Schiff
base chelate or the methine bridges of a metalloporphyrin then count as
acyclic or macrocyclic, and RDKit reads a cis/trans label for them from the
coordinates. zchem counts the chelate ring, in which the geometry is fixed,
and reads no stereo there. Consequences:

- RDKit's reading of such a Mol block has cis/trans labels that zchem's
  reading lacks. RDKit's canonical SMILES shows them for chelate imines.
- RDKit marks these bonds "either" when it writes a molecule that came from
  SMILES without `/` and `\`. zchem reads that as no stereo, which it would
  have concluded anyway, and writes the bond without the mark; RDKit then
  reads a definite geometry from zchem's file. This accounts for every
  `write` mismatch of `scripts/compare_molfile.py` on the Chemical Component
  Dictionary. InChI, which disconnects the metal, sees no difference.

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
- A molecule read from SMILES has no coordinates, and zchem cannot generate
  them. Its Molfile has every atom at the origin and carries no stereo; only
  the chiral flag in the counts line says that there was some.
- Cage atoms read from 3D coordinates keep redundant chirality marks. Every
  bridgehead of an adamantane or quinuclidine derivative has four different
  neighbours in a geometry that could not be otherwise; the test "does
  inverting the mark give another molecule" cannot tell this from real
  stereo. The canonical SMILES of such a molecule read from 3D then differs
  from the one read from an unmarked SMILES. RDKit has the same problem and
  keeps a different set of marks.
- A chiral centre is written as a wedge only if some single bond at it can
  carry one in the given drawing; with a neighbour drawn on top of another
  the centre is written without stereo.
- Enhanced stereo (V3000 `STERAC`/`STEREL` collections), atropisomers, the
  atom parity field, S-groups and atom aliases are not read; the first means
  every wedge is read as absolute configuration.
- With 3D coordinates there is no way to write an unspecified centre: the
  geometry always shows one configuration.
