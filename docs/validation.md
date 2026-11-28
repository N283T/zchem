# Validation

How zchem is checked against RDKit and other tools. Moved from the top-level README.

`scripts/compare_rdkit.py` runs zchem and RDKit side by side on a SMILES file
and checks that they accept the same input, that RDKit and InChI read zchem's
output as the same molecule, and that zchem's canonical SMILES does not depend
on atom order.

`scripts/compare_descriptors.py` does the same for descriptors, fingerprints
and similarity values.

```bash
uv run scripts/compare_rdkit.py molecules.smi
uv run scripts/compare_descriptors.py molecules.smi
```

`scripts/compare_ccd_inchi.py` goes one step further and compares both
toolkits against the InChI stored in the Chemical Component Dictionary, which
does not depend on any SMILES reader.

`scripts/compare_inchi.py` checks zchem's own InChI (built with `-Dinchi`):
against RDKit's `MolToInchi` of the same SMILES, against the InChI stored
in the CCD, InChI to molecule and back, and atom-order independence. On the
47,890 organic molecules of the OpenEye CCD set, InChI and InChIKey equal
RDKit's for all but 9, the lone-pair centres RDKit reads the other way.

On the 49,540 OpenEye SMILES of the wwPDB Chemical Component Dictionary
(RDKit 2026.09.2): zchem rejects nothing RDKit accepts, InChI reports no
changed molecule, and no canonical SMILES depends on atom order. Descriptors
agree with RDKit on all of them except for a handful of metal complexes and
the stereocentre count; Crippen logP and molar refractivity agree on every
molecule. Morgan (also feature Morgan) and pattern fingerprints are
identical for all but 9 metal complexes, the hashed-subgraph fingerprint for
all but 10 and MACCS keys for all but 3 of them; atom pairs and torsions for
all. With chirality, the remaining differences come from reading
three-coordinate centres with a ring-closure digit and from the few
molecules whose stereo marks differ. The remaining disagreements are listed in
[docs/rdkit-differences.md](rdkit-differences.md).

The columns of `zchem desc` beyond Crippen (ring kinds, amide, spiro and
bridgehead counts, electrons, the topological indices, QED, Labute ASA and
the 36 VSA bins) agree on 49,247 of the 49,268 molecules both toolkits read;
the other 21 are 12 macrocycles whose ring set differs (relevant cycles
against RDKit's symmetrized SSSR) and 9 metal complexes.

`scripts/compare_scaffold.py` compares Murcko and generic scaffolds as
RDKit-canonical SMILES: 26 of 49,268 differ, 25 of them metal complexes and
one a bicyclic ring carbon whose stereo mark RDKit keeps; the generic
scaffolds differ for 15 (all metal complexes). RDKit 2026.09.2's own
`MurckoDecompose` raises "bad any cast", so the oracle is RDKit 2025.9.1.

`scripts/compare_rgroups.py` compares core replacement, R-group
decomposition, MMPA fragmentation and resonance structures with RDKit
2026.09.2 on organic CCD molecules. `DeleteSubstructs` agrees everywhere
(3,000 molecules, six patterns), `ReplaceSubstructs` up to stereo where
RDKit inverts a neighbouring centre. R-group decomposition around 300
shared Murcko scaffolds (1,611 molecules) gives the same R groups for every
molecule and the same table for 282 groups; the rest are RDKit tie breaks
that follow its match order. MMPA fragmentations of 3,000 molecules agree
except where RDKit merges distinct results by a hash (199) and for P/S
stereo marks (15). Resonance structures of 20,000 molecules agree for all
but 5, where RDKit's walk order loses structures (diazo compounds).

`scripts/compare_molhash.py` compares the molecular hashes, the registration
hash and the JSON interchange with RDKit 2026.09.2 on organic CCD molecules:
the hash strings (zchem's text is its own canonical SMILES) read back by RDKit
agree on all but a handful of 15,000 molecules per function (stereocentres in
cages, spiro centres, inositols), the partition of molecules and generated
variants (tautomers, protomers, stereoisomers, other atom orders, enhanced
stereo groups) into hash classes is the same as RDKit's for 14 of the 19
functions and the registration hash (v1), and JSON written by either toolkit
reads back with the same InChI and coordinates. RDKit's own hashes depend on
the atom order for some molecules (about 420 of 15,000 for the Murcko hash);
zchem's do not.

`scripts/compare_filters.py` compares the 13 built-in filter sets with RDKit
2026.09.2's `FilterCatalog` on the 47,885 organic CCD molecules of up to 70
heavy atoms (no metals): the entry names matched by every molecule are
identical for every set (1,585 patterns, all parsed). MaxMin picks from a
pool of 20,000 (several seeds, with and without given first picks) and
Butina clusters of 3,000 (three cutoffs, with and without `reordering`) are
identical to RDKit's `LazyBitVectorPick` and `Butina.ClusterData`.

`scripts/compare_build.py` compares `brics-build`, `molzip` and `enumerate`
with RDKit's `BRICSBuild`, `molzip` and `rdMolEnumerator`; see
[docs/rdkit-differences.md](rdkit-differences.md).

`scripts/compare_fragmentation.py` compares BRICS, RECAP and stereoisomer
enumeration with RDKit on the 47,490 organic CCD molecules: the BRICS and
RECAP fragments agree for all (three intermediate BRICS nodes are written
with ring stereo marks on other atoms), the stereoisomers for all but 124,
nearly all cages whose bridgeheads RDKit enumerates; see
[docs/rdkit-differences.md](rdkit-differences.md).

`scripts/compare_mordred.py` compares `zchem mordred` with mordredcommunity
2.0.7 (RDKit 2026.09.2). On a random sample of 10,000 CCD molecules all 1,613
descriptors agree to 1e-9 (eigenvalue-based ones and the centred
autocorrelations to 1e-6) except for three groups: InformationContent on 8%
of the molecules, which depends on the Kekulé structure RDKit picks (RDKit's
own `canonical` switch changes it for 7%); ring counts of macrocycles; and
metal complexes. `zchem mordred` computes the sample in 32 s on one thread,
mordred in 500 s on ten processes (about 35 times faster per core). Details
in [docs/mordred-differences.md](mordred-differences.md).

`scripts/compare_cip.py` compares CIP descriptors with RDKit's new labeler
and, given the dictionary file, with the descriptors and systematic names
stored in the Chemical Component Dictionary.

```bash
uv run scripts/compare_cip.py molecules.smi --ccd components.cif.gz
```

On the same CCD SMILES both toolkits label 86,033 stereocentres and double
bonds identically and 31 differently, all of the latter because they read the
SMILES differently (three-coordinate centres with a ring-closure digit), none
because they rank ligands differently. The CACTVS SMILES of the same
dictionary, which also mark pseudo-asymmetric centres, give 86,448 and 323
(288 of them double bonds with a direction mark on a ring-closure digit).

`scripts/compare_substruct.py` does the same for substructure search: every
SMARTS collection that ships with RDKit (functional groups, fragment
descriptors, PAINS, Crippen, MACCS, BRICS, RECAP, the filter catalogs; 2364
distinct patterns, of which both toolkits reject the same 54) against a
sample of molecules, comparing whether each pattern matches and how many
unique matches it has.

```bash
uv run scripts/compare_substruct.py molecules.smi --rdkit-src path/to/rdkit
```

On 2,000 CCD molecules (4.6 million pattern-molecule pairs) the two agree on
all but 13 pairs. Using 800 small CCD molecules as patterns with stereo gives
no disagreement in 1.6 million pairs.

`scripts/compare_molfile.py` does the same for Molfiles: RDKit draws every
molecule as a 2D Mol block with wedge bonds (and embeds a subset in 3D),
zchem reads it and writes it back, and RDKit and InChI judge both steps.

```bash
uv run scripts/compare_molfile.py molecules.smi
```

On the same set (49,268 2D blocks, 1,861 3D blocks): zchem reads every
block, and RDKit reads every 2D block zchem writes as the same molecule.
zchem's reading differs from RDKit's for 32 2D and 13 3D blocks, in the
classes described in the differences document (lone-pair centres in SMILES,
non-tetrahedral metal centres, cage atoms in 3D).

`scripts/compare_formats.py` embeds organic molecules with RDKit and has
zchem read them back as XYZ (bonds perceived from the geometry), PDB and
Mol2 (written by zchem and by Open Babel):

```bash
uv run scripts/compare_formats.py molecules.smi
```

On 3,904 molecules of the CCD (904 of them charged), zchem's XYZ reading
has the InChI of the embedded molecule for all but 40 (16 of them another
resonance form, 22 stereo: 14 at the bridgeheads of achiral cages, which
zchem drops, and resonance-dependent double bonds) and never depends on the
atom order but for one sulfuranide; RDKit's `DetermineBonds` fails on 154
and differs on 166 more. PDB and Mol2 reading differ on 17, 14 of them the
same cage bridgeheads.

`scripts/compare_cxsmiles.py` gives every molecule random enhanced stereo
groups (ABS, OR, AND over a subset of its stereocentres), has RDKit write it
as CXSMILES in a random atom order, without coordinates, with a 2D drawing
and (for a subset) with a 3D geometry, and lets zchem read it and write
canonical CXSMILES for RDKit to read back.

```bash
uv run scripts/compare_cxsmiles.py molecules.smi
```

On the CCD (49,268 molecules each without coordinates and in 2D, 1,884 in
3D) RDKit reads zchem's output with the same stereo groups and coordinates
throughout, and zchem's canonical CXSMILES does not depend on atom order.
zchem refuses 11 blocks RDKit writes malformed (radical counts above three);
the other differences, 2 molecules without coordinates, 2 in 2D and 4 in 3D,
are metal clusters, ring stereo and RDKit's own reading of 3D stereo,
described in the differences document.

`scripts/compare_depict.py` tests the 2D layout: every SMILES is drawn by
zchem and written as a Mol block, which zchem and RDKit read back.

```bash
uv run scripts/compare_depict.py molecules.smi
```

Of the 49,324 CCD molecules zchem reads, it gets 49,320 back from its own
drawing unchanged; the other four have a stereocentre that no wedge can
express, and are reported when written. RDKit reads every block, and for all
but 91 to the InChI it derives from the SMILES; those 91 are cases where the
toolkits disagree about the SMILES or where RDKit's own drawing does not
survive the round trip either. No drawing has two atoms closer than 0.3 bond
lengths; in 334, mostly bridged ring systems and metal clusters, an atom
lies on a bond it does not belong to.

`scripts/compare_depict_align.py` tests `--align-to`: molecules that share a
Murcko scaffold are drawn on the scaffold's own depiction, and the atoms of
the scaffold have to be at exactly the reference coordinates in the Mol
block, with the InChI of the block read by RDKit unchanged.

```bash
uv run scripts/compare_depict_align.py molecules.smi
```

On 4,243 ordinary organic molecules in 400 scaffold groups (CCD): all but 2
sit on the reference (those two have a stereo double bond in the scaffold
that the reference draws the other way round and are drawn on their own
instead), no InChI changes except two that lose the marks on the
bridgeheads of an achiral cage ("Cage bridgeheads" in the differences
document), and 12 blocks (aromaticity in rhodamine-like
cations) are not matched by RDKit at all.

`scripts/compare_embed.py` tests the force field and the 3D coordinates:
zchem computes the UFF energy of conformers made by RDKit, then embeds the
same molecules itself, and both toolkits read zchem's conformers back and
RDKit scores them.

```bash
uv run scripts/compare_embed.py molecules.smi
```

On 3,400 CCD molecules (3,000 at random with up to 60 heavy atoms and 400
harder ones: macrocycles, bridged ring systems, many stereocentres, several
cis/trans double bonds): zchem's UFF energy of RDKit's conformers agrees
with RDKit's to 10^-3 kcal/mol for all but 4 iron-sulfur clusters, where
RDKit's own answer depends on how it read the molecule. zchem embeds 3,399
of the molecules and RDKit 3,353, none that zchem misses. Every conformer
zchem writes is read back by RDKit, stereo from 3D, as the input molecule.
Scored with RDKit's UFF, zchem's conformers are as low as RDKit's own: the
difference per heavy atom has a median of -0.01 kcal/mol and lies between
-0.43 and 0.39 for 94% of the molecules, and bond lengths and angles
deviate from the UFF values as little as RDKit's (0.011 A and 1.8 degrees on
average). zchem took 50 to 60% of the time of RDKit's `EmbedMolecule` plus
`UFFOptimizeMolecule` on this set. See "3D coordinates" in
[docs/rdkit-differences.md](rdkit-differences.md) for what differs by
design: no torsion-angle preferences as in ETKDG, chairs and stretched
chains instead.

`scripts/compare_desc3d_vectors.py` checks RDKit's 3D descriptor vectors
(AUTOCORR3D, RDF, MORSE, WHIM, GETAWAY, AUTOCORR2D, Coulomb matrix), SASA and
DCLV element by element on 1,500 embedded molecules (see "3D descriptor
vectors, accessible surface area and DCLV" in
[docs/rdkit-differences.md](rdkit-differences.md)).

`scripts/compare_3d.py` checks the 3D descriptors, RMSD and hydrogen
placement on conformers RDKit makes, and zchem's conformer sets for
determinism, pruning and stereo (see "Alignment, RMSD, conformer sets and
3D descriptors" in [docs/rdkit-differences.md](rdkit-differences.md)).

`scripts/compare_standardize.py` runs every standardization operation in
zchem and in RDKit's `rdMolStandardize` and compares the results, on the
input as given and on shuffled atom orders. `scripts/gen_salt_set.py` makes
the second test set from the first: salts, ionized acids and bases,
quaternary amines, N-oxides, racemates.

```bash
uv run scripts/compare_standardize.py molecules.smi
uv run scripts/gen_salt_set.py molecules.smi > salts.smi
uv run scripts/compare_standardize.py --smiles-dialect rdkit salts.smi
```

On the CCD (49,230 molecules) and on 36,726 salts and charged variants made
from it, fragments, largest fragments and the removal of stereo, isotopes
and atom maps give the same molecules throughout, except that of two
fragments that tie (the enantiomers of a racemate) each toolkit keeps the
one that comes first in its own canonical SMILES. The uncharger agrees for
every molecule when it neutralizes all sites or works in input order. In its
default mode the toolkits leave different sites charged for 4 CCD molecules
and 331 of the salts, where the choice is made by canonical atom rank. One
CCD molecule and 264 salts (hexafluorophosphates) are molecules RDKit's
uncharger turns into something with an impossible valence and zchem leaves
charged. No zchem result depends on the atom order.

The rest of `rdMolStandardize` is compared the same way, on the CCD, the
salts, the CCD metal complexes, a set of tautomer-prone CCD molecules given
in several tautomeric forms (`scripts/gen_standardize_sets.py`) and a set
with enhanced stereo groups. Metal disconnection, reionization, fragment
removal, `Cleanup` and all parents agree with RDKit except where RDKit's
choice depends on the atom order, where RDKit's result is not a valid
molecule, and for metallocenes, whose rings RDKit reionizes in their Kekule
form. The canonical tautomer is RDKit's for 19,182 of 19,429 molecules of the
tautomer set; the rest are ties broken by canonical SMILES (232), Kekule
structure choices (7), enumerations cut off at a limit (5) and centres
RDKit inverts (3). See `docs/rdkit-differences.md`.

`scripts/compare_reactions.py` runs reaction SMARTS in zchem and in RDKit on
molecules that match them and compares the product sets, and does the same
for the normalizer:

```bash
uv run scripts/compare_reactions.py molecules.smi --rdkit-src ~/src/rdkit
```

The reactions are 87 named ones written for the test (amide coupling, ester
hydrolysis, Suzuki coupling, reductive amination, SN2 with inversion,
Diels-Alder, deprotections, ring closures and openings), RDKit's 22
normalization transforms, the RECAP, BRICS and heterocycle reactions of its
Python package and every reaction SMARTS in its reaction tests: 524 in all,
of which both toolkits read 460 and reject 64. On the CCD, 11,707 pairs of
a reaction and its reactants give 175,392 product sets. For 11,293 pairs the
two toolkits give the same multiset of product sets. The rest are 373 pairs
where a stereocentre gains or loses a neighbour, or a double bond loses the
neighbour its configuration was stored against: RDKit's result there
depends on the order in which the reactant's atoms or the templates are
written, zchem's does not; 3 pairs where RDKit gives different products
for different atom orders of the reactant; and 38 where RDKit cannot
sanitize its own product; 7 pairs whose products carry marks on the
bridgeheads of an achiral cage (a norbornene, an oxabicycle, a
diazabicycloheptane) that RDKit keeps and zchem drops. No pair differs otherwise, and no zchem result
depends on the atom order. The normalizer gives the same molecule as
RDKit's for 51,231 of 51,233 inputs (the CCD and 2,003 charged or
denormalized forms); in the other two a transform fits at competing places
and each toolkit takes the product that sorts first in its own canonical
SMILES. See "Reactions" in [docs/rdkit-differences.md](rdkit-differences.md).

