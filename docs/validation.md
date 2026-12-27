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


## Running the checks: commands and expected counts

The commands, run times and expected counts of every differential test,
as of the last run of each. Columns described as "must stay at 0" are
regressions when they move; every other difference is explained in
[rdkit-differences.md](rdkit-differences.md),
[mordred-differences.md](mordred-differences.md) or
[other-tools-differences.md](other-tools-differences.md). `work/` is
git-ignored. Paths: the CCD is `~/pdb/data/monomers/components.cif.gz`,
RDKit sources `~/ghq/github.com/rdkit/rdkit`, the InChI library
`~/ghq/github.com/IUPAC-InChI/InChI`.

```bash
zig build -Doptimize=ReleaseSafe
python3 scripts/extract_ccd_smiles.py ~/pdb/data/monomers/components.cif.gz > work/ccd_openeye.smi
uv run scripts/compare_rdkit.py --brief work/ccd_openeye.smi
uv run scripts/compare_descriptors.py work/ccd_openeye.smi
```

`self` (order independence) and `inchi` (round trip) must stay at 0.
`lonepair` counts inputs RDKit reads differently from zchem (lone-pair
centres with a ring-closure digit), `cage` (139) inputs with marks on the
bridgeheads of an achiral cage that zchem drops and RDKit and InChI keep
("Cage bridgeheads" in `docs/rdkit-differences.md`). `rt` and `rdinv` include known RDKit
quirks; check new entries against
`docs/rdkit-differences.md`. `work/` is git-ignored.

```bash
python3 scripts/make_chembl_subset.py chembl_37_chemreps.txt.gz -n 1000000 > work/chembl.smi
uv run scripts/compare_rdkit.py --brief work/chembl.smi
split -l 250000 -d -a 1 work/chembl.smi work/split/chembl_part   # then rename to .smi
uv run scripts/compare_descriptors.py work/split/chembl_part0.smi   # one per part, in parallel
```

The benchmark input (ChEMBL 37, 1,000,000 compounds; about half an hour
for `compare_rdkit.py`, forty minutes for the four parts). `compare_rdkit`:
`zrej`, `zacc` and `self` 0, `lonepair` 99, `cage` 640, `rt` 180 and
`inchi` 178: in every one zchem drops a single mark whose inversion gives
RDKit's own canonical SMILES unchanged (115 spiro-cyclobutanes,
"Lone-pair stereocentres" on spiro[3.3]heptanes; 63 cyclic peroxides,
"Ring stereo is canonicalized exactly"; 2 adamantanes whose marks no cage
can have; 1 bispidine). `compare_descriptors`: `crippen_logp`,
`crippen_mr`, `smr_vsa4` and `smr_vsa7` 4 (RDKit's match limit, "Crippen
logP and MR of very large molecules"), `stereocenters` 11,170 and
`unspecified_stereocenters` 83 ("Stereocentre counts"; 2 of the latter are
the hexaazaisowurtzitanes there), `specified_stereocenters`
the `rt` set, the chiral fingerprints only `lonepair` molecules; every
other column 0.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_rdkit_props.py work/ccd_openeye.smi
```

The values of RDKit's atom and bond getters (`rdkit_props.zig`, `zchem
graph atoms --smiles-dialect rdkit`), about half a minute. `zfail`,
`structure` and every `other` class must stay at 0, and every value except
the chiral tag at 0 for the organic molecules. Chiral tags: `cage` (140
organic, 1 metal), `dative_n` (3: nitrogens with a dative bond to a metal,
whose marks RDKit drops); bonds: `dative` (12 metal complexes, with their
ring flags) and `no_inchi` (1, A1L9L). On 20,000 ChEMBL molecules: `cage`
8 and `redundant` 4. With `--rdkit-marks` every chiral tag class is 0 on
both, also with `--stress marks` and `--stress order` (random marks or
atom orders on `--sample` molecules; with random marks a five-place carbon
donating to a metal can show up, see the document). See "Values of RDKit's
atom and bond getters" in `docs/rdkit-differences.md`.

```bash
uv run scripts/compare_smiles_dialect.py work/ccd_openeye.smi
```

RDKit writes every molecule as SMILES (canonical and random atom orders) and
zchem reads them in both dialects; RDKit judges zchem's output by InChI and
by its canonical SMILES. `zrej`, both `new` and the `rdkit` of `inchi`
(mismatches with `--smiles-dialect rdkit`) must stay at 0, and `default`
must equal `lonepair` for both on the OpenEye set: without the option, the
only misread strings are the ones with a digit on a lone-pair centre. On the
CACTVS set ten strings differ in either dialect (see
`docs/rdkit-differences.md`). `cage` (408 strings on the OpenEye set) are
strings zchem reads without the marks on the bridgeheads of an achiral
cage; RDKit's molecule without them is the reference for those ("Cage
bridgeheads").

`compare_descriptors.py` lists mismatches per descriptor and for fingerprints.
On organic molecules everything except the stereocentre counts must agree;
the expected differences (metal complexes, stereo) are described in
`docs/rdkit-differences.md`. `crippen_logp` and `crippen_mr` must stay at 0.
`fp_pattern`, `fp_rdkit` and `fp_maccs` may only list the metal complexes
that `fp_bits` lists (9 on the CCD), plus one polyoxovanadate for `fp_rdkit`.
`fp_feature*` must list the same 9, `fp_atompair*` and `fp_torsion` /
`fp_torsion_counts` none. The chirality columns (`fp_chiral*` 32,
`fp_atompair_chiral` 31, `fp_torsion_chiral` 32 on the CCD) may only add
three-coordinate centres with a ring-closure digit and molecules whose stereo
marks differ (`specified_stereocenters`); see "Fingerprints with chirality"
in `docs/rdkit-differences.md`. The `cage` column counts inputs whose cage
bridgehead marks zchem drops ("Cage bridgeheads"; 139 on the CCD) where
RDKit agrees once given the input without them, atoms in the same order:
`specified_stereocenters` 139, `stereocenters` 90,
`unspecified_stereocenters` 114, `fp_chiral*` 114, `fp_atompair_chiral`
and `fp_torsion_chiral` 139; every other column 0.

The columns appended later (ring kinds, topological indices, QED, Labute ASA,
the VSA families) are compared with a tolerance of the printed four decimals
and must stay at 0 on organic molecules.

```bash
uv run scripts/compare_descriptor_list.py work/ccd_openeye.smi
```

All 217 descriptors of `CalcMolDescriptors` on ordinary organic molecules
(H, B, C, N, O, F, Si, P, S, Cl, Br, I, at most 70 heavy atoms; 47,892 of the
CCD), relative tolerance 1e-6. Only these may list molecules: `SPS` (2:
molecules whose RDKit value depends on the atom order; `differ_on_cage`
0), `NumAtomStereoCenters` and `NumUnspecifiedAtomStereoCenters` (3 each:
the three-coordinate phosphorus cases of "Stereocentre counts"). The ring
counts (`relevant_cycles.zig`) and `fr_bicyclic` must stay at 0. The
`cage` column (87 and 112, SPS 2) counts inputs whose cage bridgehead
marks zchem drops and where RDKit agrees once given the input without
them ("Cage bridgeheads"). See "RDKit's descriptor list" in
`docs/rdkit-differences.md`.

```bash
uv run scripts/compare_scaffold.py work/ccd_openeye.smi
```

Compares RDKit-canonical SMILES of the Murcko and generic scaffolds. The
mismatches that remain are metal complexes (dative bonds placed differently,
so the metal is or is not in a ring) and one bicyclic pseudo-asymmetric ring
carbon (26 Murcko, 15 generic); see `docs/rdkit-differences.md`. `cage`
(175 Murcko scaffolds, 0 generic) are scaffolds that differ only by the
marks on the bridgeheads of an achiral cage, which zchem drops and RDKit
keeps, also where the cage of the whole molecule was chiral ("Cage
bridgeheads"). RDKit 2026.09.2's own `MurckoDecompose` raises, so the
script runs RDKit 2025.9.1 in a child process for the oracle.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_molhash.py work/ccd_openeye.smi --parts hashes --limit 15000
uv run scripts/compare_molhash.py work/ccd_openeye.smi --parts partition,reghash,json \
    --limit 8000 --variants 2500 --json-limit 2000
```

Molecular hashes, registration hash and JSON against RDKit 2026.09.2, on
organic molecules (no metals, up to 60 heavy atoms). `hashes`: zchem's hash
read and written by RDKit against RDKit's; `unreadable` and `rdkit_err` must
be 0, and `differ` is 0 for the formula, counts, charge, small-world and
Arthor hashes and a handful (at most 30 of 15,000) for the others, all at
stereocentres where the canonical SMILES already differ; `rd_order` counts
molecules whose RDKit hash depends on the atom order (about 420 for Murcko
and Regioisomer), `dir_text` v2 hashes whose text has direction marks,
`cage` (49 per function, 58 and 79 for Murcko and Regioisomer) RDKit's
hash of the input without the cage bridgehead marks zchem drops.
`partition`: molecules plus variants (shuffles, tautomers, protomers,
stereoisomers) put into classes by each toolkit's hash must give the same
classes; `z_order` (zchem's hash changing with the atom order) must stay 0
(`work/compare/*.z_order.tsv` lists such molecules). `reghash`: the same for the registration hash with three schemes and
both tautomer hashes, with enhanced stereo groups on some variants. Both
leave out the origins where zchem drops cage bridgehead marks from the
molecule or a variant (33 of 8,000, `cage`). `json`:
`inchi_roundtrip`, `coords`, `zchem_fail` must be 0; `smiles_to_json_inchi`
(3) and `groups_differ` (2) are macrocycle double bonds; the `_cage`
lines (5, 6, 3) are the cage bridgehead class. See "Molecular
hashes" in `docs/rdkit-differences.md` for every difference. A bigger run
takes about twenty minutes.

```bash
uv run scripts/compare_filters.py work/ccd_openeye.smi
```

Organic molecules only (up to 70 heavy atoms, no metals). Every set's table
must have RDKit's entry names, and every `differ` line (matched entry names
per molecule, per set and for the PAINS, CHEMBL and ALL groups) must stay at
0, as must the MaxMin and invariant lines and the Butina `same`/`DIFFERENT`
lines (`--pick-pool` and `--cluster-pool` size the pools; the whole run takes
about twenty minutes, `--skip filter` leaves out the slow part).

```bash
uv run scripts/compare_fingerprints.py work/ccd_openeye.smi --zchem work/rel/bin/zchem
```

Build `zchem` with `-Doptimize=ReleaseFast -p work/rel` first. Organic
molecules only (47,892), RDKit's side on all cores but two (`--jobs`); the
2D pharmacophores take most of the time (`--only` picks fingerprints).
`layered`, `erg`, `gobbi`, `gobbi_counts`, `pharm2d`, `gobbi_bo`,
`pharm2d_bo` (`--bond-order`) and every `sim_*` line
must stay at 0. `mhfp` is 7 and `secfp` 5: 6 corrinoid and porphyrinoid
macrocycles whose ring shingles RDKit writes from the input's `/` and `\`
(a double bond in a five-membered ring gains a mark in the macrocycle's
fragment) and one
cyclodextrin whose ring set differs; see "Layered, ErG, 2D pharmacophore and MinHash
fingerprints" in `docs/rdkit-differences.md`. The `cage` column (129 for
`mhfp` and `secfp`, 0 elsewhere) counts inputs whose cage bridgehead marks
zchem drops, where RDKit given the input without them agrees ("Cage
bridgeheads"). `compare_fingerprints_extra.py` has the same column: 129
for `map4*`, 112 `morgan_chiral_nobondtypes`, 122
`atompair_from_ignore_chiral`, 105 `torsion_from_ignore_chiral`; their
`differ` is 0 except `mqn` (6).

```bash
uv run scripts/compare_features.py work/ccd_openeye.smi
```

Organic molecules only (up to 70 heavy atoms, no metals), about four minutes.
`features` and every `self_*` line (random atom order, ids mapped back) must
stay at 0. `sa_score` is 3 (stereocentre counts: three small phosphorus
compounds), `sa_score_cage` 87 (inputs whose cage bridgehead marks zchem
drops: RDKit's score of the input without them agrees, see "Cage
bridgeheads") and `rules` 0 (Muegge's ring limit counts every relevant
cycle, as RDKit's `CalcNumRings`); see "Chemical features, drug-likeness
rules and the SA score" in `docs/rdkit-differences.md`.

```bash
uv run scripts/fuzz_dummies.py work/ccd_openeye.smi
uv run scripts/fuzz_dummies.py work/ccd_openeye.smi --any --per 5 --max 5 --seed 7
```

`order_dependent` and `unreadable` must stay at 0 for both runs (the
second used to list a cyclopentadienyl ruthenium complex, now kept in its
Kekule form: "Dative bonds to metals are assigned until the valence fits"
in `docs/rdkit-differences.md`). How dummy atoms in aromatic rings are read is
described there under "Dummy atoms in aromatic rings".

```bash
uv run scripts/compare_substruct.py work/ccd_openeye.smi --rdkit-src ~/ghq/github.com/rdkit/rdkit
uv run scripts/compare_substruct.py work/ccd_openeye.smi --smiles-queries 1500 --chirality
uv run scripts/compare_substruct.py work/ccd_openeye.smi --smiles-as-smarts 1500 --chirality
```

Pattern parsing must agree, and the two molecule-as-pattern runs must report
no mismatch (RDKit is given the `cage targets`, and with `--smiles-queries`
the `cage queries`, without the cage bridgehead marks zchem drops). The first run's mismatches must all be ring-perception cases
listed in `docs/rdkit-differences.md` (macrocycles with many equivalent
rings, placement of dative bonds).

```bash
uv run scripts/compare_molfile.py --brief work/ccd_openeye.smi
```

RDKit writes each molecule as a 2D Mol block (and a 3D one for a subset);
zchem reads it and writes it back. `read_fail`, `write_fail` and `write_inchi`
must stay at 0, except `write_inchi` 1 in 3D (IG5, a 19-nor vitamin D whose
two exocyclic double bonds on the A ring have a configuration only as a
pair: "Molfile: cis/trans labels RDKit keeps but does not write"). `cage` (136 in 2D, 7 in 3D) counts molecules whose only
difference is bridgehead marks of an achiral cage zchem drops ("Cage
bridgeheads" in `docs/rdkit-differences.md`), `cage_inchi` (1, ZQH) those
of them whose InChI still differs. The other columns are explained in the script and their known
entries in `docs/rdkit-differences.md`.

```bash
uv run scripts/compare_formats.py --brief work/ccd_openeye.smi
```

RDKit embeds 3,000 neutral and up to 1,000 charged organic molecules with
hydrogens and writes XYZ and PDB blocks; zchem writes Mol2 from RDKit's Mol
blocks, Open Babel (`uv run --with openbabel-wheel`) writes a second Mol2;
zchem reads all back, judged by InChI against the embedded molecule.
`self` must stay at 1 and `fail` at 0 (XYZ) and 1 (the others); the `diff`
columns (40 XYZ, 17 PDB and Mol2, 30 and 32 for PDB without CONECT orders
or without CONECT; `diff_stereo` 22 and 16) and the cross table against
RDKit's `DetermineBonds` (`z_right` 300, `rd_right` 20, `both_wrong` 20)
are explained in `docs/rdkit-differences.md` ("Bonds from 3D coordinates;
XYZ, Mol2 and PDB files"). `cage` (14 in every format, 13 of `rd_right`
and 1 of `both_wrong`) are the bridgehead marks of achiral cages RDKit
reads from the geometry and zchem drops ("Cage bridgeheads"). About five
minutes.

```bash
uv run scripts/compare_ccd.py ~/pdb/data/monomers/components.cif.gz
```

`zfail` must stay at 2 (SIK and UFU). `only_rd` and `differ` are explained in
`docs/rdkit-differences.md` ("Building from the CCD"); a new entry there
needs a look. `only_rd_cage` (205) and `differ_cage` (18) are the cage
bridgehead marks zchem drops ("Cage bridgeheads").

```bash
uv run scripts/compare_cip.py work/ccd_openeye.smi --ccd ~/pdb/data/monomers/components.cif.gz
```

`different`, `zchem_unknown` and `rdkit_unknown` are the CIP columns.
`different` must only list three-coordinate centres with a ring-closure digit
(a SMILES reading difference, see `docs/rdkit-differences.md`); the other two
must stay at 0, and so must `order_dependent` (the same molecule in shuffled
atom orders, zchem against itself) and, on the CCD, `not_read_back`
(shuffled SMILES zchem cannot read again: a writer or reader fault, seen
with aromatic `*` in fused rings). `rdkit_only` must stay at 0 too:
`rdkit_only_cage` (276 units, 136 molecules on the OpenEye set) are the
cage bridgehead marks zchem drops ("Cage bridgeheads"). The CACTVS SMILES
(`extract_ccd_smiles.py FILE CACTVS`) are the better test of rules 3 to 5:
OpenEye writes no mark on pseudo-asymmetric centres. The CCD has next to
nothing that makes descriptors depend on the atom order; for that, run the
script on fused cages with a mark on every atom and on aromatic rings with
`*`, `b` or `[s+]` next to a centre. The CCD part is informational; its atom tables disagree with the
dictionary's own names and coordinates often enough that every difference
has to be checked by hand.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_nontetrahedral.py --brief
```

Generated square planar, trigonal bipyramidal and octahedral complexes
(SMILES written by RDKit in random atom orders, and ideal 3D geometries as
Mol blocks; under a minute). `rd_self`, `zfail`, `self`, `rfail`, `graph`
and `stereo` must stay at 0 in both parts; `rd_order` (RDKit's own
canonical SMILES depending on the atom order) is informational. See
"Non-tetrahedral stereo" in `docs/rdkit-differences.md`.

```bash
uv run scripts/compare_stereo_extended.py
```

Allenes and even cumulenes (generated): every count except the `*_checked`
and `allene_inputs` columns must be 0. `--parts atrop` (atropisomers; RDKit's
test files extracted to `work/atrop_data/atropisomers`, see "Atropisomers"
in `docs/rdkit-differences.md`): `molfile`, `shuffle`, `real`, `distinct`
and `embed` must be 0; `cx` and `noconf` may only list the terphenyl and
the glutarimide described there, and `cx` also `AtropManyChiralsEnhanced`
(its OR and AND groups written inverted, the same molecule; RDKit's
`CanonicalizeEnhancedStereo` does not settle atropisomer bonds), `cip` the
12 known inputs (known gaps). `rdkit_self` (1) is RDKit's 3D Mol block of
the terphenyl, which carries one wedge for two axes. The embedding lines:
`embed`, `embed_zfail`, `embed_files`, `embed_files_zfail` and the
`_unoptimized` counts must be 0; `embed_attempts` and
`embed_files_attempts` (26 and 91 molecules, one seed) measure how often
distance geometry had to try again.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/stress.py --shuffle 1,2,3
```

Every row must end in `ok` with the shuffles agreeing, and the exponent
column should stay near 1 (2 for the families that need a whole-system
search per atom: `prism`, `cycloparaphenylene`). The fixed limits behind
this are listed at the end of `docs/rdkit-differences.md`.

```bash
uv run scripts/compare_depict.py work/ccd_openeye.smi
```

SMILES, 2D layout, Molfile and back. `layout_fail` and `rdkit_inchi_other`
must stay at 0 (`rdkit_inchi_cage`, 136, are the cage bridgehead marks
zchem drops; one of them, an alkylidene adamantane, gets a double-bond
configuration from the drawing as ZQH in "Cage bridgeheads"), and `zchem` must equal `flagged` (centres no wedge can
show, reported on standard error). The geometry counts are a quality
measure, not a pass mark.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_embed.py --brief work/ccd_openeye.smi
```

UFF and 3D coordinates on 3,000 molecules plus 400 hard ones (about 35
minutes, most of it RDKit). `uff_fail`, `stereo_rdkit`, `stereo_zchem`,
`only_rdkit` and `nondeterministic` must stay at 0, and `uff_diff` must
equal its `..untyped` (4 iron-sulfur clusters, for which RDKit's own energy
depends on how it read the molecule): the UFF energy of RDKit's conformers
agrees with RDKit's, zchem embeds what RDKit embeds, and every conformer
zchem writes reads back as the input molecule. The energy differences to
RDKit's conformers (`de_*`), the deviations from ideal bond lengths and
angles and the close contacts are a quality measure; the numbers of the last
run are in `docs/rdkit-differences.md` ("3D
coordinates"). The unit tests of `forcefield/uff.zig` compare against
RDKit's energies in `src/testdata/uff_reference.sdf`; that file only needs
regenerating for a new RDKit release.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_mmff.py --brief work/ccd_openeye.smi --optimize 2000
git -C ~/ghq/github.com/rdkit/rdkit archive Release_2026_09_2 Code/ForceField/MMFF/test_data | tar -x -C work
T=work/Code/ForceField/MMFF/test_data && tar xzf $T/MMFF_reference_logs.tgz -C $T
uv run scripts/compare_mmff.py --brief --sdf $T/MMFF94_dative.sdf --variants mmff94 \
    --log $T/MMFF94_reference.log   # likewise _hypervalent, and MMFF94s_* with mmff94s
```

MMFF94 and MMFF94s on 3,000 ordinary organic CCD molecules embedded by
RDKit (about 10 minutes, most of it RDKit), and on RDKit's copy of the
MMFF94 validation suite (the `_dative` and `_hypervalent` SD files of both
variants). On the suite every column must stay at 0, the totals of the
reference log included (`log_*`, 0.01 kcal/mol, the precision of the
coordinates in the SD files). On the CCD sample `zfail` and
`not_converged` must stay at 0, and every other count (types, charges at
1e-4, each kind of term and the total at 1e-3 kcal/mol) may only list
molecules marked `rdkit_reread` (2: hypervalent sulfur read from 3D) or
`kekule` (3: indolocarbazoles whose RDKit types depend on the Kekule
structure); `optimized` (0.05 kcal/mol from the same start) has those 5
plus 1 other local minimum under MMFF94. See "MMFF94" in
`docs/rdkit-differences.md`.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_3d.py --brief work/ccd_openeye.smi
```

2,000 organic molecules (H, B, C, N, O, F, Si, P, S, Cl, Br, I; at most 50
heavy atoms; about five minutes). Every descriptor column and
`identity_all`, `identity_heavy`, `h_layout`, `best_heavy`,
`inplace_heavy` and `h_coords` must stay at 0 (see "Alignment, RMSD,
conformer sets and 3D descriptors" in `docs/rdkit-differences.md`). For the
conformer sets (200 molecules,
`--conformers 10 --prune-rms 0.5`) `nondeterministic`, `prune_violations`,
`stereo_changed` and `embed_failed` must stay at 0.

```bash
uv run scripts/compare_shape.py --brief work/ccd_openeye.smi
```

1,500 organic molecules with at most 40 heavy atoms (about four minutes):
RDKit embeds two conformers each, both toolkits read the same SD files.
`usr`, `usr_score`, `usrcat_score`, `tanimoto_*`, `tversky`, `protrude`,
`shape_options_*`, `canonicalize*`, `set_*` and `network_*` must stay at 0
(`network_nodes` at 1 for the `no_flatten` set, `network_cage` 12 sets
whose nodes differ only by cage bridgehead marks RDKit keeps,
`network_rdkit_two_spellings` 4, `usrcat` at 0 with its
`_hypervalent_s` and `_ill_conditioned` counts informational; see "USR,
shape comparison, molecule transforms and scaffold networks" in
`docs/rdkit-differences.md`). The scaffold networks are compared with
RDKit 2025.9.1, run in a child process, because 2026.09.2's
`MurckoDecompose` raises.

```bash
uv run scripts/compare_depict_align.py work/ccd_openeye.smi --groups 400 --max-group 12 --min-group 2
```

Molecules that share a Murcko scaffold are drawn with `zchem depict
--molfile --align-to SCAFFOLD`. `core` (scaffold atoms not at the reference
coordinates), `rd_fail` and `inchi` must stay at 0 (`inchi_cage`, 2 on the
CCD, 377 and BR7, are InChIs without the cage bridgehead marks zchem
drops), except that `core` lists
the molecules whose scaffold has a stereo double bond drawn the other way
round in the reference (2 on the CCD: they get their own layout, and their
InChI is right). `no_match` is RDKit not finding the scaffold in the block
(aromaticity differences, 12 on the CCD). `close_atoms` counts bridged cages
(adamantane substituents, 5) and is informational. `svg.zig` tests include a
byte-exact drawing of ethanol: a plain drawing must not change, so check
`zchem depict` output of a few hundred molecules before and after a change
to it. There is no oracle for drawings; render some to PNG
(`uv run --with resvg-py`, `svg_string=`) and look at them.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_torsions.py work/ccd_openeye.smi --parts tfd,matrix
```

TFD on 2,000 organic molecules (RDKit conformer pairs, hydrogens as atoms,
the probe's atoms shuffled; about four minutes). In every setting `z_fail`,
`lists`, `weights`, `angles` and `tfd` must stay at 0 and the matrix
`differ` at 0; `mapping` (23: symmetric molecules where the two toolkits
take different first matches) and `rd_fail` (RDKit raises: no central
bond, or stereo on S/P read differently from the two conformers) are
informational. See "Torsion fingerprints (TFD)" in
`docs/rdkit-differences.md`.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_torsions.py work/ccd_openeye.smi --parts prefs,quality
```

ETKDG torsions. `prefs`: `differ`, `only_rdkit`, `only_zchem`, `pattern`
and `params` must stay at 0 for both table sets; `atoms` (296 and 1,470:
the same pattern through the same bond from another match) is
informational. `quality` (2,000 molecules, about twelve minutes, most of
it RDKit's 20 conformers per molecule): `stereo` must stay at 0 for the
zchem rows and `failed` at the 2 RDKit fails on too; the ETKDG mode
without UFF (`etkdg_v3_dg`) should stay near RDKit's own first conformer
(`rdkit_dg`) in TFD and energy. See "3D coordinates with ETKDG torsion
preferences" in `docs/rdkit-differences.md`.

```bash
uv run scripts/compare_torsions.py work/ccd_openeye.smi --parts o3a
```

Open3DAlign on 294 pairs of similar molecules (about a minute): in every
setting (MMFF, Crippen, reflect, accuracy 3 and 1, local only) `z_fail`,
`matches`, `score`, `rmsd` and `worse` must stay at 0. See "Open3DAlign"
in `docs/rdkit-differences.md`.

```bash
uv run scripts/compare_cxsmiles.py --brief work/ccd_openeye.smi
```

RDKit writes each molecule as CXSMILES with random stereo groups (no
coordinates, 2D, and 3D for a subset), atoms in random order; zchem writes
canonical CXSMILES, RDKit reads it back. `rfail`, `members`, `coords` and
`self` must stay at 0 (`cage`, 11/11/1, counts the cage bridgehead class
apart), `zfail` at 11 (malformed radical blocks RDKit
writes). `smiles` and `groups` (now 1/1 without coordinates, 1/1 in 2D,
1/4 in 3D) may only list the cases described in `docs/rdkit-differences.md`
("CXSMILES and enhanced stereo"); `rdkit_loss` and `rdcx` are RDKit's own,
informational.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_mordred.py --brief work/ccd_openeye.smi --sample 10000 --seed 2
```

mordred (mordredcommunity, RDKit 2026.09.2) on a fixed random sample; its
results are cached under `work/mordred` (about 500 s on ten processes the
first time, 280 MB). `--families` restricts both sides to some modules, so
the cheap ones can run on the whole file (`--sample 0`). Every family must
show 0 mismatches except: InformationContent (Kekulé structure, about 8% of
molecules), metal complexes (`fMF`, ring, bond, spiro and bridgehead
counts, ETA composite indices; on the whole file `RingCount` lists 5 metal
clusters), `ETA_epsilon_4` with N=N in an aromatic ring, and
`VR1_A` to `VR3_A` of long chains (ill-conditioned eigenvectors); see
`docs/mordred-differences.md`. `max_rel` should stay below 1e-11 except for
AdjacencyMatrix and Autocorrelation.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_mordred_3d.py --brief work/ccd_openeye.smi --sample 2000 --seed 1
```

RDKit embeds a sample of organic molecules (no metals, at most 50 heavy
atoms) with hydrogens into `work/mordred3d/*.sdf`; mordred and `zchem
mordred --3d` read that file (about a minute the first time). Every 3D
family must show 0 mismatches except molecules counted as `rdkit_reread`
(RDKit's stale sp3 hybridization from a Mol block; 1 molecule, 39 CPSA
values on this sample). `max_rel` should stay below 1e-11. `--families all`
compares all 1,826 descriptors; the 2D families then show what
`compare_mordred.py` does (InformationContent).

```bash
zig build test-wasm
```

Builds the wasm module and the native CLI, then `web/test.mjs` (Node 22)
compares canonical SMILES, descriptors (basic and the RDKit 217), mordred,
fingerprints and SVG drawings of a few hundred molecules of
`work/ccd_openeye.smi` (`ZCHEM_CORPUS`, `ZCHEM_SAMPLE`) with the CLI: all
must be identical. It also checks every error path and that memory does not
grow over 10,000 parse/free cycles. `ZCHEM_WASM=path` tests another build
(`-Dwasm-profile=small`, `-Dwasm-mordred`).

```bash
uv run scripts/check_linux.py work/ccd_openeye.smi --inchi ~/ghq/github.com/IUPAC-InChI/InChI
```

Linux, from macOS with Docker (colima): cross-compiles the unit tests
(ReleaseSafe, with and without InChI) and the CLI (ReleaseFast) for
`aarch64-linux-musl` and `x86_64-linux-musl`, runs the tests in an
`alpine` container (x86_64 under emulation; skipped when Docker cannot run
it) and compares `canon`, `desc`, `desc --rdkit`, `mordred`, `fp` (three
types), `sascore`, `embed` (default and `--torsions etkdg_v3`) and `inchi`
on 1,000 sampled molecules (300 for x86_64, `--x86-sample`) between the
macOS and the Linux build. Every test must pass and every output must be
identical ("check passed"); about 45 minutes, most of it builds and
emulation (`--fast` leaves out `embed`, `--skip-build` reuses the
binaries). Known: under emulation the x86_64 tests without InChI (no libc,
Zig's own threads) hang in a thread-pool test, which the script reports
without failing; with InChI they pass. Also under emulation, about one start in a
hundred of the x86_64 binary dies of a signal before doing anything (any
revision, `zchem --help` too); the script runs such a command again. Zig code gives the same bits
everywhere because nothing calls the C library's math functions (`src/libm.zig`, `detmath.zig`) and Zig does
not contract multiply-adds on its own; the `@mulAdd` of Gasteiger charges
and AUTOCORR2D is exact on x86_64 without FMA too (a slower software
`fma`). A difference to RDKit on x86_64 there is RDKit's (see the issue
about FMA ties), not zchem's.

```bash
zig build -Doptimize=ReleaseFast -Dinchi=$HOME/ghq/github.com/IUPAC-InChI/InChI
uv run scripts/compare_inchi.py work/ccd_openeye.smi --ccd ~/pdb/data/monomers/components.cif.gz
```

zchem's own InChI on the organic molecules (no metals, up to 70 heavy
atoms; about a minute). `rdkit`: `stereo`, `main`, `key`, `perceive` and
`zchem_fail` must stay at 0; `lonepair` (9 on the OpenEye set) are the
lone-pair centres with a ring-closure digit, `cage` (134) the cage
bridgehead marks zchem drops. `roundtrip`: `differ` and
`fail` must stay at 0; the `_rdkit_too` columns (15 and 6) are InChIs the
library itself does not reconstruct, and RDKit's round trip gives zchem's
result for each. `self` must stay at 0. `ccd`: `only_rdkit` must stay at 0
(`only_zchem` are the sulfonium centres of `lonepair`, `only_rdkit_cage`,
44, the cage class); `model_same_mol`
counts components whose built molecule differs from the stored InChI while
RDKit's InChI of the same SMILES is zchem's; `model_main` must stay at 0,
`model_stereo` at 6 (cyclohexylidenes RDKit cannot read, where zchem
agrees with the InChI of the 3D coordinates) and `model_fail` at 4. See
"InChI" in `docs/rdkit-differences.md`.

```bash
cd pg && pixi run test
pixi run -- ./test/run.sh --keep psql -X -v file=$PWD/../work/ccd_openeye.smi -f test/ccd_check.sql
```

The PostgreSQL extension, built and run against PostgreSQL 18 from the pixi
environment in `pg/`. The first command is the regression test (expected
output in `pg/test/expected`, rewritten with `./test/run.sh --accept`); the
second loads a whole corpus and compares index scans with sequential scans:
every `mismatch` row must be all 0.

```bash
uv run scripts/gen_salt_set.py work/ccd_openeye.smi > work/salts.smi
uv run scripts/compare_standardize.py --brief work/ccd_openeye.smi
uv run scripts/compare_standardize.py --brief --smiles-dialect rdkit work/salts.smi
uv run scripts/gen_standardize_sets.py work/ccd_openeye.smi --set metal > work/metals.smi
uv run scripts/gen_standardize_sets.py work/ccd_openeye.smi --set tautomer > work/tautomers.smi
uv run scripts/gen_standardize_sets.py work/ccd_openeye.smi --set stereo --every 20 > work/stereo.smi
uv run scripts/compare_standardize.py --brief work/metals.smi
uv run scripts/compare_standardize.py --brief --smiles-dialect rdkit --shuffles 1 work/tautomers.smi \
    --only tautomer,tautomers,tautomer_parent_full,super_parent_full
uv run scripts/compare_standardize.py --brief --smiles-dialect rdkit --cx work/stereo.smi
```

One line per operation. `differ`, `smiles_only`, `z_fail` and `self` must
stay at 0. `rd_unreadable` (RDKit's result is not a valid molecule:
hexafluorophosphate and the like) and `rank` (which of several sites keep
their charge, or which of several equal fragments is kept: decided by atom
ranks, which differ between the toolkits) are explained in
`docs/rdkit-differences.md` ("Standardization"). The script takes about six
minutes per file for those operations; the clean-up, parents and tautomers
take longer (run sets in parallel with `--only`). For them the other
columns are explained in "Standardization: metals, reionization, salts,
clean-up and parents" and "Tautomers": `differ` must stay at the few cases
listed there, `self` at 0 except on the stereo set (6ZL and the two
glycosides, whose many OR groups canonical CXSMILES does not settle).
Molecules with cage bridgehead marks zchem drops are left out (`n` 49,094
and 36,561); `self` on the clean-up, parents and tautomers lists a few
order dependences `main` has too, a different few with every change to the
set of lines, since the shuffles depend on the line (see "Cage
bridgeheads" in `docs/rdkit-differences.md`).

```bash
uv run scripts/compare_reactions.py --brief work/ccd_openeye.smi --rdkit-src ~/ghq/github.com/rdkit/rdkit
```

Reactions: `differ`, `stereo`, `z_fail`, `self`, `parse` and `validate`
must stay at 0; `cage` (7: a norbornene, an oxabicycle and a
diazabicycloheptane) are product sets that differ only by bridgehead marks
of an achiral cage RDKit keeps and zchem drops ("Cage bridgeheads"). `rd_rule`, `rd_order` and `rd_template` are product sets
where RDKit's stereo depends on the order atoms are written in (the script
checks that this is the only difference), `rd_unreadable` are products RDKit
cannot sanitize and `self_kekule` products with aromatic bonds on a ring
system that has no aromatic form; see "Reactions" in
`docs/rdkit-differences.md`. Normalizer: `differ` and `z_fail` must stay at
0; `choice` lists molecules where a transform fits at several places and
each toolkit takes the product that sorts first in its own canonical
SMILES. The script takes about ten minutes; `--limit 3000` gives a quick
check in two.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_rgroups.py work/ccd_openeye.smi --groups 300 --limit-subst 3000 --limit-mmpa 3000 --limit-resonance 20000
```

Core replacement, R-group decomposition, MMPA and resonance against RDKit
on organic CCD molecules (about eight minutes); the `cage inputs` (129) are
given to both toolkits without the cage bridgehead marks zchem drops, and
`core_cage`/`sidechains_cage` count results that differ from RDKit's only
by such marks (0). Every `self` must stay at
0 except resonance (1: a charged fused ring written in the Kekulé form found
first). replace: `core_nolabel`, `delete`, `subst_all`, `subst` 0;
`subst*_stereo` are RDKit's inverted centres (`*_wrong` only methoxy cases
where RDKit's reaction disagrees too); `core`/`sidechains` only label
numbers (`core` changes between runs of the same binary, 0 or 4, and both
move with the sample of groups, which zchem's scaffolds decide: 203 and
`sidechains_nolabel` 8, nitro groups whose charged dummy RDKit places on
another atom). rgd: `unmatched` and `rgroups` 0; `rows` (18 of 300) are RDKit
tie breaks by match order and core double-bond stereo. mmpa: everything
in `pairs` must be `rd_dedup` (RDKit merges results by a hash) or `stereo`
(P/S marks). resonance: `only_rd` 0; `only_z` diazo compounds and other
structures RDKit's walk order drops. See "Core replacement" and the
following sections of `docs/rdkit-differences.md`.

```bash
uv run scripts/compare_reaction_extras.py --brief work/ccd_openeye.smi --limit 3000 --rdkit-src ~/ghq/github.com/rdkit/rdkit
```

Reaction files, utilities, fingerprints and enumeration on organic
molecules. Every `io` line (`smarts`, `smiles`, `rxn`, `rxn3000`,
`rxn_sep`, `rxn3000_sep`, `files_*`) must have `differ`, `z_fail` and
`rd_fail` at 0 (`rd_loss`: RDKit's own V3000 round trip loses a radical).
The utility lines must have `differ` and `z_fail` at 0; `rd_aromatized` (2)
and `dummy_stereo` (side chains) are the deliberate differences in
"Reaction files, utilities, fingerprints and enumeration" in
`docs/rdkit-differences.md`. `fp_difference`, `fp_structural` and the
atom-pair and torsion variants must be all `same`; Morgan and RDKit-path
variants are informational. `enum_*` must be all `same`. The `run_*` lines
(zchem running reactions read from RXN files and reaction SMILES) are
informational: RDKit runs RXN reactions without implicit properties.
The script takes about two minutes.

```bash
uv run scripts/compare_mcs.py --brief --rdkit-timeout 20 work/ccd_openeye.smi
```

One line per option combination (2,000 pairs and 500 sets of 3 to 6 CCD
molecules). `smarts` and `self` must stay at 0. `differ` must only hold the
kinds explained in `docs/rdkit-differences.md` ("Maximum common
substructure"): `atoms` (RDKit prunes by bonds when maximizing atoms),
`complete` (RDKit's ring check on the smallest molecule only, and its
single-atom fallback) and `threshold` (RDKit stops when its smallest
molecule shares no bond). Details in `work/mcs.COMBO.tsv`. RDKit
looks at its timeout only between seeds, so the script kills a run at
twice `--rdkit-timeout` and counts it as `rd_cancel`; with `--rdkit-timeout
20` the whole run takes about forty minutes, almost all of it RDKit.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_rascal.py work/ccd_openeye.smi --cluster-sets 30 --cluster-size 40
```

RASCAL MCES (part a, 300 pairs, every option set including
`equivalent_atoms` and `equiv_bond_pruning`), Fraggle (b), the substructure
library (c) and `RascalCluster`/`RascalButinaCluster` (d); about half an
hour, most of it RDKit. In part a `differ` must only hold the one `default`
pair whose tie between equal MCESs zchem breaks differently even in RDKit's
bond order, and `bonds_dependent_without_canonical` the 6 `max_frag_sep2`
pairs (RDKit's own order dependence); `tie choice` lines are information.
In part b `similarity differs`, `fragment differs` and `order dependent`
must stay at 0; `fragment tie differs` (326) is another part of equal
similarity, `fragment cage differs` (4) one that differs only by the
bridgehead marks of an achiral cage zchem drops ("Cage bridgeheads").
In part d `threads_differ` must stay at 0 and `differ` at 2 or less for
the fuzzy clusters (MCES molecules cut through an aromatic system, whose
Kekule form is not RDKit's), 0 for Butina's; `MCES tie choice`
and `order (info)` are explained under "RASCAL clustering" in
`docs/rdkit-differences.md`.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_fragmentation.py work/ccd_openeye.smi --shuffles 2
```

BRICS, RECAP and stereoisomers on the organic CCD molecules (up to 60
heavy atoms; `--sample 5000` takes two minutes). `z_fail`, `rd_fail` and
`order_dep` must stay at 0, and so must `differ` for every `brics` and
`recap` item (`cage` counts products that differ only by cage bridgehead
marks RDKit keeps). `stereo` and `stereo_all` (and their "by InChI" lines) may
only list the cases of "Fragmentation and stereoisomers" in
`docs/rdkit-differences.md`: cage bridgeheads RDKit enumerates,
pseudo-asymmetric centres and ring stereo of bridged systems.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_writers.py work/ccd_openeye.smi --rdkit-src ~/ghq/github.com/rdkit/rdkit --parts smiles,smarts,adjust,abbrev,tautomer --queries 300
```

Writers and query tools on organic molecules (10,000 sampled for the
SMILES and abbreviation parts; about ten minutes). Every `*_zfail`,
`*_rfail`, `*_smiles`, `*_inchi`, `kekule_aromatic`, `random_canon`,
`rooted_first` and `fragment_differ` count of the `smiles` line must stay
at 0, and so must `differ` for `smarts`, every `adjust[...]` line and
`tautomer`. `mol_smarts` may only list `direction` (a single bond written
`/` reads back as single or aromatic), `abbreviations` only `*_lonepair`
(the input reading difference of `compare_rdkit.py`), `*_cage` (36 each:
the cage bridgehead marks zchem drops, RDKit given the input without them
agrees) and `linkers_rd_error` (RDKit's own invariant checks fail); see "Writers, query adjustment and
abbreviations" in `docs/rdkit-differences.md`.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_protonation_selfies.py work/ccd_openeye.smi --protonation-sample 0
```

Protonation states against Dimorphite-DL 2.1.0 (three pH windows), SELFIES
against selfies 2.2.0 and DeepSMILES against deepsmiles 1.0.1, on the
organic CCD molecules (about eight minutes with every molecule for the
protonation part; the default `--protonation-sample 10000` takes two).
The `cage inputs` (134) go to both sides without the cage bridgehead marks
zchem drops ("Cage bridgeheads"); without that SELFIES (a) and (b) and
every protonation window would list them.
Protonation (whole set): `differ` is 906/905/905, of which 900 per window
are `rdkit_stereo_hydrogen`; the five or six others are the atom-order ties
listed in the document, and a new one needs a look. `order` must stay at 0. SELFIES: (a) and (c)
may only fail the one iodine that exceeds its capacity, (b) none, (d) 0
text differences and 0 unreadable. DeepSMILES: `differ` 0, `refuses` 25
(rings outside the path, which the package encodes wrongly), decoding 0
differences. See `docs/other-tools-differences.md`.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_threads.py work/ccd_openeye.smi --lines 4000 --threads 2,3,7,0
uv run scripts/compare_threads.py work/ccd_openeye.smi --lines 800 --slow
```

`--threads`: standard output, standard error and exit status of every
threaded command must be identical for every thread count ("all
identical"). Run it on a ReleaseSafe build after a change to a handler or
to a model it shares between threads.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/bench_index.py check work/ccd_openeye.smi
uv run scripts/bench_index.py check work/ccd_cactvs.smi --seed 2
```

The fingerprint index against RDKit's `Bulk*Similarity` on the same bit
vectors: every line must report 0 queries or patterns differing ("check
passed"). Tanimoto and Dice are compared exactly; Tversky within 1e-12
(RDKit fuses multiply-adds, see "Fingerprint index searches" in
`docs/rdkit-differences.md`). The Morgan line is information (the metal
complexes of `fp_bits`). For timings:
`uv run scripts/bench_index.py bench work/chembl.smi` (the 1M-line ChEMBL
subset of `bench_all.py`; for a smaller input, `bench_index.py corpus`
pads it with RDKit-made variants).

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_fingerprints_extra.py work/ccd_openeye.smi
```

MQN, MAP4, Morgan generator options and the additional output of the
Morgan, atom-pair, torsion and RDKit-path fingerprints on the 47,492
organic molecules (more than an hour). Every `differ` must stay at 0 except
`mqn` (6); the `cage` column (134 cage inputs: 129 for `map4_shingles` and
`map4`, 112 `morgan_chiral_nobondtypes`, 122 `atompair_from_ignore_chiral`,
105 `torsion_from_ignore_chiral`, 0 elsewhere) counts inputs whose cage
bridgehead marks zchem drops, where RDKit given the input without them
agrees. `map4_tmap` needs `--tmap-python` (see the script). MAP4C is not
implemented.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_fingerprints_3d.py work/ccd_openeye.smi
```

E3FP (e3fp 1.2.7), the 3D pharmacophore fingerprints (`gobbi3d`,
`pharm3d`, against RDKit) and ElectroShape (ODDT) on 1,000 RDKit
conformers, and E3FP over several conformers of 250 molecules (about half
an hour). `gobbi3d`, `pharm3d*`, `e3fp_keep_hs` and `electroshape`
(`max_abs_diff` below 1e-4) must stay at 0. Every other `e3fp_*` line is 1
and the conformer lines are 4 (`e3fp_conf_each`), 2 (`first2`) and 1: one
sulfoximine whose N-H RDKit's `RemoveHs` keeps (see "E3FP" in
`docs/other-tools-differences.md`), so `total mismatches` is 20. A `zchem`
run that fails stops the script.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_aromaticity_graph.py work/ccd_openeye.smi
```

Aromaticity models, distance matrices, paths, subgraphs, environments,
symmetry classes and automorphisms on 8,000 organic molecules (about five
minutes; `--only a,b,c`). Every `mismatch`, `zchem_finer`,
`zchem_coarser`, `crossing` and automorphism `differ` must stay at 0, the
models `equal` except `mmff94` (1 `kekule_dependent`, 6
`zchem_kekule_dependent`: Kekule structures of large fused systems);
`cage` (19) are molecules whose classes RDKit gives once the cage
bridgehead marks zchem drops are removed. The `orbits` line (110: orbits
joining atoms of different hydrogen counts, as a molecule-as-query match
does) is informational. See "Aromaticity models and graph utilities" in
`docs/rdkit-differences.md`.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_build.py work/ccd_openeye.smi
```

BRICSBuild, molzip and MolEnumerator on 300 sampled organic molecules and
RDKit's enumerator test files (about fifteen minutes). `order_dep` and
every `brics_build*`, `molzip_mapnum` and `molzip_isotope` count must stay
at 0; `molzip_fragment` differs on 5, all where only zchem restores the
molecule (RDKit's dummies sharing an isotope). `enumerate_files` has
`z_fail` 1 (a file with query atoms the Molfile reader rejects); the
`differ` of `enumerate_gen` (6), `enumerate_v2000` (7) and
`enumerate_cx_gen` (7) may only be sets where RDKit lacks the molecule as
drawn (`parent lacking`) or the same inversion with a count range that
leaves it out. `cx_roundtrip`: `features` and `fields` 0, `mol` only the
imine of "Building, joining and enumerating" in
`docs/rdkit-differences.md`; `stereo` (4 canonical) is informational.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_conformers.py work/ccd_openeye.smi
```

Constraints, L-BFGS, torsion scans and RMSD matrices (about forty
minutes). Constraints (100 molecules per type and force field): `e_start
max` must stay below 1e-6 and `e_end max` below 1e-2 for distance,
position and fixed atoms; the angle and torsion rows list cases where the
constraint forces a clash (UFF, up to 10^11 kcal/mol) or ends at a
degenerate angle (8MS, MMFF torsion, 406 kcal/mol: an H-C-C angle of
179.98 degrees, where RDKit measures another dihedral on the 4-decimal
coordinates). L-BFGS: `not converged` 0 for both methods; the counts of
lower and higher minima are informational. Scans: 102 of 105 profiles
within 0.1 kcal/mol (DXG, A38, 5WC land in another basin). `rms` max below
1e-5, Butina 60/60, Boltzmann weights to 1e-15. See "Conformer tools" in
`docs/rdkit-differences.md`.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_constrained_embed.py work/ccd_openeye.smi
```

Bounds matrices and constrained embedding (about twenty minutes):
`triangle`, `z_fail`, `rd_fail`, `z_only_fail`, `stereo` and `outside` must
stay at 0; the bound differences, `rd_conf`/`rd_self` and the RMSDs
(`above_0.1` 5 against RDKit's 17) are a quality measure. Part c is
`compare_pharm3d.py` part (d).

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_pharm3d.py
```

3D pharmacophores and feature maps on 1,000 RDKit conformers (about half
an hour). `pharm_set`, `pharm_fail`, `map_score`, `map_fail`, `map_ref`,
`text_diff`, `write_ref_diff`, `merge_diff`, `emb_z_fail` and
`emb_z_worse` must stay at 0; `pharm_order` (6) and `pharm_atom_order`
(56) are the same assignments listed in another order, `map_closest_rdkit`
counts probes where RDKit's own Closest mode (its stale loop variable)
differs, and the `emb_*_conf`/`_met` counts compare how many conformers
keep the bounds.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_ms.py work/ccd_openeye.smi
```

Formulas and masses against RDKit, isotope patterns against IsoSpecPy and
molmass, adducts and formula search (about four minutes): every line must
print `ok` ("all checks passed"); the `info` and `data` lines are
informational. See `docs/mass-spec.md`.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_property_models.py work/ccd_openeye.smi
```

NP score, ESOL, the efficiencies and the flat columns of `complexity` on
5,000 molecules, and order independence on 1,000 (about twenty minutes):
every `differ` and every `order` line of zchem must stay at 0. Boettcher
complexity against the Boskovic group's code (3,000 molecules: 699 equal,
2,148 differ, 153 undefined in both) is explained by the classes the
script prints (`d`, `b`, `s`, `rank`, `explicit hydrogen atom`,
`reference undefined`), and `other` must stay at 0; `order reference
Boettcher` (7 of 267) is the reference's own order dependence. See
"Boettcher complexity" in `docs/other-tools-differences.md`.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_dataset_tools.py
```

`featurize`, `split`, `dataset` and `sdf` against RDKit and the existing
commands (about half an hour): every check must print `ok`; the `..`
lines are informational (25 of 47,622 molecules whose RDKit canonical
SMILES depends on the atom order). See `docs/dataset-tools.md`.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_desc3d_vectors.py work/ccd_openeye.smi
```

AUTOCORR2D/3D, RDF, MORSE, WHIM, GETAWAY, the Coulomb matrix, SASA and
DCLV on 1,500 RDKit conformers (about twenty minutes): every `molecules`
and `elements` count must be 0 (`max_rel_ok` is the largest relative
difference within tolerance).

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_jazzy.py work/ccd_openeye.smi
```

`zchem jazzy` against the Jazzy package (0.1.3, kallisto 1.0.10, RDKit
2024.03.1) on 3,000 organic molecules embedded as Jazzy embeds them and six
built chains of more than 257 atoms (about fifteen minutes): `fail_jazzy`,
`fail_zchem`, `atoms`, `molecule`, `big_atoms`, `big_molecule` and
`big_fail` must stay at 0 ("check passed"). `rings` (1: RDKit 2024.03.1
counts symmetrized SSSR rings, zchem relevant cycles) and `rounding` (0) are
informational, and `big_as_shipped` (6) is kallisto counting atoms from
index 257 on as their own neighbours. See "Jazzy and kallisto" in
`docs/other-tools-differences.md`.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_scaffold_tree.py all work/ccd_openeye.smi
```

Scaffold trees against ScaffoldGraph (RDKit 2025.9.1), Ertl's functional
groups, ring systems and Cremer-Pople puckering (about half an hour). tree:
`order_dependent` 0, and only `tiebreak_13` (414: rule 13 ties broken by
SMILES order) and `rule_04_vs_08` (2) differ from `same` and `acyclic`;
`ifg` and `rings` all `same`; pucker: every `mismatches` 0 and `sanity
failures` 0. See "Scaffold trees" in `docs/other-tools-differences.md`.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_query_features.py work/ccd_openeye.smi
```

Query Mol blocks (RDKit's test files and generated V2000/V3000 queries)
matched against 3,000 molecules, and written back by zchem for RDKit
(about two minutes): every `z_fail`, `differ`, `pair_differ`, `w_fail`
and `rd_fail` must stay at 0. See "Query Mol blocks" in
`docs/rdkit-differences.md`.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_more_formats.py
```

CDXML, MRV and sequence formats against RDKit (about three minutes).
seq: every count 0. mrv: `fail_*`, `read_*`, `write_fail_*`, `write_*`,
`files_fail`, `files_z_accepts`, `sgroup_write_differ`, `sgroup_write_mol`,
`sgroup_write_unreadable` and `sgroup_write_fail` 0 (`sgroup_write_same`
64: RDKit reads the molecule and the S-groups of the original from what
zchem wrote; `sgroup_write_rd_own_unreadable` 6 is RDKit not reading its
own block); `read_cage_*` and `write_cage_*`
(4 and 2, 4 and 0) are InChIs without the cage bridgehead marks zchem
drops; `files_differ` (4: `NewChiralTestNoChiral`) and
`files_query_differ` (2: `marvin12`) are explained in
`docs/rdkit-differences.md`. cdxml: `fail`, `differ_stereo`,
`differ_graph`, `queries_differ` and `queries_fail` 0 (`queries_restricted`
8: the files with ChemDraw atom restrictions, compared with RDKit's
`parseQueries` reading), `count` 1
(`bad-cdxml.cdxml`), `rd_drops_cip` (5 files, 37 molecules) RDKit's
ChemDraw reader losing CIP labels.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_gaussian_shape.py
uv run scripts/compare_gaussian_shape.py work/ccd_openeye.smi
uv run scripts/compare_mmp_index.py
uv run scripts/compare_frag_replace.py
```

The three feature additions of #221:

- `compare_gaussian_shape.py` compares `zchem shape-align` against RDKit's
  `rdShapeAlign` (PubChem3D Grant-Pickup Gaussian volume and Gobbi-Poppinger
  pharmacophore color overlap) across scoring, shape/combo/no-color
  alignment, and SDF round-trips: 0/20 failures on the built-in set and
  0/40 failures on sampled CCD molecules (max score difference `<= 5.0e-7`,
  matching the 6-decimal output rounding).
- `compare_mmp_index.py` compares `zchem mmp-index` against `mmpdb` 3.1.6
  on 33 compounds with 3 properties: all 1,716 rules match exactly
  (`only_mmpdb=0`, `only_zchem=0`, `count_diff=0`, `stat_diff=0` across all
  12 delta statistics).
- `compare_frag_replace.py` compares `zchem frag-replace` (`build`,
  `mutate`, `grow`, `link`) against CReM across radii 1–3 on a 43-molecule
  corpus: 0/36 failures across 874 generated products.

## Pre-release validation sweep (`11396fc`)

Full differential re-validation across #190–#205 and the subsequent fixes
(#206–#222) at commit `11396fc` (Zig 0.17.1, RDKit 2026.09.3,
mordredcommunity 2.1.0, wwPDB CCD snapshot with 52,362 OpenEye / 52,386
CACTVS SMILES, ChEMBL 37 1M subset SHA-256 `e225cd2a418a2da5`). Zero zchem
regressions were found across all executed checks:

- **SMILES and file formats**:
  - `compare_rdkit.py`: OpenEye (`n=52,362`, `both=52,076`) `zrej=0`,
    `inchi=0`, `self=0`, `lonepair=31`, `cage=160`; CACTVS (`n=52,386`,
    `both=52,002`) `zrej=0`, `self=0`.
  - `compare_smiles_dialect.py`: OpenEye (`156,228` strings) `zrej=0`,
    `rdkit=0`, `new=0`, `default == lonepair` (`28` InChI, `80` SMILES);
    CACTVS `zrej=0`, `new=0`.
  - `compare_cxsmiles.py`: `rfail=0`, `members=0`, `coords=0`, `zfail=11`,
    `self=0` on `none` (`52,076`) and `2d` (`52,076`), after fixing
    `scripts/compare_cxsmiles.py` to re-read zchem's own OpenSMILES shuffle
    output with `--smiles-dialect opensmiles` instead of `rdkit` (`3d` has
    `self=1` on a single NiFeS cluster where RDKit writes 3D coordinates
    with conflicting wedges `wD`/`wU`, `rdkit_loss=1`; re-shuffling the
    wedgeless 3D output is invariant).
  - `compare_more_formats.py`: `sequences` `1,380` checked, all 0; `mrv`
    `3,000` 2D / `500` 3D (`fail=0`, `read_2d=0`, `write_*=0`; 1 `read_3d`
    where RDKit's MRV reader drops a `[P@]` tag).
  - `compare_molfile.py`: `52,076` 2D / `1,887` 3D — `read_fail=0`,
    `write_fail=0`, `write=0`, `write_inchi=0`, `reread=0`.
  - `compare_query_features.py`: `gen` (`3,000` mols) 0 across all 21 V2000
    feature kinds and all 63 write rows; 2 V3000 pairs where RDKit's own
    V3000 reader breaks aromaticity on re-read.
- **R-groups, MCS, RASCAL, reactions, and RDChiral**:
  - `compare_rgroups.py`: `replace` (`300` groups / `3,000` subst) `delete=0`,
    `subst_all=0`, `subst=0`, `core_nolabel=0`, `self=0`; `rgd` `unmatched=0`,
    `rgroups=0`, `self=0`; `mmpa` (`3,000` mols) `self=0`; `resonance`
    (`20,000` mols) `only_rd=0`, `only_z=3`, `self=0`.
  - `compare_mcs.py` (`--rdkit-timeout 20`): `smarts=0`, `self=0` across all
    7 option combinations (`15,500` cases); `differ=0` on `default`, `ring`,
    `exact`, `any`, `threshold`; documented RDKit diffs only on `complete`
    (`10`) and `atoms` (`6`).
  - `compare_reactions.py` (`191` built-in reactions, `5,503` pairs /
    `15,049` product sets) and normalizer (`53,901` mols): `differ=0`,
    `stereo=0`, `z_fail=0`, `self=0`, `parse=0`, `validate=0`.
  - `compare_reaction_extras.py` (`3,000` mols): all `io`, `fp_*`, `enum_*`,
    and utility checks `differ=0`, `z_fail=0`, `rd_fail=0`; `side_chains` 1
    known achiral-cage diff (chlordecone).
  - `compare_rdchiral.py` (`20,000` mols): `extract` `6,076/6,076` `differ=0`;
    `retro` `case_same=43/43`, `other_differ=0`, `own_differ=7` (documented
    polyenes/cyanohydrins); `canon` `order_dependent_nomaps=0`,
    `balance_differ=0`, `z_fail=0`.
  - `compare_rascal.py` (`300` MCES pairs, `2,000` Fraggle pairs, `1,699 x
    3,000` `SubstructLibrary`, `30 x 40` cluster sets): `SubstructLibrary`
    `6,796/6,796` exact match; `RascalButinaCluster` `555/555` `differ=0`,
    `threads_differ=0`; `RascalCluster` `threads_differ=0`, `differ=3`
    (aromatic-cut ties); `RascalMCES` `canonical_dependent=0` across all 13
    option sets (`differ=0`, `smarts=0` on 11/13). Two preexisting edge-case
    bugs surfaced on the 52k CCD snapshot (resolved in a companion fix PR):
    `src/rascal.zig` `equivalentRootAlreadyDone` checks `classes[0] == -1`
    without `classes[1] == -1` (`equiv_bond_pruning` `differ=1`), and
    `src/fraggle.zig` uses strict SSSR instead of SymmSSSR ring membership
    (`similarity_differs=1` on a 22-membered cyclophane).
- **Mordred, hashes, property models, and threads**:
  - `compare_mordred.py` (`--sample 10000 --seed 2`, `9,945` mols, `1,613`
    descriptors): 36/43 families 0 mismatches; all 7 non-zero families in
    documented categories (`InformationContent` Kekulé, long-chain `VR*_A`,
    polyoxometalate/Fe-S metal clusters, `Framework`/`ETA` metals); all
    `max_rel <= 3.2e-12` except `AdjacencyMatrix` (`7.0e-7`) and
    `Autocorrelation` (`2.8e-9`).
  - `compare_molhash.py`: `hashes` (`15,000` mols) `unreadable=0`,
    `rdkit_err=0`, `differ <= 28`; `partition` (`26,507` mols) and `reghash`
    (`27,859` mols) `z_order=0` throughout (v1 `all=0`,
    `stereo_insensitive=0`); `json` (`2,000` mols) `inchi_roundtrip=0`,
    `coords=0`, `zchem_fail=0`.
  - `compare_property_models.py` (`5,000` mols, after fixing `load()` to
    skip zero-heavy-atom ions `[2H+]`/`[H+]` in the 52k CCD): `np`, `esol`,
    `gse`, `le`, `lle`, `bei`, `sei`, `fsp3`, `arom_rings`, `arom_prop`,
    `bottcher` `other`, and all three `order` checks (`1,000` mols) are 0;
    `sps` lists 1 RDKit order-dependent molecule (`[22.675, 24.025]`).
  - `compare_threads.py`: 88/88 commands (`--lines 4000 --threads 2,3,7,0`)
    and 92/92 commands (`--lines 800 --slow`) `all identical`.
- **Fingerprint index, benchmarks, and #221 features**:
  - `bench_index.py check`: 0 differing queries across all 8 similarity
    modes and 10 substructure patterns on both OpenEye (`52,133` indexed)
    and CACTVS (`52,049` indexed).
  - `bench_index.py bench` (1M ChEMBL, 335 MiB index) and `bench_all.py`
    (25/25 non-InChI rows, 0 slower than RDKit, 0 unreliable) confirmed
    consistent throughput and memory scaling (`docs/benchmarks.md` idle-M4
    baselines were kept untouched because this run shared host load).
  - `compare_gaussian_shape.py` (0/20 + 0/40 CCD), `compare_mmp_index.py`
    (1,716/1,716), and `compare_frag_replace.py` (0/36 across radii 1–3)
    all passed on `11396fc`.
- **Cross-platform static, Linux, and Windows verification (`e69bbb9`, `x86_64` native)**:
  - `check_linux.py` `stray_builtins()`: 0 forbidden transcendental builtins
    outside `src/libm.zig` and `src/forcefield/detmath.zig`.
  - **Native x86_64 Linux** (`x86_64-linux-musl` on WSL2 Ubuntu, Ryzen 9
    9950X): unit tests passed both with InChI (`1,069` passed, `1` skipped,
    `0` failed, 7.1s) and without InChI / no libc (`1,061` passed, `9`
    skipped, `0` failed, 6.7s, zero hangs); all 12 CLI commands (`canon`,
    `canon_cx`, `desc`, `desc_rdkit`, `mordred`, `fp`, `fp_rdkit`,
    `fp_mhfp`, `sascore`, `embed`, `embed_etkdg`, `inchi`, `--threads 0` on
    1,000 sampled CCD molecules) matched the macOS arm64 host **byte for
    byte** across stdout, stderr, and exit status.
  - **Native x86_64 Windows** (`x86_64-windows-gnu` on Windows 11
    `10.0.26300`): unit tests passed both with InChI (`1,069` passed, `1`
    skipped, `0` failed, 6.4s) and without InChI (`1,061` passed, `9`
    skipped, `0` failed, 6.4s); all 12 CLI commands matched the macOS arm64
    host **raw byte for byte** (pure LF output, 0 CRLF bytes, identical
    SHA-256 across stdout, stderr, and exit status).
- **InChI (`v1.07.5`) and RDKit C++ (`Release_2026_09_3`) follow-up sweep (`e69bbb9`)**:
  - `zig build test -Dinchi=...` (`1,090/1,091` pass, 1 expected no-InChI
    skip), `zig build test-c -Dinchi=...`, `zig build lib -Dinchi=...` +
    Python `pytest` (`54` passed, `test_inchi` passed), and `zig build wasm
    -Dwasm-inchi -Dinchi=...` (`4.41` MB `wasm32-wasi`) all passed.
  - `compare_inchi.py` (`50,565` organic mols + CCD): all `must stay 0`
    columns (`perceive`, `stereo`, `main`, `key`, `zchem_fail`,
    `roundtrip.differ`, `roundtrip.fail`, `self.order_dependent`,
    `ccd.only_rdkit`, `ccd.model_main`) are **0** (`lonepair=9`, `cage=154`,
    `ccd.model_stereo=7` adding `A1I7J` in the documented 4-substituted
    cyclohexylidene class, `ccd.model_fail=2`).
  - `compare_ccd_inchi.py`: OpenEye (`49,858` components: `only_zchem=10`
    lone-pair centres, `only_rdkit=52` all cage bridgeheads) and CACTVS
    (`49,883` components: `only_zchem=202`, `only_rdkit=66` = `55` cage +
    `11` documented lone-pair centres), 0 unexpected differences.
  - `compare_more_formats.py --rdkit-src`: MRV `files_checked=286`
    (`sgroup_write_same=64`, `files_differ=4`, `files_query_differ=2`, all
    error columns 0), CDXML `checked=69` (`394` mols, `count=1`,
    `rd_drops_cip=5`/`37` mols, `queries_restricted=8`, `rxn_steps=104`,
    all error columns 0).
  - `compare_query_features.py --parts files,gen,generic --rdkit-src`:
    `files` (`225,000` pairs across 18 feature kinds), `generic` RDKit
    cases (`518`/`518`/`259`), `generic` generated (`2,040,000` pairs,
    `pair_differ=0`), and `write` (`117` rows) all 0 errors.
  - `compare_reactions.py --rdkit-src` (`460` reactions, `11,741` pairs /
    `158,292` product sets): `differ=0`, `stereo=0` (after updating
    `scripts/compare_reactions.py` to handle multisets where `rd_rule` and
    `cage` co-occur), `cage=2`, `z_fail=0`, `self=0`, `parse=0`,
    `validate=0`.
  - `compare_reaction_extras.py --rdkit-src` (`460` SMARTS, `127` SMILES,
    `21` RXN, `30` MRV files): all `io`, `mrv`, `fp_*`, `enum_*`, and
    utility checks `differ=0`, `z_fail=0`, `rd_fail=0` (`side_chains` 1
    known achiral-cage diff, chlordecone).
- **Remaining caveats**:
  - `docs/benchmarks.md` idle-M4 baselines were kept untouched because the
    `bench_all.py` / `bench_index.py bench` runs shared host load.
