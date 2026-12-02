# Differences from other reference tools

Some zchem modules follow tools other than RDKit: protonation states after
Dimorphite-DL (`src/protonation.zig`), SELFIES after the `selfies` package
(`src/selfies.zig`) and DeepSMILES after the `deepsmiles` package
(`src/deepsmiles.zig`). Each is a port, function by function, and its test
is `scripts/compare_protonation_selfies.py` against the Python package. This
file records where zchem's results differ on purpose, and the differences
that come from the toolkits underneath (RDKit for the references, zchem for
the ports). Checked against Dimorphite-DL 2.1.0, selfies 2.2.0, deepsmiles
1.0.1 and RDKit 2026.09.2, on the organic molecules of the CCD (47,490 with
H, B, C, N, O, F, Si, P, S, Cl, Br, I and at most 60 heavy atoms).

## Protonation states (Dimorphite-DL)

The site table (`src/protonation_data/site_substructures.smarts`) is
Dimorphite's file of version 2.1.0, the release on PyPI; the newer entries
of its repository (hydrazides, acylhydrazones) are not in it.

### Neutralization: Dimorphite's rules, not `standardize.Uncharger`

Dimorphite neutralizes its input before it looks for sites, with reaction
rules of its own (`neutralize.py`), and its site patterns are written for
what those rules give. `zchem.protonation` runs the same rules.
`standardize.Uncharger` (RDKit's `Uncharger`) would give a different
neutral form in several cases, and the sites would not match:

- Uncharger keeps as many anions as there are cations it cannot neutralize
  (a quaternary ammonium carboxylate stays a zwitterion); Dimorphite
  protonates every anion. The carboxylate is a site either way, so
  Dimorphite's choice is the one that lets the carboxyl pattern see it.
- Dimorphite turns charge-separated sulfoxides, sulfones, sulfonates and
  phosphine oxides and phosphates (`C[S+](C)[O-]`, `[P+]-[O-]`) into their
  double-bonded forms, which the phosphate and sulfonate patterns expect;
  Uncharger leaves them alone.
- Dimorphite moves the charge of an amidinium, guanidinium, imidazolium or
  pyrazolium drawn with the charge on a substituted nitrogen to a nitrogen
  that has a hydrogen, and then removes the proton there; Uncharger cannot
  neutralize a cation without a hydrogen.
- Dimorphite protonates the `[O-]` of a nitro group (its `Nitro` site, pKa
  -1000, takes the proton off again); Uncharger leaves nitro groups alone.
  Both leave N-oxides charged and turn nitrate into `O[N+](=O)[O-]`.

The rules run on hydrogen counts rather than on explicit hydrogen atoms; a
reactant `-[H]` is written `!H0` and a product hydrogen is an edit of the
count. That is the same chemistry.

### Where a neutralization rule fits twice

Dimorphite applies a rule at its first match in input atom order, then
starts again. Most rules give the same result in any order, but moving an
amidinium charge does not when two different nitrogens carry hydrogens:
the double bond ends up on whichever comes first. zchem takes the match
whose atoms come first by canonical rank, so the result is the same for
every atom order. Dimorphite's choice for a given input is not reproduced.

### Where one group matches a pattern twice

A site pattern that matches a group in two ways with the same site atom,
such as `C(-N)=N` on an `N-C(=N)-N` with two different outer nitrogens,
makes one site. Dimorphite then claims the non-carbon atoms of the match it
found first and leaves the other outer nitrogen free for later, less
specific patterns. Which nitrogen that is depends on RDKit's match order,
that is on the atom order. zchem claims the context of every match left out
because its site was already claimed by the same pattern, so the whole group
is claimed whatever the order. On the CCD this decides two molecules. In
an acyl sulfonylguanidine (`O=S1(=O)NC(NCc2ccc(...)cc2)=Nc2ccncc21`)
zchem's match order alone would have left the sulfonamide nitrogen free to
become a site where Dimorphite's did not; with the whole group claimed the
two agree. In an aza-cytidine triphosphate it goes the other way (see
below).

Otherwise matches are taken in the order of their atoms in the molecule as
read back from its canonical SMILES (Dimorphite reads RDKit's canonical
SMILES back the same way), so the sites, the variants and their order do not
depend on the input atom order.

### Azides written as `N=N=N`

Dimorphite repairs `N=N=N` and `NN#N` in the text of the SMILES it is given
before reading it. zchem reads molecules, not text; a neutral `N=N=N` is not
a valid molecule and never reaches it, and `N=N#N` is already written as
`N=[N+]=[N-]` by the reader.

### Comparison

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_protonation_selfies.py work/ccd_openeye.smi --parts protonation --protonation-sample 0
```

All 47,490 molecules, three pH windows, `max_variants` 10,000 (nothing
truncated), compared as sets of RDKit canonical SMILES:

| pH       | variants (zchem / Dimorphite) | molecules that differ | of which RDKit stereo hydrogens |
|----------|-------------------------------|-----------------------|---------------------------------|
| 6.4-8.4  | 239,449 / 239,457             | 906                   | 900                             |
| 2-4      | 291,167 / 291,169             | 905                   | 900                             |
| 10-12    | 103,276 / 103,280             | 905                   | 900                             |

Most differences come from RDKit rather than from Dimorphite: a cis/trans
mark on an imine `[H]/N=C` is kept on an explicit hydrogen atom when
Dimorphite protonates the nitrogen, so RDKit writes `[H]/[NH+]=C(\N)...` for
a nitrogen with two hydrogens, where the mark means nothing and zchem writes
`[NH2+]=C(N)...`. With such hydrogens removed and the marks cleaned up the
sets are equal (`rdkit_stereo_hydrogen` in the script's output).

The other five or six per window are ties that both tools break by atom
order, zchem by its canonical order and Dimorphite by RDKit's:

- Neutralization with two places to move a charge (see above): an
  N-hydroxyguanidinium `CN/C(N)=[N+](/O)...` (the double bond goes to the
  NHMe or to the NH2, and the two tautomers have different sites), a
  benzimidazole-triazolium and a dication with two `[n+]`.
- Two overlapping matches of one pattern that claim each other: in
  `c1ccc(NNc2ncnc3[nH]ncc23)cc1` both hydrazine nitrogens match
  `Anilines_secondary` with the other one as context, so only the first is a
  site.
- The whole-group claim above: in an aza-cytidine triphosphate
  (`NC1=NCN(...)C(=O)N1`) Dimorphite claimed the NH2 as the amidine's
  context and later made the ring N-H an amide site; zchem claims both
  nitrogens, so the ring N-H is no site (one or two windows).
- A lone `[H]` atom written as a fragment of its own, which RDKit's
  `RemoveHs` drops and zchem keeps.

On two shuffled atom orders of every molecule (94,980 inputs) zchem's
variants never change.

## SELFIES (selfies package)

The grammar, the default semantic constraints and the decoder are the
package's; `decodeToSmiles` writes the SMILES the package writes, character
for character, and `encodeSmiles` the package's SELFIES for the same
Kekule SMILES.

### The encoder needs Kekule SMILES

The package kekulizes aromatic SMILES with a matching of its own before it
encodes. zchem does not port that step: `encode` writes the canonical Kekule
SMILES of the molecule itself and encodes that, so its SELFIES equal the
package's for that string. For zchem's aromatic SMILES the package often
places the double bonds differently, which gives another, equally valid,
SELFIES string of the same molecule (21,583 of 47,490 on the CCD).

### Lone-pair stereocentres

A SELFIES string keeps the neighbour order of the SMILES it was made from,
and so the meaning of `@` at a stereocentre with a lone pair. SELFIES the
package made from RDKit's SMILES therefore need RDKit's reading of such a
centre when there is a ring-closure digit on it (`DecodeOptions.smiles_dialect
= .rdkit`, `zchem selfies --decode --smiles-dialect rdkit`); see "Lone-pair
stereocentres with a ring-closure digit" in `docs/rdkit-differences.md`.
zchem's own SELFIES read the same in either dialect.

### Elements without a constraint

The default constraints give every element they do not list (Si, As, Se,
metals) a capacity of 8 bonds. A string such as `[Si][=Si]...` then decodes
to SMILES that no valence model accepts; the package gives the same SMILES
and RDKit cannot read it either. zchem keeps the package's constraints, so
`decode` fails there with the reader's valence error. Strings over the
constrained symbols (the package's semantically robust alphabet, with stereo,
isotope and charge symbols added) always decode: 100,000 random strings
gave the package's SMILES every time, and zchem read all of them.

### Comparison

```bash
uv run scripts/compare_protonation_selfies.py work/ccd_openeye.smi --parts selfies
```

| check | result |
|-------|--------|
| (a) zchem encode, package decode, same molecule | 47,489 of 47,490; the other (`[IH]` with two bonds) has more bonds than iodine's capacity, and the package refuses it too |
| (b) package encode, zchem decode, same molecule | 47,489 of 47,489 the package encodes |
| (c) zchem's SELFIES equal the package's for zchem's Kekule SMILES | 47,489 of 47,490 (the same iodine) |
| (d) 100,000 random strings: same SMILES text, readable by zchem | 100,000 and 100,000 |

## DeepSMILES (deepsmiles package)

### Rings that open in a closed branch

A DeepSMILES ring size counts back along the path from the closing atom to
the opening one. When the ring opens inside a branch that is closed before
the ring is (`CC(C1CC)CC1`), the opening atom is not on that path and no
ring size can name it. The package writes the difference of the two depths
anyway: zero, negative (`C-2`) or a size that leads to another atom, so its
string either cannot be decoded or decodes to another molecule. zchem
refuses such input (`error.RingOutsidePath`). Canonical SMILES contain such
rings now and then: 25 of 47,490 on the CCD, all of which the package gets
wrong.

### Comparison

```bash
uv run scripts/compare_protonation_selfies.py work/ccd_openeye.smi --parts deepsmiles
```

On zchem's canonical SMILES of the CCD, the DeepSMILES are identical to the
package's for all 47,465 that zchem encodes; decoding gives the package's
text for every one, and the molecule back for every one. The decoded SMILES
equals the input as text for 11,846: the decoder numbers ring closures in
the order they close, so the digits often differ.

## Boettcher complexity (boskovicgroup/bottchercomplexity)

`zchem.bottcher` follows the definitions of Boettcher's paper as the Boskovic
group's code and notebook state them (the README's `GetBottcherComplexity`,
which counts a class of n symmetric atoms n/2 times), and reproduces the
values of the paper's supplementary tables the notebook lists for alkanes,
alkenes, alcohols, carbonyls, benzenes and pyrrole (the unit tests in
`src/bottcher.zig`). Amino acids, sugars, small strained rings, the
carboxylates and the series hexanoic to dodecanoic acid in the notebook's
list disagree with any consistent reading of the formula (hexanoic acid is
listed lower than butanoic acid), so they are not used as tests.

The reference code itself (BSD 3-clause) is not a usable oracle as it is:

- it reads `_CIPRank`, which RDKit 2026.09.2 sets only when the molecule has
  a possible stereo element (`KeyError` for butane or benzene);
- the substituents of an atom are compared as lists of element symbols in
  atom-index order within each distance shell (so the value depends on the
  atom order, 7 of 267 molecules change when they are renumbered, and a
  methyl is not told from an `=CH2`), and a ring neighbour reached from two
  sides is listed twice;
- b adds 3 for any aromatic carbon (4 is right for a fusion atom) and 2 for
  aromatic N and S, nothing for aromatic O, Se or P, whose log(0) raises
  (furan, isoxazole: 151 of 3,000 molecules);
- s counts only atoms RDKit labelled (assigned stereo), not the possible
  stereocentres of the paper;
- explicit hydrogen atoms that RDKit keeps next to stereo double bonds
  count as neighbours;
- a molecule of several fragments makes `determineAtomSubstituents` loop over
  1e8 distance shells.

zchem uses constitutional symmetry classes (so the value is atom-order
independent), neighbour classes for d, Kekule bond orders for b, possible and
assigned stereocentres for s as RDKit's new stereo perception finds them
(`potential_stereo.zig`, without its non-tetrahedral candidates such as
`[SiH3]`; ring centres that are stereogenic in pairs, the 1,4 carbons of a
cyclohexane, count), and no hydrogen atoms; the value is undefined (empty)
for an atom without heavy neighbours or outside the main groups.

```bash
uv run scripts/compare_property_models.py work/ccd_openeye.smi
```

On 3,000 single-fragment organic molecules of at most 40 heavy atoms:
699 equal to the reference, 2,148 differ, 153 undefined in both. The
differences are classified by the smallest set of changes to the reference
that removes them: b (Kekule bonds) 993; d (neighbour classes) 522; d and
b 422; reference undefined for aromatic O and similar 151; explicit hydrogen
atom 59; the others combinations with s (possible stereocentres, the
reference's s given RDKit's new perception) and rank (canonical classes
instead of `_CIPRank`). Every difference is explained by those changes.

## Scaffold trees (ScaffoldGraph)

`zchem.scaffold_tree` and `zchem scaffold-tree` follow ScaffoldGraph's
`ScaffoldTree` (`tree_frags_from_mol`, scheme 4 of the paper, the original
rule set) function by function; the paper's rules are read through it.
Checked against ScaffoldGraph 1.1.2 on RDKit 2025.9.1 (2026.09.2's
`MurckoDecompose` raises, which ScaffoldGraph calls), with
`scripts/compare_scaffold_tree.py tree`.

### Rule 13: alphabetical order of SMILES

The last rule sorts the remaining candidates by canonical SMILES and takes
the first. zchem sorts its own canonical SMILES, ScaffoldGraph RDKit's, so
when two different scaffolds are tied up to rule 12 the two tools can take
different ones. 7,814 of the 43,639 molecules with a ring reach rule 13
(mostly two copies of the same scaffold, which cannot differ); the chains of
414 of them differ (0.9 % of the molecules with a ring).
zchem's choice does not depend on the atom order of the input.

### Rule 7 is not applied

ScaffoldGraph leaves rule 7 (a fully aromatic ring system must not be
dissected so that it is no longer aromatic) out, and relies on partial
sanitization: a candidate that does not kekulize is dropped. zchem does the
same by default (`Options.rule7 = false`). `Options.rule7` (CLI `--rule7`)
turns on the paper's rule as a filter between rules 6 and 8: when the ring
system of the removed ring is fully aromatic, only candidates that lost no
aromatic bond other than those of the removed ring survive. It has no
counterpart in ScaffoldGraph and is not compared.

### Side effect of rule 12 in ScaffoldGraph

`OriginalRule12.condition` calls `collect_linker_atoms` on the child
scaffold's own atoms, whose `correct_atom_props` sets an explicit hydrogen
on aromatic hetero ring atoms (`n` with three neighbours becomes `[nH]`)
and clears fixed hydrogen counts. The scaffolds ScaffoldGraph writes
afterwards contain such atoms: 239 of the 43,639 molecules with a ring (0.5 %)
come out with a scaffold RDKit cannot read back (`[nH]` with three
bonds). zchem works on a copy, so its scaffolds are the ones the paper
describes. The comparison script undoes the side effect in ScaffoldGraph
before comparing.

### Rings and ring counts

The ring set is zchem's relevant cycles, ScaffoldGraph's is RDKit's
symmetrized SSSR. They agree on molecules with only fused, spiro and simple
bridged systems; for cages where the two differ (cubane-like systems) the
number of rings, and with it which candidates have "one ring less" and
rules 4 and 5, can differ. On the CCD the two chains differ for 2 molecules
for this reason: macrocyclic natural products with many fused rings, where
a different ring set changes rule 4 or 8.

### Result

On the 47,551 organic CCD molecules with 3 to 60 heavy atoms (43,639 with a
ring): the same chain for 43,223 (99.05 %), the rule-13 tie-break for 414,
the ring-set difference for 2; the chain does not depend on the atom order
(5,000 randomized SMILES).

## Functional groups (RDKit `Contrib/IFG`)

`zchem.functional_groups` is a port of `ifg.py`. Atom sets agree with the
script for every molecule of the comparison (`scripts/compare_scaffold_tree.py ifg`).
The strings differ on purpose: ifg.py writes `atoms` and `type` as isomeric
canonical SMILES of RDKit, zchem writes zchem's canonical SMILES without
stereochemistry (so E and Z alkenes, or the two centres of a group, are one
type in a frequency table). The script compares the strings after RDKit
re-canonicalizes both without stereo. The groups are reported in order of
their lowest atom, `ifg.py`'s order is that of a Python set.

## Ring analysis

`zchem.ring_analysis` has no counterpart in RDKit; the Cremer-Pople
parameters are checked against an independent numpy implementation of the
paper's formulas on RDKit-embedded conformers, and against rings built from
given coordinates (`scripts/compare_scaffold_tree.py pucker`).

- The ring is numbered in the order of the ring list (atom 1 is where the
  list starts, the direction is that of the list). The phase phi_m depends
  on both; theta and Q do not depend on the start. The notation of the
  conformation (`1C4`, `1,4B`, `1S2`, `1H2`, `1E`, `1T2`) uses that number,
  so it is not the carbohydrate convention that fixes it by the
  substituents.
- The 6-ring forms are the nearest of the ideal points on the (theta, phi)
  sphere: chair theta 0 and 180; boat theta 90, phi 60 k; twist-boat theta
  90, phi 30 + 60 k; half-chair theta 50.8 and 129.2, phi 30 + 60 k;
  envelope theta 54.7 and 125.3, phi 60 k. The 5-ring forms are envelope
  (phi_2 a multiple of 36) and twist (18 + 36 k). A ring with total
  amplitude Q below 0.1 angstrom is planar. Other ring sizes get their
  Cremer-Pople modes and no label.
- Ring systems are classified from all relevant cycles; cages whose faces
  meet only in edges (cubane) are "fused", not "bridged".


## MAP4 (reymond-group/map4)

`src/fingerprint_map4.zig` follows `map4/map4.py` of
[reymond-group/map4](https://github.com/reymond-group/map4) (MIT licence, see
`THIRD_PARTY_NOTICES.md`): for every pair of atoms and every radius 1 and 2,
the shingle is the two environment SMILES (rooted, non-isomeric, sorted as
strings) around the topological distance, and the shingles of a molecule
are a set. No `map4` package is published on PyPI; the only release there
is `mapchiral` 0.0.7 (MAP4C), which MinHashes with RDKit's MHFP encoder.

- **MinHash**: the reference hashes with `tmap.Minhash` (TMAP, seed 42).
  By default zchem hashes the shingles with RDKit's MHFP MinHash
  (`fingerprint.mhfp.Encoder`, FNV-1a of the shingle, seed 42, 1024
  permutations like the reference's default), which is what `mapchiral`
  does: the shingle sets are the reference's, the numbers are not TMAP's.
  `--minhash tmap` (`map4.Tmap`, `map4.encodeTmap`) is TMAP's own
  `Minhash::FromStringArray` (`minhash.cc` of reymond-group/tmap, MIT
  licence): permutations `a * h + b` mod 2^32 with `a` and `b` drawn from
  `std::mt19937(seed)` (the library draws a repeated `b` again from the
  range of `a`, and does so for a zero `b` because its duplicate check
  also sees the unfilled zeros), `h` the 32-bit FNV-1a of the shingle,
  the minimum over the shingles (2^32 - 1 for none). These are the numbers
  of `MAP4Calculator.calculate`. The tests compare the shingles with the
  reference's `MAP4Calculator._calculate` (with `tmap` stubbed out), the
  default MinHash with RDKit's `MHFPEncoder(1024).FromStringArray` of
  them, and `--minhash tmap` with `tmap.Minhash(1024).from_string_array`
  (0 differences on 487 molecules). The `tmap-viz` wheels exist for x86_64
  and Python up to 3.10 only; see `compare_fingerprints_extra.py` for how
  to run them on an arm64 Mac.
- **Not implemented**: counted shingles (`is_counted`), the folded variant
  (`is_folded`), and MAP4C (`mapchiral`: isomeric SMILES with stereo marks,
  all ordered pairs, the `$R$` labels on chiral centres), which needs the
  tetrahedral marks and branched double-bond directions in fragments, which
  `fingerprint_mhfp_smiles.zig` does not write (it writes double-bond
  directions in rings and chains only).
- MAP4's shingles are environment SMILES without stereo, so the ring
  double-bond directions of MHFP (see `docs/rdkit-differences.md`) do not
  arise in them.

## E3FP (keiserlab/e3fp)

`src/fingerprint_e3fp.zig` is an independent implementation (see
`THIRD_PARTY_NOTICES.md`: the package is LGPL-3.0, so its code is not
used), compatible with e3fp 1.2.7: the same bit indices for the same
conformer and parameters, unfolded (2^32) and folded, counts, and the
options `level` (also -1), `radius_multiplier`, `stereo`,
`include_disconnected`, `rdkit_invariants`, `exclude_floating`.

- e3fp reads SD files with RDKit's default (hydrogens removed), and so does
  `zchem fp --type e3fp`; hydrogens are no atoms of E3FP. RDKit keeps the
  hydrogen of `[H]/N=C(\N)` (it fixes the double bond); e3fp then sees it as
  a neighbour in the invariants (the atom has no hydrogen of its own and
  one more neighbour), and zchem does the same, which is what the 51
  amidines and guanidines of the comparison set need.
- Comparison result (1,000 conformers of the CCD set, 10 option sets): with
  hydrogens kept (`--keep-hs`, e3fp reading with `removeHs=False`) 0
  differences; with the default reading 1 molecule differs in every option
  set, a sulfoximine `[H]N=[S@@](C)(=O)...`: RDKit's `RemoveHs` keeps that
  hydrogen because it fixes the stereo of the N=S double bond, zchem
  does not perceive stereo on that bond and removes it (an SD-reader
  difference, not a fingerprint one).
- Several conformers: e3fp reads one SD file as one molecule whose
  records are its conformers (`mol_from_sdf`) and gives one fingerprint
  per conformer (`first` limits it to the first N); it has no fingerprint
  of the whole molecule. `zchem fp --type e3fp` writes a line per record
  as before; `--first N` keeps the first N consecutive records of one name
  (a record without a name is a molecule of its own), and `--conformers
  union` writes one line per such molecule: the union of the bit ids of
  its conformers, or with `--format counts` their counts added up. The
  union is zchem's choice (it is what adding the bit fingerprints of e3fp
  gives, `Fingerprint.__add__`), not an e3fp function; the same options
  work for gobbi3d, pharm3d and atompair3d. The graph of each record is its
  own (e3fp takes that of the first record). A conformer that cannot be
  described is reported and left out of the union. Comparison (250
  molecules with up to four ETKDG conformers, six option sets): 0
  differences except the one sulfoximine (`[S@@](C)(=N)=O`) of the
  single-conformer test, whose four conformers differ for the same reason.
- Not supported: `remove_duplicate_substructs=False` and the e3fp database
  and pipeline functions.
- The neighbours of a shell are sorted by bond code and identifier only;
  e3fp sorts them the same way but a tie keeps the order of a Python set.
  The result does not depend on that order (the only place where it could,
  exactly two equal neighbours, gives the same tuples either way).
- Distances and angles use `acos` and `sqrt` of the platform; a neighbour
  that sits within rounding error of a quadrant boundary or of the shell
  radius may fall on the other side than in numpy.

## ElectroShape (ODDT)

`src/fingerprint_electroshape.zig`: the 15 numbers of `oddt.shape
.electroshape` (4D: x, y, z and the partial charge times 25). ODDT's
version is the only reference found. The five-dimensional variant
(Armstrong et al., J. Comput. Aided Mol. Des. 25, 785, 2011: atomic
lipophilicity, alogP, as a fifth dimension next to the partial charge) is
not implemented: ODDT has no such function to compare with, and the paper
(not open access) was not available to pin its scaling and reference
points. ODDT stores
coordinates and charges as float32, so values agree to about 1e-6, not
bit for bit; ODDT sets the charge of hydrogen atoms to zero, so does zchem
(`hydrogen_charges` keeps them). `zchem fp --type electroshape` uses
Gasteiger charges (12 iterations, RDKit's default; ODDT's `calccharges`
uses 50) or `--charges mmff94`; the comparison script feeds ODDT RDKit's
12-iteration charges.

## 3D pharmacophore fingerprints

`SigFactory.counts3d` is `Gen2DFingerprint(mol, factory,
dMat=Chem.Get3DDistanceMatrix(mol))`: the shortest distance in angstroms
between the atoms of two features, cut to an integer, goes into a bin. The
Gobbi factory, `BaseFeatures.fdef` (bins 0-2, 2-5, 5-8, no triangle
pruning, as `pharm2d`) and custom bins and definitions
(`zchem fp --type gobbi3d|pharm3d --bins --fdef`) are supported. Where RDKit
raises an `IndexError` for a scaffold removed by triangle pruning, zchem
leaves that pharmacophore out (as for 2D).

### Comparison

```bash
uv run scripts/compare_fingerprints_extra.py work/ccd_openeye.smi --limit 10000 --only map4_shingles,map4,map4_tmap --tmap-python PATH
uv run scripts/compare_fingerprints_3d.py work/ccd_openeye.smi --limit 1000 --only pharm3d,e3fp,e3fp_conformers,electroshape
```

## Reaction templates and retro application (rdchiral)

`src/reaction_template.zig` (`zchem rxn extract`) ports rdchiral's
`template_extractor.py` and `src/reaction_retro.zig` (`zchem rxn retro`)
its `rdchiralRun`, against the checkout of
github.com/connorcoley/rdchiral (MIT; the extractor of the
`template_extractor.py` in that repository, not an older copy) with RDKit
2026.09.2 underneath. The extractor's text depends on how RDKit writes a
fragment with given atom symbols, so the fragments are written by the port
of RDKit's canonical ranking, traversal and double-bond direction code
in `fingerprint_mhfp_smiles.zig` (`writeFragment`), working as
`MolFragmentToSmiles` does on the whole molecule: degrees, rings and the
bonds that receive a direction are the molecule's, so a direction can land
on a bond that is not written and leave a single `/` in the template, as
in rdchiral's.

What RDKit decides and the port has to reproduce:

- Atom texts are `Atom.GetSmarts()` of a SMILES atom; its `@`/`@@` is the
  tag RDKit stores, relative to RDKit's bond order, in which ring closures
  come after all other bonds (`rdkitBondOrder`). zchem stores tags relative
  to its own order, so the mark is converted.
- RDKit's working copy keeps the molecule's ring information, so a bond in
  a ring of the molecule ranks as a ring bond in the traversal even when
  the ring leaves the fragment.
- Double-bond marks are RDKit's legacy E/Z labels with the substituents of
  higher legacy CIP rank as references (map numbers cleared), adjusted as
  `MolFragmentToSmiles` adjusts them: a reference outside the fragment is
  replaced by the first neighbour inside it, which can be the other atom of
  the double bond.

Deliberate differences:

- Tetrahedral marks: rdchiral flips the marks of a fragment, one per round,
  picked at random, until RDKit finds the fragment in the molecule with
  chirality. zchem runs the same check (its own SMARTS matcher) but flips a
  mark that is wrong for the written order first, then the lowest map
  number. Where the fragment is symmetric enough that several sets of marks
  pass, the two can end on different sets (7 of 17,448 templates of the
  large run below: Diels-Alder adducts, epoxide openings, a silene; all
  pairs of centres flipped together).
- rdchiral's reaction is RDKit's runner; zchem's is `reaction.zig`. Two
  differences of the runners show up in retro outcomes: double bonds whose
  configuration the product template sets from `/` and `\` (RDKit's
  products get the template's directions on bonds whose orientation can be
  reversed in the product, and its configurations then depend on how the
  template is written; zchem reads the template as SMILES), and stereo
  marks zchem's perception drops (a 1,4-disubstituted cyclohexane centre
  whose partner has no mark: RDKit keeps the mark, rdchiral then rejects
  or accepts the match by it).
- Outcomes are zchem's canonical SMILES; the comparison reads them with
  RDKit. Merging enantiomers into the racemate is done on the text, as
  rdchiral does, but on zchem's text.

### Comparison

```bash
zig build
uv run scripts/compare_rdchiral.py
uv run scripts/compare_rdchiral.py --out work/rdchiral_big --parts extract \
    --molecules 50000 --per-template 60 --per-reaction 80 --variants 2
```

The test reactions are generated (no mapped USPTO set is in the
repository): rdchiral's own templates run backwards on the products of its
USPTO-50k test file, the named reactions of `compare_reactions.py` run
forwards on the same molecules, and rewritten copies of both. Default run
(1,680 reactions): extract `same` 1,468, `differ` 0, `both_none` 212
(no change, or more than five unmapped product atoms: rdchiral gives no
template either). retro: all 43 rdchiral test cases give the expected
outcomes; own templates on their products 403 `same`, 5 `differ` (the
runner differences above: 3 polyenes, 2 cyanohydrins), other molecules
1,224 `same`, 0 `differ`. Large run (20,061 reactions): extract `same`
17,441, `differ` 7 (the symmetric fragments above).

The canon part has no oracle (`zchem rxn canon` and `balance` are not
rdchiral features): on the default set `order_dependent_nomaps` and
`balance_differ` are 0. `order_dependent` is 16 of 1,680: reactions with a
stereo mark that only the map numbers make real (a double bond between two
ester groups that differ by their numbers, a 1,4-disubstituted cyclohexane
centre), which the canonical ranking of the whole reaction does not use to
tell the two groups apart, so which of them gets the lower number depends
on the input. `rdkit_differ` (12) counts reactions whose molecules, read
without map numbers, RDKit and zchem write with different marks: the same
kind of marks, which RDKit keeps or drops by other rules.

## Jazzy and kallisto

`src/jazzy.zig` follows the Jazzy package (AstraZeneca, 0.1.3: hydrogen-bond
strengths and the free energy of hydration, Ghiandoni and Caldeweyher, Sci.
Rep. 2023, 13, 4143) and `src/kallisto.zig` the functions of the kallisto
package (1.0.10) it calls: covalent coordination numbers, EEQ partial
charges, the static polarizabilities of the D4 reference systems and Rahm's
van der Waals radii. Both are ports, function by function, with kallisto's
tables generated into `src/kallisto_data.zig`. Jazzy pins RDKit 2024.03.1,
which the comparison therefore uses.

What is the same, quirks included: the charges are those of a neutral
molecule whatever its formal charges (Jazzy passes 0); positions go to
kallisto with the six decimals of RDKit's XYZ block; every atomic value is
rounded to four decimals before the sums and the energies are computed from
the rounded values; the neighbour shells count the atom across a
four-membered ring twice and, in a three-membered ring, the ring partners
as second neighbours and the atom itself as its own third neighbour; lone
pairs are RDKit's outer electrons minus explicit valence minus formal
charge, halved towards zero, and a negative count is an error
(`NegativeLonePairsError`, here `error.NegativeLonePairs`) for the energy
only; kallisto reads the reference charge scaling of an element's
polarizability at the index of the secondary reference system (H2, C6H6,
NH3), not at the element.

### An atom is not its own neighbour

kallisto's `getCoordinationNumbers` skips an atom's own term with
`if i is j`, which Python answers by object identity. Integers up to 256
are shared objects; from 257 on two equal integers out of two `range`
loops are different objects, so every atom with an index of 257 or more is
counted as its own neighbour at distance 0, and its coordination number
comes out 0.98 too high. The charges of the whole molecule and the
polarizability of those atoms follow. zchem never counts an atom as its own
neighbour, so molecules of more than 257 atoms (hydrogens included) differ
from the package as shipped. With `is` replaced by `==` in kallisto's loop
the two agree (`big_atoms`, `big_molecule` of the comparison).

### Rings

The ring term of the apolar energy uses RDKit's `CalcNumRings`. In the
RDKit Jazzy pins that is the size of the symmetrized SSSR; since RDKit
2024.09 it is the number of relevant cycles, which is what zchem counts
(`relevant_cycles.zig`, as for `RingCount` everywhere else). The two are
equal except for macrocycles and cages with several equally long rings:
3 kJ/mol (`gr`) per ring of difference (`rings` in the comparison).

### Conformers

Jazzy's numbers for a SMILES come from the conformer RDKit embeds (ETDG,
seed 11, no minimization). zchem has its own embedder, so `zchem embed
FILE.smi | zchem jazzy` gives other coordinates and, through the EEQ
charges, strengths that differ by a few percent (paracetamol: -53.9 kJ/mol
against Jazzy's -54.2). The comparison gives both sides the same
coordinates.

### Rounding

The EEQ charges come out of two linear solvers (LAPACK there, plain
Gaussian elimination with partial pivoting here) and agree to about 1e-13.
Since Jazzy rounds atomic values to four decimals and multiplies the
rounded strengths by up to 16, a value at a rounding boundary can move an
energy by 0.01 kJ/mol (`rounding` in the comparison).

### Hybridization of hypervalent atoms read from 3D

Not a difference in Jazzy's own route (SMILES, then hydrogens), but one to
know when feeding RDKit a Mol block: RDKit then gives a four-coordinate
sulfur or phosphorus with a lone pair a chirality mark from the
coordinates and calls it `sp3`, where the same atom from SMILES is `sp3d`
("Values of RDKit's atom and bond getters" in `rdkit-differences.md`).
zchem reports `sp3d` either way, as Jazzy's route does.

### Comparison

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_jazzy.py work/ccd_openeye.smi
```

3,000 organic molecules of the CCD (at most 60 heavy atoms and 257 atoms)
embedded as Jazzy embeds them, and six built chains of more than 257
atoms; about fifteen minutes, nearly all of it kallisto's Python loops. Of
the 2,992 RDKit embeds, no atom differs in `eeq`, `alp`, `num_lp`, `sdc`,
`sdx`, `sa` or the hybridization of a heavy atom, and no molecule in a sum
or an energy (`atoms`, `molecule`, `rounding`, `fail_jazzy`, `fail_zchem`
all 0); `rings` is 1, a macrocyclic lactam with a spiro ring that has 10
rings for Jazzy's RDKit and 11 relevant cycles. The six chains agree with
kallisto's loop corrected (`big_atoms`, `big_molecule` 0) and all six
differ from the package as shipped (`big_as_shipped`).
