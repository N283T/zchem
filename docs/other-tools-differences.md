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


## MAP4 (reymond-group/map4)

`src/fingerprint_map4.zig` follows `map4/map4.py` of
[reymond-group/map4](https://github.com/reymond-group/map4) (MIT licence, see
`THIRD_PARTY_NOTICES.md`): for every pair of atoms and every radius 1 and 2,
the shingle is the two environment SMILES (rooted, non-isomeric, sorted as
strings) around the topological distance, and the shingles of a molecule
are a set. No `map4` package is published on PyPI; the only release there
is `mapchiral` 0.0.7 (MAP4C), which MinHashes with RDKit's MHFP encoder.

- **MinHash**: the reference hashes with `tmap.Minhash` (TMAP, seed 42), a
  C++ library that is not part of zchem, and `tmap` does not install from
  PyPI (that name is another package). zchem hashes the shingles with
  RDKit's MHFP MinHash (`fingerprint.mhfp.Encoder`, FNV-1a of the shingle,
  seed 42, 1024 permutations like the reference's default), which is what
  `mapchiral` does. The shingle sets are the reference's; the numbers are
  not TMAP's and cannot be compared with fingerprints made by `map4` itself.
  The test therefore compares the shingles with the reference's
  `MAP4Calculator._calculate` (with `tmap` stubbed out), and the MinHash
  with RDKit's `MHFPEncoder(1024).FromStringArray` of those shingles.
- **Not implemented**: counted shingles (`is_counted`), the folded variant
  (`is_folded`), and MAP4C (`mapchiral`: isomeric SMILES with stereo marks,
  all ordered pairs, the `$R$` labels on chiral centres), which needs the
  stereo writer for fragments that `fingerprint_mhfp_smiles.zig` does not
  have.
- The MHFP limit on ring double-bond directions in rings of eight or more
  atoms applies to the environment SMILES (see `docs/rdkit-differences.md`);
  no molecule of the test set shows it.

### E3FP (keiserlab/e3fp)

Not implemented. The reference was cloned (LGPL-3.0, `keiserlab/e3fp`); the
port of its shell, stereo-quadrant and hashing code is open work.

### Comparison

```bash
uv run scripts/compare_fingerprints_extra.py work/ccd_openeye.smi --limit 10000 --only map4_shingles,map4
```
