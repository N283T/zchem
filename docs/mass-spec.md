# Formulas and mass spectrometry

A small toolkit that does not depend on a molecular graph (except for
`Formula.fromMol`): molecular formulas, isotope patterns, adducts and formula
generation from an accurate mass. This is not an RDKit feature; RDKit has
`CalcExactMolWt` and `CalcMolFormula`, and the rest is what `molmass`,
IsoSpec and the Kind and Fiehn filters provide in Python. The modules are
`zchem.formula`, `zchem.isotope_pattern`, `zchem.adduct` and
`zchem.formula_search`; the command line is `zchem formula`, `isotopes`,
`adducts` and `formula-search` (`zchem formula --help`). Checks against other
programs are in `scripts/compare_ms.py`.

## Conventions

- **Monoisotopic mass** is the sum of the exact masses of the most abundant
  isotope of every element (`element.commonIsotopeMass`; for an element
  without a natural isotope, the one RDKit's table names), or of the named
  isotope for `[13C]` and `D`. It is corrected for the charge: an ion of
  charge z has z electrons fewer, so its mass is the atoms' mass minus
  z times the electron mass (0.00054857990946 u, CODATA 2018 as in
  `descriptors.zig`). `[M+H]+` is therefore M plus 1.00727646688. The same
  rule applies to every m/z: `(mass - z*me) / |z|`.
- **Average mass** is the sum of the standard atomic weights of
  `element_data.zig` (RDKit's, three decimals: C 12.011, H 1.008), the value
  of `descriptors.molWeight`. `Formula.isotopicAverageMass` computes it from
  the isotope abundances instead (C 12.0107). The charge does not change it.
- **Nominal mass** is the sum of the mass numbers of the most abundant
  isotopes; **mass defect** is monoisotopic minus nominal.
- **RDBE** is 1 + sum n(v - 2)/2 with v = 1 for H, the halogens and alkali
  metals, 2 for O, S, Se, Te and the alkaline earth and zinc group metals, 3
  for N, P, As, Sb, Bi, B, Al, Ga and In, 4 for C, Si, Ge, Sn and Pb. A
  formula with any other element has no RDBE. The charge is not considered,
  so the RDBE of an even-electron ion made by adding a proton has a
  half-integer RDBE.
- **Hill order** is carbon, hydrogen, then the other elements alphabetically;
  without carbon everything is alphabetical (`ClH`, `H2O`, `H4N+`). This
  differs from RDKit's `CalcMolFormula`, which puts hydrogen second even
  without carbon (`H4N+` is the same, `ClH` is RDKit's `HCl`). Isotopes
  are written as `[13C]` after the natural entry of the element, the charge
  as `+`, `-`, `+2`, `-2`.
- Formula text: `C6H12O6`, groups with `()`, `[]` or `{}` and a count,
  hydrates with `.`, `*` or the middle dot (`CuSO4.5H2O`, the coefficient
  multiplies the part), isotopes as `[13C]6`, `D` and `T`, and the charge as
  `+`, `-`, `2+`, `+2`, `^2-` or after a space (`SO4 2-`). Digits directly
  after a symbol are a count, so `SO42-` is S, O42 and a charge of 1-; write
  `SO4 2-` or `SO4-2`.
- Brackets nest at most `formula.max_nesting` (256) deep
  (`error.NestingTooDeep`).
- On the command line a text that holds `=#@/\%:` is read as SMILES,
  anything else as a formula, with SMILES as the fall-back; `CCO` is the
  formula C2O (use `--smiles`).

## Isotope patterns

`isotope_pattern.calculate` builds the exact fine structure: for each element
the multinomial distribution of its isotopes (the counts are enumerated with
the probability of the partial assignment as a bound), then the elements are
combined by convolution, smallest list first. A term with probability below
`min_probability` (default 1e-12) is dropped as soon as it appears; a
product only gets smaller, so no peak above the threshold is lost. Peaks
whose masses differ by less than 1e-8 are merged. The fine structure of a
large molecule is huge (millions of peaks for a protein at the default);
`max_fine_peaks` stops that with `error.TooManyPeaks`, and a larger
`min_probability` is the remedy. An element with several natural isotopes
may have at most `max_element_atoms` (1,000,000) atoms, `error.TooManyAtoms`
otherwise (the enumeration keeps a table of ln k! up to the count).

A **centroided** pattern merges what a spectrometer cannot separate: with
`resolution` R (or a fixed `bin_width`), starting from the most intense peak
each peak absorbs the unassigned peaks within half the FWHM (m/z over R) and
sits at their intensity-weighted mean. The result does not depend on the
order of the input. `min_abundance` and `max_peaks` apply afterwards;
intensities are relative to the base peak, or sum to 1 (`normalize`). The
output is sorted by m/z and deterministic.

## Adducts

`[nM+X-Y]z`: the terms are neutral atoms or molecules added or removed, the
charge z is how many electrons are lost, so the ion's formula is
n copies of M plus X minus Y with charge z, and its m/z is
`ion.monoisotopicMass() / |z|`. `neutralMass` is the inverse. Names ACN,
MeOH, EtOH, IPA, DMSO, FA, HAc and TFA stand for the molecules. A removal of
more atoms than M has fails (`error.NegativeCount`); `zchem adducts` leaves
such adducts out. The default tables (`adduct.defaultAdducts`) hold the
usual electrospray adducts of both polarities.

## Formula generation

`formula_search.search` lists the formulas over given ranges
(`C0-50H0-100N0-10O0-20`, default CHNOPS, `--halogens` adds F, Cl, Br, I)
within a ppm tolerance of a neutral monoisotopic mass. The search is depth
first over the element counts, heaviest element first, and prunes a branch
when the smallest or largest mass the remaining elements can add makes the
target unreachable; the lightest element (hydrogen) is solved at the leaf, so
the cost is that of the heavy elements' combinations. It is bounded by
`max_candidates` (formulas kept) and `max_nodes`; `Result.truncated` says
a bound was hit. Results are sorted by absolute error.

Optional filters after Kind and Fiehn (BMC Bioinformatics 8, 105, 2007; the
element ratio limits are their Table 2 and the multiple element counts their
Table 3): RDBE range, the Lewis rule (even sum of valences), the Senior rule
(sum of valences at least twice the largest valence and twice the number of
atoms minus one), the H/C, F/C, Cl/C, Br/C, N/C, O/C, P/C, S/C and Si/C
ratios (common or extended range) and the NOPS count restrictions. Not
implemented: the heuristic HNOPS probability check (rule 6) and the TMS
check (rule 7). A measured pattern scores candidates by cosine similarity
with the calculated pattern (rule 3, simplified: peaks are matched to the
nearest unused observed peak within a tolerance; no intensity error model).

## Data

`src/element_data.zig` is generated by `scripts/gen_elements.py` from RDKit's
`Code/GraphMol/atomic_data.cpp`. Its isotope table (exact masses and natural
abundances in percent) is NIST's "Atomic Weights and Isotopic Compositions
with Relative Atomic Masses" (J. S. Coursey et al.), a US government work in
the public domain, as copied into RDKit (BSD 3-clause); the masses are those
of the 2003 mass evaluation, so they differ from current ones in the eighth
digit or so (N-14 is 14.003074, AME2020 has 14.0030740048), see
`THIRD_PARTY_NOTICES.md`. The abundances of every element with stable
isotopes (and Th, Pa, U) sum to 100 percent, which a unit test checks.
`scripts/compare_ms.py` reports the differences from molmass's table.

## Validation

`uv run scripts/compare_ms.py` (needs `zig build -Doptimize=ReleaseSafe`,
`work/ccd_openeye.smi`): formulas and masses of the ordinary organic
molecules of that file against RDKit; random isotope patterns against
IsoSpecPy (fed zchem's table, so what is compared is the algorithm) and the
nominal spectrum of molmass; adduct m/z against a hand computation and
molmass; formula search against the true formula of random formulas and a
brute force enumeration. Results of the last run (RDKit 2026.09.2, molmass
2026.11.1, IsoSpecPy): 48,338 organic molecules, formulas identical, monoisotopic
mass within 4.7e-9 and average mass within 4.0e-9 of RDKit (the residue is the
isotope masses: RDKit's current table has more digits than the 2003 values
copied into `element_data.zig`); 2,000 random patterns (504k peaks at 1e-9
pruning) within 4.9e-9 in m/z and 5e-9 in intensity of IsoSpec with the same
table, the 0.5 centroids within 2e-8; against molmass's nominal spectrum 6e-4
in m/z and 4e-3 in relative intensity, which is the data: its table differs from
ours by up to 4.6e-5 u in an isotope mass (120Te) and 5.4e-3 in an abundance
(64Zn); 223 adduct ions within 4e-9 of the hand computation and 5e-7 of molmass;
500/500 true formulas found at 5 ppm (125 of them from the m/z of an adduct) and
60/60 brute force sets equal.
