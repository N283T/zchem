# Mass spectrometry

Four commands work on molecular formulas rather than on a molecular graph:
`formula` (masses, RDBE, composition), `isotopes` (isotope patterns),
`adducts` (the ions an electrospray source makes) and `formula-search` (which
formulas fit an accurate mass). RDKit has `CalcExactMolWt` and
`CalcMolFormula` but none of the rest; the conventions (electron mass, Hill
order, how adducts are written) are in [docs/mass-spec.md](../mass-spec.md).

An input is a formula (`C6H12O6`, `Ca(OH)2`, `CuSO4.5H2O`, `[13C]6H12O6`,
`D2O`, `[Fe(CN)6]3-`) or a SMILES string. A text that holds any of
`= # @ / \ % :` is read as SMILES, anything else as a formula, with SMILES as
the fall-back; `CCO` is therefore the formula C2O, and `--smiles` or
`--formula` says which you mean. Without arguments the commands read lines from
standard input.

## Masses of a formula or a molecule

```console
$ zchem formula C6H12O6 CuSO4.5H2O
input	formula	monoisotopic_mass	average_mass	nominal_mass	mass_defect	rdbe	charge
C6H12O6	C6H12O6	180.06338810	180.15600000	180	0.06338810	1.0	0
CuSO4.5H2O	CuH10O9S	248.93415040	249.68400000	249	-0.06584960	-	0
$ zchem formula --smiles 'CC(=O)Oc1ccccc1C(=O)O' --composition
input	formula	monoisotopic_mass	average_mass	nominal_mass	mass_defect	rdbe	charge	composition
CC(=O)Oc1ccccc1C(=O)O	C9H8O4	180.04225874	180.15900000	180	0.04225874	6.0	0	H=4.4760;C=60.0020;O=35.5220
```

The formula is in Hill order. The RDBE is `-` for a formula with an element
that has no valence rule (copper here). An ion's mass is corrected for the
electrons it has gained or lost:

```console
$ zchem formula 'C2H3O2-' '[Fe(CN)6]3-' | cut -f1-3,8
input	formula	monoisotopic_mass	charge
C2H3O2-	C2H3O2-	59.01385292	-1
[Fe(CN)6]3-	C6FeN6-3	211.95502724	-3
```

In Zig the same numbers come from `zchem.formula.Formula`, which is also built
from a molecule with `fromMol`:

<!-- zig: examples/zig/ms_formula.zig#formula -->
```zig
var f = try zchem.formula.Formula.parse(allocator, "C6H12O6");
defer f.deinit();

const mono = f.monoisotopicMass(); // 180.0634
const nominal = f.nominalMass(); // 180
const rdbe = f.rdbe(); // null for an element without a valence rule
const hill = try f.toString(allocator); // "C6H12O6"
defer allocator.free(hill);

// The formula of a molecule, hydrogens included.
var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer mol.deinit();
var aspirin = try zchem.formula.Formula.fromMol(allocator, &mol);
defer aspirin.deinit();
```

## Isotope patterns

`isotopes` writes the pattern of one formula as m/z and intensity, relative
to the base peak. Without options it is the exact fine structure (every
isotopic combination above `--min-probability`); `--resolution R` merges peaks
closer than half the FWHM (m/z over R), as an instrument would, and
`--bin-width W` merges within a fixed distance.

```console
$ zchem isotopes C6H12O6 --resolution 10000 --min-abundance 0.001
mz	intensity
180.06338810	1.00000000
181.06683051	0.06856008
182.06800674	0.01432875
$ zchem isotopes Br2
mz	intensity
157.83667420	0.51399310
159.83462770	1.00000000
161.83258120	0.48638785
```

`--adduct` shows the pattern of an ion of the molecule and `--charge`
overrides the charge. `--normalize sum` scales the intensities to sum 1.

<!-- zig: examples/zig/ms_formula.zig#isotopes -->
```zig
var f = try zchem.formula.Formula.parse(allocator, "C6H12O6");
defer f.deinit();

// Peaks closer than half the FWHM (m/z over the resolution) merge.
var pattern = try zchem.isotope_pattern.calculate(allocator, &f, .{
    .resolution = 10000,
    .min_abundance = 0.001,
});
defer pattern.deinit();
// pattern.peaks is sorted by m/z; intensities are relative to the
// base peak.
const first = pattern.peaks[0];
```

The fine structure of a large molecule is huge; `max_fine_peaks` makes the
call fail with `error.TooManyPeaks` instead, and a larger `min_probability`
is the remedy.

## Adducts

`adducts` lists the common electrospray ions of a molecule: `--mode pos` (the
default) or `--mode neg`. An adduct is written `[nM+X-Y]z` as in the
literature.

```console
$ zchem adducts C6H12O6 | head -6
input	adduct	ion_formula	charge	mz
C6H12O6	[M+H]+	C6H13O6+	1	181.07066456
C6H12O6	[M+Na]+	C6H12NaO6+	1	203.05260880
C6H12O6	[M+NH4]+	C6H16NO6+	1	198.09721365
C6H12O6	[M+K]+	C6H12KO6+	1	219.02654620
C6H12O6	[M+H-H2O]+	C6H11O5+	1	163.06009987
$ zchem adducts --mode neg C6H12O6 | head -4
input	adduct	ion_formula	charge	mz
C6H12O6	[M-H]-	C6H11O6-	-1	179.05611165
C6H12O6	[M+Cl]-	C6H12ClO6-	-1	215.03278936
C6H12O6	[M+HCOO]-	C7H13O8-	-1	225.06159096
```

<!-- zig: examples/zig/ms_formula.zig#adduct -->
```zig
var f = try zchem.formula.Formula.parse(allocator, "C6H12O6");
defer f.deinit();

var proton = try zchem.adduct.Adduct.parse(allocator, "[M+H]+");
defer proton.deinit();
const mz = try proton.mz(&f); // 181.0707

// The inverse: the neutral mass behind an observed m/z.
const neutral = proton.neutralMass(181.0707);

// The names of the default tables, for either mode.
const names = zchem.adduct.defaultAdducts(.positive);
```

## Which formulas fit a mass

`formula-search` lists the formulas within `--ppm` (default 5) of a
monoisotopic mass, best first, over element ranges (`--elements
"C0-50H0-100N0-10O0-20"`; the default is CHNOPS, `--halogens` adds F, Cl, Br
and I). With `--adduct` the mass is an observed m/z of that ion. `--rules`
applies all seven golden rules of Kind and Fiehn; the single filters are
`--rdbe-min`, `--rdbe-max`, `--lewis`, `--senior`, `--ratios` and
`--multiple-counts`.

```console
$ zchem formula-search --mass 180.0634 --ppm 2 --limit 4 2>&1
zchem formula-search: 6 formulas, 4 shown
formula	mass	error_ppm	rdbe
C6H12O6	180.06338810	-0.066	1.0
C5H6N7O	180.06338281	-0.095	6.5
CH17N4PS2	180.06322517	-0.971	-4.0
H23O2P3S	180.06316087	-1.328	-9.0
$ zchem formula-search --mass 180.0634 --ppm 2 --rules 2>&1
formula	mass	error_ppm	rdbe
C6H12O6	180.06338810	-0.066	1.0
$ zchem formula-search --mass 181.0707 --adduct '[M+H]+' --ppm 2 --rules 2>&1
formula	mass	error_ppm	rdbe
C6H12O6	180.06338810	-0.197	1.0
```

A measured isotope pattern ranks the candidates that remain: `--pattern
"MZ:INT,MZ:INT,..."` scores each formula by the cosine similarity of its
calculated pattern to the observed one, and `--sort score` puts the best
match first.

```console
$ zchem formula-search --mass 180.0634 --ppm 5 --rules --pattern '180.0634:100,181.0668:6.9,182.0680:1.4' --sort score 2>&1
formula	mass	error_ppm	rdbe	score
C6H12O6	180.06338810	-0.066	1.0	1.0000
C7H16OS2	180.06425713	4.760	0.0	0.9968
```

<!-- zig: examples/zig/ms_formula.zig#search -->
```zig
// Within 2 ppm of 180.0634, CHNOPS, the seven golden rules.
var result = try zchem.formula_search.search(allocator, 180.0634, 2, .{
    .rules = zchem.formula_search.Rules.all,
    .max_results = 10,
});
defer result.deinit();

const best = result.candidates[0]; // best first (smallest error)
const best_text = try best.formula.toString(allocator);
defer allocator.free(best_text);
```

`result.truncated` says the search stopped at `max_candidates` or `max_nodes`
and the list is not complete. Without rules a mass of a few hundred u has a
very large number of formulas; the rules exist for that.

Checks against other programs and the places where zchem differs are in
[docs/mass-spec.md](../mass-spec.md).
