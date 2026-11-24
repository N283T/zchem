# Descriptors

zchem computes molecular descriptors at three levels: its own table of the
common ones (`zchem desc`), RDKit's full list of 217 (`desc --rdkit`) and
mordred's descriptors (`zchem mordred`). Drug-likeness rules, QED and the
synthetic accessibility score have commands of their own. Shape descriptors
of a 3D conformer are separate again, because they need coordinates.

All tables are tab-separated with a header line. A value that does not exist
for a molecule is an empty cell.

## Get the common descriptors of a file

`zchem desc` writes one row per molecule: the SMILES, then one column per
descriptor.

```console
$ zchem desc drugs.smi | head -1 | tr '\t' ' ' | cut -c1-100
smiles formula mol_weight exact_mass formal_charge heavy_atoms heteroatoms rings aromatic_rings rota
$ zchem desc drugs.smi | cut -f1,2,3,18,19,20 | head -4
smiles	formula	mol_weight	tpsa	crippen_logp	crippen_mr
CC(=O)Oc1ccccc1C(=O)O	C9H8O4	180.159	63.60	1.3101	44.7103
Cn1cnc2c1c(=O)n(C)c(=O)n2C	C8H10N4O2	194.194	61.82	-1.0293	51.1960
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	C13H18O2	206.285	37.30	3.0732	61.0348
```

The columns are the formula and masses, atom, ring and bond counts,
hydrogen-bond donors and acceptors (both RDKit's `NumHDonors` definition and
the `Lipinski` one), TPSA, Crippen logP and molar refractivity, the ring-kind
counts of RDKit's `Lipinski` module, valence and radical electrons, the
`GraphDescriptors` indices (Balaban J, Bertz CT, Chi, Kappa, Hall-Kier
alpha), QED, Labute ASA and the PEOE, SMR and SlogP VSA bins.

`desc` and `mordred` write the SMILES only: a name after the SMILES on the
input line is not carried into their output (unlike `rules` and `sascore`,
below). Keep the order of the rows if you need to join the table back to
the names.

<!-- zig: examples/zig/descriptors_basic.zig#single -->
```zig
var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer mol.deinit();

const weight = zchem.descriptors.molWeight(&mol);
const donors = zchem.descriptors.hBondDonorCount(&mol);
const tpsa = try zchem.descriptors.tpsa(&mol, .{});
const rings = try zchem.descriptors.ringCount(&mol);
const formula = try zchem.descriptors.formula(allocator, &mol);
defer allocator.free(formula);
```

`descriptors.calcAll` fills a struct with every descriptor of the
`descriptors` module in one call:

<!-- zig: examples/zig/descriptors_basic.zig#calc_all -->
```zig
var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer mol.deinit();

var d = try zchem.descriptors.calcAll(allocator, &mol);
defer d.deinit();
// d.formula, d.mol_weight, d.rotatable_bonds, d.tpsa, d.ring_kinds, ...
```

RDKit equivalent: `Descriptors.MolWt`, `rdMolDescriptors.CalcTPSA`,
`Crippen.MolLogP`, `Lipinski.NumHDonors` and so on. Where zchem and RDKit
disagree (metal complexes, stereocentre counts) see
[rdkit-differences.md](../rdkit-differences.md).

## Logp, QED and the other model-based values

Crippen logP, QED and the SA score use compiled pattern tables. A `Model`
builds them once; reuse it for every molecule.

<!-- zig: examples/zig/descriptors_basic.zig#models -->
```zig
var crippen = try zchem.crippen.Model.init(allocator);
defer crippen.deinit();
var qed_model = try zchem.qed.Model.init(allocator);
defer qed_model.deinit();
var sa = try zchem.sascore.Model.init(allocator);
defer sa.deinit();

var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer mol.deinit();

const logp = (try crippen.calc(allocator, &mol)).logp;
const qed = try qed_model.calc(allocator, &mol, &crippen, zchem.qed.weights_mean);
const sa_score = try sa.calc(allocator, &mol); // null when no score exists
```

`zchem sascore` writes the synthetic accessibility score of Ertl and
Schuffenhauer (1 easy, 10 hard) as RDKit's `sascorer` does; the name after
the SMILES is kept, after a tab:

```console
$ zchem sascore drugs.smi | head -4
smiles	sa_score
CC(=O)Oc1ccccc1C(=O)O	1.580040 aspirin
Cn1cnc2c1c(=O)n(C)c(=O)n2C	2.297982 caffeine
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	2.191755 ibuprofen
```

RDKit equivalent: `Crippen.MolLogP`, `QED.qed`, `sascorer.calculateScore`
(from `Contrib`).

## Check drug-likeness rules

`zchem rules` evaluates Lipinski, Veber, Ghose, Egan, Muegge, lead-like and
the rule of three. Each cell is `pass` or `fail:` and the failed criteria.
Lipinski allows one violation.

```console
$ zchem rules drugs.smi | head -4
smiles	lipinski	veber	ghose	egan	muegge	lead_like	rule_of_three
CC(=O)Oc1ccccc1C(=O)O	pass	pass	pass	pass	fail:mol_weight	fail:mol_weight	pass aspirin
Cn1cnc2c1c(=O)n(C)c(=O)n2C	pass	pass	fail:logp	pass	fail:mol_weight	fail:mol_weight	pass caffeine
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	pass	pass	pass	pass	pass	fail:mol_weight	fail:logp,rotatable_bonds ibuprofen
```

<!-- zig: examples/zig/descriptors_basic.zig#rules -->
```zig
var crippen = try zchem.crippen.Model.init(allocator);
defer crippen.deinit();

var mol = try zchem.parseSmiles(allocator, "Cn1cnc2c1c(=O)n(C)c(=O)n2C", .{});
defer mol.deinit();

const report = try zchem.rules.check(allocator, &crippen, &mol);
const lipinski = report.get(.lipinski);
const ghose = report.get(.ghose);
```

## RDKit's 217 descriptors

`desc --rdkit` writes every descriptor of `Descriptors.CalcMolDescriptors`
under RDKit's names and in RDKit's order (`fr_*` group counts, E-state,
BCUT2D, Ipc, SPS, the VSA families, ...). NaN is an empty cell.

```console
$ zchem desc --rdkit drugs.smi | head -1 | cut -f1-8 | tr '\t' ' '
smiles MaxAbsEStateIndex MaxEStateIndex MinAbsEStateIndex MinEStateIndex qed SPS MolWt
$ zchem desc --rdkit drugs.smi | head -1 | tr '\t' '\n' | awk 'END{print NR}'
218
```

<!-- zig: examples/zig/descriptors_lists.zig#rdkit -->
```zig
var calculator = try zchem.rdkit_descriptors.Calculator.init(allocator);
defer calculator.deinit();

var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer mol.deinit();

// One value per entry of `names`, in RDKit's order; NaN where RDKit has
// none.
const values = try calculator.calcAll(allocator, &mol);
defer allocator.free(values);
const mol_wt = values[zchem.rdkit_descriptors.indexOf("MolWt").?];
```

(The count includes the SMILES column.) RDKit equivalent:
`Descriptors.CalcMolDescriptors(mol)`.

## mordred's descriptors

`zchem mordred` computes the 1,613 2D descriptors of mordred's
`Calculator(descriptors, ignore_3D=True)` under mordred's names and in its
order. A descriptor mordred reports as missing is an empty cell.

```console
$ zchem mordred --names | awk 'END{print NR}'
1613
$ zchem mordred --names | head -3
ABC
ABCGG
nAcid
$ zchem mordred drugs.smi | cut -f1,2,3 | head -3
smiles	ABC	ABCGG
CC(=O)Oc1ccccc1C(=O)O	9.549067125350073	9.039192285773227
Cn1cnc2c1c(=O)n(C)c(=O)n2C	10.87046991486494	10.470730443245849
```

<!-- zig: examples/zig/descriptors_lists.zig#mordred -->
```zig
var calculator = try zchem.mordred.Calculator.init(allocator);
defer calculator.deinit();

var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer mol.deinit();

// A Value is a number or `.missing` with the reason mordred has none.
const values = try calculator.calcAll(allocator, &mol);
defer allocator.free(values);
const n_atoms = values[zchem.mordred.indexOf("nAtom").?];
```

`--3d` reads an SD file whose records have 3D coordinates and hydrogen atoms
and adds the 213 3D descriptors (CPSA, GeometricalIndex, GravitationalIndex,
MoRSE, MomentOfInertia, PBF); the record name is appended as a last column.
The header line has no name for that column, so a data row has one field more
than the header (1,828 against 1,827 here: the SMILES, 1,613 + 213
descriptors and the name).

```console
$ zchem mordred --3d descriptors_conf.sdf | awk -F'\t' '{print NF}'
1827
1828
1828
$ zchem mordred --3d descriptors_conf.sdf | awk -F'\t' 'NR==2{print $1, $NF}'
CC(=O)Oc1ccccc1C(=O)O aspirin
```

Calling `Calculator.calcAll3D` in Zig takes a molecule with coordinates.
mordred's 1,613 descriptors agree with mordredcommunity on a random sample of
10,000 CCD molecules apart from three groups listed, with the reproducible
command, in [mordred-differences.md](../mordred-differences.md) and in the
README's validation section.

## 3D shape descriptors

`zchem desc3d` reads an SD file with coordinates (hydrogens count when they
are atoms) and writes RDKit's shape descriptors: PMI1-3, NPR1-2, radius of
gyration, inertial shape factor, eccentricity, asphericity, spherocity index
and PBF. `--no-masses` weighs every atom 1. Make the conformers with
[`zchem embed`](three-d.md).

```console
$ zchem desc3d descriptors_conf.sdf
PMI1	PMI2	PMI3	NPR1	NPR2	RadiusOfGyration	InertialShapeFactor	Eccentricity	Asphericity	SpherocityIndex	PBF	name
470.58947873	767.41098258	1195.72416712	0.39356023	0.64179600	2.59891897	0.00136381	0.91929883	0.26924647	0.04796465	0.22807433	aspirin
15.15568054	53.61649101	60.65850220	0.24985253	0.88390727	1.18522067	0.05832185	0.96828390	0.42971184	0.49664801	0.49113323	ethanol
```

<!-- zig: examples/zig/descriptors_lists.zig#three_d -->
```zig
var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer mol.deinit();

// A new molecule with explicit hydrogens and coordinates.
var conformer = try zchem.embed.embed(allocator, &mol, .{ .seed = 42 });
defer conformer.deinit();

const d = try zchem.descriptors3d.compute(&conformer, .{});
// d.pmi1, d.npr1, d.radius_of_gyration, d.pbf, ...
```

RDKit equivalent: `Descriptors3D.CalcMolDescriptors3D`.

## Many molecules at once

The line commands take `--threads N` (0 for one per core); the output is
identical for any thread count. See [parallel processing](parallel-and-performance.md).
