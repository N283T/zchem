# Property models

Published scores and rules that need only a molecule's descriptors and
public parameters: natural-product likeness, aqueous solubility, structural
complexity, ligand efficiency and the Pfizer and GSK rules. They complement
the [descriptors](descriptors.md) and the rule-of-five style filters
(`zchem rules`). None of these has an RDKit function except as a contributed
script (`NP_Score`, `SpacialScore`); the models, their citations and what was
left out are listed in [docs/property-models.md](../property-models.md).

All of these commands read one SMILES per line, write a header line, and end
each row with the `name` column. A line that cannot be read gives empty
values, a message on standard error and exit status 2.

## Natural-product likeness

`zchem npscore` writes the score of Ertl, Roggo and Schuffenhauer (about -5
to 5, higher is more natural-product-like) and a confidence: the fraction of
the molecule's Morgan environments that the model contains. Read the
confidence for metal complexes and very small molecules.

```console
$ zchem npscore drugs.smi | head -5
smiles	np_score	np_confidence	name
CC(=O)Oc1ccccc1C(=O)O	0.121798	0.960000	aspirin
Cn1cnc2c1c(=O)n(C)c(=O)n2C	-1.086589	1.000000	caffeine
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	0.137235	1.000000	ibuprofen
CC(=O)Nc1ccc(O)cc1	-0.642078	1.000000	paracetamol
```

<!-- zig: examples/zig/models_basic.zig#npscore -->
```zig
// The model is a table of 266,104 environments built into the library;
// build it once and score many molecules.
var model = try zchem.npscore.Model.init(allocator);
defer model.deinit();

var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer mol.deinit();

// null for a molecule without atoms. confidence is the fraction of the
// molecule's environments the model knows.
const result = (try model.scoreMolWithConfidence(allocator, &mol)).?;
```

## Solubility

`zchem esol` is Delaney's ESOL logS with Wildman-Crippen logP. With
`--mp-column N` it adds the general solubility equation of Jain and
Yalkowsky, using the melting point in degrees Celsius from column N of a
tab-separated file whose first column is the SMILES. The file must not have a
header line (it would be read as a SMILES and reported).

```console
$ zchem esol drugs.smi | head -4
smiles	esol_logs	name
CC(=O)Oc1ccccc1C(=O)O	-1.991887	aspirin
Cn1cnc2c1c(=O)n(C)c(=O)n2C	-0.871258	caffeine
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	-3.087083	ibuprofen
$ zchem esol --mp-column 3 activity.tsv
smiles	esol_logs	gse_logs	name
CC(=O)Oc1ccccc1C(=O)O	-1.991887	-1.910100	6.2	135
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	-3.087083	-3.083200	5.5	76
CC(=O)Nc1ccc(O)cc1	-1.965737	-2.290600	4.8	169
c1ccccc1	-2.126865	-1.186600	3.0	6
```

Note that for a file with more than two columns the text after the SMILES
(here the activity and melting point) comes back as the `name`.

<!-- zig: examples/zig/models_basic.zig#esol -->
```zig
var crippen = try zchem.crippen.Model.init(allocator);
defer crippen.deinit();

var mol = try zchem.parseSmiles(allocator, "CC(=O)Oc1ccccc1C(=O)O", .{});
defer mol.deinit();

const logs = try zchem.property_models.esolMol(allocator, &crippen, &mol);

// The general solubility equation takes a logP and a melting point in
// degrees Celsius.
const gse = zchem.property_models.generalSolubility(1.31, 135);

// Boettcher complexity; null where it is undefined (methane, metals).
const complexity = try zchem.bottcher.complexity(allocator, &mol);

const flat = try zchem.property_models.flatness(allocator, &mol);
```

## Complexity and flatness

`zchem complexity` writes Bertz CT, Boettcher complexity (empty where it is
undefined: methane, metals), the spacial score SPS, Fsp3, the number of
aromatic rings, the aromatic atom proportion and the number of tetrahedral
stereocentres.

```console
$ zchem complexity drugs.smi | cut -f1,2,3,4,5,9 | head -5
smiles	bertz_ct	bottcher	sps	fsp3	name
CC(=O)Oc1ccccc1C(=O)O	343.222868	148.529325	9.307692	0.111111	aspirin
Cn1cnc2c1c(=O)n(C)c(=O)n2C	616.528592	246.631293	11.071429	0.375000	caffeine
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	324.894119	105.359400	12.800000	0.461538	ibuprofen
CC(=O)Nc1ccc(O)cc1	253.299498	109.967412	9.181818	0.125000	paracetamol
```

The code is `zchem.bottcher.complexity`, `zchem.spacial_score.spacialScore`
and `zchem.property_models.flatness`, shown in the excerpt above.

## Ligand efficiency

`zchem efficiency --pic50-column N` takes the activity (pIC50, pKi or pKd)
from column N and writes the heavy atom count, molecular weight, TPSA,
Crippen logP, the activity, LE (kcal/mol per heavy atom), LLE (LipE), BEI
and SEI. `--header` treats the first line as column names and extends it.
The metrics belong to one target and one assay type; they are not comparable
across them.

```console
$ zchem efficiency --pic50-column 2 activity.tsv | cut -f1-3,6-10
smiles	heavy_atoms	mol_weight	p_activity	le	lle	bei	sei
CC(=O)Oc1ccccc1C(=O)O	13	180.159000	6.200000	0.654678	4.889900	34.414045	9.748428
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	15	206.285000	5.500000	0.503328	2.426800	26.662142	14.745308
CC(=O)Nc1ccc(O)cc1	11	151.165000	4.800000	0.599002	3.449400	31.753382	9.730387
c1ccccc1	6	78.114000	3.000000	0.686356	1.313400	38.405407	
```

<!-- zig: examples/zig/models_basic.zig#efficiency -->
```zig
// Metrics of one activity (pIC50, pKi or pKd) and a molecule's size.
const le = zchem.property_models.ligandEfficiency(6.2, 13); // heavy atoms
const lle = zchem.property_models.lipophilicEfficiency(6.2, 1.31); // logP
const bei = zchem.property_models.bindingEfficiencyIndex(6.2, 180.159); // MW
const sei = zchem.property_models.surfaceEfficiencyIndex(6.2, 63.6); // TPSA
```

## More rules

`zchem rules` writes the verdict of seven rules (Lipinski, Veber, Ghose,
Egan, Muegge, lead-like, rule of three). `rules --all` adds the Pfizer 3/75
rule (fails for logP above 3 together with TPSA below 75) and the GSK 4/400
rule (molecular weight up to 400 and logP up to 4). Both use Crippen logP
where the papers used ClogP, and both are population guidelines, not filters
for single compounds.

```console
$ zchem rules --all drugs.smi | cut -f1,9,10,11 | head -4
smiles	pfizer_3_75	gsk_4_400	name
CC(=O)Oc1ccccc1C(=O)O	pass	pass	aspirin
Cn1cnc2c1c(=O)n(C)c(=O)n2C	pass	pass	caffeine
CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O	fail:logp,tpsa	pass	ibuprofen
```

<!-- zig: examples/zig/models_basic.zig#rules -->
```zig
var crippen = try zchem.crippen.Model.init(allocator);
defer crippen.deinit();
var mol = try zchem.parseSmiles(allocator, "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O", .{});
defer mol.deinit();

// Every rule at once: lipinski, veber, ghose, egan, muegge, lead_like and
// rule_of_three.
const report = try zchem.rules.check(allocator, &crippen, &mol);
const lead_like = report.get(.lead_like);

// The Pfizer 3/75 and GSK 4/400 rules take the same properties.
const pfizer = zchem.rules.evaluateExtended(.pfizer_3_75, report.properties);
```

## Library only

CNS MPO (`property_models.cnsMpo`) and the BBB score (`bbbScore`) have no
command: zchem has no logD or pKa model, so the caller supplies those inputs.
`zchem sascore` and QED are in [Descriptors](descriptors.md).
