# RDKit to zchem

Where RDKit has a function, this table gives the zchem API (in the `zchem`
module; a dotted name is a namespace in `src/root.zig`) and the command line.
"same" means zchem's result is meant to be RDKit's and is compared with it
(see the validation section of the [README](../../README.md#validation)); where
the two differ on purpose, [docs/rdkit-differences.md](../rdkit-differences.md)
says how. A dash means there is none. Names are for Zig; Python and C cover a
part of this ([bindings](bindings.md)).

Two habits differ from RDKit. Zig has no garbage collector, so a molecule is
freed with `mol.deinit()`. And a model that is expensive to build (pattern
tables) is an explicit object (`Model`, `Generator`, `Calculator`) that you
make once with `init` and pass to each call.

## Reading and writing

| RDKit | zchem API | CLI | Page |
|---|---|---|---|
| `Chem.MolFromSmiles` | `parseSmiles` | any command that reads SMILES | [reading](reading-and-writing.md) |
| `Chem.MolToSmiles` | `writeSmiles` | `canon` | [canonical](canonical-smiles-and-stereo.md) |
| `Chem.MolToCXSmiles` | `writeSmiles(.{ .cx = true })` | `canon --cx` | [reading](reading-and-writing.md#smiles-and-cxsmiles) |
| `MolToSmiles(doRandom=True)` | `WriteOptions.shuffle_seed` | `canon --shuffle SEED` | [canonical](canonical-smiles-and-stereo.md) |
| `Chem.MolFragmentToSmiles` | `WriteOptions.atoms`, `.bonds` | `canon --atoms-field` | |
| `_smilesAtomOutputOrder` | `writeSmilesWithOrder` | `canon --atom-order` | |
| `Chem.MolFromSmarts`, `MolToSmarts` | `parseSmarts`, `molToSmarts`, `writeSmarts` | `smarts` | [search](substructure-search.md) |
| `Chem.MolFromMolBlock`, `MolToMolBlock` | `parseMolfile`, `writeMolfile` | `convert` | [reading](reading-and-writing.md#mol-and-sd-files) |
| `SDMolSupplier`, `SDWriter` | `SdfReader`, `SdfWriter` | `convert` | [reading](reading-and-writing.md#mol-and-sd-files) |
| `MolFromXYZBlock`, `rdDetermineBonds` | `xyz.parse`, `determine_bonds` | `convert --charge N` | [reading](reading-and-writing.md#xyz-mol2-and-pdb) |
| `MolFromMol2Block`, `MolFromPDBBlock` | `mol2.parse`, `pdb.parse` | `convert` | [reading](reading-and-writing.md#xyz-mol2-and-pdb) |
| `rdMolInterchange.MolsToJSON` | `json.Writer`, `json.parse` | `convert --out json` | [reading](reading-and-writing.md#json) |
| `MolToInchi`, `MolToInchiKey`, `MolFromInchi` | `inchi.fromMol`, `inchi.keyFromMol`, `inchi.toMol` (needs `-Dinchi`) | `inchi [--key]` | [reading](reading-and-writing.md#inchi) |
| `Chem.SanitizeMol` | `sanitize_mod.sanitize` (done by the readers) | `canon --no-sanitize` skips it | |
| `Chem.AddHs`, `RemoveHs` | `hydrogens.addHs`, `hydrogens.removeHs` | `addhs` (on coordinates) | [3D](three-d.md) |
| selfies, deepsmiles packages | `selfies.*`, `deepsmiles.*` | `selfies`, `deepsmiles` | [reading](reading-and-writing.md#selfies-and-deepsmiles) |

## Stereo

| RDKit | zchem API | CLI |
|---|---|---|
| `rdCIPLabeler.AssignCIPLabels` | `cip.assign` | `cip` |
| `FindMolChiralCenters` | `descriptors.stereocenterCount`, `unspecifiedStereocenterCount` | `desc` |
| `mol.GetStereoGroups()` | `mol.stereo_groups` | `canon --cx` |
| `EnumerateStereoisomers` | `stereoisomers.enumerate` | `stereoisomers` |
| `ResonanceMolSupplier` | `resonance.enumerate` | `resonance` |
| `MolFromSmiles` of RDKit-written SMILES | `ParseOptions.smiles_dialect = .rdkit` | `--smiles-dialect rdkit` |

## Search

| RDKit | zchem API | CLI |
|---|---|---|
| `HasSubstructMatch` | `hasSubstructMatch` | `match` |
| `GetSubstructMatch(es)` | `getSubstructMatch`, `getSubstructMatches` | `match --count` |
| `len(GetSubstructMatches(...))` | `countSubstructMatches` | `match --count` |
| molecule as query | `queryFromMol` | |
| `AdjustQueryProperties` | `query_adjust.adjust` | `smarts --adjust` |
| `TautomerQuery` | `tautomer_query.TautomerQuery` | `match --tautomer` |
| `rdFMCS.FindMCS` | `mcs.findMcs` | `mcs` |
| `FilterCatalog` | `filter_catalog` | `filter` |
| `ChemicalFeatures` factory | `features.Factory` | `features` |
| `rdAbbreviations` | `abbreviations.condense` | `abbreviate` |

## Descriptors

| RDKit | zchem API | CLI |
|---|---|---|
| `Descriptors.MolWt`, `ExactMolWt`, `TPSA`, ... | `descriptors.*` | `desc` |
| `Descriptors.CalcMolDescriptors` | `rdkit_descriptors.Calculator` | `desc --rdkit` |
| `Crippen.MolLogP`, `MolMR` | `crippen.Model` | `desc` |
| `QED.qed` | `qed.Model` | `desc` |
| `GraphDescriptors` | `topological` | `desc` |
| `MolSurf` (Labute ASA, VSA) | `surface` | `desc` |
| `rdMolDescriptors.BCUT2D` | `bcut.calc` | `desc --rdkit` |
| `rdMolDescriptors.CalcSpacialScore` | `spacial_score.spacialScore` | `desc --rdkit` |
| `Descriptors3D`, `CalcPMI1`, ... | `descriptors3d.compute` | `desc3d` |
| mordred (`mordredcommunity`) | `mordred.Calculator` | `mordred [--3d]` |
| `sascorer.calculateScore` (Contrib) | `sascore.Model` | `sascore` |
| `Lipinski` rule checks | `rules.check` | `rules` |

## Fingerprints and similarity

| RDKit | zchem API | CLI |
|---|---|---|
| Morgan / `rdFingerprintGenerator.GetMorganGenerator` | `fingerprint.morganBitVector`, `morganCounts` | `fp` |
| feature Morgan, `includeChirality` | `MorganOptions.features`, `.include_chirality` | `fp --features --chirality` |
| `RDKFingerprint` | `fingerprint.rdkit.bitVector` | `fp --type rdkit` |
| `PatternFingerprint` | `fingerprint.pattern.Generator` | `fp --type pattern` |
| `MACCSkeys.GenMACCSKeys` | `fingerprint.maccs.Generator` | `fp --type maccs` |
| atom-pair, torsion | `fingerprint.atom_pair`, `fingerprint.torsion` | `fp --type atompair`, `torsion` |
| `LayeredFingerprint` | `fingerprint.layered` | `fp --type layered` |
| `GetErGFingerprint` | `fingerprint.erg` | `fp --type erg` |
| `Pharm2D` (Gobbi, `BaseFeatures`) | `fingerprint.pharm2d` | `fp --type gobbi`, `pharm2d` |
| MHFP, SECFP | `fingerprint.mhfp` | `fp --type mhfp`, `secfp` |
| `DataStructs.TanimotoSimilarity`, `DiceSimilarity`, ... | `BitVector.tanimoto`, `.dice`, `fingerprint.Metric` | `sim [--metric NAME]` |
| `BulkTanimotoSimilarity`, `MaxMinPicker`, `Butina` | `diversity` | `pick`, `cluster` |
| (chemfp-style FPS search) | `fpindex` | `index build`, `index search` |

## Standardization

| RDKit | zchem API | CLI |
|---|---|---|
| `rdMolStandardize.Cleanup` | `standardize.Standardizer.cleanup` | `standardize --cleanup` |
| `FragmentParent`, `ChargeParent`, `SuperParent`, ... | `Standardizer.parent`, `standardize.chargeParent` | `standardize --parent KIND` |
| `LargestFragmentChooser` | `standardize.largestFragment` | `standardize --largest-fragment` |
| `Uncharger` | `standardize.Uncharger` | `standardize --uncharge` |
| `Normalizer`, `MetalDisconnector`, `Reionizer` | `standardize.Normalizer`, `MetalDisconnector`, `Reionizer` | `standardize --normalize`, `--disconnect-metals` |
| `TautomerEnumerator` | `tautomer.TautomerEnumerator` | `tautomers`, `standardize --tautomer` |
| (Dimorphite-DL) | `protonation.Model` | `protonate` |

## Fragments, scaffolds, reactions

| RDKit | zchem API | CLI |
|---|---|---|
| `MurckoDecompose`, `GetScaffoldForMol`, `MakeScaffoldGeneric` | `scaffold.murckoScaffold`, `genericScaffold` | `scaffold [--generic]` |
| `CreateScaffoldNetwork` | `scaffold_network.createDefault` | `network` |
| `BRICS.BRICSDecompose` | `brics.Brics.decompose` | `brics` |
| `Recap.RecapDecompose` | `recap.Recap.decompose` | `recap` |
| `FragmentOnBonds` | `fragment.fragmentOnBonds` | |
| `ReplaceCore`, `ReplaceSidechains`, `DeleteSubstructs` | `rgroup.replaceCore`, `replaceSidechains`, `deleteSubstructs` | `replace` |
| `RGroupDecomposition` | `rgroup_decomp.decompose` | `rgd` |
| `rdMMPA.FragmentMol` | `mmpa.fragmentMol` | `mmpa` |
| `rdMolHash.MolHash` | `molhash.hash` | `molhash` |
| `RegistrationHash` | `reghash.getMolHash` | `reghash` |
| `ReactionFromSmarts`, `RunReactants` | `reaction.Reaction.parse`, `runReactants` | `react` |
| `EnumerateLibraryFromReaction` | `reaction_enumerate.enumerateLibraryFromReaction` | `rxn enumerate` |
| `CreateDifferenceFingerprintForReaction` | `reaction_fingerprint` | `rxn fp` |

## 3D and drawing

| RDKit | zchem API | CLI |
|---|---|---|
| `EmbedMolecule`, `EmbedMultipleConfs` | `embed.embed`, `embed.embedMultiple` | `embed` |
| `UFFOptimizeMolecule`, `UFFGetMoleculeForceField` | `forcefield.uff.optimize`, `energy` | `uff` |
| `MMFFOptimizeMolecule`, `MMFFGetMoleculeProperties` | `forcefield.mmff.optimize`, `energyTerms`, `partialCharges` | `mmff` |
| `AlignMol`, `GetBestRMS` | `alignment.alignMol`, `alignment.bestRms` | `rms` |
| `TorsionFingerprints` (TFD) | `tfd.tfdBetweenMolecules` | `tfd` |
| `GetO3A`, `GetCrippenO3A` | `o3a` | `align --o3a`, `--crippen` |
| `ShapeTanimotoDist` | `shape.tanimotoDist` | `shape` |
| `GetUSR`, `GetUSRScore` | `usr.usr`, `usr.score` | `usr`, `usrscore` |
| `MolTransforms` | `mol_transforms` | `orient`, `setgeom` |
| `AllChem.Compute2DCoords` | `compute2DCoords` | (done by `convert`) |
| `rdMolDraw2D` (SVG) | `svg.write` | `depict` |
| `MolsToGridImage` | `svg.writeGrid` | `depict --grid` |
| `ReactionToImage` | `svg.writeReaction` | `depict --reaction` |
| `GenerateDepictionMatching2DStructure` | `depict_align.generateMatchingStructure` | `depict --align-to` |

## What is not here

A row is missing where this checkout has nothing for an RDKit function: it
is not documented as a gap anywhere else, so check `zchem --help` (and `zchem COMMAND --help`) and
`src/root.zig` before concluding that. The notes at the end of each page
list the gaps that are known, and `docs/rdkit-differences.md` lists where
behaviour differs on purpose.
