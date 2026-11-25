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
| `MolFromMrvBlock`, `MolToMrvBlock` | `mrv.parse`, `mrv.write` | `convert --in mrv`, `--out mrv` | [reading](reading-and-writing.md#chemdraw-marvin-and-sequences) |
| `ReactionFromMrvBlock`, `ReactionToMrvBlock`, `MrvBlockIsReaction` | `mrv.parseReaction`, `mrv_reaction.writeReaction`, `mrv.isReaction` | `rxn convert --from mrv`, `--to mrv` | [reactions](fragmentation-and-enumeration.md#reactions) |
| `MolsFromCDXMLFile` | `cdxml.parse` | `convert --in cdxml` | [reading](reading-and-writing.md#chemdraw-marvin-and-sequences) |
| `MolFromSequence`, `MolFromFASTA`, `MolFromHELM`, `MolToSequence`, `MolToFASTA`, `MolToHELM` | `sequence.fromSequence`, `fromFasta`, `fromHelm`, `Sequence.toSequence`, `toFasta`, `toHelm` | `convert --in seq`, `fasta`, `helm` | [reading](reading-and-writing.md#chemdraw-marvin-and-sequences) |
| `Chem.SetAromaticity` | `aromaticity_models.apply` | `aromaticity --model M` | [canonical](canonical-smiles-and-stereo.md#aromaticity-models) |

## Stereo

| RDKit | zchem API | CLI |
|---|---|---|
| `rdCIPLabeler.AssignCIPLabels` | `cip.assign` | `cip` |
| `FindMolChiralCenters` | `descriptors.stereocenterCount`, `unspecifiedStereocenterCount` | `desc` |
| `mol.GetStereoGroups()` | `mol.stereo_groups` | `canon --cx` |
| `EnumerateStereoisomers` | `stereoisomers.enumerate` | `stereoisomers` |
| `ResonanceMolSupplier` | `resonance.enumerate` | `resonance` |
| `MolFromSmiles` of RDKit-written SMILES | `ParseOptions.smiles_dialect = .rdkit` | `--smiles-dialect rdkit` |
| (allene stereo; RDKit drops it) | `allene.zig`, `Atom.chiral_tag` on the middle atom | `canon` |
| `STEREOATROPCW`, `STEREOATROPCCW` | `Bond.atrop`, `atrop.zig` | `canon --cx` |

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
| `MolFromMolBlock` of a query block, `MolToSmarts` | `molfile_query.parseQueryMol`, `writeSmarts` | `match --query-mol`, `smarts --from-mol` |
| `MolFromMrvBlock`, `MolsFromCDXML` of a block with query bonds or atoms, `MolToSmarts` | `mrv.parseQuery`, `cdxml.parseQueries`, `writeSmarts` | `match --query-mol`, `smarts --from-mol` (`.mrv`, `.cdxml`) |
| `rdRascalMCES.FindMCES` | `rascal.findMces` | `rascal` |
| `rdRascalMCES.RascalCluster`, `RascalButinaCluster` | `rascal_cluster.cluster`, `butinaCluster` | `rascal-cluster [--butina]` |
| `FraggleSim.GetFraggleSimilarity` | `fraggle.similarity` | `fraggle` |
| `SubstructLibrary` | `substruct_library.Library` | `sublib build`, `sublib search` |
| `GetDistanceMatrix`, `FindAllPathsOfLengthN`, `FindAllSubgraphsOfLengthN`, `FindAtomEnvironmentOfRadiusN`, `GetShortestPath`, `CanonicalRankAtoms(breakTies=False)` | `graph.distanceMatrix`, `findAllPaths`, `findAllSubgraphs`, `atomEnvironment`, `shortestPath`, `canonicalRanks` | `graph distances`, `paths`, `symmetry` |
| `ring_info.AtomRings()`, `GetSymmSSSR`, `FindRingFamilies` | `graph.atomRings`, `bondRings` | `graph rings` |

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
| `CalcAUTOCORR2D`, `CalcAUTOCORR3D`, `CalcRDF`, `CalcMORSE`, `CalcWHIM`, `CalcGETAWAY`, `CalcCoulombMat` | `autocorr2d.compute`, `descriptors3d_vectors.*` | `desc3d-vec --type T` |
| `rdFreeSASA.CalcSASA` (Shrake-Rupley only) | `sasa.compute` | `sasa` |
| `rdMolDescriptors.DoubleCubicLatticeVolume` | `dclv.compute` | `dclv` |
| `NP_Score` (Contrib) | `npscore.Model` | `npscore` |
| `Pfizer` and `GSK` rules, ESOL, LE and the other property models | `rules.evaluateExtended`, `property_models` | `rules --all`, `esol`, `complexity`, `efficiency` |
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
| `rdMolDescriptors.MQNs_` | `fingerprint.mqn.compute` | `fp --type mqn` |
| Morgan generator options (`useBondTypes`, `fromAtoms`, ...) and `AdditionalOutput` | `fingerprint.morgan_generator` | `fp --no-bond-types`, `--from-atoms-field`, `--additional T` |
| E3FP, MAP4, electroshape, 3D Gobbi (other packages) | `fingerprint.e3fp`, `map4`, `electroshape` | `fp --type e3fp`, `map4`, `electroshape`, `gobbi3d`, `pharm3d` |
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
| `BRICS.BRICSBuild` | `brics_build.Builder` | `brics-build` |
| `Chem.molzip` | `molzip.zip` | `molzip` |
| `rdMolEnumerator.Enumerate` | `mol_enumerator.enumerate` | `enumerate` |
| `rdMolHash.MolHash` | `molhash.hash` | `molhash` |
| `RegistrationHash` | `reghash.getMolHash` | `reghash` |
| `ReactionFromSmarts`, `RunReactants` | `reaction.Reaction.parse`, `runReactants` | `react` |
| `EnumerateLibraryFromReaction` | `reaction_enumerate.enumerateLibraryFromReaction` | `rxn enumerate` |
| `CreateDifferenceFingerprintForReaction` | `reaction_fingerprint` | `rxn fp` |
| `ReactionsFromCDXMLFile` | `cdxml.parseReactions` | `rxn convert --from cdxml` |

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
| `rdDistGeom.GetMoleculeBoundsMatrix` | `embed.boundsMatrix` | `embed --bounds-matrix` |
| `ConstrainedEmbed`, `EmbedMolecule(coordMap=...)` | `embed.Options.coord_map`, `distance_constraints`, `torsion_constraints` | `embed --core`, `--distance` |
| `UFFAddDistanceConstraint`, `MMFFAddTorsionConstraint`, ... | `forcefield.constraints.Set` (`addDistance`, ...) | `conformers constrain` |
| `ConformerRmsMatrix`, Butina on conformers | `conformers.setRmsdMatrix`, `cluster` | `conformers cluster` |
| `Chem.Pharm3D` (`Pharmacophore`, `MatchPharmacophoreToMol`) | `pharm3d` | `pharm3d match` |
| `rdkit.Chem.FeatMaps` | `featmap` | `featmap score`, `write`, `merge` |
| `GetUSR`, `GetUSRScore` | `usr.usr`, `usr.score` | `usr`, `usrscore` |
| `MolTransforms` | `mol_transforms` | `orient`, `setgeom` |
| `AllChem.Compute2DCoords` | `compute2DCoords` | (done by `convert`) |
| `rdMolDraw2D` (SVG) | `svg.write` | `depict` |
| `MolsToGridImage` | `svg.writeGrid` | `depict --grid` |
| `ReactionToImage` | `svg.writeReaction` | `depict --reaction` |
| `GenerateDepictionMatching2DStructure` | `depict_align.generateMatchingStructure` | `depict --align-to` |

## Not RDKit functions

These have no RDKit counterpart (or only a contributed script); they are in
the guide because the command line and the library have them.

| Feature | zchem API | CLI | Page |
|---|---|---|---|
| Formulas, masses, RDBE | `formula` | `formula` | [mass spectrometry](mass-spectrometry.md) |
| Isotope patterns, adducts, formula search | `isotope_pattern`, `adduct`, `formula_search` | `isotopes`, `adducts`, `formula-search` | [mass spectrometry](mass-spectrometry.md) |
| ESOL, LE/LLE/BEI/SEI, Boettcher complexity, flatness | `property_models`, `bottcher` | `esol`, `efficiency`, `complexity` | [property models](property-models.md) |
| Scaffold tree, ring systems, functional groups (Ertl) | `scaffold_tree`, `ring_analysis`, `functional_groups` | `scaffold-tree`, `rings`, `ifg` | [fragmentation](fragmentation-and-enumeration.md) |
| Conformer clustering and weights, torsion scan, rotor search | `conformers` | `conformers`, `torsion-scan`, `rotor-search` | [3D](three-d.md) |
| Featurize, split, deduplicate, SD tables | `featurize`, `dataset_split`, `dataset` | `featurize`, `split`, `dataset`, `sdf` | [datasets](datasets.md) |

## What is not here

A row is missing where this checkout has nothing for an RDKit function: it
is not documented as a gap anywhere else, so check `zchem --help` (and `zchem COMMAND --help`) and
`src/root.zig` before concluding that. The notes at the end of each page
list the gaps that are known, and `docs/rdkit-differences.md` lists where
behaviour differs on purpose.
