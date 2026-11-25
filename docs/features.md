# Features

What zchem does, by area. Moved from the top-level README.

- SMILES reading (OpenSMILES plus dative bonds, zero-order bonds written `~`
  and `%(n)` ring closures), with an option to read SMILES written by RDKit
  the way RDKit means them
- Valence checking and implicit hydrogens (RDKit's model)
- Ring perception, kekulization, aromaticity (RDKit's default model)
- Tetrahedral and cis/trans stereo, including ring and spiro stereo
- Square planar, trigonal bipyramidal and octahedral stereo (`@SP1`,
  `@TB12`, `@OH30`), read and written as RDKit does, with canonical SMILES
  that do not depend on the atom order, and read from 3D coordinates; see
  "Non-tetrahedral stereo" in [docs/rdkit-differences.md](rdkit-differences.md)
- Axial stereo that RDKit drops or lacks: allenes and cumulenes with an even
  number of double bonds (`CC=[C@]=CC`) and atropisomers (`Bond.atrop`, from
  wedges in Molfiles and CXSMILES `wU:`/`wD:`); see "Allenes" and
  "Atropisomers" in [docs/rdkit-differences.md](rdkit-differences.md)
- CIP descriptors (R/S, r/s, E/Z) by the hierarchical-digraph algorithm with
  sequence rules 1a to 6, as in RDKit's new CIP labeler
- Canonical SMILES writing, and RDKit's other writer options: Kekule form,
  all bonds or hydrogens explicit, rooted at an atom, input order, random
  SMILES, fragment SMILES (`MolFragmentToSmiles`) and the output atom order
  (`zchem canon --kekule`, `--rooted-at`, `--atoms-field`, `--atom-order`)
- SMARTS writing for queries and molecules (`MolToSmarts`, `zchem
  smarts`), RDKit's `AdjustQueryProperties` (`zchem.query_adjust`, `zchem
  smarts --adjust`), abbreviations condensed into labelled dummy atoms
  (`rdAbbreviations`, `zchem abbreviate`, `*c1ccccc1 |$OMe;...$|`) and
  tautomer-insensitive substructure search (`TautomerQuery`, `zchem match
  --tautomer`)
- Query Mol blocks with MDL query features (generic atoms, atom lists,
  query bonds, ring bond, substitution and hydrogen counts, unsaturation,
  SMARTSQ) read and written (`zchem.molfile_query`, `zchem match --query-mol`,
  `zchem smarts --from-mol`); generic groups (`ARY`, `ALK`, `CYC`, ... as
  atom symbols, SUP groups or CXSMILES labels) matched as RDKit's
  `useGenericMatchers` (`zchem.generic_groups`, `zchem match --generic`)
- CXSMILES (`C[C@H](O)[C@@H](C)F |&1:1,3|`): coordinates, enhanced stereo
  groups (absolute, OR, AND), radicals, coordinate and zero-order bonds and
  wedges are read; coordinates, radicals and stereo groups are written, in
  a canonical form that tells molecules apart by their groups. Stereo groups
  are also read from and written to V3000 Molfiles and kept in the binary
  form
- Descriptors: formula, average and monoisotopic mass, atom and ring counts,
  rotatable bonds, hydrogen-bond donors and acceptors, fraction of sp3
  carbons, stereocentres, TPSA, Crippen logP and molar refractivity; amide,
  spiro and bridgehead counts, the ring-kind counts of RDKit's `Lipinski`
  module (aromatic, saturated and aliphatic carbo- and heterocycles),
  valence and radical electrons; the topological indices of
  `GraphDescriptors` (Balaban J, Bertz CT, Chi0 to Chi4 in simple, valence
  and `n` form, Kappa1 to 3, Hall-Kier alpha); QED; Gasteiger charges, Labute
  ASA and the PEOE, SMR and SlogP VSA families
- every descriptor of RDKit's `Descriptors.CalcMolDescriptors` (217: `fr_*`
  groups, E-state, BCUT2D, Ipc, SPS, the VSA families, ...) under RDKit's
  names and in its order (`zchem.rdkit_descriptors`, `zchem desc --rdkit`)
- mordred's 1,613 2D descriptors (`zchem.mordred`, `zchem mordred`): every
  family of `Calculator(descriptors, ignore_3D=True)` under mordred's names
  and in its order, with mordred's missing values, and with `--3d` (an SD
  file with 3D coordinates and hydrogens) the 213 3D descriptors of
  `ignore_3D=False` (CPSA, GeometricalIndex, GravitationalIndex, MoRSE,
  MomentOfInertia, PBF); see
  [docs/mordred-differences.md](mordred-differences.md)
- Murcko scaffolds (`zchem.scaffold`): ring systems with their linkers and
  exocyclic double bonds, and the generic scaffold with every atom carbon
  and every bond single
- Fragmentation: BRICS (`zchem.brics`, `zchem brics`: `BRICSDecompose`,
  `FindBRICSBonds`, `BreakBRICSBonds`), RECAP (`zchem.recap`, `zchem recap`:
  the `RecapDecompose` hierarchy) and cutting chosen bonds with labelled
  dummy atoms (`zchem.fragment.fragmentOnBonds`, RDKit's `FragmentOnBonds`);
  the other way round, `zchem.brics_build` (`zchem brics-build`, RDKit's
  `BRICSBuild`) and `zchem.molzip` (`zchem molzip`, `Chem.molzip`), and
  `zchem.mol_enumerator` (`zchem enumerate`: V3000 position variation, link
  nodes and repeat units, or the same as CXSMILES `m:`, `LN:` and `Sg:`
  fields with `--smiles`)
- Stereoisomer enumeration (`zchem.stereoisomers`, `zchem stereoisomers`):
  RDKit's `EnumerateStereoisomers` with `onlyUnassigned`, `unique`,
  `maxIsomers` and OR/AND stereo groups, the same isomers for any atom order
- Core replacement (`zchem.rgroup`, `zchem replace`): RDKit's `ReplaceCore`,
  `ReplaceSidechains`, `DeleteSubstructs` and `ReplaceSubstructs`;
  R-group decomposition around one core (`zchem.rgroup_decomp`, `zchem rgd`)
  with RDKit's default strategy and score; matched molecular pair
  fragmentation (`zchem.mmpa`, `zchem mmpa`) as `rdMMPA.FragmentMol`; and
  resonance structures (`zchem.resonance`, `zchem resonance`), a port of
  `ResonanceMolSupplier`. None depends on the input atom order; see
  [docs/rdkit-differences.md](rdkit-differences.md) for where RDKit's
  results do
- Molecular hashes (`zchem.molhash`, `zchem molhash`): all 19 functions of
  RDKit's `rdMolHash` (anonymous and element graphs, Murcko, extended
  Murcko, Mesomer, RedoxPair, regioisomer, the het-atom tautomer and
  protomer hashes in both versions, formula, counts and the rest), and the
  registration hash (`zchem.reghash`, `zchem reghash`: RDKit's
  `RegistrationHash` layers and SHA1). The text is zchem's canonical SMILES,
  so a hash differs from RDKit's as a string while telling the same
  molecules apart; see
  [docs/rdkit-differences.md](rdkit-differences.md)
- JSON interchange (`zchem.json`, `zchem convert --in json --out json`):
  RDKit's commonchem-based `MolInterchange` documents with any number of
  molecules, stereo, enhanced stereo groups and coordinates
- Maximum common substructure (`zchem.mcs.findMcs`, `zchem mcs`): what
  RDKit's `rdFMCS.FindMCS` answers, with its atom, bond and ring options and
  the threshold, as a SMARTS that is the same for any atom and molecule order
- Morgan fingerprints (bit vectors and counts) that are bit-for-bit identical
  to RDKit's, also as feature Morgan (FCFP) and with chirality (RDKit's
  `includeChirality`, which hashes RDKit's legacy CIP labels; zchem has a port
  of those for the purpose); Tanimoto, Dice, Tversky, cosine, Sokal,
  Kulczynski and McConnaughey similarity
- Atom-pair and topological-torsion fingerprints as RDKit's fingerprint
  generators make them: folded with count simulation, hashed counts and
  unfolded counts, bit-for-bit
- Screening bits for a SMARTS (what every match must have in its pattern
  fingerprint), so that a substructure search can skip most candidates
- RDKit's pattern fingerprint for substructure screening, its hashed-subgraph
  fingerprint (`RDKFingerprint`) and MACCS keys, bit-for-bit as well
- RDKit's layered fingerprint, the ErG vector, 2D pharmacophore fingerprints
  (Gobbi-Poppinger and `BaseFeatures.fdef`, RDKit's bit numbering) and the
  MinHash fingerprints MHFP and SECFP (RDKit's shingle SMILES), each
  identical to RDKit's on ordinary organic molecules; the 3D form of those
  pharmacophore bits, E3FP and ElectroShape for conformers of SD files; MQN, MAP4 shingles,
  every option of RDKit's Morgan generator and its additional output tables
  (also for atom pairs and torsions); Russel and
  Braun-Blanquet similarity on bits and Tversky on counts as well
- SMARTS reading (RDKit's dialect, including recursive SMARTS and ranges)
- Substructure search: has-match, first match, all or unique matches,
  optional tetrahedral and cis/trans stereo; a molecule can serve as the
  pattern, as in RDKit
- MDL Molfile and SD file reading (V2000 and V3000): charges, isotopes,
  radicals, atom maps, coordinates, chirality from wedge bonds or 3D
  geometry, cis/trans from atom positions, SD data fields
- Molfile and SD file writing (V2000, V3000 where needed), kekulized, with
  wedge bonds derived from the stereo
- XYZ, Tripos Mol2 and PDB (small molecules) reading and writing; bonds,
  bond orders and charges from 3D coordinates (`zchem.determine_bonds`,
  after RDKit's `rdDetermineBonds` and xyz2mol, independent of atom order)
- ChemDraw CDXML reading, Marvin MRV reading and writing, and peptide and
  nucleic acid sequences, FASTA and HELM as molecules (`zchem.cdxml`,
  `zchem.mrv`, `zchem.sequence`; `zchem convert --in cdxml|mrv|seq|fasta|helm`)
- 2D coordinate generation: ring systems from regular polygons, chains as a
  zigzag, cis/trans double bonds drawn as marked, a clean-up pass for
  collisions. A molecule without coordinates (read from SMILES) is drawn
  when it is written to a Molfile, so its stereo survives
- 3D coordinate generation (`zchem.embed`, `zchem embed`): hydrogens as
  atoms, distance geometry with the stereo of the input enforced and
  checked, then a UFF optimization; what RDKit's `EmbedMolecule` and
  `UFFOptimizeMolecule` do, without the torsion-angle preferences of ETKDG
- Conformer sets, alignment and shape (`zchem.embed.embedMultiple`,
  `zchem.alignment`, `zchem.descriptors3d`, `zchem embed --all`,
  `zchem rms`, `zchem desc3d`, `zchem addhs`): several conformers per
  molecule pruned by symmetry-aware RMSD, superposition and RMSD as in
  RDKit's `AlignMol`, `GetBestRMS` and `CalcRMS`, RDKit's 3D descriptors
  (PMI, NPR, radius of gyration, PBF and the rest), and hydrogens placed on
  existing coordinates (`hydrogens.addHsWithCoords`)
- Shape and scaffold networks (`zchem.usr`, `zchem.shape`,
  `zchem.mol_transforms`, `zchem.scaffold_network`; `zchem usr`,
  `usrscore`, `shape`, `orient`, `setgeom`, `network`): USR and USRCAT
  descriptors and scores, shape Tanimoto, Tversky and protrusion distances
  on a 3D grid as RDKit's `ShapeHelpers` computes them, principal-axes
  orientation and bond length, angle and dihedral setters as
  `MolTransforms`, and scaffold networks (`CreateScaffoldNetwork`, with the
  BRICS parameters)
- ETKDG torsion preferences (`zchem embed --torsions etkdg_v3`,
  `embed.Options.torsions`): RDKit's experimental torsion terms and
  basic-knowledge terms in the 3D stage of the embedder, as an alternative
  to zchem's chair and staggering terms
- Constrained embedding (`embed.boundsMatrix`, `Options.coord_map`,
  `embed.constrained`, `zchem embed --core|--distance`): RDKit's bounds
  matrix API, `ConstrainedEmbed` and distance restraints
- Open3DAlign (`zchem.o3a`, `zchem align --o3a|--crippen`): RDKit's
  alignment of molecules without a common substructure, by MMFF94 types
  and charges or Crippen logP contributions
- Torsion fingerprints (`zchem.tfd`, `zchem tfd`): RDKit's
  `TorsionFingerprints` (torsion lists, weights and the TFD between
  conformers or between two instances of a molecule)
- The Universal Force Field (`zchem.forcefield.uff`, `zchem uff`): RDKit's
  atom typing and terms, with energies that agree with RDKit's to 10^-3
  kcal/mol, analytic gradients and a BFGS minimizer
- MMFF94 and MMFF94s (`zchem.forcefield.mmff`, `zchem mmff`): RDKit's MMFF
  aromaticity, atom types, partial charges and terms, with types, charges
  and energies that agree with RDKit's on the MMFF94 validation suite;
  `zchem embed --force-field mmff94` optimizes conformers with it
- Conformer tools (`zchem.conformers`, `zchem conformers`, `zchem
  torsion-scan`, `zchem rotor-search`): force-field constraints (distance,
  angle, torsion, position, fixed atoms) and an L-BFGS minimizer next to the
  dense BFGS one, RMSD and TFD matrices, Butina clusters with lowest-energy
  representatives, Boltzmann weights, energy windows, multi-record SD files,
  relaxed torsion scans and a systematic rotor search
- Chemical reactions (`zchem.reaction`): reaction SMARTS
  (`reactants>>products`, with agents) read as RDKit reads them, and
  applied to reactant molecules. Every combination of matches gives a
  product set; mapped atoms keep or change element, charge, hydrogens and
  isotope by RDKit's rules, unmatched parts of the reactants are carried
  over, rings are closed and opened. Tetrahedral centres are retained,
  inverted, created or destroyed as the templates say, and double bonds
  keep their configuration where the reaction leaves it defined
- Reaction files and tools (`zchem rxn`): MDL RXN (V2000, V3000) and RD
  files, reaction SMILES and SMARTS writers, RDKit's reaction utilities
  (unmapped templates to agents, reacting atoms, template matching, side
  chains, `SanitizeRxn`), difference and structural reaction fingerprints
  bit-identical to RDKit's defaults, and library enumeration
  (`EnumerateLibraryFromReaction`, `EnumerateLibrary` strategies)
- Standardization for compound registration (`zchem.standardize`),
  following RDKit's `rdMolStandardize`: splitting into fragments, the
  largest fragment, removal of salts and solvents by pattern, metal
  disconnection, neutralizing charges, reionization (protons moved to the
  weaker acids), normalizing functional groups with RDKit's transforms
  (nitro groups, sulfoxides, separated charges, conjugated cations),
  RDKit's `Cleanup` and its fragment, charge, isotope, stereo, tautomer and
  super parents, and removal of stereo, isotope labels and atom maps.
  Enhanced stereo groups are carried through
- Tautomers (`zchem.tautomer`): enumeration with RDKit's transforms and
  limits, and the canonical tautomer by RDKit's scoring
- Beyond RDKit, ports of other open-source tools (see
  [docs/other-tools-differences.md](other-tools-differences.md)):
  protonation states at a pH range after Dimorphite-DL
  (`zchem.protonation`), SELFIES strings after the selfies package
  (`zchem.selfies`: encoder, decoder, symbols and alphabets) and DeepSMILES
  after the deepsmiles package (`zchem.deepsmiles`)
- Structure drawings as SVG (`zchem.svg`, `zchem depict`): skeletal formula
  with wedges, charges, isotopes and an optional substructure highlight

  ![estradiol, drawn by zchem](estradiol.svg)

  Drawing options (all off by default, so a plain drawing is unchanged):
  atom and bond indices, atom maps, custom atom labels and notes, CIP
  (R/S, E/Z) and enhanced stereo (abs/or/and) labels, wavy bonds on
  unspecified stereocentres, highlights with colours and radii of their own,
  a legend and a fixed image size. `zchem depict --indices --stereo --legend`:

  ![L-tryptophan with indices and CIP labels](depict-annotations.svg)

  Depictions that follow a reference (`zchem.depict_align`, `zchem depict
  --align-to SMILES_or_SMARTS`): the atoms that match a scaffold get exactly
  its coordinates (RDKit's `GenerateDepictionMatching2DStructure`), the rest
  is laid out around them, so a series is drawn in one orientation. Also
  rigid alignment of a finished depiction (`AlignDepict`) and straightening
  to multiples of 30 degrees (`--straighten`). `svg.writeGrid` / `--grid`
  puts molecules into one image with legends:

  ![purine nucleosides aligned on their scaffold](depict-aligned.svg)

  `svg.writeReaction` / `--reaction` draws reactants, agents above the arrow
  and products from a reaction SMILES:

  ![Fischer esterification](depict-reaction.svg)

  `svg.weightHighlights` / `--weights crippen|gasteiger` turns per-atom
  values into circles (a simplified similarity map, red positive, blue
  negative; here the Crippen logP contributions):

  ![Crippen contributions](depict-weights.svg)
- Filter catalogs (`zchem.filter_catalog`, `zchem filter`): RDKit's built-in
  PAINS, BRENK, NIH, ZINC and ChEMBL structural-alert sets, compiled once
  and matched against many molecules, with the matched atoms
- Diversity picking and clustering (`zchem.diversity`, `zchem pick`,
  `zchem cluster`): the MaxMin picker (random or given first picks) and
  Butina clustering, over fingerprints or any distance, with bulk Tanimoto
  and Dice similarity and condensed distance matrices
- Chemical features (`zchem.features`, `zchem features`): RDKit's feature
  definition files, with `BaseFeatures.fdef` built in (donors, acceptors,
  ionizable groups, aromatic rings, hydrophobes), their atoms and, with
  coordinates, their positions
- 3D pharmacophores and feature maps (`zchem.pharm3d`, `zchem.featmap`,
  `zchem pharm3d match`, `zchem featmap score`): distance-bounded
  pharmacophore matching on conformers after RDKit's `Pharm3D`, and scoring of
  probe features against a weighted feature map with Gaussian, triangle or
  box profiles, with RDKit's feature-map text format
- Drug-likeness rules (`zchem.rules`, `zchem rules`): Lipinski, Veber,
  Ghose, Egan, Muegge, lead-like and the rule of three, each with the
  criteria it fails; and the synthetic accessibility score of Ertl and
  Schuffenhauer (`zchem.sascore`, `zchem sascore`)
- Property models (`docs/property-models.md`): NP-likeness, ESOL and the
  general solubility equation, CNS MPO, BBB score, ligand efficiencies,
  Boettcher complexity, Pfizer 3/75 and GSK 4/400 (`zchem npscore`, `esol`,
  `complexity`, `efficiency`, `rules --all`)
- InChI and InChIKey, and molecules from InChI (`zchem.inchi`, `zchem
  inchi [--key] [--options "-FixedH"]`, `zchem convert --in inchi`), through
  the IUPAC InChI library compiled in with `zig build -Dinchi=PATH`
- Parallel batch processing (`zchem.parallel`): a worker pool on `std.Io`
  with per-worker arenas, results in input order, and a chunked line
  driver with bounded memory; `--threads N` on the line commands (`canon`,
  `desc`, `mordred`, `fp`, `standardize`, `filter`, `rules`, `sascore`,
  `molhash` and others), with output identical for any thread count
- Fingerprint index files (`zchem.fpindex`, `zchem index`): Morgan, RDKit,
  pattern, MACCS, atom-pair, torsion or layered fingerprints sorted by
  popcount in a memory-mapped file, threshold and k-nearest searches by
  Tanimoto, Dice or Tversky similarity with popcount bounds, multi-threaded,
  and substructure screening with pattern fingerprints; see
  [docs/fpindex.md](fpindex.md)
- Dataset tools (`zchem.featurize`, `zchem.dataset_split`, `zchem.dataset`;
  `zchem featurize`, `split`, `dataset`, `sdf`): fingerprints and descriptors
  to NumPy/CSV matrices from a spec string, random, scaffold, cluster,
  stratified and time splits and k-fold, duplicates, filters, sampling and
  statistics, SD file tables; see [docs/dataset-tools.md](dataset-tools.md)
- Molecular formulas and mass spectrometry (`zchem.formula`,
  `zchem.isotope_pattern`, `zchem.adduct`, `zchem.formula_search`;
  `zchem formula`, `isotopes`, `adducts`, `formula-search`): masses, RDBE,
  isotope patterns, adducts and formulas for an accurate mass; see
  [docs/mass-spec.md](mass-spec.md)
- Scaffold trees (`zchem.scaffold_tree`, `zchem scaffold-tree`: Schuffenhauer
  et al. 2007, ScaffoldGraph's rules), ring systems and Cremer-Pople ring
  puckering with conformation labels (`zchem.ring_analysis`, `zchem rings
  [--pucker]`) and Ertl's functional groups (`zchem.functional_groups`,
  `zchem ifg`); see [docs/other-tools-differences.md](other-tools-differences.md)
- RDKit's other aromaticity models (`zchem.aromaticity_models`: simple, MDL,
  MMFF94; `zchem aromaticity`) and graph utilities (`zchem.graph`:
  distance matrices, paths, subgraphs, environments, symmetry classes,
  automorphisms; `zchem graph`); see "Aromaticity models and graph
  utilities" in [docs/rdkit-differences.md](rdkit-differences.md)
- A compact binary form of a molecule for storage (`zchem.serialize`)
- RASCAL maximum common edge subgraphs (`zchem.rascal`, `zchem rascal`),
  Fraggle similarity (`zchem.fraggle`, `zchem fraggle`) and in-memory
  substructure libraries (`zchem.substruct_library`, `zchem sublib`)
- A C interface (`include/zchem.h`, `libzchem`) for use from other
  languages, and Python bindings over it ([python/README.md](../python/README.md))
- A PostgreSQL extension: `mol`, `qmol` and `bfp` types, substructure search
  (`@>`, `<@`) and similarity search (`%`, nearest neighbours) with GiST
  indexes, descriptors and fingerprints as SQL functions; see
  [pg/README.md](../pg/README.md)
- WebAssembly for browsers and Node (`zig build wasm`), with a JavaScript
  wrapper, TypeScript declarations and a demo page; see
  [web/README.md](../web/README.md)

