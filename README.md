# zchem

Cheminformatics toolkit written in Zig, part of [ZBioKit](https://github.com/N283T).

zchem aims to cover the core of what RDKit provides — molecular graphs,
SMILES I/O, valence and aromaticity perception, canonicalization, substructure
search, descriptors and fingerprints — as a dependency-free Zig library with a
thin command line tool on top.

RDKit is the reference implementation for behaviour and the oracle for
differential testing. zchem is not a line-by-line port: where RDKit's behaviour
looks like an accident rather than a decision, zchem documents the difference
instead of copying it.

> Status: early development. Nothing here is stable yet.

## What works

- SMILES reading (OpenSMILES plus dative bonds, zero-order bonds written `~`
  and `%(n)` ring closures), with an option to read SMILES written by RDKit
  the way RDKit means them
- Valence checking and implicit hydrogens (RDKit's model)
- Ring perception, kekulization, aromaticity (RDKit's default model)
- Tetrahedral and cis/trans stereo, including ring and spiro stereo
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
  ASA and the PEOE, SMR and SlogP VSA families (`Ipc` is not implemented)
- every descriptor of RDKit's `Descriptors.CalcMolDescriptors` (217: `fr_*`
  groups, E-state, BCUT2D, Ipc, SPS, the VSA families, ...) under RDKit's
  names and in its order (`zchem.rdkit_descriptors`, `zchem desc --rdkit`)
- mordred's 1,613 2D descriptors (`zchem.mordred`, `zchem mordred`): every
  family of `Calculator(descriptors, ignore_3D=True)` under mordred's names
  and in its order, with mordred's missing values, and with `--3d` (an SD
  file with 3D coordinates and hydrogens) the 213 3D descriptors of
  `ignore_3D=False` (CPSA, GeometricalIndex, GravitationalIndex, MoRSE,
  MomentOfInertia, PBF); see
  [docs/mordred-differences.md](docs/mordred-differences.md)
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
  nodes and repeat units)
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
  [docs/rdkit-differences.md](docs/rdkit-differences.md) for where RDKit's
  results do
- Molecular hashes (`zchem.molhash`, `zchem molhash`): all 19 functions of
  RDKit's `rdMolHash` (anonymous and element graphs, Murcko, extended
  Murcko, Mesomer, RedoxPair, regioisomer, the het-atom tautomer and
  protomer hashes in both versions, formula, counts and the rest), and the
  registration hash (`zchem.reghash`, `zchem reghash`: RDKit's
  `RegistrationHash` layers and SHA1). The text is zchem's canonical SMILES,
  so a hash differs from RDKit's as a string while telling the same
  molecules apart; see
  [docs/rdkit-differences.md](docs/rdkit-differences.md)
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
  identical to RDKit's on ordinary organic molecules; MQN, MAP4 shingles,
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
  [docs/other-tools-differences.md](docs/other-tools-differences.md)):
  protonation states at a pH range after Dimorphite-DL
  (`zchem.protonation`), SELFIES strings after the selfies package
  (`zchem.selfies`: encoder, decoder, symbols and alphabets) and DeepSMILES
  after the deepsmiles package (`zchem.deepsmiles`)
- Structure drawings as SVG (`zchem.svg`, `zchem depict`): skeletal formula
  with wedges, charges, isotopes and an optional substructure highlight

  ![estradiol, drawn by zchem](docs/estradiol.svg)

  Drawing options (all off by default, so a plain drawing is unchanged):
  atom and bond indices, atom maps, custom atom labels and notes, CIP
  (R/S, E/Z) and enhanced stereo (abs/or/and) labels, wavy bonds on
  unspecified stereocentres, highlights with colours and radii of their own,
  a legend and a fixed image size. `zchem depict --indices --stereo --legend`:

  ![L-tryptophan with indices and CIP labels](docs/depict-annotations.svg)

  Depictions that follow a reference (`zchem.depict_align`, `zchem depict
  --align-to SMILES_or_SMARTS`): the atoms that match a scaffold get exactly
  its coordinates (RDKit's `GenerateDepictionMatching2DStructure`), the rest
  is laid out around them, so a series is drawn in one orientation. Also
  rigid alignment of a finished depiction (`AlignDepict`) and straightening
  to multiples of 30 degrees (`--straighten`). `svg.writeGrid` / `--grid`
  puts molecules into one image with legends:

  ![purine nucleosides aligned on their scaffold](docs/depict-aligned.svg)

  `svg.writeReaction` / `--reaction` draws reactants, agents above the arrow
  and products from a reaction SMILES:

  ![Fischer esterification](docs/depict-reaction.svg)

  `svg.weightHighlights` / `--weights crippen|gasteiger` turns per-atom
  values into circles (a simplified similarity map, red positive, blue
  negative; here the Crippen logP contributions):

  ![Crippen contributions](docs/depict-weights.svg)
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
  [docs/fpindex.md](docs/fpindex.md)
- Molecular formulas and mass spectrometry (`zchem.formula`,
  `zchem.isotope_pattern`, `zchem.adduct`, `zchem.formula_search`;
  `zchem formula`, `isotopes`, `adducts`, `formula-search`): masses, RDBE,
  isotope patterns, adducts and formulas for an accurate mass; see
  [docs/mass-spec.md](docs/mass-spec.md)
- Scaffold trees (`zchem.scaffold_tree`, `zchem scaffold-tree`: Schuffenhauer
  et al. 2007, ScaffoldGraph's rules), ring systems and Cremer-Pople ring
  puckering with conformation labels (`zchem.ring_analysis`, `zchem rings
  [--pucker]`) and Ertl's functional groups (`zchem.functional_groups`,
  `zchem ifg`); see [docs/other-tools-differences.md](docs/other-tools-differences.md)
- A compact binary form of a molecule for storage (`zchem.serialize`)
- RASCAL maximum common edge subgraphs (`zchem.rascal`, `zchem rascal`),
  Fraggle similarity (`zchem.fraggle`, `zchem fraggle`) and in-memory
  substructure libraries (`zchem.substruct_library`, `zchem sublib`)
- A C interface (`include/zchem.h`, `libzchem`) for use from other
  languages, and Python bindings over it ([python/README.md](python/README.md))
- A PostgreSQL extension: `mol`, `qmol` and `bfp` types, substructure search
  (`@>`, `<@`) and similarity search (`%`, nearest neighbours) with GiST
  indexes, descriptors and fingerprints as SQL functions; see
  [pg/README.md](pg/README.md)
- WebAssembly for browsers and Node (`zig build wasm`), with a JavaScript
  wrapper, TypeScript declarations and a demo page; see
  [web/README.md](web/README.md)

## Command line

```bash
zig build -Doptimize=ReleaseFast
echo 'OC(=O)[C@H](C)N alanine' | zig-out/bin/zchem canon
# C[C@H](N)C(=O)O alanine

printf 'CC(=O)Oc1ccccc1C(=O)O aspirin\n' > mols.smi
zig-out/bin/zchem desc mols.smi                       # TSV with a header line
zig-out/bin/zchem desc --rdkit mols.smi                # RDKit's 217 descriptors
zig-out/bin/zchem mordred mols.smi                    # mordred's 1,613 2D descriptors
zig-out/bin/zchem mordred --3d confs.sdf              # and the 213 3D ones
zig-out/bin/zchem scaffold mols.smi                   # Murcko scaffolds; --generic
zig-out/bin/zchem molhash --function Mesomer,ExtendedMurcko mols.smi   # rdMolHash columns
zig-out/bin/zchem reghash mols.smi                    # registration hash (SHA1 columns)
zig-out/bin/zchem convert --in smi --out json mols.smi   # MolInterchange JSON
zig-out/bin/zchem mcs mols.smi                        # maximum common substructure of the file
zig-out/bin/zchem rgd 'c1ccccc1' mols.smi             # R-group table around a core
zig-out/bin/zchem replace core 'c1ccccc1' mols.smi    # side chains with [1*], [2*], ...
zig-out/bin/zchem mmpa mols.smi                       # MMP fragmentations, one per line
zig-out/bin/zchem resonance mols.smi                  # resonance structures
zig-out/bin/zchem filter --catalog pains,brenk mols.smi   # matched filter entries, | separated
zig-out/bin/zchem pick --n 100 --seed 1 mols.smi      # MaxMin diverse subset (Morgan, 1 - Tanimoto)
zig-out/bin/zchem cluster --cutoff 0.4 mols.smi       # Butina clusters, one per line
zig-out/bin/zchem brics mols.smi                      # BRICS fragments; --all-nodes, --break
zig-out/bin/zchem recap mols.smi                      # RECAP leaves; --all
zig-out/bin/zchem stereoisomers mols.smi              # unassigned stereo enumerated
zig-out/bin/zchem fp --radius 2 --size 2048 mols.smi  # hex; --format bits|counts
zig-out/bin/zchem fp --type pattern mols.smi          # or rdkit, maccs, atompair, torsion
zig-out/bin/zchem fp --features --chirality mols.smi  # FCFP4 with stereo
zig-out/bin/zchem sim 'OC(=O)c1ccccc1O' mols.smi
# 0.4483	CC(=O)Oc1ccccc1C(=O)O aspirin
echo 'C/C=C/[C@H](N)C(=O)O' | zig-out/bin/zchem cip
# 3:S 1-2:E	C/C=C/[C@H](N)C(=O)O
echo 'C[C@@H](O)[C@@H](F)C |o1:1,o1:3| rac' | zig-out/bin/zchem canon --cx
# C[C@@H](O)[C@H](C)F |o1:1,3| rac
```

Every command reads one SMILES per line and copies the rest of each line
through; a CXSMILES block `|...|` right after the SMILES is read as part of
the molecule, and `canon --cx` (or `convert --cx`) writes one. For SMILES
written by RDKit, add `--smiles-dialect rdkit`: RDKit and
OpenSMILES disagree on a stereocentre with a lone pair and one ring-closure
digit (`C[S@+]1CCCC1C`), and zchem follows OpenSMILES unless told otherwise
(`ParseOptions.smiles_dialect` in the library; see
[docs/rdkit-differences.md](docs/rdkit-differences.md)). `desc` writes one column per descriptor, `fp` a fingerprint (Morgan
unless `--type` says otherwise) and `sim` the Tanimoto (or `--dice`,
`--tversky A,B`, `--metric NAME`) similarity of Morgan fingerprints to a query. `cip` writes the CIP descriptor
of every stereocentre (by atom number, from 0) and stereo double bond (by the
numbers of its two atoms). `match` filters a
file by a SMARTS pattern, like `grep`:

```bash
zchem match '[CX3](=O)[OX2H1]' molecules.smi      # lines containing a carboxylic acid
zchem match -v 'a' molecules.smi                  # lines without aromatic atoms
zchem match --count 'c1ccccc1' molecules.smi      # every line, preceded by its number of matches
zchem match --count -f patterns.txt molecules.smi # one count column per pattern
```

See `zchem --help` for options.

`convert` reads and writes SD/Mol files:

```bash
zig-out/bin/zchem convert ligands.sdf                 # SD file to canonical SMILES
zig-out/bin/zchem convert ligands.sdf -o clean.sdf    # read, perceive, write back
zig-out/bin/zchem convert --in smi --out sdf < molecules.smi > molecules.sdf
```

XYZ, Tripos Mol2 and PDB files (small molecules: `HETATM`/`ATOM` and
`CONECT` records) are read and written too. XYZ files have no bonds: they
are found from the distances, and bond orders and charges for the net
charge given with `--charge` (default 0, `auto` for as few charges as
possible), as RDKit's `rdDetermineBonds` does; stereo comes from the
geometry. Mol2 aromatic bonds and charged groups and PDB files without bond
orders go through the same solver. To write every hydrogen, keep them with
`--keep-hs`:

```bash
zig-out/bin/zchem convert --charge -1 ligand.xyz          # XYZ to canonical SMILES
zig-out/bin/zchem convert docked.mol2 -o docked.sdf       # every molecule of a Mol2 file
zig-out/bin/zchem embed molecules.smi | zig-out/bin/zchem convert --in sdf --keep-hs -o molecules.mol2
```

`zchem convert` picks the formats from the file extensions (`.smi`, `.sdf`,
`.mol`, `.xyz`, `.mol2`, `.pdb`, `.cdxml`, `.mrv`) or from `--in` and `--out`
(also `seq`, `fasta` and `helm` for peptide and nucleic acid sequences, with
`--flavor`; CDXML is read only). Records that cannot be read are reported
on standard error and skipped. Molecules read from SMILES are drawn in 2D for
SD output, with wedge bonds for their stereocentres; stereo the drawing
cannot show is reported on standard error, and `--no-coords` writes all atoms
at the origin instead. See `zchem --help` for options.

`embed` generates a 3D conformer of each SMILES, with all hydrogens, and
writes an SD file; `uff` reads such a file and reports UFF energies:

```bash
echo 'C[C@H](N)C(=O)O alanine' | zig-out/bin/zchem embed > alanine.sdf
zig-out/bin/zchem embed --seed 7 --conformers 10 molecules.smi   # the best of ten, by UFF energy
zig-out/bin/zchem embed --no-optimize molecules.smi              # distance geometry only
zig-out/bin/zchem uff alanine.sdf                  # energy, its terms and the atom types, as TSV
zig-out/bin/zchem uff --optimize ligands.sdf       # the records with their geometry optimized
zig-out/bin/zchem mmff --variant mmff94s alanine.sdf  # MMFF energy by term, atom types, partial charges
zig-out/bin/zchem embed --force-field mmff94 molecules.smi  # conformers optimized with MMFF94
zig-out/bin/zchem embed --conformers 20 --all --prune-rms 0.5 molecules.smi  # a pruned conformer set
zig-out/bin/zchem desc3d conformers.sdf            # PMI1-3, NPR1-2, ..., PBF as TSV
zig-out/bin/zchem desc3d-vec --type getaway conformers.sdf  # also autocorr3d, rdf, morse, whim; autocorr2d on SMILES
zig-out/bin/zchem sasa --per-atom conformers.sdf   # Shrake-Rupley accessible area; zchem dclv for the DCLV volume
zig-out/bin/zchem rms --heavy ref.sdf probe.sdf    # best RMSD over the symmetries, record by record
zig-out/bin/zchem addhs heavy_atoms.sdf            # hydrogens placed on existing coordinates
zig-out/bin/zchem usr --cat conformers.sdf         # USRCAT, 60 numbers per record
zig-out/bin/zchem shape a.sdf b.sdf                # shape Tanimoto distance of two placed conformers
zig-out/bin/zchem orient conformers.sdf            # records on their principal axes
zig-out/bin/zchem setgeom --dihedral 0 1 2 3 60 conformers.sdf
zig-out/bin/zchem network --brics mols.smi         # scaffold network: node and edge lines
```

The same seed gives the same coordinates. A conformer is only written when
the stereo read back from its coordinates is that of the SMILES; a molecule
for which none is found is reported on standard error and left out. A
molecule with an atom UFF has no type for (most metals in unusual
coordination, dummy atoms) is written as distance geometry leaves it, with a
note on standard error.

`standardize` writes the canonical SMILES of a standardized form of each
molecule:

```bash
echo 'C[C@H]([NH3+])C(=O)[O-].[Na+].[Cl-] salt' | zig-out/bin/zchem standardize --parent charge
# C[C@H](N)C(=O)O salt
zig-out/bin/zchem standardize --largest-fragment molecules.smi   # strip counter-ions and solvents
zig-out/bin/zchem standardize --uncharge molecules.smi           # neutralize, keep every fragment
zig-out/bin/zchem standardize --parent charge --no-stereo --no-isotopes molecules.smi
echo 'CS(=O)CC[N+](=O)[O-]' | zig-out/bin/zchem standardize --normalize
# C[S+]([O-])CC[N+]([O-])=O
echo 'CC(=O)O[Zn]OC(C)=O' | zig-out/bin/zchem standardize --disconnect-metals
# CC([O-])=O.CC([O-])=O.[Zn+2]
zig-out/bin/zchem standardize --cleanup molecules.smi           # RDKit's Cleanup
zig-out/bin/zchem standardize --parent super molecules.smi      # charge, isotope, stereo, tautomer parent
echo 'Oc1ccccn1' | zig-out/bin/zchem standardize --tautomer
# O=c1cccc[nH]1
echo 'CC(=O)C' | zig-out/bin/zchem tautomers
# C=C(C)O CC(C)=O	completed
```

`protonate` writes the protonation states of each molecule at a pH range,
one line per state (Dimorphite-DL's site table and method); `selfies` and
`deepsmiles` write the two string encodings and read them back with
`--decode`.

```bash
echo 'NCCCCC(=O)O lys' | zig-out/bin/zchem protonate --min-ph 6.4 --max-ph 8.4
# [NH3+]CCCCC([O-])=O lys
zig-out/bin/zchem protonate --sites molecules.smi   # sites, pKa ranges and states
echo 'c1ccccc1O phenol' | zig-out/bin/zchem selfies
# [O][C][=C][C][=C][C][=C][Ring1][=Branch1] phenol
echo '[C][C][=Branch1][C][=O][O]' | zig-out/bin/zchem selfies --decode
# CC(=O)O
echo 'c1ccccc1O' | zig-out/bin/zchem deepsmiles        # of the canonical Oc1ccccc1
# Occcccc6
zig-out/bin/zchem convert --out selfies molecules.smi
```

`react` applies a reaction SMARTS to the molecules of each line and writes
one line per product set, the products joined by `.`. A reaction with
several reactant templates reads that many SMILES per line, separated by
blanks or tabs; whatever follows is copied after every product set.

```bash
echo 'CC(=O)O NCc1ccccc1 amide' | zig-out/bin/zchem react '[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]'
# CC(=O)NCc1ccccc1 amide
echo 'C[C@H](Br)CC' | zig-out/bin/zchem react '[C@:1][Br]>>[C@@:1]O'       # SN2 with inversion
# CC[C@@H](C)O
echo 'CC(=O)OCC' | zig-out/bin/zchem react '[C:1](=[O:2])[O:3][C:4]>>[C:1](=[O:2])O.[O:3][C:4]'
# CC(=O)O.CCO
zig-out/bin/zchem react --unique '[c:1][Cl,Br,I].[c:2]B(O)O>>[c:1]-[c:2]' pairs.smi
```

Each combination of matches gives a product set, so a symmetric reactant
gives the same set more than once unless `--unique` is given. Products are
sanitized; a set with a product that is not a valid molecule is reported on
standard error and left out, and `--no-sanitize` writes the products as the
reaction leaves them.

`--largest-fragment`, `--uncharge` and `--normalize` are RDKit's
`LargestFragmentChooser`, `Uncharger` and `Normalizer`; `--cleanup` is its
`Cleanup` (metals disconnected, functional groups normalized, acids
reionized) and `--parent KIND` its parents, which run the clean-up first
unless `--skip-standardize` is given. `--prefer-organic`, `--force` and `--protonation-only` are
the options of the same names in RDKit. The largest fragment is the one with
the most atoms *counting hydrogens*, as in RDKit, so ethylamine beats
trifluoroacetic acid.

`ccd` builds every component of a file in the wwPDB Chemical Component
Dictionary format from its atom and bond tables, with stereo read from the
ideal (or model) coordinates:

```bash
gzip -dc components.cif.gz | zig-out/bin/zchem ccd > components.smi   # "SMILES<TAB>id" per component
zig-out/bin/zchem ccd --keep-invalid prdcc-all.cif                    # bare graph where valences fail
```

Fingerprint index files (format and algorithms in
[docs/fpindex.md](docs/fpindex.md)):

```bash
zig-out/bin/zchem index build molecules.smi -o molecules.zfp --threads 0   # Morgan r=2, 2048 bits
zig-out/bin/zchem index search molecules.zfp --query 'c1ccccc1C(=O)O' --threshold 0.7
zig-out/bin/zchem index search molecules.zfp --queries queries.smi --k 10 --threads 0
zig-out/bin/zchem index build molecules.smi -o pattern.zfp --type pattern
zig-out/bin/zchem index search pattern.zfp --query 'c1ccccc1[OX2H]' --substructure
```

```bash
zig-out/bin/zchem embed --conformers 50 --all --force-field mmff94 molecules.smi > confs.sdf
zig-out/bin/zchem conformers cluster confs.sdf --rms 0.5 -o representatives.sdf
zig-out/bin/zchem conformers boltzmann confs.sdf --temperature 298.15 --window 5
zig-out/bin/zchem torsion-scan --atoms 0,1,2,3 --step 10 --force-field mmff94 molecule.sdf
zig-out/bin/zchem rotor-search --max-rotors 4 molecules.smi > rotor_conformers.sdf
```

## Library

```zig
const zchem = @import("zchem");

var mol = try zchem.parseSmiles(allocator, "c1ccccc1O", .{});
defer mol.deinit();
const smiles = try zchem.writeSmiles(allocator, &mol, .{});
defer allocator.free(smiles);

const weight = zchem.descriptors.molWeight(&mol);
const tpsa = try zchem.descriptors.tpsa(&mol, .{});

const a = try zchem.fingerprint.morganBitVector(2048, allocator, &mol, .{ .radius = 2 });
const similarity = a.tanimoto(&a);
const fcfp = try zchem.fingerprint.morganBitVector(2048, allocator, &mol, .{ .features = true });
const pairs = try zchem.fingerprint.atom_pair.bitVector(2048, allocator, &mol, .{});
var torsions = try zchem.fingerprint.torsion.counts(allocator, &mol, .{ .include_chirality = true });
defer torsions.deinit();

// Pattern tables are compiled once and reused for every molecule.
var crippen = try zchem.crippen.Model.init(allocator);
defer crippen.deinit();
const logp = (try crippen.calc(allocator, &mol)).logp;
var qed_model = try zchem.qed.Model.init(allocator);
defer qed_model.deinit();
const qed = try qed_model.calc(allocator, &mol, &crippen, zchem.qed.weights_mean);
const balaban = try zchem.topological.balabanJ(allocator, &mol);
const asa = try zchem.surface.labuteAsa(allocator, &mol);

// mordred's 2D descriptors, `zchem.mordred.names` in mordred's order.
var mordred = try zchem.mordred.Calculator.init(allocator);
defer mordred.deinit();
const values = try mordred.calcAll(allocator, &mol); // []zchem.mordred.Value
defer allocator.free(values);

var scaffold = try zchem.scaffold.murckoScaffold(allocator, &mol);
defer scaffold.deinit();

var brics = try zchem.brics.Brics.init(allocator);
defer brics.deinit();
const fragments = try brics.decompose(allocator, &mol, .{}); // sorted SMILES
defer zchem.brics.freeSmiles(allocator, fragments);
var isomers = try zchem.stereoisomers.enumerate(allocator, &mol, .{});
defer isomers.deinit();
// rdMolHash functions; the v2 tautomer hashes and the registration hash
// share the compiled patterns of a `molhash.Model`
const taut = try zchem.molhash.hash(allocator, &mol, .het_atom_tautomer, .{});
defer allocator.free(taut);
var model = try zchem.molhash.Model.init(allocator);
defer model.deinit();
const reg = try zchem.reghash.getMolHash(allocator, &model, &mol, .all_layers, .{}); // [40]u8

var screen = try zchem.fingerprint.pattern.Generator.init(allocator);
defer screen.deinit();
const pattern_fp = try screen.bitVector(2048, allocator, &mol);
const rdkit_fp = try zchem.fingerprint.rdkit.bitVector(2048, allocator, &mol, .{});
var maccs = try zchem.fingerprint.maccs.Generator.init(allocator);
defer maccs.deinit();
const keys = try maccs.bits(allocator, &mol);

// From tables: atoms, bonds and optional 3D coordinates for stereo.
var water = try zchem.buildMol(allocator, &.{.{ .atomic_num = 8, .hydrogens = 2 }}, &.{}, .{});
defer water.deinit();

var phenol = try zchem.parseSmarts(allocator, "c[OX2H]", .{});
defer phenol.deinit();
if (try zchem.hasSubstructMatch(allocator, &mol, &phenol, .{})) {
    var matches = try zchem.getSubstructMatches(allocator, &mol, &phenol, .{});
    defer matches.deinit();
    for (0..matches.len()) |i| std.debug.print("{any}\n", .{matches.get(i)});

// Standardization: the neutral form of the largest fragment.
var uncharger = try zchem.standardize.Uncharger.init(allocator);
defer uncharger.deinit();
var parent = try zchem.standardize.chargeParent(&uncharger, allocator, &mol, .{});
defer parent.deinit();

// RDKit's Cleanup and parents (FragmentParent, ChargeParent, ..., SuperParent),
// and the canonical tautomer.
var standardizer = try zchem.standardize.Standardizer.init(allocator, .{});
defer standardizer.deinit();
var super = try standardizer.parent(allocator, &mol, .super, false);
defer super.deinit();
var te = try zchem.tautomer.TautomerEnumerator.init(allocator, .{});
defer te.deinit();
var canonical_tautomer = try te.canonicalize(allocator, &mol);
defer canonical_tautomer.deinit();
// A 3D conformer: a new molecule with explicit hydrogens and coordinates.
var info: zchem.embed.Diagnostic = .{};
var conformer = zchem.embed.embed(allocator, &mol, .{ .seed = 42, .diagnostic = &info }) catch |err| switch (err) {
    error.EmbedFailed => return, // no conformer with the stereo of the input; info says what was tried
    error.OutOfMemory => return err,
};
defer conformer.deinit();
// UFF on any molecule with explicit hydrogens and 3D coordinates.
const energy = try zchem.forcefield.uff.energy(allocator, &conformer, .{});
const result = try zchem.forcefield.uff.optimize(allocator, &conformer, .{ .max_iterations = 500 });
// MMFF94 (or .variant = .mmff94s): energy by kind of term, partial charges.
const terms = try zchem.forcefield.mmff.energyTerms(allocator, &conformer, .{ .variant = .mmff94 });
const charges = try zchem.forcefield.mmff.partialCharges(allocator, &conformer);
defer allocator.free(charges);
var with_hs = try mol.clone(allocator);
defer with_hs.deinit();
try zchem.hydrogens.addHs(&with_hs);

// CXSMILES: coordinates, enhanced stereo groups (mol.stereo_groups), ...
var racemate = try zchem.parseSmiles(allocator, "C[C@H](N)C(=O)O |&1:1|", .{});
defer racemate.deinit();
const cx = try zchem.writeSmiles(allocator, &racemate, .{ .cx = true });
defer allocator.free(cx);

// Reactions: every product set of an amide coupling.
var rxn = try zchem.reaction.Reaction.parse(allocator, "[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]", null);
defer rxn.deinit();
var sets = try rxn.runReactants(allocator, &.{ &acid, &amine }, .{});
defer sets.deinit();
for (0..sets.len()) |i| {
    for (sets.get(i)) |*product| {
        // Products are not sanitized, as in RDKit.
        zchem.reaction.sanitizeProduct(allocator, product) catch continue;
        const product_smiles = try zchem.writeSmiles(allocator, product, .{});
        defer allocator.free(product_smiles);
    }
}

var from_file = try zchem.parseMolfile(allocator, molfile_text, .{});
defer from_file.deinit();
const molblock = try zchem.writeMolfile(allocator, &from_file, .{ .name = "ligand" });
defer allocator.free(molblock);

var reader = zchem.SdfReader.init(allocator, &file_reader.interface, .{});
defer reader.deinit();
while (true) {
    var record = reader.next() catch |err| switch (err) {
        error.ReadFailed, error.StreamTooLong, error.OutOfMemory => return err,
        else => continue, // bad record: reader.diagnostic says why
    } orelse break;
    defer record.deinit();
    // record.mol, record.name, record.fields, record.get("KEY")
}
```

## C interface

`zig build lib` installs `libzchem.a`, the shared library and `zchem.h`
under `zig-out`. Handles are opaque, strings come back `malloc`ed, and
errors are a NULL or negative return plus `zchem_last_error()`:

```c
#include <zchem.h>

zchem_mol *mol = zchem_mol_from_smiles("OC(=O)c1ccccc1OC(C)=O", 21);
if (!mol) { fprintf(stderr, "%s\n", zchem_last_error()); return 1; }
char *smiles = zchem_mol_to_smiles(mol, ZCHEM_SMILES_DEFAULT); /* canonical */
double logp;
zchem_mol_descriptor(mol, ZCHEM_CRIPPEN_LOGP, &logp);

zchem_query *acid = zchem_query_from_smarts("C(=O)[OH]", 9);
int found = zchem_has_substruct_match(mol, acid, ZCHEM_MATCH_DEFAULT);

zchem_free(smiles);
zchem_query_free(acid);
zchem_mol_free(mol);
```

The header documents every function: conversion (SMILES, Molfile, binary),
atom and bond tables, coordinates, CIP labels, standardization, descriptors,
substructure search, fingerprints and similarity. Any language with a C FFI can load the
shared library; `capi/test.c` is a complete example.

## Build

Requires Zig 0.16.

```bash
zig build                          # debug build, binary in zig-out/bin/zchem
zig build -Doptimize=ReleaseFast   # optimized build
zig build test --summary all       # unit tests
zig build pg -Dpg-config=$(which pg_config)   # PostgreSQL extension, see pg/README.md
zig build lib                      # libzchem and zchem.h (C interface)
zig build test-c                   # tests of the C interface
zig build wasm                     # zig-out/wasm/zchem.wasm, see web/README.md
zig build test-wasm                # build it and run web/test.mjs with Node
```

InChI is opt-in: clone the IUPAC InChI repository (release 1.07.2 or later,
tested with 1.07.5) and pass its path. The library is compiled with Zig's C
compiler and linked statically, so it cross-compiles like the rest; without
the option nothing of it is needed and `zchem.inchi` returns
`error.InchiNotAvailable`.

```bash
git clone --branch v1.07.5 https://github.com/IUPAC-InChI/InChI ~/src/InChI
zig build -Doptimize=ReleaseFast -Dinchi=$HOME/src/InChI
echo 'C[C@H](N)C(=O)O alanine' | zig-out/bin/zchem inchi --key
# InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1	QNAYBMKLOCPYGJ-REOHCLBHSA-N alanine
zig build test --summary all -Dinchi=$HOME/src/InChI   # unit tests with InChI
```

## Validation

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
[docs/rdkit-differences.md](docs/rdkit-differences.md).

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
[docs/rdkit-differences.md](docs/rdkit-differences.md).

`scripts/compare_fragmentation.py` compares BRICS, RECAP and stereoisomer
enumeration with RDKit on the 47,490 organic CCD molecules: the BRICS and
RECAP fragments agree for all (three intermediate BRICS nodes are written
with ring stereo marks on other atoms), the stereoisomers for all but 124,
nearly all cages whose bridgeheads RDKit enumerates; see
[docs/rdkit-differences.md](docs/rdkit-differences.md).

`scripts/compare_mordred.py` compares `zchem mordred` with mordredcommunity
2.0.7 (RDKit 2026.09.2). On a random sample of 10,000 CCD molecules all 1,613
descriptors agree to 1e-9 (eigenvalue-based ones and the centred
autocorrelations to 1e-6) except for three groups: InformationContent on 8%
of the molecules, which depends on the Kekulé structure RDKit picks (RDKit's
own `canonical` switch changes it for 7%); ring counts of macrocycles; and
metal complexes. `zchem mordred` computes the sample in 32 s on one thread,
mordred in 500 s on ten processes (about 35 times faster per core). Details
in [docs/mordred-differences.md](docs/mordred-differences.md).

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
has the InChI of the embedded molecule for all but 34 (16 of them another
resonance form, 16 stereo at cage atoms and resonance-dependent double
bonds) and never depends on the atom order but for one sulfuranide;
RDKit's `DetermineBonds` fails on 154 and differs on 166 more. PDB and
Mol2 reading differ on 11.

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
instead), no InChI changes, and 12 blocks (aromaticity in rhodamine-like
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
[docs/rdkit-differences.md](docs/rdkit-differences.md) for what differs by
design: no torsion-angle preferences as in ETKDG, chairs and stretched
chains instead.

`scripts/compare_desc3d_vectors.py` checks RDKit's 3D descriptor vectors
(AUTOCORR3D, RDF, MORSE, WHIM, GETAWAY, AUTOCORR2D, Coulomb matrix), SASA and
DCLV element by element on 1,500 embedded molecules (see "3D descriptor
vectors, accessible surface area and DCLV" in
[docs/rdkit-differences.md](docs/rdkit-differences.md)).

`scripts/compare_3d.py` checks the 3D descriptors, RMSD and hydrogen
placement on conformers RDKit makes, and zchem's conformer sets for
determinism, pruning and stereo (see "Alignment, RMSD, conformer sets and
3D descriptors" in [docs/rdkit-differences.md](docs/rdkit-differences.md)).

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
sanitize its own product. No pair differs otherwise, and no zchem result
depends on the atom order. The normalizer gives the same molecule as
RDKit's for 51,231 of 51,233 inputs (the CCD and 2,003 charged or
denormalized forms); in the other two a transform fits at competing places
and each toolkit takes the product that sorts first in its own canonical
SMILES. See "Reactions" in [docs/rdkit-differences.md](docs/rdkit-differences.md).

## Performance

Reading, perceiving and writing canonical SMILES for the 49,540 CCD
components takes 1.0 s on an Apple M2 Max (single thread, `ReleaseFast`),
about 50,000 molecules per second. RDKit 2026.09.2 needs 5.8 s for the same
work from Python (`scripts/bench.py`).

`--threads 0` spreads the line commands over all cores: `zchem desc` on the
49,540 CCD SMILES takes 15.0 s on one thread, 3.8 s on 4 and 1.75 s on 12
(8 performance and 4 efficiency cores); `zchem canon` 0.98 s and 0.12 s.

The fingerprint index, on 1,000,000 SMILES (the CCD from OpenEye and CACTVS
plus RDKit-made variants; `scripts/bench_index.py`), Morgan radius 2, 2048
bits, a 327 MiB index:

| | 1 thread | 12 threads |
|---|---:|---:|
| build (parse, fingerprint, sort, write) | 72,800 lines/s | 473,000 lines/s |
| threshold 0.7, 1,000 queries | 286 queries/s | 2,440 queries/s |
| k = 10, 1,000 queries | 211 queries/s | 1,730 queries/s |

RDKit's `BulkTanimotoSimilarity` over the same bit vectors in memory
manages 6.4 queries per second, and `MolFromSmiles` with a Morgan
fingerprint 9,600 lines per second. One search scans about 5.5 ns per
target on a core (the popcount of 2048 bits); on a large index several
threads saturate memory bandwidth, which `--queries` offsets by scoring
blocks of 16 queries per pass (on 12 threads 8.5 times the single thread,
where one query per thread reached 4 times). A single query in its own process takes 10 to 15 ms, most of
it opening the index and touching its pages.

Large and awkward input is handled in close to linear time: a 50,000-atom
alkane, 50,000 methane molecules in one SMILES, a 6,400-residue peptide, a
graphene flake of 75,000 atoms or a diamond lattice of 110,000 each take
under a second. `scripts/stress.py` generates such families (chains,
fragments, dendrimers, fused ring grids, tubes, cages, polyenes, symmetric
ring stereo) at growing sizes and reports time, peak memory and the scaling
exponent. Where a fixed limit applies instead (rings of thousands of atoms
around a belt, aromaticity of more than 300 fused rings, highly symmetric
ring stereo), it is listed under "Limits on large input" in
[docs/rdkit-differences.md](docs/rdkit-differences.md).

## License

MIT. Element data and several algorithms are derived from RDKit (BSD-3-Clause);
see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
