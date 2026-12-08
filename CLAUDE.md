# zchem

Cheminformatics toolkit in Zig (RDKit-like).

## Build & test

```bash
zig build
zig build test --summary all
zig build test --summary all -Dinchi=$HOME/ghq/github.com/IUPAC-InChI/InChI
zig build test-c
zig build test-cli
zig build lib -Doptimize=ReleaseSafe && (cd python && uv run pytest)
zig build test-wasm
uv run --with ruff ruff check scripts && uv run --with ruff ruff format --check scripts
```

`-Dinchi=PATH` (a checkout of IUPAC-InChI/InChI, tag v1.07.5) compiles the
InChI library into the `zchem` module; without it `zchem.inchi` returns
`error.InchiNotAvailable`. Both test runs must pass. The same option gives
`libzchem` (C and Python) its InChI functions (`zig build lib -Dinchi=PATH`
also installs `libinchi.a`, which `libzchem.a` needs; `zig build test-c
-Dinchi=PATH` and the Python tests then run the InChI checks); the wasm
module has InChI with `zig build wasm -Dwasm-inchi -Dinchi=PATH`.

`zig build test` also runs the tests in `src/main.zig` and the `src/cli_*.zig`
files (the `test` block at the end of `main.zig` imports them).
`zig build test-cli` runs `scripts/check_cli.py` on the debug binary: exit
statuses, messages and files around the command line tool's input and
output (an output file that is an input file, closed standard output,
broken pipes, unreadable inputs, option values out of range).

Linux: `zig build test-bin -Dtarget=aarch64-linux-musl` installs the unit
tests as `zig-out/bin/zchem-test` without running them (`-Dtest-filter=TEXT`
keeps the tests whose names contain TEXT, for `test` too);
`scripts/check_linux.py` (see "Validation") runs them in a container and
compares command output with the macOS build. Windows has not been run.

Zig 0.17: `std.ArrayList` is unmanaged (pass the allocator to every call),
I/O goes through `std.Io` and `main` takes `std.process.Init`. There is no
`**` (use `@splat`), `@typeInfo` lists fields as `field_names` /
`field_types`, and `@hasDecl` sees only `pub` declarations, so an optional
hook a generic function looks for (`begin`, `thread_safe`, `after`) must be
`pub` or it is silently skipped.

CI (`.github/workflows/ci.yml`) runs on pull requests and on pushes to
`main`: `zig build test`, `test-cli` and `test-c` on Linux and macOS (`test`
does not run `scripts/check_cli.py`; `test-cli` is its own step there), the
tests with InChI, the user guide (`test-guide`, `check-docs`), `test-wasm`,
ruff on `scripts`, the Python bindings, the wheels (built on Linux, each of
the five installed and tested on a runner of its platform, the Intel macOS
one on `macos-26-intel`) and the PostgreSQL extension. It does
not run the comparison scripts below: run locally the ones the change
touches.

User guide: `docs/guide/` (index `docs/guide/README.md`). Every `console`
block is run and compared by `scripts/check_guide.py`
(`zig build check-docs`), and every Zig excerpt comes from a file in
`docs/guide/examples/zig/` that `zig build test-guide` compiles and runs
(`-Dguide=NAME` for one file). A change to a command's output or a public
function the guide uses needs the page updated (`python3
scripts/check_guide.py --update docs/guide/PAGE.md` rewrites expected output
and excerpts); read the diff afterwards.

## Layout

- `src/root.zig` — public API (`parseSmiles`, `writeSmiles`, `parseSmarts`,
  `hasSubstructMatch`, `getSubstructMatches`, `descriptors`, `crippen`,
  `fingerprint`, `cip`, `parseMolfile`, `writeMolfile`, `SdfReader`,
  `SdfWriter`, `buildMol`, `ccd`, `standardize`, `tautomer`, `reaction`, `scaffold`,
  `topological`, `qed`, `gasteiger`, `surface`, `cxsmiles`, `mcs`, `parallel`,
  `fpindex`); `parseSmiles`
  reads a CXSMILES block (`ParseOptions.cx_extensions`, `strict_cx`) and
  `writeSmiles` writes one with `WriteOptions.cx`
- `src/main.zig` — CLI (`zchem canon`, `desc`, `cip`, `fp`, `sim`, `match`,
  `convert`, `ccd`, `standardize`, `tautomers`, `react`, `scaffold`,
  `depict`, `mcs`; `fp --type morgan|pattern|rdkit|maccs|atompair|torsion`,
  `--features`, `--chirality`). A line command whose handler is stateless
  declares `pub const thread_safe = true` (`@hasDecl` sees only public
  declarations) and is listed in
  `Cli.threaded_commands` (then `--threads` works; the commands in
  `src/cli_*.zig` use the same loop through `src/cli_lines.zig`; commands
  that hold their input in memory, or fold molecules into a summary, use
  `src/cli_batch.zig`'s `Runner`); a
  command that writes records is listed in `Cli.file_output_commands` (then `-o` works)
- `src/cli_help.zig` — the help texts: `commands`, one entry per command
  (`name`, `group`, `synopsis`, one-line `summary`, `text` as a multi-line
  string literal). `zchem --help` prints the summaries grouped by topic and
  the rules every command follows; `zchem COMMAND --help` (and `zchem help
  COMMAND`) prints the entry, plus the common options (`--smiles-dialect`,
  `--threads`, `-o`) that `main.zig`'s lists give the command. A command in
  `src/cli_*.zig` that prints its own help has an entry without `text`.
  Adding a command is an entry here plus its dispatch line in `main.zig`
- `src/cli_common.zig` — the name-column rule every line command follows
  (stated in `zchem --help`): SMILES lines copy the rest of the input line,
  tables with a header end in a `name` column (`endRow`), other lines in a
  tab and the name (`endLine`)
- `src/element.zig`, `src/element_data.zig` — periodic table and isotope
  masses (`element_data.zig` is generated by `scripts/gen_elements.py`; do not
  edit by hand)
- `src/mol.zig` — `Mol`, `Atom`, `Bond`, cached ring info, optional
  coordinates (one set per molecule, 2D or 3D), enhanced stereo groups
  (`stereo_groups`; code that removes or renumbers atoms calls
  `remapStereoGroups`, `stereo.cleanup` prunes atoms without a mark)
- `src/smiles_parser.zig` — SMILES reader (graph only, no perception);
  `Dialect` (`ParseOptions.smiles_dialect`, `--smiles-dialect rdkit` on every
  command that reads SMILES) selects RDKit's reading of lone-pair centres
  with a ring-closure digit, default OpenSMILES; `Options.closing_begins`
  lists the ring closures RDKit begins at the closing atom (no bond order
  at the opening digit), which its atropisomer wedges without coordinates
  depend on
- `src/smiles_writer.zig` — SMILES writer (`cx` appends CXSMILES; canonical
  CXSMILES with OR/AND stereo groups writes every inversion of the groups
  and keeps the smallest text)
- `src/cxsmiles.zig` — CXSMILES extension block: `split` (SMILES, block,
  name), `apply` (reads the block onto the raw graph: coordinates, stereo
  groups, radicals, `C:`/`Z:` bonds, wedges), `appendBlock` (writes
  coordinates, radicals, groups in output atom order)
- `src/valence.zig` — explicit/implicit valence, radicals
- `src/rings.zig` — ring perception (relevant cycles, SSSR subset)
- `src/relevant_cycles.zig` — every relevant cycle (all members of each
  family; RDKit's ring set since 2024.03): used only for RDKit-defined
  counts (`RingCount`, ring kinds, `fr_*` SMARTS, Muegge, mordred ring
  counts, `SPS`), never for canonical ranking or aromaticity
- `src/kekulize.zig` — kekulization by graph matching
- `src/aromaticity.zig` — RDKit default aromaticity model (`Rules` select
  the simple and MDL variants for `perceiveWith`)
- `src/aromaticity_models.zig` — `apply(mol, .simple|.mdl|.mmff94|.rdkit)`
  re-perceives a sanitized molecule in place (RDKit's `SetAromaticity`),
  `kekulize` clears the flags; readers still use the default model
- `src/graph.zig` — adjacency, distance (topological, bond-order, 3D) and
  Laplacian matrices, shortest path, paths, subgraphs, atom environments,
  `pathToSubmol`, components, ring accessors per ring set, symmetry classes,
  automorphisms and orbits, `renumberAtoms`; CLI in `src/cli_graph.zig`
  (`zchem aromaticity`, `zchem graph`)
- `src/canon.zig` — canonical ranking, symmetry classes, stereo certificate
- `src/stereo.zig` — stereo perception and clean-up
- `src/potential_stereo.zig` — RDKit's new stereo perception
  (`FindPotentialStereo`, `FindStereo.cpp` function by function) for the
  descriptors defined on it (`SPS`, the s term of Boettcher's complexity);
  not zchem's perception, which it never changes
- `src/cage_locks.zig` — bridgeheads of small bicycles whose configurations
  fix each other (cages: adamantane, norbornane, cubane); `stereo.cleanup`
  inverts a cage's marks together, `stereoisomers` sets them together
- `src/allene.zig` — allene (even cumulene) axes: the tag on the middle
  atom, its reference order, reading it from positions
- `src/atrop.zig` — atropisomers (`Bond.atrop`, RDKit's `STEREOATROPCW`):
  references, RDKit's conventions, the mark from positions
- `src/nontetrahedral.zig` — square planar, trigonal bipyramidal and
  octahedral stereo (`@SP1-3`, `@TB1-20`, `@OH1-30`; `Atom.nontet`, apart
  from the tetrahedral `chiral_tag`): RDKit's swap tables, `reorder` (a
  permutation number for another neighbour order), `minOverTies` (empty
  places and equal monodentate ligands, `ligandHash`, trade places),
  `descriptorIn` (canonical ranking), `carryMarks` (called next to every
  `atrop.carryMarks`), `fromPositions` (3D, RDKit's
  `assignNontetrahedralChiralTypeFrom3D`). Hydrogens on such a centre stay
  atoms; `scripts/compare_nontetrahedral.py` is the differential test
- `src/rdkit_props.zig` — atom and bond values as RDKit's getters report
  them on `MolFromSmiles`'s molecule, with RDKit's enum numbers
  (`zchem.rdkit_props`: `Hybridization`/`hybridization`, following
  `ConjugHybrid.cpp`; `ChiralType`/`chiralTag`, the tag relative to RDKit's
  bond order, which `ParseOptions.rdkit_bond_order` gives: ring closures
  after the other bonds, by ring number; `BondType`, `BondStereo`/
  `bondStereo` with legacy E/Z from `legacy_cip`, `conjugatedBonds`, `mass`,
  `totalDegree`); the CLI is `zchem graph atoms`. Opt-in
  `ParseOptions.rdkit_chiral_tags` / `rdkit_hybridizations` give the marks
  RDKit keeps (`legacy_cip.cleanupLikeRdkit`: RDKit's legacy clean-up run
  on a copy with the marks as read; `graph atoms --rdkit-marks`), not
  zchem's; the molecule returned is the same with or without them.
  `scripts/compare_rdkit_props.py` is the differential test
- `src/hydrogens.zig` — explicit hydrogen removal, and `addHs`, which turns
  the hydrogen counts of a molecule into atoms
- `src/forcefield.zig`, `src/forcefield/uff.zig` — UFF as RDKit implements
  it (`forcefield.uff`): atom typing, terms, energy, gradients, `optimize`;
  needs explicit hydrogens and 3D coordinates. `uff_params.zig` is generated
  by `scripts/gen_uff_params.py`; `src/testdata/uff_reference.sdf` (RDKit
  conformers with RDKit's energies) by `scripts/gen_uff_testdata.py`
- `src/forcefield/mmff.zig` — MMFF94 and MMFF94s as RDKit implements them
  (`forcefield.mmff`, `zchem mmff`): MMFF aromaticity on a Kekule copy of
  the molecule, atom types, formal and partial charges (`Properties`,
  `atomTypes`, `partialCharges`, `hasAllParams`), the seven kinds of term
  with gradients, `optimize`; follows `AtomTyper.cpp`, `Builder.cpp` and
  `Code/ForceField/MMFF` function by function. `mmff_params.zig` is
  generated by `scripts/gen_mmff_params.py` (records keyed in RDKit's lookup
  order); `src/testdata/mmff_reference.sdf` by `scripts/gen_mmff_testdata.py`.
  `embed.Options.force_field` (`zchem embed --force-field`) optimizes with it
- `scripts/compare_mmff.py` — MMFF types, charges and energies against RDKit
- `src/forcefield/bfgs.zig` — BFGS minimizer, a port of RDKit's `BFGSOpt.h`
- `src/forcefield/detmath.zig` — sin, cos, exp and log that give the same
  bits on every platform; the embedder and UFF use these, not `@sin` and
  friends, so that a seed means the same coordinates everywhere
- `src/libm.zig` — `exp`, `log`, `log2`, `log10`, `sin`, `cos`, `pow`, `erf`:
  Zig's compiler_rt functions (musl's; `erf` from musl itself), so that
  results do not depend on
  the C library (on macOS the builtins call libSystem's, which rounds
  differently now and then). Everything outside `detmath.zig` uses these
  instead of `@exp`, `@log`, `@sin`, `@cos`, `@log2`, `@log10` and
  `std.math.pow`/`log2`/`log10`; `scripts/check_linux.py` reports a stray one
- `src/embed.zig` — 3D coordinates (`embed.embed`, `zchem embed`): distance
  bounds, triangle smoothing, metric-matrix embedding in 4D, minimization
  with chirality constraints, a 3D stage with chair and staggered torsions,
  UFF, and a check of the stereo read back from the result
- `scripts/compare_embed.py` — UFF energies and conformers against RDKit
- `embed.embedMultiple` — a `ConformerSet`: conformer k from round k of the
  embedder (its own seed), each optimized, sorted by energy, pruned by
  heavy-atom RMSD over the symmetries; `zchem embed --all --prune-rms T`.
  `embed` must stay byte-identical for a given seed
- Constrained embedding: `embed.boundsMatrix` (public bounds, `Options.bounds`
  to embed a changed one), `Options.coord_map` / `embed.constrained`,
  distance and torsion constraints, extra points (`addCentroid`);
  `src/cli_embed.zig` (`zchem embed --core|--distance|--bounds-matrix`);
  `scripts/compare_constrained_embed.py` (`z_only_fail`, `stereo` and
  `outside` must stay at 0). With no constraint the default path is
  untouched (`Options.constrained()`)
- `src/embed_torsions.zig` — ETKDG's experimental torsion preferences
  (`embed.torsion_preferences`; port of RDKit's `TorsionPreferences.cpp`):
  `Model` (compiled patterns of `Tables.etkdg_v3` / `.sr_etkdg_v3`),
  `experimentalTorsions` (`GetExperimentalTorsions`), `collect` (with the
  basic-knowledge terms). `embed.Options.torsions = .etkdg_v3` puts them in
  RDKit's 3D force field (`EtkField` in `embed.zig`); `zchem embed
  --torsions etkdg_v3`, `--exp-torsions`. The default `.zchem` must stay
  byte-identical
- `src/embed_torsions_data.zig` — the tables, generated by
  `scripts/gen_torsion_prefs.py` from RDKit's `torsionData/*.in` (do not
  edit by hand)
- `src/align.zig` — superposition (`zchem.alignment`; `align` is a keyword):
  `alignPoints` (RDKit's quaternion `AlignPoints`), `alignMol`,
  `findMatches` (probe as a substructure of the reference, all maps,
  terminal groups symmetrized), `bestAlignment` / `bestRms` (`GetBestRMS`),
  `bestRmsInPlace` (`CalcRMS`); `zchem rms`
- `src/small_eigen.zig` — Jacobi eigen-solver for 3 x 3 and 4 x 4 symmetric
  matrices
- `src/descriptors3d.zig` — RDKit's `Descriptors3D` (PMI, NPR, radius of
  gyration, inertial shape factor, eccentricity, asphericity, spherocity,
  PBF); `zchem desc3d`
- `hydrogens.addHsWithCoords` — `addHs` with each hydrogen placed from the
  coordinates (RDKit's `setTerminalAtomCoords`); `zchem addhs`
- `scripts/compare_3d.py` — 3D descriptors, RMSD, hydrogen placement and
  conformer sets against RDKit
- `src/usr.zig` — USR and USRCAT (`usr`, `usrcat` with a compiled
  `Model`, `score`, the distance-distribution helpers); `zchem usr`,
  `zchem usrscore`
- `src/shape.zig` — `Grid` (RDKit's `UniformGrid3D`), `encodeShape`,
  `tanimotoDist`, `tverskyIndex`, `protrudeDist` on molecules as placed,
  `orientedTanimotoDist`; `zchem shape`
- `src/mol_transforms.zig` — centroid, principal axes,
  `computeCanonicalTransform` / `canonicalizeConformer` (Eigen's solver
  repeated for RDKit's axis signs), bond length, angle and dihedral getters
  and setters; `zchem orient`, `zchem setgeom`
- `src/scaffold_network.zig` — `Generator` (compiled `Params` with
  RDKit's defaults, `Params.brics()`), `Network` (nodes, counts,
  mol_counts, edges); `zchem network`
- `scripts/compare_shape.py` — USR/USRCAT, shape distances, transforms and
  scaffold networks against RDKit
- `src/tfd.zig` — torsion fingerprints (`zchem.tfd`, RDKit's
  `TorsionFingerprints.py` function by function): `torsionLists`,
  `torsionAngles`, `torsionWeights`, `tfd`, `tfdBetweenConformers`,
  `tfdBetweenMolecules`, `tfdMatrix`; `zchem tfd REF.sdf [PROBE.sdf]`
- `scripts/compare_torsions.py` — TFD (parts `tfd`, `matrix`), ETKDG
  torsions (`prefs`, `quality`) and Open3DAlign (`o3a`) against RDKit
- `src/o3a.zig` — Open3DAlign (`zchem.o3a`, port of RDKit's
  `O3AAlignMolecules.cpp`): distance histograms, the Jonker-Volgenant
  assignment (`Lap`), the SDM pair lists and the progressive superposition;
  `computeMmff` (`GetO3A`), `computeCrippen` (`GetCrippenO3A`),
  `Result.apply` (`Align`); `zchem align --o3a|--crippen REF.sdf PROBE.sdf`.
  `src/o3a_data.zig` (the MMFF type similarity table) is generated by
  `scripts/gen_o3a_data.py`
- `src/molfile.zig` — MDL Molfile reader and writer (V2000, V3000)
- `src/sdf.zig` — SD file record reader and writer
- `src/determine_bonds.zig` — bonds from 3D coordinates (RDKit's
  `rdDetermineBonds`): `connect` (distance rule), `assignOrders` (bond
  orders and charges for a net charge: costed valence states, iterative
  deepening in canonical order, b-matching per conjugated system; capped
  by `max_steps`), `determineBonds` on a `Mol`, `clearResonanceStereo`
- `src/xml.zig`, `src/cdxml.zig`, `src/mrv.zig`, `src/sequence.zig` — a small
  XML reader, ChemDraw CDXML (read; nicknames expanded; ChemDraw's CIP
  labels and `NeedsClean` hydrogen counts as RDKit's ChemDraw-library
  reader, `External/ChemDraw`, reads them; `cdxml.parseReactions`, one
  reaction per scheme step, `zchem rxn convert --from cdxml`), Marvin MRV
  (read, write) and peptide/nucleic acid sequences, FASTA and HELM (read
  and write; the residue of each atom is a side table, `sequence.AtomInfo`);
  `zchem convert --in cdxml|mrv|seq|fasta|helm`, `--out mrv|seq|fasta|helm`
  (`--out mrv` writes one `cml` with an `MDocument` per molecule:
  `mrv.header`, `writeDocument`, `footer`); `mrv.parseQuery` and
  `cdxml.parseQueries` read query bonds and atoms as queries (`zchem
  smarts --from-mol FILE.mrv|FILE.cdxml`, `zchem match --query-mol`);
  `mrv.parseRaw` keeps the repeat units (`zchem enumerate FILE.mrv`);
  `scripts/compare_more_formats.py` (`--only cdxml,mrv,seq`) compares them
  with RDKit (CDXML: molecules and reactions), see `docs/rdkit-differences.md`
- `src/mrv_sgroup.zig` — the molecule tree of a Marvin document and
  RDKit's `prepSgroupsForRDKit` (`MarvinDefs.cpp`, function by function):
  `read` (nested `molecule` elements by `role`), `prepare` (contracted
  superatoms expanded, multiple groups replicated, multicenter dummy atoms
  removed; groups are found by `id`, the first with that `id`, as RDKit
  does), `summarize`; used for molecules and reaction templates
- `src/mrv_sgroup_write.zig` — the other direction, RDKit's
  `processSgroupsFromRDKit`: the tree a Marvin file needs for the S-groups
  of a flat molecule (superatoms contracted to an `R` atom and a molecule of
  their own, multiple groups to one copy, groups nested, everything
  numbered). `mrv.parseWithSgroups` reads a molecule with its groups
  (`mrv.Sgroup`, indices of the molecule), `mrv.WriteOptions.sgroups`
  writes them; `zchem convert --in mrv --out mrv` keeps them. Three spots
  are marked "Deliberately not RDKit": RDKit writes blocks there that it
  cannot read
- `src/mrv_reaction.zig` — Marvin reactions: `mrv.parseReaction` /
  `parseReactions` / `isReaction` read a `ChemicalReaction` of origin `mdl`
  (templates as for an RXN file; `Details` carries `*`, R groups, query
  bonds and wedges out of `buildMolecule`), `writeReaction` /
  `appendDocument` write RDKit's `ReactionToMrvBlock` (ids counted through
  the reaction, plus signs and arrow placed as `MarvinWriter.cpp` does,
  numbers as `%g`; query atoms and bonds Marvin has no word for are
  refused); `zchem rxn convert --from|--to mrv`; the `mrv` part of
  `scripts/compare_reaction_extras.py` compares them with RDKit
- `src/xyz.zig`, `src/mol2.zig`, `src/pdb.zig` — XYZ (frames; bonds from
  `determine_bonds`), Tripos Mol2 and PDB small-molecule readers and
  writers; each has a `Reader` for files with several records and is
  wired into `zchem convert` (`--charge` for XYZ, `--keep-hs`)
- `src/depict.zig` — 2D coordinate generation (`compute2DCoords`); the
  Molfile writer uses it for molecules without coordinates.
  `depict.Options.fixed` lays a fragment out around atoms with given
  coordinates (ring systems containing some are fitted to them as rigid
  bodies; clean-up never moves them)
- `src/depict_align.zig` — depictions that follow a reference:
  `generateMatching` (RDKit's `GenerateDepictionMatching2DStructure`),
  `matchStructure`/`matchQuery`, `alignDepiction` (`AlignDepict`),
  `straighten` (`StraightenDepiction`, bonds on multiples of 30 degrees)
- `src/svg.zig` — structure drawings as SVG (`svg.write`): Kekule bonds,
  wedges from `coord_stereo.wedgesFromChiralTags`, labels, highlight.
  Optional (default off, plain output byte-identical): atom/bond indices,
  notes, CIP and enhanced stereo labels, wavy bonds, per-atom highlights,
  legend, fixed size (`render` is the one place that lays a drawing out;
  a fixed size puts the legend in a band of its own, `emitFixed`).
  `writeGrid` (`MolsToGridImage`), `writeReaction` (`ReactionToImage`),
  `weightHighlights` (circles for per-atom weights)
- `src/depict_cli.zig` — what `zchem depict` does with each input line
  (drawing, `--align-to`, `--grid`, `--reaction`, `--molfile`, `--weights`);
  `main.zig` only reads the options
- `src/coord_stereo.zig` — stereo from wedges and coordinates, and wedges
  from chiral tags
- `src/builder.zig` — `build`: molecule from atom and bond tables (and 3D
  coordinates); `perceive`, the pipeline every reader with coordinates ends in
- `src/brics_build.zig`, `src/molzip.zig`, `src/mol_enumerator.zig` —
  `BRICSBuild` (generator `Builder`), `Chem.molzip`, and `MolEnumerator`
  (position variation, link nodes, SRUs, from `molfile.Raw.features`); CLI
  in `src/cli_build.zig` (`brics-build`, `molzip`, `enumerate`)
- `scripts/compare_build.py` — differential test of those three against RDKit
- `src/ccd.zig` — components in the wwPDB Chemical Component Dictionary
  format (minimal CIF reading, `Component.toMol`; `fromColumns` builds one
  from the atom and bond columns a database holds, `parseBlock` goes
  through it)
- `src/inchi.zig` — InChI, InChIKey and InChI to molecule through the IUPAC
  library (`fromMol`, `keyFromInchi`, `toMol`; `available` is false without
  `-Dinchi`), after RDKit's `External/INCHI-API/inchi.cpp`: stereo as 0D
  parities from chirality tags and cis/trans marks; `src/inchi_cleanup.zig`
  ports RDKit's clean-up of reconstructed structures; `src/inchi_shim.c`
  (built with the library) gives its version and struct sizes,
  `src/inchi_compat` a header Zig's macOS cross headers lack; the CLI is
  `zchem inchi` and `convert --in/--out inchi`
- `scripts/compare_inchi.py` — zchem's InChI against RDKit's, the CCD's,
  round trip and order independence
- `src/serialize.zig` — compact binary form of a perceived molecule
  (`serialize.write`, `serialize.read`); what the PostgreSQL extension stores
- `src/parallel.zig` — `Pool` (workers as `Io.Group.concurrent` tasks plus
  the caller, per-worker arenas), `forEach`, `map`, `LineChunks` and
  `streamLines` (chunked, output in input order). `--threads` in
  `main.zig`: `Cli.forEachLine` hands handlers that declare `thread_safe`
  (`molecule` takes `*const`; messages and failures go through
  `Line.log`, `Line.failures`) to `forEachLineParallel`. Shared models
  must be immutable; per-molecule caches stay in the `Mol`
- `src/scaffold_tree.zig`, `src/ring_analysis.zig`,
  `src/functional_groups.zig`, `src/cli_scaffold_tree.zig` — scaffold tree
  (ScaffoldGraph's rules; `tree`, `ScaffoldTree`), ring systems and
  Cremer-Pople puckering, Ertl's functional groups; CLI `scaffold-tree`,
  `rings [--pucker]`, `ifg`. `scripts/compare_scaffold_tree.py tree|ifg|pucker`
  (RDKit pinned to 2025.9.1 for ScaffoldGraph); differences in
  `docs/other-tools-differences.md`
- `src/fpindex.zig`, `src/cli_index.zig`, `docs/fpindex.md` — fingerprint
  index files (`zchem index build|info|search|dump`): popcount-sorted,
  memory-mapped (`Io.File.MemoryMap`), threshold and k-nearest Tanimoto,
  Dice and Tversky searches with popcount bounds (`searchMany` scores
  blocks of 16 queries per pass), substructure screening with pattern
  fingerprints. A layout change needs a new `version`. Scans leave a target
  early when the bits read cannot reach the level (`neededCommon`, `Sieve`,
  `Scanner.scanSieve`, `Block.scanBinGroups`); results must stay those of
  `bruteForce` (the randomized test)
- `formal/` — Lean 4 (Mathlib) proofs: about `fpindex.zig` (popcount bounds,
  bin skipping, the k-search invariant, rounding, the early exit), about
  `embed.triangleSmooth` and about the matching behind `kekulize.zig`
  (`formal/README.md` maps theorems to functions; `cd formal && lake exe
  cache get && lake build`, no `sorry`). A change to a bound or a skip rule
  of the index needs its theorem; CI does not build `formal/`
- `src/formula.zig` (+ `formula_parse.zig`), `src/isotope_pattern.zig`,
  `src/adduct.zig`, `src/formula_search.zig`, `src/cli_ms.zig`,
  `docs/mass-spec.md` — formulas, isotope patterns, adducts and formula
  generation (`zchem formula|isotopes|adducts|formula-search`); not RDKit
  features. `element_data.zig` carries NIST abundances (`gen_elements.py`)
- `scripts/compare_ms.py` — formulas and masses against RDKit, patterns
  against IsoSpecPy and molmass, adducts, formula search (brute force)
- `scripts/bench_index.py` — `corpus` (1M-line test set), `check`
  (against RDKit's bulk similarity on the same bit vectors), `bench`
- `scripts/compare_threads.py` — every `--threads` command at several thread
  counts (and optionally against another binary), byte for byte
- `src/c_api.zig`, `include/zchem.h`, `capi/test.c` — C interface
  (`zig build lib`, `zig build test-c`). `c_api.zig` is the root of
  `libzchem`, not part of the `zchem` module; a function added there needs
  its declaration in the header and a check in `capi/test.c`. It covers parsing and
  writing (SMILES, Molfile, MRV, PDB, XYZ, Mol2, SD files), perception,
  descriptors, fingerprints, search, standardization and tautomers,
  scaffolds, reactions, MCS, BRICS/RECAP, filter catalogs, MaxMin and Butina
  on fingerprints, embedding with UFF and MMFF, `zchem_mol_align` /
  `zchem_mol_best_rms`, 3D descriptors and descriptor vectors, SASA, DCLV,
  USR, shape distances, TFD and Open3DAlign, equality and the binary form, names and data fields
  of molecules (what SD records carry: `MolHandle` holds them, SD reading
  fills them, `zchem_mols_to_sdf` and `zchem_mol_clone` use them), CDXML and
  MRV documents, InChI (`zchem_inchi_available`; every InChI function reports
  "built without InChI" without `-Dinchi`), `rdMolHash` and the registration
  hash, stereoisomers, protonation states, resonance structures, SELFIES,
  DeepSMILES, R-group decomposition, MMPA, RASCAL, Fraggle, scaffold trees
  and networks, molzip, the enumerator, abbreviations, rdchiral's
  templates, `zchem_featurizer_*`, `zchem_split`, `zchem_sublib_*` (searched
  on the calling thread), RASCAL clustering, conformer sets with their RMSD
  and TFD matrices, chemical features, pharmacophore matches and feature map
  scores. Lists come back as
  malloc'ed arrays of handles, or as one string with a line per item
- `python/` — Python package `zchem`: `ctypes` bindings over `libzchem`
  (`zchem/_lib.py` declares the C functions, `zchem/__init__.py` is the API).
  A function added to the header gets its signature in `_lib.py`, an idiomatic
  wrapper in `__init__.py` and a test in `python/tests`
- `scripts/build_wheels.py` — Python wheels for every platform, by
  cross-compiling `libzchem`; CI builds them and tests each on its OS
- `src/wasm_api.zig`, `web/` — WebAssembly (`zig build wasm`, target
  `wasm32-freestanding`, `zig-out/wasm/zchem.wasm`). `wasm_api.zig` is the
  root of the module, like `c_api.zig`: handles, a shared result buffer,
  options as NUL-separated key/value pairs, build options `-Dwasm-profile`
  (`full`, `small`) and `-Dwasm-mordred`; it is not part of the `zchem`
  module, and a function added there needs its wrapper in `web/zchem.js`,
  `web/zchem.d.ts` and a check in `web/test.mjs` (which lists every export).
  `web/index.html` is the demo page; see `web/README.md`. Reactions, MCS, BRICS, RECAP, filters,
  MMFF, alignment, SD files (with names and data fields, kept beside the
  handle in `metas`), CDXML/MRV documents, hashes, enumerations, SELFIES,
  DeepSMILES, R groups, MMPA, MaxMin/Butina, the 3D descriptors, shape and
  conformer comparison, RASCAL, Fraggle, scaffold trees and networks, molzip,
  the enumerator, abbreviations, reaction templates, the featurizer, splits
  and the extra formats are `full`
  profile only. InChI is in a build with `-Dwasm-inchi -Dinchi=PATH`, which
  targets `wasm32-wasi` (the IUPAC library needs a C library; `zchem.js`
  supplies the WASI imports, `wasiImports`); the default build has none.
  `web/worker.js` (tasks on plain data) and `web/zchem-worker.js` (promise
  client, browsers and Node `worker_threads`) run embedding and the like off
  the main thread
- `pg/` — PostgreSQL extension (`mol`, `qmol`, `bfp`, `tfp` types, substructure and
  similarity operators, GiST indexes); see `pg/README.md`. Input is lenient
  by default (`zchem.strict_input`, `mol_warnings`); `mol_from_ccd` builds
  CCD components from a block or from table columns. Beyond rdkit-cartridge
  style functions it has `mol_brics`, `mol_filter_matches`, `mol_molhash`,
  `mol_stereoisomers`, `mol_scaffold_tree` and `mol_sascore`. `pg/src/zchem_pg.c`
  is the only code that calls the server, `pg/src/glue.zig` the only code it
  calls. SQL added after a release goes into an upgrade script
  (`pg/sql/zchem--0.2--0.3.sql`, listed in `build.zig`), not into the script
  of a released version; `pg/test/sql/upgrade.sql` updates an installation
  of 0.1. `tfp` is a `bfp` behind a header (kind, parameter, number of
  bits; `TFP_VERSION` in `zchem_pg.c`): a change to it needs a new version
  number, and a kind keeps its number (`FingerprintKind` in `glue.zig`)
- `src/sanitize.zig` — clean-up and the sanitization pipeline;
  `Options.lenient` (`ParseOptions.lenient` and the other readers' options,
  `--lenient` on the line commands and `ccd`) keeps what the checks reject
  (over valence, no Kekule structure per aromatic system, aromatic outside a
  ring) and marks it in `Atom.warnings` (`Mol.warnings()`, serialized in
  spare atom bits). A molecule strict sanitization accepts must come out
  byte-identical, with no warnings
- `src/query.zig` — `Query`: query graph with atom/bond expression trees,
  matching order, and `fromMol` (molecule used as a pattern)
- `src/smarts.zig` — SMARTS reader (RDKit's dialect)
- `src/substructure.zig` — `Target` (per-molecule primitive values) and the
  backtracking matcher
- `src/descriptors.zig` — formula, masses, counts, rotatable bonds, H-bond
  donors/acceptors, TPSA (RDKit SMARTS patterns ported by hand)
  Also the Lipinski-module counts (amide bonds, spiro and bridgehead atoms,
  `ringKinds`), valence and radical electrons, `heavyAtomMolWeight`, and
  re-exports `gasteigerCharges`
- `src/topological.zig` — `GraphDescriptors`: Balaban J, Bertz CT, Chi0 to
  Chi4 (simple, `v` and `n`), Hall-Kier alpha, Kappa1 to 3. Path counting
  follows `findAllPathsOfLengthN`; `ipc` (Ipc and AvgIpc) expands the
  characteristic polynomial (`zchem desc --rdkit` writes both)
- `src/qed.zig` — QED: `qed.Model` holds the compiled acceptor and
  structural-alert SMARTS (RDKit's `QED.py`)
- `src/gasteiger.zig`, `src/surface.zig` — Gasteiger charges (12 iterations)
  and Labute ASA with the PEOE/SMR/SlogP VSA families (`MolSurf.cpp`)
- `src/descriptor_list.zig` — every descriptor of RDKit's
  `Descriptors.CalcMolDescriptors` (`zchem.rdkit_descriptors`: `names` in
  `_descList` order, `Calculator`, `calcAll`, NaN where RDKit gives `None`);
  the CLI is `zchem desc --rdkit`. Wires `descriptors`, `crippen`, `qed`,
  `surface`, `topological` (also `ipc`, `phi`), and the modules below
- `src/estate.zig` — RDKit's E-state indices and the `EState_VSA`/`VSA_EState`
  families; `src/bcut.zig` — `BCUT2D_*`; `src/spacial_score.zig` — `SPS`;
  `src/fragments.zig` — the 85 `fr_*` counts (SMARTS table embedded from
  `src/fragments_data/FragmentDescriptors.csv`)
- `src/mordred.zig` — mordred's 1,613 2D descriptors (`zchem.mordred`):
  `families` in mordred's module order, `names`, `Calculator` (holds the
  compiled patterns), `Value` (a number or missing with a `Reason`); the CLI
  is `zchem mordred [--names]`. `Calculator.calc3D` and `names_3d` add the
  213 3D descriptors (`ignore_3D=False` order) for a molecule read with its
  hydrogen atoms and 3D coordinates (`zchem mordred --3d FILE.sdf`)
- `src/mordred/context.zig` — per-molecule `Context`: mordred's four views
  (explicit hydrogens or not, Kekulized or not; `hydrogens.addHs` on a copy)
  as a compact `Graph` with cached distances; `Family`, `Value`; `Geometry`,
  the 3D coordinates with and without hydrogens as mordred's `require_3D`
  descriptors see them
- `src/mordred/properties.zig` — mordred's atomic property tables
  (`src/mordred/data/*.txt`, mordred's files read at compile time)
- `src/mordred/simple.zig`, `moe.zig`, `graph_indices.zig`, `paths.zig`
  (Chi, Kappa, PathCount, MolecularId; ESU subgraph enumeration),
  `information.zig`, `autocorrelation.zig`, `estate.zig` (RDKit's E-state
  types and indices), `eta.zig`, `matrices.zig` — the families, one or a few
  mordred modules per file
- `src/mordred/geometry.zig` — the 3D families (CPSA surface areas,
  GeometricalIndex, GravitationalIndex, MoRSE, MomentOfInertia, PBF);
  `surface_area.zig`, mordred's sphere-mesh surface areas bit for bit
- `src/mordred/eigen.zig` — symmetric eigen-solver (Householder + QL)
- `src/mordred/tests.zig` — every descriptor against mordred's values for
  the SMILES of `src/mordred/testdata/reference.smi` (regenerate with
  `scripts/compare_mordred.py FILE --write-reference TSV`), and all 1,826
  for the records of `testdata/reference3d.sdf`
  (`scripts/compare_mordred_3d.py SDF --write-reference TSV`)
- `scripts/compare_descriptor_list.py` — `zchem desc --rdkit` against
  `CalcMolDescriptors` (`--write-reference` makes
  `src/testdata/descriptor_list.tsv` from `descriptor_list.smi`)
- `scripts/compare_mordred.py` — differential test against mordredcommunity
- `scripts/compare_mordred_3d.py` — the same for the 3D descriptors, on
  molecules RDKit embeds
- `docs/mordred-differences.md` — where zchem disagrees with mordred and why
- `src/jazzy.zig`, `src/kallisto.zig`, `src/cli_jazzy.zig` — hydrogen-bond
  strengths and hydration free energy after the Jazzy package (`jazzy.compute`
  on a molecule with hydrogens as atoms and coordinates; `zchem jazzy
  [--atoms|--strengths] FILE.sdf`) and the kallisto functions it calls
  (`coordinationNumbers`, `eeqCharges`, `polarizabilities`, `vdwRadiiRahm`),
  both ported function by function. `kallisto_data.zig` is generated by
  `scripts/gen_kallisto_data.py`, `src/testdata/jazzy_reference.sdf` (RDKit
  conformers with Jazzy's values) by `scripts/gen_jazzy_testdata.py`;
  `scripts/compare_jazzy.py` is the differential test. Not RDKit features:
  see "Jazzy and kallisto" in `docs/other-tools-differences.md`
- `src/descriptors3d_vectors.zig`, `src/autocorr2d.zig` — RDKit's AUTOCORR3D,
  RDF, MORSE, WHIM, GETAWAY, AUTOCORR2D and Coulomb matrix (tables in
  `descriptors3d_data.zig`, generated by `scripts/gen_desc3d_data.py`);
  `src/sasa.zig` (Shrake-Rupley), `src/dclv.zig` (double cubic lattice);
  CLI `desc3d-vec`, `sasa`, `dclv` in `src/cli_desc3d_more.zig`; checked by
  `scripts/compare_desc3d_vectors.py FILE.smi` (every count must be 0)
- `src/scaffold.zig` — Murcko scaffold (`MurckoDecompose` plus the repairs of
  `GetScaffoldForMol`) and `genericScaffold` (`MakeScaffoldGeneric`); the CLI
  is `zchem scaffold [--generic]`
- `src/rgroup.zig` — `replaceCore`, `replaceSidechains`, `deleteSubstructs`,
  `replaceSubstructs` (RDKit's ChemTransforms; `zchem replace MODE QUERY`)
  and `extract`, the sub-molecule helper with dummies in place of cut bonds
  that the modules below use
- `src/rgroup_decomp.zig` — R-group decomposition for one core
  (`Core.fromMol`/`fromSmarts`, `decompose`; `zchem rgd CORE`): RDKit's
  GreedyChunks strategy and Match score, ported with their quirks
- `src/mmpa.zig` — matched molecular pair fragmentation (`fragmentMol`,
  `zchem mmpa`), RDKit's `rdMMPA.FragmentMol`
- `src/resonance.zig` — resonance structures (`enumerate`,
  `zchem resonance`), a port of RDKit's `ResonanceMolSupplier`
- `scripts/compare_rgroups.py` — the four above against RDKit
- `src/molhash.zig` — RDKit's `rdMolHash` (`hash`, `Function`, `Model` for
  the compiled bond-flag patterns the v2 tautomer hashes use): every
  function as a string, SMILES-like ones written by zchem's canonical writer
  (explicit hydrogens, radicals, `_h_q` suffixes); the CLI is `zchem molhash`.
  `stereo.cleanupWith(.{ .dummy_centers = true })` keeps the marks RDKit
  keeps on dummy atoms (see "Molecular hashes" in `docs/rdkit-differences.md`)
  Hashes that remove atoms or cut bonds carry atropisomer marks
  (`atrop.carryMarks` in `rebuild`); `compare_molhash.py --parts atrop`
  compares the CXSMILES hashes of RDKit's atropisomer test files (`differ`
  only the cases listed under "Atropisomers" in `docs/rdkit-differences.md`:
  2 ElementGraph, 3 per mesomer-family hash, 3 Regioisomer)
- `src/reghash.zig` — `RegistrationHash`: `getMolLayers` (canonical CXSMILES,
  formula, no-stereo SMILES, tautomer hashes with and without stereo,
  escape, SGroup data `[]`), `Layers.hash(scheme)` (SHA1); `zchem reghash`
- `src/json.zig` — MolInterchange JSON (`parse` into a `Document` of
  `Entry`, `Writer`/`write`); `zchem convert --in json --out json`
- `src/filter_catalog.zig` — `Catalog` (RDKit's `FilterCatalog` with its
  built-in sets PAINS A/B/C, BRENK, NIH, ZINC, seven ChEMBL alert sets): the
  tables are `src/filter_data/*.tsv` (generated by
  `scripts/gen_filter_data.py` from RDKit's `FilterCatalog` sources, embedded
  at compile time; do not edit by hand), the patterns are read with
  `smarts.parseWith(.{ .merge_hs = true })` (RDKit's `mergeQueryHs`:
  `[#1]` neighbours become hydrogen-count tests); the CLI is
  `zchem filter --catalog`
- `src/diversity.zig` — `maxMinPick` (RDKit's lazy MaxMin picker with its
  seeded Mersenne Twister first pick), `butina` (`Butina.ClusterData`,
  `reordering`), bulk Tanimoto/Dice, `condensedDistances`, over a
  `Distance`; the CLI is `zchem pick` and `zchem cluster`
- `scripts/compare_filters.py` — differential test of the filter catalogs,
  MaxMin and Butina against RDKit
- `src/features.zig` — `Factory` (RDKit's `MolChemicalFeatures`: the fdef
  parser with `AtomType` combination, `DefineFeature`, `Weights`; embedded
  `src/features_data/BaseFeatures.fdef`, or any text), `features` returns
  family, type, atom ids and the weighted position; the CLI is `zchem
  features [--fdef FILE] [--family NAME]`
- `src/rules.zig` — Lipinski, Veber, Ghose, Egan, Muegge, lead-like and
  rule-of-three checks (`Properties`, `evaluate`, `check`), logP from
  `crippen`; the CLI is `zchem rules`
- `src/sascore.zig` — SA score (`sascorer.py`), `Model` decodes
  `src/sa_scores.bin` (written by `scripts/gen_sa_scores.py` from RDKit's
  `fpscores.pkl.gz`; do not edit by hand); the CLI is `zchem sascore`
- `src/npscore.zig` (`np_scores.bin` from `scripts/gen_np_scores.py`),
  `src/property_models.zig`, `src/bottcher.zig`, `src/cli_models.zig`
  (`npscore`, `esol`, `complexity`, `efficiency`, `rules --all`),
  `rules.ExtendedRule` — see `docs/property-models.md`;
  `scripts/compare_property_models.py` checks them (NP, ESOL and the
  efficiencies must show 0 differences)
- `scripts/compare_features.py` — features, rules and SA score against RDKit
- `src/pharm3d.zig`, `src/featmap.zig`, `src/cli_pharm3d.zig` — 3D
  pharmacophores (bounds matrix, matching on a conformer, embedding onto
  one: `pharmacophoreBounds`, `embedPharmacophore`) and feature maps
  (scoring, text format, merging); the CLI is `zchem pharm3d match|embed`
  and `zchem featmap score|write|merge`; `scripts/compare_pharm3d.py` checks
  them against RDKit (`pharm_set`, `map_score`, `text_diff`, `merge_diff`,
  `emb_z_fail` and `emb_z_worse` must stay at 0; part (d), the embedding,
  compares how many conformers keep the bounds, not coordinates)
- `src/crippen.zig` — Crippen logP and molar refractivity: RDKit's atom-type
  table run through the SMARTS matcher for heavy atoms, the hydrogen types
  ported by hand; `crippen.Model` holds the compiled table
- `src/fingerprint.zig` — Morgan fingerprints (bit-identical to RDKit), bit
  vectors, Tanimoto and Dice similarity
- `src/fingerprint_pattern.zig`, `src/fingerprint_rdkit.zig`,
  `src/fingerprint_maccs.zig` — RDKit's pattern fingerprint (substructure
  screening), its hashed-subgraph fingerprint and MACCS keys, exported as
  `fingerprint.pattern`, `fingerprint.rdkit` and `fingerprint.maccs`; the
  RDKit-path fingerprint takes `from_atoms` (RDKit's rooted enumeration: a
  subgraph through two listed atoms counts twice), `ignore_atoms`,
  `count_bounds` and has `rdkit.additionalOutput`
  (`zchem fp --type rdkit --additional`, `--from-atoms-field`, ...)
- `scripts/compare_aromaticity_graph.py` — aromaticity models, distance
  matrices, paths, subgraphs, environments, symmetry classes and
  automorphisms against RDKit
- `scripts/compare_scaffold.py` — Murcko and generic scaffolds against RDKit
  (the oracle is RDKit 2025.9.1 because 2026.09.2's `MurckoDecompose` raises)
- `scripts/compare_molhash.py` — `molhash`, `reghash` and JSON against RDKit:
  per-function hash strings, class partitions over generated variants, JSON
  round trips (InChI, coordinates)
- `src/fingerprint_atompair.zig`, `src/fingerprint_torsion.zig` — atom-pair
  and topological-torsion fingerprints (RDKit's generators: count
  simulation, hashed and unfolded counts; atom pairs over coordinates,
  `Options.coords`, `zchem fp --type atompair3d`), `fingerprint.atom_pair` and
  `fingerprint.torsion`
- `src/fingerprint_feature.zig` — feature invariants for FCFP
  (`MorganOptions.features`), `fingerprint.feature`
- `src/legacy_cip.zig` — port of RDKit's legacy CIP ranks and R/S, E/Z
  labels (`_CIPCode`), which `includeChirality` fingerprints hash
  (`MorganOptions.include_chirality`); not a CIP implementation, see
  `cip.zig` for that
- `scripts/compare_descriptors.py` — differential test of descriptors,
  fingerprints and similarity against RDKit
- `src/fingerprint_layered.zig`, `src/fingerprint_erg.zig` — RDKit's layered
  fingerprint (subgraphs from `fingerprint.rdkit.forEachSubgraph`) and the
  ErG vector, `fingerprint.layered` and `fingerprint.erg`
- `src/fingerprint_pharm2d.zig` — 2D pharmacophores (`Pharm2D`: `SigFactory`
  over a `features.Factory`, bit ids as RDKit numbers them; `gobbi`, `base`;
  `include_bond_order`, distances from RDKit's own Floyd-Warshall),
  `fingerprint.pharm2d`
- `src/fingerprint_mhfp.zig` — MHFP and SECFP (`MHFPEncoder`),
  `fingerprint.mhfp`; the shingles are RDKit's SMILES, written by
  `src/fingerprint_mhfp_smiles.zig` (port of RDKit's canonical ranking,
  traversal and atom/bond writers for fragments; not a general writer)
- `scripts/compare_fingerprints.py` — layered, ErG, Pharm2D, MHFP/SECFP and
  the similarity measures against RDKit
- `src/fingerprint_mqn.zig` (MQN), `src/fingerprint_map4.zig` (MAP4; the
  default MinHash is RDKit's MHFP one, `Tmap` / `--minhash tmap` is TMAP's
  own and gives the numbers of the `map4` package),
  `src/fingerprint_morgan_generator.zig` (all options of RDKit's Morgan
  generator, line-by-line port) and `src/fingerprint_output.zig` (RDKit's
  `AdditionalOutput`, also for `atom_pair` and `torsion`);
  `scripts/compare_fingerprints_extra.py` checks them against RDKit and the
  MAP4 reference code (MAP4C is not implemented)
- `src/fingerprint_e3fp.zig` (E3FP, an independent implementation, not a
  port: the package is LGPL), `src/fingerprint_electroshape.zig`, the 3D mode
  of `fingerprint_pharm2d.zig` (`counts3d`) and `src/cli_fp3d.zig` (`zchem fp
  --type e3fp|gobbi3d|pharm3d|electroshape` on SD files; `--first N` and
  `--conformers union` treat consecutive records of one name as the
  conformers of a molecule); `scripts/compare_fingerprints_3d.py` checks
  them against e3fp, RDKit and ODDT
- `src/standardize.zig` — standardization after RDKit's `MolStandardize`:
  `fragments`, `largestFragment`, `Uncharger` (the compiled patterns, like
  `crippen.Model`), `fragmentParent`, `chargeParent`, `removeStereo`,
  `removeIsotopes`, `clearAtomMaps`, `Normalizer` (RDKit's
  normalization transforms run through `reaction.zig`),
  `MetalDisconnector`, `Reionizer`, `FragmentRemover`, and `Standardizer`
  (RDKit's `Cleanup` and its fragment, charge, isotope, stereo, tautomer and
  super parents, with and without `skipStandardize`)
- `src/tautomer.zig` — tautomers after RDKit's `TautomerEnumerator`:
  `enumerate` (transform list, limits, stereo options, status),
  `canonicalize`, `pickCanonical`, `scoreTautomer`; exported as
  `zchem.tautomer`
- `scripts/gen_standardize_sets.py` — metal, tautomer and stereo-group test
  sets for `compare_standardize.py`
- `src/reaction.zig` — reaction SMARTS and their application
  (`Reaction.parse`, `runReactants`, `runReactant`, `sanitizeProduct`): a
  port of RDKit's `ChemicalReaction` parser and runner, exported as
  `zchem.reaction`
- `scripts/compare_reactions.py` — differential test of `zchem react` and
  `zchem standardize --normalize` against RDKit
- `src/reaction_io.zig` — `ChemicalReaction`: reaction templates (agents
  included) as RDKit keeps them, read from reaction SMARTS or SMILES,
  written as `ReactionToSmarts` / `ReactionToSmiles`; `compile` gives a
  `reaction.Reaction` (SMARTS reactions compile from their own text)
- `src/reaction_mdl.zig` — RXN blocks (V2000, V3000) and RD files, after
  RDKit's `MDLParser.cpp` and `ReactionWriter.cpp`; also reads and writes
  the Mol blocks of `molfile_query.zig` (`parseQueryMolBlock`,
  `writeQueryMolBlock`)
- `src/molfile_query.zig` — query Mol blocks (`parseQuery`, `write`): MDL
  query features as RDKit's `MolFromMolBlock` builds them; CLI in
  `src/cli_query.zig` (`zchem match --query-mol`, `zchem smarts
  --from-mol`); `scripts/compare_query_features.py` is the differential test.
  `molfile.ParseOptions.query_features = .lenient` reads such files as
  molecules (dummy atoms, zero-order bonds)
- `src/reaction_utils.zig` — `RemoveUnmapped*Templates`,
  `RemoveAgentTemplates`, `getReactingAtoms`, template matching
  (`IsMoleculeReactant/ProductOfReaction`, `HasReactionSubstructMatch`),
  `reduceProductToSideChains`, `sanitizeRxn`
- `src/reaction_fingerprint.zig` — difference and structural reaction
  fingerprints (`ReactionFingerprints.cpp`, RDKit's default parameters)
- `src/reaction_enumerate.zig` — `enumerateLibraryFromReaction` and
  `Enumerator` (RDKit's `EnumerateLibrary`: cartesian, random and
  random-all-building-blocks strategies with RDKit's random generator)
- `src/cli_rxn.zig` — `zchem rxn` (convert, reacting-atoms, roles,
  has-match, side-chains, fp, enumerate)
- `scripts/compare_reaction_extras.py` — differential test of `zchem rxn`
  against `rdChemReactions`
- `src/reaction_template.zig` — rdchiral's template extractor
  (`Extractor.extract`, `template_extractor.py` function by function):
  changed atoms, radius-1 expansion with special groups, generalized SMARTS,
  canonical retro template; fragments written by `writeFragment` of
  `fingerprint_mhfp_smiles.zig` (RDKit's `MolFragmentToSmiles` with atom
  symbols, on the whole molecule: ring bonds, bond directions). Atom texts
  are RDKit's `GetSmarts()`, marks relative to RDKit's bond order
  (`rdkitBondOrder`: ring closures last); `zchem rxn extract`
- `src/reaction_retro.zig` — `rdchiralRun` (`Template`, `Reactants`,
  `run`, `runText`): runs `reaction.zig` on the reactant without stereo,
  with `RunOptions.origins` for RDKit's `react_atom_idx`, then rdchiral's
  tetrahedral and double-bond rules; `zchem rxn retro`
- `src/reaction_canon.zig` — canonical reaction SMILES (`canonical`: map
  numbers renumbered by a ranking of the whole reaction graph) and
  `balance`; `zchem rxn canon`, `zchem rxn balance` (not RDKit features)
- `scripts/compare_rdchiral.py` — extract and retro against rdchiral
  (`--rdchiral` checkout), canon and balance self-checks; see "Reaction
  templates and retro application (rdchiral)" in
  `docs/other-tools-differences.md`
- `scripts/gen_salt_set.py` — salts and charged variants of CCD molecules,
  the second test set of `compare_standardize.py`
- `scripts/compare_standardize.py` — differential test of `zchem
  standardize` against `rdMolStandardize`
- `src/mcs.zig` — maximum common substructure (`findMcs`, RDKit's
  `rdFMCS.FindMCS`): McSplit-style branch and bound over bond
  correspondences of the two smallest molecules, the others checked by
  embedding as the substructure grows; molecules renumbered by canonical
  rank first, so the answer does not depend on input order
- `src/rascal.zig`, `src/fraggle.zig`, `src/substruct_library.zig`,
  `src/cli_rascal.zig` — RASCAL MCES (RDKit's `RascalMCES`; ring SMILES
  through `fingerprint_mhfp_smiles.zig`, `EquivalentAtoms`, equivalent
  bond pruning, `mcesMol`), Fraggle similarity, the substructure library,
  and `zchem rascal`, `fraggle`, `sublib`; `src/rascal_cluster.zig` —
  `RascalCluster` and `RascalButinaCluster` (`cluster`, `butinaCluster`,
  `proximityEdges`; `zchem rascal-cluster [--butina|--graph]`);
  `scripts/compare_rascal.py` is their differential test (part d the
  clusterings)
- `scripts/compare_mcs.py` — differential test of `zchem mcs` against
  `FindMCS` on pairs and sets of CCD molecules under several options
- `src/fragment.zig` — `fragmentOnBonds` (RDKit `FragmentOnBonds`: cut
  bonds, labelled dummies in the partners' places, configuration kept)
- `src/brics.zig` — BRICS (`Brics`: `findBonds`, `breakBonds`, `decompose`
  as `BRICS.py`, the bond types run as reactions through `reaction.zig`);
  CLI `zchem brics [--all-nodes|--single-pass|--min-size N|--break]`
- `src/recap.zig` — RECAP (`Recap.decompose`, a `Hierarchy` with `leaves`
  and `allChildren`, as `Recap.py`); CLI `zchem recap [--all]`
- `src/stereoisomers.zig` — `enumerate` and `count`
  (`EnumerateStereoisomers`): potential centres and double bonds, OR/AND
  groups, every setting cleaned up by `stereo.cleanup`; canonical element
  order, so isomers and truncation do not depend on atom order; CLI
  `zchem stereoisomers`
- `scripts/compare_fragmentation.py` — differential test of `brics`,
  `recap` and `stereoisomers` against RDKit on organic molecules, with an
  atom-order check
- `src/forcefield/constraints.zig`, `src/forcefield/lbfgs.zig` — RDKit's
  distance, angle, torsion and position constraints and fixed atoms as extra
  terms of a UFF or MMFF `ForceField` (`field.constraints`), and an L-BFGS
  minimizer selected with `bfgs.Options.method`; `src/conformers.zig` —
  RMSD/TFD matrices, clusters, Boltzmann weights, SD sets, rotors, torsion
  scans, rotor search, refinement; CLI in `src/cli_conformers.zig`
- `scripts/compare_conformers.py` — constraints, L-BFGS, torsion scans and
  RMSD matrices against RDKit
- `src/cip.zig` — CIP descriptors (R/S, r/s, E/Z): port of RDKit's new
  labeler (`Code/GraphMol/CIPLabeler`), one hierarchical digraph per stereo
  mark, sequence rules 1a to 6
- `scripts/compare_cip.py` — differential test of the descriptors against
  RDKit's new labeler and the descriptors stored in the CCD
- `src/tests.zig` — end-to-end round-trip tests, including a golden test over
  `src/testdata/ccd_sample.tsv` (regenerate with `scripts/update_golden.py`
  after a deliberate change to the canonical form, and review the diff)
- `scripts/compare_rdkit.py` — differential test against RDKit and InChI
- `scripts/compare_smiles_dialect.py` — zchem reading SMILES written by
  RDKit, with and without `--smiles-dialect rdkit`
- `scripts/bench.py` — throughput against RDKit (canonical SMILES only)
- `scripts/bench_all.py` — wall-clock table of zchem against RDKit for
  parsing, descriptors, fingerprints, search, standardization, tautomers,
  scaffolds, BRICS, depiction, embedding, force fields, MCS, `featurize`
  (best of three, spread flagged above 20%). The input is a fixed ChEMBL
  subset (`scripts/make_chembl_subset.py chembl_37_chemreps.txt.gz -n
  1000000 > work/chembl.smi`). Rerun with `zig build -Doptimize=ReleaseFast
  && uv run scripts/bench_all.py --smi work/chembl.smi --input-note TEXT`
  (`--ops a,b`, `--memory`, `--index`, `--inchi-zchem PATH`), then
  `--write-docs docs/benchmarks.md`; results accumulate in
  `work/bench/results.json`, which refuses results of another input or
  machine (start a new file there). Real-time malware scanning (Defender)
  is recorded in the document
- `scripts/stress.py` — time and peak memory on pathological SMILES families
  at growing sizes (worst-case scaling), with an order-independence check
- `scripts/fuzz_dummies.py` — order independence on SMILES with atoms
  replaced by `*` (aromatic rings through dummy atoms)
- `scripts/compare_ccd_inchi.py` — ground-truth check against InChI stored in the CCD
- `scripts/compare_substruct.py` — differential test of substructure search
  against RDKit over the SMARTS collections RDKit ships
- `scripts/compare_molfile.py` — the same for Molfile reading and writing
- `scripts/compare_formats.py` — XYZ, PDB and Mol2 reading (and bond
  perception) against RDKit-embedded molecules and `rdDetermineBonds`
- `scripts/compare_depict_align.py` — `--align-to`: scaffold atoms at the
  reference coordinates, InChI unchanged (see "Validation")
- `scripts/compare_cxsmiles.py` — CXSMILES with random stereo groups and 2D
  or 3D coordinates, written by RDKit, read and written back by zchem
- `scripts/compare_ccd.py` — `zchem ccd` against ccd2rdmol + RDKit and the
  InChI stored in the CCD
- `docs/rdkit-differences.md` — where zchem disagrees with RDKit and why
- `src/featurize.zig`, `src/dataset_split.zig`, `src/dataset.zig` — dataset
  tools (not RDKit features): spec-string featurization, splits, duplicate
  keys and summaries; CLI in `src/cli_featurize.zig`, `cli_split.zig`,
  `cli_dataset.zig`, `cli_sdf.zig` (helpers in `cli_dataset_util.zig`);
  `docs/dataset-tools.md`, `scripts/compare_dataset_tools.py`
- `src/protonation.zig` — protonation states at a pH range after
  Dimorphite-DL 2.1.0: `Model` (site table
  `src/protonation_data/site_substructures.smarts`, Dimorphite's file, and
  its neutralization rules), `enumerate`, `findSites`; CLI `zchem protonate`
- `src/selfies.zig` — SELFIES after the selfies package 2.2.0 (default
  constraints): `encode`/`encodeSmiles` (Kekule SMILES), `decode`/
  `decodeToSmiles` (the package's SMILES text), `splitTokens`,
  `lenTokens`, `alphabetFrom`, `semanticRobustAlphabet`; CLI `zchem
  selfies`, `zchem convert --in/--out selfies`
- `src/deepsmiles.zig` — DeepSMILES after the deepsmiles package (text
  level, rings and branches); CLI `zchem deepsmiles`.
  `src/cli_encodings.zig` holds the three commands
- `scripts/compare_protonation_selfies.py` — all three against the Python
  packages; `docs/other-tools-differences.md` — where zchem differs from
  tools other than RDKit and why
- `src/smiles_writer.zig` options beyond canonical SMILES: `kekule`,
  `all_bonds_explicit`, `all_hs_explicit`, `rooted_at_atom`, `atoms` /
  `bonds` (`MolFragmentToSmiles`), `shuffle_seed` (`doRandom`);
  `writeWithOrder` returns the output atom order. Defaults must keep the
  canonical output byte for byte (golden test)
- `src/smarts_writer.zig` — `write` (query to SMARTS, `MolToSmarts`) and
  `writeMol` (molecule as a pattern); CLI `zchem smarts [--smarts]`
- `src/query_adjust.zig` — `AdjustQueryProperties` (`Parameters`, RDKit's
  names in `parseParameters`) on a molecule (`adjust`) or a SMARTS query
  (`adjustQuery`); CLI `zchem smarts --adjust PARAMS`
- `src/abbreviations.zig` — `rdAbbreviations`: `defaultAbbreviations`,
  `defaultLinkers`, `condense` (labelled dummies, `Mol.atom_labels`, which
  CXSMILES reads and writes as `$...$` and `svg.zig` draws), `label`; CLI
  `zchem abbreviate`
- `src/tautomer_query.zig` — `TautomerQuery` (tautomer-insensitive
  substructure search); CLI `zchem match --tautomer`
- `scripts/compare_writers.py` — the SMILES variants, the SMARTS writer,
  query adjustment, abbreviations and tautomer queries against RDKit

## Validation

```bash
zig build -Doptimize=ReleaseSafe
python3 scripts/extract_ccd_smiles.py ~/pdb/data/monomers/components.cif.gz > work/ccd_openeye.smi
uv run scripts/compare_rdkit.py --brief work/ccd_openeye.smi
uv run scripts/compare_descriptors.py work/ccd_openeye.smi
```

`self` (order independence) and `inchi` (round trip) must stay at 0.
`lonepair` counts inputs RDKit reads differently from zchem (lone-pair
centres with a ring-closure digit), `cage` (139) inputs with marks on the
bridgeheads of an achiral cage that zchem drops and RDKit and InChI keep
("Cage bridgeheads" in `docs/rdkit-differences.md`). `rt` and `rdinv` include known RDKit
quirks; check new entries against
`docs/rdkit-differences.md`. `work/` is git-ignored.

```bash
python3 scripts/make_chembl_subset.py chembl_37_chemreps.txt.gz -n 1000000 > work/chembl.smi
uv run scripts/compare_rdkit.py --brief work/chembl.smi
split -l 250000 -d -a 1 work/chembl.smi work/split/chembl_part   # then rename to .smi
uv run scripts/compare_descriptors.py work/split/chembl_part0.smi   # one per part, in parallel
```

The benchmark input (ChEMBL 37, 1,000,000 compounds; about half an hour
for `compare_rdkit.py`, forty minutes for the four parts). `compare_rdkit`:
`zrej`, `zacc` and `self` 0, `lonepair` 99, `cage` 640, `rt` 180 and
`inchi` 178: in every one zchem drops a single mark whose inversion gives
RDKit's own canonical SMILES unchanged (115 spiro-cyclobutanes,
"Lone-pair stereocentres" on spiro[3.3]heptanes; 63 cyclic peroxides,
"Ring stereo is canonicalized exactly"; 2 adamantanes whose marks no cage
can have; 1 bispidine). `compare_descriptors`: `crippen_logp`,
`crippen_mr`, `smr_vsa4` and `smr_vsa7` 4 (RDKit's match limit, "Crippen
logP and MR of very large molecules"), `stereocenters` 11,170 and
`unspecified_stereocenters` 83 ("Stereocentre counts"; 2 of the latter are
the hexaazaisowurtzitanes there), `specified_stereocenters`
the `rt` set, the chiral fingerprints only `lonepair` molecules; every
other column 0.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_rdkit_props.py work/ccd_openeye.smi
```

The values of RDKit's atom and bond getters (`rdkit_props.zig`, `zchem
graph atoms --smiles-dialect rdkit`), about half a minute. `zfail`,
`structure` and every `other` class must stay at 0, and every value except
the chiral tag at 0 for the organic molecules. Chiral tags: `cage` (140
organic, 1 metal), `dative_n` (3: nitrogens with a dative bond to a metal,
whose marks RDKit drops); bonds: `dative` (12 metal complexes, with their
ring flags) and `no_inchi` (1, A1L9L). On 20,000 ChEMBL molecules: `cage`
8 and `redundant` 4. With `--rdkit-marks` every chiral tag class is 0 on
both, also with `--stress marks` and `--stress order` (random marks or
atom orders on `--sample` molecules; with random marks a five-place carbon
donating to a metal can show up, see the document). See "Values of RDKit's
atom and bond getters" in `docs/rdkit-differences.md`.

```bash
uv run scripts/compare_smiles_dialect.py work/ccd_openeye.smi
```

RDKit writes every molecule as SMILES (canonical and random atom orders) and
zchem reads them in both dialects; RDKit judges zchem's output by InChI and
by its canonical SMILES. `zrej`, both `new` and the `rdkit` of `inchi`
(mismatches with `--smiles-dialect rdkit`) must stay at 0, and `default`
must equal `lonepair` for both on the OpenEye set: without the option, the
only misread strings are the ones with a digit on a lone-pair centre. On the
CACTVS set ten strings differ in either dialect (see
`docs/rdkit-differences.md`). `cage` (408 strings on the OpenEye set) are
strings zchem reads without the marks on the bridgeheads of an achiral
cage; RDKit's molecule without them is the reference for those ("Cage
bridgeheads").

`compare_descriptors.py` lists mismatches per descriptor and for fingerprints.
On organic molecules everything except the stereocentre counts must agree;
the expected differences (metal complexes, stereo) are described in
`docs/rdkit-differences.md`. `crippen_logp` and `crippen_mr` must stay at 0.
`fp_pattern`, `fp_rdkit` and `fp_maccs` may only list the metal complexes
that `fp_bits` lists (9 on the CCD), plus one polyoxovanadate for `fp_rdkit`.
`fp_feature*` must list the same 9, `fp_atompair*` and `fp_torsion` /
`fp_torsion_counts` none. The chirality columns (`fp_chiral*` 32,
`fp_atompair_chiral` 31, `fp_torsion_chiral` 32 on the CCD) may only add
three-coordinate centres with a ring-closure digit and molecules whose stereo
marks differ (`specified_stereocenters`); see "Fingerprints with chirality"
in `docs/rdkit-differences.md`. The `cage` column counts inputs whose cage
bridgehead marks zchem drops ("Cage bridgeheads"; 139 on the CCD) where
RDKit agrees once given the input without them, atoms in the same order:
`specified_stereocenters` 139, `stereocenters` 90,
`unspecified_stereocenters` 114, `fp_chiral*` 114, `fp_atompair_chiral`
and `fp_torsion_chiral` 139; every other column 0.

The columns appended later (ring kinds, topological indices, QED, Labute ASA,
the VSA families) are compared with a tolerance of the printed four decimals
and must stay at 0 on organic molecules.

```bash
uv run scripts/compare_descriptor_list.py work/ccd_openeye.smi
```

All 217 descriptors of `CalcMolDescriptors` on ordinary organic molecules
(H, B, C, N, O, F, Si, P, S, Cl, Br, I, at most 70 heavy atoms; 47,892 of the
CCD), relative tolerance 1e-6. Only these may list molecules: `SPS` (2:
molecules whose RDKit value depends on the atom order; `differ_on_cage`
0), `NumAtomStereoCenters` and `NumUnspecifiedAtomStereoCenters` (3 each:
the three-coordinate phosphorus cases of "Stereocentre counts"). The ring
counts (`relevant_cycles.zig`) and `fr_bicyclic` must stay at 0. The
`cage` column (87 and 112, SPS 2) counts inputs whose cage bridgehead
marks zchem drops and where RDKit agrees once given the input without
them ("Cage bridgeheads"). See "RDKit's descriptor list" in
`docs/rdkit-differences.md`.

```bash
uv run scripts/compare_scaffold.py work/ccd_openeye.smi
```

Compares RDKit-canonical SMILES of the Murcko and generic scaffolds. The
mismatches that remain are metal complexes (dative bonds placed differently,
so the metal is or is not in a ring) and one bicyclic pseudo-asymmetric ring
carbon (26 Murcko, 15 generic); see `docs/rdkit-differences.md`. `cage`
(175 Murcko scaffolds, 0 generic) are scaffolds that differ only by the
marks on the bridgeheads of an achiral cage, which zchem drops and RDKit
keeps, also where the cage of the whole molecule was chiral ("Cage
bridgeheads"). RDKit 2026.09.2's own `MurckoDecompose` raises, so the
script runs RDKit 2025.9.1 in a child process for the oracle.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_molhash.py work/ccd_openeye.smi --parts hashes --limit 15000
uv run scripts/compare_molhash.py work/ccd_openeye.smi --parts partition,reghash,json \
    --limit 8000 --variants 2500 --json-limit 2000
```

Molecular hashes, registration hash and JSON against RDKit 2026.09.2, on
organic molecules (no metals, up to 60 heavy atoms). `hashes`: zchem's hash
read and written by RDKit against RDKit's; `unreadable` and `rdkit_err` must
be 0, and `differ` is 0 for the formula, counts, charge, small-world and
Arthor hashes and a handful (at most 30 of 15,000) for the others, all at
stereocentres where the canonical SMILES already differ; `rd_order` counts
molecules whose RDKit hash depends on the atom order (about 420 for Murcko
and Regioisomer), `dir_text` v2 hashes whose text has direction marks,
`cage` (49 per function, 58 and 79 for Murcko and Regioisomer) RDKit's
hash of the input without the cage bridgehead marks zchem drops.
`partition`: molecules plus variants (shuffles, tautomers, protomers,
stereoisomers) put into classes by each toolkit's hash must give the same
classes; `z_order` (zchem's hash changing with the atom order) must stay 0
(`work/compare/*.z_order.tsv` lists such molecules). `reghash`: the same for the registration hash with three schemes and
both tautomer hashes, with enhanced stereo groups on some variants. Both
leave out the origins where zchem drops cage bridgehead marks from the
molecule or a variant (33 of 8,000, `cage`). `json`:
`inchi_roundtrip`, `coords`, `zchem_fail` must be 0; `smiles_to_json_inchi`
(3) and `groups_differ` (2) are macrocycle double bonds; the `_cage`
lines (5, 6, 3) are the cage bridgehead class. See "Molecular
hashes" in `docs/rdkit-differences.md` for every difference. A bigger run
takes about twenty minutes.

```bash
uv run scripts/compare_filters.py work/ccd_openeye.smi
```

Organic molecules only (up to 70 heavy atoms, no metals). Every set's table
must have RDKit's entry names, and every `differ` line (matched entry names
per molecule, per set and for the PAINS, CHEMBL and ALL groups) must stay at
0, as must the MaxMin and invariant lines and the Butina `same`/`DIFFERENT`
lines (`--pick-pool` and `--cluster-pool` size the pools; the whole run takes
about twenty minutes, `--skip filter` leaves out the slow part).

```bash
uv run scripts/compare_fingerprints.py work/ccd_openeye.smi --zchem work/rel/bin/zchem
```

Build `zchem` with `-Doptimize=ReleaseFast -p work/rel` first. Organic
molecules only (47,892), RDKit's side on all cores but two (`--jobs`); the
2D pharmacophores take most of the time (`--only` picks fingerprints).
`layered`, `erg`, `gobbi`, `gobbi_counts`, `pharm2d`, `gobbi_bo`,
`pharm2d_bo` (`--bond-order`) and every `sim_*` line
must stay at 0. `mhfp` is 7 and `secfp` 5: 6 corrinoid and porphyrinoid
macrocycles whose ring shingles RDKit writes from the input's `/` and `\`
(a double bond in a five-membered ring gains a mark in the macrocycle's
fragment) and one
cyclodextrin whose ring set differs; see "Layered, ErG, 2D pharmacophore and MinHash
fingerprints" in `docs/rdkit-differences.md`. The `cage` column (129 for
`mhfp` and `secfp`, 0 elsewhere) counts inputs whose cage bridgehead marks
zchem drops, where RDKit given the input without them agrees ("Cage
bridgeheads"). `compare_fingerprints_extra.py` has the same column: 129
for `map4*`, 112 `morgan_chiral_nobondtypes`, 122
`atompair_from_ignore_chiral`, 105 `torsion_from_ignore_chiral`; their
`differ` is 0 except `mqn` (6).

```bash
uv run scripts/compare_features.py work/ccd_openeye.smi
```

Organic molecules only (up to 70 heavy atoms, no metals), about four minutes.
`features` and every `self_*` line (random atom order, ids mapped back) must
stay at 0. `sa_score` is 3 (stereocentre counts: three small phosphorus
compounds), `sa_score_cage` 87 (inputs whose cage bridgehead marks zchem
drops: RDKit's score of the input without them agrees, see "Cage
bridgeheads") and `rules` 0 (Muegge's ring limit counts every relevant
cycle, as RDKit's `CalcNumRings`); see "Chemical features, drug-likeness
rules and the SA score" in `docs/rdkit-differences.md`.

```bash
uv run scripts/fuzz_dummies.py work/ccd_openeye.smi
uv run scripts/fuzz_dummies.py work/ccd_openeye.smi --any --per 5 --max 5 --seed 7
```

`order_dependent` and `unreadable` must stay at 0 for both runs (the
second used to list a cyclopentadienyl ruthenium complex, now kept in its
Kekule form: "Dative bonds to metals are assigned until the valence fits"
in `docs/rdkit-differences.md`). How dummy atoms in aromatic rings are read is
described there under "Dummy atoms in aromatic rings".

```bash
uv run scripts/compare_substruct.py work/ccd_openeye.smi --rdkit-src ~/ghq/github.com/rdkit/rdkit
uv run scripts/compare_substruct.py work/ccd_openeye.smi --smiles-queries 1500 --chirality
uv run scripts/compare_substruct.py work/ccd_openeye.smi --smiles-as-smarts 1500 --chirality
```

Pattern parsing must agree, and the two molecule-as-pattern runs must report
no mismatch (RDKit is given the `cage targets`, and with `--smiles-queries`
the `cage queries`, without the cage bridgehead marks zchem drops). The first run's mismatches must all be ring-perception cases
listed in `docs/rdkit-differences.md` (macrocycles with many equivalent
rings, placement of dative bonds).

```bash
uv run scripts/compare_molfile.py --brief work/ccd_openeye.smi
```

RDKit writes each molecule as a 2D Mol block (and a 3D one for a subset);
zchem reads it and writes it back. `read_fail`, `write_fail` and `write_inchi`
must stay at 0, except `write_inchi` 1 in 3D (IG5, a 19-nor vitamin D whose
two exocyclic double bonds on the A ring have a configuration only as a
pair: "Molfile: cis/trans labels RDKit keeps but does not write"). `cage` (136 in 2D, 7 in 3D) counts molecules whose only
difference is bridgehead marks of an achiral cage zchem drops ("Cage
bridgeheads" in `docs/rdkit-differences.md`), `cage_inchi` (1, ZQH) those
of them whose InChI still differs. The other columns are explained in the script and their known
entries in `docs/rdkit-differences.md`.

```bash
uv run scripts/compare_formats.py --brief work/ccd_openeye.smi
```

RDKit embeds 3,000 neutral and up to 1,000 charged organic molecules with
hydrogens and writes XYZ and PDB blocks; zchem writes Mol2 from RDKit's Mol
blocks, Open Babel (`uv run --with openbabel-wheel`) writes a second Mol2;
zchem reads all back, judged by InChI against the embedded molecule.
`self` must stay at 1 and `fail` at 0 (XYZ) and 1 (the others); the `diff`
columns (40 XYZ, 17 PDB and Mol2, 30 and 32 for PDB without CONECT orders
or without CONECT; `diff_stereo` 22 and 16) and the cross table against
RDKit's `DetermineBonds` (`z_right` 300, `rd_right` 20, `both_wrong` 20)
are explained in `docs/rdkit-differences.md` ("Bonds from 3D coordinates;
XYZ, Mol2 and PDB files"). `cage` (14 in every format, 13 of `rd_right`
and 1 of `both_wrong`) are the bridgehead marks of achiral cages RDKit
reads from the geometry and zchem drops ("Cage bridgeheads"). About five
minutes.

```bash
uv run scripts/compare_ccd.py ~/pdb/data/monomers/components.cif.gz
```

`zfail` must stay at 2 (SIK and UFU). `only_rd` and `differ` are explained in
`docs/rdkit-differences.md` ("Building from the CCD"); a new entry there
needs a look. `only_rd_cage` (205) and `differ_cage` (18) are the cage
bridgehead marks zchem drops ("Cage bridgeheads").

```bash
uv run scripts/compare_cip.py work/ccd_openeye.smi --ccd ~/pdb/data/monomers/components.cif.gz
```

`different`, `zchem_unknown` and `rdkit_unknown` are the CIP columns.
`different` must only list three-coordinate centres with a ring-closure digit
(a SMILES reading difference, see `docs/rdkit-differences.md`); the other two
must stay at 0, and so must `order_dependent` (the same molecule in shuffled
atom orders, zchem against itself) and, on the CCD, `not_read_back`
(shuffled SMILES zchem cannot read again: a writer or reader fault, seen
with aromatic `*` in fused rings). `rdkit_only` must stay at 0 too:
`rdkit_only_cage` (276 units, 136 molecules on the OpenEye set) are the
cage bridgehead marks zchem drops ("Cage bridgeheads"). The CACTVS SMILES
(`extract_ccd_smiles.py FILE CACTVS`) are the better test of rules 3 to 5:
OpenEye writes no mark on pseudo-asymmetric centres. The CCD has next to
nothing that makes descriptors depend on the atom order; for that, run the
script on fused cages with a mark on every atom and on aromatic rings with
`*`, `b` or `[s+]` next to a centre. The CCD part is informational; its atom tables disagree with the
dictionary's own names and coordinates often enough that every difference
has to be checked by hand.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_nontetrahedral.py --brief
```

Generated square planar, trigonal bipyramidal and octahedral complexes
(SMILES written by RDKit in random atom orders, and ideal 3D geometries as
Mol blocks; under a minute). `rd_self`, `zfail`, `self`, `rfail`, `graph`
and `stereo` must stay at 0 in both parts; `rd_order` (RDKit's own
canonical SMILES depending on the atom order) is informational. See
"Non-tetrahedral stereo" in `docs/rdkit-differences.md`.

```bash
uv run scripts/compare_stereo_extended.py
```

Allenes and even cumulenes (generated): every count except the `*_checked`
and `allene_inputs` columns must be 0. `--parts atrop` (atropisomers; RDKit's
test files extracted to `work/atrop_data/atropisomers`, see "Atropisomers"
in `docs/rdkit-differences.md`): `molfile`, `shuffle`, `real`, `distinct`
and `embed` must be 0; `cx` and `noconf` may only list the terphenyl and
the glutarimide described there, and `cx` also `AtropManyChiralsEnhanced`
(its OR and AND groups written inverted, the same molecule; RDKit's
`CanonicalizeEnhancedStereo` does not settle atropisomer bonds), `cip` the
12 known inputs (known gaps). `rdkit_self` (1) is RDKit's 3D Mol block of
the terphenyl, which carries one wedge for two axes. The embedding lines:
`embed`, `embed_zfail`, `embed_files`, `embed_files_zfail` and the
`_unoptimized` counts must be 0; `embed_attempts` and
`embed_files_attempts` (26 and 91 molecules, one seed) measure how often
distance geometry had to try again.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/stress.py --shuffle 1,2,3
```

Every row must end in `ok` with the shuffles agreeing, and the exponent
column should stay near 1 (2 for the families that need a whole-system
search per atom: `prism`, `cycloparaphenylene`). The fixed limits behind
this are listed at the end of `docs/rdkit-differences.md`.

```bash
uv run scripts/compare_depict.py work/ccd_openeye.smi
```

SMILES, 2D layout, Molfile and back. `layout_fail` and `rdkit_inchi_other`
must stay at 0 (`rdkit_inchi_cage`, 136, are the cage bridgehead marks
zchem drops; one of them, an alkylidene adamantane, gets a double-bond
configuration from the drawing as ZQH in "Cage bridgeheads"), and `zchem` must equal `flagged` (centres no wedge can
show, reported on standard error). The geometry counts are a quality
measure, not a pass mark.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_embed.py --brief work/ccd_openeye.smi
```

UFF and 3D coordinates on 3,000 molecules plus 400 hard ones (about 35
minutes, most of it RDKit). `uff_fail`, `stereo_rdkit`, `stereo_zchem`,
`only_rdkit` and `nondeterministic` must stay at 0, and `uff_diff` must
equal its `..untyped` (4 iron-sulfur clusters, for which RDKit's own energy
depends on how it read the molecule): the UFF energy of RDKit's conformers
agrees with RDKit's, zchem embeds what RDKit embeds, and every conformer
zchem writes reads back as the input molecule. The energy differences to
RDKit's conformers (`de_*`), the deviations from ideal bond lengths and
angles and the close contacts are a quality measure; the numbers of the last
run are in `docs/rdkit-differences.md` ("3D
coordinates"). The unit tests of `forcefield/uff.zig` compare against
RDKit's energies in `src/testdata/uff_reference.sdf`; that file only needs
regenerating for a new RDKit release.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_mmff.py --brief work/ccd_openeye.smi --optimize 2000
git -C ~/ghq/github.com/rdkit/rdkit archive Release_2026_09_2 Code/ForceField/MMFF/test_data | tar -x -C work
T=work/Code/ForceField/MMFF/test_data && tar xzf $T/MMFF_reference_logs.tgz -C $T
uv run scripts/compare_mmff.py --brief --sdf $T/MMFF94_dative.sdf --variants mmff94 \
    --log $T/MMFF94_reference.log   # likewise _hypervalent, and MMFF94s_* with mmff94s
```

MMFF94 and MMFF94s on 3,000 ordinary organic CCD molecules embedded by
RDKit (about 10 minutes, most of it RDKit), and on RDKit's copy of the
MMFF94 validation suite (the `_dative` and `_hypervalent` SD files of both
variants). On the suite every column must stay at 0, the totals of the
reference log included (`log_*`, 0.01 kcal/mol, the precision of the
coordinates in the SD files). On the CCD sample `zfail` and
`not_converged` must stay at 0, and every other count (types, charges at
1e-4, each kind of term and the total at 1e-3 kcal/mol) may only list
molecules marked `rdkit_reread` (2: hypervalent sulfur read from 3D) or
`kekule` (3: indolocarbazoles whose RDKit types depend on the Kekule
structure); `optimized` (0.05 kcal/mol from the same start) has those 5
plus 1 other local minimum under MMFF94. See "MMFF94" in
`docs/rdkit-differences.md`.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_3d.py --brief work/ccd_openeye.smi
```

2,000 organic molecules (H, B, C, N, O, F, Si, P, S, Cl, Br, I; at most 50
heavy atoms; about five minutes). Every descriptor column and
`identity_all`, `identity_heavy`, `h_layout`, `best_heavy`,
`inplace_heavy` and `h_coords` must stay at 0 (see "Alignment, RMSD,
conformer sets and 3D descriptors" in `docs/rdkit-differences.md`). For the
conformer sets (200 molecules,
`--conformers 10 --prune-rms 0.5`) `nondeterministic`, `prune_violations`,
`stereo_changed` and `embed_failed` must stay at 0.

```bash
uv run scripts/compare_shape.py --brief work/ccd_openeye.smi
```

1,500 organic molecules with at most 40 heavy atoms (about four minutes):
RDKit embeds two conformers each, both toolkits read the same SD files.
`usr`, `usr_score`, `usrcat_score`, `tanimoto_*`, `tversky`, `protrude`,
`shape_options_*`, `canonicalize*`, `set_*` and `network_*` must stay at 0
(`network_nodes` at 1 for the `no_flatten` set, `network_cage` 12 sets
whose nodes differ only by cage bridgehead marks RDKit keeps,
`network_rdkit_two_spellings` 4, `usrcat` at 0 with its
`_hypervalent_s` and `_ill_conditioned` counts informational; see "USR,
shape comparison, molecule transforms and scaffold networks" in
`docs/rdkit-differences.md`). The scaffold networks are compared with
RDKit 2025.9.1, run in a child process, because 2026.09.2's
`MurckoDecompose` raises.

```bash
uv run scripts/compare_depict_align.py work/ccd_openeye.smi --groups 400 --max-group 12 --min-group 2
```

Molecules that share a Murcko scaffold are drawn with `zchem depict
--molfile --align-to SCAFFOLD`. `core` (scaffold atoms not at the reference
coordinates), `rd_fail` and `inchi` must stay at 0 (`inchi_cage`, 2 on the
CCD, 377 and BR7, are InChIs without the cage bridgehead marks zchem
drops), except that `core` lists
the molecules whose scaffold has a stereo double bond drawn the other way
round in the reference (2 on the CCD: they get their own layout, and their
InChI is right). `no_match` is RDKit not finding the scaffold in the block
(aromaticity differences, 12 on the CCD). `close_atoms` counts bridged cages
(adamantane substituents, 5) and is informational. `svg.zig` tests include a
byte-exact drawing of ethanol: a plain drawing must not change, so check
`zchem depict` output of a few hundred molecules before and after a change
to it. There is no oracle for drawings; render some to PNG
(`uv run --with resvg-py`, `svg_string=`) and look at them.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_torsions.py work/ccd_openeye.smi --parts tfd,matrix
```

TFD on 2,000 organic molecules (RDKit conformer pairs, hydrogens as atoms,
the probe's atoms shuffled; about four minutes). In every setting `z_fail`,
`lists`, `weights`, `angles` and `tfd` must stay at 0 and the matrix
`differ` at 0; `mapping` (23: symmetric molecules where the two toolkits
take different first matches) and `rd_fail` (RDKit raises: no central
bond, or stereo on S/P read differently from the two conformers) are
informational. See "Torsion fingerprints (TFD)" in
`docs/rdkit-differences.md`.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_torsions.py work/ccd_openeye.smi --parts prefs,quality
```

ETKDG torsions. `prefs`: `differ`, `only_rdkit`, `only_zchem`, `pattern`
and `params` must stay at 0 for both table sets; `atoms` (296 and 1,470:
the same pattern through the same bond from another match) is
informational. `quality` (2,000 molecules, about twelve minutes, most of
it RDKit's 20 conformers per molecule): `stereo` must stay at 0 for the
zchem rows and `failed` at the 2 RDKit fails on too; the ETKDG mode
without UFF (`etkdg_v3_dg`) should stay near RDKit's own first conformer
(`rdkit_dg`) in TFD and energy. See "3D coordinates with ETKDG torsion
preferences" in `docs/rdkit-differences.md`.

```bash
uv run scripts/compare_torsions.py work/ccd_openeye.smi --parts o3a
```

Open3DAlign on 294 pairs of similar molecules (about a minute): in every
setting (MMFF, Crippen, reflect, accuracy 3 and 1, local only) `z_fail`,
`matches`, `score`, `rmsd` and `worse` must stay at 0. See "Open3DAlign"
in `docs/rdkit-differences.md`.

```bash
uv run scripts/compare_cxsmiles.py --brief work/ccd_openeye.smi
```

RDKit writes each molecule as CXSMILES with random stereo groups (no
coordinates, 2D, and 3D for a subset), atoms in random order; zchem writes
canonical CXSMILES, RDKit reads it back. `rfail`, `members`, `coords` and
`self` must stay at 0 (`cage`, 11/11/1, counts the cage bridgehead class
apart), `zfail` at 11 (malformed radical blocks RDKit
writes). `smiles` and `groups` (now 1/1 without coordinates, 1/1 in 2D,
1/4 in 3D) may only list the cases described in `docs/rdkit-differences.md`
("CXSMILES and enhanced stereo"); `rdkit_loss` and `rdcx` are RDKit's own,
informational.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_mordred.py --brief work/ccd_openeye.smi --sample 10000 --seed 2
```

mordred (mordredcommunity, RDKit 2026.09.2) on a fixed random sample; its
results are cached under `work/mordred` (about 500 s on ten processes the
first time, 280 MB). `--families` restricts both sides to some modules, so
the cheap ones can run on the whole file (`--sample 0`). Every family must
show 0 mismatches except: InformationContent (Kekulé structure, about 8% of
molecules), metal complexes (`fMF`, ring, bond, spiro and bridgehead
counts, ETA composite indices; on the whole file `RingCount` lists 5 metal
clusters), `ETA_epsilon_4` with N=N in an aromatic ring, and
`VR1_A` to `VR3_A` of long chains (ill-conditioned eigenvectors); see
`docs/mordred-differences.md`. `max_rel` should stay below 1e-11 except for
AdjacencyMatrix and Autocorrelation.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_mordred_3d.py --brief work/ccd_openeye.smi --sample 2000 --seed 1
```

RDKit embeds a sample of organic molecules (no metals, at most 50 heavy
atoms) with hydrogens into `work/mordred3d/*.sdf`; mordred and `zchem
mordred --3d` read that file (about a minute the first time). Every 3D
family must show 0 mismatches except molecules counted as `rdkit_reread`
(RDKit's stale sp3 hybridization from a Mol block; 1 molecule, 39 CPSA
values on this sample). `max_rel` should stay below 1e-11. `--families all`
compares all 1,826 descriptors; the 2D families then show what
`compare_mordred.py` does (InformationContent).

```bash
zig build test-wasm
```

Builds the wasm module and the native CLI, then `web/test.mjs` (Node 22)
compares canonical SMILES, descriptors (basic and the RDKit 217), mordred,
fingerprints and SVG drawings of a few hundred molecules of
`work/ccd_openeye.smi` (`ZCHEM_CORPUS`, `ZCHEM_SAMPLE`) with the CLI: all
must be identical. It also checks every error path and that memory does not
grow over 10,000 parse/free cycles. `ZCHEM_WASM=path` tests another build
(`-Dwasm-profile=small`, `-Dwasm-mordred`).

```bash
uv run scripts/check_linux.py work/ccd_openeye.smi --inchi ~/ghq/github.com/IUPAC-InChI/InChI
```

Linux, from macOS with Docker (colima): cross-compiles the unit tests
(ReleaseSafe, with and without InChI) and the CLI (ReleaseFast) for
`aarch64-linux-musl` and `x86_64-linux-musl`, runs the tests in an
`alpine` container (x86_64 under emulation; skipped when Docker cannot run
it) and compares `canon`, `desc`, `desc --rdkit`, `mordred`, `fp` (three
types), `sascore`, `embed` (default and `--torsions etkdg_v3`) and `inchi`
on 1,000 sampled molecules (300 for x86_64, `--x86-sample`) between the
macOS and the Linux build. Every test must pass and every output must be
identical ("check passed"); about 45 minutes, most of it builds and
emulation (`--fast` leaves out `embed`, `--skip-build` reuses the
binaries). Known: under emulation the x86_64 tests without InChI (no libc,
Zig's own threads) hang in a thread-pool test, which the script reports
without failing; with InChI they pass. Also under emulation, about one start in a
hundred of the x86_64 binary dies of a signal before doing anything (any
revision, `zchem --help` too); the script runs such a command again. Zig code gives the same bits
everywhere because nothing calls the C library's math functions (`src/libm.zig`, `detmath.zig`) and Zig does
not contract multiply-adds on its own; the `@mulAdd` of Gasteiger charges
and AUTOCORR2D is exact on x86_64 without FMA too (a slower software
`fma`). A difference to RDKit on x86_64 there is RDKit's (see the issue
about FMA ties), not zchem's.

```bash
zig build -Doptimize=ReleaseFast -Dinchi=$HOME/ghq/github.com/IUPAC-InChI/InChI
uv run scripts/compare_inchi.py work/ccd_openeye.smi --ccd ~/pdb/data/monomers/components.cif.gz
```

zchem's own InChI on the organic molecules (no metals, up to 70 heavy
atoms; about a minute). `rdkit`: `stereo`, `main`, `key`, `perceive` and
`zchem_fail` must stay at 0; `lonepair` (9 on the OpenEye set) are the
lone-pair centres with a ring-closure digit, `cage` (134) the cage
bridgehead marks zchem drops. `roundtrip`: `differ` and
`fail` must stay at 0; the `_rdkit_too` columns (15 and 6) are InChIs the
library itself does not reconstruct, and RDKit's round trip gives zchem's
result for each. `self` must stay at 0. `ccd`: `only_rdkit` must stay at 0
(`only_zchem` are the sulfonium centres of `lonepair`, `only_rdkit_cage`,
44, the cage class); `model_same_mol`
counts components whose built molecule differs from the stored InChI while
RDKit's InChI of the same SMILES is zchem's; `model_main` must stay at 0,
`model_stereo` at 6 (cyclohexylidenes RDKit cannot read, where zchem
agrees with the InChI of the 3D coordinates) and `model_fail` at 4. See
"InChI" in `docs/rdkit-differences.md`.

```bash
cd pg && pixi run test
pixi run -- ./test/run.sh --keep psql -X -v file=$PWD/../work/ccd_openeye.smi -f test/ccd_check.sql
```

The PostgreSQL extension, built and run against PostgreSQL 18 from the pixi
environment in `pg/`. The first command is the regression test (expected
output in `pg/test/expected`, rewritten with `./test/run.sh --accept`); the
second loads a whole corpus and compares index scans with sequential scans:
every `mismatch` row must be all 0.

```bash
uv run scripts/gen_salt_set.py work/ccd_openeye.smi > work/salts.smi
uv run scripts/compare_standardize.py --brief work/ccd_openeye.smi
uv run scripts/compare_standardize.py --brief --smiles-dialect rdkit work/salts.smi
uv run scripts/gen_standardize_sets.py work/ccd_openeye.smi --set metal > work/metals.smi
uv run scripts/gen_standardize_sets.py work/ccd_openeye.smi --set tautomer > work/tautomers.smi
uv run scripts/gen_standardize_sets.py work/ccd_openeye.smi --set stereo --every 20 > work/stereo.smi
uv run scripts/compare_standardize.py --brief work/metals.smi
uv run scripts/compare_standardize.py --brief --smiles-dialect rdkit --shuffles 1 work/tautomers.smi \
    --only tautomer,tautomers,tautomer_parent_full,super_parent_full
uv run scripts/compare_standardize.py --brief --smiles-dialect rdkit --cx work/stereo.smi
```

One line per operation. `differ`, `smiles_only`, `z_fail` and `self` must
stay at 0. `rd_unreadable` (RDKit's result is not a valid molecule:
hexafluorophosphate and the like) and `rank` (which of several sites keep
their charge, or which of several equal fragments is kept: decided by atom
ranks, which differ between the toolkits) are explained in
`docs/rdkit-differences.md` ("Standardization"). The script takes about six
minutes per file for those operations; the clean-up, parents and tautomers
take longer (run sets in parallel with `--only`). For them the other
columns are explained in "Standardization: metals, reionization, salts,
clean-up and parents" and "Tautomers": `differ` must stay at the few cases
listed there, `self` at 0 except on the stereo set (6ZL and the two
glycosides, whose many OR groups canonical CXSMILES does not settle).
Molecules with cage bridgehead marks zchem drops are left out (`n` 49,094
and 36,561); `self` on the clean-up, parents and tautomers lists a few
order dependences `main` has too, a different few with every change to the
set of lines, since the shuffles depend on the line (see "Cage
bridgeheads" in `docs/rdkit-differences.md`).

```bash
uv run scripts/compare_reactions.py --brief work/ccd_openeye.smi --rdkit-src ~/ghq/github.com/rdkit/rdkit
```

Reactions: `differ`, `stereo`, `z_fail`, `self`, `parse` and `validate`
must stay at 0; `cage` (7: a norbornene, an oxabicycle and a
diazabicycloheptane) are product sets that differ only by bridgehead marks
of an achiral cage RDKit keeps and zchem drops ("Cage bridgeheads"). `rd_rule`, `rd_order` and `rd_template` are product sets
where RDKit's stereo depends on the order atoms are written in (the script
checks that this is the only difference), `rd_unreadable` are products RDKit
cannot sanitize and `self_kekule` products with aromatic bonds on a ring
system that has no aromatic form; see "Reactions" in
`docs/rdkit-differences.md`. Normalizer: `differ` and `z_fail` must stay at
0; `choice` lists molecules where a transform fits at several places and
each toolkit takes the product that sorts first in its own canonical
SMILES. The script takes about ten minutes; `--limit 3000` gives a quick
check in two.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_rgroups.py work/ccd_openeye.smi --groups 300 --limit-subst 3000 --limit-mmpa 3000 --limit-resonance 20000
```

Core replacement, R-group decomposition, MMPA and resonance against RDKit
on organic CCD molecules (about eight minutes); the `cage inputs` (129) are
given to both toolkits without the cage bridgehead marks zchem drops, and
`core_cage`/`sidechains_cage` count results that differ from RDKit's only
by such marks (0). Every `self` must stay at
0 except resonance (1: a charged fused ring written in the Kekulé form found
first). replace: `core_nolabel`, `delete`, `subst_all`, `subst` 0;
`subst*_stereo` are RDKit's inverted centres (`*_wrong` only methoxy cases
where RDKit's reaction disagrees too); `core`/`sidechains` only label
numbers (`core` changes between runs of the same binary, 0 or 4, and both
move with the sample of groups, which zchem's scaffolds decide: 203 and
`sidechains_nolabel` 8, nitro groups whose charged dummy RDKit places on
another atom). rgd: `unmatched` and `rgroups` 0; `rows` (18 of 300) are RDKit
tie breaks by match order and core double-bond stereo. mmpa: everything
in `pairs` must be `rd_dedup` (RDKit merges results by a hash) or `stereo`
(P/S marks). resonance: `only_rd` 0; `only_z` diazo compounds and other
structures RDKit's walk order drops. See "Core replacement" and the
following sections of `docs/rdkit-differences.md`.

```bash
uv run scripts/compare_reaction_extras.py --brief work/ccd_openeye.smi --limit 3000 --rdkit-src ~/ghq/github.com/rdkit/rdkit
```

Reaction files, utilities, fingerprints and enumeration on organic
molecules. Every `io` line (`smarts`, `smiles`, `rxn`, `rxn3000`,
`rxn_sep`, `rxn3000_sep`, `files_*`) must have `differ`, `z_fail` and
`rd_fail` at 0 (`rd_loss`: RDKit's own V3000 round trip loses a radical).
The utility lines must have `differ` and `z_fail` at 0; `rd_aromatized` (2)
and `dummy_stereo` (side chains) are the deliberate differences in
"Reaction files, utilities, fingerprints and enumeration" in
`docs/rdkit-differences.md`. `fp_difference`, `fp_structural` and the
atom-pair and torsion variants must be all `same`; Morgan and RDKit-path
variants are informational. `enum_*` must be all `same`. The `run_*` lines
(zchem running reactions read from RXN files and reaction SMILES) are
informational: RDKit runs RXN reactions without implicit properties.
The script takes about two minutes.

```bash
uv run scripts/compare_mcs.py --brief --rdkit-timeout 20 work/ccd_openeye.smi
```

One line per option combination (2,000 pairs and 500 sets of 3 to 6 CCD
molecules). `smarts` and `self` must stay at 0. `differ` must only hold the
kinds explained in `docs/rdkit-differences.md` ("Maximum common
substructure"): `atoms` (RDKit prunes by bonds when maximizing atoms),
`complete` (RDKit's ring check on the smallest molecule only, and its
single-atom fallback) and `threshold` (RDKit stops when its smallest
molecule shares no bond). Details in `work/mcs.COMBO.tsv`. RDKit
looks at its timeout only between seeds, so the script kills a run at
twice `--rdkit-timeout` and counts it as `rd_cancel`; with `--rdkit-timeout
20` the whole run takes about forty minutes, almost all of it RDKit.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_rascal.py work/ccd_openeye.smi --cluster-sets 30 --cluster-size 40
```

RASCAL MCES (part a, 300 pairs, every option set including
`equivalent_atoms` and `equiv_bond_pruning`), Fraggle (b), the substructure
library (c) and `RascalCluster`/`RascalButinaCluster` (d); about half an
hour, most of it RDKit. In part a `differ` must only hold the one `default`
pair whose tie between equal MCESs zchem breaks differently even in RDKit's
bond order, and `bonds_dependent_without_canonical` the 6 `max_frag_sep2`
pairs (RDKit's own order dependence); `tie choice` lines are information.
In part b `similarity differs`, `fragment differs` and `order dependent`
must stay at 0; `fragment tie differs` (326) is another part of equal
similarity, `fragment cage differs` (4) one that differs only by the
bridgehead marks of an achiral cage zchem drops ("Cage bridgeheads").
In part d `threads_differ` must stay at 0 and `differ` at 2 or less for
the fuzzy clusters (MCES molecules cut through an aromatic system, whose
Kekule form is not RDKit's), 0 for Butina's; `MCES tie choice`
and `order (info)` are explained under "RASCAL clustering" in
`docs/rdkit-differences.md`.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_fragmentation.py work/ccd_openeye.smi --shuffles 2
```

BRICS, RECAP and stereoisomers on the organic CCD molecules (up to 60
heavy atoms; `--sample 5000` takes two minutes). `z_fail`, `rd_fail` and
`order_dep` must stay at 0, and so must `differ` for every `brics` and
`recap` item (`cage` counts products that differ only by cage bridgehead
marks RDKit keeps). `stereo` and `stereo_all` (and their "by InChI" lines) may
only list the cases of "Fragmentation and stereoisomers" in
`docs/rdkit-differences.md`: cage bridgeheads RDKit enumerates,
pseudo-asymmetric centres and ring stereo of bridged systems.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_writers.py work/ccd_openeye.smi --rdkit-src ~/ghq/github.com/rdkit/rdkit --parts smiles,smarts,adjust,abbrev,tautomer --queries 300
```

Writers and query tools on organic molecules (10,000 sampled for the
SMILES and abbreviation parts; about ten minutes). Every `*_zfail`,
`*_rfail`, `*_smiles`, `*_inchi`, `kekule_aromatic`, `random_canon`,
`rooted_first` and `fragment_differ` count of the `smiles` line must stay
at 0, and so must `differ` for `smarts`, every `adjust[...]` line and
`tautomer`. `mol_smarts` may only list `direction` (a single bond written
`/` reads back as single or aromatic), `abbreviations` only `*_lonepair`
(the input reading difference of `compare_rdkit.py`), `*_cage` (36 each:
the cage bridgehead marks zchem drops, RDKit given the input without them
agrees) and `linkers_rd_error` (RDKit's own invariant checks fail); see "Writers, query adjustment and
abbreviations" in `docs/rdkit-differences.md`.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_protonation_selfies.py work/ccd_openeye.smi --protonation-sample 0
```

Protonation states against Dimorphite-DL 2.1.0 (three pH windows), SELFIES
against selfies 2.2.0 and DeepSMILES against deepsmiles 1.0.1, on the
organic CCD molecules (about eight minutes with every molecule for the
protonation part; the default `--protonation-sample 10000` takes two).
The `cage inputs` (134) go to both sides without the cage bridgehead marks
zchem drops ("Cage bridgeheads"); without that SELFIES (a) and (b) and
every protonation window would list them.
Protonation (whole set): `differ` is 906/905/905, of which 900 per window
are `rdkit_stereo_hydrogen`; the five or six others are the atom-order ties
listed in the document, and a new one needs a look. `order` must stay at 0. SELFIES: (a) and (c)
may only fail the one iodine that exceeds its capacity, (b) none, (d) 0
text differences and 0 unreadable. DeepSMILES: `differ` 0, `refuses` 25
(rings outside the path, which the package encodes wrongly), decoding 0
differences. See `docs/other-tools-differences.md`.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_threads.py work/ccd_openeye.smi --lines 4000 --threads 2,3,7,0
uv run scripts/compare_threads.py work/ccd_openeye.smi --lines 800 --slow
```

`--threads`: standard output, standard error and exit status of every
threaded command must be identical for every thread count ("all
identical"). Run it on a ReleaseSafe build after a change to a handler or
to a model it shares between threads.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/bench_index.py check work/ccd_openeye.smi
uv run scripts/bench_index.py check work/ccd_cactvs.smi --seed 2
```

The fingerprint index against RDKit's `Bulk*Similarity` on the same bit
vectors: every line must report 0 queries or patterns differing ("check
passed"). Tanimoto and Dice are compared exactly; Tversky within 1e-12
(RDKit fuses multiply-adds, see "Fingerprint index searches" in
`docs/rdkit-differences.md`). The Morgan line is information (the metal
complexes of `fp_bits`). For timings:
`uv run scripts/bench_index.py bench work/chembl.smi` (the 1M-line ChEMBL
subset of `bench_all.py`; for a smaller input, `bench_index.py corpus`
pads it with RDKit-made variants).

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_fingerprints_extra.py work/ccd_openeye.smi
```

MQN, MAP4, Morgan generator options and the additional output of the
Morgan, atom-pair, torsion and RDKit-path fingerprints on the 47,492
organic molecules (more than an hour). Every `differ` must stay at 0 except
`mqn` (6); the `cage` column (134 cage inputs: 129 for `map4_shingles` and
`map4`, 112 `morgan_chiral_nobondtypes`, 122 `atompair_from_ignore_chiral`,
105 `torsion_from_ignore_chiral`, 0 elsewhere) counts inputs whose cage
bridgehead marks zchem drops, where RDKit given the input without them
agrees. `map4_tmap` needs `--tmap-python` (see the script). MAP4C is not
implemented.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_fingerprints_3d.py work/ccd_openeye.smi
```

E3FP (e3fp 1.2.7), the 3D pharmacophore fingerprints (`gobbi3d`,
`pharm3d`, against RDKit) and ElectroShape (ODDT) on 1,000 RDKit
conformers, and E3FP over several conformers of 250 molecules (about half
an hour). `gobbi3d`, `pharm3d*`, `e3fp_keep_hs` and `electroshape`
(`max_abs_diff` below 1e-4) must stay at 0. Every other `e3fp_*` line is 1
and the conformer lines are 4 (`e3fp_conf_each`), 2 (`first2`) and 1: one
sulfoximine whose N-H RDKit's `RemoveHs` keeps (see "E3FP" in
`docs/other-tools-differences.md`), so `total mismatches` is 20. A `zchem`
run that fails stops the script.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_aromaticity_graph.py work/ccd_openeye.smi
```

Aromaticity models, distance matrices, paths, subgraphs, environments,
symmetry classes and automorphisms on 8,000 organic molecules (about five
minutes; `--only a,b,c`). Every `mismatch`, `zchem_finer`,
`zchem_coarser`, `crossing` and automorphism `differ` must stay at 0, the
models `equal` except `mmff94` (1 `kekule_dependent`, 6
`zchem_kekule_dependent`: Kekule structures of large fused systems);
`cage` (19) are molecules whose classes RDKit gives once the cage
bridgehead marks zchem drops are removed. The `orbits` line (110: orbits
joining atoms of different hydrogen counts, as a molecule-as-query match
does) is informational. See "Aromaticity models and graph utilities" in
`docs/rdkit-differences.md`.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_build.py work/ccd_openeye.smi
```

BRICSBuild, molzip and MolEnumerator on 300 sampled organic molecules and
RDKit's enumerator test files (about fifteen minutes). `order_dep` and
every `brics_build*`, `molzip_mapnum` and `molzip_isotope` count must stay
at 0; `molzip_fragment` differs on 5, all where only zchem restores the
molecule (RDKit's dummies sharing an isotope). `enumerate_files` has
`z_fail` 1 (a file with query atoms the Molfile reader rejects); the
`differ` of `enumerate_gen` (6), `enumerate_v2000` (7) and
`enumerate_cx_gen` (7) may only be sets where RDKit lacks the molecule as
drawn (`parent lacking`) or the same inversion with a count range that
leaves it out. `cx_roundtrip`: `features` and `fields` 0, `mol` only the
imine of "Building, joining and enumerating" in
`docs/rdkit-differences.md`; `stereo` (4 canonical) is informational.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_conformers.py work/ccd_openeye.smi
```

Constraints, L-BFGS, torsion scans and RMSD matrices (about forty
minutes). Constraints (100 molecules per type and force field): `e_start
max` must stay below 1e-6 and `e_end max` below 1e-2 for distance,
position and fixed atoms; the angle and torsion rows list cases where the
constraint forces a clash (UFF, up to 10^11 kcal/mol) or ends at a
degenerate angle (8MS, MMFF torsion, 406 kcal/mol: an H-C-C angle of
179.98 degrees, where RDKit measures another dihedral on the 4-decimal
coordinates). L-BFGS: `not converged` 0 for both methods; the counts of
lower and higher minima are informational. Scans: 102 of 105 profiles
within 0.1 kcal/mol (DXG, A38, 5WC land in another basin). `rms` max below
1e-5, Butina 60/60, Boltzmann weights to 1e-15. See "Conformer tools" in
`docs/rdkit-differences.md`.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_constrained_embed.py work/ccd_openeye.smi
```

Bounds matrices and constrained embedding (about twenty minutes):
`triangle`, `z_fail`, `rd_fail`, `z_only_fail`, `stereo` and `outside` must
stay at 0; the bound differences, `rd_conf`/`rd_self` and the RMSDs
(`above_0.1` 5 against RDKit's 17) are a quality measure. Part c is
`compare_pharm3d.py` part (d).

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_pharm3d.py
```

3D pharmacophores and feature maps on 1,000 RDKit conformers (about half
an hour). `pharm_set`, `pharm_fail`, `map_score`, `map_fail`, `map_ref`,
`text_diff`, `write_ref_diff`, `merge_diff`, `emb_z_fail` and
`emb_z_worse` must stay at 0; `pharm_order` (6) and `pharm_atom_order`
(56) are the same assignments listed in another order, `map_closest_rdkit`
counts probes where RDKit's own Closest mode (its stale loop variable)
differs, and the `emb_*_conf`/`_met` counts compare how many conformers
keep the bounds.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_ms.py work/ccd_openeye.smi
```

Formulas and masses against RDKit, isotope patterns against IsoSpecPy and
molmass, adducts and formula search (about four minutes): every line must
print `ok` ("all checks passed"); the `info` and `data` lines are
informational. See `docs/mass-spec.md`.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_property_models.py work/ccd_openeye.smi
```

NP score, ESOL, the efficiencies and the flat columns of `complexity` on
5,000 molecules, and order independence on 1,000 (about twenty minutes):
every `differ` and every `order` line of zchem must stay at 0. Boettcher
complexity against the Boskovic group's code (3,000 molecules: 699 equal,
2,148 differ, 153 undefined in both) is explained by the classes the
script prints (`d`, `b`, `s`, `rank`, `explicit hydrogen atom`,
`reference undefined`), and `other` must stay at 0; `order reference
Boettcher` (7 of 267) is the reference's own order dependence. See
"Boettcher complexity" in `docs/other-tools-differences.md`.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_dataset_tools.py
```

`featurize`, `split`, `dataset` and `sdf` against RDKit and the existing
commands (about half an hour): every check must print `ok`; the `..`
lines are informational (25 of 47,622 molecules whose RDKit canonical
SMILES depends on the atom order). See `docs/dataset-tools.md`.

```bash
zig build -Doptimize=ReleaseFast
uv run scripts/compare_desc3d_vectors.py work/ccd_openeye.smi
```

AUTOCORR2D/3D, RDF, MORSE, WHIM, GETAWAY, the Coulomb matrix, SASA and
DCLV on 1,500 RDKit conformers (about twenty minutes): every `molecules`
and `elements` count must be 0 (`max_rel_ok` is the largest relative
difference within tolerance).

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_jazzy.py work/ccd_openeye.smi
```

`zchem jazzy` against the Jazzy package (0.1.3, kallisto 1.0.10, RDKit
2024.03.1) on 3,000 organic molecules embedded as Jazzy embeds them and six
built chains of more than 257 atoms (about fifteen minutes): `fail_jazzy`,
`fail_zchem`, `atoms`, `molecule`, `big_atoms`, `big_molecule` and
`big_fail` must stay at 0 ("check passed"). `rings` (1: RDKit 2024.03.1
counts symmetrized SSSR rings, zchem relevant cycles) and `rounding` (0) are
informational, and `big_as_shipped` (6) is kallisto counting atoms from
index 257 on as their own neighbours. See "Jazzy and kallisto" in
`docs/other-tools-differences.md`.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_scaffold_tree.py all work/ccd_openeye.smi
```

Scaffold trees against ScaffoldGraph (RDKit 2025.9.1), Ertl's functional
groups, ring systems and Cremer-Pople puckering (about half an hour). tree:
`order_dependent` 0, and only `tiebreak_13` (414: rule 13 ties broken by
SMILES order) and `rule_04_vs_08` (2) differ from `same` and `acyclic`;
`ifg` and `rings` all `same`; pucker: every `mismatches` 0 and `sanity
failures` 0. See "Scaffold trees" in `docs/other-tools-differences.md`.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_query_features.py work/ccd_openeye.smi
```

Query Mol blocks (RDKit's test files and generated V2000/V3000 queries)
matched against 3,000 molecules, and written back by zchem for RDKit
(about two minutes): every `z_fail`, `differ`, `pair_differ`, `w_fail`
and `rd_fail` must stay at 0. See "Query Mol blocks" in
`docs/rdkit-differences.md`.

```bash
zig build -Doptimize=ReleaseSafe
uv run scripts/compare_more_formats.py
```

CDXML, MRV and sequence formats against RDKit (about three minutes).
seq: every count 0. mrv: `fail_*`, `read_*`, `write_fail_*`, `write_*`,
`files_fail`, `files_z_accepts`, `sgroup_write_differ`, `sgroup_write_mol`,
`sgroup_write_unreadable` and `sgroup_write_fail` 0 (`sgroup_write_same`
64: RDKit reads the molecule and the S-groups of the original from what
zchem wrote; `sgroup_write_rd_own_unreadable` 6 is RDKit not reading its
own block); `read_cage_*` and `write_cage_*`
(4 and 2, 4 and 0) are InChIs without the cage bridgehead marks zchem
drops; `files_differ` (4: `NewChiralTestNoChiral`) and
`files_query_differ` (2: `marvin12`) are explained in
`docs/rdkit-differences.md`. cdxml: `fail`, `differ_stereo`,
`differ_graph`, `queries_differ` and `queries_fail` 0 (`queries_restricted`
8: the files with ChemDraw atom restrictions, compared with RDKit's
`parseQueries` reading), `count` 1
(`bad-cdxml.cdxml`), `rd_drops_cip` (5 files, 37 molecules) RDKit's
ChemDraw reader losing CIP labels.

## Conventions

- RDKit is the reference and the test oracle, not ground truth. When zchem
  disagrees with RDKit, find out which one is right; record deliberate
  differences in `docs/rdkit-differences.md`.
- RDKit sources: `~/ghq/github.com/rdkit/rdkit`. The working tree there is
  older than the Python package used as oracle (2026.09.2) and behaviour has
  changed in between. Read the matching release without checking it out:
  `git -C ~/ghq/github.com/rdkit/rdkit show Release_2026_09_2:Code/GraphMol/Atom.cpp`.
- Chirality tags are relative to the atom's bond list, followed by an implicit
  hydrogen and then a lone pair (see `mol.ChiralTag`).
- Every reader ends in the same pipeline: stereo marks from the input, then
  `hydrogens.removeHs`, `sanitize_mod.sanitize`, `stereo.cleanup`. Readers
  only translate what the format says; which marks are real is decided in
  `stereo.cleanup`.
- Invariants used for canonical ranking must not depend on atom order; in
  particular not on which rings the ring finder happened to pick.
- Bond valences are tracked in half-bond units so aromatic bonds stay integral.
- `cip.zig` mirrors RDKit's `CIPLabeler` function by function. Keep it that
  way: a deliberate deviation gets a comment at the spot and an entry in
  `docs/rdkit-differences.md`. RDKit's legacy `_CIPCode` (what `MolFromSmiles`
  sets) is a different, less accurate algorithm and not a reference.
- `reaction.zig` follows RDKit's `ReactionRunner.cpp` function by function
  (each function names its counterpart). Product atoms are built in RDKit's
  order (template atoms, then reactant atoms as they are reached) and
  chirality tags are relative to the resulting bond lists, so that order is
  part of the algorithm. Where RDKit's stereo result depends on the order
  of the reactant's atoms or of the templates, zchem's must not: those
  spots are marked "Deliberately not RDKit" and listed in
  `docs/rdkit-differences.md`.
- In `pg/`, Zig code never calls PostgreSQL and never lets an error cross
  into C: PostgreSQL's `longjmp` would skip `defer`s. The exceptions are C
  functions written never to raise: `zpg_mem_alloc`/`zpg_mem_free` (all
  Zig memory comes from the `zchem` memory context), the interrupt flag and
  the panic hook. Glue functions return a
  status and a buffer; the C side copies and raises. A change to
  `serialize.zig`'s layout needs a new version number, since stored values
  outlive the code. An optional addition can instead go behind a new flag
  bit, as the stereo groups did: molecules without it must serialize to the
  same bytes as before (the layout test checks this).
- Code, comments, commits and docs are in English. Conventional commits.
