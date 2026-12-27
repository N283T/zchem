# zchem — cheminformatics toolkit in Zig (RDKit as reference and oracle)

## Checks

```bash
zig build
zig build test --summary all
zig build test --summary all -Dinchi=$HOME/ghq/github.com/IUPAC-InChI/InChI
zig build test-c
zig build test-cli
zig build lib -Doptimize=ReleaseSafe && (cd python && uv run pytest)
zig build test-wasm
uv run --with ruff ruff check scripts && uv run --with ruff ruff format --check scripts
cd pg && pixi run test
```

- Both `test` runs must pass. `-Dinchi=PATH` (IUPAC-InChI/InChI checkout,
  tag v1.07.5) compiles InChI into the `zchem` module; without it
  `zchem.inchi` returns `error.InchiNotAvailable`. The same option gives
  `libzchem` (C, Python) its InChI functions: `zig build lib -Dinchi=PATH`
  also installs `libinchi.a`, which `libzchem.a` needs, and `zig build
  test-c -Dinchi=PATH` and the Python tests then run the InChI checks. Wasm
  with InChI: `zig build wasm -Dwasm-inchi -Dinchi=PATH` (targets
  `wasm32-wasi`).
- `zig build test` also runs the tests of `src/main.zig` and `src/cli_*.zig`
  (imported by the `test` block at the end of `main.zig`), but not
  `scripts/check_cli.py`: that is `zig build test-cli` (exit statuses,
  messages, output file equal to an input, closed stdout, broken pipes,
  unreadable inputs, option values out of range).
- `-Dtest-filter=TEXT` keeps tests whose names contain TEXT. `zig build
  test-bin -Dtarget=aarch64-linux-musl` installs the unit tests as
  `zig-out/bin/zchem-test` without running them; `scripts/check_linux.py`
  runs them in a container and compares command output with the macOS
  build (must report "check passed"). Native x86_64 Linux (WSL2) and
  Windows (`x86_64-windows-gnu`) unit tests and 12-command byte-for-byte
  determinism have also been verified (see `docs/validation.md`).
- User guide `docs/guide/`: every `console` block is run and compared by
  `zig build check-docs` (`scripts/check_guide.py`), every Zig excerpt comes
  from `docs/guide/examples/zig/`, compiled and run by `zig build
  test-guide` (`-Dguide=NAME` for one file). A change to a command's output
  or a public function the guide uses needs the page updated: `python3
  scripts/check_guide.py --update docs/guide/PAGE.md`, then read the diff.
- `pg/`: `./test/run.sh --accept` rewrites the expected output.
- `formal/` (Lean 4 proofs of `fpindex.zig` bounds and skips,
  `embed.triangleSmooth`, the matching behind `kekulize.zig`; theorem map in
  `formal/README.md`): `cd formal && lake exe cache get && lake build`, no
  `sorry`. CI does not build it.
- CI runs the build/test targets above on Linux and macOS, the guide, wasm,
  ruff, Python bindings, the wheels and the PostgreSQL extension. It does
  **not** run the differential tests: run locally the ones a change touches.

### Differential tests

Test input (`work/` is git-ignored):

```bash
zig build -Doptimize=ReleaseSafe
python3 scripts/extract_ccd_smiles.py ~/pdb/data/monomers/components.cif.gz > work/ccd_openeye.smi
```

(`extract_ccd_smiles.py FILE CACTVS` gives the CACTVS SMILES;
`make_chembl_subset.py chembl_37_chemreps.txt.gz -n 1000000 >
work/chembl.smi` the 1M ChEMBL benchmark set.)

Columns a script says must stay at 0 (`self`, `zfail`, `order_dependent`,
`inchi` round trip, ...) are regressions when they move. Every other
difference must be one explained in `docs/rdkit-differences.md` (or
`docs/mordred-differences.md`, `docs/other-tools-differences.md`); a new
entry needs a look. Exact commands, options, run times and the expected
count of every column: "Running the checks" in `docs/validation.md`.
Many scripts have a `cage` column: marks on bridgeheads of achiral cages,
which zchem drops on purpose ("Cage bridgeheads").

Run the script for the area you change:

- `compare_rdkit.py` — reading and canonical SMILES vs RDKit and InChI
- `compare_descriptors.py` — descriptors, fingerprints, similarity
- `compare_descriptor_list.py` — the 217 of `CalcMolDescriptors`
- `compare_rdkit_props.py` — RDKit's atom/bond getters (`graph atoms`)
- `compare_smiles_dialect.py` — reading RDKit-written SMILES, both dialects
- `compare_scaffold.py`, `compare_scaffold_tree.py` — scaffolds, trees, IFG,
  puckering
- `compare_molhash.py` — `molhash`, `reghash`, JSON
- `compare_filters.py` — filter catalogs, MaxMin, Butina
- `compare_fingerprints.py`, `compare_fingerprints_extra.py`,
  `compare_fingerprints_3d.py` — layered/ErG/Pharm2D/MHFP; MQN/MAP4/Morgan
  options/additional output; E3FP, 3D pharmacophores, ElectroShape
- `compare_features.py` — chemical features, rules, SA score
- `compare_substruct.py` — substructure search, SMARTS parsing
- `compare_molfile.py`, `compare_formats.py`, `compare_more_formats.py`,
  `compare_ccd.py`, `compare_cxsmiles.py`, `compare_query_features.py` —
  file formats (Molfile; XYZ/PDB/Mol2; CDXML/MRV/sequences; CCD; CXSMILES;
  query Mol blocks)
- `compare_cip.py`, `compare_nontetrahedral.py`, `compare_stereo_extended.py`
  — CIP, non-tetrahedral stereo, allenes and atropisomers
- `compare_depict.py`, `compare_depict_align.py` — 2D layout, `--align-to`
- `compare_embed.py`, `compare_constrained_embed.py`, `compare_mmff.py`,
  `compare_conformers.py`, `compare_torsions.py` — embedding, UFF, MMFF,
  constraints, conformer tools, TFD/ETKDG/O3A
- `compare_3d.py`, `compare_shape.py`, `compare_gaussian_shape.py`,
  `compare_desc3d_vectors.py`, `compare_pharm3d.py`, `compare_jazzy.py` —
  3D descriptors, RMSD, shape, Gaussian shape overlay (`rdShapeAlign`),
  USR, networks, 3D vectors, SASA, pharmacophores, Jazzy
- `compare_mordred.py`, `compare_mordred_3d.py` — mordred 2D and 3D
- `compare_inchi.py`, `compare_ccd_inchi.py` — InChI (build with `-Dinchi`)
- `compare_standardize.py` (with `gen_salt_set.py`,
  `gen_standardize_sets.py`) — standardization, tautomers, parents
- `compare_reactions.py`, `compare_reaction_extras.py`, `compare_rdchiral.py`
  — reactions, RXN/MRV files, utilities, enumeration, rdchiral
- `compare_rgroups.py`, `compare_fragmentation.py`, `compare_build.py`,
  `compare_mcs.py`, `compare_rascal.py`, `compare_mmp_index.py`,
  `compare_frag_replace.py` — R groups, MMPA, MMP indexing (`mmpdb`),
  CReM fragment replacement, resonance, BRICS, RECAP, stereoisomers,
  BRICSBuild/molzip/enumerator, MCS, RASCAL, Fraggle
- `compare_writers.py` — SMILES variants, SMARTS writer, query adjustment,
  abbreviations, tautomer queries
- `compare_aromaticity_graph.py` — aromaticity models, graph utilities
- `compare_protonation_selfies.py` — Dimorphite-DL, SELFIES, DeepSMILES
- `compare_ms.py`, `compare_property_models.py`, `compare_dataset_tools.py`
  — mass spec, NP/ESOL/complexity, dataset tools
- `compare_threads.py` — every `--threads` command at several thread counts,
  byte for byte (ReleaseSafe; after changing a handler or a shared model)
- `bench_index.py check` — fingerprint index against RDKit's bulk similarity
- `fuzz_dummies.py`, `stress.py` — order independence with `*` atoms;
  worst-case scaling
- `check_linux.py` — Linux builds give the same output as macOS
- `bench_all.py` — benchmark table (`--write-docs docs/benchmarks.md`)

## Reference & data

- Oracle: RDKit 2026.09.2 (Python package). Sources at
  `~/ghq/github.com/rdkit/rdkit`; the working tree there is older than the
  oracle, so read the matching release without checking it out: `git -C
  ~/ghq/github.com/rdkit/rdkit show Release_2026_09_2:Code/GraphMol/Atom.cpp`.
- Scaffold and scaffold-network oracles run RDKit 2025.9.1 in a child
  process (2026.09.2's `MurckoDecompose` raises); ScaffoldGraph is pinned to
  2025.9.1 too.
- Other oracles: mordredcommunity, Jazzy 0.1.3 (kallisto 1.0.10, RDKit
  2024.03.1), e3fp 1.2.7, ODDT, Dimorphite-DL 2.1.0, selfies 2.2.0,
  deepsmiles 1.0.1, IsoSpecPy and molmass, rdchiral (`--rdchiral`
  checkout), the MAP4 reference code.
- InChI: `~/ghq/github.com/IUPAC-InChI/InChI` at v1.07.5.
- CCD: `~/pdb/data/monomers/components.cif.gz`. ChEMBL:
  `chembl_37_chemreps.txt.gz`.
- Deliberate differences and their reasons: `docs/rdkit-differences.md`,
  `docs/mordred-differences.md`, `docs/other-tools-differences.md`.

## Invariants

- RDKit is the reference and test oracle, not ground truth. When zchem
  disagrees, find out which is right; record deliberate differences in
  `docs/rdkit-differences.md`.
- Many modules are ports of a named RDKit (or other package) source,
  function by function, each function naming its counterpart: `cip.zig`
  (RDKit's `CIPLabeler`), `reaction.zig` (`ReactionRunner.cpp`),
  `potential_stereo.zig` (`FindStereo.cpp`), `forcefield/mmff.zig`,
  `tfd.zig`, `o3a.zig`, `mrv_sgroup*.zig`, `reaction_template.zig`
  (rdchiral), `jazzy.zig`/`kallisto.zig`, and others. Keep them that way. A
  deliberate deviation gets a comment at the spot ("Deliberately not RDKit")
  and an entry in the differences document. RDKit's legacy `_CIPCode`
  (`legacy_cip.zig`, used only for chiral fingerprints) is not a CIP
  reference.
- `reaction.zig` builds product atoms in RDKit's order (template atoms, then
  reactant atoms as reached), and chirality tags are relative to the
  resulting bond lists, so that order is part of the algorithm. Where
  RDKit's stereo result depends on reactant atom order or template order,
  zchem's must not.
- No result may depend on input atom order (the `self`/`order` columns):
  canonical ranking invariants must not depend on which rings the ring
  finder picked; MCS renumbers molecules by canonical rank first;
  stereoisomers enumerate in canonical element order; canonical CXSMILES
  with OR/AND groups writes every inversion of the groups and keeps the
  smallest text.
- `relevant_cycles.zig` (RDKit's ring set) is used only for RDKit-defined
  counts (`RingCount`, ring kinds, `fr_*`, Muegge, mordred ring counts,
  `SPS`), never for canonical ranking or aromaticity.
- `potential_stereo.zig` serves only the descriptors defined on it; it never
  changes zchem's stereo perception. Readers use the default aromaticity
  model; `aromaticity_models.apply` is for explicit re-perception.
- Chirality tags are relative to the atom's bond list, followed by an
  implicit hydrogen, then a lone pair (`mol.ChiralTag`).
- Every reader ends in the same pipeline: stereo marks from the input, then
  `hydrogens.removeHs`, `sanitize.sanitize`, `stereo.cleanup`
  (`builder.perceive` for readers with coordinates). Readers only translate
  what the format says; which marks are real is decided in `stereo.cleanup`.
- Cage bridgeheads: `stereo.cleanup` drops marks on the bridgeheads of
  achiral cages and inverts a chiral cage's marks together
  (`cage_locks.zig`); RDKit keeps them. Deliberate ("Cage bridgeheads").
- Code that removes or renumbers atoms calls `remapStereoGroups`; code that
  removes atoms or cuts bonds carries atropisomer marks with
  `atrop.carryMarks`, and next to every `atrop.carryMarks` call
  `nontetrahedral.carryMarks`. Hydrogens on a non-tetrahedral centre stay
  atoms.
- Bond valences are tracked in half-bond units so aromatic bonds stay
  integral.
- Default output is byte-identical: the canonical SMILES writer's defaults
  (golden test over `src/testdata/ccd_sample.tsv`; after a deliberate change
  to the canonical form regenerate with `scripts/update_golden.py` and
  review the diff); a plain `svg.zig` drawing (byte-exact ethanol test;
  every option defaults off); lenient sanitization on a molecule strict
  sanitization accepts (same bytes, no warnings); `ParseOptions.rdkit_*`
  marks options (same molecule returned).
- Determinism across platforms: nothing calls the C library's math. The
  embedder and UFF use `forcefield/detmath.zig`; everything else uses
  `src/libm.zig` instead of `@exp`, `@log`, `@sin`, `@cos`, `@log2`,
  `@log10`, `std.math.pow`/`log2`/`log10` (`check_linux.py` reports a stray
  one). A seed means the same coordinates everywhere.
- `embed.embed` stays byte-identical for a given seed: constrained
  embedding leaves the unconstrained path untouched
  (`Options.constrained()`), and the default `Options.torsions = .zchem`
  stays as it is when the ETKDG torsions change.
- Fingerprints: Morgan is bit-identical to RDKit.
- `fpindex.zig`: search results must equal `bruteForce` (randomized test); a
  file layout change needs a new `version`; a change to a bound or skip rule
  needs its theorem in `formal/`.
- `--threads`: a stateless line-command handler declares `pub const
  thread_safe = true`, takes the molecule as `*const`, reports through
  `Line.log`/`Line.failures`, and is listed in `Cli.threaded_commands`.
  Shared models are immutable; per-molecule caches stay in the `Mol`. Output
  must be identical at every thread count.
- CLI: adding a command is an entry in `src/cli_help.zig`'s `commands`
  (without `text` if the command prints its own help) plus its dispatch line
  in `main.zig`; a command that writes records is listed in
  `Cli.file_output_commands` (enables `-o`). Line commands go through
  `src/cli_lines.zig`; commands that hold input in memory or fold a summary
  use `src/cli_batch.zig`'s `Runner`. Every line command follows the
  name-column rule of `src/cli_common.zig`: SMILES lines copy the rest of
  the input line, tables with a header end in a `name` column (`endRow`),
  other lines in a tab and the name (`endLine`).
- Bindings: a function added to `src/c_api.zig` (root of `libzchem`, not
  part of the `zchem` module) needs its declaration in `include/zchem.h`, a
  check in `capi/test.c`, its signature in `python/zchem/_lib.py`, a wrapper
  in `python/zchem/__init__.py` and a test in `python/tests`. Lists come back
  as malloc'ed arrays of handles or one string with a line per item; InChI
  functions report "built without InChI" without `-Dinchi`. A function added
  to `src/wasm_api.zig` needs its wrapper in `web/zchem.js`,
  `web/zchem.d.ts` and a check in `web/test.mjs` (which lists every export).
- `serialize.zig` (what `pg/` stores): a layout change needs a new version
  number, since stored values outlive the code. An optional addition can go
  behind a new flag bit instead (as stereo groups did): molecules without it
  serialize to the same bytes as before (layout test).
- `pg/`: Zig code never calls PostgreSQL and never lets an error cross into
  C (PostgreSQL's `longjmp` would skip `defer`s). The exceptions are C
  functions written never to raise: `zpg_mem_alloc`/`zpg_mem_free` (all Zig
  memory comes from the `zchem` memory context), the interrupt flag and the
  panic hook. Glue functions return a status and a buffer; the C side
  copies and raises. `pg/src/zchem_pg.c` is the only code that calls the
  server, `pg/src/glue.zig` the only code it calls. SQL added after a
  release goes into an upgrade script (`pg/sql/zchem--0.2--0.3.sql`, listed
  in `build.zig`), never into a released version's script. `tfp` header
  changes need a new `TFP_VERSION`; a fingerprint kind keeps its number
  (`FingerprintKind` in `glue.zig`).

## Gotchas

- Zig 0.17 API: `std.ArrayList` is unmanaged (pass the allocator to every
  call), I/O goes through `std.Io`, `main` takes `std.process.Init`. No `**`
  (use `@splat`); `@typeInfo` lists fields as `field_names`/`field_types`.
- `@hasDecl` sees only `pub` declarations: an optional hook a generic
  function looks for (`begin`, `thread_safe`, `after`) must be `pub` or it is
  silently skipped.
- SMILES dialects: by default zchem reads OpenSMILES; RDKit reads lone-pair
  centres with a ring-closure digit differently (`--smiles-dialect rdkit`,
  `ParseOptions.smiles_dialect`). This is the `lonepair` column of the
  comparisons.

## Do not

- Edit generated files by hand; rerun their generator:
  `element_data.zig` (`gen_elements.py`), `forcefield/uff_params.zig`
  (`gen_uff_params.py`), `forcefield/mmff_params.zig`
  (`gen_mmff_params.py`), `embed_torsions_data.zig`
  (`gen_torsion_prefs.py`), `o3a_data.zig` (`gen_o3a_data.py`),
  `kallisto_data.zig` (`gen_kallisto_data.py`), `descriptors3d_data.zig`
  (`gen_desc3d_data.py`), `filter_data/*.tsv` (`gen_filter_data.py`),
  `sa_scores.bin` (`gen_sa_scores.py`), `np_scores.bin`
  (`gen_np_scores.py`); test references `testdata/uff_reference.sdf`
  (`gen_uff_testdata.py`), `testdata/mmff_reference.sdf`
  (`gen_mmff_testdata.py`), `testdata/jazzy_reference.sdf`
  (`gen_jazzy_testdata.py`), `testdata/descriptor_list.tsv`
  (`compare_descriptor_list.py --write-reference`), the mordred references
  (`compare_mordred.py` / `compare_mordred_3d.py --write-reference`).
- Port e3fp: it is LGPL, so `fingerprint_e3fp.zig` is an independent
  implementation.
