# zchem user guide

Task-oriented pages for the command line and the Zig library. Each starts
from something you want to do and shows the command line and the Zig API next
to each other, with the RDKit equivalent where there is one. What zchem
agrees and disagrees with RDKit on is measured elsewhere: the validation
section of the [README](../validation.md) and
[docs/rdkit-differences.md](../rdkit-differences.md).

## Pages

| Page | What you can do |
|---|---|
| [Getting started](getting-started.md) | build, first commands, use zchem as a Zig dependency |
| [Using zchem as a Zig library](library.md) | `zig fetch` by tag, public vs internal modules, conventions, compatibility promise, WASM footprint |
| [Reading and writing molecules](reading-and-writing.md) | SMILES, CXSMILES, Mol/SD, XYZ, Mol2, PDB, JSON, CDXML, Marvin, sequences, SELFIES, DeepSMILES, InChI, `convert` |
| [Canonical SMILES and stereo](canonical-smiles-and-stereo.md) | canonical and random SMILES, CIP labels, enhanced stereo groups, allenes and atropisomers, square planar and octahedral centres, aromaticity models, SMILES dialects |
| [Substructure search](substructure-search.md) | SMARTS, molecules and query Mol blocks as queries, query adjustment, tautomer queries, MCS and RASCAL, filter catalogs, features, substructure libraries, graph utilities |
| [Descriptors](descriptors.md) | basic, RDKit's 217, mordred 2D and 3D, 3D shape descriptors and vectors, surface area and volume, rules, QED, SA score |
| [Property models](property-models.md) | NP-likeness, ESOL solubility, complexity, ligand efficiency, Pfizer and GSK rules |
| [Mass spectrometry](mass-spectrometry.md) | formulas, isotope patterns, adducts, formulas for an accurate mass |
| [Fingerprints and similarity](fingerprints-and-similarity.md) | every fingerprint type, Morgan generator options, similarity metrics, Fraggle, the on-disk index, picking and clustering |
| [Pharmacophores](pharmacophores.md) | 3D pharmacophore matching, feature maps, fingerprints of conformers |
| [Datasets](datasets.md) | deduplicate and filter, train/validation/test splits, featurize to a matrix, SD files and tables |
| [Standardization](standardization.md) | clean-up, parents, salts, tautomers, protonation states |
| [Fragmentation and enumeration](fragmentation-and-enumeration.md) | Murcko, scaffold trees, ring systems, functional groups, BRICS, RECAP, R-groups, MMPA, stereoisomers, resonance, reactions, libraries, building from fragments |
| [3D](three-d.md) | embedding, constrained embedding, UFF and MMFF, conformers (clusters, weights, scans, rotor search), alignment, RMSD, TFD, O3A, shape |
| [Drawing](drawing.md) | SVG, options, grids, reactions, aligned depictions |
| [Parallel processing and performance](parallel-and-performance.md) | `--threads`, the worker pool, tips |
| [WebAssembly](webassembly.md) | zchem in the browser and Node |
| [C and Python bindings](bindings.md) | what they cover and what they do not |
| [RDKit to zchem](rdkit-cheatsheet.md) | RDKit function, zchem API, command |
| [Tour](tour.md) | the README's former command line, library and C interface sections (examples not run) |

The PostgreSQL extension has its own documentation, [pg/README.md](../../pg/README.md),
and the fingerprint index file format is in [docs/fpindex.md](../fpindex.md).

## How the examples are kept honest

Every example runs.

- A `console` block is a list of `$ command` lines followed by the expected
  output. `scripts/check_guide.py` runs each command with the `zchem` you
  built on `PATH`, in a temporary directory that holds a copy of
  [examples/](examples/) (`drugs.smi` and the other small input files), and
  compares the output exactly. A last line `...` in the expected output means
  "and possibly more"; the lines before it still have to match. Some blocks
  need an optional build (InChI, the C library, WebAssembly) and say so in
  their info string; they are skipped when that build is missing.
- A Zig excerpt comes from a real file in
  [examples/zig/](examples/zig/): each file has one or more `test` blocks,
  compiled and run against the `zchem` module, and the page shows the lines
  between the `// region:` and `// endregion` markers. The checker compares the
  excerpt with the file.

```bash
zig build check-docs     # build, then run every console block, compare every excerpt and link
zig build test-guide     # compile and run the Zig examples
zig build test-guide -Dguide=first_steps    # one example file
python3 scripts/check_guide.py --update docs/guide/PAGE.md   # fill in expected output after an edit
```

Pass `-Dinchi=PATH` to `check-docs` to run the InChI blocks too. Changing a
command's output means changing the page in the same commit, which is the
point.
