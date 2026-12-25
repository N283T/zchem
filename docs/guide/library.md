# Using zchem as a Zig library

zchem is distributed as a single Zig package with no external dependencies,
exporting one module, `zchem`. Because Zig compiles declarations lazily,
depending on the whole package only links the parts your program calls — a
small `wasm32-freestanding` tool that calls `parseSmiles` stays a few hundred
kilobytes.

## Adding zchem as a dependency

### From a release tag

Fetch a tagged release archive with `zig fetch`:

```bash
zig fetch --save=zchem https://github.com/N283T/zchem/archive/refs/tags/v0.3.0.tar.gz
```

Replace `v0.3.0` with the release tag you want. `zig fetch` downloads the
archive, verifies its contents, and writes a `.zchem` entry with its content
hash into `build.zig.zon`. You can also fetch a tag directly over Git:

```bash
zig fetch --save=zchem git+https://github.com/N283T/zchem.git#v0.3.0
```

### From a local checkout

Zig 0.17 rejects `.path` dependencies outside the project directory, so a
sibling checkout also goes through `zig fetch`:

```bash
zig fetch --save=zchem ../zchem
```

Re-run `zig fetch --save=zchem ../zchem` whenever the local checkout changes,
because the hash in `build.zig.zon` covers its contents.

### Wiring the module in `build.zig`

Hand `zchem.module("zchem")` to your executable, library, or test module:

<!-- zig: examples/dependency/build.zig#build -->
```zig
const zchem = b.dependency("zchem", .{ .target = target, .optimize = optimize });
const exe = b.addExecutable(.{
    .name = "guide-app",
    .root_module = b.createModule(.{
        .root_source_file = b.path("src/main.zig"),
        .target = target,
        .optimize = optimize,
        .imports = &.{.{ .name = "zchem", .module = zchem.module("zchem") }},
    }),
});
```

To enable `zchem.inchi` against an IUPAC InChI 1.07.x checkout, pass the
`inchi` option to `b.dependency("zchem", .{ .target = target, .optimize = optimize, .inchi = "/path/to/InChI" })`.
Without it, `zchem.inchi.available` is `false` and `zchem` needs no C library
or libc at all, including on `wasm32-freestanding`.

## Public API surface

`src/root.zig` defines the public surface of the `zchem` module.

### Top-level entry points

For common tasks, `zchem` re-exports core types and functions directly:

- **Core types**: `version`, `Mol`, `Atom`, `Bond`, `AtomIdx`, `BondIdx`,
  `StereoGroup`, `StereoGroupKind`, `Query`, `Diagnostic`, `SmilesDialect`
- **Reading and writing**: `parseSmiles`, `writeSmiles`, `writeSmilesWithOrder`,
  `parseMolfile`, `writeMolfile`, `parseSmarts`, `writeSmarts`, `molToSmarts`,
  `queryFromMol`, `buildMol`, `SdfReader`, `SdfWriter`, `SdfRecord`, `SdfField`
- **Substructure search**: `hasSubstructMatch`, `getSubstructMatch`,
  `getSubstructMatches`, `countSubstructMatches`, `MatchOptions`, `MatchList`
- **2D depiction**: `compute2DCoords`, `DepictOptions`, `DepictReport`

### Public modules

Everything else is organized into domain modules under `zchem.*`:

| Area | Modules |
|---|---|
| Core & perception | `element`, `mol`, `sanitize`, `rings`, `kekulize`, `aromaticity_models`, `graph`, `canon`, `stereo`, `atrop`, `hydrogens`, `builder`, `serialize`, `rdkit_props` |
| Formats & notations | `smiles_parser`, `cxsmiles`, `molfile`, `sdf`, `molfile_query`, `ccd`, `xyz`, `mol2`, `pdb`, `sequence`, `cdxml`, `mrv`, `mrv_reaction`, `json`, `selfies`, `deepsmiles`, `inchi` |
| Queries & reactions | `query`, `smarts`, `generic_groups`, `query_adjust`, `abbreviations`, `tautomer_query`, `substructure`, `mcs`, `rascal`, `rascal_cluster`, `fraggle`, `substruct_library`, `filter_catalog`, `reaction`, `reaction_io`, `reaction_mdl`, `reaction_utils`, `reaction_fingerprint`, `reaction_enumerate`, `reaction_template`, `reaction_retro`, `reaction_canon` |
| Descriptors & models | `descriptors`, `rdkit_descriptors`, `crippen`, `cip`, `topological`, `qed`, `gasteiger`, `surface`, `bcut`, `spacial_score`, `mordred`, `fingerprint`, `diversity`, `sascore`, `npscore`, `property_models`, `bottcher`, `rules`, `features`, `featmap`, `pharm3d`, `autocorr2d`, `sasa`, `dclv`, `kallisto`, `jazzy` |
| Standardization & scaffolds | `standardize`, `protonation`, `tautomer`, `scaffold`, `scaffold_network`, `scaffold_tree`, `ring_analysis`, `functional_groups`, `fragment`, `brics`, `brics_build`, `molzip`, `mol_enumerator`, `recap`, `stereoisomers`, `rgroup`, `rgroup_decomp`, `mmpa`, `mmp_index`, `frag_replace`, `resonance`, `molhash`, `reghash` |
| 2D, 3D & shape | `depict`, `depict_align`, `svg`, `forcefield`, `embed`, `alignment`, `descriptors3d`, `descriptors3d_vectors`, `determine_bonds`, `tfd`, `conformers`, `o3a`, `mol_transforms`, `usr`, `shape`, `gaussian_shape` |
| Datasets & indexing | `featurize`, `dataset_split`, `dataset`, `parallel`, `fpindex` |
| Mass spectrometry | `formula`, `isotope_pattern`, `adduct`, `formula_search` |

### `zchem.internal`

Implementation modules shared inside zchem (`valence`, `aromaticity`,
`cage_locks`, `coord_stereo`, `nontetrahedral`, `smiles_writer`,
`smarts_writer`, `small_eigen`, `xml`, `estate`, `fragments`,
`relevant_cycles`, `potential_stereo`, `legacy_cip`) live under
`zchem.internal`. They are excluded from the compatibility promise and may
change or move without deprecation.

## Library conventions

Every public library module follows these rules:

1. **Caller-owned allocation**: Every allocation uses the `std.mem.Allocator`
   passed by the caller; no library code uses global allocators
   (`page_allocator`, `c_allocator`). Returned slices and structs with
   `deinit()` are owned by the caller. Per-molecule work is arena-friendly:
   allocating into a resettable `ArenaAllocator` lets batch loops avoid
   per-molecule `deinit()` calls.
2. **No hidden I/O, printing, or threads**: Library modules never print to
   stdout/stderr, never open files on their own, and never spawn threads
   unless the caller explicitly passes `std.Io` (such as `parallel.Pool`,
   `fpindex.open`/`build`, or `substruct_library.Library.save`/`load`) or
   an `*std.Io.Reader`/`*std.Io.Writer` stream.
3. **Structured diagnostics**: Parsers (`parseSmiles`, `parseMolfile`,
   `parseSmarts`, `sanitize.sanitizeWith`, `featurize.Spec.parse`, ...)
   return typed error sets and accept an optional `*Diagnostic` pointer with
   byte offset, line number, atom index, and a human-readable message.
4. **Thread safety**: Compiled models (`crippen.Model`, `qed.Model`,
   `mordred.Calculator`, `rdkit_descriptors.Calculator`,
   `filter_catalog.Catalog`, `fingerprint.maccs.Generator`, ...) are
   immutable after `init` (their methods take `*const`) and may be shared
   freely across threads. A `Mol` is mutable (its ring cache is populated
   on first use) and belongs to one thread at a time.
5. **Determinism and freestanding targets**: Core algorithms avoid platform
   libm differences (3D embedding uses deterministic math and RNG so a given
   seed produces identical coordinates on every platform) and compile for
   `wasm32-freestanding` without libc.

### Examples

Manual sanitization after `.sanitize = false`:

<!-- zig: examples/zig/library_api.zig#sanitize -->
```zig
var raw = try zchem.parseSmiles(gpa, "c1ccccc1O", .{ .sanitize = false });
defer raw.deinit();

var sdiag: zchem.sanitize.Diagnostic = .{};
try zchem.sanitize.sanitizeWith(gpa, &raw, .{}, &sdiag);
try std.testing.expect(raw.atoms.items[0].is_aromatic);
```

Reusing a compiled model across a batch with a resettable arena:

<!-- zig: examples/zig/library_api.zig#model_reuse -->
```zig
var crippen = try zchem.crippen.Model.init(gpa);
defer crippen.deinit();

var arena_state = std.heap.ArenaAllocator.init(gpa);
defer arena_state.deinit();
const batch = [_][]const u8{ "CCO", "c1ccccc1O", "CC(=O)O" };
var logp_sum: f64 = 0;
for (batch) |smi| {
    _ = arena_state.reset(.retain_capacity);
    const arena = arena_state.allocator();
    var diag: zchem.Diagnostic = .{};
    var mol = try zchem.parseSmiles(arena, smi, .{ .diagnostic = &diag });
    logp_sum += (try crippen.calc(arena, &mol)).logp;
}
try std.testing.expect(std.math.isFinite(logp_sum));
```

Parsing ISO dates for time-based dataset splits directly from the library:

<!-- zig: examples/zig/library_api.zig#time_split -->
```zig
var dates: [3]f64 = undefined;
const bad = zchem.dataset_split.parseDates(&.{ "2023-01-10", "2024-06-01", "2025-02-15" }, &dates);
try std.testing.expectEqual(@as(?usize, null), bad);
const sets = try zchem.dataset_split.assign(
    gpa,
    .{ .keys = &.{ "CCO", "CCC", "CCCC" }, .values = &dates },
    .{ .method = .time, .fractions = &.{ 0.67, 0.33 } },
);
defer gpa.free(sets);
try std.testing.expectEqualSlices(u8, &.{ 0, 0, 2 }, sets);
```

## WebAssembly footprint

CI builds three minimal `wasm32-freestanding` programs (`scripts/check_wasm_dep.py`)
as an external dependency with `.strip = true` and enforces size budgets so
that adding new modules does not silently bloat small callers. Reference
stripped sizes:

| Program | `-Doptimize=ReleaseFast` | `-Doptimize=ReleaseSmall` |
|---|---|---|
| `parseSmiles` | ~480 KB | ~290 KB |
| `parseSmiles` + `compute2DCoords` | ~760 KB | ~415 KB |
| `parseSmiles` + `embed.embed` | ~915 KB | ~620 KB |

## Versioning and compatibility promise

zchem follows semantic versioning (`MAJOR.MINOR.PATCH`), matching the
version in `build.zig.zon` and `zchem.version`.

- **Pre-1.0 (`0.y.z`)**:
  - Patch releases (`0.y.z+1`) fix bugs and preserve source compatibility
    for the public API.
  - Minor releases (`0.y+1.0`) may add modules, functions, and defaulted
    options fields, and may make breaking API adjustments while settling
    the 1.0 surface; any breaking change is documented in the release notes.
- **1.0 and later (`X.Y.Z`)**:
  - Patch releases (`X.Y.Z+1`) contain only bug fixes and performance
    improvements; public signatures and module paths do not break.
  - Minor releases (`X.Y+1.0`) are backwards-compatible: new modules,
    functions, enum variants where appropriate, and new fields with default
    values on options structs may be added.
  - **Renames and deprecations**: Public symbols are never renamed or
    removed without notice. A rename is announced in the release notes, a
    deprecated alias is kept for at least one minor release, and removal
    happens only in the next major release (`X+1.0.0`).
  - **Exclusions**: `zchem.internal` is exempt from compatibility promises.
    Chemistry bug fixes (for example canonical SMILES, aromaticity, or
    descriptor parity fixes against RDKit) may change computed outputs in a
    minor release and are called out in the release notes.
  - **Minimum Zig version**: Recorded in `build.zig.zon`
    (`minimum_zig_version`); raising it requires at least a minor release
    (or a new `0.y.0` pre-1.0).
