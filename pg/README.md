# zchem for PostgreSQL

A PostgreSQL extension that puts zchem into the database: a molecule type,
substructure and similarity search with index support, descriptors and
fingerprints. Function and operator names follow the RDKit cartridge where
the two do the same thing.

```sql
CREATE EXTENSION zchem;

CREATE TABLE compounds (id text PRIMARY KEY, m mol);
INSERT INTO compounds VALUES ('aspirin', 'CC(=O)Oc1ccccc1C(=O)O');
CREATE INDEX ON compounds USING gist (m);

SELECT id FROM compounds WHERE m @> 'c1ccccc1C(=O)O';         -- substructure
SELECT id FROM compounds WHERE m @> 'c[OX2H]'::qmol;           -- SMARTS
SELECT id, mol_amw(m), mol_logp(m), mol_tpsa(m) FROM compounds;

CREATE TABLE fps AS SELECT id, morganbv_fp(m) AS fp FROM compounds;
CREATE INDEX ON fps USING gist (fp);
SELECT id FROM fps WHERE fp % morganbv_fp('OC(=O)c1ccccc1O');  -- Tanimoto >= 0.5
SELECT id FROM fps ORDER BY fp <%> morganbv_fp('OC(=O)c1ccccc1O') LIMIT 10;
```

## Build and install

PostgreSQL 17 or later with its server headers, and Zig 0.17. Only
PostgreSQL 18 is tested.

```bash
zig build pg -Doptimize=ReleaseSafe -Dpg-config=$(which pg_config)
cp zig-out/pg/lib/zchem.* "$(pg_config --pkglibdir)/"
cp zig-out/pg/share/extension/zchem* "$(pg_config --sharedir)/extension/"
```

Instead of copying, PostgreSQL 18 can be pointed at the build directory:
`extension_control_path = '<repo>/zig-out/pg/share:$system'` and
`dynamic_library_path = '<repo>/zig-out/pg/lib:$libdir'`.

Keep `ReleaseSafe`: a failed safety check then ends the one session with a
`FATAL` error instead of corrupting memory.

## Types

| Type | Text form | Stored as |
| --- | --- | --- |
| `mol` | SMILES or CXSMILES in, canonical SMILES out (with the enhanced stereo groups, if any) | zchem's binary form after perception (`src/serialize.zig`) |
| `qmol` | SMARTS | the SMARTS text |
| `bfp` | hexadecimal, FPS byte order | the bytes; casts to and from `bytea` |

A `mol` is parsed and sanitized once, when it is stored. The cast from text
and `mol_from_smiles` raise an error on invalid input, `try_mol_from_smiles`
returns NULL, and `pg_input_is_valid(text, 'mol')` works as for built-in
types. The same goes for Molfiles (`mol_from_ctab`, `try_mol_from_ctab`,
`mol_to_ctab`).

## Operators

| Operator | Meaning |
| --- | --- |
| `mol @> mol`, `mol <@ mol` | left contains right, left is contained in right |
| `mol @> qmol`, `qmol <@ mol` | the molecule matches the SMARTS |
| `mol = mol`, `<`, `>` ... | same canonical SMILES; an order for sorting, `GROUP BY`, unique indexes |
| `bfp % bfp` | Tanimoto similarity at least `zchem.tanimoto_threshold` (0.5) |
| `bfp # bfp` | Dice similarity at least `zchem.dice_threshold` (0.5) |
| `bfp <%> bfp`, `bfp <#> bfp` | Tanimoto and Dice distance, for `ORDER BY ... LIMIT` |

A molecule on the right of `@>` is matched the way RDKit matches a molecule
used as a pattern. Stereochemistry of the pattern counts only with
`SET zchem.do_chiral_sss = on`.

## Functions

- Conversion: `mol_from_smiles`, `try_mol_from_smiles`,
  `mol_from_rdkit_smiles` (SMILES written by RDKit), `mol_to_smiles(mol,
  canonical, isomeric)`, `mol_from_ctab`, `try_mol_from_ctab`,
  `mol_to_ctab(mol, v3000)`, `mol_embed(mol, seed)` (a 3D conformer with
  explicit hydrogens as a Mol block), `mol_to_svg(mol [, qmol | mol])` (a drawing,
  with the atoms a pattern matches marked), `qmol_from_smarts`, `is_valid_smiles`,
  `is_valid_ctab`, `is_valid_smarts`
- Standardization: `mol_fragments(mol)` (one row per connected component),
  `mol_largest_fragment(mol, prefer_organic, heavy_atoms_only)`, `mol_uncharge(mol, force)`, `mol_normalize(mol)`, `mol_charge_parent(mol)`,
  `mol_remove_stereo`, `mol_remove_isotopes`; RDKit's clean-up and its steps
  (`mol_cleanup`, `mol_disconnect_metals`, `mol_reionize`, `mol_remove_fragments`),
  its parents (`mol_parent(mol, kind, skip_standardize)` with kind `fragment`,
  `charge`, `isotope`, `stereo`, `tautomer` or `super`) and tautomers
  (`mol_canonical_tautomer(mol)`, `mol_tautomers(mol)` with one row each). A unique index on
  `mol_charge_parent(m)` treats salt forms and charge states of one compound
  as the same entry
- Maximum common substructure: `mol_mcs(mol, mol, ...)` returns it as SMARTS
  (cast to `qmol` to search with it), with RDKit's `FindMCS` options as
  named arguments
- Reactions: `mol_react(mol, reaction)` and `mol_react(mol, mol, reaction)`
  return one row per product for a reaction SMARTS; `is_valid_reaction`
- Search: `substruct(mol, mol | qmol)`, `substruct_count(mol, mol | qmol)`
- Stereo: `mol_cip(mol)`, CIP descriptors as text (`2:S 4-5:E`)
- Descriptors: `mol_amw`, `mol_exactmw`, `mol_formula`, `mol_logp`, `mol_mr`
  (Crippen), `mol_tpsa`, `mol_hba`, `mol_hbd`, `mol_numatoms`,
  `mol_numheavyatoms`, `mol_numheteroatoms`, `mol_numrotatablebonds`,
  `mol_numrings`, `mol_numaromaticrings`, `mol_fractioncsp3`,
  `mol_formal_charge`, `mol_numstereocenters`,
  `mol_numunspecifiedstereocenters`
- mordred: `mol_mordred(mol)` returns the 1,613 2D descriptors of mordred as
  an array parallel to `mordred_names()`; `mol_mordred(mol, name)` one of them
- Scaffolds: `mol_murckoscaffold(mol, generic)`
- More descriptors: `mol_qed`, `mol_labuteasa`, `mol_balabanj`, `mol_bertzct`,
  `mol_hallkieralpha`, `mol_kappa1` to `mol_kappa3`, `mol_numspiroatoms`,
  `mol_numbridgeheadatoms`, `mol_numamidebonds`
- Fingerprints: `featmorganbv_fp(mol, radius, nbits)`, `atompairbv_fp(mol,
  nbits)`, `torsionbv_fp(mol, nbits)`, `morganbv_fp(mol, radius, nbits)`, `rdkit_fp(mol, max_path,
  nbits)`, `pattern_fp(mol, nbits)`, `maccs_fp(mol)`, `bfp_size`,
  `bfp_popcount`, `tanimoto_sml`, `dice_sml`, `tanimoto_dist`, `dice_dist`
- `zchem_version()`

## Indexes

- `USING gist (mol_column)` serves `@>`, `<@` and `=` between molecules.
  Each row is indexed by a 2048-bit signature (RDKit's pattern fingerprint)
  and every candidate is checked again, so the index never changes an
  answer. A `qmol` is screened by what the SMARTS fixes: its graph, and the
  elements and bond orders written as such. `c1ccccc1C(=O)[OH]` narrows the
  scan almost like the molecule would; `[!#6]~*` narrows nothing and is
  checked against every row.
- `USING gist (bfp_column)` serves `%`, `#` and nearest-neighbour ordering
  by `<%>` and `<#>`. All fingerprints in one index must have the same size.
- `mol` also has btree and hash operator classes (primary keys, unique
  indexes, `DISTINCT`, hash joins).

## Tests

```bash
cd pg
pixi run test                 # PostgreSQL 18 from conda-forge, throw-away cluster in work/pgtest
./test/run.sh --accept        # after a deliberate change: rewrite test/expected, then review the diff
```

`test/sql/index.sql` checks on the CCD sample of the library's golden test
that index scans return exactly what sequential scans return.
`test/ccd_check.sql` does the same on a whole corpus and prints timings:

```bash
pixi run -- ./test/run.sh --keep psql -X -v file=$PWD/../work/ccd_openeye.smi -f test/ccd_check.sql
```

On the 49,318 CCD molecules zchem accepts (Apple M-series, one core): parse
and store 0.9 s, substructure index 3.4 s (31 MB), 300 molecule patterns
against all rows 100 s sequentially and 2.3 s through the index, 200
similarity searches 1.0 s sequentially and 0.5 s through the index; all
`mismatch` counts 0. With `-v smarts_file=FILE` the SMARTS of that file are
run as well: the 1,037 patterns zchem reads from RDKit's PAINS, fragment
and functional-group collections take 395 s sequentially and 79 s through
the index, with the same 1,093,224 hits.

## Design

`src/zchem_pg.c` is everything that touches the server: argument handling,
error reports, settings, the GiST support functions. `src/glue.zig` is the
chemistry, behind functions that take bytes and return a status. The split
is deliberate: PostgreSQL raises errors with `longjmp`, which must not
unwind through Zig code, so the Zig side never calls the server and the C
side raises every error.

Per-backend caches in `glue.zig` keep the compiled pattern of the running
scan, the last canonical SMILES used for comparisons, and the compiled
fingerprint and Crippen tables.

## Limits

- A `mol` is dumped as SMILES with its enhanced stereo groups. Coordinates
  are kept in the stored value (`mol_to_ctab`, `mol_to_cxsmiles`) and by the
  binary protocol (`COPY ... WITH (FORMAT binary)`), but not by a plain-text
  `pg_dump`; keep `mol_to_cxsmiles(m)` in a text column if they matter.
- Long searches poll the server's interrupt flag, so `statement_timeout`
  and query cancel work inside a substructure match and a signature
  computation. Other functions (the RDKit fingerprint, Crippen) only end
  between rows. zchem's own limits on large input apply (see
  `docs/rdkit-differences.md`).
- Sizes are bounded so that recursion cannot exhaust the stack: a pattern
  has at most 4,096 atoms, a SMARTS 32,768 characters, 32 levels of `$(`
  and 1,024 terms per bracket. `substruct_count` counts up to 1,000. A
  Morgan fingerprint may use 1 GB of working memory, which only a lattice
  or cage of tens of thousands of atoms at a large radius reaches (a chain
  of 100,000 atoms at radius 32 takes 150 MB).
- btree entries are limited to about 2.7 kB by PostgreSQL, so a primary key
  or unique index on a `mol` column fails for molecules beyond roughly 350
  heavy atoms. Use `CREATE UNIQUE INDEX ON t (md5(m::text))` there.
- Equality, ordering and hashing of `mol` go through the canonical SMILES.
  After an upgrade of the extension that changes canonical SMILES, btree
  and hash indexes on `mol` columns must be rebuilt (`REINDEX`), as after a
  collation change.
- Working memory of the chemistry code comes from `malloc`, outside
  PostgreSQL's memory accounting.
- The stored form carries a version number; a later version of the
  extension that changes it will need the values rewritten
  (`UPDATE t SET m = m::text::mol`).
- Not there yet: tautomer and reaction support,
  count fingerprints (`sfp`), molecule aggregates such as an MCS.
