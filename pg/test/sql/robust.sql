-- Cases an audit of the extension found: interrupts, memory, sizes and
-- schemas. The extension lives in a schema of its own here.
CREATE SCHEMA chem;
CREATE EXTENSION zchem SCHEMA chem;
SET search_path = chem, public;

-- An interrupt while mol_filter_matches runs. The function gives up between
-- two catalogs when one is pending; what it then reported was the message
-- of whatever had failed last in the session, or none. A request to log the
-- memory contexts is an interrupt the call survives; a cancel is a cancel.
CREATE TABLE one AS SELECT 'O=C1C(=Cc2ccccc2)SC(=S)N1'::mol AS m;
SELECT 'not SMILES'::mol;
SELECT pg_log_backend_memory_contexts(pg_backend_pid()) AS asked, mol_filter_matches(m, 'PAINS') FROM one;
SELECT pg_cancel_backend(pg_backend_pid()) AS asked, mol_filter_matches(m, 'ALL') FROM one;
SELECT mol_filter_matches(m, 'PAINS') FROM one;

-- Sorting molecules that are stored compressed: every comparison left its
-- copies of the two values behind, 630 MB for these 6000 rows of 2 kB.
CREATE TABLE large AS SELECT i, (repeat('C', 300 + i % 97) || 'O')::mol AS m FROM generate_series(1, 6000) i;
SELECT min(pg_column_size(m)) > 2000 AS compressed FROM large;
SET max_parallel_workers_per_gather = 0;
WITH sorted AS MATERIALIZED (SELECT m FROM large ORDER BY m)
SELECT (SELECT sum(total_bytes) FROM pg_backend_memory_contexts) < 100 * 1024 * 1024 AS sort_memory_bounded
FROM sorted LIMIT 1;
WITH hashed AS MATERIALIZED (SELECT m, count(*) FROM large GROUP BY m)
SELECT (SELECT sum(total_bytes) FROM pg_backend_memory_contexts) < 100 * 1024 * 1024 AS hash_memory_bounded,
       (SELECT count(*) FROM hashed) AS molecules
FROM hashed LIMIT 1;
RESET max_parallel_workers_per_gather;

-- `column <@ molecule` uses each row as the pattern. A row too large to be
-- one (more than 4096 atoms) cannot be part of a smaller molecule, which is
-- an answer and not an error: one such row made every sequential scan
-- fail, while the index, which rules it out by its signature, answered.
CREATE TABLE sizes AS SELECT n, repeat('C', n)::mol AS m FROM (VALUES (2), (3), (5), (5000)) v(n);
SELECT n FROM sizes WHERE m <@ 'CCCO'::mol ORDER BY n;
SELECT n FROM sizes WHERE 'CCCO'::mol @> m ORDER BY n;
SELECT substruct('CCO'::mol, repeat('C', 5000)::mol) AS found, substruct_count('CCO'::mol, repeat('C', 5000)::mol) AS count;
-- Where it could match, the limit still holds.
SELECT substruct(repeat('C', 6000)::mol, repeat('C', 5000)::mol);
CREATE INDEX sizes_m ON sizes USING gist (m);
SET enable_seqscan = off;
SELECT n FROM sizes WHERE m <@ 'CCCO'::mol ORDER BY n;
RESET enable_seqscan;

-- mol_mordred(mol, name) was an SQL function that looked up
-- mol_mordred(mol) and mordred_names() on the search path of whoever ran
-- it: not the caller's when an index or a materialized view is built
-- (PostgreSQL 17 and later restrict the path there), nor with the
-- extension's schema off the path.
CREATE TABLE named AS SELECT s::mol AS m FROM (VALUES ('CCO'), ('c1ccccc1'), ('[Na+]')) v(s);
CREATE INDEX named_atoms ON named ((mol_mordred(m, 'nAtom')));
CREATE MATERIALIZED VIEW named_values AS
    SELECT m, mol_mordred(m, 'nAtom') AS atoms, mol_mordred(m, 'no such') AS unknown,
           mol_mordred(m, 'nAtom') = (mol_mordred(m))[array_position(mordred_names(), 'nAtom')] AS same,
           count(v) AS present
    FROM named, unnest(mol_mordred(m)) v GROUP BY m;
REFRESH MATERIALIZED VIEW named_values;
SELECT * FROM named_values ORDER BY atoms;
-- Every descriptor by name is the entry of the array, missing ones included.
SELECT count(*) AS names, count(*) FILTER (WHERE mol_mordred(m, name) IS DISTINCT FROM (mol_mordred(m))[i]) AS differ
FROM named, unnest(mordred_names()) WITH ORDINALITY n(name, i);
SELECT mol_mordred(NULL::mol, 'nAtom') IS NULL AS no_molecule, mol_mordred('CCO'::mol, NULL) IS NULL AS no_name;
SET search_path = public;
SELECT chem.mol_mordred(chem.mol_from_smiles('CCO'), 'nAtom');
SELECT lanname FROM pg_proc p JOIN pg_language l ON l.oid = p.prolang
WHERE p.oid = 'chem.mol_mordred(chem.mol, text)'::regprocedure;

-- Work that is not a search has no place where it looks for an interrupt,
-- and some of it has no bound: the subgraphs mordred's Chi descriptors
-- count on an atom with 126 neighbours (a SMILES of 380 characters) are
-- more than a backend lives to see, and neither a cancel nor a termination
-- reached it. Every call now ends at an interrupt; one that is neither is
-- served and the call made again.
SET search_path = chem, public;
CREATE TABLE star AS SELECT ('C' || repeat('(C)', 126))::mol AS m;
SET statement_timeout = '500ms';
SELECT mol_mordred(m, 'Xc-5d') FROM star;
SELECT array_length(mol_mordred(m), 1) FROM star;
-- Giving up is the path a call takes when memory runs out, and on that
-- path the scaffold tree freed its first scaffold twice: a crash of the
-- server, not an error.
SELECT count(*) FROM mol_scaffold_tree(repeat('C1CC1C2CC2', 300)::mol);
RESET statement_timeout;
SELECT pg_cancel_backend(pg_backend_pid()) AS asked, mol_amw(m) FROM one;
SELECT pg_cancel_backend(pg_backend_pid()) AS asked, mol_canonical_tautomer(m) FROM one;
-- The Morgan fingerprints take their memory from elsewhere (under a cap of
-- their own) and went on to the end: seconds and a gigabyte later, this
-- one said that it needs more than the cap.
CREATE TABLE chain AS SELECT repeat('C', 1000000)::mol AS m;
SET statement_timeout = '200ms';
SELECT bfp_popcount(morganbv_fp(m, 32, 2048)) FROM chain;
SELECT tfp_popcount(featmorgan_tfp(m, 32, 2048)) FROM chain;
RESET statement_timeout;
DROP TABLE chain;
SELECT pg_log_backend_memory_contexts(pg_backend_pid()) AS asked, mol_amw(m), mol_to_smiles(m),
       mol_mordred(m, 'nAtom'), mol_canonical_tautomer(m) FROM one;

-- Over-limit pattern on the right of `@>`: sequential scan and GiST index
-- scan must agree both when no row is large enough to match (0 rows) and
-- when a row could match (error).
CREATE TABLE small_sizes AS SELECT n, repeat('C', n)::mol AS m FROM (VALUES (2), (3), (5)) v(n);
CREATE INDEX small_sizes_m ON small_sizes USING gist (m);
SELECT n FROM small_sizes WHERE m @> repeat('C', 5000)::mol ORDER BY n;
SET enable_seqscan = off;
SELECT n FROM small_sizes WHERE m @> repeat('C', 5000)::mol ORDER BY n;
RESET enable_seqscan;
SET enable_indexscan = off;
SET enable_bitmapscan = off;
SELECT n FROM sizes WHERE m @> repeat('C', 5000)::mol ORDER BY n;
RESET enable_indexscan;
RESET enable_bitmapscan;
SET enable_seqscan = off;
SELECT n FROM sizes WHERE m @> repeat('C', 5000)::mol ORDER BY n;
RESET enable_seqscan;

-- zchem_version() changes on upgrade and is STABLE, not IMMUTABLE.
SELECT provolatile FROM pg_proc WHERE oid = 'chem.zchem_version()'::regprocedure;

-- Extended 64-bit hashing enables hash partitioning on mol columns, and
-- empty molecules stay consistent through canonical SMILES caching.
SELECT mol_hash_extended('CCO'::mol, 42) = mol_hash_extended('OCC'::mol, 42) AS same_hash,
       mol_hash_extended('CCO'::mol, 42) <> mol_hash_extended('CCO'::mol, 43) AS seed_changes;
CREATE TABLE part_mol (m mol) PARTITION BY HASH (m);
CREATE TABLE part_mol_0 PARTITION OF part_mol FOR VALUES WITH (MODULUS 4, REMAINDER 0);
CREATE TABLE part_mol_1 PARTITION OF part_mol FOR VALUES WITH (MODULUS 4, REMAINDER 1);
CREATE TABLE part_mol_2 PARTITION OF part_mol FOR VALUES WITH (MODULUS 4, REMAINDER 2);
CREATE TABLE part_mol_3 PARTITION OF part_mol FOR VALUES WITH (MODULUS 4, REMAINDER 3);
INSERT INTO part_mol VALUES ('CCO'), ('c1ccccc1'), ('CC(=O)O'), ('CCN'), ('');
SELECT (SELECT tableoid::regclass FROM part_mol WHERE m = 'CCO'::mol) =
       (SELECT tableoid::regclass FROM part_mol WHERE m = 'OCC'::mol) AS routed_same,
       (SELECT count(*) FROM part_mol WHERE m = ''::mol) AS empty_found;
SELECT ''::mol = ''::mol AS eq, ''::mol < 'C'::mol AS lt, ''::mol = 'C'::mol AS neq;

-- Multi-pattern OR query exercises the multi-entry pattern cache.
SELECT count(*) FROM named WHERE m @> 'CO'::mol OR m @> 'c1ccccc1'::mol;

-- bfp_size refuses values whose bit count overflows int32 (> 256 MB).
SELECT bfp_size(repeat('a', 268435456)::bytea::bfp);

-- Input functions run under the interrupt watch too.
SELECT pg_log_backend_memory_contexts(pg_backend_pid()) AS asked,
       mol_from_smiles('CCO'), qmol_from_smarts('c1ccccc1'), is_valid_smiles('CCO');
SELECT pg_cancel_backend(pg_backend_pid()) AS asked, mol_from_smiles('CCO');
SELECT pg_cancel_backend(pg_backend_pid()) AS asked, qmol_from_smarts('c1ccccc1');
SELECT pg_cancel_backend(pg_backend_pid()) AS asked, is_valid_smiles('CCO');

-- Long RDKit fingerprint enumeration checks in with the backing allocator.
SET statement_timeout = '200ms';
SELECT bfp_popcount(rdkit_fp(m, 7, 2048)) FROM star;
RESET statement_timeout;
