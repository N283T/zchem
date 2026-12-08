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

