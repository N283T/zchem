-- Validation and timing on a whole corpus (not part of the regular tests):
--
--   pg/test/run.sh --keep psql -X -v file=$PWD/work/ccd_openeye.smi -f pg/test/ccd_check.sql
--
-- `file` holds SMILES and identifier, tab-separated. The rows named
-- "mismatch" must show 0: index scans return what sequential scans return.
\timing on
\set ON_ERROR_STOP on
CREATE TABLE raw (smiles text, id text);
COPY raw FROM :'file' WITH (FORMAT csv, DELIMITER E'\t', QUOTE E'\b');
\echo -- parse
CREATE TABLE mols AS SELECT id, try_mol_from_smiles(smiles) AS m FROM raw;
SELECT count(*) AS rows, count(m) AS molecules, pg_size_pretty(pg_total_relation_size('mols')) AS size FROM mols;
DELETE FROM mols WHERE m IS NULL;
\echo -- substructure index
CREATE INDEX mols_m ON mols USING gist (m);
SELECT pg_size_pretty(pg_relation_size('mols_m')) AS index_size;
\echo -- unique index
CREATE INDEX mols_m_btree ON mols (m);
\echo -- fingerprints
CREATE TABLE fps AS SELECT id, morganbv_fp(m) AS fp FROM mols;
\echo -- similarity index
CREATE INDEX fps_fp ON fps USING gist (fp);
ANALYZE mols, fps;

CREATE TABLE patterns AS
    SELECT id AS pid, m AS q FROM mols WHERE mol_numheavyatoms(m) BETWEEN 4 AND 20 ORDER BY md5(id) LIMIT 300;
CREATE TABLE smarts (s) AS VALUES
    ('c[OX2H]'::qmol), ('[NX3;H2,H1;!$(NC=O)]'), ('C(=O)[OH]'), ('[#6]1~[#6]~[#6]~[#6]~[#6]~1'),
    ('[F,Cl,Br,I]'), ('[R2]'), ('[$(C=O)]N'), ('[Fe,Cu,Zn]'), ('c1ccc2ccccc2c1'), ('[CX4][Si]');
-- More patterns: -v smarts_file=FILE with one SMARTS per line (the first
-- column of a tab-separated file); lines zchem does not read are skipped.
\if :{?smarts_file}
CREATE TABLE smarts_raw (s text);
COPY smarts_raw FROM :'smarts_file' WITH (FORMAT csv, DELIMITER E'\t', QUOTE E'\b');
INSERT INTO smarts SELECT s::qmol FROM (SELECT DISTINCT s FROM smarts_raw WHERE is_valid_smarts(s)) valid;
\endif
SELECT count(*) AS smarts_patterns FROM smarts;

SET max_parallel_workers_per_gather = 0;
SET enable_indexscan = off;
SET enable_bitmapscan = off;
\echo -- sequential: 300 molecule patterns, contains
CREATE TABLE contains_seq AS SELECT pid, id FROM patterns, mols WHERE m @> q;
\echo -- sequential: 300 molecule patterns, contained
CREATE TABLE contained_seq AS SELECT pid, id FROM patterns, mols WHERE m <@ q;
\echo -- sequential: SMARTS
CREATE TABLE smarts_seq AS SELECT s::text AS s, id FROM smarts, mols WHERE m @> s;
RESET enable_indexscan;
RESET enable_bitmapscan;
SET enable_seqscan = off;
\echo -- index: contains
CREATE TABLE contains_idx AS SELECT pid, id FROM patterns, mols WHERE m @> q;
\echo -- index: contained
CREATE TABLE contained_idx AS SELECT pid, id FROM patterns, mols WHERE m <@ q;
\echo -- index: SMARTS
CREATE TABLE smarts_idx AS SELECT s::text AS s, id FROM smarts, mols WHERE m @> s;
\echo -- equality through the btree
SELECT count(*) AS equal_pairs FROM patterns, mols WHERE m = q;
RESET enable_seqscan;

SELECT (SELECT count(*) FROM contains_seq) AS contains, (SELECT count(*) FROM contained_seq) AS contained,
       (SELECT count(*) FROM smarts_seq) AS smarts;
SELECT 'mismatch' AS check,
       (SELECT count(*) FROM ((TABLE contains_seq EXCEPT TABLE contains_idx) UNION ALL
                              (TABLE contains_idx EXCEPT TABLE contains_seq)) d) AS contains,
       (SELECT count(*) FROM ((TABLE contained_seq EXCEPT TABLE contained_idx) UNION ALL
                              (TABLE contained_idx EXCEPT TABLE contained_seq)) d) AS contained,
       (SELECT count(*) FROM ((TABLE smarts_seq EXCEPT TABLE smarts_idx) UNION ALL
                              (TABLE smarts_idx EXCEPT TABLE smarts_seq)) d) AS smarts;

CREATE TABLE probes AS SELECT id AS pid, fp AS probe FROM fps ORDER BY md5(id) LIMIT 200;
SET enable_indexscan = off;
SET enable_bitmapscan = off;
\echo -- sequential: 200 similarity searches (Tanimoto >= 0.5)
CREATE TABLE similar_seq AS SELECT pid, id FROM probes, fps WHERE fp % probe;
\echo -- sequential: 200 times the 10 nearest
CREATE TABLE nearest_seq AS
    SELECT pid, d FROM probes, LATERAL (SELECT fp <%> probe AS d FROM fps ORDER BY d LIMIT 10) n;
RESET enable_indexscan;
RESET enable_bitmapscan;
SET enable_seqscan = off;
\echo -- index: similarity
CREATE TABLE similar_idx AS SELECT pid, id FROM probes, fps WHERE fp % probe;
\echo -- index: nearest
CREATE TABLE nearest_idx AS
    SELECT pid, d FROM probes, LATERAL (SELECT fp <%> probe AS d FROM fps ORDER BY fp <%> probe LIMIT 10) n;
RESET enable_seqscan;
SELECT (SELECT count(*) FROM similar_seq) AS similar;
SELECT 'mismatch' AS check,
       (SELECT count(*) FROM ((TABLE similar_seq EXCEPT TABLE similar_idx) UNION ALL
                              (TABLE similar_idx EXCEPT TABLE similar_seq)) d) AS similar,
       (SELECT count(*) FROM ((TABLE nearest_seq EXCEPT ALL TABLE nearest_idx) UNION ALL
                              (TABLE nearest_idx EXCEPT ALL TABLE nearest_seq)) d) AS nearest;
\echo -- typed fingerprints: the same searches through a tfp index
CREATE TABLE tfps AS SELECT id, tfp_from_bfp(fp, 'morgan', 2) AS fp FROM fps;
CREATE TABLE tprobes AS SELECT pid, tfp_from_bfp(probe, 'morgan', 2) AS probe FROM probes;
CREATE INDEX tfps_fp ON tfps USING gist (fp);
ANALYZE tfps;
SET enable_seqscan = off;
CREATE TABLE similar_tfp AS SELECT pid, id FROM tprobes, tfps WHERE fp % probe;
CREATE TABLE nearest_tfp AS
    SELECT pid, d FROM tprobes, LATERAL (SELECT fp <%> probe AS d FROM tfps ORDER BY fp <%> probe LIMIT 10) n;
RESET enable_seqscan;
SELECT 'mismatch' AS check,
       (SELECT count(*) FROM ((TABLE similar_seq EXCEPT TABLE similar_tfp) UNION ALL
                              (TABLE similar_tfp EXCEPT TABLE similar_seq)) d) AS typed_similar,
       (SELECT count(*) FROM ((TABLE nearest_seq EXCEPT ALL TABLE nearest_tfp) UNION ALL
                              (TABLE nearest_tfp EXCEPT ALL TABLE nearest_seq)) d) AS typed_nearest,
       (SELECT count(*) FROM mols JOIN tfps USING (id) WHERE morgan_tfp(m) <> fp) AS typed_bits;
-- An index of one page keeps to its kind as a large one does.
CREATE TABLE tfew (fp tfp);
CREATE INDEX tfew_fp ON tfew USING gist (fp);
\set ON_ERROR_STOP off
INSERT INTO tfew VALUES (pattern_tfp('CCO'::mol));
\set ON_ERROR_STOP on
SELECT 'mismatch' AS check, count(*) AS typed_other_kind FROM tfew;
\echo -- descriptors over the table
SELECT round(avg(mol_amw(m))::numeric, 2) AS amw, round(avg(mol_logp(m))::numeric, 3) AS logp,
       round(avg(mol_tpsa(m))::numeric, 2) AS tpsa, sum(mol_numrings(m)) AS rings FROM mols;
