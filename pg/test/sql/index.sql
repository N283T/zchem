CREATE EXTENSION zchem;

-- The CCD sample of the library's golden test: identifier, SMILES as
-- written by OpenEye, zchem's canonical SMILES.
\set file :data '/ccd_sample.tsv'
CREATE TABLE raw (id text PRIMARY KEY, smiles text, canonical text);
-- CSV with a quote character no SMILES has: text format would eat the backslashes.
COPY raw FROM :'file' WITH (FORMAT csv, DELIMITER E'\t', QUOTE E'\b');
CREATE TABLE mols AS SELECT id, smiles::mol AS m FROM raw;
SELECT count(*) AS molecules, count(*) FILTER (WHERE m::text <> canonical) AS not_canonical
FROM mols JOIN raw USING (id);
-- Reading the stored form back through text gives the same molecule.
SELECT count(*) AS changed FROM mols WHERE m::text::mol <> m;

-- Patterns: the small molecules of the sample, and some SMARTS.
CREATE TABLE patterns AS SELECT id AS pid, m AS q FROM mols WHERE mol_numheavyatoms(m) BETWEEN 3 AND 12;
CREATE TABLE smarts (s) AS VALUES
    ('c[OX2H]'::qmol), ('[NX3;H2,H1;!$(NC=O)]'), ('C(=O)[OH]'), ('[#6]1~[#6]~[#6]~[#6]~[#6]~1'),
    ('[F,Cl,Br,I]'), ('[R2]'), ('[$(C=O)]N'), ('[Fe,Cu,Zn]');
SELECT count(*) AS patterns FROM patterns;

-- Answers without an index.
CREATE TABLE contains_seq AS SELECT pid, id FROM patterns, mols WHERE m @> q;
CREATE TABLE contained_seq AS SELECT pid, id FROM patterns, mols WHERE m <@ q;
CREATE TABLE equal_seq AS SELECT pid, id FROM patterns, mols WHERE m = q;
CREATE TABLE smarts_seq AS SELECT s::text, id FROM smarts, mols WHERE m @> s;
SELECT (SELECT count(*) FROM contains_seq) AS contains, (SELECT count(*) FROM contained_seq) AS contained,
       (SELECT count(*) FROM equal_seq) AS equal, (SELECT count(*) FROM smarts_seq) AS smarts;

CREATE INDEX mols_m ON mols USING gist (m);
SET enable_seqscan = off;
SET enable_bitmapscan = off;
EXPLAIN (COSTS OFF) SELECT id FROM mols WHERE m @> 'c1ccccc1'::mol;
EXPLAIN (COSTS OFF) SELECT id FROM mols WHERE m <@ 'c1ccccc1O'::mol;
EXPLAIN (COSTS OFF) SELECT id FROM mols WHERE m @> 'c[OX2H]'::qmol;
EXPLAIN (COSTS OFF) SELECT pid, id FROM patterns, mols WHERE m @> q;

-- The same answers through the index: every count must be 0.
CREATE TABLE contains_idx AS SELECT pid, id FROM patterns, mols WHERE m @> q;
CREATE TABLE contained_idx AS SELECT pid, id FROM patterns, mols WHERE m <@ q;
CREATE TABLE equal_idx AS SELECT pid, id FROM patterns, mols WHERE m = q;
CREATE TABLE smarts_idx AS SELECT s::text, id FROM smarts, mols WHERE m @> s;
SELECT (SELECT count(*) FROM ((TABLE contains_seq EXCEPT TABLE contains_idx) UNION ALL
                              (TABLE contains_idx EXCEPT TABLE contains_seq)) d) AS contains,
       (SELECT count(*) FROM ((TABLE contained_seq EXCEPT TABLE contained_idx) UNION ALL
                              (TABLE contained_idx EXCEPT TABLE contained_seq)) d) AS contained,
       (SELECT count(*) FROM ((TABLE equal_seq EXCEPT TABLE equal_idx) UNION ALL
                              (TABLE equal_idx EXCEPT TABLE equal_seq)) d) AS equal,
       (SELECT count(*) FROM ((TABLE smarts_seq EXCEPT TABLE smarts_idx) UNION ALL
                              (TABLE smarts_idx EXCEPT TABLE smarts_seq)) d) AS smarts;

-- Rows added and removed after the index was built.
INSERT INTO mols VALUES ('new1', 'c1ccccc1CCCl'), ('new2', 'OCCCl');
DELETE FROM mols WHERE id = 'new2';
SELECT id FROM mols WHERE m @> 'CCCl'::mol AND id LIKE 'new%';
RESET enable_seqscan;
RESET enable_bitmapscan;

-- Similarity.
CREATE TABLE fps AS SELECT id, morganbv_fp(m) AS fp FROM mols;
CREATE TABLE probes AS SELECT id AS pid, fp AS probe FROM fps WHERE id IN ('03G', '06K', '0C5', 'new1');
SET zchem.tanimoto_threshold = 0.35;
SET zchem.dice_threshold = 0.5;
CREATE TABLE tanimoto_seq AS SELECT pid, id FROM probes, fps WHERE fp % probe;
CREATE TABLE dice_seq AS SELECT pid, id FROM probes, fps WHERE fp # probe;
CREATE TABLE nearest_seq AS
    SELECT pid, id, d FROM probes, LATERAL (SELECT id, fp <%> probe AS d FROM fps ORDER BY d, id LIMIT 10) n;
SELECT (SELECT count(*) FROM tanimoto_seq) AS tanimoto, (SELECT count(*) FROM dice_seq) AS dice;

CREATE INDEX fps_fp ON fps USING gist (fp);
SET enable_seqscan = off;
SET enable_bitmapscan = off;
EXPLAIN (COSTS OFF) SELECT id FROM fps WHERE fp % (SELECT probe FROM probes LIMIT 1);
EXPLAIN (COSTS OFF) SELECT id FROM fps ORDER BY fp <%> (SELECT probe FROM probes LIMIT 1) LIMIT 10;
CREATE TABLE tanimoto_idx AS SELECT pid, id FROM probes, fps WHERE fp % probe;
CREATE TABLE dice_idx AS SELECT pid, id FROM probes, fps WHERE fp # probe;
-- Ties at the tenth place may come back in another order: compare distances.
CREATE TABLE nearest_idx AS
    SELECT pid, id, d FROM probes, LATERAL (SELECT id, fp <%> probe AS d FROM fps ORDER BY fp <%> probe LIMIT 10) n;
SELECT (SELECT count(*) FROM ((TABLE tanimoto_seq EXCEPT TABLE tanimoto_idx) UNION ALL
                              (TABLE tanimoto_idx EXCEPT TABLE tanimoto_seq)) d) AS tanimoto,
       (SELECT count(*) FROM ((TABLE dice_seq EXCEPT TABLE dice_idx) UNION ALL
                              (TABLE dice_idx EXCEPT TABLE dice_seq)) d) AS dice,
       (SELECT count(*) FROM ((SELECT pid, d FROM nearest_seq EXCEPT ALL SELECT pid, d FROM nearest_idx) UNION ALL
                              (SELECT pid, d FROM nearest_idx EXCEPT ALL SELECT pid, d FROM nearest_seq)) d) AS nearest;
SELECT id, round(d::numeric, 4) AS distance FROM nearest_idx WHERE pid = '06K' ORDER BY d, id LIMIT 5;

-- Fingerprints of two sizes cannot share an index.
INSERT INTO fps VALUES ('small', morganbv_fp('CCO'::mol, 2, 64));

-- tfp: the same searches on typed fingerprints give the same rows.
RESET enable_seqscan;
RESET enable_bitmapscan;
CREATE TABLE tfps AS SELECT id, morgan_tfp(m) AS fp FROM mols;
CREATE TABLE tprobes AS SELECT id AS pid, fp AS probe FROM tfps WHERE id IN ('03G', '06K', '0C5', 'new1');
CREATE INDEX tfps_fp ON tfps USING gist (fp);
SET enable_seqscan = off;
SET enable_bitmapscan = off;
EXPLAIN (COSTS OFF) SELECT id FROM tfps WHERE fp % (SELECT probe FROM tprobes LIMIT 1);
EXPLAIN (COSTS OFF) SELECT id FROM tfps ORDER BY fp <%> (SELECT probe FROM tprobes LIMIT 1) LIMIT 10;
CREATE TABLE ttanimoto_idx AS SELECT pid, id FROM tprobes, tfps WHERE fp % probe;
CREATE TABLE tdice_idx AS SELECT pid, id FROM tprobes, tfps WHERE fp # probe;
CREATE TABLE tnearest_idx AS
    SELECT pid, id, d FROM tprobes, LATERAL (SELECT id, fp <%> probe AS d FROM tfps ORDER BY fp <%> probe LIMIT 10) n;
SELECT (SELECT count(*) FROM ((TABLE tanimoto_seq EXCEPT TABLE ttanimoto_idx) UNION ALL
                              (TABLE ttanimoto_idx EXCEPT TABLE tanimoto_seq)) d) AS tanimoto,
       (SELECT count(*) FROM ((TABLE dice_seq EXCEPT TABLE tdice_idx) UNION ALL
                              (TABLE tdice_idx EXCEPT TABLE dice_seq)) d) AS dice,
       (SELECT count(*) FROM ((SELECT pid, d FROM nearest_seq EXCEPT ALL SELECT pid, d FROM tnearest_idx) UNION ALL
                              (SELECT pid, d FROM tnearest_idx EXCEPT ALL SELECT pid, d FROM nearest_seq)) d) AS nearest;
-- Another kind, radius or size cannot share the index, nor search it.
INSERT INTO tfps VALUES ('feat', featmorgan_tfp('CCO'::mol));
INSERT INTO tfps VALUES ('radius', morgan_tfp('CCO'::mol, 3));
INSERT INTO tfps VALUES ('small', morgan_tfp('CCO'::mol, 2, 64));
SELECT count(*) FROM tfps WHERE fp % pattern_tfp('CCO'::mol);
SELECT id FROM tfps ORDER BY fp <%> morgan_tfp('CCO'::mol, 3) LIMIT 1;

-- A tfp index holds the fingerprints its `fingerprint` option names, and an
-- index of one page refuses others as a large one does. (GiST calls none of
-- the tree functions while the root is the only page: checks there let a
-- small index take any fingerprint, and the first page split failed on
-- some later row, also after the odd row was deleted.)
RESET enable_seqscan;
RESET enable_bitmapscan;
CREATE TABLE few (id integer, fp tfp);
CREATE INDEX few_fp ON few USING gist (fp);
INSERT INTO few VALUES (1, morgan_tfp('CCO'::mol));
INSERT INTO few VALUES (2, featmorgan_tfp('CCO'::mol));
INSERT INTO few VALUES (3, morgan_tfp('CCO'::mol, 3));
INSERT INTO few VALUES (4, morgan_tfp('CCO'::mol, 2, 64));
INSERT INTO few VALUES (5, maccs_tfp('CCO'::mol));
INSERT INTO few VALUES (6, NULL), (7, morgan_tfp('CCN'::mol));
SELECT id, tfp_kind(fp) FROM few ORDER BY id;
-- Enough rows for several pages, none refused.
INSERT INTO few SELECT 100 + n, morgan_tfp(('C' || repeat('C', n % 40) || 'O')::mol) FROM generate_series(1, 400) n;
SELECT count(*) AS rows, pg_relation_size('few_fp') > 8192 * 2 AS several_pages FROM few;

-- Building an index on rows of two kinds fails too.
CREATE TABLE two_kinds (id integer, fp tfp);
INSERT INTO two_kinds VALUES (1, morgan_tfp('CCO'::mol)), (2, maccs_tfp('CCO'::mol)), (3, maccs_tfp('CCN'::mol));
CREATE INDEX ON two_kinds USING gist (fp);
CREATE INDEX ON two_kinds USING gist (fp gist_tfp_ops (fingerprint = 'maccs(167)'));
-- One partial index per kind serves such a column.
CREATE INDEX two_kinds_morgan ON two_kinds USING gist (fp) WHERE tfp_kind(fp) = 'morgan';
CREATE INDEX two_kinds_maccs ON two_kinds USING gist (fp gist_tfp_ops (fingerprint = 'maccs(167)'))
    WHERE tfp_kind(fp) = 'maccs';
INSERT INTO two_kinds VALUES (4, morgan_tfp('CCN'::mol)), (5, maccs_tfp('CCC'::mol));
INSERT INTO two_kinds VALUES (6, pattern_tfp('CCO'::mol));
SELECT indexdef FROM pg_indexes WHERE indexname = 'two_kinds_maccs';
SET enable_seqscan = off;
SET enable_bitmapscan = off;
EXPLAIN (COSTS OFF)
SELECT id FROM two_kinds WHERE tfp_kind(fp) = 'maccs' AND fp % maccs_tfp('CCO'::mol);
SELECT id FROM two_kinds WHERE tfp_kind(fp) = 'maccs' AND fp % maccs_tfp('CCO'::mol) ORDER BY id;
SELECT id FROM two_kinds WHERE tfp_kind(fp) = 'morgan' ORDER BY fp <%> morgan_tfp('CCN'::mol) LIMIT 1;
-- The key is the fingerprint: the index alone answers.
EXPLAIN (COSTS OFF) SELECT fp FROM few WHERE fp % (SELECT morgan_tfp('CCO'::mol));
RESET enable_seqscan;
RESET enable_bitmapscan;

-- The option is the text form of a tfp without its bits.
CREATE INDEX ON two_kinds USING gist (fp gist_tfp_ops (fingerprint = 'maccs(168)'));
CREATE INDEX ON two_kinds USING gist (fp gist_tfp_ops (fingerprint = 'morgan(2048)'));
CREATE INDEX ON two_kinds USING gist (fp gist_tfp_ops (fingerprint = 'pattern(2,2048)'));
CREATE INDEX ON two_kinds USING gist (fp gist_tfp_ops (fingerprint = 'ecfp(2,2048)'));
CREATE INDEX ON two_kinds USING gist (fp gist_tfp_ops (fingerprint = 'morgan(2,2048):00'));
CREATE INDEX ON two_kinds USING gist (fp gist_tfp_ops (fingerprint = 'morgan(2,2047)'));
CREATE INDEX ON two_kinds USING gist (fp gist_tfp_ops (fingerprint = ''));
CREATE INDEX ON two_kinds USING gist (fp gist_tfp_ops (bits = 2048));
