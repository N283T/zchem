-- An installation of 0.1 gains the functions of later versions.
CREATE EXTENSION zchem VERSION '0.1';
SELECT extversion FROM pg_extension WHERE extname = 'zchem';
SELECT mol_sascore('CCO'::mol);
CREATE TABLE kept (m mol);
INSERT INTO kept VALUES ('OCCc1ccccc1');
SELECT maccs_tfp('CCO'::mol);
CREATE TABLE kept_fp AS SELECT maccs_fp(m) AS maccs, morganbv_fp(m, 2, 64) AS morgan FROM kept;
ALTER EXTENSION zchem UPDATE;
SELECT extversion FROM pg_extension WHERE extname = 'zchem';
SELECT mol_brics(m), mol_molhash(m, 'MurckoScaffold'), round(mol_sascore(m)::numeric, 3) FROM kept;
SELECT count(*) FROM mol_scaffold_tree('OCCc1ccccc1'::mol), mol_stereoisomers('CC(N)C(=O)O'::mol);
SELECT mol_filter_matches('O=C1C(=Cc2ccccc2)SC(=S)N1'::mol);
-- 0.3: typed fingerprints, also from the fingerprints a table already has.
SELECT bfp_size(maccs) AS bfp_size, tfp_size(tfp_from_bfp(maccs, 'maccs')) AS tfp_size,
       tfp_from_bfp(maccs, 'maccs') = maccs_tfp(m) AS maccs, tfp_from_bfp(morgan, 'morgan', 2) = morgan_tfp(m, 2, 64) AS morgan
FROM kept, kept_fp;
