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
-- 0.4: zchem_version() volatility and 64-bit mol hashing.
SELECT provolatile FROM pg_proc WHERE oid = 'zchem_version()'::regprocedure;
SELECT mol_hash_extended('CCO'::mol, 1) = mol_hash_extended('OCC'::mol, 1) AS hash_eq;

-- The update leaves exactly the catalog entries of a new installation:
-- every member of the extension with what the catalogs say about it,
-- without the numbers (oids) that differ between two installations.
CREATE FUNCTION catalog_entries() RETURNS TABLE (kind text, entry text) LANGUAGE sql AS $$
    WITH member AS (
        SELECT d.classid, d.objid FROM pg_depend d JOIN pg_extension e ON d.refobjid = e.oid
        WHERE e.extname = 'zchem' AND d.refclassid = 'pg_extension'::regclass AND d.deptype = 'e')
    SELECT 'member', pg_describe_object(classid, objid, 0) FROM member
    UNION ALL
    SELECT 'function', p.oid::regprocedure || ' ' || ROW(p.prokind, p.provolatile, p.proisstrict, p.proparallel,
               p.proleakproof, p.prosecdef, p.proretset, p.procost, p.prorows, p.prorettype::regtype, l.lanname,
               p.prosrc, p.probin, p.proargnames, p.proargmodes, pg_get_expr(p.proargdefaults, 0), p.prosupport,
               p.proconfig)::text
    FROM pg_proc p JOIN pg_language l ON l.oid = p.prolang
    WHERE (p.tableoid, p.oid) IN (TABLE member)
    UNION ALL
    SELECT 'operator', o.oid::regoperator || ' ' || ROW(o.oprkind, o.oprcanmerge, o.oprcanhash, o.oprresult::regtype,
               o.oprcom::regoperator, o.oprnegate::regoperator, o.oprcode::regprocedure, o.oprrest, o.oprjoin)::text
    FROM pg_operator o WHERE (o.tableoid, o.oid) IN (TABLE member)
    UNION ALL
    -- The array type of a member is not a member itself.
    SELECT 'type', t.oid::regtype || ' ' || ROW(t.typlen, t.typbyval, t.typtype, t.typcategory, t.typispreferred,
               t.typisdefined, t.typdelim, t.typsubscript, t.typelem::regtype, t.typarray::regtype, t.typinput,
               t.typoutput, t.typreceive, t.typsend, t.typmodin, t.typmodout, t.typanalyze, t.typalign,
               t.typstorage, t.typnotnull, t.typbasetype::regtype, t.typcollation)::text
    FROM pg_type t
    WHERE (t.tableoid, t.oid) IN (TABLE member) OR ('pg_type'::regclass, t.typelem) IN (TABLE member)
    UNION ALL
    SELECT 'cast', ROW(c.castsource::regtype, c.casttarget::regtype, c.castfunc::regprocedure, c.castcontext,
               c.castmethod)::text
    FROM pg_cast c WHERE (c.tableoid, c.oid) IN (TABLE member)
    UNION ALL
    SELECT 'operator class', ROW(a.amname, c.opcname, f.opfname, c.opcintype::regtype, c.opcdefault,
               c.opckeytype::regtype)::text
    FROM pg_opclass c JOIN pg_am a ON a.oid = c.opcmethod JOIN pg_opfamily f ON f.oid = c.opcfamily
    WHERE (c.tableoid, c.oid) IN (TABLE member)
    UNION ALL
    SELECT 'operator of a family', ROW(a.amname, f.opfname, o.amoplefttype::regtype, o.amoprighttype::regtype,
               o.amopstrategy, o.amoppurpose, o.amopopr::regoperator,
               (SELECT s.opfname FROM pg_opfamily s WHERE s.oid = o.amopsortfamily))::text
    FROM pg_amop o JOIN pg_opfamily f ON f.oid = o.amopfamily JOIN pg_am a ON a.oid = f.opfmethod
    WHERE (f.tableoid, f.oid) IN (TABLE member)
    UNION ALL
    SELECT 'function of a family', ROW(a.amname, f.opfname, p.amproclefttype::regtype, p.amprocrighttype::regtype,
               p.amprocnum, p.amproc::regprocedure)::text
    FROM pg_amproc p JOIN pg_opfamily f ON f.oid = p.amprocfamily JOIN pg_am a ON a.oid = f.opfmethod
    WHERE (f.tableoid, f.oid) IN (TABLE member)
$$;
CREATE TABLE updated AS SELECT * FROM catalog_entries();
DROP TABLE kept, kept_fp;
DROP EXTENSION zchem;
CREATE EXTENSION zchem;
CREATE TABLE installed AS SELECT * FROM catalog_entries();
SELECT kind, count(*) AS entries FROM installed GROUP BY kind ORDER BY kind;
SELECT 'only after the update' AS found, * FROM (TABLE updated EXCEPT ALL TABLE installed) d
UNION ALL
SELECT 'only in a new installation', * FROM (TABLE installed EXCEPT ALL TABLE updated) d
ORDER BY 1, 2, 3;
-- The comparison sees a difference: version 0.2 lacks what 0.3 and 0.4 added,
-- and has the functions they changed.
DROP EXTENSION zchem;
CREATE EXTENSION zchem VERSION '0.2';
SELECT kind, count(*) AS not_in_0_2
FROM (TABLE installed EXCEPT ALL SELECT * FROM catalog_entries()) d GROUP BY kind ORDER BY kind;
SELECT entry AS only_in_0_2 FROM (SELECT * FROM catalog_entries() EXCEPT ALL TABLE installed) d ORDER BY 1;
