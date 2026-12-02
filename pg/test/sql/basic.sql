CREATE EXTENSION zchem;
SELECT zchem_version();

-- Molecules are written back as canonical SMILES.
SELECT 'OCC'::mol, 'c1ccccc1O'::mol, 'C1=CC=CC=C1'::mol, 'N[C@@H](C)C(=O)O'::mol;
SELECT mol_from_smiles('OC(=O)C'), mol_to_smiles('OCC'::mol, canonical => false);
SELECT mol_to_smiles('F/C=C/F'::mol, isomeric => false);
SELECT ''::mol;

-- Invalid input. Syntax errors are refused; what fails the valence and
-- aromaticity checks only with zchem.strict_input (lenient.sql has the rest).
SELECT 'C1CC'::mol;
SET zchem.strict_input = on;
SELECT 'C(C)(C)(C)(C)C'::mol;
SELECT mol_from_smiles('c1cccc1');
SELECT try_mol_from_smiles('c1cccc1') IS NULL AS is_null, try_mol_from_smiles('CCO');
SELECT is_valid_smiles('c1cccc1'), pg_input_is_valid('C(C)(C)(C)(C)C', 'mol');
RESET zchem.strict_input;
SELECT is_valid_smiles('CCO'), is_valid_smiles('CC('), is_valid_smarts('[#6;R]'), is_valid_smarts('[#6');
SELECT pg_input_is_valid('CCO', 'mol'), pg_input_is_valid('CC(', 'mol'), pg_input_is_valid('[C', 'qmol');
SELECT message FROM pg_input_error_info('CC(C', 'mol');

-- Molfiles.
SELECT mol_to_ctab('CCO'::mol) AS ctab \gset
SELECT mol_from_ctab(:'ctab'), is_valid_ctab(:'ctab'), is_valid_ctab('nonsense');
SELECT split_part(mol_to_ctab('C[C@H](N)O'::mol, v3000 => true), E'\n', 4);
SELECT try_mol_from_ctab('nonsense') IS NULL;

-- Drawings.
SELECT left(mol_to_svg('CCO'::mol), 40) AS svg, mol_to_svg('CCO'::mol) LIKE '%</svg>%' AS complete,
       (length(mol_to_svg('c1ccccc1O'::mol, 'c[OH]'::qmol)) - length(replace(mol_to_svg('c1ccccc1O'::mol, 'c[OH]'::qmol), '<circle', ''))) / 7 AS marked_atoms,
       mol_to_svg('CCO'::mol, 'CO'::mol) LIKE '%<circle%' AS marked_by_molecule;

-- Comparison is on the canonical form.
SELECT 'OCC'::mol = 'CCO'::mol AS same, 'OCC'::mol = 'CCN'::mol AS different,
       'C1=CC=CC=C1'::mol = 'c1ccccc1'::mol AS kekule,
       'N[C@@H](C)C(=O)O'::mol = 'N[C@H](C)C(=O)O'::mol AS enantiomers,
       'N[C@@H](C)C(=O)O'::mol = 'C[C@H](N)C(=O)O'::mol AS rewritten;
SELECT m FROM (VALUES ('CCO'::mol), ('C'), ('OCC'), ('c1ccccc1'), ('CCN'), ('CC')) t(m) ORDER BY m;
SELECT m, count(*) FROM (VALUES ('CCO'::mol), ('OCC'), ('C(O)C'), ('CCN')) t(m) GROUP BY m ORDER BY m;
SELECT count(DISTINCT m) FROM (VALUES ('CCO'::mol), ('OCC'), ('C(O)C'), ('CCN')) t(m);
CREATE TABLE uniq (m mol PRIMARY KEY);
INSERT INTO uniq VALUES ('CCO'), ('CCN');
INSERT INTO uniq VALUES ('OCC');

-- Substructure search.
SELECT 'c1ccccc1O'::mol @> 'c1ccccc1'::mol AS benzene, 'c1ccccc1O'::mol @> 'CCO'::mol AS ethanol,
       'c1ccccc1'::mol <@ 'c1ccccc1O'::mol AS contained, 'CC'::mol @> 'CCC'::mol AS larger;
SELECT 'c1ccccc1O'::mol @> 'c[OX2H]'::qmol AS phenol, 'COc1ccccc1'::mol @> 'c[OX2H]'::qmol AS ether,
       '[#6]~[#8]'::qmol <@ 'CC=O'::mol AS reversed;
SELECT substruct('CCO'::mol, 'CO'::mol), substruct('CCO'::mol, '[OH]'::qmol);
SELECT substruct_count('OCCO'::mol, 'CO'::mol), substruct_count('c1ccccc1'::mol, 'c:c'::qmol),
       substruct_count('CCC'::mol, 'N'::qmol);
SELECT 'N[C@@H](C)C(=O)O'::mol @> 'N[C@H](C)C(=O)O'::mol AS ignoring_stereo;
SET zchem.do_chiral_sss = on;
SELECT 'N[C@@H](C)C(=O)O'::mol @> 'N[C@H](C)C(=O)O'::mol AS other_hand,
       'N[C@@H](C)C(=O)O'::mol @> 'N[C@@H](C)C(=O)O'::mol AS same_hand,
       'N[C@@H](C)C(=O)O'::mol @> 'NC(C)C(=O)O'::mol AS unmarked;
RESET zchem.do_chiral_sss;

-- Descriptors (aspirin).
SELECT round(mol_amw(m)::numeric, 3) AS amw, round(mol_exactmw(m)::numeric, 4) AS exactmw,
       round(mol_logp(m)::numeric, 4) AS logp, round(mol_mr(m)::numeric, 4) AS mr,
       round(mol_tpsa(m)::numeric, 2) AS tpsa, round(mol_fractioncsp3(m)::numeric, 3) AS fsp3
FROM (SELECT 'CC(=O)Oc1ccccc1C(=O)O'::mol AS m);
SELECT mol_formula(m), mol_hba(m), mol_hbd(m), mol_numatoms(m), mol_numheavyatoms(m), mol_numheteroatoms(m),
       mol_numrotatablebonds(m), mol_numrings(m), mol_numaromaticrings(m), mol_formal_charge(m)
FROM (SELECT 'CC(=O)Oc1ccccc1C(=O)O'::mol AS m);
SELECT mol_numstereocenters(m), mol_numunspecifiedstereocenters(m), mol_formal_charge('C[N+](C)(C)C'::mol)
FROM (SELECT 'CC(N)C(=O)N[C@@H](C)C(=O)O'::mol AS m);

-- Standardization.
SELECT mol_largest_fragment(m), mol_charge_parent(m), mol_largest_fragment(m, heavy_atoms_only => true) AS heavy
FROM (VALUES ('CC(=O)[O-].[Na+].O'::mol), ('CCN.OC(=O)C(F)(F)F'), ('C[C@H]([NH3+])C(=O)[O-].Cl')) t(m);
SELECT mol_uncharge('C[N+](C)(C)CC(=O)[O-]'::mol) AS betaine, mol_uncharge('C[N+](C)(C)CC(=O)[O-]'::mol, force => true) AS forced,
       mol_remove_stereo('C[C@H](N)C(=O)O'::mol), mol_remove_isotopes('[13CH3]O'::mol);
-- Salt forms of one compound, found through their parent.
SELECT count(*) AS forms, count(DISTINCT mol_charge_parent(m)) AS compounds
FROM (VALUES ('CC(=O)O'::mol), ('CC(=O)[O-].[Na+]'), ('CC(=O)[O-].[K+]'), ('CC(=O)O.O'), ('CCO')) t(m);

SELECT f FROM mol_fragments('CC(=O)[O-].[Na+].O'::mol) f ORDER BY f;
SELECT count(*) FROM mol_fragments(''::mol);
SELECT id, count(*) FROM (VALUES (1, 'CCO.O'::mol), (2, 'c1ccccc1')) t(id, m), mol_fragments(m) GROUP BY id ORDER BY id;
SELECT mol_cip('C[C@H](N)C(=O)O'::mol) AS alanine, mol_cip('F/C=C/Cl'::mol) AS alkene, mol_cip('CCO'::mol) AS none;
SELECT mol_from_smiles('C[S@+]1CCC(C)C1') = mol_from_rdkit_smiles('C[S@+]1CCC(C)C1') AS same_reading;

SELECT mol_murckoscaffold(m), mol_murckoscaffold(m, generic => true), mol_murckoscaffold('CCO'::mol) AS no_rings
FROM (SELECT 'CC(C)Cc1ccc(cc1)C(C)C(=O)NC1CCOCC1'::mol AS m);
SELECT round(mol_qed(m)::numeric, 4) AS qed, round(mol_labuteasa(m)::numeric, 3) AS labute, round(mol_balabanj(m)::numeric, 4) AS balaban,
       round(mol_bertzct(m)::numeric, 3) AS bertz, round(mol_hallkieralpha(m)::numeric, 3) AS alpha, round(mol_kappa1(m)::numeric, 3) AS k1,
       round(mol_kappa2(m)::numeric, 3) AS k2, round(mol_kappa3(m)::numeric, 3) AS k3
FROM (SELECT 'CC(=O)Oc1ccccc1C(=O)O'::mol AS m);
SELECT mol_numspiroatoms('C1CCC2(CC1)CCCC2'::mol), mol_numbridgeheadatoms('C1CC2CCC1C2'::mol), mol_numamidebonds('CC(=O)NCC(=O)N'::mol);
SELECT bfp_size(featmorganbv_fp(m)), bfp_popcount(featmorganbv_fp(m)) AS feat, bfp_popcount(atompairbv_fp(m)) AS pairs,
       bfp_popcount(torsionbv_fp(m)) AS torsions
FROM (SELECT 'CC(=O)Oc1ccccc1C(=O)O'::mol AS m);

-- Enhanced stereo: a racemate is neither enantiomer, and is shown as what it is.
SELECT 'C[C@H](N)C(=O)O |&1:1|'::mol AS racemate, 'C[C@H](N)C(=O)O |o1:1|'::mol AS one_of,
       'C[C@H](N)C(=O)O |&1:1|'::mol = 'C[C@H](N)C(=O)O'::mol AS same_as_enantiomer,
       'C[C@H](N)C(=O)O |&1:1|'::mol = 'C[C@@H](N)C(=O)O |&1:1|'::mol AS same_racemate;
SELECT mol_to_cxsmiles(mol_from_ctab(mol_to_ctab('CO'::mol))) AS with_coordinates, mol_to_smiles('C[C@H](N)C(=O)O |&1:1|'::mol) AS plain;
-- Maximum common substructure: the same whichever molecule comes first.
SELECT mol_mcs(a, b) AS mcs, mol_mcs(a, b) = mol_mcs(b, a) AS symmetric, a @> mol_mcs(a, b)::qmol AS in_a,
       b @> mol_mcs(a, b)::qmol AS in_b, mol_mcs(a, b, any_atom => true) AS any_atom,
       mol_mcs(a, b, complete_rings_only => true) AS rings
FROM (VALUES ('c1ccccc1CCO'::mol, 'C1CCCCC1CCN'::mol)) v(a, b);
SELECT mol_mcs('O'::mol, 'N'::mol) = '' AS nothing;
-- 3D: thirteen atoms with the hydrogens, the stereo kept, the same every time.
SELECT split_part(mol_embed(m), E'\n', 4) AS counts, mol_from_ctab(mol_embed(m)) = m AS same_molecule,
       mol_embed(m, 7) = mol_embed(m, 7) AS repeatable, mol_embed(m, 7) <> mol_embed(m, 8) AS seeded
FROM (VALUES ('C[C@H](N)C(=O)O'::mol)) v(m);
SELECT mol_embed(repeat('C', 151)::mol);
SELECT mol_cleanup(m) AS cleanup, mol_disconnect_metals(m) AS metals, mol_remove_fragments(mol_cleanup(m)) AS desalted,
       mol_parent(m, 'fragment') AS fragment, mol_parent(m, 'charge') AS charge,
       mol_parent(m, 'fragment', skip_standardize => true) AS skipped
FROM (VALUES ('CC(=O)O[Na].O'::mol)) v(m);
SELECT mol_parent('[13CH3][C@H](N)C(=O)[O-].[Na+]'::mol, k) FROM unnest(ARRAY['isotope', 'stereo', 'tautomer', 'super']) k;
SELECT mol_parent('CCO'::mol, 'grand');
SELECT mol_reionize('C1=C(C=CC(=C1)[S]([O-])=O)[S](O)(=O)=O'::mol), mol_canonical_tautomer('Oc1ccccn1'::mol);
SELECT mol_tautomers('Oc1ccccn1'::mol);
SELECT mol_normalize('C[N+](C)(C)[O-]'::mol) AS n_oxide, mol_normalize('CS(C)=O'::mol) AS sulfoxide, mol_normalize('CN(=O)=O'::mol) AS nitro;

-- Reactions.
SELECT p FROM mol_react('CC(=O)O'::mol, 'CCN'::mol, '[C:1](=[O:2])[OH].[N;!H0:3]>>[C:1](=[O:2])[N:3]') p;
SELECT p FROM mol_react('OCC(O)CO'::mol, '[C:1][OH]>>[C:1]Cl') p ORDER BY p;
SELECT count(*) FROM mol_react('CCC'::mol, '[C:1][OH]>>[C:1]Cl');
SELECT is_valid_reaction('[C:1][OH]>>[C:1]Cl'), is_valid_reaction('[C:1][OH]>'), is_valid_reaction('CC');
SELECT p FROM mol_react('CCO'::mol, '[C:1][OH].[N:2]>>[C:1][N:2]') p;

-- mordred descriptors.
SELECT array_length(mordred_names(), 1) AS names, (mordred_names())[1:3] AS first,
       array_length(mol_mordred('CC(=O)Oc1ccccc1C(=O)O'::mol), 1) AS "values";
SELECT round(mol_mordred(m, 'ABC')::numeric, 6) AS abc, mol_mordred(m, 'nAcid') AS acids, mol_mordred(m, 'no such') IS NULL AS unknown
FROM (SELECT 'CC(=O)Oc1ccccc1C(=O)O'::mol AS m);
SELECT count(*) FILTER (WHERE v IS NULL) > 0 AS some_missing FROM unnest(mol_mordred('[Na+]'::mol)) v;

-- Fingerprints.
SELECT bfp_size(morganbv_fp(m)), bfp_size(morganbv_fp(m, 3, 512)), bfp_size(rdkit_fp(m)),
       bfp_size(pattern_fp(m)), bfp_size(maccs_fp(m)), bfp_popcount(morganbv_fp(m)) AS morgan_bits,
       bfp_popcount(maccs_fp(m)) AS maccs_bits
FROM (SELECT 'CC(=O)Oc1ccccc1C(=O)O'::mol AS m);
SELECT morganbv_fp('CCO'::mol, 2, 64), maccs_fp('CCO'::mol);
SELECT morganbv_fp('CCO'::mol, 2, 64)::text::bfp = morganbv_fp('CCO'::mol, 2, 64) AS text_round_trip;
SELECT 'ff00'::bfp::bytea, '\x0f'::bytea::bfp, bfp_popcount('ff01'::bfp), 'xyz'::bfp;
SELECT morganbv_fp('CCO'::mol, 2, 100);
-- Parameters out of range are an error, not the end of the session.
SELECT rdkit_fp('CCO'::mol, 17);
SELECT rdkit_fp('CCO'::mol, 0);
SELECT bfp_popcount(rdkit_fp('CC(C)CCO'::mol, 16)) > 0 AS max_path_16;
SELECT morganbv_fp('CCO'::mol, 33);
SELECT featmorganbv_fp('CCO'::mol, -1);
SELECT round(tanimoto_sml(a, b)::numeric, 4) AS tanimoto, round(dice_sml(a, b)::numeric, 4) AS dice,
       round((a <%> b)::numeric, 4) AS tanimoto_dist, a % b AS similar, tanimoto_sml(a, a) AS self
FROM (SELECT morganbv_fp('CC(=O)Oc1ccccc1C(=O)O'::mol) AS a, morganbv_fp('OC(=O)c1ccccc1O'::mol) AS b);
SELECT tanimoto_sml('ff'::bfp, 'ffff'::bfp);
-- A bfp is its bytes: the 167 MACCS keys are stored in 21, bfp_size says
-- 168 (as RDKit's cartridge does) and the last bit is never set.
SELECT bfp_size(maccs_fp(m)) AS maccs_size, octet_length(maccs_fp(m)::bytea) AS bytes,
       get_bit(maccs_fp(m)::bytea, 167) AS pad_bit
FROM (SELECT 'CC(=O)Oc1ccccc1C(=O)O'::mol AS m);
SELECT tanimoto_sml(maccs_fp('CCO'::mol), morganbv_fp('CCO'::mol, 2, 160));
SELECT maccs_fp('CCO'::mol) % morganbv_fp('CCO'::mol, 2, 176);
-- The check is on the stored size, not on the kind of fingerprint: a
-- 168-bit one is compared with MACCS keys, as fingerprints of two kinds
-- and one size are (README, "Fingerprint sizes").
SELECT tanimoto_sml(maccs_fp(m), morganbv_fp(m, 2, 168)) IS NOT NULL AS maccs_and_168_bits,
       tanimoto_sml(pattern_fp(m), morganbv_fp(m)) IS NOT NULL AS two_kinds
FROM (SELECT 'CC(=O)Oc1ccccc1C(=O)O'::mol AS m);
SET zchem.tanimoto_threshold = 0.3;
SELECT morganbv_fp('CC(=O)Oc1ccccc1C(=O)O'::mol) % morganbv_fp('OC(=O)c1ccccc1O'::mol) AS similar_at_03;

-- The operator classes are what the access methods expect.
SELECT opcname, amvalidate(oid) FROM pg_opclass WHERE opcname ~ '^(gist_)?(mol|bfp)' ORDER BY 1;

-- Input that would exhaust the stack or the memory is refused.
SELECT is_valid_smarts(repeat('[$(', 5000) || 'C' || repeat(')]', 5000)) AS nested,
       is_valid_smarts('[' || repeat('!', 50000) || 'C]') AS negated,
       is_valid_smarts('[' || repeat('C,', 150000) || 'N]') AS alternatives,
       is_valid_smarts(repeat('C', 150000)) AS long;
SELECT repeat('C', 5000)::mol @> repeat('C', 4097)::mol;
SELECT repeat('C', 5000)::mol @> repeat('C', 4000)::mol AS long_chain;
SELECT substruct_count((repeat('C.', 200) || 'C')::mol, 'C.C.C.C.C.C.C.C'::qmol) AS capped;
SELECT bfp_popcount(morganbv_fp(repeat('CN', 50000)::mol, 32, 65536)) AS long_chain_wide_radius;

-- A search that takes too long can be cancelled.
SET statement_timeout = '200ms';
SELECT (repeat('CC.', 12) || repeat('C.', 12) || 'CO')::mol @> (repeat('CC.', 12) || 'CC')::mol;
RESET statement_timeout;

-- Fragments, filters, hashes, stereoisomers, scaffold trees, SA score.
SELECT mol_brics('CCCOCc1ccccc1'::mol) AS brics, mol_brics('CCO'::mol) AS none;
SELECT mol_filter_matches('O=C1C(=Cc2ccccc2)SC(=S)N1'::mol) AS pains;
SELECT cardinality(mol_filter_matches('O=C1C(=Cc2ccccc2)SC(=S)N1'::mol, 'all')) > 1 AS more,
       mol_filter_matches('CCO'::mol, 'brenk') AS clean;
SELECT mol_filter_matches('CCO'::mol, 'colours');
SELECT mol_molhash('Oc1ccccn1'::mol, 'HetAtomTautomer') = mol_molhash('O=c1cccc[nH]1'::mol, 'het_atom_tautomer') AS same_tautomer,
       mol_molhash('CCO'::mol, 'AnonymousGraph') AS graph,
       mol_molhash('OCCc1ccccc1'::mol, 'MurckoScaffold') AS scaffold;
SELECT mol_molhash('CCO'::mol, 'Colour');
SELECT mol_stereoisomers('CC(N)C(=O)O'::mol);
SELECT count(*) FROM mol_stereoisomers('CC(N)C(O)C(C)Cl'::mol);
SELECT count(*) FROM mol_stereoisomers('CC(N)C(O)C(C)Cl'::mol, 3);
SELECT mol_stereoisomers('CCO'::mol, 0);
SELECT mol_scaffold_tree('c1ccc2[nH]ccc2c1CCc1ccccc1'::mol);
SELECT count(*) FROM mol_scaffold_tree('CCO'::mol);
SELECT round(mol_sascore('CC(=O)Oc1ccccc1C(=O)O'::mol)::numeric, 3) AS aspirin;

-- tfp: fingerprints that carry their kind, parameter and number of bits.
SELECT morgan_tfp('CCO'::mol, 2, 64), maccs_tfp('CCO'::mol), rdkit_tfp('CCO'::mol, 5, 32), pattern_tfp('CCO'::mol, 16);
SELECT tfp_kind(f), tfp_param(f), tfp_size(f), tfp_popcount(f), octet_length(f::bfp::bytea) AS bytes
FROM (VALUES (maccs_tfp('CC(=O)Oc1ccccc1C(=O)O'::mol)), (morgan_tfp('CC(=O)Oc1ccccc1C(=O)O'::mol)),
             (featmorgan_tfp('CC(=O)Oc1ccccc1C(=O)O'::mol, 3, 512)), (atompair_tfp('CC(=O)Oc1ccccc1C(=O)O'::mol)),
             (torsion_tfp('CC(=O)Oc1ccccc1C(=O)O'::mol, 1024))) v(f);
-- The bits are those of the bfp functions.
SELECT morgan_tfp(m)::bfp = morganbv_fp(m) AS morgan, featmorgan_tfp(m, 1)::bfp = featmorganbv_fp(m, 1) AS featmorgan,
       rdkit_tfp(m)::bfp = rdkit_fp(m) AS rdkit, pattern_tfp(m)::bfp = pattern_fp(m) AS pattern,
       atompair_tfp(m)::bfp = atompairbv_fp(m) AS atompair, torsion_tfp(m)::bfp = torsionbv_fp(m) AS torsion,
       maccs_tfp(m)::bfp = maccs_fp(m) AS maccs
FROM (SELECT 'CC(=O)Oc1ccccc1C(=O)O'::mol AS m);
SELECT round(tanimoto_sml(a, b)::numeric, 4) AS tanimoto, round(dice_sml(a, b)::numeric, 4) AS dice,
       round((a <%> b)::numeric, 4) AS tanimoto_dist, round((a <#> b)::numeric, 4) AS dice_dist,
       a % b AS similar, a # b AS dice_similar, tanimoto_sml(a, a) AS self
FROM (SELECT morgan_tfp('CC(=O)Oc1ccccc1C(=O)O'::mol) AS a, morgan_tfp('OC(=O)c1ccccc1O'::mol) AS b);
-- Another kind, parameter or size is an error, also where the bytes are as many.
SELECT tanimoto_sml(maccs_tfp('CCO'::mol), morgan_tfp('CCO'::mol, 2, 168));
SELECT tanimoto_sml(pattern_tfp('CCO'::mol), morgan_tfp('CCO'::mol));
SELECT dice_sml(morgan_tfp('CCO'::mol, 2), morgan_tfp('CCO'::mol, 3));
SELECT morgan_tfp('CCO'::mol, 2, 64) % morgan_tfp('CCO'::mol, 2, 128);
SELECT morgan_tfp('CCO'::mol) <%> featmorgan_tfp('CCO'::mol);
-- Text and binary forms.
SELECT f::text::tfp = f AS text_round_trip FROM (SELECT maccs_tfp('CCO'::mol) AS f);
CREATE TABLE tfp_binary (f tfp);
INSERT INTO tfp_binary VALUES (maccs_tfp('CCO'::mol)), (morgan_tfp('CCO'::mol, 3, 64));
SELECT current_setting('data_directory') || '/tfp_binary.copy' AS tfp_file \gset
COPY tfp_binary TO :'tfp_file' (FORMAT binary);
COPY tfp_binary FROM :'tfp_file' (FORMAT binary);
SELECT f, count(*) FROM tfp_binary GROUP BY f ORDER BY f;
SELECT 'pattern(16):ff01'::tfp, tfp_popcount('pattern(16):ff01'), 'morgan(2,8):0f'::tfp = 'morgan(2,8):0F'::tfp AS same;
SELECT v, pg_input_is_valid(v, 'tfp') AS valid, (pg_input_error_info(v, 'tfp')).message
FROM (VALUES ('maccs(167):' || repeat('00', 21)), ('maccs(168):' || repeat('00', 21)), ('maccs(167):' || repeat('00', 20) || '80'),
             ('morgan(16):ffff'), ('pattern(2,16):ffff'), ('pattern(16):ff'), ('pattern(16):fffg'), ('pattern(16):fff'),
             ('ecfp(2,16):ffff'), ('ffff'), ('morgan(2,0):'), ('morgan(2,99999999999):00'), ('morgan(70000,8):00'),
             ('pattern(12):ff0f'), ('pattern(12):ff1f'), ('morgan(32,8):00'), ('morgan(33,8):00'), ('featmorgan(33,8):00'),
             ('rdkit(16,8):00'), ('rdkit(0,8):00'), ('rdkit(17,8):00')) t(v);
-- A stored bfp gets its name; MACCS keys their 167 bits.
SELECT tfp_from_bfp(morganbv_fp(m), 'morgan', 2) = morgan_tfp(m) AS morgan, tfp_from_bfp(maccs_fp(m), 'maccs') = maccs_tfp(m) AS maccs,
       tfp_size(tfp_from_bfp(maccs_fp(m), 'maccs')) AS maccs_size, tfp_from_bfp(NULL, 'maccs') IS NULL AS null_in
FROM (SELECT 'CC(=O)Oc1ccccc1C(=O)O'::mol AS m);
SELECT tfp_from_bfp(morganbv_fp('CCO'::mol), 'morgan');
SELECT tfp_from_bfp(morganbv_fp('CCO'::mol), 'maccs');
SELECT tfp_from_bfp(maccs_fp('CCO'::mol), 'maccs', 2);
SELECT tfp_from_bfp(maccs_fp('CCO'::mol), 'ecfp');
SELECT tfp_from_bfp(('\x' || repeat('00', 20) || '80')::bytea::bfp, 'maccs');
-- Parameters are checked as for bfp.
SELECT morgan_tfp('CCO'::mol, 2, 100);
SELECT rdkit_tfp('CCO'::mol, 17);
-- Equality, ordering and hashing see the header.
SELECT count(DISTINCT f) AS "distinct", (array_agg(f ORDER BY f))[1] = morgan_tfp('CCO'::mol, 0, 8) AS morgan_first
FROM (VALUES (morgan_tfp('CCO'::mol, 0, 8)), (featmorgan_tfp('CCO'::mol, 0, 8)), (pattern_tfp('CCO'::mol, 8)),
             (morgan_tfp('CCO'::mol, 0, 8)), (morgan_tfp('CCO'::mol, 1, 8))) v(f);
