CREATE EXTENSION zchem;

-- What strict reading refuses is kept as written, its atoms marked.
SELECT m, mol_warnings(m) FROM (VALUES
    ('CCO'::mol), ('CC(C)(C)(C)C'), ('FN(F)(F)(F)F'), ('c1cccc1'), ('c1ccnc1'),
    ('C1=CC=CC=C1c1ccnc1'), ('cc'), ('C(C)(C)(C)(C)c1cccc1')) t(m);
SELECT is_valid_smiles('c1cccc1'), is_valid_smiles('CC('), pg_input_is_valid('CC(C)(C)(C)C', 'mol'),
       try_mol_from_smiles('CC(') IS NULL AS syntax_error;

-- The try_ and is_valid_ functions are STABLE: a plan made under one
-- setting does not keep its answer under the other.
PREPARE valid AS SELECT is_valid_smiles('C(C)(C)(C)(C)C') AS valid,
    try_mol_from_smiles('C(C)(C)(C)(C)C') IS NULL AS refused;
EXECUTE valid;
SET zchem.strict_input = on;
EXECUTE valid;
RESET zchem.strict_input;
DEALLOCATE valid;
SELECT proname, provolatile FROM pg_proc
WHERE proname ~ '^(try_mol_from|is_valid|mol_from|mol_in$)' ORDER BY 1, 2;

-- strict_input decides only what is refused: a molecule both accept is the same.
CREATE TABLE lenient (id int, m mol);
INSERT INTO lenient VALUES (1, 'c1ccccc1O'), (2, 'CC(C)(C)(C)c1ccccc1'), (3, 'c1ccnc1CCN'), (4, 'CCN');
SET zchem.strict_input = on;
SELECT id, m = m::text::mol AS same FROM lenient WHERE mol_warnings(m) = '{}' ORDER BY id;
SELECT m::text::mol FROM lenient WHERE id = 2;
RESET zchem.strict_input;

-- Text form and the binary protocol give the molecule back, marks included.
SELECT id, m::text::mol = m AS same, mol_warnings(m::text::mol) = mol_warnings(m) AS same_warnings
FROM lenient ORDER BY id;
-- Except an aromatic atom outside every ring: stored aliphatic, so its
-- text form reads back without the mark.
SELECT 'cc'::mol::text AS text, mol_warnings('cc'::mol), mol_warnings('cc'::mol::text::mol) AS after;

-- Molfiles too.
SELECT mol_from_ctab(mol_to_ctab(m)) = m AS same, mol_warnings(mol_from_ctab(mol_to_ctab(m)))
FROM lenient WHERE id = 2;

-- Search, descriptors and fingerprints work on them, through the index too.
SELECT id FROM lenient WHERE m @> 'c1ccccc1' ORDER BY id;
SELECT id FROM lenient WHERE m @> '[CX5]'::qmol ORDER BY id;
SELECT id FROM lenient WHERE m @> 'c1ccnc1'::mol ORDER BY id;
SELECT id, mol_formula(m), round(mol_amw(m)::numeric, 3) AS amw, bfp_popcount(morganbv_fp(m)) > 0 AS fp
FROM lenient ORDER BY id;
CREATE INDEX ON lenient USING gist (m);
SET enable_seqscan = off;
SELECT id FROM lenient WHERE m @> 'c1ccccc1' ORDER BY id;
SELECT id FROM lenient WHERE m @> '[CX5]'::qmol ORDER BY id;
RESET enable_seqscan;

-- Components of the Chemical Component Dictionary, from the text of a block.
SELECT mol_from_ccd($cif$data_ALA
#
_chem_comp.id     ALA
_chem_comp.name   ALANINE
#
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
_chem_comp_atom.model_Cartn_x
_chem_comp_atom.model_Cartn_y
_chem_comp_atom.model_Cartn_z
_chem_comp_atom.pdbx_model_Cartn_x_ideal
_chem_comp_atom.pdbx_model_Cartn_y_ideal
_chem_comp_atom.pdbx_model_Cartn_z_ideal
ALA N   N 0 2.281  26.213 12.804 -0.966 0.493  1.500
ALA CA  C 0 1.169  26.942 13.411 0.257  0.418  0.692
ALA C   C 0 1.539  28.344 13.874 -0.094 0.017  -0.716
ALA O   O 0 2.709  28.647 14.114 -1.056 -0.682 -0.923
ALA CB  C 0 0.601  26.143 14.574 1.204  -0.620 1.296
ALA OXT O 0 0.523  29.194 13.997 0.661  0.439  -1.742
ALA H   H 0 2.033  25.273 12.493 -1.383 -0.425 1.482
ALA H2  H 0 3.080  26.184 13.436 -0.676 0.661  2.452
ALA HA  H 0 0.399  27.067 12.613 0.746  1.392  0.682
ALA HB1 H 0 -0.247 26.699 15.037 1.459  -0.330 2.316
ALA HB2 H 0 0.308  25.110 14.270 0.715  -1.594 1.307
ALA HB3 H 0 1.384  25.876 15.321 2.113  -0.676 0.697
ALA HXT H 0 0.753  30.069 14.286 0.435  0.182  -2.647
#
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
ALA N   CA  SING
ALA N   H   SING
ALA N   H2  SING
ALA CA  C   SING
ALA CA  CB  SING
ALA CA  HA  SING
ALA C   O   DOUB
ALA C   OXT SING
ALA CB  HB1 SING
ALA CB  HB2 SING
ALA CB  HB3 SING
ALA OXT HXT SING
#
loop_
_pdbx_chem_comp_descriptor.comp_id
_pdbx_chem_comp_descriptor.descriptor
ALA "C[C@H](N)C(O)=O"
ALA
;a text field
data_NOT_A_BLOCK
;
$cif$) AS ala;
SELECT mol_from_ccd('data_A');
SELECT try_mol_from_ccd('data_A') IS NULL AS is_null;

-- ... or from its atom and bond tables, as a database holds them.
CREATE TABLE chem_comp_atom (comp_id text, atom_id text, type_symbol text, charge int,
                             x float8, y float8, z float8, ordinal int);
CREATE TABLE chem_comp_bond (comp_id text, atom_id_1 text, atom_id_2 text, value_order text, ordinal int);
INSERT INTO chem_comp_atom VALUES
    ('ALA', 'N',   'N',  0, -0.966,  0.493,  1.500, 1),
    ('ALA', 'CA',  'C',  0,  0.257,  0.418,  0.692, 2),
    ('ALA', 'C',   'C',  0, -0.094,  0.017, -0.716, 3),
    ('ALA', 'O',   'O',  0, -1.056, -0.682, -0.923, 4),
    ('ALA', 'CB',  'C',  0,  1.204, -0.620,  1.296, 5),
    ('ALA', 'OXT', 'O',  0,  0.661,  0.439, -1.742, 6),
    ('ALA', 'H',   'H',  0, -1.383, -0.425,  1.482, 7),
    ('ALA', 'H2',  'H',  0, -0.676,  0.661,  2.452, 8),
    ('ALA', 'HA',  'H',  0,  0.746,  1.392,  0.682, 9),
    ('ALA', 'HB1', 'H',  0,  1.459, -0.330,  2.316, 10),
    ('ALA', 'HB2', 'H',  0,  0.715, -1.594,  1.307, 11),
    ('ALA', 'HB3', 'H',  0,  2.113, -0.676,  0.697, 12),
    ('ALA', 'HXT', 'H',  0,  0.435,  0.182, -2.647, 13),
    ('ZN',  'ZN',  'ZN', 2,  0,      0,      0,     1),
    ('CF5', 'C1',  'C',  0,  NULL,   NULL,   NULL,  1),
    ('CF5', 'F1',  'F',  0,  NULL,   NULL,   NULL,  2),
    ('CF5', 'F2',  'F',  0,  NULL,   NULL,   NULL,  3),
    ('CF5', 'F3',  'F',  0,  NULL,   NULL,   NULL,  4),
    ('CF5', 'F4',  'F',  0,  NULL,   NULL,   NULL,  5),
    ('CF5', 'F5',  'F',  0,  NULL,   NULL,   NULL,  6);
INSERT INTO chem_comp_bond VALUES
    ('ALA', 'N', 'CA', 'SING', 1), ('ALA', 'N', 'H', 'SING', 2), ('ALA', 'N', 'H2', 'SING', 3),
    ('ALA', 'CA', 'C', 'SING', 4), ('ALA', 'CA', 'CB', 'SING', 5), ('ALA', 'CA', 'HA', 'SING', 6),
    ('ALA', 'C', 'O', 'DOUB', 7), ('ALA', 'C', 'OXT', 'SING', 8), ('ALA', 'CB', 'HB1', 'SING', 9),
    ('ALA', 'CB', 'HB2', 'SING', 10), ('ALA', 'CB', 'HB3', 'SING', 11), ('ALA', 'OXT', 'HXT', 'SING', 12),
    ('CF5', 'C1', 'F1', 'SING', 1), ('CF5', 'C1', 'F2', 'SING', 2), ('CF5', 'C1', 'F3', 'SING', 3),
    ('CF5', 'C1', 'F4', 'SING', 4), ('CF5', 'C1', 'F5', 'SING', 5);
CREATE VIEW component AS
SELECT a.comp_id,
       mol_from_ccd(atom_id => a.ids, type_symbol => a.symbols, charge => a.charges,
                    bond_atom_1 => b.a1, bond_atom_2 => b.a2, value_order => b.orders,
                    ideal_x => a.x, ideal_y => a.y, ideal_z => a.z) AS m
FROM (SELECT comp_id, array_agg(atom_id ORDER BY ordinal) ids, array_agg(type_symbol ORDER BY ordinal) symbols,
             array_agg(charge ORDER BY ordinal) charges, array_agg(x ORDER BY ordinal) x,
             array_agg(y ORDER BY ordinal) y, array_agg(z ORDER BY ordinal) z
      FROM chem_comp_atom GROUP BY comp_id) a
LEFT JOIN (SELECT comp_id, array_agg(atom_id_1 ORDER BY ordinal) a1, array_agg(atom_id_2 ORDER BY ordinal) a2,
                  array_agg(value_order ORDER BY ordinal) orders
           FROM chem_comp_bond GROUP BY comp_id) b USING (comp_id);
SELECT comp_id, m, mol_warnings(m) FROM component ORDER BY comp_id;
SELECT m = mol_from_ccd($cif$data_ALA
#
_chem_comp.id     ALA
_chem_comp.name   ALANINE
#
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
_chem_comp_atom.model_Cartn_x
_chem_comp_atom.model_Cartn_y
_chem_comp_atom.model_Cartn_z
_chem_comp_atom.pdbx_model_Cartn_x_ideal
_chem_comp_atom.pdbx_model_Cartn_y_ideal
_chem_comp_atom.pdbx_model_Cartn_z_ideal
ALA N   N 0 2.281  26.213 12.804 -0.966 0.493  1.500
ALA CA  C 0 1.169  26.942 13.411 0.257  0.418  0.692
ALA C   C 0 1.539  28.344 13.874 -0.094 0.017  -0.716
ALA O   O 0 2.709  28.647 14.114 -1.056 -0.682 -0.923
ALA CB  C 0 0.601  26.143 14.574 1.204  -0.620 1.296
ALA OXT O 0 0.523  29.194 13.997 0.661  0.439  -1.742
ALA H   H 0 2.033  25.273 12.493 -1.383 -0.425 1.482
ALA H2  H 0 3.080  26.184 13.436 -0.676 0.661  2.452
ALA HA  H 0 0.399  27.067 12.613 0.746  1.392  0.682
ALA HB1 H 0 -0.247 26.699 15.037 1.459  -0.330 2.316
ALA HB2 H 0 0.308  25.110 14.270 0.715  -1.594 1.307
ALA HB3 H 0 1.384  25.876 15.321 2.113  -0.676 0.697
ALA HXT H 0 0.753  30.069 14.286 0.435  0.182  -2.647
#
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
ALA N   CA  SING
ALA N   H   SING
ALA N   H2  SING
ALA CA  C   SING
ALA CA  CB  SING
ALA CA  HA  SING
ALA C   O   DOUB
ALA C   OXT SING
ALA CB  HB1 SING
ALA CB  HB2 SING
ALA CB  HB3 SING
ALA OXT HXT SING
#
loop_
_pdbx_chem_comp_descriptor.comp_id
_pdbx_chem_comp_descriptor.descriptor
ALA "C[C@H](N)C(O)=O"
ALA
;a text field
data_NOT_A_BLOCK
;
$cif$) AS same_as_cif FROM component WHERE comp_id = 'ALA';
-- A left join gives {NULL} for a component without bonds: no bond.
SELECT mol_from_ccd('{ZN}', '{ZN}', '{2}', '{NULL}', '{NULL}', '{NULL}');
SET zchem.strict_input = on;
SELECT comp_id FROM component WHERE comp_id = 'CF5' AND m IS NOT NULL;
SELECT try_mol_from_ccd('{C1,F1,F2,F3,F4,F5}', '{C,F,F,F,F,F}', bond_atom_1 => '{C1,C1,C1,C1,C1}',
                        bond_atom_2 => '{F1,F2,F3,F4,F5}', value_order => '{SING,SING,SING,SING,SING}') IS NULL AS refused;
RESET zchem.strict_input;
-- Mistakes in the tables.
SELECT mol_from_ccd('{C1,C2}', '{C}');
SELECT mol_from_ccd('{C1}', '{QQ}');
SELECT try_mol_from_ccd('{C1}', '{QQ}') IS NULL AS is_null;
SELECT mol_from_ccd('{C1,C2}', '{C,C}', bond_atom_1 => '{C1}', bond_atom_2 => '{C3}', value_order => '{SING}');
SELECT mol_from_ccd('{C1}', '{C}', ideal_x => '{0}');
SELECT mol_from_ccd(NULL, '{C}') IS NULL AS is_null;

-- The extension's memory is a context of its own, and does not grow with use.
SELECT mol_amw('c1ccccc1O'::mol) > 0 AS warm;
SELECT total_bytes AS before FROM pg_backend_memory_contexts WHERE name = 'zchem' \gset
SELECT count(mol_to_smiles(m)) + count(morganbv_fp(m)) + count(mol_cip(m)) + count(mol_from_ccd('{C1,O1}', '{C,O}', bond_atom_1 => '{C1}', bond_atom_2 => '{O1}', value_order => '{SING}'))
FROM (SELECT ('CC(C)(C)(C)C' || repeat('C', i % 40))::mol AS m FROM generate_series(1, 5000) i) t;
SELECT name, level, total_bytes > 0 AS holds_memory, total_bytes <= :before + 4 * 1024 * 1024 AS bounded
FROM pg_backend_memory_contexts WHERE name = 'zchem';
