CREATE EXTENSION zchem;

-- Atom labels ($...$) survive storage in a mol column.
SELECT mol_to_cxsmiles('CC |$A;B$|'::mol) AS labels,
       mol_to_smiles('CC |$A;B$|'::mol) AS plain,
       mol_to_cxsmiles('*C(=O)* |$_R1;;;_R2$|'::mol) AS rlabels;

CREATE TABLE labelled_mols (id int, m mol);
INSERT INTO labelled_mols VALUES
    (1, 'CC |$A;B$|'::mol),
    (2, '*C |$_R1;$|'::mol),
    (3, 'C[C@H](O)F |(1.5,0,0;0,0,0;-0.5,1.4,0;-0.5,-0.7,1.2),w:1.0|'::mol);
SELECT id, mol_to_smiles(m) AS smiles, mol_to_cxsmiles(m) AS cx
FROM labelled_mols ORDER BY id;

-- Stored CXSMILES with coordinates and a wavy bond keeps the centre unknown.
SELECT mol_to_cxsmiles(mol_from_smiles(mol_to_cxsmiles(m))) = mol_to_cxsmiles(m) AS round_trip
FROM labelled_mols ORDER BY id;
