import zchem

# region: py_mol
mol = zchem.Mol.from_smiles("OC(=O)c1ccccc1OC(C)=O")
print(mol.to_smiles(), mol.formula)
print(round(mol.descriptor(zchem.Descriptor.CRIPPEN_LOGP), 3))
# endregion

# region: py_match
acid = zchem.Query.from_smarts("C(=O)[OH]")
print(mol.has_substruct_match(acid), mol.substruct_matches(acid))
# endregion

# region: py_similarity
other = zchem.Mol.from_smiles("OC(=O)c1ccccc1O")
print(round(mol.fingerprint().tanimoto(other.fingerprint()), 4))
# endregion

# region: py_standardize
salt = zchem.Mol.from_smiles("CC(=O)[O-].[Na+]")
print(salt.charge_parent().to_smiles())
# endregion

# region: py_labels
amino = zchem.Mol.from_smiles("C/C=C/[C@H](N)C(=O)O")
print(amino.cip_labels())
# endregion
