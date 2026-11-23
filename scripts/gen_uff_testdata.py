#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Generate src/testdata/uff_reference.sdf: conformers with RDKit's UFF energy.

Each record is a molecule with explicit hydrogens and 3D coordinates from
RDKit's embedder (not optimized, so that every term is away from its
minimum), with the UFF energy RDKit computes at the coordinates as written
in the `UFF_ENERGY` field and the energy after `UFFOptimizeMolecule` in
`UFF_OPTIMIZED`. The unit tests of `src/forcefield/uff.zig` read
the file.

Usage: uv run scripts/gen_uff_testdata.py > src/testdata/uff_reference.sdf
"""

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

MOLECULES = [
    ("ethanol", "CCO"),
    ("propene", "CC=C"),
    ("butadiene", "C=CC=C"),
    ("acetamide", "CC(N)=O"),
    ("acetic_acid", "CC(=O)O"),
    ("toluene", "Cc1ccccc1"),
    ("pyridine", "c1ccncc1"),
    ("pyrrole", "c1cc[nH]c1"),
    ("thiophene", "c1ccsc1"),
    ("propyne", "CC#C"),
    ("acetonitrile", "CC#N"),
    ("cyclopropene", "C1=CC1C"),
    ("cyclobutene", "C1=CCC1C"),
    ("dimethyl_disulfide", "CSSC"),
    ("hydrogen_peroxide_ether", "COOC"),
    ("dimethyl_sulfoxide", "CS(C)=O"),
    ("dimethyl_sulfone", "CS(C)(=O)=O"),
    ("trimethylphosphine", "CP(C)C"),
    ("methyl_phosphate", "COP(=O)(O)O"),
    ("phosphorus_pentafluoride", "FP(F)(F)(F)F"),
    ("trimethylamine", "CN(C)C"),
    ("anisole", "COc1ccccc1"),
    ("alanine", "C[C@H](N)C(=O)O"),
    ("chloroform_bromo", "ClC(Br)I"),
    ("tetramethylsilane", "C[Si](C)(C)C"),
    ("norbornane", "C1CC2CCC1C2"),
    ("glycine_zwitterion", "[NH3+]CC(=O)[O-]"),
    ("fragments", "CCO.O"),
]


def main() -> None:
    RDLogger.DisableLog("rdApp.*")
    for name, smiles in MOLECULES:
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        if AllChem.EmbedMolecule(mol, randomSeed=20261123) != 0:
            raise SystemExit(f"cannot embed {name}")
        mol.SetProp("_Name", name)
        block = Chem.MolToMolBlock(mol)
        # The energy of the coordinates as written, with the atom types of
        # the molecule as read from SMILES.
        back = Chem.MolFromMolBlock(block, removeHs=False)
        mol.GetConformer().SetPositions(back.GetConformer().GetPositions())
        energy = AllChem.UFFGetMoleculeForceField(mol).CalcEnergy()
        AllChem.UFFOptimizeMolecule(mol, maxIters=5000)
        optimized = AllChem.UFFGetMoleculeForceField(mol).CalcEnergy()
        print(f"{block}>  <UFF_ENERGY>\n{energy:.6f}\n")
        print(f">  <UFF_OPTIMIZED>\n{optimized:.6f}\n")
        print(f">  <SMILES>\n{smiles}\n\n$$$$")


if __name__ == "__main__":
    main()
