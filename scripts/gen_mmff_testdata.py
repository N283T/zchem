#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Generate src/testdata/mmff_reference.sdf: conformers with RDKit's MMFF data.

Each record is a molecule with explicit hydrogens and 3D coordinates from
RDKit's embedder (not optimized, so that every term is away from its
minimum). Its fields hold what RDKit computes from the record as written
(read back with `removeHs=False`): `MMFF_TYPES` and `MMFF_CHARGES` (one
value per atom), and for each variant (`MMFF94`, `MMFF94S`) the energy by
kind of term (`<V>_TERMS`: bond, angle, stretch-bend, out-of-plane,
torsion, van der Waals, electrostatic), the total (`<V>_ENERGY`) and the
energy after `Minimize(maxIts=5000)` from the record's coordinates
(`<V>_OPTIMIZED`). The unit tests of `src/forcefield/mmff.zig` read the
file.

Usage: uv run scripts/gen_mmff_testdata.py > src/testdata/mmff_reference.sdf
"""

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem import rdForceFieldHelpers as ffh

MOLECULES = [
    ("ethanol", "CCO"),
    ("acetic_acid", "CC(=O)O"),
    ("acetate", "CC(=O)[O-]"),
    ("methylammonium", "C[NH3+]"),
    ("glycine_zwitterion", "[NH3+]CC(=O)[O-]"),
    ("acetamide", "CC(N)=O"),
    ("toluene", "Cc1ccccc1"),
    ("phenol", "Oc1ccccc1"),
    ("pyridine", "c1ccncc1"),
    ("pyridinium", "c1cc[nH+]cc1"),
    ("pyrrole", "c1cc[nH]c1"),
    ("imidazolium", "C[n+]1cc[nH]c1"),
    ("furan", "c1ccoc1"),
    ("thiazole", "Cc1cscn1"),
    ("tetrazole_anion", "c1nnn[n-]1"),
    ("indole", "c1ccc2[nH]ccc2c1"),
    ("guanidinium", "NC(N)=[NH2+]"),
    ("nitrobenzene", "O=[N+]([O-])c1ccccc1"),
    ("pyridine_n_oxide", "[O-][n+]1ccccc1"),
    ("acetonitrile", "CC#N"),
    ("propyne", "CC#C"),
    ("cyclopropane", "CC1CC1"),
    ("cyclobutene", "C1=CCC1C"),
    ("dimethyl_sulfoxide", "CS(C)=O"),
    ("methanesulfonamide", "CS(N)(=O)=O"),
    ("methyl_phosphate", "COP(=O)([O-])O"),
    ("trimethylsilanol", "C[Si](C)(C)O"),
    ("halides", "FC(Cl)(Br)CI"),
    ("thioanisole", "CSc1ccccc1"),
    ("enol_ether", "C=COC"),
    ("fragments", "CC(=O)[O-].[NH4+]"),
]


def main() -> None:
    RDLogger.DisableLog("rdApp.*")
    for name, smiles in MOLECULES:
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        if AllChem.EmbedMolecule(mol, randomSeed=20261124) != 0:
            raise SystemExit(f"cannot embed {name}")
        mol.SetProp("_Name", name)
        block = Chem.MolToMolBlock(mol)
        ref = Chem.MolFromMolBlock(block, removeHs=False)
        props = ffh.MMFFGetMoleculeProperties(ref)
        if props is None:
            raise SystemExit(f"no MMFF types for {name}")
        n = ref.GetNumAtoms()
        fields = [
            ("MMFF_TYPES", " ".join(str(props.GetMMFFAtomType(i)) for i in range(n))),
            (
                "MMFF_CHARGES",
                " ".join(f"{props.GetMMFFPartialCharge(i):.6f}" for i in range(n)),
            ),
        ]
        for variant in ("MMFF94", "MMFF94s"):
            terms = []
            for k in range(7):
                p = ffh.MMFFGetMoleculeProperties(ref, mmffVariant=variant)
                for x, setter in enumerate(
                    [
                        p.SetMMFFBondTerm,
                        p.SetMMFFAngleTerm,
                        p.SetMMFFStretchBendTerm,
                        p.SetMMFFOopTerm,
                        p.SetMMFFTorsionTerm,
                        p.SetMMFFVdWTerm,
                        p.SetMMFFEleTerm,
                    ]
                ):
                    setter(x == k)
                terms.append(ffh.MMFFGetMoleculeForceField(ref, p).CalcEnergy())
            p = ffh.MMFFGetMoleculeProperties(ref, mmffVariant=variant)
            energy = ffh.MMFFGetMoleculeForceField(ref, p).CalcEnergy()
            m = Chem.Mol(ref)
            p = ffh.MMFFGetMoleculeProperties(m, mmffVariant=variant)
            ff = ffh.MMFFGetMoleculeForceField(m, p)
            if ff.Minimize(maxIts=5000) != 0:
                raise SystemExit(f"{name}: {variant} minimization did not converge")
            key = variant.upper()
            fields.append((f"{key}_TERMS", " ".join(f"{t:.6f}" for t in terms)))
            fields.append((f"{key}_ENERGY", f"{energy:.6f}"))
            fields.append((f"{key}_OPTIMIZED", f"{ff.CalcEnergy():.6f}"))
        print(block, end="")
        for key, value in fields:
            print(f">  <{key}>\n{value}\n")
        print(f">  <SMILES>\n{smiles}\n\n$$$$")


if __name__ == "__main__":
    main()
