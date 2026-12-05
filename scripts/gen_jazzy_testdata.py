#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10,<3.13"
# dependencies = ["jazzy==0.1.3", "kallisto==1.0.10"]
# ///
"""Generates src/testdata/jazzy_reference.sdf: conformers with the values
Jazzy computes on them, for the unit test of src/jazzy.zig.

Usage:
    uv run scripts/gen_jazzy_testdata.py > src/testdata/jazzy_reference.sdf

Each molecule is embedded as Jazzy does (RDKit's ETDG, seed 11) and its
coordinates rounded to the four decimals of the Mol block, so that Jazzy
computes on what the file has. Data fields: the molecular vector (`sdc`, `sdx`, `sa`, `dga`, `dgp`,
`dgi`, `dgtot`) and `atoms`, one line per atom with `eeq alp num_lp sdc sdx
sa` and RDKit's hybridization number (0 for the hydrogens RDKit added).
"""

from __future__ import annotations

import sys

from jazzy.api import config
from jazzy.config import ROUNDING_DIGITS
from jazzy.core import (
    calculate_delta_apolar,
    calculate_delta_interaction,
    calculate_delta_polar,
    calculate_polar_strength_map,
    get_charges_from_kallisto_molecule,
    get_covalent_atom_idxs,
    kallisto_molecule_from_rdkit_molecule,
    rdkit_molecule_from_smiles,
)
from jazzy.helpers import sum_atomic_map
from rdkit import Chem
from rdkit.Geometry import Point3D

MOLECULES = [
    ("water", "O"),
    ("methanol", "CO"),
    ("acetic acid", "CC(=O)O"),
    ("acetamide", "CC(N)=O"),
    ("paracetamol", "CC(=O)Nc1ccc(O)cc1"),
    ("pyridine", "c1ccncc1"),
    ("pyrrole", "c1cc[nH]c1"),
    ("furan", "c1ccoc1"),
    ("thiophene", "c1ccsc1"),
    ("imidazole", "c1c[nH]cn1"),
    ("nitrobenzene", "O=[N+]([O-])c1ccccc1"),
    ("dimethyl sulfoxide", "CS(C)=O"),
    ("dimethyl sulfone", "CS(C)(=O)=O"),
    ("acetonitrile", "CC#N"),
    ("propyne", "CC#C"),
    ("oxirane", "C1CO1"),
    ("oxetane", "C1COC1"),
    ("cubane", "C12C3C4C1C5C2C3C45"),
    ("chloroform", "ClC(Cl)Cl"),
    ("trifluoroethanol", "OCC(F)(F)F"),
    ("caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
    ("glycine zwitterion", "[NH3+]CC(=O)[O-]"),
    ("trimethyl phosphate", "COP(=O)(OC)OC"),
    ("carbon dioxide", "O=C=O"),
    ("hydrogen", "[H][H]"),
    ("aspirin", "CC(=O)Oc1ccccc1C(=O)O"),
    ("morpholine", "C1COCCN1"),
    ("urea", "NC(N)=O"),
    ("bromobenzene", "Brc1ccccc1"),
    ("iodomethane", "CI"),
    ("ethanethiol", "CCS"),
    ("1,3-dioxetane", "C1OCO1"),
]


def main() -> int:
    for name, smiles in MOLECULES:
        embedded = rdkit_molecule_from_smiles(smiles)
        if embedded is None:
            raise SystemExit(f"cannot embed {name}")
        embedded.SetProp("_Name", name)
        conformer = embedded.GetConformer()
        for k in range(embedded.GetNumAtoms()):
            at = conformer.GetAtomPosition(k)
            conformer.SetAtomPosition(k, Point3D(round(at.x, 4), round(at.y, 4), round(at.z, 4)))
        block = Chem.MolToMolBlock(embedded)
        mol = embedded
        kallisto_mol = kallisto_molecule_from_rdkit_molecule(mol)
        nbrs = get_covalent_atom_idxs(mol)
        charges = get_charges_from_kallisto_molecule(kallisto_mol, 0)
        atomic_map = calculate_polar_strength_map(mol, kallisto_mol, nbrs, charges)
        fields = dict(sum_atomic_map(atomic_map))
        dga = calculate_delta_apolar(mol, atomic_map, config.g0, config.gs, config.gr, config.gpi1, config.gpi2)
        dgp = calculate_delta_polar(atomic_map, nbrs, config.gd, config.ga, config.expd, config.expa)
        dgi = calculate_delta_interaction(mol, atomic_map, nbrs, config.gi, config.expa, config.f)
        fields["dga"] = round(dga, ROUNDING_DIGITS)
        fields["dgp"] = round(dgp, ROUNDING_DIGITS)
        fields["dgi"] = round(dgi, ROUNDING_DIGITS)
        fields["dgtot"] = round(dga + dgp + dgi, ROUNDING_DIGITS)
        atoms = "\n".join(
            f"{a['eeq']!r} {a['alp']!r} {a['num_lp']} {a['sdc']!r} {a['sdx']!r} {a['sa']!r} "
            f"{int(mol.GetAtomWithIdx(i).GetHybridization())}"
            for i, a in atomic_map.items()
        )
        sys.stdout.write(block)
        for key, value in fields.items():
            sys.stdout.write(f">  <{key}>\n{value!r}\n\n")
        sys.stdout.write(f">  <atoms>\n{atoms}\n\n$$$$\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
