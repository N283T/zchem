#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Builds a salts-and-charges test set for `compare_standardize.py`.

From a SMILES file (the CCD) this writes, to standard output, lines
`SMILES<TAB>NAME` of four kinds:

- hand-written edge cases of the fragment chooser and the uncharger;
- molecules of the file combined with counter-ions, acids, bases and
  solvents, in varying positions (`ID_salt`);
- charged variants of molecules of the file, made by ionizing their acidic
  and basic groups, quaternizing an amine or oxidizing it to the N-oxide
  (`ID_anion`, `ID_cation`, `ID_zwit`, `ID_one`, `ID_quat`, `ID_noxide`),
  each also once with counter-ions (`..._salt`);
- molecules next to their mirror image or to themselves (`ID_mirror`,
  `ID_twice`), where the largest fragment is a tie.

The selection is pseudo-random with a fixed seed, so the same input gives
the same set. All SMILES of molecules from the file are written by RDKit:
read the set with `--smiles-dialect rdkit`.

Usage:
    uv run scripts/gen_salt_set.py FILE.smi [--every N] [--seed N] > work/salts.smi
"""

from __future__ import annotations

import argparse
import random
import sys
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

COUNTER_IONS = {
    "+": [
        "[Na+]",
        "[K+]",
        "[Li+]",
        "[NH4+]",
        "[Ca+2]",
        "[Mg+2]",
        "[Zn+2]",
        "[Fe+3]",
        "[Ag+]",
        "C[N+](C)(C)C",
        "CCCC[N+](CCCC)(CCCC)CCCC",
        "C[N+](C)(C)CCO",
        "CC[NH+](CC)CC",
        "[NH3+]C(CO)(CO)CO",
        "C[NH2+]C[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO",
        "c1cc[nH+]cc1",
        "[NH3+]CCCC[C@H]([NH3+])C(=O)[O-]",
    ],
    "-": [
        "[Cl-]",
        "[Br-]",
        "[I-]",
        "[F-]",
        "[OH-]",
        "CC(=O)[O-]",
        "[O-]C(=O)C(F)(F)F",
        "CS(=O)(=O)[O-]",
        "Cc1ccc(cc1)S(=O)(=O)[O-]",
        "[O-]S(=O)(=O)[O-]",
        "OS(=O)(=O)[O-]",
        "OP(=O)(O)[O-]",
        "[O-]P(=O)([O-])[O-]",
        "[O-][N+](=O)[O-]",
        "[O-][Cl+3]([O-])([O-])[O-]",
        "F[P-](F)(F)(F)(F)F",
        "F[B-](F)(F)F",
        "[O-]C(=O)/C=C/C(=O)[O-]",
        "[O-]C(=O)/C=C\\C(=O)O",
        "O[C@H]([C@@H](O)C(=O)[O-])C(=O)[O-]",
        "OC(CC(=O)[O-])(CC(=O)[O-])C(=O)[O-]",
        "[O-]C(=O)c1ccccc1O",
        "[O-]C([O-])=O",
        "OC([O-])=O",
        "N#C[S-]",
        "[N-]=[N+]=[N-]",
    ],
    "0": [
        "Cl",
        "Br",
        "O",
        "O.O",
        "CO",
        "CCO",
        "CC(=O)O",
        "OC(=O)C(F)(F)F",
        "CS(=O)(=O)O",
        "OS(=O)(=O)O",
        "OP(=O)(O)O",
        "O[N+](=O)[O-]",
        "OC(=O)/C=C/C(=O)O",
        "O[C@H]([C@@H](O)C(=O)O)C(=O)O",
        "OC(=O)C(=O)O",
        "N",
        "CCN(CC)CC",
        "C1CCOC1",
        "CS(C)=O",
        "ClCCl",
        "[Na+].[Cl-]",
        "[Pt]",
        "[2H]O[2H]",
    ],
}

# Hand-written cases: the uncharger's rules one by one, and fragment ties.
EDGE_CASES = [
    "CC(=O)[O-]",
    "C[NH3+]",
    "[NH3+]CC(=O)[O-]",
    "C[N+](C)(C)CC(=O)[O-]",
    "C[N+](C)(C)CC(C(=O)[O-])CCC(=O)[O-]",
    "C[N+](C)(C)CC(C(=O)[O-])C[N+](C)(C)C",
    "C[N+](C)(C)C(C(=O)[O-])CCC(=O)[O-].[Na+]",
    "[O-][N+](=O)[O-]",
    "C[N+](=O)[O-]",
    "C[N+](C)(C)[O-]",
    "c1cc[nH+]cc1",
    "c1cc[n-]c1",
    "c1ccc[cH-]1",
    "c1ccc[cH+]cc1",
    "[BH4-]",
    "F[B-](F)(F)F",
    "[Na+].[Cl-]",
    "[Cl-]",
    "[O-2]",
    "[S-2]",
    "[OH-]",
    "[OH3+]",
    "C[CH+]C",
    "C[O+](C)C",
    "[O-]S(=O)(=O)[O-]",
    "OP(=O)([O-])[O-]",
    "[O-]Cl(=O)(=O)=O",
    "[O-][Cl+3]([O-])([O-])[O-]",
    "c1nn[n-]n1",
    "C[S+](C)[O-]",
    "[NH3+]CC[O-]",
    "CC[O-].[NH4+]",
    "C[N@H+](CC)C(C)C",
    "[Fe+2]",
    "[Fe+3].[O-]C(=O)C",
    "C[C-]=O",
    "[CH3-]",
    "[NH2-]",
    "C[n+]1ccccc1.[O-]C(=O)CC(=O)[O-]",
    "[O-]c1ccccc1[N+](C)(C)C",
    "[NH4+].[NH4+].[O-]C(=O)CCC(=O)[O-]",
    "[Ca+2].CC(=O)[O-].CC(=O)[O-]",
    "[H+]",
    "[H-]",
    "[2H+]",
    "C[N-]C",
    "C[Si-](C)(C)(C)C",
    "C[P+](C)(C)C",
    "C[PH+](C)C",
    "[AlH4-]",
    "C[Al-](C)(C)C",
    "C[NH2+][O-]",
    "C[NH+]([O-])[O-]",
    "F[P-](F)(F)(F)(F)F",
    "Cl[I-]Cl",
    "F[Sb-](F)(F)(F)(F)F",
    "F[As-](F)(F)(F)(F)F",
    "[I-]",
    "I[I-]I",
    "[N-]=[N+]=[N-]",
    "C[N+]#[C-]",
    "[C-]#[O+]",
    "Cl[Pt-2](Cl)(Cl)Cl",
    "N#[C-]",
    "C[P@H+](CC)c1ccccc1",
    "[NH3+][C@@H](C)C(=O)[O-]",
    "[O-]C(=O)/C=C/C(=O)[O-]",
    "[O-]C(=O)/C=C\\C[NH+]1CCC[C@H]1C",
    "C[C@H-]CC",
    "OC(=O)C(F)(F)F.CCN",
    "[O-]P(=O)(O)OP(=O)(O)O.C[NH3+]",
    "CCO.COC",
    "COC.CCO",
    "[Fe+2].[Fe+3]",
    "C[C@H](N)O.C[C@@H](N)O",
    "C[C@@H](N)O.C[C@H](N)O",
    "[Br-].[NH4+]",
    "[Cl-].[Br-]",
    "C.[13CH4]",
    "CCCC.[Pt]",
    "O=S(=O)(O)O.C",
    "O.O=S(=O)(O)O",
    "[Na+].CC(=O)[O-].O.[13CH4].[NH4+:7]",
    "Cl.F/C=C/C[C@@H]1CCCN1",
    "[C@@H]12CCCN1.O1CC1.C2/C=C/F",
    "F/C=C\\C[C@]1(C)CC[C@@H](O)C1.OC(=O)C(F)(F)F",
    "[2H][C@](F)(Cl)Br.[2H]O[2H]",
    "[Cl-].C[N@+]1(CC)CC[C@H](F)C1",
    "[13CH3][C@H](N)C(=O)O",
    "[2H][C@H](C)F",
    "C[C@H]([13CH3])O",
    "[CH3:1][C@H](N)C(=O)[OH:2]",
    "[H:3]C",
    "[CH3:4][C@H]([CH3:5])O",
    "[H]/C(C)=C/F",
    "C[S@+]([O-])CC",
    "[O-][n+]1ccccc1",
    "C[N+](C)(C)CCOP(=O)([O-])OCC",
    "[NH3+]CCOP(=O)([O-])OCC",
    "[O-]S(=O)(=O)c1ccccc1[N+](C)(C)C",
    "[O-]C(=O)c1cc[n+](C)cc1",
    "[Na+].[Na+].[O-]C(=O)CCC(=O)[O-]",
    "[Mg+2].[O-]C(=O)CCC(=O)[O-]",
    "[K+].[O-]c1ccccc1",
    "CC(=O)[O-].CC(=O)[O-].[Cu+2]",
    "Cl[Cu-](Cl)Cl",
    "[Co+3]",
    "N.N.N.N.N.N.[Co+3].[Cl-].[Cl-].[Cl-]",
    "C[Hg+]",
    "C[Hg+].[Cl-]",
    "[NH3+]O",
    "[NH3+]N",
    "[O-]O",
    "C[S-]",
    "[SH-]",
    "C[Se-]",
    "CC#[C-]",
    "[O-]B(O)O",
    "O=C1NS(=O)(=O)c2ccccc12.[Na+]",
    "O=C1[N-]S(=O)(=O)c2ccccc12.[Na+]",
    "[O-]c1nc[nH]c(=O)c1",
    "C[n+]1ccn(C)c1",
    "C[n+]1cc[nH]c1",
    "c1c[nH+]c[nH]1",
    "NC(=[NH2+])N",
    "NC(N)=[NH2+].[Cl-]",
    "[NH2+]=C(N)c1ccccc1",
    "C[N+](C)=CC",
    "C[N+](C)=C[O-]",
    "[O-]c1cccc[n+]1C",
    "CC(=O)[N-]S(C)(=O)=O",
    "c1ccc2[n-]ccc2c1",
    "[O-]C(=O)C[N+]1(C)CCCC1",
    "[O-]C(=O)CC[S+](C)C",
    "C[S+](C)C",
    "[I-].C[S+](C)C",
    "[O-][Br+2]([O-])[O-]",
    "[O-][I+2]([O-])[O-]",
    "[O-][Cl+][O-]",
    "O=[Cl+2]([O-])[O-]",
    "[O-][Cl+2]([O-])O",
]

ACIDS = [
    ("[CX3](=O)[OX2H1]", 2),
    ("[SX4](=O)(=O)[OX2H1]", 3),
    ("[PX4](=O)[OX2H1]", 2),
    ("c[OX2H1]", 1),
    ("[#6][SX2H1]", 1),
    ("[nH]1nnnc1", 0),
    ("[CX4][OX2H1]", 1),
]
BASES = [
    ("[NX3;!$(N[C,S,P]=[O,S,N]);!$(N-a);!$(N-[O,N,S]);!$(N-C=C);!$(N#*)]([#6])", 0),
    ("[nX2;r6]", 0),
    ("[nX2;r5]", 0),
]
TERTIARY_AMINE = "[NX3;H0;!$(N[C,S,P]=[O,S,N]);!$(N-a);!$(N-[O,N,S]);!$(N-C=C);!r3]([#6])([#6])[#6]"


def compile_sites(table: list[tuple[str, int]]) -> list[tuple[Chem.Mol, int]]:
    return [(Chem.MolFromSmarts(smarts), pos) for smarts, pos in table]


ACID_QUERIES = compile_sites(ACIDS)
BASE_QUERIES = compile_sites(BASES)
AMINE_QUERY = Chem.MolFromSmarts(TERTIARY_AMINE)


def sites(mol: Chem.Mol, queries: list[tuple[Chem.Mol, int]]) -> list[int]:
    found: list[int] = []
    for query, pos in queries:
        for match in mol.GetSubstructMatches(query):
            atom = mol.GetAtomWithIdx(match[pos])
            if atom.GetFormalCharge() == 0 and match[pos] not in found:
                found.append(match[pos])
    return found


def ionize(mol: Chem.Mol, acids: list[int], bases: list[int]) -> str | None:
    """SMILES of `mol` with the acids deprotonated and the bases protonated."""
    rw = Chem.RWMol(mol)
    for idx, delta in [(i, -1) for i in acids] + [(i, 1) for i in bases]:
        atom = rw.GetAtomWithIdx(idx)
        hs = atom.GetTotalNumHs() + delta
        if hs < 0:
            return None
        atom.SetFormalCharge(atom.GetFormalCharge() + delta)
        atom.SetNumExplicitHs(hs)
        atom.SetNoImplicit(True)
    return finish(rw)


def substitute(mol: Chem.Mol, nitrogen: int, atomic_num: int, charge: int, acids: list[int]) -> str | None:
    """SMILES with a methyl group (quaternary N) or an oxide (N-oxide) added."""
    rw = Chem.RWMol(mol)
    new = Chem.Atom(atomic_num)
    new.SetFormalCharge(charge)
    idx = rw.AddAtom(new)
    rw.AddBond(nitrogen, idx, Chem.BondType.SINGLE)
    rw.GetAtomWithIdx(nitrogen).SetFormalCharge(1)
    for a in acids:
        atom = rw.GetAtomWithIdx(a)
        atom.SetNumExplicitHs(atom.GetTotalNumHs() - 1)
        atom.SetNoImplicit(True)
        atom.SetFormalCharge(-1)
    return finish(rw)


def finish(rw: Chem.RWMol) -> str | None:
    try:
        Chem.SanitizeMol(rw)
    except Exception:  # noqa: BLE001 - an ionization that does not work out
        return None
    smiles = Chem.MolToSmiles(rw)
    return smiles if Chem.MolFromSmiles(smiles) is not None else None


def with_ions(rng: random.Random, smiles: str, charge: int) -> str:
    """`smiles` among one to three other species, counter-ions first."""
    others: list[str] = []
    if charge > 0:
        others.append(rng.choice(COUNTER_IONS["-"]))
    elif charge < 0:
        others.append(rng.choice(COUNTER_IONS["+"]))
    for _ in range(rng.choice((0, 0, 1, 1, 2))):
        others.append(rng.choice(COUNTER_IONS[rng.choice("+-00")]))
    if not others:
        others.append(rng.choice(COUNTER_IONS["0"]))
    parts = [smiles]
    for other in others:
        parts.insert(rng.randrange(len(parts) + 1), other)
    return ".".join(parts)


def mirror(mol: Chem.Mol) -> str | None:
    centres = [a for a in mol.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
    if not centres:
        return None
    other = Chem.Mol(mol)
    for a in other.GetAtoms():
        if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            a.InvertChirality()
    return Chem.MolToSmiles(other)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--every", type=int, default=6, help="use every Nth molecule of the file")
    ap.add_argument("--seed", type=int, default=7)
    args = ap.parse_args()
    rng = random.Random(args.seed)
    out = sys.stdout

    for i, smiles in enumerate(EDGE_CASES):
        out.write(f"{smiles}\tedge{i}\n")
    for sign, ions in COUNTER_IONS.items():
        for i, smiles in enumerate(ions):
            out.write(f"{smiles}\tion{sign}{i}\n")

    with args.file.open() as fh:
        for n, line in enumerate(fh):
            parts = line.split()
            if not parts or n % args.every:
                continue
            smiles, name = parts[0], parts[1] if len(parts) > 1 else str(n)
            mol = Chem.MolFromSmiles(smiles)
            if mol is None or mol.GetNumAtoms() == 0:
                continue
            # RDKit's spelling throughout, so that the whole file is read in
            # one dialect (`--smiles-dialect rdkit`).
            smiles = Chem.MolToSmiles(mol)
            charge = Chem.GetFormalCharge(mol)
            out.write(f"{with_ions(rng, smiles, charge)}\t{name}_salt\n")

            acids = sites(mol, ACID_QUERIES)
            bases = sites(mol, BASE_QUERIES)
            variants: list[tuple[str, str | None, int]] = []
            if acids:
                variants.append(("anion", ionize(mol, acids, []), charge - len(acids)))
            if bases:
                variants.append(("cation", ionize(mol, [], bases), charge + len(bases)))
            if acids and bases:
                variants.append(
                    (
                        "zwit",
                        ionize(mol, acids, bases),
                        charge - len(acids) + len(bases),
                    )
                )
            if len(acids) + len(bases) > 1:
                pick = rng.randrange(len(acids) + len(bases))
                one_acid = acids[pick : pick + 1]
                one_base = bases[pick - len(acids) : pick - len(acids) + 1] if pick >= len(acids) else []
                variants.append(
                    (
                        "one",
                        ionize(mol, one_acid, one_base),
                        charge - len(one_acid) + len(one_base),
                    )
                )
            amines = [m[0] for m in mol.GetSubstructMatches(AMINE_QUERY)]
            if amines:
                nitrogen = rng.choice(amines)
                variants.append(
                    (
                        "quat",
                        substitute(mol, nitrogen, 6, 0, acids),
                        charge + 1 - len(acids),
                    )
                )
                variants.append(("noxide", substitute(mol, nitrogen, 8, -1, []), charge))
            for kind, variant, variant_charge in variants:
                if variant is None:
                    continue
                out.write(f"{variant}\t{name}_{kind}\n")
                if rng.random() < 0.5:
                    out.write(f"{with_ions(rng, variant, variant_charge)}\t{name}_{kind}_salt\n")

            if n % (args.every * 8) == 0:
                other = mirror(mol)
                if other is not None:
                    pair = [smiles, other]
                    rng.shuffle(pair)
                    out.write(f"{'.'.join(pair)}\t{name}_mirror\n")
                out.write(f"{smiles}.{smiles}\t{name}_twice\n")


if __name__ == "__main__":
    main()
