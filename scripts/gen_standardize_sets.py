#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Builds the metal and tautomer test sets for `compare_standardize.py`.

From a SMILES file (the CCD) this writes, to standard output, lines
`SMILES<TAB>NAME`:

- `--set metal`: every molecule with an atom of a metal that RDKit's
  `MetalDisconnector` knows (alkali, alkaline earth and transition metals,
  Al, Ga, In, Sn, Tl, Pb, Bi), as it is in the file.
- `--set stereo`: every `--every`-th molecule with stereocentres, with
  enhanced stereo groups added (see `write_stereo_variants`).
- `--set tautomer`: molecules with a group that has tautomers (amide or
  imidic acid, ketone or enol, an NH in an aromatic ring, guanidine or
  amidine, nitroso or oxime, hydroxy-heteroaromatic), each as it is in the
  file (`ID`) and as up to `--variants` other tautomers RDKit enumerates for
  it (`ID_t1`, ...), so that the canonical tautomer is reached from
  several starting points. Molecules are limited to `--max-atoms` heavy
  atoms, since enumeration grows quickly with size.

The selection is pseudo-random with a fixed seed, so the same input gives
the same set. The variants are written by RDKit: read the set with
`--smiles-dialect rdkit`.

Usage:
    uv run scripts/gen_standardize_sets.py FILE.smi --set metal > work/metals.smi
    uv run scripts/gen_standardize_sets.py FILE.smi --set tautomer [--every N] > work/tautomers.smi
"""

from __future__ import annotations

import argparse
import random
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

METALS = {
    "Li",
    "Na",
    "K",
    "Rb",
    "Cs",
    "Fr",
    "Be",
    "Mg",
    "Ca",
    "Sr",
    "Ba",
    "Ra",
    "Sc",
    "Ti",
    "V",
    "Cr",
    "Mn",
    "Fe",
    "Co",
    "Ni",
    "Cu",
    "Zn",
    "Al",
    "Ga",
    "Y",
    "Zr",
    "Nb",
    "Mo",
    "Tc",
    "Ru",
    "Rh",
    "Pd",
    "Ag",
    "Cd",
    "In",
    "Sn",
    "Hf",
    "Ta",
    "W",
    "Re",
    "Os",
    "Ir",
    "Pt",
    "Au",
    "Hg",
    "Tl",
    "Pb",
    "Bi",
}

TAUTOMER_GROUPS = [
    Chem.MolFromSmarts(s)
    for s in (
        "[CX3](=O)[NX3;H1,H2]",  # amide
        "[CX3](O)=[NX2]",  # imidic acid
        "[CX4;!H0][CX3]=[OX1]",  # ketone with an alpha hydrogen
        "[OX2H][CX3]=[CX3]",  # enol
        "[nH]",  # NH in an aromatic ring
        "[NX3][CX3](=[NX2])[NX3]",  # guanidine
        "[NX3;!H0][CX3]=[NX2]",  # amidine
        "[CX4;!H0][NX2]=O",  # nitroso
        "[CX3]=[NX2][OH]",  # oxime
        "[OH]c(:n)",  # hydroxy next to a ring nitrogen
        "O=c[nH]",  # lactam
    )
]


def read(path: Path) -> list[tuple[str, str]]:
    out = []
    with path.open() as fh:
        for n, line in enumerate(fh):
            parts = line.split()
            if parts:
                out.append((parts[0], parts[1] if len(parts) > 1 else str(n + 1)))
    return out


COUNTER_IONS = ["[Na+]", "[Cl-]", "O", "CC(=O)O", "[K+].[K+]"]


def write_stereo_variants(mol: Chem.Mol, name: str, rng: random.Random) -> None:
    """The molecule with enhanced stereo groups over its centres, written by
    RDKit as CXSMILES: all centres in one AND group (`ID_and`), each in an
    OR group of its own (`ID_or`), the first absolute and the rest in one
    AND group next to a counter-ion or solvent (`ID_mix`)."""
    centres = [a.GetIdx() for a in mol.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
    if not centres:
        return
    smiles = Chem.MolToSmiles(mol)
    order = list(mol.GetPropsAsDict(True, True)["_smilesAtomOutputOrder"])
    pos = [order.index(c) for c in centres]
    print(f"{smiles} |&1:{','.join(map(str, pos))}|\t{name}_and")
    print(f"{smiles} |{','.join(f'o{k + 1}:{p}' for k, p in enumerate(pos))}|\t{name}_or")
    groups = [f"a:{pos[0]}"]
    if len(pos) > 1:
        groups.append(f"&1:{','.join(map(str, pos[1:]))}")
    print(f"{smiles}.{rng.choice(COUNTER_IONS)} |{','.join(groups)}|\t{name}_mix")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--set", choices=("metal", "tautomer", "stereo"), required=True)
    ap.add_argument(
        "--every",
        type=int,
        default=4,
        help="tautomer set: keep every N-th molecule that qualifies",
    )
    ap.add_argument(
        "--variants",
        type=int,
        default=2,
        help="tautomer set: other tautomers per molecule",
    )
    ap.add_argument("--max-atoms", type=int, default=40)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    rng = random.Random(args.seed)
    enumerator = rdMolStandardize.TautomerEnumerator()
    enumerator.SetMaxTautomers(200)

    qualified = 0
    for smiles, name in read(args.file):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        if args.set == "metal":
            if any(a.GetSymbol() in METALS for a in mol.GetAtoms()):
                print(f"{smiles}\t{name}")
            continue
        if args.set == "stereo":
            qualified += 1
            if qualified % args.every == 0:
                write_stereo_variants(mol, name, rng)
            continue
        if mol.GetNumAtoms() > args.max_atoms or not any(mol.HasSubstructMatch(q) for q in TAUTOMER_GROUPS):
            continue
        qualified += 1
        if qualified % args.every:
            continue
        print(f"{smiles}\t{name}")
        result = enumerator.Enumerate(mol)
        if result.status != rdMolStandardize.TautomerEnumeratorStatus.Completed:
            continue
        own = Chem.MolToSmiles(mol)
        others = sorted({Chem.MolToSmiles(t) for t in result} - {own})
        for k, other in enumerate(rng.sample(others, min(args.variants, len(others))), 1):
            print(f"{other}\t{name}_t{k}")


if __name__ == "__main__":
    main()
