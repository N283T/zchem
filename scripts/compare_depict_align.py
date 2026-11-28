#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit", "numpy"]
# ///
"""Test of depictions that follow a scaffold (`zchem depict --align-to`).

The molecules of the input file are grouped by Murcko scaffold (zchem's own,
`zchem scaffold`); groups of at least `--min-group` molecules with a
scaffold of at least `--min-atoms` heavy atoms are kept, at most `--groups`
of them. For each group zchem draws the scaffold on its own (the reference)
and then every member with `--align-to SCAFFOLD`, as Mol blocks. Counted
per molecule:

  members      molecules tested
  no_match     RDKit does not find the scaffold in the block (the toolkits
               perceive aromaticity differently; not tested further)
  rd_fail      RDKit cannot read the block
  core         RDKit finds the scaffold in the block, but no match of it
               has every atom at the coordinates of the reference (1e-6;
               both are written through the same Mol block format, so equal
               coordinates give equal numbers)
  inchi        RDKit reads the block to a molecule whose InChI differs from
               the InChI of the input SMILES
    ..stereo   of those, the ones that differ in the stereo layers only
  inchi_cage   not counted in `inchi`: the InChI is that of the SMILES
               without the marks on the bridgeheads of an achiral cage,
               which zchem drops ("Cage bridgeheads" in
               docs/rdkit-differences.md; `compare_rdkit.cage_variants`)
  close_atoms  two atoms closer than 0.3 bond lengths, in the aligned
               drawing; `close_default` is the same count for the default
               drawing of the same molecules, for comparison
  straight     with `--straighten` on the reference, the fraction of
               scaffold bonds of all references that lie on a multiple of
               30 degrees

Usage:
    uv run scripts/compare_depict_align.py FILE.smi [--limit N] [--zchem PATH]
                                           [--groups N] [--min-group N]
                                           [--min-atoms N] [--out DIR]
"""

from __future__ import annotations

import argparse
import math
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger

from compare_rdkit import cage_variants

RDLogger.DisableLog("rdApp.*")


def run(zchem: str, args: list[str], lines: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run(
        [zchem, *args],
        input="\n".join(lines) + "\n",
        capture_output=True,
        text=True,
    )


def blocks(sdf: str) -> list[str]:
    return [b for b in sdf.split("$$$$\n") if b.strip()]


def coords(block: str):
    mol = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
    if mol is None:
        return None, None
    return mol, mol.GetConformer().GetPositions()


def inchi_of(mol) -> str | None:
    try:
        from rdkit.Chem import inchi

        return inchi.MolToInchi(mol)
    except Exception:
        return None


def close_atoms(pos: np.ndarray, bond: float = 1.5) -> bool:
    d = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=2)
    np.fill_diagonal(d, 1e9)
    return bool((d < 0.3 * bond).any())


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("smiles")
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--limit", type=int, default=0, help="read only the first N molecules")
    ap.add_argument("--groups", type=int, default=150)
    ap.add_argument("--min-group", type=int, default=3)
    ap.add_argument("--max-group", type=int, default=8)
    ap.add_argument("--min-atoms", type=int, default=6)
    ap.add_argument("--out", default="work/depict_align")
    args = ap.parse_args()

    lines = [l.rstrip("\n") for l in open(args.smiles) if l.strip()]
    if args.limit:
        lines = lines[: args.limit]
    smiles = [l.split()[0] for l in lines]

    # Scaffolds, in the order of the input.
    proc = run(args.zchem, ["scaffold"], smiles)
    scaffolds = [l.split("\t")[0] for l in proc.stdout.splitlines()]
    if len(scaffolds) != len(smiles):
        print(
            f"scaffold gave {len(scaffolds)} lines for {len(smiles)} molecules",
            file=sys.stderr,
        )
        return 1
    groups: dict[str, list[int]] = defaultdict(list)
    for i, sc in enumerate(scaffolds):
        if sc and "." not in sc and Chem.MolFromSmiles(sc) is not None:
            if Chem.MolFromSmiles(sc).GetNumAtoms() >= args.min_atoms:
                groups[sc].append(i)
    chosen = [(sc, idx[: args.max_group]) for sc, idx in groups.items() if len(idx) >= args.min_group]
    chosen.sort(key=lambda t: (-len(groups[t[0]]), t[0]))
    chosen = chosen[: args.groups]

    count = Counter()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rows = {k: [] for k in ("no_match", "rd_fail", "core", "inchi", "inchi_cage", "close_atoms")}
    straight_total = straight_ok = 0
    for sc, idx in chosen:
        ref_mol_rd = Chem.MolFromSmiles(sc)
        # The reference: the scaffold drawn on its own.
        ref = run(args.zchem, ["depict", "--molfile"], [sc])
        ref_blocks = blocks(ref.stdout)
        if len(ref_blocks) != 1:
            print(f"cannot draw scaffold {sc}", file=sys.stderr)
            continue
        _, ref_pos = coords(ref_blocks[0])

        # Orientation: bonds of straightened references.
        st = run(args.zchem, ["depict", "--molfile", "--straighten"], [sc])
        sm, sp = coords(blocks(st.stdout)[0])
        for b in sm.GetBonds():
            v = sp[b.GetEndAtomIdx()] - sp[b.GetBeginAtomIdx()]
            k = math.atan2(v[1], v[0]) / (math.pi / 6)
            straight_total += 1
            straight_ok += abs(k - round(k)) < 1e-3

        member_lines = [f"{smiles[i]}\t{i}" for i in idx]
        aligned = run(args.zchem, ["depict", "--molfile", "--align-to", sc], member_lines)
        default = run(args.zchem, ["depict", "--molfile"], member_lines)
        a_blocks = blocks(aligned.stdout)
        d_blocks = blocks(default.stdout)
        if len(a_blocks) != len(idx) or len(d_blocks) != len(idx):
            print(
                f"{sc}: {len(a_blocks)} / {len(d_blocks)} blocks for {len(idx)} molecules",
                file=sys.stderr,
            )
            continue
        for i, a_block, d_block in zip(idx, a_blocks, d_blocks):
            count["members"] += 1
            dm, dpos = coords(d_block)
            if dpos is not None and close_atoms(dpos):
                count["close_default"] += 1
            mol, pos = coords(a_block)
            if mol is None:
                count["rd_fail"] += 1
                rows["rd_fail"].append(f"{i}\t{smiles[i]}")
                continue
            if close_atoms(pos):
                count["close_atoms"] += 1
                rows["close_atoms"].append(f"{i}\t{smiles[i]}\t{sc}")
            # Does the drawing show the scaffold at the reference?
            try:
                Chem.SanitizeMol(mol)
            except Exception:
                count["rd_fail"] += 1
                rows["rd_fail"].append(f"{i}\t{smiles[i]}")
                continue
            matches = mol.GetSubstructMatches(ref_mol_rd, uniquify=False, maxMatches=2000, useChirality=False)
            if not matches:
                count["no_match"] += 1
                rows["no_match"].append(f"{i}\t{smiles[i]}\t{sc}")
                continue
            ok = False
            for m in matches:
                if all(np.abs(pos[a] - ref_pos[q]).max() < 1e-6 for q, a in enumerate(m)):
                    ok = True
                    break
            if not ok:
                # Not drawn on the reference: zchem found no match either?
                count["core"] += 1
                rows["core"].append(f"{i}\t{smiles[i]}\t{sc}")
            # Round trip of the molecule.
            ref_inchi = None
            from_smiles = Chem.MolFromSmiles(smiles[i])
            if from_smiles is not None:
                ref_inchi = inchi_of(from_smiles)
            got = inchi_of(mol)
            cage = (
                ref_inchi is not None
                and got != ref_inchi
                and got is not None
                and any(inchi_of(v) == got for v in cage_variants(from_smiles))
            )
            if cage:
                count["inchi_cage"] += 1
                rows["inchi_cage"].append(f"{i}\t{smiles[i]}\t{got}")
            elif ref_inchi is not None and got != ref_inchi:
                count["inchi"] += 1
                rows["inchi"].append(f"{i}\t{smiles[i]}\t{got}")
                a = ref_inchi.split("/")
                b = (got or "").split("/")
                if [x for x in a if x[:1] not in "tmsb"] == [x for x in b if x[:1] not in "tmsb"]:
                    count["inchi_stereo"] += 1

    for k, v in rows.items():
        (out / f"{k}.tsv").write_text("\n".join(v) + ("\n" if v else ""))
    print(f"groups        {len(chosen)}")
    for k in (
        "members",
        "no_match",
        "rd_fail",
        "core",
        "inchi",
        "inchi_stereo",
        "inchi_cage",
        "close_atoms",
        "close_default",
    ):
        print(f"{k:<13} {count[k]}")
    if straight_total:
        print(f"straight      {straight_ok}/{straight_total} scaffold bonds on a multiple of 30 degrees")
    return 0


if __name__ == "__main__":
    sys.exit(main())
