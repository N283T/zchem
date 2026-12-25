#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of zchem's Gaussian shape overlay (`zchem shape-align`)
against RDKit's `rdShapeAlign` (`ScoreMol`, `AlignMol`).

Usage:
    uv run scripts/compare_gaussian_shape.py [FILE.smi] [--sample N]
        [--zchem PATH] [--out DIR] [--tol TOL]
"""

from __future__ import annotations

import argparse
import random
import subprocess
import sys
import tempfile
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdShapeAlign

DEFAULT_SMILES = [
    "Cc1ccccc1O",
    "Cc1ccccc1N",
    "CC(=O)Oc1ccccc1C(=O)O",
    "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
    "COc1ccc2[nH]c(S(=O)Cc3ncc(C)c(OC)c3C)nc2c1",
    "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    "CC(=O)Nc1ccc(O)cc1",
    "c1ccc2c(c1)ccc1ccccc12",
    "CC(N)C(=O)O",
    "O=C(O)c1ccccc1O",
    "Clc1ccc(C(c2ccc(Cl)cc2)C(Cl)(Cl)Cl)cc1",
    "Fc1ccc(C(=O)CCCN2CCC(O)(c3ccc(Cl)cc3)CC2)cc1",
    "Cc1ccc(S(=O)(=O)N)cc1",
    "COc1ccc(CCN)cc1OC",
    "O=C1NC(=O)c2ccccc21",
    "c1ccncc1",
    "c1ccc(-c2ccccc2)cc1",
    "CC(C)(C)c1ccc(O)cc1",
    "CCOC(=O)c1ccc(N)cc1",
    "CC1CCC(C(C)C)C(O)C1",
]

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}


def choose_smiles(path: Path | None, sample: int, seed: int) -> list[str]:
    if path is None:
        return DEFAULT_SMILES[:sample]
    lines = [ln.split() for ln in path.read_text().splitlines() if ln.strip()]
    random.Random(seed).shuffle(lines)
    chosen: list[str] = []
    for f in lines:
        if len(chosen) >= sample:
            break
        if "." in f[0]:
            continue
        m = Chem.MolFromSmiles(f[0])
        if m is None:
            continue
        heavy = m.GetNumHeavyAtoms()
        if heavy < 4 or heavy > 35:
            continue
        if any(a.GetAtomicNum() not in ORGANIC for a in m.GetAtoms()):
            continue
        if any(a.GetNumRadicalElectrons() for a in m.GetAtoms()):
            continue
        chosen.append(f[0])
    return chosen


def single(mol: Chem.Mol, cid: int) -> Chem.Mol:
    out = Chem.Mol(mol)
    conf = Chem.Conformer(mol.GetConformer(cid))
    out.RemoveAllConformers()
    out.AddConformer(conf, assignId=True)
    return out


def run_zchem(zchem: str, args: list[str]) -> str:
    res = subprocess.run([zchem, *args], check=False, capture_output=True, text=True)
    if res.returncode != 0:
        sys.exit(f"zchem {' '.join(args)} failed (rc={res.returncode}): {res.stderr}")
    return res.stdout


def parse_table(text: str) -> list[tuple[float, float, str]]:
    rows = []
    for ln in text.splitlines():
        if not ln.strip():
            continue
        parts = ln.split("\t")
        rows.append((float(parts[0]), float(parts[1]), parts[2] if len(parts) > 2 else ""))
    return rows


def close(a: float, b: float, tol: float) -> bool:
    return abs(a - b) <= tol or abs(a - b) <= tol * max(abs(a), abs(b))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("smiles", nargs="?", type=Path, default=None)
    ap.add_argument("--sample", type=int, default=40)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--tol", type=float, default=1e-3)
    ap.add_argument("--score-tol", type=float, default=1e-4)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()
    RDLogger.DisableLog("rdApp.*")

    smiles = choose_smiles(args.smiles, args.sample, args.seed)
    tmp_ctx = tempfile.TemporaryDirectory() if args.out is None else None
    out_dir = Path(tmp_ctx.name) if tmp_ctx is not None else args.out
    out_dir.mkdir(parents=True, exist_ok=True)

    try:
        blocks_a: list[str] = []
        blocks_b: list[str] = []
        used_smiles: list[str] = []
        for i, smi in enumerate(smiles):
            mol = Chem.AddHs(Chem.MolFromSmiles(smi))
            params = AllChem.ETKDGv3()
            params.randomSeed = 3000 + i
            cids = list(AllChem.EmbedMultipleConfs(mol, 2, params))
            if len(cids) < 2:
                continue
            mol.SetProp("_Name", f"mol_{i}")
            blocks_a.append(Chem.MolToMolBlock(single(mol, cids[0])))
            blocks_b.append(Chem.MolToMolBlock(single(mol, cids[1])))
            used_smiles.append(smi)

        blocks_c = blocks_a[1:] + blocks_a[:1]
        for name, blocks in (("a", blocks_a), ("b", blocks_b), ("c", blocks_c)):
            (out_dir / f"{name}.sdf").write_text("".join(b + "$$$$\n" for b in blocks))

        ma = [Chem.MolFromMolBlock(b, removeHs=False) for b in blocks_a]
        mb = [Chem.MolFromMolBlock(b, removeHs=False) for b in blocks_b]
        mc = [Chem.MolFromMolBlock(b, removeHs=False) for b in blocks_c]

        pa, pb, pc = str(out_dir / "a.sdf"), str(out_dir / "b.sdf"), str(out_dir / "c.sdf")

        checks = [
            ("score_conf", pa, pb, ["--score-only"], "score", True, 1.0, args.score_tol),
            ("score_mols", pa, pc, ["--score-only"], "score", True, 1.0, args.score_tol),
            ("score_nocolor", pa, pc, ["--score-only", "--no-color"], "score", False, 1.0, args.score_tol),
            ("align_conf_shape", pa, pb, ["--table"], "align", True, 1.0, args.tol),
            ("align_mols_shape", pa, pc, ["--table"], "align", True, 1.0, args.tol),
            ("align_mols_combo", pa, pc, ["--table", "--opt-param", "0.5"], "align", True, 0.5, args.tol),
            ("align_mols_nocolor", pa, pc, ["--table", "--no-color"], "align", False, 1.0, args.tol),
        ]

        total_fail = 0
        print(f"molecules {len(used_smiles)}")
        for name, p1, p2, flags, mode, use_colors, opt_param, tol in checks:
            m1s = ma
            m2s = mb if p2 == pb else mc
            z_rows = parse_table(run_zchem(args.zchem, ["shape-align", *flags, p1, p2]))
            fails = 0
            max_shape_err = 0.0
            max_color_err = 0.0
            for idx, (m1, m2) in enumerate(zip(m1s, m2s)):
                if mode == "score":
                    opts = rdShapeAlign.ShapeInputOptions()
                    opts.useColors = use_colors
                    r_st, r_ct = rdShapeAlign.ScoreMol(m1, m2, opts, opts)
                else:
                    m2_copy = Chem.Mol(m2)
                    r_st, r_ct = rdShapeAlign.AlignMol(m1, m2_copy, useColors=use_colors, opt_param=opt_param)
                z_st, z_ct, _ = z_rows[idx]
                max_shape_err = max(max_shape_err, abs(z_st - r_st))
                max_color_err = max(max_color_err, abs(z_ct - r_ct))
                if not (close(z_st, r_st, tol) and close(z_ct, r_ct, tol)):
                    fails += 1
                    if fails <= 5:
                        print(
                            f"  DIFF {name} #{idx} {used_smiles[idx]}: "
                            f"rd=({r_st:.6f}, {r_ct:.6f}) z=({z_st:.6f}, {z_ct:.6f})",
                            file=sys.stderr,
                        )
            total_fail += fails
            print(
                f"{name:20s} fail={fails:3d}/{len(used_smiles)}  max_st_err={max_shape_err:.2e}  max_ct_err={max_color_err:.2e}"
            )

        # Verify aligned SDF output matches RDKit score when re-scored without moving.
        aligned_sdf = out_dir / "aligned.sdf"
        run_zchem(args.zchem, ["shape-align", "--opt-param", "0.5", "-o", str(aligned_sdf), pa, pc])
        suppl = Chem.SDMolSupplier(str(aligned_sdf), removeHs=False)
        sdf_fail = 0
        for idx, (m1, zm) in enumerate(zip(ma, suppl)):
            if zm is None:
                sdf_fail += 1
                continue
            prop_st = float(zm.GetProp("SHAPE_TANIMOTO"))
            prop_ct = float(zm.GetProp("COLOR_TANIMOTO"))
            opts = rdShapeAlign.ShapeInputOptions()
            opts.useColors = True
            rescored_st, rescored_ct = rdShapeAlign.ScoreMol(m1, zm, opts, opts)
            if not (close(prop_st, rescored_st, 2e-3) and close(prop_ct, rescored_ct, 2e-3)):
                sdf_fail += 1
                if sdf_fail <= 5:
                    print(
                        f"  SDF_DIFF #{idx} {used_smiles[idx]}: prop=({prop_st:.6f},{prop_ct:.6f}) "
                        f"rescore=({rescored_st:.6f},{rescored_ct:.6f})",
                        file=sys.stderr,
                    )
        total_fail += sdf_fail
        print(f"{'sdf_roundtrip':20s} fail={sdf_fail:3d}/{len(used_smiles)}")
        return 1 if total_fail > 0 else 0
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    raise SystemExit(main())
