#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit", "numpy"]
# ///
"""Constrained embedding in zchem against RDKit.

Molecules: a random sample of the input file, organic elements only, 8 to
`--max-heavy` heavy atoms, read by RDKit.

(a) Bounds matrix (`zchem embed --bounds-matrix`) against RDKit's
    `GetMoleculeBoundsMatrix` of the molecule with hydrogens. They are not
    the same code and are not expected to agree; the differences are
    reported per pair type (bond, angle, torsion: zchem's classes; other:
    the rest), hydrogens matched by their heavy atom.

  diff_lower, diff_upper   quantiles 5/50/95 % of zchem - RDKit
  triangle      molecules whose zchem matrix breaks a triangle inequality
                or has a lower bound above its upper bound (must be 0)
  rd_conf       molecules whose RDKit ETKDGv3 conformer has a distance
                outside zchem's bounds by more than 0.05 A, and the
                violating pairs per type; `rd_self` the same against
                RDKit's own bounds (its conformers are not held to them
                either: ETKDG's 3D stage replaces the 1-4 bounds by
                torsion terms)

(b) Core-constrained embedding. The core is the Murcko scaffold of a
    molecule with side chains, embedded by RDKit (ETKDGv3, UFF); `zchem
    embed --core REF.sdf` embeds the molecule, RDKit's
    `AllChem.ConstrainedEmbed` is the baseline.

  rmsd          quantiles 50/95/max of the core RMSD (zchem's conformer as
                written, best over the scaffold's matches; `aligned` after
                superposition) and RDKit's
  above_0.1     cases with a core RMSD above 0.1 A
  z_fail        no conformer from zchem; `rd_fail` from RDKit; `z_only_fail`
                zchem fails where RDKit does not (must be 0)
  stereo        zchem conformers whose stereo, read back by RDKit from 3D,
                differs from the input's marks (must be 0)

(c) Pharmacophore embedding: not implemented yet (prints a placeholder).

(d) Distance restraints: two heavy atoms at least five bonds apart, the
    range their distance has in an RDKit conformer, plus 0.5 A;
    `zchem embed --distance`.

  outside       conformers with the distance more than 0.1 A outside the
                range (must be 0); `z_fail` molecules without a conformer

Usage:
    uv run scripts/compare_constrained_embed.py FILE.smi [--sample N]
        [--parts abcd] [--zchem PATH] [--out DIR]
"""

from __future__ import annotations

import argparse
import random
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDistGeom

ORGANIC = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53}


def choose(path: Path, n: int, max_heavy: int, seed: int) -> list[tuple[str, str]]:
    lines = [ln.split() for ln in path.read_text().splitlines() if ln.strip()]
    random.Random(seed).shuffle(lines)
    out = []
    for f in lines:
        if len(out) >= n:
            break
        mol = Chem.MolFromSmiles(f[0])
        if mol is None or "." in f[0]:
            continue
        if not 8 <= mol.GetNumHeavyAtoms() <= max_heavy:
            continue
        if any(
            a.GetAtomicNum() not in ORGANIC or a.GetFormalCharge() != 0
            for a in mol.GetAtoms()
        ):
            continue
        out.append((f[0], f[1] if len(f) > 1 else str(len(out))))
    return out


def run(cmd: list[str], stdin: str | None = None) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, input=stdin, capture_output=True, text=True, timeout=600)


def quant(values, qs=(5, 50, 95)) -> str:
    if len(values) == 0:
        return "-"
    return " ".join(f"{np.percentile(values, q):.3f}" for q in qs)


def h_key_order(mol: Chem.Mol) -> list:
    """Key of each atom: heavy atoms by index, hydrogens by (parent, rank)."""
    keys = []
    rank: dict[int, int] = {}
    for a in mol.GetAtoms():
        if a.GetAtomicNum() == 1 and a.GetDegree() == 1:
            p = a.GetNeighbors()[0].GetIdx()
            rank[p] = rank.get(p, 0) + 1
            keys.append((p, rank[p]))
        else:
            keys.append((a.GetIdx(), 0))
    return keys


# ---------------------------------------------------------------------------
# (a)


def part_a(cases, args) -> None:
    text = "".join(f"{s} {name}\n" for s, name in cases)
    proc = run(
        [str(args.zchem), "embed", "--smiles-dialect", "rdkit", "--bounds-matrix"], text
    )
    rows: dict[str, list] = {}
    for ln in proc.stdout.splitlines():
        t, i, j, lo, up, kind = ln.split("\t")
        rows.setdefault(t, []).append((int(i), int(j), float(lo), float(up), kind))
    kinds = ["bond", "angle", "torsion", "other"]
    dl = {k: [] for k in kinds}
    du = {k: [] for k in kinds}
    viol = {k: 0 for k in kinds}
    viol_self = {k: 0 for k in kinds}
    mols_viol = mols_viol_self = triangle_bad = compared = 0
    for smi, name in cases:
        if name not in rows:
            continue
        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        n = mol.GetNumAtoms()
        r = rows[name]
        zn = max(j for _, j, *_ in r) + 1
        if zn != n:
            continue
        zl = np.zeros((n, n))
        zu = np.zeros((n, n))
        zk = [[""] * n for _ in range(n)]
        parent = {}
        heavy = mol.GetNumHeavyAtoms()
        for i, j, lo, up, kind in r:
            zl[i, j] = zl[j, i] = lo
            zu[i, j] = zu[j, i] = up
            zk[i][j] = zk[j][i] = kind
            if kind == "bond" and j >= heavy and i < heavy:
                parent.setdefault(i, []).append(j)
        # zchem index of each RDKit atom, hydrogens by parent and rank.
        zidx = list(range(n))
        ok = True
        for (key_p, key_r), a in zip(h_key_order(mol), range(n)):
            if key_r > 0:
                hs = sorted(parent.get(key_p, []))
                if key_r > len(hs):
                    ok = False
                    break
                zidx[a] = hs[key_r - 1]
        if not ok:
            continue
        compared += 1
        # Triangle consistency of zchem's matrix.
        if (zl > zu + 1e-9).any() or (
            zu[:, :, None] > zu[:, None, :].transpose(0, 2, 1) + zu[None, :, :] + 1e-6
        ).any():
            triangle_bad += 1
        bm = rdDistGeom.GetMoleculeBoundsMatrix(mol)
        perm = np.array(zidx)
        ZL = zl[np.ix_(perm, perm)]
        ZU = zu[np.ix_(perm, perm)]
        for i in range(n):
            for j in range(i + 1, n):
                k = zk[perm[i]][perm[j]] or "other"
                dl[k].append(ZL[i, j] - bm[j, i])
                du[k].append(ZU[i, j] - bm[i, j])
        ps = rdDistGeom.ETKDGv3()
        ps.randomSeed = 7
        if AllChem.EmbedMolecule(mol, ps) != 0:
            continue
        x = mol.GetConformer().GetPositions()
        d = np.linalg.norm(x[:, None, :] - x[None, :, :], axis=2)
        bad = bad_self = False
        for i in range(n):
            for j in range(i + 1, n):
                k = zk[perm[i]][perm[j]] or "other"
                if d[i, j] < ZL[i, j] - 0.05 or d[i, j] > ZU[i, j] + 0.05:
                    viol[k] += 1
                    bad = True
                if d[i, j] < bm[j, i] - 0.05 or d[i, j] > bm[i, j] + 0.05:
                    viol_self[k] += 1
                    bad_self = True
        mols_viol += bad
        mols_viol_self += bad_self
    print(f"a_molecules        {compared}")
    for k in kinds:
        print(f"diff_lower_{k:8s} {quant(dl[k])}")
        print(f"diff_upper_{k:8s} {quant([v for v in du[k] if abs(v) < 500])}")
    print(f"triangle           {triangle_bad}")
    print(
        f"rd_conf            {mols_viol}  pairs "
        + " ".join(f"{k}={viol[k]}" for k in kinds)
    )
    print(
        f"rd_self            {mols_viol_self}  pairs "
        + " ".join(f"{k}={viol_self[k]}" for k in kinds)
    )


# ---------------------------------------------------------------------------
# (b)


def stereo_marks(mol: Chem.Mol) -> dict:
    """CIP labels of the specified centres and double bonds."""
    out = {}
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    for a in mol.GetAtoms():
        if a.HasProp("_CIPCode"):
            out[("a", a.GetIdx())] = a.GetProp("_CIPCode")
    for b in mol.GetBonds():
        if b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
            out[("b", b.GetBeginAtomIdx(), b.GetEndAtomIdx())] = str(b.GetStereo())
    return out


def core_rmsd(mol: Chem.Mol, core: Chem.Mol) -> tuple[float, float]:
    """In place and after superposition, best over the core's matches."""
    x = mol.GetConformer().GetPositions()
    ref = core.GetConformer().GetPositions()
    best = (1e9, 1e9)
    for m in mol.GetSubstructMatches(core, uniquify=False, maxMatches=200):
        p = x[list(m)]
        inplace = float(np.sqrt(((p - ref) ** 2).sum(axis=1).mean()))
        pc = p - p.mean(0)
        rc = ref - ref.mean(0)
        u, s, vt = np.linalg.svd(pc.T @ rc)
        dd = np.sign(np.linalg.det(u @ vt))
        s[-1] *= dd
        e = (pc**2).sum() + (rc**2).sum() - 2 * s.sum()
        aligned = float(np.sqrt(max(e, 0) / len(m)))
        best = (min(best[0], inplace), min(best[1], aligned))
    return best


def murcko(mol: Chem.Mol) -> Chem.Mol | None:
    """Rings and the chains between them (RDKit 2026.09.2's
    `MurckoDecompose` raises, so it is done here: side chains pruned atom by
    atom)."""
    keep = set(range(mol.GetNumAtoms()))
    changed = True
    while changed:
        changed = False
        for a in mol.GetAtoms():
            i = a.GetIdx()
            if (
                i in keep
                and not a.IsInRing()
                and sum(n.GetIdx() in keep for n in a.GetNeighbors()) <= 1
            ):
                keep.discard(i)
                changed = True
    if not keep or len(keep) == mol.GetNumAtoms():
        return None
    rw = Chem.RWMol(mol)
    for a in mol.GetAtoms():
        if a.GetIdx() not in keep:
            continue
        lost = sum(n.GetIdx() not in keep for n in a.GetNeighbors())
        # Hydrogens where the side chain was, for atoms whose hydrogen
        # count is not implicit (bracket atoms, aromatic heteroatoms).
        if lost and (
            a.GetNoImplicit() or (a.GetIsAromatic() and a.GetAtomicNum() != 6)
        ):
            rw.GetAtomWithIdx(a.GetIdx()).SetNumExplicitHs(a.GetNumExplicitHs() + lost)
        rw.GetAtomWithIdx(a.GetIdx()).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for i in sorted(set(range(mol.GetNumAtoms())) - keep, reverse=True):
        rw.RemoveAtom(i)
    core = rw.GetMol()
    try:
        Chem.SanitizeMol(core)
    except Exception:
        return None
    # Atom k of the core is the k-th kept atom of the molecule.
    core.SetProp("kept", ",".join(str(i) for i in sorted(keep)))
    return core


def case_b(i, smi, args):
    mol = Chem.MolFromSmiles(smi)
    core = murcko(mol)
    if (
        core is None
        or core.GetNumAtoms() < 6
        or core.GetNumAtoms() >= mol.GetNumAtoms()
    ):
        return None
    # The core's coordinates: those of its atoms in an RDKit conformer of
    # the molecule (ETKDGv3, UFF), so that its stereo is the molecule's.
    full = Chem.AddHs(mol)
    ps = rdDistGeom.ETKDGv3()
    ps.randomSeed = 11
    if AllChem.EmbedMolecule(full, ps) != 0:
        return None
    AllChem.UFFOptimizeMolecule(full)
    x = full.GetConformer().GetPositions()
    ref = Chem.Mol(core)
    conf = Chem.Conformer(ref.GetNumAtoms())
    for k, a in enumerate(core.GetProp("kept").split(",")):
        conf.SetAtomPosition(k, x[int(a)].tolist())
    ref.AddConformer(conf, assignId=True)
    d = args.out / "b"
    refp = d / f"{i}.ref.sdf"
    Chem.MolToMolFile(ref, str(refp))
    proc = run(
        [str(args.zchem), "embed", "--smiles-dialect", "rdkit", "--core", str(refp)],
        f"{smi} {i}\n",
    )
    res = {"z_fail": True, "rd_fail": True, "stereo": False}
    block = proc.stdout.split("$$$$")[0] if proc.returncode == 0 else ""
    if block.strip():
        zm = Chem.MolFromMolBlock(block, removeHs=False)
        if zm is not None:
            res["z_fail"] = False
            zh = Chem.RemoveHs(zm)
            res["z"] = core_rmsd(zh, ref)
            Chem.AssignStereochemistryFrom3D(zh)
            want = stereo_marks(Chem.MolFromSmiles(smi))
            got = stereo_marks(zh)
            res["stereo"] = any(got.get(k) != v for k, v in want.items())
            (d / f"{i}.zchem.sdf").write_text(block + "$$$$\n")
    mh = Chem.AddHs(mol)
    try:
        AllChem.ConstrainedEmbed(mh, ref, randomseed=42)
        res["rd_fail"] = False
        res["rd"] = core_rmsd(Chem.RemoveHs(mh), ref)
    except (ValueError, RuntimeError):
        pass
    res["smiles"] = smi
    return res


def part_b(cases, args) -> None:
    (args.out / "b").mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(args.jobs) as ex:
        results = [
            r
            for r in ex.map(lambda t: case_b(t[0], t[1][0], args), enumerate(cases))
            if r
        ]
    z_in = [r["z"][0] for r in results if "z" in r]
    z_al = [r["z"][1] for r in results if "z" in r]
    rd_in = [r["rd"][0] for r in results if "rd" in r]
    rows = []
    for r in results:
        if r["z_fail"] or r["stereo"] or ("z" in r and r["z"][0] > 0.1):
            rows.append(
                f"{r['smiles']}\tz_fail={r['z_fail']}\tstereo={r['stereo']}\tz={r.get('z')}\trd={r.get('rd')}"
            )
    (args.out / "b_cases.tsv").write_text("\n".join(rows) + "\n")
    print(f"b_cases            {len(results)}")
    print(
        f"rmsd_zchem         {quant(z_in, (50, 95, 100))}  aligned {quant(z_al, (50, 95, 100))}"
    )
    print(f"rmsd_rdkit         {quant(rd_in, (50, 95, 100))}")
    print(
        f"above_0.1          {sum(v > 0.1 for v in z_in)} / rdkit {sum(v > 0.1 for v in rd_in)}"
    )
    print(f"z_fail             {sum(r['z_fail'] for r in results)}")
    print(f"rd_fail            {sum(r['rd_fail'] for r in results)}")
    print(
        f"z_only_fail        {sum(r['z_fail'] and not r['rd_fail'] for r in results)}"
    )
    print(f"stereo             {sum(r['stereo'] for r in results)}")


# ---------------------------------------------------------------------------
# (d)


def case_d(i, smi, args):
    mol = Chem.MolFromSmiles(smi)
    dm = Chem.GetDistanceMatrix(mol)
    pairs = [
        (a, b)
        for a in range(mol.GetNumAtoms())
        for b in range(a + 1, mol.GetNumAtoms())
        if dm[a, b] >= 5
    ]
    if not pairs:
        return None
    a, b = random.Random(i).choice(pairs)
    mh = Chem.AddHs(mol)
    ps = rdDistGeom.ETKDGv3()
    ps.randomSeed = 1000 + i
    if AllChem.EmbedMolecule(mh, ps) != 0:
        return None
    x = mh.GetConformer().GetPositions()
    d0 = float(np.linalg.norm(x[a] - x[b]))
    lo, hi = d0 - 0.25, d0 + 0.25
    proc = run(
        [
            str(args.zchem),
            "embed",
            "--smiles-dialect",
            "rdkit",
            "--distance",
            f"{a},{b},{lo:.3f},{hi:.3f}",
        ],
        f"{smi} {i}\n",
    )
    block = proc.stdout.split("$$$$")[0] if proc.returncode == 0 else ""
    zm = Chem.MolFromMolBlock(block, removeHs=False) if block.strip() else None
    if zm is None:
        return {"fail": True, "smiles": smi}
    y = zm.GetConformer().GetPositions()
    d = float(np.linalg.norm(y[a] - y[b]))
    return {"fail": False, "off": max(lo - d, d - hi, 0.0), "smiles": smi}


def part_d(cases, args) -> None:
    with ThreadPoolExecutor(args.jobs) as ex:
        results = [
            r
            for r in ex.map(lambda t: case_d(t[0], t[1][0], args), enumerate(cases))
            if r
        ]
    offs = [r["off"] for r in results if not r["fail"]]
    print(f"d_cases            {len(results)}")
    print(f"z_fail             {sum(r['fail'] for r in results)}")
    print(
        f"outside            {sum(o > 0.1 for o in offs)}  max {max(offs, default=0):.3f}"
    )


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("smiles", type=Path)
    parser.add_argument("--sample", type=int, default=300)
    parser.add_argument("--max-heavy", type=int, default=40)
    parser.add_argument("--seed", type=int, default=20261124)
    parser.add_argument("--parts", default="abcd")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--zchem", type=Path, default=Path("zig-out/bin/zchem"))
    parser.add_argument("--out", type=Path, default=Path("work/constrained"))
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    args.out.mkdir(parents=True, exist_ok=True)
    cases = choose(args.smiles, args.sample, args.max_heavy, args.seed)
    if "a" in args.parts:
        part_a(cases, args)
    if "b" in args.parts:
        part_b(cases, args)
    if "c" in args.parts:
        part_c(cases, args)
    if "d" in args.parts:
        part_d(cases, args)
    return 0


def part_c(cases, args) -> None:
    print("c                  not implemented")


if __name__ == "__main__":
    sys.exit(main())
