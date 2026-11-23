#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit", "numpy"]
# ///
"""Differential test of `zchem filter`, `pick` and `cluster` against RDKit.

Input is a SMILES file, restricted to ordinary organic molecules (H, B, C,
N, O, F, Si, P, S, Cl, Br, I; no metals or isotopes, at most --max-heavy
heavy atoms) that RDKit reads and sanitizes. The surviving molecules are
written to a scratch file so both toolkits see the same lines (line N of it
is molecule N).

Filter catalogs: for each of the 13 built-in sets and for PAINS, CHEMBL and
ALL as groups, the set of entry names each molecule matches is compared
with `FilterCatalog.GetMatches`. The table of each set (names, in order) is
compared with RDKit's entries first, so a stale copy of the data shows up.

MaxMin: `MaxMinPicker.LazyBitVectorPick` on Morgan (radius 2, 2048 bits)
fingerprints against `zchem pick`, for several seeds and for given first
picks. Both seed a Mersenne Twister the same way, so the picks agree
exactly. Independently, the invariant is checked on zchem's picks: each
pick has the largest smallest distance to the earlier ones among the items
not picked yet (ties: lowest index).

Butina: `Butina.ClusterData` (distance data, with and without `reordering`)
against `zchem cluster` for several cutoffs; clusters are compared as lists
(order and members).

Prints counts per comparison and writes differences to OUT/ (default
`work/compare_filters`).

Usage:
    uv run scripts/compare_filters.py FILE.smi [--limit N] [--max-heavy 70]
        [--pick-pool N] [--cluster-pool N] [--zchem PATH] [--out DIR]
"""

from __future__ import annotations

import argparse
import random
import subprocess
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import FilterCatalog, rdFingerprintGenerator
from rdkit.ML.Cluster import Butina
from rdkit.SimDivFilters import rdSimDivPickers

RDLogger.DisableLog("rdApp.*")

ALLOWED = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
Cat = FilterCatalog.FilterCatalogParams.FilterCatalogs

SETS = {
    "pains_a": Cat.PAINS_A,
    "pains_b": Cat.PAINS_B,
    "pains_c": Cat.PAINS_C,
    "brenk": Cat.BRENK,
    "nih": Cat.NIH,
    "zinc": Cat.ZINC,
    "chembl_glaxo": Cat.CHEMBL_Glaxo,
    "chembl_dundee": Cat.CHEMBL_Dundee,
    "chembl_bms": Cat.CHEMBL_BMS,
    "chembl_surechembl": Cat.CHEMBL_SureChEMBL,
    "chembl_mlsmr": Cat.CHEMBL_MLSMR,
    "chembl_inpharmatica": Cat.CHEMBL_Inpharmatica,
    "chembl_lint": Cat.CHEMBL_LINT,
}
GROUPS = {
    "pains": ["pains_a", "pains_b", "pains_c"],
    "chembl": [k for k in SETS if k.startswith("chembl")],
    "all": list(SETS),
}


def select_molecules(path: Path, limit: int | None, max_heavy: int):
    kept: list[tuple[str, Chem.Mol]] = []
    with path.open() as fh:
        for line in fh:
            parts = line.split()
            if not parts:
                continue
            smi = parts[0]
            if smi.lower() in {"smiles", "smi"}:
                continue
            mol = Chem.MolFromSmiles(smi)
            if (
                mol is None
                or mol.GetNumHeavyAtoms() > max_heavy
                or mol.GetNumHeavyAtoms() == 0
            ):
                continue
            if any(
                a.GetAtomicNum() not in ALLOWED or a.GetIsotope()
                for a in mol.GetAtoms()
            ):
                continue
            kept.append((smi, mol))
            if limit and len(kept) >= limit:
                break
    return kept


def run_zchem(zchem: str, args: list[str], path: Path) -> list[str]:
    cmd = [zchem, *args, "--smiles-dialect", "rdkit", str(path)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        sys.exit(f"{' '.join(cmd)} failed ({res.returncode}): {res.stderr[:500]}")
    return res.stdout.splitlines()


def table_names(src: Path, key: str) -> list[str]:
    return [
        l.split("\t")[0] for l in (src / f"{key}.tsv").read_text().splitlines() if l
    ]


def compare_filters(args, mols, scratch: Path, out: Path) -> None:
    print("== filter catalogs ==")
    data_dir = Path(__file__).resolve().parent.parent / "src" / "filter_data"
    catalogs = {}
    for key, flag in SETS.items():
        params = FilterCatalog.FilterCatalogParams()
        params.AddCatalog(flag)
        cat = FilterCatalog.FilterCatalog(params)
        names = [
            cat.GetEntryWithIdx(i).GetDescription() for i in range(cat.GetNumEntries())
        ]
        ours = table_names(data_dir, key)
        status = (
            "ok"
            if names == ours
            else f"TABLE DIFFERS (rdkit {len(names)}, zchem {len(ours)})"
        )
        print(f"  table {key}: {len(ours)} entries {status}")
        catalogs[key] = cat
    rd_matches: dict[str, list[set[str]]] = {}
    for key, cat in catalogs.items():
        rd_matches[key] = [
            {e.GetDescription() for e in cat.GetMatches(m)} for _, m in mols
        ]
    z_by_set: dict[str, list[set[str]]] = {}
    for key in list(SETS) + list(GROUPS):
        lines = run_zchem(args.zchem, ["filter", "--catalog", key], scratch)
        assert len(lines) == len(mols), (key, len(lines), len(mols))
        names = [set(l.split("\t", 1)[0].split("|")) - {""} for l in lines]
        z_by_set[key] = names
    total_bad = 0
    for key in list(SETS) + list(GROUPS):
        if key in SETS:
            rd = rd_matches[key]
        else:
            rd = [
                set().union(*(rd_matches[k][i] for k in GROUPS[key]))
                for i in range(len(mols))
            ]
        diff = [i for i in range(len(mols)) if rd[i] != z_by_set[key][i]]
        hit = sum(1 for s in rd if s)
        print(f"  {key}: molecules with a match {hit}, differ {len(diff)}")
        total_bad += len(diff) if key in SETS else 0
        if diff:
            with (out / f"filter.{key}.tsv").open("w") as fh:
                for i in diff:
                    only_rd = sorted(rd[i] - z_by_set[key][i])
                    only_z = sorted(z_by_set[key][i] - rd[i])
                    fh.write(
                        f"{mols[i][0]}\tonly_rdkit={';'.join(only_rd)}\tonly_zchem={';'.join(only_z)}\n"
                    )
    print(f"  total differing (molecule, set) pairs: {total_bad}")


def fingerprints(mols):
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    return [gen.GetFingerprint(m) for _, m in mols]


def compare_pick(args, mols, fps, scratch: Path, out: Path) -> None:
    print("== MaxMin ==")
    n_pool = len(fps)
    picker = rdSimDivPickers.MaxMinPicker()
    cases = []
    for seed in (0, 1, 7, 42, 12345):
        cases.append((seed, ()))
    cases.append((3, (5, 17)))
    cases.append((3, (0,)))
    for k in (1, 10, 100):
        if k > n_pool:
            continue
        bad = 0
        for seed, first in cases:
            rd = list(picker.LazyBitVectorPick(fps, n_pool, k, list(first), seed))
            extra = ["--first", ",".join(str(f + 1) for f in first)] if first else []
            lines = run_zchem(
                args.zchem,
                ["pick", "--n", str(k), "--seed", str(seed), *extra],
                scratch,
            )
            z = [int(l.split("\t", 1)[0]) - 1 for l in lines]
            if rd != z:
                bad += 1
                with (out / "pick.tsv").open("a") as fh:
                    fh.write(
                        f"n={k} seed={seed} first={first}\nrdkit {rd}\nzchem {z}\n"
                    )
        print(f"  pool {n_pool}, n={k}: {len(cases)} cases, differ {bad}")
    # invariant
    k = min(100, n_pool)
    lines = run_zchem(args.zchem, ["pick", "--n", str(k), "--seed", "9"], scratch)
    z = [int(l.split("\t", 1)[0]) - 1 for l in lines]
    mind = np.ones(n_pool)
    violations = 0
    for step, p in enumerate(z):
        if step > 0:
            cand = mind.copy()
            cand[z[:step]] = -1.0
            best = cand.max()
            if abs(cand[p] - best) > 0 or p != int(np.argmax(cand)):
                violations += 1
        d = 1.0 - np.array(DataStructs.BulkTanimotoSimilarity(fps[p], fps))
        mind = np.minimum(mind, d)
    print(f"  invariant violations (n={k}, seed 9): {violations}")


def compare_cluster(args, mols, fps, scratch: Path, out: Path) -> None:
    print("== Butina ==")
    n = len(fps)
    dists: list[float] = []
    for i in range(1, n):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])
        dists.extend(1.0 - s for s in sims)
    for cutoff in (0.2, 0.4, 0.6):
        for reorder in (False, True):
            rd = Butina.ClusterData(
                dists, n, cutoff, isDistData=True, reordering=reorder
            )
            lines = run_zchem(
                args.zchem,
                [
                    "cluster",
                    "--cutoff",
                    str(cutoff),
                    *(["--reordering"] if reorder else []),
                ],
                scratch,
            )
            z = tuple(tuple(int(x) - 1 for x in l.split()) for l in lines)
            same = tuple(tuple(c) for c in rd) == z
            print(
                f"  cutoff {cutoff} reordering {reorder}: clusters rdkit {len(rd)} zchem {len(z)} -> {'same' if same else 'DIFFERENT'}"
            )
            if not same:
                with (out / "cluster.tsv").open("a") as fh:
                    fh.write(f"cutoff={cutoff} reordering={reorder}\n")
                    for a, b in zip(rd, z):
                        if tuple(a) != b:
                            fh.write(f"rdkit {a}\nzchem {b}\n")
                            break


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("file", type=Path)
    ap.add_argument(
        "--limit", type=int, default=0, help="keep at most this many molecules"
    )
    ap.add_argument("--max-heavy", type=int, default=70)
    ap.add_argument(
        "--pick-pool", type=int, default=5000, help="molecules in the MaxMin pool"
    )
    ap.add_argument(
        "--cluster-pool", type=int, default=2000, help="molecules to cluster"
    )
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare_filters"))
    ap.add_argument(
        "--skip", nargs="*", default=[], choices=["filter", "pick", "cluster"]
    )
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for stale in args.out.glob("*.tsv"):
        stale.unlink()

    mols = select_molecules(args.file, args.limit or None, args.max_heavy)
    print(
        f"{len(mols)} molecules after restriction (organic, <= {args.max_heavy} heavy atoms)"
    )
    scratch = args.out / "molecules.smi"
    scratch.write_text("".join(f"{smi}\n" for smi, _ in mols))

    if "filter" not in args.skip:
        compare_filters(args, mols, scratch, args.out)
    rng = random.Random(1)
    for name, size, fn, skip in (
        ("pick", args.pick_pool, compare_pick, "pick"),
        ("cluster", args.cluster_pool, compare_cluster, "cluster"),
    ):
        if skip in args.skip:
            continue
        idx = sorted(rng.sample(range(len(mols)), min(size, len(mols))))
        sub = [mols[i] for i in idx]
        sub_path = args.out / f"{name}_pool.smi"
        sub_path.write_text("".join(f"{smi}\n" for smi, _ in sub))
        fn(args, sub, fingerprints(sub), sub_path, args.out)


main()
