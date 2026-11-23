#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of `zchem mcs` against RDKit's rdFMCS.FindMCS.

Cases are drawn from a SMILES file (deterministically, `--seed`):

    pair_random    two molecules of similar size (heavy atoms within 25%)
    pair_similar   two molecules with Morgan Tanimoto 0.5 to 0.95
    set_scaffold   3 to 6 molecules sharing a Murcko scaffold of at least
                   8 atoms
    set_similar    3 to 6 nearest neighbours by Tanimoto of a molecule

Molecules whose plain round trip differs (zchem's canonical SMILES read by
RDKit is not RDKit's canonical SMILES of the input) are left out, as are
molecules outside `--min-atoms`..`--max-atoms` heavy atoms.

Every case is run with every option combination:

    default    FindMCS()                            zchem mcs
    ring       ringMatchesRingOnly=True             --ring-matches-ring-only
    complete   completeRingsOnly=True               --complete-rings-only
    exact      bondCompare=CompareOrderExact        --bond-compare order-exact
    any        atomCompare=CompareAny,              --atom-compare any
               bondCompare=CompareAny               --bond-compare any
    atoms      maximizeBonds=False                  --maximize-atoms
    threshold  threshold=0.7 (sets only)            --threshold 0.7

RDKit runs with `timeout=--rdkit-timeout` seconds (and is killed at twice
that), zchem with `--max-steps --zchem-steps`; a case either of them cuts short is counted as
`rd_cancel` / `z_cancel` and not compared. For the rest the columns are:

    differ      atom or bond counts differ (must be explained; the kind of
                difference is in the details)
    z_larger    ... of which zchem's substructure is the larger one
    rd_larger   ... of which RDKit's is
    smarts      zchem's SMARTS does not match as many input molecules as
                the threshold asks for, by zchem's own substructure search
                (must be 0)
    self        zchem's answer (SMARTS and counts) changes when every input
                is written in another atom order and the molecules are
                given in another order; checked on every `--self-every`-th
                case (must be 0)

Times are the sums over the compared cases (RDKit in process, zchem as a
subprocess, process start included).

Details go to `OUT/mcs.COMBO.tsv` as
`KIND<TAB>CASE<TAB>zchem atoms/bonds<TAB>RDKit atoms/bonds<TAB>zchem SMARTS<TAB>RDKit SMARTS<TAB>SMILES...`,
and the slowest cases of either toolkit to `OUT/mcs.slow.tsv`.

Usage:
    uv run scripts/compare_mcs.py FILE.smi [--pairs N] [--sets N]
                    [--combos a,b] [--rdkit-timeout S] [--zchem-steps N]
                    [--jobs N] [--zchem PATH] [--out DIR] [--brief]
"""

from __future__ import annotations

import argparse
import math
import multiprocessing as mp
import os
import random
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator, rdFMCS
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

COMBOS: dict[str, tuple[list[str], dict]] = {
    "default": ([], {}),
    "ring": (["--ring-matches-ring-only"], {"ringMatchesRingOnly": True}),
    "complete": (["--complete-rings-only"], {"completeRingsOnly": True}),
    "exact": (
        ["--bond-compare", "order-exact"],
        {"bondCompare": rdFMCS.BondCompare.CompareOrderExact},
    ),
    "any": (
        ["--atom-compare", "any", "--bond-compare", "any"],
        {
            "atomCompare": rdFMCS.AtomCompare.CompareAny,
            "bondCompare": rdFMCS.BondCompare.CompareAny,
        },
    ),
    "atoms": (["--maximize-atoms"], {"maximizeBonds": False}),
    "threshold": (["--threshold", "0.7"], {"threshold": 0.7}),
}
COLUMNS = (
    "cases",
    "compared",
    "rd_cancel",
    "z_cancel",
    "differ",
    "z_larger",
    "rd_larger",
    "smarts",
    "self",
)


def read_lines(path: Path) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    with path.open() as fh:
        for n, line in enumerate(fh):
            parts = line.split()
            if not parts or parts[0].lower() in {"smiles", "smi"}:
                continue
            out.append((parts[0], parts[1] if len(parts) > 1 else str(n + 1)))
    return out


def zchem_canon(zchem: str, smiles: list[str]) -> list[str | None]:
    """zchem canonical SMILES of each input; None where zchem fails."""
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        fh.write("".join(f"{s}\tx\n" for s in smiles))
        tmp = fh.name
    try:
        proc = subprocess.run([zchem, "canon", tmp], capture_output=True, text=True, check=False)
    finally:
        Path(tmp).unlink()
    lines = proc.stdout.split("\n")[: len(smiles)]
    failed = {int(e.split(":")[0][5:]) - 1 for e in proc.stderr.splitlines() if e.startswith("line ")}
    return [None if i in failed else ln.rsplit("\t", 1)[0] for i, ln in enumerate(lines)]


def build_pool(zchem: str, lines: list[tuple[str, str]], min_atoms: int, max_atoms: int) -> list[tuple[str, str]]:
    """Molecules both toolkits read the same way, within the size range."""
    candidates = []
    for smi, name in lines:
        mol = Chem.MolFromSmiles(smi)
        if mol is None or not (min_atoms <= mol.GetNumAtoms() <= max_atoms):
            continue
        candidates.append((smi, name, Chem.MolToSmiles(mol)))
    zs = zchem_canon(zchem, [c[0] for c in candidates])
    pool = []
    for (smi, name, key), z in zip(candidates, zs, strict=True):
        if z is None:
            continue
        back = Chem.MolFromSmiles(z)
        if back is not None and Chem.MolToSmiles(back) == key:
            pool.append((smi, name))
    return pool


def make_cases(pool: list[tuple[str, str]], n_pairs: int, n_sets: int, seed: int) -> list[tuple[str, list[int]]]:
    rng = random.Random(seed)
    mols = [Chem.MolFromSmiles(s) for s, _ in pool]
    sizes = [m.GetNumAtoms() for m in mols]
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fps = [gen.GetFingerprint(m) for m in mols]
    by_size: dict[int, list[int]] = defaultdict(list)
    for i, n in enumerate(sizes):
        by_size[n].append(i)
    cases: list[tuple[str, list[int]]] = []

    def similar_size(i: int) -> int:
        lo, hi = int(sizes[i] * 0.8), int(sizes[i] * 1.25) + 1
        choices = [j for n in range(lo, hi + 1) for j in by_size.get(n, ()) if j != i]
        return rng.choice(choices)

    for _ in range(n_pairs // 2):
        i = rng.randrange(len(pool))
        cases.append(("pair_random", [i, similar_size(i)]))
    tries = 0
    while sum(1 for k, _ in cases if k == "pair_similar") < n_pairs - n_pairs // 2 and tries < 50 * n_pairs:
        tries += 1
        i = rng.randrange(len(pool))
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps)
        near = [j for j, s in enumerate(sims) if 0.5 <= s < 0.95 and j != i]
        if near:
            cases.append(("pair_similar", [i, rng.choice(near)]))

    scaffolds: dict[str, list[int]] = defaultdict(list)
    for i, m in enumerate(mols):
        try:
            core = MurckoScaffold.GetScaffoldForMol(m)
        except Exception:  # noqa: BLE001 - odd valences
            continue
        if core.GetNumAtoms() >= 8:
            scaffolds[Chem.MolToSmiles(core)].append(i)
    groups = sorted(g for g in scaffolds.values() if len(g) >= 3)
    for _ in range(n_sets // 2):
        if not groups:
            break
        g = rng.choice(groups)
        cases.append(("set_scaffold", rng.sample(g, min(len(g), rng.randint(3, 6)))))
    while sum(1 for k, _ in cases if k.startswith("set_")) < n_sets:
        i = rng.randrange(len(pool))
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps)
        k = rng.randint(2, 5)
        near = sorted(
            (j for j, s in enumerate(sims) if j != i and s < 0.999),
            key=lambda j: -sims[j],
        )[:k]
        cases.append(("set_similar", [i, *near]))
    return cases


def rdkit_child(conn, smiles: list[str], kwargs: dict, timeout: int) -> None:
    mols = [Chem.MolFromSmiles(s) for s in smiles]
    start = time.perf_counter()
    res = rdFMCS.FindMCS(mols, timeout=timeout, **kwargs)
    conn.send((res.numAtoms, res.numBonds, res.smartsString, res.canceled, time.perf_counter() - start))
    conn.close()


def run_rdkit(smiles: list[str], kwargs: dict, timeout: int) -> tuple[int, int, str, bool, float]:
    """FindMCS in a forked child. RDKit looks at its timeout only between
    seeds, and growing one seed can take hours (2^n subsets of its n new
    bonds), so a child still running at twice the timeout is killed and
    counted as cut short."""
    ctx = mp.get_context("fork")
    parent, child = ctx.Pipe(duplex=False)
    proc = ctx.Process(target=rdkit_child, args=(child, smiles, kwargs, timeout))
    start = time.perf_counter()
    proc.start()
    child.close()
    result = None
    if parent.poll(2 * timeout + 5):
        result = parent.recv()
    proc.kill()
    proc.join()
    if result is None:
        return 0, 0, "", True, time.perf_counter() - start
    return result


def run_zchem(zchem: str, args: list[str], smiles: list[str], steps: int) -> tuple[int, int, str, bool, float]:
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        fh.write("".join(f"{s}\n" for s in smiles))
        tmp = fh.name
    try:
        start = time.perf_counter()
        try:
            proc = subprocess.run(
                [zchem, "mcs", "--max-steps", str(steps), *args, tmp],
                capture_output=True,
                text=True,
                check=False,
                timeout=600,
            )
        except subprocess.TimeoutExpired:
            return 0, 0, "", True, time.perf_counter() - start
        elapsed = time.perf_counter() - start
    finally:
        Path(tmp).unlink()
    if proc.returncode != 0:
        raise RuntimeError(
            f"zchem mcs {' '.join(args)} failed ({proc.returncode}) on {' '.join(smiles)}:\n{proc.stderr[:1500]}"
        )
    fields = proc.stdout.rstrip("\n").split("\t")
    return int(fields[1]), int(fields[2]), fields[0], len(fields) > 3, elapsed


def smarts_hits(zchem: str, smarts: str, smiles: list[str]) -> int:
    """Number of molecules zchem finds the SMARTS in."""
    if not smarts:
        return len(smiles)
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        fh.write("".join(f"{s}\n" for s in smiles))
        tmp = fh.name
    try:
        proc = subprocess.run(
            [zchem, "match", "-c", "--max-matches", "1", smarts, tmp],
            capture_output=True,
            text=True,
            check=False,
        )
    finally:
        Path(tmp).unlink()
    return sum(1 for ln in proc.stdout.splitlines() if ln.split("\t")[0] not in ("", "0"))


def shuffled(smiles: list[str], seed: int) -> list[str]:
    rng = random.Random(seed)
    out = []
    for s in smiles:
        m = Chem.MolFromSmiles(s)
        order = list(range(m.GetNumAtoms()))
        rng.shuffle(order)
        out.append(Chem.MolToSmiles(Chem.RenumberAtoms(m, order), canonical=False))
    rng.shuffle(out)
    return out


def work(task: tuple) -> dict:
    zchem, combo, kind, idx, smiles, rd_timeout, steps, check_self = task
    args, kwargs = COMBOS[combo]
    rd = run_rdkit(smiles, kwargs, rd_timeout)
    z = run_zchem(zchem, args, smiles, steps)
    out = {"combo": combo, "kind": kind, "idx": idx, "smiles": smiles, "rd": rd, "z": z}
    threshold = kwargs.get("threshold", 1.0)
    required = min(len(smiles), max(2, math.ceil(len(smiles) * threshold)))
    if not z[3]:
        out["smarts_ok"] = smarts_hits(zchem, z[2], smiles) >= required
    if check_self and not z[3]:
        z2 = run_zchem(zchem, args, shuffled(smiles, idx), steps)
        out["self_ok"] = z2[3] or (z2[0], z2[1], z2[2]) == (z[0], z[1], z[2])
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("smiles", type=Path)
    ap.add_argument("--pairs", type=int, default=2000)
    ap.add_argument("--sets", type=int, default=500)
    ap.add_argument("--combos", default=",".join(COMBOS))
    ap.add_argument("--min-atoms", type=int, default=6)
    ap.add_argument("--max-atoms", type=int, default=50)
    ap.add_argument("--rdkit-timeout", type=int, default=60)
    ap.add_argument("--zchem-steps", type=int, default=100_000_000)
    ap.add_argument("--self-every", type=int, default=5)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work"))
    ap.add_argument("--brief", action="store_true", help="print only the summary table")
    args = ap.parse_args()

    combos = [c for c in args.combos.split(",") if c]
    for c in combos:
        if c not in COMBOS:
            sys.exit(f"unknown combination {c}")
    pool = build_pool(args.zchem, read_lines(args.smiles), args.min_atoms, args.max_atoms)
    cases = make_cases(pool, args.pairs, args.sets, args.seed)
    if not args.brief:
        print(f"{len(pool)} molecules, {len(cases)} cases", file=sys.stderr)

    tasks = []
    for combo in combos:
        for idx, (kind, members) in enumerate(cases):
            if combo == "threshold" and not kind.startswith("set_"):
                continue
            smiles = [pool[i][0] for i in members]
            tasks.append(
                (
                    args.zchem,
                    combo,
                    kind,
                    idx,
                    smiles,
                    args.rdkit_timeout,
                    args.zchem_steps,
                    idx % args.self_every == 0,
                )
            )

    counts: dict[str, dict[str, int]] = {c: dict.fromkeys(COLUMNS, 0) for c in combos}
    times: dict[str, list[float]] = {c: [0.0, 0.0] for c in combos}
    details: dict[str, list[str]] = defaultdict(list)
    slow: list[tuple[float, float, str, int, str]] = []
    with ProcessPoolExecutor(max_workers=args.jobs) as ex:
        for n_done, r in enumerate(ex.map(work, tasks, chunksize=4), 1):
            if not args.brief and n_done % 500 == 0:
                print(f"{n_done}/{len(tasks)}", file=sys.stderr, flush=True)
            c = counts[r["combo"]]
            c["cases"] += 1
            rd, z = r["rd"], r["z"]
            slow.append((z[4], rd[4], r["combo"], r["idx"], " ".join(r["smiles"])))
            if not r.get("smarts_ok", True):
                c["smarts"] += 1
                details[r["combo"]].append(row("smarts", r))
            if not r.get("self_ok", True):
                c["self"] += 1
                details[r["combo"]].append(row("self", r))
            if rd[3]:
                c["rd_cancel"] += 1
                details[r["combo"]].append(row("rd_cancel", r))
                continue
            if z[3]:
                c["z_cancel"] += 1
                details[r["combo"]].append(row("z_cancel", r))
                continue
            c["compared"] += 1
            times[r["combo"]][0] += z[4]
            times[r["combo"]][1] += rd[4]
            if (z[0], z[1]) != (rd[0], rd[1]):
                c["differ"] += 1
                bigger = larger(r["combo"], z, rd)
                c["z_larger" if bigger == "z" else "rd_larger"] += 1
                details[r["combo"]].append(row(f"differ_{bigger}", r))

    args.out.mkdir(parents=True, exist_ok=True)
    for combo in combos:
        path = args.out / f"mcs.{combo}.tsv"
        path.write_text("".join(line + "\n" for line in details[combo]))
    slow.sort(key=lambda s: -max(s[0], s[1]))
    (args.out / "mcs.slow.tsv").write_text(
        "zchem_s\trdkit_s\tcombo\tcase\tsmiles\n"
        + "".join(f"{a:.3f}\t{b:.3f}\t{c}\t{d}\t{e}\n" for a, b, c, d, e in slow[:50])
    )

    print("combo\t" + "\t".join(COLUMNS) + "\tzchem_s\trdkit_s")
    for combo in combos:
        c = counts[combo]
        print(combo + "\t" + "\t".join(str(c[k]) for k in COLUMNS) + f"\t{times[combo][0]:.1f}\t{times[combo][1]:.1f}")


def larger(combo: str, z: tuple, rd: tuple) -> str:
    """Which answer is the larger under the combination's objective."""
    if combo == "atoms":
        return "z" if (z[0], z[1]) > (rd[0], rd[1]) else "rd"
    return "z" if (z[1], z[0]) > (rd[1], rd[0]) else "rd"


def row(kind: str, r: dict) -> str:
    z, rd = r["z"], r["rd"]
    return "\t".join(
        [
            kind,
            str(r["idx"]),
            f"{z[0]}/{z[1]}",
            f"{rd[0]}/{rd[1]}",
            z[2],
            rd[2],
            *r["smiles"],
        ]
    )


if __name__ == "__main__":
    main()
