#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Correctness and speed of `zchem index` (the fingerprint index of
`src/fpindex.zig`) against RDKit's bulk similarity functions.

Three steps, each its own subcommand:

corpus  Writes a large SMILES file: the given files (the CCD SMILES of
        OpenEye and CACTVS) followed by variants made with RDKit (an atom
        changed to another element, a methyl added, a terminal atom
        removed, the largest fragment or the Murcko scaffold), up to
        --size lines. Variants change the fingerprints, unlike random
        SMILES of the same molecule.

check   Correctness on one SMILES file. zchem builds a Morgan index (radius
        2, 2048 bits) and dumps its fingerprints; RDKit reads those exact
        bit vectors (`CreateFromFPSText`), and the query fingerprints come
        from `zchem fp`, so both sides score the same bits. For each query
        RDKit's `BulkTanimotoSimilarity` (and `BulkDiceSimilarity`,
        `BulkTverskySimilarity`) over all entries gives the expected hits:
        threshold searches must return the same targets with the same
        doubles, k-nearest searches the same top k after ordering by score
        and then input line (zchem's tie rule), and therefore the same
        set up to ties. The threaded searches must equal the single-thread
        one. Also: substructure screening (`--type pattern` index) must
        return exactly what `zchem match` finds without a screen, and, for
        information, how many of zchem's Morgan fingerprints differ from
        RDKit's own (`GetMorganGenerator`).

bench   Timings on a (large) SMILES file: index build throughput, queries
        per second for threshold 0.7 and for k = 10, on 1 thread and on
        all; RDKit's `BulkTanimotoSimilarity` over the same fingerprints in
        one Python process for comparison.

Usage:
    zig build -Doptimize=ReleaseFast
    uv run scripts/bench_index.py corpus work/ccd_openeye.smi work/ccd_cactvs.smi -o work/index_corpus.smi --size 1000000
    uv run scripts/bench_index.py check work/ccd_openeye.smi
    uv run scripts/bench_index.py bench work/index_corpus.smi
"""

from __future__ import annotations

import argparse
import multiprocessing
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

ZCHEM = "zig-out/bin/zchem"


def run(args: list[str], check: bool = True) -> subprocess.CompletedProcess:
    """Runs zchem; with `check`, fails unless the status is 0 or 2 (2: some
    lines or queries did not parse, which zchem reports and skips)."""
    p = subprocess.run(args, capture_output=True, text=True)
    if check and p.returncode not in (0, 2):
        sys.exit(f"{' '.join(args)} failed ({p.returncode}): {p.stderr[-2000:]}")
    return p


def read_smiles(path: Path) -> list[tuple[int, str, str]]:
    """(line number, SMILES, id) of every non-blank line."""
    out = []
    for number, line in enumerate(path.read_text().splitlines(), 1):
        parts = line.split(None, 1)
        if parts:
            out.append((number, parts[0], parts[1].strip() if len(parts) > 1 else ""))
    return out


# ---------------------------------------------------------------------------
# corpus


def _variants(job: tuple[str, str, int, int]) -> list[str]:
    smiles, name, count, seed = job
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumAtoms() < 2:
        return []
    rng = random.Random(seed)
    out: list[str] = []
    seen = {Chem.MolToSmiles(mol)}
    tries = 0
    while len(out) < count and tries < 4 * count:
        tries += 1
        action = rng.randrange(6)
        try:
            if action == 4:
                new = max(
                    Chem.GetMolFrags(mol, asMols=True),
                    key=lambda m: m.GetNumHeavyAtoms(),
                )
            elif action == 5:
                new = MurckoScaffold.GetScaffoldForMol(mol)
            else:
                rw = Chem.RWMol(mol)
                atom = rw.GetAtomWithIdx(rng.randrange(rw.GetNumAtoms()))
                if action in (0, 1):
                    if atom.GetAtomicNum() != 6 or atom.GetIsAromatic():
                        continue
                    atom.SetAtomicNum(7 if action == 0 else 8)
                elif action == 2:
                    if atom.GetTotalNumHs() == 0:
                        continue
                    c = rw.AddAtom(Chem.Atom(6))
                    rw.AddBond(atom.GetIdx(), c, Chem.BondType.SINGLE)
                    atom.SetNoImplicit(False)
                    atom.SetNumExplicitHs(0)
                else:
                    if atom.GetDegree() != 1 or atom.IsInRing():
                        continue
                    rw.RemoveAtom(atom.GetIdx())
                new = rw.GetMol()
                Chem.SanitizeMol(new)
            text = Chem.MolToSmiles(new)
        except Exception:
            continue
        if text and text not in seen and Chem.MolFromSmiles(text) is not None:
            seen.add(text)
            out.append(f"{text}\t{name}_v{len(out) + 1}")
    return out


def corpus(args: argparse.Namespace) -> None:
    base: list[str] = []
    for path in args.files:
        for _, smiles, name in read_smiles(path):
            base.append(f"{smiles}\t{name}")
    need = max(0, args.size - len(base))
    # Twice what is needed: not every variant succeeds; the rest is cut.
    per = 2 * -(-need // max(1, len(base)))
    jobs = [
        (line.split("\t")[0], line.split("\t")[1], per, i)
        for i, line in enumerate(base)
    ]
    lines = list(base)
    with multiprocessing.Pool(args.processes) as pool:
        for variants in pool.imap(_variants, jobs, chunksize=256):
            lines.extend(variants)
    lines = lines[: args.size]
    args.output.write_text("\n".join(lines) + "\n")
    print(f"{len(lines)} lines ({len(base)} from the input files) -> {args.output}")


# ---------------------------------------------------------------------------
# check


def hex_to_bv(text: str):
    return DataStructs.CreateFromFPSText(text)


def zchem_hits(out: str, scored: bool = True) -> dict[int, list[tuple[int, float]]]:
    """Hits per query line: (target line, score)."""
    hits: dict[int, list[tuple[int, float]]] = {}
    for line in out.splitlines()[1:]:
        f = line.split("\t")
        hits.setdefault(int(f[0]), []).append(
            (int(f[2]), float(f[4]) if scored else 0.0)
        )
    return hits


def check(args: argparse.Namespace) -> int:
    zchem = args.zchem
    work = Path(tempfile.mkdtemp(prefix="bench_index_", dir="work"))
    entries = read_smiles(args.file)
    index = work / "check.zfp"
    run(
        [zchem, "index", "build", str(args.file), "-o", str(index), "--threads", "0"],
        check=False,
    )
    dump = run([zchem, "index", "dump", str(index)]).stdout
    targets: list[tuple[int, object]] = []
    for line in dump.splitlines():
        number, _, fp = line.split("\t")
        targets.append((int(number), hex_to_bv(fp)))
    targets.sort(key=lambda t: t[0])
    lines = [t[0] for t in targets]
    fps = [t[1] for t in targets]
    print(f"index: {len(fps)} entries of {len(entries)} lines")

    # Queries: entries of the file and a few molecules that are not in it.
    rng = random.Random(args.seed)
    picked = rng.sample(entries, min(args.queries, len(entries)))
    extra = [
        "c1ccccc1C(=O)O",
        "CC(=O)Nc1ccc(O)cc1",
        "C",
        "[Na+].[Cl-]",
        "c1ccc2c(c1)cccc2",
    ]
    queries = [s for _, s, _ in picked] + extra
    qfile = work / "queries.smi"
    qfile.write_text("".join(f"{s}\tq{i + 1}\n" for i, s in enumerate(queries)))
    qfp_out = run([zchem, "fp", str(qfile)], check=False).stdout.splitlines()
    qfps = {}
    for i, line in enumerate(qfp_out):
        text = line.split("\t")[0]
        if text:
            qfps[i + 1] = hex_to_bv(text)

    failures = 0

    def same(
        z: list[tuple[int, float]], r: list[tuple[int, float]], tolerance: float
    ) -> bool:
        if tolerance == 0:
            return z == r

        # Near-equal scores may be ordered differently, and a k search may
        # then cut between them at another place: the scores must agree
        # within the tolerance, and the targets wherever no near-tie with
        # the lowest reported score can decide.
        if len(z) != len(r):
            return False
        zs = sorted((s for _, s in z), reverse=True)
        rs = sorted((s for _, s in r), reverse=True)
        if any(abs(a - b) > tolerance for a, b in zip(zs, rs)):
            return False
        if not z:
            return True
        floor = min(zs[-1], rs[-1]) + tolerance
        return {t for t, s in z if s > floor} == {t for t, s in r if s > floor}

    def compare(
        name: str, cmd_extra: list[str], expected_of, tolerance: float = 0
    ) -> None:
        nonlocal failures
        outputs = {}
        for threads in ("1", "0"):
            outputs[threads] = run(
                [
                    zchem,
                    "index",
                    "search",
                    str(index),
                    "--queries",
                    str(qfile),
                    "--threads",
                    threads,
                ]
                + cmd_extra
            ).stdout
        if outputs["1"] != outputs["0"]:
            print(f"  {name}: threaded output differs from single-threaded")
            failures += 1
        got = zchem_hits(outputs["1"])
        bad = 0
        n_hits = 0
        for q, qfp in qfps.items():
            expected = expected_of(qfp)
            n_hits += len(expected)
            if not same(got.get(q, []), expected, tolerance):
                bad += 1
                if bad <= 3:
                    print(
                        f"  {name}: query {q} differs: zchem {got.get(q, [])[:5]} rdkit {expected[:5]}"
                    )
        print(f"{name}: {len(qfps)} queries, {n_hits} hits, {bad} queries differ")
        failures += bad

    def ranked(scores: list[float]) -> list[tuple[int, float]]:
        return sorted(zip(lines, scores), key=lambda t: (-t[1], t[0]))

    def threshold(bulk, t: float):
        return lambda qfp: [h for h in ranked(bulk(qfp)) if h[1] >= t]

    def top(bulk, k: int):
        return lambda qfp: ranked(bulk(qfp))[:k]

    def tanimoto(qfp):
        return DataStructs.BulkTanimotoSimilarity(qfp, fps)

    def dice(qfp):
        return DataStructs.BulkDiceSimilarity(qfp, fps)

    def tversky(qfp):
        return DataStructs.BulkTverskySimilarity(qfp, fps, 0.7, 0.3)

    compare("tanimoto >= 0.7", ["--threshold", "0.7"], threshold(tanimoto, 0.7))
    compare("tanimoto >= 0.4", ["--threshold", "0.4"], threshold(tanimoto, 0.4))
    compare("tanimoto k=10", ["--k", "10"], top(tanimoto, 10))
    compare(
        "tanimoto k=50 >= 0.3",
        ["--k", "50", "--threshold", "0.3"],
        lambda q: [h for h in top(tanimoto, 50)(q) if h[1] >= 0.3],
    )
    compare(
        "dice >= 0.8", ["--metric", "dice", "--threshold", "0.8"], threshold(dice, 0.8)
    )
    # RDKit's Tversky denominator, a*y + b*z + (1-a-b)*x, may be compiled
    # with fused multiply-adds (clang contracts it on arm64); zchem rounds
    # each operation. The scores then differ in the last bits.
    compare(
        "tversky(0.7,0.3) k=10 (scores within 1e-12)",
        ["--metric", "tversky", "--alpha", "0.7", "--beta", "0.3", "--k", "10"],
        top(tversky, 10),
        tolerance=1e-12,
    )
    compare(
        "tversky(0.7,0.3) >= 0.6 (scores within 1e-12)",
        [
            "--metric",
            "tversky",
            "--alpha",
            "0.7",
            "--beta",
            "0.3",
            "--threshold",
            "0.6",
        ],
        threshold(tversky, 0.6),
        tolerance=1e-12,
    )

    # Top-k identical up to ties: the scores, and the targets above the k-th score.
    got = zchem_hits(
        run(
            [zchem, "index", "search", str(index), "--queries", str(qfile), "--k", "10"]
        ).stdout
    )
    tie_bad = 0
    for q, qfp in qfps.items():
        expected = sorted(tanimoto(qfp), reverse=True)[:10]
        z = got.get(q, [])
        if [s for _, s in z] != expected:
            tie_bad += 1
            continue
        if z:
            kth = z[-1][1]
            above_r = {line for line, s in zip(lines, tanimoto(qfp)) if s > kth}
            if {t for t, s in z if s > kth} != above_r:
                tie_bad += 1
    print(f"tanimoto k=10 up to ties: {tie_bad} queries differ")
    failures += tie_bad

    # Substructure screening: same lines as zchem match without a screen.
    pindex = work / "pattern.zfp"
    run(
        [
            zchem,
            "index",
            "build",
            str(args.file),
            "-o",
            str(pindex),
            "--type",
            "pattern",
            "--threads",
            "0",
        ],
        check=False,
    )
    patterns = [
        "c1ccccc1O",
        "C(=O)[OH]",
        "[#7]~[#6](~[#8])",
        "c1ccc2ccccc2c1",
        "[NX3;H2]",
        "S(=O)(=O)N",
        "[Fe,Co,Ni]",
        "C1CCCCC1",
        "[#6]-[#9]",
        "*~*~*~*~*~*~*~*~*~*",
    ]
    sub_bad = 0
    for p in patterns:
        z = run(
            [
                zchem,
                "index",
                "search",
                str(pindex),
                "--query",
                p,
                "--substructure",
                "--threads",
                "0",
            ]
        ).stdout
        zl = sorted(int(line.split("\t")[2]) for line in z.splitlines()[1:])
        m = subprocess.run(
            [zchem, "match", "--count", p, str(args.file)],
            capture_output=True,
            text=True,
        ).stdout
        ml = sorted(
            n
            for n, line in enumerate(m.splitlines(), 1)
            if line.split("\t")[0] not in ("", "0")
        )
        indexed = set(lines)
        ml = [n for n in ml if n in indexed]
        if zl != ml:
            sub_bad += 1
            print(f"  substructure {p}: index {len(zl)} match {len(ml)}")
    print(f"substructure: {len(patterns)} patterns, {sub_bad} differ")
    failures += sub_bad

    # Information: zchem's Morgan bits against RDKit's generator.
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    by_line = dict(zip(lines, fps))
    differ = total = 0
    for number, smiles, _ in entries:
        if number not in by_line:
            continue
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        total += 1
        if gen.GetFingerprint(mol) != by_line[number]:
            differ += 1
    print(
        f"(information) Morgan fingerprints differing from RDKit's own: {differ} of {total}"
    )
    shutil.rmtree(work)
    print("check passed" if failures == 0 else f"check FAILED ({failures})")
    return 0 if failures == 0 else 1


# ---------------------------------------------------------------------------
# bench


def timed(cmd: list[str]) -> tuple[float, str]:
    t = time.perf_counter()
    p = subprocess.run(cmd, capture_output=True, text=True)
    elapsed = time.perf_counter() - t
    if p.returncode not in (0, 2):
        sys.exit(f"{' '.join(cmd)} failed: {p.stderr}")
    return elapsed, p.stderr


def search_rate(stderr: str) -> float:
    # "zchem index search: N queries in S s (R queries/s)"
    for line in stderr.splitlines():
        if "queries/s" in line:
            return float(line.rsplit("(", 1)[1].split()[0])
    return float("nan")


def bench(args: argparse.Namespace) -> None:
    zchem = args.zchem
    work = Path("work")
    index = work / "bench.zfp"
    n_lines = sum(1 for _ in args.file.open())
    cpus = os.cpu_count()
    rows = []
    for threads in ("1", "0"):
        best = min(
            timed(
                [
                    zchem,
                    "index",
                    "build",
                    str(args.file),
                    "-o",
                    str(index),
                    "--threads",
                    threads,
                ]
            )[0]
            for _ in range(args.repeat)
        )
        rows.append(
            (
                f"build ({'1 thread' if threads == '1' else f'{cpus} threads'})",
                f"{n_lines / best:,.0f} lines/s",
                f"{best:.2f} s",
            )
        )
    size = index.stat().st_size

    entries = read_smiles(args.file)
    rng = random.Random(args.seed)
    queries = rng.sample(entries, args.queries)
    qfile = work / "bench_queries.smi"
    qfile.write_text("".join(f"{s}\tq{i}\n" for i, (_, s, _) in enumerate(queries)))
    for mode, opts in (
        ("threshold 0.7", ["--threshold", "0.7"]),
        ("k=10", ["--k", "10"]),
    ):
        for threads in ("1", "0"):
            rate = max(
                search_rate(
                    timed(
                        [
                            zchem,
                            "index",
                            "search",
                            str(index),
                            "--queries",
                            str(qfile),
                            "--threads",
                            threads,
                            "--timing",
                            *opts,
                        ]
                    )[1]
                )
                for _ in range(args.repeat)
            )
            rows.append(
                (
                    f"search {mode}, {len(queries)} queries ({'1 thread' if threads == '1' else f'{cpus} threads'})",
                    f"{rate:,.1f} queries/s",
                    "",
                )
            )
        # One query on all threads (searchParallel).
        one = queries[0][1]
        t = min(
            timed(
                [
                    zchem,
                    "index",
                    "search",
                    str(index),
                    "--query",
                    one,
                    "--threads",
                    "0",
                    *opts,
                ]
            )[0]
            for _ in range(args.repeat)
        )
        rows.append(
            (
                f"search {mode}, one query, {cpus} threads (process time incl. open)",
                f"{1 / t:,.1f} queries/s",
                f"{t * 1000:.0f} ms",
            )
        )

    # RDKit: parsing and fingerprinting a sample, for the build rate.
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    sample = [s for _, s, _ in rng.sample(entries, min(50_000, len(entries)))]
    t = time.perf_counter()
    for s in sample:
        mol = Chem.MolFromSmiles(s)
        if mol is not None:
            gen.GetFingerprint(mol)
    rd_build = len(sample) / (time.perf_counter() - t)
    rows.append(
        (
            f"RDKit MolFromSmiles + Morgan fingerprint, {len(sample):,} lines (1 thread)",
            f"{rd_build:,.0f} lines/s",
            "",
        )
    )

    # RDKit: the same fingerprints in memory, BulkTanimotoSimilarity.
    dump = run([zchem, "index", "dump", str(index)]).stdout
    fps = [
        DataStructs.CreateFromFPSText(line.rsplit("\t", 1)[1])
        for line in dump.splitlines()
    ]
    qfp_out = run([zchem, "fp", str(qfile)], check=False).stdout.splitlines()
    qfps = [
        DataStructs.CreateFromFPSText(line.split("\t")[0])
        for line in qfp_out
        if line.split("\t")[0]
    ][: args.rdkit_queries]
    t = time.perf_counter()
    for q in qfps:
        scores = DataStructs.BulkTanimotoSimilarity(q, fps)
        _ = [s for s in scores if s >= 0.7]
    rd = len(qfps) / (time.perf_counter() - t)
    rows.append(
        (
            f"RDKit BulkTanimotoSimilarity, threshold 0.7, {len(qfps)} queries (1 thread)",
            f"{rd:,.1f} queries/s",
            "",
        )
    )

    print(
        f"corpus: {args.file} ({n_lines:,} lines), index {size / 2**20:.0f} MiB, {cpus} logical CPUs"
    )
    width = max(len(r[0]) for r in rows)
    for name, rate, extra in rows:
        print(f"{name:<{width}}  {rate:>20}  {extra}")
    index.unlink()


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--zchem", default=ZCHEM)
    sub = ap.add_subparsers(dest="command", required=True)
    c = sub.add_parser("corpus")
    c.add_argument("files", type=Path, nargs="+")
    c.add_argument("-o", "--output", type=Path, required=True)
    c.add_argument("--size", type=int, default=1_000_000)
    c.add_argument("--processes", type=int, default=os.cpu_count())
    k = sub.add_parser("check")
    k.add_argument("file", type=Path)
    k.add_argument("--queries", type=int, default=300)
    k.add_argument("--seed", type=int, default=1)
    b = sub.add_parser("bench")
    b.add_argument("file", type=Path)
    b.add_argument("--queries", type=int, default=1000)
    b.add_argument("--rdkit-queries", type=int, default=20)
    b.add_argument("--repeat", type=int, default=2)
    b.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    if args.command == "corpus":
        corpus(args)
        return 0
    if args.command == "check":
        return check(args)
    bench(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
