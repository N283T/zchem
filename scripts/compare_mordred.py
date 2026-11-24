#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["mordredcommunity", "rdkit"]
# ///
"""Differential test of `zchem mordred` against mordred (mordredcommunity).

For a fixed random sample of a SMILES file this computes mordred's 2D
descriptors (`Calculator(descriptors, ignore_3D=True)`) and the columns
`zchem mordred` prints, and compares every descriptor zchem implements:

- both missing (mordred `Missing`/`Error` or NaN, zchem an empty cell): agree;
- one missing and the other not: `missing` mismatch;
- both numbers: agree when |z - m| <= ABS_TOL + REL_TOL * |m|.

Tolerances: ABS_TOL = 1e-9 and REL_TOL = 1e-9, except for the families
whose values come from an eigen-decomposition (AdjacencyMatrix,
DistanceMatrix, DetourMatrix, BaryszMatrix, BCUT: zchem's solver against
LAPACK) and for Autocorrelation (centred sums that cancel), which use
REL_TOL = 1e-6. The last column, `max_rel`, is the largest relative
difference among the values that agree (of magnitude 1e-6 or more), so a
tolerance that is close to hiding something shows.

mordred is slow, so its results are cached under OUT (one TSV per file,
sample size, seed and family selection). The table lists, per mordred family,
how many descriptors zchem prints, the molecules compared and the number of
(molecule, descriptor) pairs that differ. Details go to
`OUT/STEM.mismatch.tsv` as `name<TAB>SMILES<TAB>descriptor<TAB>zchem<TAB>mordred`.
`--write-reference TSV` instead writes mordred's values for every SMILES of
the file (the unit test data of `src/mordred/tests.zig`).

Usage:
    uv run scripts/compare_mordred.py FILE.smi [--sample N] [--seed S]
        [--families A,B] [--nproc P] [--zchem PATH] [--out DIR] [--brief]
"""

from __future__ import annotations

import argparse
import hashlib
import math
import multiprocessing
import os
import random
import subprocess
import sys
import time
from pathlib import Path

ABS_TOL = 1e-9
REL_TOL = 1e-9
LOOSE_FAMILIES = {
    "AdjacencyMatrix",
    "DistanceMatrix",
    "DetourMatrix",
    "BaryszMatrix",
    "BCUT",
    "Autocorrelation",
}
LOOSE_REL_TOL = 1e-6

_calc = None


def _init_worker(families: list[str] | None) -> None:
    global _calc
    from mordred import Calculator, descriptors
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")
    _calc = Calculator(descriptors, ignore_3D=True)
    if families:
        _calc.descriptors = [d for d in _calc.descriptors if d.__module__.split(".")[-1] in families]


def _run_one(smiles: str) -> list[str] | None:
    import warnings

    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = _calc(mol)
    out = []
    for v in result.values():
        if hasattr(v, "error"):
            out.append("!" + type(v.error).__name__ + ":" + str(v.error).replace("\t", " ").replace("\n", " ")[:80])
        else:
            f = float(v)
            out.append("" if math.isnan(f) else repr(f))
    return out


def descriptor_table(families: list[str] | None) -> list[tuple[str, str]]:
    from mordred import Calculator, descriptors

    calc = Calculator(descriptors, ignore_3D=True)
    return [
        (d.__module__.split(".")[-1], str(d))
        for d in calc.descriptors
        if not families or d.__module__.split(".")[-1] in families
    ]


def mordred_reference(entries, families, nproc, path: Path) -> tuple[list[str], dict[str, list[str]], float]:
    if path.exists():
        lines = path.read_text().splitlines()
        header = lines[0].split("\t")
        elapsed = float(header[0].split("=")[1])
        rows = {}
        for line in lines[1:]:
            cells = line.split("\t")
            rows[cells[0]] = cells[1:]
        return header[1:], rows, elapsed
    names = [n for _, n in descriptor_table(families)]
    start = time.perf_counter()
    with multiprocessing.Pool(nproc, initializer=_init_worker, initargs=(families,)) as pool:
        results = pool.map(_run_one, [s for s, _ in entries], chunksize=8)
    elapsed = time.perf_counter() - start
    rows = {}
    with path.open("w") as f:
        f.write(f"time={elapsed:.3f}\t" + "\t".join(names) + "\n")
        for (_, name), r in zip(entries, results):
            if r is None:
                continue
            rows[name] = r
            f.write(name + "\t" + "\t".join(r) + "\n")
    return names, rows, elapsed


def run_zchem(zchem: str, smi: Path, wanted: set[str]) -> tuple[list[str], dict[str, list[str]], float]:
    """Runs `zchem mordred`, keeping only the columns in `wanted`."""
    start = time.perf_counter()
    rows = {}
    with subprocess.Popen(
        [zchem, "mordred", str(smi)],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
    ) as proc:
        header = proc.stdout.readline().rstrip("\n").split("\t")[1:]
        # The last header cell names the name column.
        if header and header[-1] == "name":
            header.pop()
        n = len(header)
        keep = [i for i, name in enumerate(header) if name in wanted]
        # SMILES, the values, then the name copied from the input line.
        for line in proc.stdout:
            cells = line.rstrip("\n").split("\t")
            rows[cells[n + 1]] = [cells[1 + i] for i in keep]
    elapsed = time.perf_counter() - start
    return [header[i] for i in keep], rows, elapsed


def write_reference(smiles: list[str], path: Path) -> None:
    """mordred's values for a few SMILES, for the unit test of src/mordred."""
    _init_worker(None)
    names = [n for _, n in descriptor_table(None)]
    with path.open("w") as f:
        f.write("smiles\t" + "\t".join(names) + "\n")
        for s in smiles:
            row = _run_one(s)
            f.write(s + "\t" + "\t".join("" if v.startswith("!") else v for v in row) + "\n")


def agree(z: str, m: str, rel: float) -> bool:
    z_missing = z == ""
    m_missing = m == "" or m.startswith("!")
    if z_missing or m_missing:
        return z_missing and m_missing
    zf, mf = float(z), float(m)
    if math.isinf(mf) or math.isinf(zf):
        return zf == mf
    return abs(zf - mf) <= ABS_TOL + rel * abs(mf)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("smiles", type=Path)
    ap.add_argument("--sample", type=int, default=3000, help="random sample size (0: whole file)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--families", default="", help="comma-separated mordred modules (default: all)")
    ap.add_argument("--nproc", type=int, default=os.cpu_count())
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/mordred"))
    ap.add_argument("--brief", action="store_true", help="table only, no example mismatches")
    ap.add_argument(
        "--write-reference",
        type=Path,
        help="write mordred's values for every SMILES of the file to this TSV and stop",
    )
    args = ap.parse_args()

    if args.write_reference:
        smiles = [line.split()[0] for line in args.smiles.read_text().splitlines() if line.split()]
        write_reference(smiles, args.write_reference)
        return 0

    families = [f for f in args.families.split(",") if f] or None
    args.out.mkdir(parents=True, exist_ok=True)
    entries = []
    for i, line in enumerate(args.smiles.read_text().splitlines()):
        parts = line.split()
        if parts:
            entries.append((parts[0], parts[1] if len(parts) > 1 else str(i)))
    if args.sample and args.sample < len(entries):
        idx = sorted(random.Random(args.seed).sample(range(len(entries)), args.sample))
        entries = [entries[i] for i in idx]
    smiles_of = {name: s for s, name in entries}

    families_tag = hashlib.sha1(",".join(sorted(families)).encode()).hexdigest()[:8] if families else ""
    tag = f"{args.smiles.stem}.n{args.sample}.s{args.seed}" + (f".f{families_tag}" if families else "")
    sample_path = args.out / f"{tag}.smi"
    sample_path.write_text("".join(f"{s}\t{n}\n" for s, n in entries))
    names, ref, ref_time = mordred_reference(entries, families, args.nproc, args.out / f"{tag}.ref.tsv")
    family_of = dict((n, f) for f, n in descriptor_table(None))

    z_names, z_rows, z_time = run_zchem(args.zchem, sample_path, set(names))
    z_col = {n: i for i, n in enumerate(z_names)}
    if [n for n in names if n in z_col] != z_names:
        print("zchem's descriptor order differs from mordred's", file=sys.stderr)
    unknown = [n for n in z_names if n not in family_of]
    if unknown:
        print(
            "zchem prints names mordred does not have:",
            " ".join(unknown[:10]),
            file=sys.stderr,
        )

    stats: dict[str, list[int]] = {}
    # Largest relative difference among the values that agree (of magnitude 1e-6 or more).
    max_rel: dict[str, float] = {}
    order: list[str] = []
    mismatch_lines = []
    molecules = [n for n in ref if n in z_rows]
    for j, name in enumerate(names):
        fam = family_of[name]
        if fam not in stats:
            # descriptors in mordred, implemented, mismatching pairs, molecules
            stats[fam] = [0, 0, 0, 0]
            max_rel[fam] = 0.0
            order.append(fam)
        st = stats[fam]
        st[0] += 1
        if name not in z_col:
            continue
        st[1] += 1
        st[3] = len(molecules)
        rel = LOOSE_REL_TOL if fam in LOOSE_FAMILIES else REL_TOL
        k = z_col[name]
        for mol in molecules:
            z = z_rows[mol][k]
            m = ref[mol][j]
            if not agree(z, m, rel):
                st[2] += 1
                mismatch_lines.append(f"{mol}\t{smiles_of[mol]}\t{name}\t{z}\t{m}\n")
            elif z != "" and m != "" and abs(float(m)) >= 1e-6 and not math.isinf(float(m)):
                max_rel[fam] = max(max_rel[fam], abs(float(z) - float(m)) / abs(float(m)))

    (args.out / f"{tag}.mismatch.tsv").write_text("".join(mismatch_lines))
    print(f"{'family':28} {'mordred':>7} {'zchem':>6} {'mols':>6} {'mismatch':>8} {'mols_bad':>8} {'max_rel':>8}")
    total = [0, 0, 0]
    bad_mols_of: dict[str, set[str]] = {}
    for line in mismatch_lines:
        mol, _, name = line.split("\t")[:3]
        bad_mols_of.setdefault(family_of[name], set()).add(mol)
    for fam in order:
        d, impl, mm, nm = stats[fam]
        total[0] += d
        total[1] += impl
        total[2] += mm
        if impl == 0:
            print(f"{fam:28} {d:7} {impl:6} {'-':>6} {'-':>8} {'-':>8}")
        else:
            bad = len(bad_mols_of.get(fam, ()))
            print(f"{fam:28} {d:7} {impl:6} {nm:6} {mm:8} {bad:8} {max_rel[fam]:8.1e}")
    print(f"{'total':28} {total[0]:7} {total[1]:6} {len(molecules):6} {total[2]:8}")
    print(f"mordred: {ref_time:.1f} s for {len(ref)} molecules (nproc={args.nproc}); zchem: {z_time:.2f} s, 1 thread")
    if not args.brief:
        shown: dict[str, int] = {}
        for line in mismatch_lines:
            name = line.split("\t")[2]
            if shown.get(name, 0) < 3:
                shown[name] = shown.get(name, 0) + 1
                print(line, end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
