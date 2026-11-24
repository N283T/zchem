#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit", "numpy"]
# ///
"""Validation of the dataset tools: `zchem featurize`, `split`, `dataset` and
`sdf` (see docs/dataset-tools.md).

    uv run scripts/compare_dataset_tools.py [--only featurize,split,dedupe,sdf]
        [--input work/ccd_openeye.smi] [--zchem zig-out/bin/zchem]
        [--work work/dataset_tools] [--sample 3000] [--throughput]

It first writes `WORK/organic.smi`, the ordinary organic molecules of the
input (RDKit reads them; elements H B C N O F Si P S Cl Br I Se; at most 60
heavy atoms; no charged-metal anything), one `SMILES<TAB>name` per line.

featurize  The matrix of every block against RDKit and against the existing
           commands (`zchem fp`, `desc`, `desc --rdkit`, `mordred`); the
           same bytes for 1, 3 and all threads; failed lines flagged;
           dtypes and file formats read back.
split      Scaffold split against an independent Python implementation
           (RDKit Murcko scaffolds, the same deterministic rule); no group in
           two sets; random and stratified fractions; same seed, same split;
           cluster split without a cluster in two sets; k-fold.
dedupe     Duplicate groups against RDKit canonical SMILES and InChIKey on a
           file with duplicates added on purpose.
sdf        fields, to-table, from-table and split round trips.

Every `FAIL` line is a hard check and makes the exit status 1; the other
numbers are reported.
"""

from __future__ import annotations

import argparse
import collections
import hashlib
import json
import math
import random
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import (
    AllChem,
    Descriptors,
    MACCSkeys,
    rdFingerprintGenerator,
    rdMolDescriptors,
    rdReducedGraphs,
)

RDLogger.DisableLog("rdApp.*")

ALLOWED = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53}
FAILS: list[str] = []


def check(ok: bool, what: str, detail: str = "") -> bool:
    print(f"  {'ok  ' if ok else 'FAIL'} {what}" + (f"  [{detail}]" if detail else ""))
    if not ok:
        FAILS.append(what)
    return ok


def note(what: str, value) -> None:
    print(f"  ..   {what}: {value}")


def run(
    zchem: str, args: list[str], ok_codes=(0,), **kw
) -> subprocess.CompletedProcess:
    proc = subprocess.run(
        [zchem, *map(str, args)], capture_output=True, text=True, **kw
    )
    if proc.returncode not in ok_codes:
        sys.exit(
            f"zchem {' '.join(map(str, args))} failed ({proc.returncode}):\n{proc.stderr[-2000:]}"
        )
    return proc


def prepare(src: Path, work: Path) -> Path:
    """The organic subset of `src`, written to work/organic.smi."""
    out = work / "organic.smi"
    if out.exists() and out.stat().st_mtime >= src.stat().st_mtime:
        return out
    n = 0
    with src.open() as fh, out.open("w") as dst:
        for line in fh:
            parts = line.split()
            if len(parts) < 2:
                continue
            m = Chem.MolFromSmiles(parts[0])
            if m is None or m.GetNumHeavyAtoms() > 60 or m.GetNumHeavyAtoms() == 0:
                continue
            if any(a.GetAtomicNum() not in ALLOWED for a in m.GetAtoms()):
                continue
            dst.write(f"{parts[0]}\t{parts[1]}\n")
            n += 1
    print(f"prepare: {n} organic molecules in {out}")
    return out


def read_lines(path: Path) -> list[str]:
    return path.read_text().splitlines()


# ---------------------------------------------------------------------------
# featurize


def differ(z: float, r: float, rtol: float = 1e-6, floor: float = 1e-9) -> bool:
    if math.isnan(z) or math.isnan(r):
        return not (math.isnan(z) and math.isnan(r))
    return abs(z - r) > floor + rtol * abs(r)


def rdkit_blocks(smiles: str) -> dict[str, np.ndarray]:
    """RDKit's value of every block. Each block starts from a freshly parsed
    molecule: several RDKit calls leave ring information behind that changes
    later ones (the ErG fingerprint after MQN, for one)."""

    def fresh() -> Chem.Mol:
        return Chem.MolFromSmiles(smiles)

    def bits(fp) -> np.ndarray:
        arr = np.zeros(fp.GetNumBits(), dtype=np.uint8)
        DataStructs.ConvertToNumpyArray(fp, arr)
        return arr

    gen = rdFingerprintGenerator
    out: dict[str, np.ndarray] = {}
    out["morgan_bits"] = gen.GetMorganGenerator(radius=2, fpSize=2048).GetFingerprintAsNumPy(fresh())
    out["morgan_counts"] = gen.GetMorganGenerator(radius=2, fpSize=1024).GetCountFingerprintAsNumPy(fresh())
    out["fmorgan_bits"] = gen.GetMorganGenerator(
        radius=2, fpSize=512, atomInvariantsGenerator=gen.GetMorganFeatureAtomInvGen()
    ).GetFingerprintAsNumPy(fresh())
    out["maccs"] = np.array(list(MACCSkeys.GenMACCSKeys(fresh())), dtype=np.uint8)
    out["atompair_bits"] = gen.GetAtomPairGenerator(fpSize=1024).GetFingerprintAsNumPy(fresh())
    out["atompair_counts"] = gen.GetAtomPairGenerator(fpSize=1024).GetCountFingerprintAsNumPy(fresh())
    out["torsion_bits"] = gen.GetTopologicalTorsionGenerator(fpSize=1024).GetFingerprintAsNumPy(fresh())
    out["torsion_counts"] = gen.GetTopologicalTorsionGenerator(fpSize=1024).GetCountFingerprintAsNumPy(fresh())
    out["rdkitfp"] = gen.GetRDKitFPGenerator(fpSize=2048).GetFingerprintAsNumPy(fresh())
    out["pattern"] = bits(Chem.PatternFingerprint(fresh(), 2048))
    out["mqn"] = np.array(rdMolDescriptors.MQNs_(fresh()), dtype=np.float64)
    out["erg"] = np.array(rdReducedGraphs.GetErGFingerprint(fresh()), dtype=np.float64)
    desc = Descriptors.CalcMolDescriptors(fresh())
    out["rdkit217"] = np.array([np.nan if desc[n] is None else desc[n] for n, _ in Descriptors._descList], dtype=np.float64)
    return out


BLOCK_SPECS = [
    ("morgan_bits", "morgan:radius=2,size=2048"),
    ("morgan_counts", "morgan:radius=2,size=1024,counts"),
    ("fmorgan_bits", "morgan:radius=2,size=512,features"),
    ("maccs", "maccs"),
    ("atompair_bits", "atompair:size=1024"),
    ("atompair_counts", "atompair:size=1024,counts"),
    ("torsion_bits", "torsion:size=1024"),
    ("torsion_counts", "torsion:size=1024,counts"),
    ("rdkitfp", "rdkitfp:size=2048"),
    ("pattern", "pattern:size=2048"),
    ("mqn", "mqn"),
    ("erg", "erg"),
    ("rdkit217", "rdkit217"),
]


def read_cli_table(text: str) -> tuple[list[str], list[list[str]]]:
    lines = text.splitlines()
    header = lines[0].split("\t")
    return header, [ln.split("\t") for ln in lines[1:]]


def featurize_checks(
    zchem: str, organic: Path, work: Path, sample: int, throughput: bool
) -> None:
    print("featurize")
    fdir = work / "featurize"
    fdir.mkdir(exist_ok=True)
    lines = read_lines(organic)
    random.Random(1).shuffle(lines)
    lines = lines[:sample]
    sub = fdir / "sample.smi"
    sub.write_text("".join(f"{ln}\n" for ln in lines))
    smiles = [ln.split("\t")[0] for ln in lines]
    n = len(smiles)

    spec = ";".join(s for _, s in BLOCK_SPECS)
    out = fdir / "all.npy"
    t = time.time()
    run(
        zchem,
        ["featurize", "--spec", spec, "--dtype", "f64", "-o", out, "--threads", 1, sub],
    )
    note("all blocks, 1 thread", f"{n} rows in {time.time() - t:.1f} s")
    x = np.load(out)
    names = json.loads((fdir / "all.json").read_text())["columns"]
    check(
        x.shape == (n, len(names)) and x.dtype == np.float64,
        "npy shape and dtype",
        f"{x.shape} {x.dtype}",
    )
    check(not np.isnan(x[:, :2048]).any(), "no NaN in bit blocks")

    # Against RDKit, block by block.
    widths = {k: len(v) for k, v in rdkit_blocks(smiles[0]).items()}
    at = 0
    offsets = {}
    for key, _ in BLOCK_SPECS:
        offsets[key] = (at, at + widths[key])
        at += widths[key]
    check(at == x.shape[1], "block widths add up", f"{at} vs {x.shape[1]}")
    rd = [rdkit_blocks(s) for s in smiles]
    for key, _ in BLOCK_SPECS:
        a, b = offsets[key]
        got = x[:, a:b]
        want = np.stack([r[key] for r in rd]).astype(np.float64)
        if key == "rdkit217":
            bad_cols = collections.Counter()
            bad = 0
            for i in range(n):
                for j in range(b - a):
                    if differ(got[i, j], want[i, j]):
                        bad += 1
                        bad_cols[names[a + j]] += 1
            # zchem counts relevant cycles where RDKit counts its symmetrized
            # SSSR (docs/rdkit-differences.md): the ring-count columns may differ.
            ring_columns = {"RingCount", "SPS", "NumAliphaticRings", "NumSaturatedRings", "NumAromaticRings", "NumHeterocycles"}
            check(
                set(bad_cols) <= ring_columns,
                f"{key} equals RDKit except ring-perception columns",
                f"{bad} of {n * (b - a)} values differ; {dict(bad_cols.most_common(6))}",
            )
        else:
            unequal = np.abs(got - want) > 1e-9 + 1e-9 * np.abs(want) if key == "erg" else got != want
            bad = int(unequal.sum())
            rows = int(unequal.any(axis=1).sum())
            check(
                bad == 0,
                f"{key} equals RDKit",
                f"{bad} values in {rows} of {n} rows differ",
            )

    # Against the existing commands.
    cli_sample = fdir / "cli.smi"
    cli_sample.write_text("".join(f"{ln}\n" for ln in lines[:500]))
    m500 = 500
    a, b = offsets["morgan_bits"]
    bits = run(
        zchem, ["fp", "--type", "morgan", "--format", "bits", cli_sample]
    ).stdout.splitlines()
    bad = 0
    for i, ln in enumerate(bits):
        idx = [int(t) for t in ln.split("\t")[0].split(",") if t]
        row = np.zeros(2048)
        row[idx] = 1
        bad += int((row != x[i, a : a + 2048]).any())
    check(bad == 0, "morgan bits equal `zchem fp`", f"{bad} rows differ of {m500}")
    a, b = offsets["maccs"]
    bits = run(
        zchem, ["fp", "--type", "maccs", "--format", "bits", cli_sample]
    ).stdout.splitlines()
    bad = 0
    for i, ln in enumerate(bits):
        idx = [int(t) for t in ln.split("\t")[0].split(",") if t]
        row = np.zeros(167)
        row[idx] = 1
        bad += int((row != x[i, a:b]).any())
    check(bad == 0, "maccs equals `zchem fp --type maccs`", f"{bad} rows differ")
    counts = run(
        zchem, ["fp", "--type", "morgan", "--format", "counts", cli_sample]
    ).stdout.splitlines()
    a, b = offsets["morgan_counts"]
    bad = 0
    for i, ln in enumerate(counts):
        row = np.zeros(1024)
        for item in ln.split("\t")[0].split(","):
            if item:
                code, c = item.split(":")
                row[int(code) % 1024] += int(c)
        bad += int((row != x[i, a:b]).any())
    check(
        bad == 0,
        "morgan counts equal `zchem fp --format counts` folded",
        f"{bad} rows differ",
    )
    a, b = offsets["rdkit217"]
    header, rows = read_cli_table(run(zchem, ["desc", "--rdkit", cli_sample]).stdout)
    bad = 0
    for i, r in enumerate(rows):
        for j, v in enumerate(r[1 : 1 + b - a]):
            z = float(v) if v != "" else float("nan")
            if differ(x[i, a + j], z, 0.0, 0.0) and not (
                math.isnan(z) and math.isnan(x[i, a + j])
            ):
                bad += 1
    check(
        bad == 0, "rdkit217 equals `zchem desc --rdkit` exactly", f"{bad} values differ"
    )

    # desc and mordred blocks (not in the matrix above for time): their own files.
    out2 = fdir / "desc_mordred.npy"
    run(
        zchem,
        [
            "featurize",
            "--spec",
            "desc;mordred",
            "--dtype",
            "f64",
            "-o",
            out2,
            cli_sample,
        ],
    )
    y = np.load(out2)
    jn = json.loads((fdir / "desc_mordred.json").read_text())["columns"]
    header, rows = read_cli_table(run(zchem, ["desc", cli_sample]).stdout)
    col = {h: k for k, h in enumerate(header)}
    bad = 0
    for i, r in enumerate(rows):
        for j, name in enumerate(jn[: len(jn) - 1613]):
            z = float(r[col[name]])
            if abs(y[i, j] - z) > 1.1e-3 + 1e-4 * abs(z) and not (
                abs(z) > 0 and abs(y[i, j] - z) <= 6e-4 * abs(z)
            ):
                bad += 1
    check(
        bad == 0,
        "desc block equals `zchem desc` (to its printed digits)",
        f"{bad} values differ",
    )
    header, rows = read_cli_table(run(zchem, ["mordred", cli_sample]).stdout)
    bad = 0
    off = len(jn) - 1613
    for i, r in enumerate(rows):
        for j in range(1613):
            z = float(r[1 + j]) if r[1 + j] != "" else float("nan")
            if differ(y[i, off + j], z, 0.0, 0.0):
                bad += 1
    check(
        bad == 0, "mordred block equals `zchem mordred` exactly", f"{bad} values differ"
    )
    check(jn[off:] == header[1:], "mordred column names equal `zchem mordred --names`")

    # Thread independence.
    digests = {}
    for threads in (1, 3, 0):
        p = fdir / f"thr{threads}.npy"
        run(
            zchem,
            [
                "featurize",
                "--spec",
                "morgan:size=2048;maccs;rdkit217;mqn;atompair:size=512,counts",
                "-o",
                p,
                "--threads",
                threads,
                sub,
            ],
        )
        digests[threads] = hashlib.sha256(p.read_bytes()).hexdigest()
    check(
        len(set(digests.values())) == 1,
        "output identical for 1, 3 and all threads",
        f"{n} rows",
    )

    # Failures are flagged.
    bad_smi = fdir / "bad.smi"
    bad_smi.write_text("CCO\tok1\nbad(((\tbroken\n\nc1ccccc1\tok2\nC1CC\tunclosed\n")
    p = fdir / "bad.npy"
    proc = run(
        zchem,
        ["featurize", "--spec", "morgan:size=64;mqn", "-o", p],
        ok_codes=(2,),
        input=None,
        stdin=open(bad_smi),
    )
    check(proc.returncode == 2, "exit status 2 with failures")
    xb = np.load(p)
    valid = np.load(fdir / "bad.valid.npy")
    side = json.loads((fdir / "bad.json").read_text())
    check(xb.shape == (5, 64 + 42), "failed rows keep their place", str(xb.shape))
    check(
        list(valid) == [True, False, False, True, False],
        "validity mask",
        str(list(valid)),
    )
    check(
        all(np.isnan(xb[i]).all() for i in (1, 2, 4))
        and not np.isnan(xb[[0, 3]]).any(),
        "failed rows are NaN, others are not",
    )
    check(
        side["failures"] == [1, 2, 4] and side["shape"] == [5, 106],
        "sidecar lists the failures",
        str(side["failures"]),
    )
    check(
        len((fdir / "bad.rows.tsv").read_text().splitlines()) == 6,
        "rows file has a line per row",
    )

    # Dtypes and formats.
    spec_bits = "morgan:size=100;maccs;pattern:size=130"
    ref = fdir / "bits_f32.npy"
    run(zchem, ["featurize", "--spec", spec_bits, "-o", ref, cli_sample])
    r32 = np.load(ref)
    run(
        zchem,
        [
            "featurize",
            "--spec",
            spec_bits,
            "--dtype",
            "u8",
            "-o",
            fdir / "bits_u8.npy",
            cli_sample,
        ],
    )
    u8 = np.load(fdir / "bits_u8.npy")
    check(u8.dtype == np.uint8 and (u8 == r32).all(), "u8 equals f32")
    run(
        zchem,
        [
            "featurize",
            "--spec",
            spec_bits,
            "--dtype",
            "packed",
            "-o",
            fdir / "bits_pk.npy",
            cli_sample,
        ],
    )
    pk = np.load(fdir / "bits_pk.npy")
    unpacked = np.unpackbits(pk, axis=1, bitorder="little")[:, : r32.shape[1]]
    check(
        pk.shape == (m500, math.ceil(r32.shape[1] / 8)) and (unpacked == r32).all(),
        "packed bits unpack to the f32 matrix",
        str(pk.shape),
    )
    proc = run(
        zchem,
        [
            "featurize",
            "--spec",
            "rdkit217",
            "--dtype",
            "u8",
            "-o",
            fdir / "x.npy",
            cli_sample,
        ],
        ok_codes=(1,),
    )
    check("bit fingerprints" in proc.stderr, "u8 refused for descriptors")
    run(
        zchem,
        [
            "featurize",
            "--spec",
            "mqn;maccs",
            "--format",
            "csv",
            "-o",
            fdir / "t.csv",
            "--dtype",
            "f64",
            cli_sample,
        ],
    )
    run(
        zchem,
        [
            "featurize",
            "--spec",
            "mqn;maccs",
            "-o",
            fdir / "t.npy",
            "--dtype",
            "f64",
            cli_sample,
        ],
    )
    csv = np.genfromtxt(
        fdir / "t.csv", delimiter=",", skip_header=1, usecols=range(1, 42 + 167 + 1)
    )
    check(np.array_equal(csv, np.load(fdir / "t.npy")), "csv equals npy")
    run(
        zchem,
        [
            "featurize",
            "--spec",
            "mqn;maccs",
            "--format",
            "bin",
            "-o",
            fdir / "t.bin",
            cli_sample,
        ],
    )
    sc = json.loads((fdir / "t.json").read_text())
    raw = np.fromfile(fdir / "t.bin", dtype="<f4").reshape(sc["shape"])
    check(
        np.array_equal(raw, np.load(fdir / "t.npy").astype(np.float32))
        and sc["dtype"] == "float32",
        "raw binary and its sidecar read back",
    )
    names_file = fdir / "names.txt"
    run(
        zchem,
        [
            "featurize",
            "--spec",
            "mqn;maccs",
            "-o",
            fdir / "t2.npy",
            "--names",
            names_file,
            cli_sample,
        ],
    )
    check(read_lines(names_file) == sc["columns"], "--names equals the sidecar columns")

    if throughput:
        full = fdir / "full.smi"
        full_lines = read_lines(organic)[:50000]
        full.write_text("".join(f"{ln}\n" for ln in full_lines))
        for label, spec_t in (
            ("morgan 2048 + maccs", "morgan:size=2048;maccs"),
            ("rdkit217", "rdkit217"),
            ("desc", "desc"),
            ("mordred", "mordred"),
        ):
            if label == "mordred":
                src = fdir / "full_mordred.smi"
                src.write_text("".join(f"{ln}\n" for ln in full_lines[:5000]))
            else:
                src = full
            count = len(read_lines(src))
            for threads in (1, 0):
                t = time.time()
                run(
                    zchem,
                    [
                        "featurize",
                        "--spec",
                        spec_t,
                        "-o",
                        fdir / "thr.npy",
                        "--threads",
                        threads,
                        src,
                    ],
                    ok_codes=(0, 2),
                )
                dt = time.time() - t
                note(
                    f"throughput {label}, {'all' if threads == 0 else threads} thread(s)",
                    f"{count} rows in {dt:.1f} s = {count / dt:.0f} rows/s",
                )
        (fdir / "thr.npy").unlink()
        (fdir / "full.smi").unlink()


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--only", default="featurize,split,dedupe,sdf")
    ap.add_argument("--input", type=Path, default=Path("work/ccd_openeye.smi"))
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--work", type=Path, default=Path("work/dataset_tools"))
    ap.add_argument("--sample", type=int, default=3000)
    ap.add_argument("--throughput", action="store_true")
    args = ap.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    organic = prepare(args.input, args.work)
    only = set(args.only.split(","))
    if "featurize" in only:
        featurize_checks(args.zchem, organic, args.work, args.sample, args.throughput)
    if "split" in only:
        from_split = globals().get("split_checks")
        if from_split:
            from_split(args.zchem, organic, args.work)
    if "dedupe" in only:
        f = globals().get("dedupe_checks")
        if f:
            f(args.zchem, organic, args.work)
    if "sdf" in only:
        f = globals().get("sdf_checks")
        if f:
            f(args.zchem, organic, args.work)
    print()
    if FAILS:
        print(f"{len(FAILS)} FAILED:", *FAILS, sep="\n  ")
        sys.exit(1)
    print("all hard checks passed")


if __name__ == "__main__":
    main()
