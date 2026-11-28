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
heavy atoms; no charged-metal anything), one `SMILES<TAB>name` per line,
leaving out the inputs whose marks on the bridgeheads of an achiral cage
zchem drops ("Cage bridgeheads" in docs/rdkit-differences.md: RDKit's
InChI and stereocentre counts keep them).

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
import time
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import (
    Descriptors,
    MACCSkeys,
    rdFingerprintGenerator,
    rdMolDescriptors,
    rdReducedGraphs,
)

from compare_rdkit import cage_input_texts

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


def run(zchem: str, args: list[str], ok_codes=(0,), **kw) -> subprocess.CompletedProcess:
    proc = subprocess.run([zchem, *map(str, args)], capture_output=True, text=True, **kw)
    if proc.returncode not in ok_codes:
        sys.exit(f"zchem {' '.join(map(str, args))} failed ({proc.returncode}):\n{proc.stderr[-2000:]}")
    return proc


def prepare(zchem: str, src: Path, work: Path) -> Path:
    """The organic subset of `src` without cage inputs, written to
    work/organic_nocage.smi."""
    out = work / "organic_nocage.smi"
    if out.exists() and out.stat().st_mtime >= src.stat().st_mtime:
        return out
    rows: list[tuple[str, str]] = []
    with src.open() as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 2:
                continue
            m = Chem.MolFromSmiles(parts[0])
            if m is None or m.GetNumHeavyAtoms() > 60 or m.GetNumHeavyAtoms() == 0:
                continue
            if any(a.GetAtomicNum() not in ALLOWED for a in m.GetAtoms()):
                continue
            rows.append((parts[0], parts[1]))
    cages = cage_input_texts(zchem, [smi for smi, _ in rows])
    with out.open("w") as dst:
        for i, (smi, name) in enumerate(rows):
            if i not in cages:
                dst.write(f"{smi}\t{name}\n")
    print(f"prepare: {len(rows) - len(cages)} organic molecules in {out} ({len(cages)} cage inputs left out)")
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
    out["rdkit217"] = np.array(
        [np.nan if desc[n] is None else desc[n] for n, _ in Descriptors._descList], dtype=np.float64
    )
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


def featurize_checks(zchem: str, organic: Path, work: Path, sample: int, throughput: bool) -> None:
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
            ring_columns = {
                "RingCount",
                "SPS",
                "NumAliphaticRings",
                "NumSaturatedRings",
                "NumAromaticRings",
                "NumHeterocycles",
            }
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
    bits = run(zchem, ["fp", "--type", "morgan", "--format", "bits", cli_sample]).stdout.splitlines()
    bad = 0
    for i, ln in enumerate(bits):
        idx = [int(t) for t in ln.split("\t")[0].split(",") if t]
        row = np.zeros(2048)
        row[idx] = 1
        bad += int((row != x[i, a : a + 2048]).any())
    check(bad == 0, "morgan bits equal `zchem fp`", f"{bad} rows differ of {m500}")
    a, b = offsets["maccs"]
    bits = run(zchem, ["fp", "--type", "maccs", "--format", "bits", cli_sample]).stdout.splitlines()
    bad = 0
    for i, ln in enumerate(bits):
        idx = [int(t) for t in ln.split("\t")[0].split(",") if t]
        row = np.zeros(167)
        row[idx] = 1
        bad += int((row != x[i, a:b]).any())
    check(bad == 0, "maccs equals `zchem fp --type maccs`", f"{bad} rows differ")
    counts = run(zchem, ["fp", "--type", "morgan", "--format", "counts", cli_sample]).stdout.splitlines()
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
            if differ(x[i, a + j], z, 0.0, 0.0) and not (math.isnan(z) and math.isnan(x[i, a + j])):
                bad += 1
    check(bad == 0, "rdkit217 equals `zchem desc --rdkit` exactly", f"{bad} values differ")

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
            if abs(y[i, j] - z) > 1.1e-3 + 1e-4 * abs(z) and not (abs(z) > 0 and abs(y[i, j] - z) <= 6e-4 * abs(z)):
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
    check(bad == 0, "mordred block equals `zchem mordred` exactly", f"{bad} values differ")
    # The table ends with a `name` column for the rest of the input line.
    names = header[1:-1] if header and header[-1] == "name" else header[1:]
    check(jn[off:] == names, "mordred column names equal `zchem mordred --names`")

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
        all(np.isnan(xb[i]).all() for i in (1, 2, 4)) and not np.isnan(xb[[0, 3]]).any(),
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
    csv = np.genfromtxt(fdir / "t.csv", delimiter=",", skip_header=1, usecols=range(1, 42 + 167 + 1))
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
        np.array_equal(raw, np.load(fdir / "t.npy").astype(np.float32)) and sc["dtype"] == "float32",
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


# ---------------------------------------------------------------------------
# split

MURCKO_HELPER = """
import sys
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold
RDLogger.DisableLog("rdApp.*")
src, dst = sys.argv[1], sys.argv[2]
with open(src) as fh, open(dst, "w") as out:
    for line in fh:
        m = Chem.MolFromSmiles(line.split()[0])
        try:
            sc = MurckoScaffold.GetScaffoldForMol(m)
            plain = Chem.MolToSmiles(sc, isomericSmiles=False)
            try:
                generic = Chem.MolToSmiles(MurckoScaffold.MakeScaffoldGeneric(sc), isomericSmiles=False)
            except Exception:
                generic = "ERR"
        except Exception:
            plain = generic = "ERR"
        out.write(plain + "\\t" + generic + "\\n")
"""


def murcko_oracle(smiles: list[str], work: Path) -> tuple[list[str], list[str]]:
    """RDKit's Murcko and generic scaffold (no stereo) of every SMILES. RDKit
    2026.09.2's own MurckoDecompose raises, so RDKit 2025.9.1 runs in a child
    process (the same algorithm; see scripts/compare_scaffold.py)."""
    inp, out = work / "murcko_in.smi", work / "murcko_out.tsv"
    inp.write_text("".join(f"{s}\n" for s in smiles))
    helper = work / "murcko_helper.py"
    helper.write_text(MURCKO_HELPER)
    probe = subprocess.run(
        [
            "uv",
            "run",
            "--no-project",
            "--with",
            "rdkit==2025.9.1",
            "python",
            str(helper),
            str(inp),
            str(out),
        ],
        capture_output=True,
        text=True,
    )
    if probe.returncode != 0:
        sys.exit(f"Murcko oracle failed:\n{probe.stderr[-1500:]}")
    rows = [ln.split("\t") for ln in out.read_text().split("\n")[: len(smiles)]]
    return [r[0] for r in rows], [r[1] for r in rows]


def deepchem_split(labels: list[str], fractions: tuple[float, float, float]) -> list[int]:
    """DeepChem's ScaffoldSplitter rule over groups ordered by (size desc,
    label), with the tiny offset docs/dataset-tools.md describes."""
    n = len(labels)
    groups: dict[str, list[int]] = collections.defaultdict(list)
    for i, lab in enumerate(labels):
        groups[lab].append(i)
    train_cut = fractions[0] * n + 1e-9
    valid_cut = (fractions[0] + fractions[1]) * n + 1e-9
    out = [0] * n
    train = valid = 0
    for lab in sorted(groups, key=lambda g: (-len(groups[g]), g)):
        members = groups[lab]
        if train + len(members) > train_cut:
            if train + valid + len(members) > valid_cut:
                dest = 2
            else:
                dest = 1
                valid += len(members)
        else:
            dest = 0
            train += len(members)
        for i in members:
            out[i] = dest
    return out


def group_kfold(labels: list[str], k: int) -> list[int]:
    groups: dict[str, list[int]] = collections.defaultdict(list)
    for i, lab in enumerate(labels):
        groups[lab].append(i)
    sizes = [0] * k
    out = [0] * len(labels)
    for lab in sorted(groups, key=lambda g: (-len(groups[g]), g)):
        f = min(range(k), key=lambda j: (sizes[j], j))
        sizes[f] += len(groups[lab])
        for i in groups[lab]:
            out[i] = f
    return out


def read_tsv(path: Path) -> list[list[str]]:
    return [ln.split("\t") for ln in path.read_text().splitlines()]


def run_split(
    zchem: str, src: Path, tag: str, fdir: Path, args: list, groups=False
) -> tuple[list[str], list[str] | None]:
    assign = fdir / f"{tag}.assign.tsv"
    cmd = ["split", *args, "--assign", assign, src]
    if groups:
        cmd[1:1] = ["--groups", fdir / f"{tag}.groups.tsv"]
    run(zchem, cmd, ok_codes=(0, 2))
    sets = [r[-1] for r in read_tsv(assign)]
    labels = [r[1] if len(r) > 1 else "" for r in read_tsv(fdir / f"{tag}.groups.tsv")] if groups else None
    return sets, labels


def shuffled_copy(src: Path, dst: Path, seed: int) -> list[str]:
    """The file with its lines shuffled and every SMILES in a random atom
    order; returns the names in the new order."""
    rows = [ln.split("\t") for ln in read_lines(src)]
    random.Random(seed).shuffle(rows)
    with dst.open("w") as fh:
        for r in rows:
            m = Chem.MolFromSmiles(r[0])
            fh.write(Chem.MolToSmiles(m, doRandom=True) + "\t" + "\t".join(r[1:]) + "\n")
    return [r[1] for r in rows]


def partition_errors(z: list[str], r: list[str]) -> int:
    """Molecules whose group differs: labels of one side that map to several
    labels of the other."""
    z2r: dict[str, collections.Counter] = collections.defaultdict(collections.Counter)
    r2z: dict[str, collections.Counter] = collections.defaultdict(collections.Counter)
    for a, b in zip(z, r):
        z2r[a][b] += 1
        r2z[b][a] += 1
    bad = 0
    for c in z2r.values():
        bad += sum(c.values()) - max(c.values())
    for c in r2z.values():
        bad += sum(c.values()) - max(c.values())
    return bad


# RDKit writes lone-pair centres with ring-closure digits the way its own reader reads them.
RD = ["--smiles-dialect", "rdkit"]
SET_NUMBER = {"train": 0, "valid": 1, "test": 2}


def split_checks(zchem: str, organic: Path, work: Path) -> None:
    print("split")
    fdir = work / "split"
    fdir.mkdir(exist_ok=True)
    rows = [ln.split("\t") for ln in read_lines(organic)]
    smiles = [r[0] for r in rows]
    names = [r[1] for r in rows]
    n = len(rows)
    frac = (0.8, 0.1, 0.1)

    # --- scaffold split
    murcko, generic = murcko_oracle(smiles, work)
    sets, labels = run_split(zchem, organic, "scaffold", fdir, ["--method", "scaffold"], groups=True)
    check(len(sets) == n, "assign file has a line per input line")
    bad = partition_errors(labels, murcko)
    check(
        bad == 0,
        "scaffold groups equal RDKit Murcko groups",
        f"{len(set(labels))} groups, {bad} molecules differ",
    )
    want = deepchem_split(labels, frac)
    got = [SET_NUMBER[s] for s in sets]
    check(
        want == got,
        "scaffold assignment equals the independent DeepChem-rule implementation",
        f"{sum(a != b for a, b in zip(want, got))} differ",
    )
    where: dict[str, set] = collections.defaultdict(set)
    for lab, g in zip(murcko, got):
        where[lab].add(g)
    check(all(len(v) == 1 for v in where.values()), "no RDKit scaffold is in two sets")
    counts = [got.count(k) for k in range(3)]
    biggest = max(collections.Counter(labels).values())
    note("scaffold split sizes", f"{counts} of {n} (largest group {biggest})")
    check(
        all(abs(counts[k] - frac[k] * n) <= biggest for k in range(3)),
        "fractions within one group of the target",
    )
    note("scaffold groups", f"{len(set(labels))}, acyclic {labels.count('')}")

    sets_g, labels_g = run_split(
        zchem,
        organic,
        "generic",
        fdir,
        ["--method", "scaffold", "--generic"],
        groups=True,
    )
    ok_rows = [i for i in range(n) if generic[i] != "ERR"]
    bad = partition_errors([labels_g[i] for i in ok_rows], [generic[i] for i in ok_rows])
    check(
        bad == 0,
        "generic scaffold groups equal RDKit MakeScaffoldGeneric groups",
        f"{len(set(labels_g))} groups, {len(ok_rows)} compared, {bad} differ",
    )
    got_g = [SET_NUMBER[s] for s in sets_g]
    check(
        deepchem_split(labels_g, frac) == got_g,
        "generic scaffold assignment equals the independent implementation",
    )

    # --- order independence: shuffled lines, random atom orders
    shuf = fdir / "shuffled.smi"
    shuf_names = shuffled_copy(organic, shuf, 5)
    sets_s, _ = run_split(zchem, shuf, "scaffold_shuffled", fdir, ["--method", "scaffold", *RD])
    by_name = dict(zip(names, sets))
    diff = sum(by_name[nm] != s for nm, s in zip(shuf_names, sets_s))
    check(
        diff == 0,
        "scaffold split independent of line and atom order",
        f"{diff} molecules differ",
    )

    # --- balanced scaffold split
    sets_b, _ = run_split(
        zchem,
        organic,
        "balanced",
        fdir,
        ["--method", "scaffold-balanced", "--seed", "3"],
    )
    sets_b2, _ = run_split(
        zchem,
        organic,
        "balanced2",
        fdir,
        ["--method", "scaffold-balanced", "--seed", "3"],
    )
    sets_b3, _ = run_split(
        zchem,
        organic,
        "balanced3",
        fdir,
        ["--method", "scaffold-balanced", "--seed", "4"],
    )
    check(sets_b == sets_b2, "balanced scaffold split: same seed, same split")
    check(sets_b != sets_b3, "balanced scaffold split: another seed, another split")
    where = collections.defaultdict(set)
    for lab, s in zip(murcko, sets_b):
        where[lab].add(s)
    check(
        all(len(v) == 1 for v in where.values()),
        "balanced: no RDKit scaffold in two sets",
    )
    cb = collections.Counter(sets_b)
    note("balanced scaffold sizes", dict(cb))
    check(
        abs(cb["train"] - 0.8 * n) <= biggest and abs(cb["valid"] - 0.1 * n) <= biggest,
        "balanced: fractions within one group",
    )
    sets_bs, _ = run_split(
        zchem,
        shuf,
        "balanced_shuffled",
        fdir,
        ["--method", "scaffold-balanced", "--seed", "3", *RD],
    )
    by_name = dict(zip(names, sets_b))
    diff = sum(by_name[nm] != s for nm, s in zip(shuf_names, sets_bs))
    check(
        diff == 0,
        "balanced scaffold split independent of line and atom order",
        f"{diff} differ",
    )

    # --- random
    sets_r, _ = run_split(zchem, organic, "random", fdir, ["--method", "random", "--seed", "11"])
    sets_r2, _ = run_split(zchem, organic, "random2", fdir, ["--method", "random", "--seed", "11"])
    sets_r3, _ = run_split(zchem, organic, "random3", fdir, ["--method", "random", "--seed", "12"])
    cr = collections.Counter(sets_r)
    check(
        abs(cr["train"] - 0.8 * n) <= 1 and abs(cr["valid"] - 0.1 * n) <= 1 and abs(cr["test"] - 0.1 * n) <= 1,
        "random fractions exact to one molecule",
        str(dict(cr)),
    )
    check(
        sets_r == sets_r2 and sets_r != sets_r3,
        "random: same seed same split, other seed another",
    )
    heavy = np.array([Chem.MolFromSmiles(s).GetNumHeavyAtoms() for s in smiles], dtype=float)
    z_max = 0.0
    for k in ("train", "valid", "test"):
        idx = np.array([s == k for s in sets_r])
        se = heavy.std() / math.sqrt(idx.sum()) * math.sqrt(1 - idx.mean())
        z_max = max(z_max, abs(heavy[idx].mean() - heavy.mean()) / se)
    check(
        z_max < 4,
        "random split: mean heavy-atom count of every set within 4 standard errors",
        f"max z = {z_max:.2f}",
    )
    # The random split ranks molecules by a hash of their canonical SMILES, so it
    # is as order independent as the canonical SMILES: those of a few bridgehead
    # amines with a stereo mark depend on the atom order of the input, so leave
    # them out of this comparison and report how many there are.
    canon_a = run(zchem, ["canon", organic]).stdout.splitlines()
    canon_b = run(zchem, ["canon", *RD, shuf]).stdout.splitlines()
    key_a = {nm: c.split("\t")[0] for nm, c in zip(names, canon_a)}
    key_b = {nm: c.split("\t")[0] for nm, c in zip(shuf_names, canon_b)}
    unstable = {nm for nm in key_a if key_a[nm] != key_b[nm]}
    note("molecules whose canonical SMILES depends on the atom order", f"{len(unstable)} of {n}")
    stable = fdir / "stable.smi"
    stable_shuf = fdir / "stable_shuffled.smi"
    stable.write_text("".join(ln + "\n" for ln in read_lines(organic) if ln.split("\t")[1] not in unstable))
    stable_shuf.write_text("".join(ln + "\n" for ln in read_lines(shuf) if ln.split("\t")[1] not in unstable))
    sets_st, _ = run_split(zchem, stable, "random_stable", fdir, ["--method", "random", "--seed", "11"])
    sets_rs, _ = run_split(zchem, stable_shuf, "random_shuffled", fdir, ["--method", "random", "--seed", "11", *RD])
    stable_names = [ln.split("\t")[1] for ln in read_lines(stable)]
    shuf_stable_names = [ln.split("\t")[1] for ln in read_lines(stable_shuf)]
    by_name = dict(zip(stable_names, sets_st))
    diff = sum(by_name[nm] != s for nm, s in zip(shuf_stable_names, sets_rs))
    check(
        diff <= 5,
        "random split independent of line and atom order (except among identical molecules)",
        f"{diff} differ",
    )
    sets_2, _ = run_split(zchem, organic, "random2way", fdir, ["--method", "random", "--frac", "0.7,0.3"])
    c2 = collections.Counter(sets_2)
    check(
        set(c2) == {"train", "test"} and abs(c2["train"] - 0.7 * n) <= 1,
        "two fractions give train and test only",
        str(dict(c2)),
    )

    # --- stratified, with a binary label and a numeric column
    rng = random.Random(9)
    mw = [Descriptors.MolWt(Chem.MolFromSmiles(s)) for s in smiles]
    labelled = fdir / "labelled.smi"
    positives = [1 if rng.random() < 0.05 else 0 for _ in range(n)]
    dates = [f"{rng.randint(2000, 2020)}-{rng.randint(1, 12):02d}-{rng.randint(1, 28):02d}" for _ in range(n)]
    labelled.write_text(
        "".join(f"{s}\t{nm}\t{p}\t{w:.4f}\t{d}\n" for s, nm, p, w, d in zip(smiles, names, positives, mw, dates))
    )
    sets_c, _ = run_split(
        zchem,
        labelled,
        "strat_class",
        fdir,
        ["--method", "stratified", "--column", "3", "--seed", "2"],
    )
    total_pos = sum(positives)
    pos_by = collections.Counter(s for s, p in zip(sets_c, positives) if p)
    check(
        abs(pos_by["train"] - 0.8 * total_pos) <= 1.5
        and abs(pos_by["valid"] - 0.1 * total_pos) <= 1.5
        and abs(pos_by["test"] - 0.1 * total_pos) <= 1.5,
        "stratified by a label: positives divided by the fractions",
        f"{dict(pos_by)} of {total_pos}",
    )
    sets_n, _ = run_split(
        zchem,
        labelled,
        "strat_num",
        fdir,
        ["--method", "stratified", "--column", "4", "--seed", "2", "--bins", "10"],
    )
    mw4 = [float(f"{w:.4f}") for w in mw]
    srt = sorted(mw4)
    edges = sorted({srt[k * n // 10] for k in range(1, 10)})
    bins = [sum(w >= e for e in edges) for w in mw4]
    worst = 0.0
    for b in range(max(bins) + 1):
        in_bin = [s for s, bb in zip(sets_n, bins) if bb == b]
        for k, f in (("train", 0.8), ("valid", 0.1), ("test", 0.1)):
            worst = max(worst, abs(in_bin.count(k) - f * len(in_bin)))
    check(
        worst <= 1.5,
        "stratified by a number: every quantile bin divided by the fractions (within a molecule or so)",
        f"worst deviation {worst:.2f}",
    )
    sets_n2, _ = run_split(
        zchem,
        labelled,
        "strat_num2",
        fdir,
        ["--method", "stratified", "--column", "4", "--seed", "2", "--bins", "10"],
    )
    check(sets_n == sets_n2, "stratified: same seed same split")
    cn = collections.Counter(sets_n)
    note("stratified (numeric) sizes", dict(cn))

    # --- time
    sets_t, _ = run_split(zchem, labelled, "time", fdir, ["--method", "time", "--column", "5"])
    got_t = {k: [d for s, d in zip(sets_t, dates) if s == k] for k in ("train", "valid", "test")}
    check(
        max(got_t["train"]) <= min(got_t["valid"]) and max(got_t["valid"]) <= min(got_t["test"]),
        "time split: train before valid before test",
        f"{max(got_t['train'])} / {min(got_t['valid'])} .. {max(got_t['valid'])} / {min(got_t['test'])}",
    )
    check(abs(len(got_t["train"]) - 0.8 * n) <= 1, "time split sizes")

    # --- cluster split on a sample (Butina is quadratic)
    sample = fdir / "cluster_in.smi"
    sub = rows[:]
    random.Random(3).shuffle(sub)
    sub = sub[:2500]
    sample.write_text("".join(f"{r[0]}\t{r[1]}\n" for r in sub))
    sets_k, labels_k = run_split(
        zchem,
        sample,
        "cluster",
        fdir,
        ["--method", "cluster", "--cutoff", "0.4"],
        groups=True,
    )
    sub_names = [r[1] for r in sub]
    canon = run(zchem, ["canon", sample]).stdout.splitlines()
    key = [c.split("\t")[0] for c in canon]
    order = sorted(range(len(sub)), key=lambda i: (key[i], i))
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fps = [gen.GetFingerprint(Chem.MolFromSmiles(sub[i][0])) for i in order]
    dists = []
    for i in range(1, len(fps)):
        dists.extend(1.0 - x for x in DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i]))
    from rdkit.ML.Cluster import Butina

    rd_clusters = Butina.ClusterData(dists, len(fps), 0.4, isDistData=True)
    rd_label = {}
    for c, members in enumerate(rd_clusters):
        for pos in members:
            rd_label[order[pos]] = c
    bad = partition_errors(labels_k, [str(rd_label[i]) for i in range(len(sub))])
    check(
        bad == 0,
        "cluster groups equal RDKit Butina on the same order",
        f"{len(rd_clusters)} clusters, {bad} molecules differ",
    )
    where = collections.defaultdict(set)
    for lab, s in zip(labels_k, sets_k):
        where[lab].add(s)
    check(all(len(v) == 1 for v in where.values()), "no cluster in two sets")
    got_k = [SET_NUMBER[s] for s in sets_k]
    check(
        deepchem_split(labels_k, frac) == got_k,
        "cluster assignment equals the independent implementation",
    )
    shuf_k = fdir / "cluster_shuffled.smi"
    names_k = shuffled_copy(sample, shuf_k, 8)
    sets_ks, _ = run_split(
        zchem,
        shuf_k,
        "cluster_shuffled",
        fdir,
        ["--method", "cluster", "--cutoff", "0.4", *RD],
    )
    by_name = dict(zip(sub_names, sets_k))
    diff = sum(by_name[nm] != s for nm, s in zip(names_k, sets_ks))
    check(
        diff <= 5,
        "cluster split independent of line and atom order (except among identical molecules)",
        f"{diff} differ",
    )

    # --- k-fold
    folds_r, _ = run_split(zchem, organic, "kfold_random", fdir, ["--method", "random", "--folds", "5"])
    cf = collections.Counter(folds_r)
    check(
        set(cf) == {"0", "1", "2", "3", "4"} and max(cf.values()) - min(cf.values()) <= 1,
        "random 5-fold: balanced folds",
        str(sorted(cf.items())),
    )
    folds_s, labels_f = run_split(
        zchem,
        organic,
        "kfold_scaffold",
        fdir,
        ["--method", "scaffold", "--folds", "5"],
        groups=True,
    )
    check(
        [int(f) for f in folds_s] == group_kfold(labels_f, 5),
        "scaffold 5-fold equals the independent GroupKFold-style implementation",
    )
    where = collections.defaultdict(set)
    for lab, f in zip(murcko, folds_s):
        where[lab].add(f)
    check(
        all(len(v) == 1 for v in where.values()),
        "scaffold 5-fold: no scaffold in two folds",
    )
    sizes = collections.Counter(folds_s)
    check(
        max(sizes.values()) - min(sizes.values()) <= biggest,
        "scaffold 5-fold sizes within one group",
        str(sorted(sizes.items())),
    )
    folds_c, labels_c = run_split(
        zchem,
        sample,
        "kfold_cluster",
        fdir,
        ["--method", "cluster", "--folds", "4"],
        groups=True,
    )
    where = collections.defaultdict(set)
    for lab, f in zip(labels_c, folds_c):
        where[lab].add(f)
    check(
        all(len(v) == 1 for v in where.values()),
        "cluster 4-fold: no cluster in two folds",
    )
    # Files with -o PREFIX hold the same lines as --assign.
    run(zchem, ["split", "--method", "scaffold", "-o", fdir / "files", organic])
    files = {k: read_lines(fdir / f"files.{k}.smi") for k in ("train", "valid", "test")}
    check(
        sum(len(v) for v in files.values()) == n and set(files["train"]).isdisjoint(files["test"]),
        "-o PREFIX writes train, valid and test files",
    )
    check(len(files["train"]) == counts[0], "-o PREFIX sizes equal --assign", str(counts))


# ---------------------------------------------------------------------------
# dedupe, filter, sort, sample, stats


def rdkit_variants(rows: list[list[str]], seed: int) -> tuple[list[list[str]], dict[str, str], dict[str, str]]:
    """The rows plus duplicates added on purpose: atom-order variants, salts,
    deprotonated acids with a counter-ion, tautomers and flipped stereo.
    Returns the new rows (name, SMILES, value) and, for each added row, the
    name of the row it was made from and the kind."""
    from rdkit.Chem.MolStandardize import rdMolStandardize

    rng = random.Random(seed)
    out = [list(r) for r in rows]
    origin: dict[str, str] = {}
    kind: dict[str, str] = {}
    enumerator = rdMolStandardize.TautomerEnumerator()
    acid = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
    counters = {"order": 0, "salt": 0, "acid": 0, "tautomer": 0, "stereo": 0}
    picks = rows[:]
    rng.shuffle(picks)
    for r in picks:
        smi, name = r[0], r[1]
        m = Chem.MolFromSmiles(smi)
        variant = None
        which = None
        if counters["order"] < 250 and rng.random() < 0.4:
            variant, which = Chem.MolToSmiles(m, doRandom=True), "order"
        elif counters["salt"] < 120 and m.GetNumHeavyAtoms() >= 6 and rng.random() < 0.3:
            variant, which = (
                smi + rng.choice([".O", ".Cl", ".[Na+].[Cl-]", ".CC(=O)O"]),
                "salt",
            )
        elif counters["acid"] < 100 and m.HasSubstructMatch(acid) and m.GetNumHeavyAtoms() >= 6:
            ms = m.GetSubstructMatch(acid)
            rw = Chem.RWMol(m)
            o = rw.GetAtomWithIdx(ms[2])
            o.SetFormalCharge(-1)
            o.SetNumExplicitHs(0)
            o.SetNoImplicit(True)
            combined = Chem.CombineMols(rw, Chem.MolFromSmiles("[Na+]"))
            try:
                Chem.SanitizeMol(combined)
            except Exception:
                continue
            variant, which = Chem.MolToSmiles(combined), "acid"
        elif counters["tautomer"] < 100 and m.GetNumHeavyAtoms() <= 30 and rng.random() < 0.3:
            try:
                tauts = [Chem.MolToSmiles(t) for t in enumerator.Enumerate(m)]
            except Exception:
                continue
            others = [t for t in tauts if t != Chem.MolToSmiles(m)]
            if others:
                variant, which = rng.choice(sorted(others)), "tautomer"
        elif counters["stereo"] < 100:
            centers = Chem.FindMolChiralCenters(m, includeUnassigned=False, useLegacyImplementation=False)
            if centers:
                rw = Chem.RWMol(m)
                a = rw.GetAtomWithIdx(centers[0][0])
                a.InvertChirality()
                variant, which = Chem.MolToSmiles(rw), "stereo"
        if variant is None:
            continue
        counters[which] += 1
        new_name = f"{name}_{which}{counters[which]}"
        origin[new_name] = name
        kind[new_name] = which
        out.append([variant, new_name, r[2] if len(r) > 2 else "0"])
    rng.shuffle(out)
    return out, origin, kind


def canon_groups(keys: list[str]) -> list[int]:
    first: dict[str, int] = {}
    return [first.setdefault(k, i) for i, k in enumerate(keys)]


def run_dedupe(
    zchem: str,
    src: Path,
    key: str,
    fdir: Path,
    extra: list | None = None,
    policy="flag",
) -> list[list[str]]:
    out = fdir / f"dedupe_{key}_{policy}.tsv"
    run(
        zchem,
        [
            "dataset",
            "dedupe",
            "--key",
            key,
            "--policy",
            policy,
            "--smiles-dialect",
            "rdkit",
            *(extra or []),
            "-o",
            out,
            src,
        ],
        ok_codes=(0, 2),
    )
    return read_tsv(out)


def dedupe_checks(zchem: str, organic: Path, work: Path, zchem_inchi: str | None = None) -> None:
    print("dedupe")
    from rdkit import rdBase  # noqa: F401
    from rdkit.Chem import rdMolHash
    from rdkit.Chem.MolStandardize import rdMolStandardize

    fdir = work / "dataset"
    fdir.mkdir(exist_ok=True)
    rows = [ln.split("\t") for ln in read_lines(organic)]
    random.Random(21).shuffle(rows)
    rows = rows[:3000]
    rows = [[r[0], r[1], f"{random.Random(r[1]).uniform(0, 10):.3f}"] for r in rows]
    full, origin, kind = rdkit_variants(rows, 5)
    src = fdir / "with_duplicates.smi"
    src.write_text("".join("\t".join(r) + "\n" for r in full))
    n = len(full)
    note(
        "file",
        f"{len(rows)} molecules + {n - len(rows)} variants {dict(collections.Counter(kind.values()))}",
    )
    mols = [Chem.MolFromSmiles(r[0]) for r in full]
    names = [r[1] for r in full]

    def zchem_groups(key: str, binary: str) -> list[int]:
        out = fdir / f"dedupe_{key}_flag.tsv"
        run(
            binary,
            [
                "dataset",
                "dedupe",
                "--key",
                key,
                "--policy",
                "flag",
                "--smiles-dialect",
                "rdkit",
                "-o",
                out,
                src,
            ],
            ok_codes=(0, 2),
        )
        table = read_tsv(out)
        assert len(table) == n, (key, len(table))
        # Column 4 is the line number of the first member of the group.
        return [int(r[3]) for r in table]

    uparent = rdMolStandardize.Uncharger()
    chooser = rdMolStandardize.LargestFragmentChooser()
    keys = {
        "smiles": [Chem.MolToSmiles(m) for m in mols],
        "nostereo": [Chem.MolToSmiles(m, isomericSmiles=False) for m in mols],
        "fragment": [Chem.MolToSmiles(chooser.choose(m)) for m in mols],
        "parent": [Chem.MolToSmiles(uparent.uncharge(chooser.choose(m))) for m in mols],
        "tautomer": [rdMolHash.MolHash(m, rdMolHash.HashFunction.HetAtomTautomerv2) for m in mols],
    }
    results = {}
    for key, expected in keys.items():
        z = zchem_groups(key, zchem)
        results[key] = z
        zlines = [str(g) for g in z]
        bad = partition_errors(zlines, [str(g) for g in canon_groups(expected)])
        ngroups = len(set(z))
        note(f"{key}: groups", f"zchem {ngroups}, RDKit {len(set(expected))}")
        check(
            bad <= max(2, n // 500),
            f"--key {key} groups equal RDKit's",
            f"{bad} lines of {n} differ",
        )
    # What the variants should do, by construction.
    line_of = {nm: i for i, nm in enumerate(names)}
    expect = {
        "order": ["smiles", "nostereo", "fragment", "parent", "tautomer"],
        "salt": ["fragment", "parent"],
        "acid": ["parent"],
        "stereo": ["nostereo"],
    }
    for which, key_list in expect.items():
        for key in key_list:
            members = [nm for nm, k in kind.items() if k == which]
            same = sum(results[key][line_of[nm]] == results[key][line_of[origin[nm]]] for nm in members)
            check(
                same >= 0.97 * len(members),
                f"{which} variants share their original's {key} group",
                f"{same} of {len(members)}",
            )
    # RDKit's HetAtomTautomerv2 hash (which zchem equals, above) leaves apart
    # tautomers that move hydrogen onto or off carbon, so this is reported only.
    members = [nm for nm, k in kind.items() if k == "tautomer"]
    same = sum(results["tautomer"][line_of[nm]] == results["tautomer"][line_of[origin[nm]]] for nm in members)
    note("tautomer variants in their original's tautomer group", f"{same} of {len(members)}")
    # Stereo flips are different molecules for the plain key.
    stereo = [nm for nm, k in kind.items() if k == "stereo"]
    apart = sum(results["smiles"][line_of[nm]] != results["smiles"][line_of[origin[nm]]] for nm in stereo)
    check(
        apart >= 0.97 * len(stereo),
        "stereo variants stay apart under --key smiles",
        f"{apart} of {len(stereo)}",
    )

    # Policies.
    first = run_dedupe(zchem, src, "smiles", fdir, policy="first")
    z = results["smiles"]
    want = [names[i] for i in range(n) if z[i] == i + 1]
    check(
        [r[1] for r in first] == want,
        "policy first keeps the first member of each group, in input order",
        f"{len(first)} lines",
    )
    flag = read_tsv(fdir / "dedupe_smiles_flag.tsv")
    check(
        [int(r[4]) for r in flag] == [0 if z[i] == i + 1 else 1 for i in range(n)],
        "policy flag marks later members",
    )

    # aggregate: values get noise per member; a few groups get an outlier.
    agg_src = fdir / "agg.smi"
    lines = []
    outliers = set()
    rng = random.Random(4)
    for r in full:
        v = float(r[2]) + rng.uniform(-0.05, 0.05)
        if rng.random() < 0.03:
            v += 7.0
            outliers.add(r[1])
        lines.append(f"{r[0]}\t{r[1]}\t{v:.4f}\n")
    agg_src.write_text("".join(lines))
    vals = {ln.split("\t")[1]: float(ln.split("\t")[2]) for ln in lines}
    groups: dict[int, list[str]] = collections.defaultdict(list)
    for i, g in enumerate(z):
        groups[g].append(names[i])
    for how, fn in (
        ("mean", np.mean),
        ("median", np.median),
        ("min", np.min),
        ("max", np.max),
    ):
        out = fdir / f"agg_{how}.tsv"
        run(
            zchem,
            [
                "dataset",
                "dedupe",
                "--policy",
                "aggregate",
                "--column",
                "3",
                "--agg",
                how,
                "--tol",
                "1.0",
                "--smiles-dialect",
                "rdkit",
                "-o",
                out,
                agg_src,
            ],
            ok_codes=(0, 2),
        )
        got = {r[1]: float(r[2]) for r in read_tsv(out)}
        want_groups = {g: m for g, m in groups.items() if max(vals[x] for x in m) - min(vals[x] for x in m) <= 1.0}
        want_vals = {names[g - 1]: float(fn([vals[x] for x in m])) for g, m in want_groups.items()}
        # The line kept is the group's first.
        same_set = set(got) == set(want_vals)
        worst = max((abs(got[k] - want_vals[k]) for k in got if k in want_vals), default=0.0)
        check(
            same_set and worst < 1e-3,
            f"aggregate {how} with --tol 1: groups kept and values equal Python's",
            f"{len(got)} groups kept of {len(groups)}, worst {worst:.2e}",
        )
    out = fdir / "agg_rel.tsv"
    run(
        zchem,
        [
            "dataset",
            "dedupe",
            "--policy",
            "aggregate",
            "--column",
            "3",
            "--tol",
            "0.05",
            "--rel",
            "--smiles-dialect",
            "rdkit",
            "-o",
            out,
            agg_src,
        ],
        ok_codes=(0, 2),
    )
    got = {r[1] for r in read_tsv(out)}
    want = {
        names[g - 1]
        for g, m in groups.items()
        if (max(vals[x] for x in m) - min(vals[x] for x in m)) <= 0.05 * np.mean([abs(vals[x]) for x in m])
    }
    check(
        got == want,
        "--tol --rel drops groups by a fraction of the mean",
        f"{len(got)} kept, expected {len(want)}",
    )

    # InChIKey, with a build that has the IUPAC library.
    if zchem_inchi:
        ik = [Chem.MolToInchiKey(m) for m in mols]
        z = zchem_groups("inchikey", zchem_inchi)
        bad = partition_errors([str(g) for g in z], [str(g) for g in canon_groups(ik)])
        note("inchikey: groups", f"zchem {len(set(z))}, RDKit {len(set(ik))}")
        check(
            bad <= max(2, n // 500),
            "--key inchikey groups equal RDKit's InChIKey groups",
            f"{bad} lines differ",
        )
    else:
        proc = run(zchem, ["dataset", "dedupe", "--key", "inchikey", src], ok_codes=(1, 0, 2))
        check(
            proc.returncode in (0, 1),
            "--key inchikey without InChI says so" if proc.returncode == 1 else "--key inchikey (this build has InChI)",
        )
        note("inchikey", "not compared: no --zchem-inchi given")


def filter_checks(zchem: str, organic: Path, work: Path) -> None:
    print("filter, sort, sample, stats")
    from rdkit.Chem import QED, FilterCatalog, rdMolDescriptors
    from rdkit.SimDivFilters import rdSimDivPickers

    fdir = work / "dataset"
    fdir.mkdir(exist_ok=True)
    rows = [ln.split("\t") for ln in read_lines(organic)]
    random.Random(33).shuffle(rows)
    rows = rows[:5000]
    rows = [[r[0], r[1], f"{random.Random(r[1]).uniform(-5, 5):.3f}"] for r in rows]
    src = fdir / "five_thousand.smi"
    src.write_text("".join("\t".join(r) + "\n" for r in rows))
    mols = [Chem.MolFromSmiles(r[0]) for r in rows]
    names = [r[1] for r in rows]
    n = len(rows)

    # filter
    mw = [Descriptors.MolWt(m) for m in mols]
    hd = [rdMolDescriptors.CalcNumHBD(m) for m in mols]
    heavy = [m.GetNumHeavyAtoms() for m in mols]
    ok_elements = {6, 7, 8, 9, 16, 17}
    benzene = Chem.MolFromSmarts("c1ccccc1")
    nitro = Chem.MolFromSmarts("[N+](=O)[O-]")
    want = {
        names[i]
        for i, m in enumerate(mols)
        if 200 <= mw[i] <= 400
        and hd[i] <= 2
        and 15 <= heavy[i] <= 30
        and all(a.GetAtomicNum() in ok_elements for a in m.GetAtoms())
        and m.HasSubstructMatch(benzene)
        and not m.HasSubstructMatch(nitro)
    }
    out = fdir / "filtered.smi"
    proc = run(
        zchem,
        [
            "dataset",
            "filter",
            "--desc",
            "MolWt=200:400",
            "--desc",
            "NumHDonors=:2",
            "--desc",
            "heavy=15:30",
            "--elements",
            "C,N,O,F,S,Cl",
            "--smarts",
            "c1ccccc1",
            "--not-smarts",
            "[N+](=O)[O-]",
            "-o",
            out,
            src,
        ],
    )
    got = {ln.split("\t")[1] for ln in read_lines(out)}
    check(
        got == want,
        "filter: descriptor ranges, elements and SMARTS equal RDKit's selection",
        f"{len(got)} kept of {n}; {len(got ^ want)} differ",
    )
    check("kept" in proc.stderr, "filter reports on standard error")
    out = fdir / "filtered_inv.smi"
    run(zchem, ["dataset", "filter", "--desc", "MolWt=200:400", "-v", "-o", out, src])
    got = {ln.split("\t")[1] for ln in read_lines(out)}
    check(
        got == {names[i] for i in range(n) if not 200 <= mw[i] <= 400},
        "filter -v keeps the rest",
    )
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    catalog = FilterCatalog.FilterCatalog(params)
    clean = {names[i] for i, m in enumerate(mols) if not catalog.HasMatch(m)}
    out = fdir / "clean.smi"
    run(zchem, ["dataset", "filter", "--catalog", "pains", "-o", out, src])
    got = {ln.split("\t")[1] for ln in read_lines(out)}
    check(
        got == clean,
        "filter --catalog pains keeps what RDKit's PAINS catalog does not match",
        f"{len(got)} kept; {len(got ^ clean)} differ",
    )
    out = fdir / "pains.smi"
    run(
        zchem,
        ["dataset", "filter", "--catalog", "pains", "--catalog-match", "-o", out, src],
    )
    check(
        {ln.split("\t")[1] for ln in read_lines(out)} == set(names) - clean,
        "--catalog-match keeps the matches",
    )
    proc = run(zchem, ["dataset", "filter", "--desc", "NoSuchThing=1:2", src], ok_codes=(1,))
    check("unknown descriptor" in proc.stderr, "filter: an unknown descriptor is refused")

    # sort
    out = fdir / "sorted_mw.smi"
    run(zchem, ["dataset", "sort", "--by", "MolWt", "-o", out, src])
    got = [ln.split("\t")[1] for ln in read_lines(out)]
    mw_by = dict(zip(names, mw))
    seq = [mw_by[x] for x in got]
    check(
        sorted(got) == sorted(names) and all(a <= b + 1e-9 for a, b in zip(seq, seq[1:])),
        "sort --by MolWt is a non-decreasing permutation of the input",
    )
    out = fdir / "sorted_col.smi"
    run(zchem, ["dataset", "sort", "--column", "3", "--reverse", "-o", out, src])
    got = [ln.split("\t")[1] for ln in read_lines(out)]
    val = {r[1]: float(r[2]) for r in rows}
    check(
        got == [r[1] for r in sorted(rows, key=lambda r: -float(r[2]))]
        or [val[x] for x in got] == sorted(val.values(), reverse=True),
        "sort --column 3 --reverse",
    )
    out = fdir / "sorted_heavy.smi"
    run(zchem, ["dataset", "sort", "--by", "heavy", "-o", out, src])
    got = [ln.split("\t")[1] for ln in read_lines(out)]
    hv = dict(zip(names, heavy))
    check([hv[x] for x in got] == sorted(heavy), "sort --by heavy")
    # Stable: equal keys stay in input order.
    pos = {nm: i for i, nm in enumerate(names)}
    check(
        all(pos[a] < pos[b] for a, b in zip(got, got[1:]) if hv[a] == hv[b]),
        "sort is stable",
    )

    # sample
    out1, out2, out3 = (fdir / f"sample{k}.smi" for k in (1, 2, 3))
    run(zchem, ["dataset", "sample", "--n", "400", "--seed", "1", "-o", out1, src])
    run(zchem, ["dataset", "sample", "--n", "400", "--seed", "1", "-o", out2, src])
    run(zchem, ["dataset", "sample", "--n", "400", "--seed", "2", "-o", out3, src])
    s1 = read_lines(out1)
    check(
        len(s1) == 400 and s1 == read_lines(out2) and s1 != read_lines(out3),
        "sample --n: 400 lines, same seed same sample",
    )
    in_order = [pos[ln.split("\t")[1]] for ln in s1]
    check(
        in_order == sorted(in_order) and len(set(in_order)) == 400,
        "sample keeps input order, no repeats",
    )
    run(zchem, ["dataset", "sample", "--frac", "0.1", "-o", out1, src])
    check(len(read_lines(out1)) == 500, "sample --frac 0.1")
    fps = [rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048).GetFingerprint(m) for m in mols]
    out = fdir / "diverse.smi"
    run(
        zchem,
        [
            "dataset",
            "sample",
            "--n",
            "50",
            "--method",
            "diverse",
            "--seed",
            "7",
            "-o",
            out,
            src,
        ],
    )
    got = sorted(pos[ln.split("\t")[1]] for ln in read_lines(out))
    picker = rdSimDivPickers.MaxMinPicker()
    rd_pick = sorted(picker.LazyBitVectorPick(fps, n, 50, seed=7))
    check(
        got == rd_pick,
        "sample --method diverse equals RDKit's MaxMinPicker with the same seed",
        f"{len(set(got) ^ set(rd_pick))} picks differ",
    )

    # Diverse picks are farther apart than random ones.
    def mean_nn(idx: list[int]) -> float:
        sel = [fps[i] for i in idx]
        total = 0.0
        for k, f in enumerate(sel):
            sims = DataStructs.BulkTanimotoSimilarity(f, sel[:k] + sel[k + 1 :])
            total += max(sims)
        return total / len(sel)

    rnd = [pos[ln.split("\t")[1]] for ln in s1[:50]]
    check(
        mean_nn(got) < mean_nn(rnd),
        "diverse picks have lower mean nearest-neighbour similarity than random ones",
        f"{mean_nn(got):.3f} vs {mean_nn(rnd):.3f}",
    )

    # stats
    out = fdir / "stats.tsv"
    run(zchem, ["dataset", "stats", "-o", out, src])
    table = read_tsv(out)
    counts = {r[1]: r[2] for r in table if r[0] == "counts"}
    keys = [Chem.MolToSmiles(m) for m in mols]
    c = collections.Counter(keys)
    check(
        int(counts["molecules"]) == n and int(counts["parsed"]) == n and int(counts["failed"]) == 0,
        "stats: molecule counts",
    )
    check(
        int(counts["unique_smiles"]) == len(c),
        "stats: unique SMILES equal RDKit's",
        f"{counts['unique_smiles']} vs {len(c)}",
    )
    check(
        int(counts["duplicate_groups"]) == sum(v > 1 for v in c.values())
        and int(counts["duplicate_lines"]) == n - len(c),
        "stats: duplicate groups and lines equal RDKit's",
    )
    elements = {r[1]: (int(r[2]), int(r[3])) for r in table if r[0] == "element"}
    want_el: dict[str, list[int]] = collections.defaultdict(lambda: [0, 0])
    for m in mols:
        seen = set()
        for a in m.GetAtoms():
            sym = a.GetSymbol()
            want_el[sym][1] += 1
            seen.add(sym)
        for sym in seen:
            want_el[sym][0] += 1
    # RDKit leaves hydrogen as counts on the heavy atom; zchem counts H atoms
    # only when the input has them as atoms (the same here).
    check(
        {k: tuple(v) for k, v in want_el.items()} == elements,
        "stats: element histogram equals RDKit's atom counts",
        f"{len(elements)} elements",
    )
    desc_rows = {r[1]: r for r in table if r[0] == "descriptor"}
    worst = 0.0
    for name, fn in (
        ("MolWt", Descriptors.MolWt),
        ("TPSA", rdMolDescriptors.CalcTPSA),
        ("MolLogP", Descriptors.MolLogP),
        ("qed", QED.qed),
        ("HeavyAtomCount", lambda m: m.GetNumHeavyAtoms()),
    ):
        vals = np.array([fn(m) for m in mols], dtype=float)
        want_q = [
            vals.mean(),
            vals.min(),
            *np.quantile(vals, [0.05, 0.25, 0.5, 0.75, 0.95]),
            vals.max(),
        ]
        got_q = [float(x) for x in desc_rows[name][3:10]]
        worst = max(
            worst,
            max(abs(a - b) / (1e-9 + abs(b)) if abs(b) > 1e-9 else abs(a - b) for a, b in zip(got_q, want_q)),
        )
    check(
        worst < 1e-6,
        "stats: descriptor mean, minimum, quantiles and maximum equal numpy's on RDKit's values",
        f"worst relative difference {worst:.1e}",
    )
    smiles = [r[0] for r in rows]
    murcko, _ = murcko_oracle(smiles, work)
    sc = {r[1]: r[2:] for r in table if r[0] == "scaffold"}
    counter = collections.Counter(x for x in murcko if x)
    check(
        int(sc["unique"][0]) == len(counter)
        and int(sc["acyclic_molecules"][0]) == murcko.count("")
        and int(sc["singletons"][0]) == sum(v == 1 for v in counter.values())
        and int(sc["largest"][0]) == max(counter.values()),
        "stats: scaffold counts equal RDKit's Murcko scaffolds",
        f"{len(counter)} scaffolds",
    )
    # Unreadable lines are counted.
    bad = fdir / "bad.smi"
    bad.write_text("CCO\tx\nbad(((\ty\nc1ccccc1\tz\n")
    proc = run(zchem, ["dataset", "stats", bad], ok_codes=(2,))
    check(
        proc.returncode == 2 and "failed\t1" in proc.stdout,
        "stats: unreadable lines are counted, exit status 2",
    )


# ---------------------------------------------------------------------------
# sdf


def rdkit_opened_double_bonds(want: str, got: str) -> bool:
    """`got` is `want` with some E/Z of the /b layer turned into `?`: RDKit
    reading a SMILES drops the configuration of a double bond whose ends
    are tied through branches of opposite configuration (vitamin D's A ring,
    "Fragmentation and stereoisomers" in docs/rdkit-differences.md), which
    it keeps when it reads the same structure from a Molfile."""
    wl, gl = want.split("/"), got.split("/")
    if len(wl) != len(gl):
        return False
    opened = False
    for w, g in zip(wl, gl):
        if w == g:
            continue
        if not (w.startswith("b") and g.startswith("b")):
            return False
        wb, gb = w[1:].split(","), g[1:].split(",")
        if len(wb) != len(gb) or any(x[:-1] != y[:-1] or (x != y and y[-1] != "?") for x, y in zip(wb, gb)):
            return False
        opened = True
    return opened


def sdf_checks(zchem: str, organic: Path, work: Path) -> None:
    print("sdf")
    from rdkit.Chem import rdDepictor

    fdir = work / "sdf"
    fdir.mkdir(exist_ok=True)
    rows = [ln.split("\t") for ln in read_lines(organic)]
    random.Random(17).shuffle(rows)
    rows = rows[:600]
    rng = random.Random(2)
    src = fdir / "in.sdf"
    expected: list[dict] = []
    writer = Chem.SDWriter(str(src))
    for smi, name in rows:
        m = Chem.MolFromSmiles(smi)
        rdDepictor.Compute2DCoords(m)
        m.SetProp("_Name", name)
        props = {}
        if rng.random() < 0.8:
            props["ACTIVITY"] = f"{rng.uniform(0, 9):.3f}"
        if rng.random() < 0.5:
            props["NOTE"] = rng.choice(["alpha beta", "gamma", "two words here"])
        if rng.random() < 0.2:
            props["SOURCE"] = "lab " + str(rng.randint(1, 5))
        for k, v in props.items():
            m.SetProp(k, v)
        expected.append({"smiles": smi, "name": name, "props": props})
        writer.write(m)
    writer.close()
    n = len(rows)
    # The structure each record holds is RDKit's reading of it: the 2D
    # coordinates give a configuration to double bonds the SMILES left open.
    for e, m in zip(expected, Chem.SDMolSupplier(str(src))):
        e["inchi"] = Chem.MolToInchi(m)

    # fields
    proc = run(zchem, ["sdf", "fields", src])
    got = {ln.split("\t")[0]: int(ln.split("\t")[1]) for ln in proc.stdout.splitlines()}
    want = collections.Counter(k for e in expected for k in e["props"])
    want["records"] = n
    check(got == dict(want), "sdf fields: counts equal the records' properties", str(got))
    order = [ln.split("\t")[0] for ln in proc.stdout.splitlines()]
    check(
        order[-1] == "records" and set(order[:-1]) == {"ACTIVITY", "NOTE", "SOURCE"},
        "sdf fields: names in order of appearance, then the record count",
    )

    # to-table
    table = fdir / "table.tsv"
    run(zchem, ["sdf", "to-table", "-o", table, src])
    lines = read_tsv(table)
    header = lines[0]
    check(
        header[:2] == ["smiles", "name"] and set(header[2:]) == {"ACTIVITY", "NOTE", "SOURCE"},
        "sdf to-table: header",
        str(header),
    )
    bad = 0
    opened = 0
    for e, row in zip(expected, lines[1:]):
        cells = dict(zip(header, row + [""] * (len(header) - len(row))))
        got_inchi = Chem.MolToInchi(Chem.MolFromSmiles(cells["smiles"]))
        if rdkit_opened_double_bonds(e["inchi"], got_inchi):
            opened += 1
        elif got_inchi != e["inchi"]:
            bad += 1
        if cells["name"] != e["name"]:
            bad += 1
        for k in ("ACTIVITY", "NOTE", "SOURCE"):
            if cells[k] != e["props"].get(k, ""):
                bad += 1
    check(
        bad == 0 and len(lines) == n + 1,
        "sdf to-table: structures (InChI), names and fields equal the input",
        f"{bad} cells differ; {opened} double bonds RDKit's SMILES reading leaves open",
    )
    chosen = fdir / "chosen.tsv"
    run(
        zchem,
        [
            "sdf",
            "to-table",
            "--fields",
            "NOTE,ACTIVITY",
            "--no-header",
            "-o",
            chosen,
            src,
        ],
    )
    rows2 = read_tsv(chosen)
    check(
        len(rows2) == n
        and all(len(r) >= 2 for r in rows2)
        and rows2[0][2:]
        == [
            expected[0]["props"].get("NOTE", ""),
            expected[0]["props"].get("ACTIVITY", ""),
        ][: len(rows2[0]) - 2],
        "sdf to-table --fields chooses and orders columns",
    )

    # from-table, 2D
    back = fdir / "back.sdf"
    # (the line above reads standard input: nothing; rerun with the file)
    run(
        zchem,
        [
            "sdf",
            "from-table",
            "--smiles-column",
            "smiles",
            "--name-column",
            "name",
            "-o",
            back,
            table,
        ],
    )
    supplier = Chem.SDMolSupplier(str(back))
    got_mols = list(supplier)
    check(
        len(got_mols) == n and all(m is not None for m in got_mols),
        "sdf from-table: every record reads in RDKit",
        f"{len(got_mols)} records",
    )
    bad = 0
    flat = 0
    for e, m in zip(expected, got_mols):
        if m.GetProp("_Name") != e["name"]:
            bad += 1
        if Chem.MolToInchi(m) != e["inchi"]:
            bad += 1
        props = {k: m.GetProp(k) for k in m.GetPropNames()}
        if props != e["props"]:
            bad += 1
        conf = m.GetConformer()
        if (
            conf.Is3D()
            or m.GetNumAtoms() > 1
            and all(conf.GetAtomPosition(i).x == 0 and conf.GetAtomPosition(i).y == 0 for i in range(m.GetNumAtoms()))
        ):
            flat += 1
    check(
        bad == 0,
        "sdf from-table: names, structures (the input records') and data fields equal the table's",
        f"{bad} differ",
    )
    check(flat == 0, "sdf from-table: 2D coordinates by default")
    # Round trip: to-table of the written file is the table again (SMILES compared as structures).
    again = fdir / "again.tsv"
    run(zchem, ["sdf", "to-table", "-o", again, back])
    t1, t2 = read_tsv(table), read_tsv(again)
    same = (
        t1[0] == t2[0]
        and len(t1) == len(t2)
        and all(
            a[1:] == b[1:] and Chem.MolToInchi(Chem.MolFromSmiles(a[0])) == Chem.MolToInchi(Chem.MolFromSmiles(b[0]))
            for a, b in zip(t1[1:], t2[1:])
        )
    )
    check(same, "sdf round trip: to-table, from-table, to-table gives the same table")
    # 3D, on a few rows
    small = fdir / "small.tsv"
    small.write_text("\n".join(["\t".join(t1[0]), *("\t".join(r) for r in t1[1:21])]) + "\n")
    out3 = fdir / "three_d.sdf"
    proc = run(
        zchem,
        [
            "sdf",
            "from-table",
            "--smiles-column",
            "smiles",
            "--name-column",
            "name",
            "--coords",
            "3d",
            "-o",
            out3,
            small,
        ],
        ok_codes=(0, 2),
    )
    mols3 = list(Chem.SDMolSupplier(str(out3), removeHs=False))
    ok3 = [m for m in mols3 if m is not None and m.GetConformer().Is3D()]
    check(
        len(ok3) >= 18,
        "sdf from-table --coords 3d: 3D conformers with hydrogens",
        f"{len(ok3)} of {len(t1[1:21])}; {proc.stderr.strip().splitlines()[-1] if proc.stderr.strip() else 'no messages'}",
    )
    check(
        all(
            any(a.GetAtomicNum() == 1 for a in m.GetAtoms())
            for m in ok3
            if Chem.MolFromSmiles(Chem.MolToSmiles(Chem.RemoveHs(m))).GetNumAtoms() > 1
        ),
        "3D records have explicit hydrogens",
    )
    # A bad row is reported and left out.
    bad_table = fdir / "bad.tsv"
    bad_table.write_text("smiles\tname\tx\nCCO\ta\t1\nbad(((\tb\t2\nCCN\tc\t3\n")
    proc = run(
        zchem,
        [
            "sdf",
            "from-table",
            "--smiles-column",
            "smiles",
            "--name-column",
            "name",
            "-o",
            fdir / "bad.sdf",
            bad_table,
        ],
        ok_codes=(2,),
    )
    check(
        proc.returncode == 2 and len(list(Chem.SDMolSupplier(str(fdir / "bad.sdf")))) == 2,
        "sdf from-table: a bad row is reported, the others are written",
    )

    # split
    prefix = fdir / "part"
    run(zchem, ["sdf", "split", "--records", "100", "-o", prefix, src])
    parts = sorted(fdir.glob("part_*.sdf"))
    check(
        len(parts) == 6,
        "sdf split --records 100: six files",
        str([p.name for p in parts]),
    )
    joined = b"".join(p.read_bytes() for p in parts)
    check(
        joined == src.read_bytes(),
        "the pieces joined are the original file, byte for byte",
    )
    counts = [p.read_text().count("$$$$") for p in parts]
    check(counts == [100] * 6, "every piece holds 100 records", str(counts))
    for p in parts:
        p.unlink()
    run(zchem, ["sdf", "split", "--records", "250", "-o", prefix, src])
    parts = sorted(fdir.glob("part_*.sdf"))
    check(
        [p.read_text().count("$$$$") for p in parts] == [250, 250, 100],
        "sdf split --records 250: 250, 250 and 100 records",
    )
    for p in parts:
        p.unlink()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", default="featurize,split,dedupe,sdf")
    ap.add_argument("--input", type=Path, default=Path("work/ccd_openeye.smi"))
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--zchem-inchi", help="a zchem built with -Dinchi, for --key inchikey")
    ap.add_argument("--work", type=Path, default=Path("work/dataset_tools"))
    ap.add_argument("--sample", type=int, default=3000)
    ap.add_argument("--throughput", action="store_true")
    args = ap.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    organic = prepare(args.zchem, args.input, args.work)
    only = set(args.only.split(","))
    if "featurize" in only:
        featurize_checks(args.zchem, organic, args.work, args.sample, args.throughput)
    if "split" in only:
        split_checks(args.zchem, organic, args.work)
    if "dedupe" in only:
        dedupe_checks(args.zchem, organic, args.work, args.zchem_inchi)
        filter_checks(args.zchem, organic, args.work)
    if "sdf" in only:
        sdf_checks(args.zchem, organic, args.work)
    print()
    if FAILS:
        print(f"{len(FAILS)} FAILED:", *FAILS, sep="\n  ")
        sys.exit(1)
    print("all hard checks passed")


if __name__ == "__main__":
    main()
