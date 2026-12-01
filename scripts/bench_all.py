#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit", "numpy", "mordredcommunity"]
# ///
"""Wall-clock benchmark of the zchem command line against RDKit's Python API.

Every operation runs on the same molecules: the SMILES file is cut down to
ordinary organic molecules (no metals, at most 60 heavy atoms), shuffled with
a fixed seed, and the first N of the shuffle are used (N is per operation,
chosen so the RDKit side takes a few seconds).

What is timed
    zchem   one process of the ReleaseFast CLI per measurement, reading the
            input file, doing the work and writing the result (to
            /dev/null): process start-up, file reading, SMILES parsing,
            the operation and output formatting are all inside the time.
    RDKit   one Python process, single-threaded: SMILES parsing (where the
            zchem command parses), the operation, and nothing else. The
            import, file reading, and writing of results are outside the time
            (the exact list is in the "RDKit timed" column of the output).
Each measurement is repeated three times; the best run is reported and the
spread (max - min) / min. A measurement with a spread above 20% is retried
(at most twice, three runs each, the first round of three that stays
within 20% is kept) and, if every round is above 20%, flagged unreliable
and not quoted.

The headline ratio is zchem on one thread against RDKit on one thread
(ratio = RDKit time / zchem time, so below 1 means zchem is slower). The
all-threads zchem time is reported separately as scaling over its own one
thread run, only for commands that have --threads.

Usage:
    zig build -Doptimize=ReleaseFast
    uv run scripts/bench_all.py [--zchem PATH] [--ops canon,fp_morgan,...]
        [--smi work/chembl.smi] [--input-note TEXT] [--write-docs docs/benchmarks.md]
        [--results work/bench/results.json] [--inchi-zchem PATH]
        [--list] [--memory] [--index]

Results accumulate in --results, so operations can be measured in several
runs; --write-docs renders docs/benchmarks.md from that file. The results
file records the input (path, SHA-256, line count, --input-note) and the
machine; a run with another input or on another machine refuses to add to
it, since a table mixing two of either means nothing. The caches under
work/bench (the pool, start structures, MCS pairs, the index corpus) are
rebuilt when the input changes.

The input used for docs/benchmarks.md is a fixed ChEMBL subset:
    python3 scripts/make_chembl_subset.py chembl_37_chemreps.txt.gz -n 1000000 > work/chembl.smi
"""

from __future__ import annotations

import argparse
import hashlib
import json
import multiprocessing as mp
import os
import platform
import queue
import random
import re
import shlex
import subprocess
import sys
import time
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem, DataStructs, RDLogger, rdBase
from rdkit.Chem import (
    AllChem,
    Descriptors,
    MACCSkeys,
    rdFingerprintGenerator,
    rdMolDescriptors,
)
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / "work" / "bench"
SEED = 20260101
POOL_SIZE = 20000
REPEAT = 3
SPREAD_LIMIT = 0.20
MAX_ROUNDS = 3
ALLOWED = {"H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Br", "I", "Se"}
FALLBACK_RDKIT = "rdkit==2025.9.1"


# ---------------------------------------------------------------- input


def input_info(src: Path, note: str | None) -> dict:
    """What identifies the input: path, SHA-256 and line count."""
    data = src.read_bytes()
    try:
        shown = str(src.resolve().relative_to(ROOT))
    except ValueError:
        shown = src.name
    return {
        "path": shown,
        "sha256": hashlib.sha256(data).hexdigest(),
        "lines": sum(1 for ln in data.splitlines() if ln.strip()),
        "note": note,
    }


# Files under WORK derived from the pool; removed when the input changes.
DERIVED_CACHES = ("pool.smi", "pool.json", "start_*.sdf", "mcs_pairs_*.tsv", "mcs_one.smi", "index_corpus.smi")


def build_pool(src: Path, info: dict) -> list[str]:
    """Organic molecules (no metals, 1..60 heavy atoms), seeded shuffle, cached.

    The cache belongs to one input (by SHA-256); for another input it and
    every file made from it are removed first."""
    WORK.mkdir(parents=True, exist_ok=True)
    cache = WORK / "pool.smi"
    meta = WORK / "pool.json"
    if cache.exists() and meta.exists() and json.loads(meta.read_text()).get("sha256") == info["sha256"]:
        return cache.read_text().split()
    for pattern in DERIVED_CACHES:
        for f in WORK.glob(pattern):
            f.unlink()
    lines = [ln.split()[0] for ln in src.read_text().splitlines() if ln.split()]
    random.Random(SEED).shuffle(lines)
    out: list[str] = []
    scanned = 0
    for s in lines:
        scanned += 1
        m = Chem.MolFromSmiles(s)
        if m is None or not 1 <= m.GetNumHeavyAtoms() <= 60:
            continue
        if any(a.GetSymbol() not in ALLOWED for a in m.GetAtoms()):
            continue
        out.append(s)
        if len(out) == POOL_SIZE:
            break
    cache.write_text("\n".join(out) + "\n")
    meta.write_text(json.dumps({"sha256": info["sha256"], "scanned": scanned, "kept": len(out)}))
    return out


def pool_stats() -> dict:
    meta = WORK / "pool.json"
    return json.loads(meta.read_text()) if meta.exists() else {}


def write_smi(name: str, items: list[str]) -> Path:
    p = WORK / name
    p.write_text("\n".join(items) + "\n")
    return p


def mols_of(items: list[str]) -> list[Chem.Mol]:
    return [m for m in (Chem.MolFromSmiles(s) for s in items) if m is not None]


# ---------------------------------------------------------------- RDKit sides
# Each takes the list of input items and does the timed work.


def rd_canon(items: list[str]) -> None:
    for s in items:
        m = Chem.MolFromSmiles(s)
        if m is not None:
            Chem.MolToSmiles(m)


def _each(f: Callable[[Chem.Mol], object]) -> Callable[[list[str]], None]:
    def run(items: list[str]) -> None:
        for s in items:
            m = Chem.MolFromSmiles(s)
            if m is not None:
                f(m)

    return run


def _basic(m: Chem.Mol) -> None:
    Descriptors.MolWt(m)
    Descriptors.ExactMolWt(m)
    rdMolDescriptors.CalcMolFormula(m)
    Chem.GetFormalCharge(m)
    m.GetNumHeavyAtoms()
    rdMolDescriptors.CalcNumHeteroatoms(m)
    rdMolDescriptors.CalcNumRings(m)
    rdMolDescriptors.CalcNumAromaticRings(m)
    rdMolDescriptors.CalcNumRotatableBonds(m)
    rdMolDescriptors.CalcNumHBD(m)
    rdMolDescriptors.CalcNumHBA(m)
    rdMolDescriptors.CalcNumLipinskiHBD(m)
    rdMolDescriptors.CalcNumLipinskiHBA(m)
    rdMolDescriptors.CalcFractionCSP3(m)
    rdMolDescriptors.CalcNumAtomStereoCenters(m)
    rdMolDescriptors.CalcNumUnspecifiedAtomStereoCenters(m)
    rdMolDescriptors.CalcTPSA(m)
    Descriptors.MolLogP(m)
    Descriptors.MolMR(m)
    rdMolDescriptors.CalcNumAmideBonds(m)
    rdMolDescriptors.CalcNumSpiroAtoms(m)
    rdMolDescriptors.CalcNumBridgeheadAtoms(m)


_MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
_ATOMPAIR = rdFingerprintGenerator.GetAtomPairGenerator(fpSize=2048)
_TORSION = rdFingerprintGenerator.GetTopologicalTorsionGenerator(fpSize=2048)


def _tautomer(m: Chem.Mol) -> None:
    Chem.MolToSmiles(_TAUT.Canonicalize(m))


_TAUT = rdMolStandardize.TautomerEnumerator()


def rd_standardize(items: list[str]) -> None:
    for s in items:
        m = Chem.MolFromSmiles(s)
        if m is not None:
            Chem.MolToSmiles(rdMolStandardize.Cleanup(m))


def rd_brics(items: list[str]) -> None:
    from rdkit.Chem import BRICS

    for s in items:
        m = Chem.MolFromSmiles(s)
        if m is not None:
            BRICS.BRICSDecompose(m)


def rd_stereoisomers(items: list[str]) -> None:
    from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers

    for s in items:
        m = Chem.MolFromSmiles(s)
        if m is not None:
            for iso in EnumerateStereoisomers(m):
                Chem.MolToSmiles(iso)


def rd_depict(items: list[str]) -> None:
    for s in items:
        m = Chem.MolFromSmiles(s)
        if m is None:
            continue
        d = rdMolDraw2D.MolDraw2DSVG(300, 300)
        d.DrawMolecule(m)
        d.FinishDrawing()
        d.GetDrawingText()


def rd_embed(items: list[str]) -> int:
    ps = AllChem.ETKDGv3()
    ps.randomSeed = 42
    ok = 0
    for s in items:
        m = Chem.MolFromSmiles(s)
        if m is None:
            continue
        mh = Chem.AddHs(m)
        if AllChem.EmbedMolecule(mh, ps) == 0:
            AllChem.UFFOptimizeMolecule(mh, maxIters=1000)
            ok += 1
    return ok


def rd_uff(path: str) -> None:
    for m in Chem.SDMolSupplier(path, removeHs=False):
        if m is not None:
            AllChem.UFFOptimizeMolecule(m, maxIters=200)


def rd_mmff(path: str) -> None:
    for m in Chem.SDMolSupplier(path, removeHs=False):
        if m is not None:
            AllChem.MMFFOptimizeMolecule(m, maxIters=200)


def rd_mordred(items: list[str]) -> None:
    global _MORDRED
    if _MORDRED is None:
        from mordred import Calculator, descriptors

        _MORDRED = Calculator(descriptors, ignore_3D=True)
    for s in items:
        m = Chem.MolFromSmiles(s)
        if m is not None:
            _MORDRED(m)


_MORDRED = None


def rd_featurize(items: list[str]) -> None:
    import numpy as np

    arr = np.zeros((len(items), 2048), dtype=np.float32)
    for i, s in enumerate(items):
        m = Chem.MolFromSmiles(s)
        if m is not None:
            arr[i] = _MORGAN.GetFingerprintAsNumPy(m)
    np.save(WORK / "rdkit_features.npy", arr)


def rd_match(smarts: str) -> Callable[[list[str]], None]:
    def run(items: list[str]) -> None:
        patt = Chem.MolFromSmarts(smarts)
        for s in items:
            m = Chem.MolFromSmiles(s)
            if m is not None:
                m.HasSubstructMatch(patt)

    return run


SCAFFOLD_CODE = r"""
import sys, time, json
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold
RDLogger.DisableLog("rdApp.*")
items = open(sys.argv[1]).read().split()
best = []
for _ in range(3):
    t = time.perf_counter()
    for s in items:
        m = Chem.MolFromSmiles(s)
        if m is not None:
            Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m))
    best.append(time.perf_counter() - t)
import rdkit
print(json.dumps({"times": best, "version": rdkit.__version__}))
"""


# ---------------------------------------------------------------- operations


@dataclass
class Op:
    key: str
    title: str
    n: int
    zargs: Callable[[str], list[str]]  # input path -> arguments after the binary
    rd: Callable | None
    threads: bool = False
    z_timed: str = "start-up, read file, parse, operation, write"
    rd_timed: str = "parse, operation"
    prep: str = "smiles"  # input kind
    note: str = ""
    zbin: str = "zchem"  # "inchi" selects the -Dinchi binary


FP = {
    "morgan": ("morgan", lambda m: _MORGAN.GetFingerprint(m), 20000),
    "rdkit": ("rdkit", lambda m: Chem.RDKFingerprint(m), 6000),
    "pattern": ("pattern", lambda m: Chem.PatternFingerprint(m), 10000),
    "maccs": ("maccs", lambda m: MACCSkeys.GenMACCSKeys(m), 6000),
    "atompair": ("atompair", lambda m: _ATOMPAIR.GetFingerprint(m), 15000),
    "torsion": ("torsion", lambda m: _TORSION.GetFingerprint(m), 15000),
}

PATTERNS = {
    "match_benzene": ("c1ccccc1", "aromatic six-ring, c1ccccc1"),
    "match_acid": ("[CX3](=O)[OX2H1]", "carboxylic acid"),
    "match_amine": (
        "[NX3;H2,H1;!$(NC=O)]",
        "primary/secondary amine, recursive SMARTS",
    ),
    "match_amide": ("[#6][CX3](=O)[#7]", "amide, atoms by atomic number"),
}


def operations() -> list[Op]:
    ops = [
        Op(
            "canon",
            "parse + canonical SMILES",
            40000,
            lambda f: ["canon", f],
            rd_canon,
            True,
        ),
        Op(
            "desc_basic",
            "descriptors: zchem desc table (92 columns) vs 22 basic RDKit descriptors",
            5000,
            lambda f: ["desc", f],
            _each(_basic),
            True,
            note="zchem computes all 92 columns (counts, Crippen, TPSA, topological and VSA families); "
            "RDKit does the 22 quantities listed in `_basic`: unequal work, in RDKit's favour",
        ),
        Op(
            "desc_rdkit217",
            "217 RDKit descriptors (`desc --rdkit` vs `CalcMolDescriptors`)",
            600,
            lambda f: ["desc", "--rdkit", f],
            _each(lambda m: Descriptors.CalcMolDescriptors(m)),
            True,
        ),
        Op(
            "mordred",
            "mordred 2D, 1,613 descriptors (vs mordredcommunity)",
            40,
            lambda f: ["mordred", f],
            rd_mordred,
            True,
            rd_timed="parse, `Calculator(descriptors, ignore_3D=True)(mol)` per molecule (calculator built outside)",
        ),
    ]
    for key, (typ, fn, n) in FP.items():
        ops.append(
            Op(
                f"fp_{key}",
                f"fingerprint: {key} (2048 bits)",
                n,
                lambda f, typ=typ: ["fp", "--type", typ, f],
                _each(fn),
                True,
                rd_timed="parse, fingerprint object (no text formatting)",
                z_timed="start-up, read file, parse, fingerprint, hex text out",
            )
        )
    for key, (smarts, desc) in PATTERNS.items():
        ops.append(
            Op(
                key,
                f"substructure search: {desc}",
                20000,
                lambda f, smarts=smarts: ["match", smarts, f],
                rd_match(smarts),
                False,
                z_timed="start-up, read file, parse, match, write matching lines",
                rd_timed="parse molecules, `HasSubstructMatch` (query compiled outside)",
                note="parsing dominates both sides",
            )
        )
    ops += [
        Op(
            "standardize",
            "standardization clean-up (`standardize --cleanup`)",
            3000,
            lambda f: ["standardize", "--cleanup", f],
            rd_standardize,
            True,
            rd_timed="parse, `rdMolStandardize.Cleanup`, canonical SMILES",
        ),
        Op(
            "tautomer",
            "canonical tautomer (`standardize --tautomer`)",
            250,
            lambda f: ["standardize", "--tautomer", f],
            _each(_tautomer),
            True,
            rd_timed="parse, `TautomerEnumerator().Canonicalize`, canonical SMILES",
        ),
        Op(
            "scaffold",
            "Murcko scaffold",
            20000,
            lambda f: ["scaffold", f],
            None,
            True,
            rd_timed="parse, `GetScaffoldForMol`, canonical SMILES (RDKit 2025.9.1 child: 2026.09's MurckoDecompose raises)",
        ),
        Op(
            "brics",
            "BRICS decomposition",
            5000,
            lambda f: ["brics", f],
            rd_brics,
            True,
            rd_timed="parse, `BRICS.BRICSDecompose`",
        ),
        Op(
            "stereoisomers",
            "stereoisomer enumeration",
            2000,
            lambda f: ["stereoisomers", f],
            rd_stereoisomers,
            True,
            prep="stereo",
            rd_timed="parse, `EnumerateStereoisomers` with default options, canonical SMILES of each",
            note="input: the molecules with stereo removed and 1 to 4 unspecified centres",
        ),
        Op(
            "depict",
            "2D depiction to SVG",
            2000,
            lambda f: ["depict", f],
            rd_depict,
            True,
            rd_timed="parse, `MolDraw2DSVG(300,300)` draw (computes 2D coordinates), `GetDrawingText`",
        ),
        Op(
            "embed",
            "3D embedding, one conformer + UFF (`embed`)",
            300,
            lambda f: ["embed", "-o", "/dev/null", f],
            rd_embed,
            True,
            rd_timed="parse, `AddHs`, ETKDGv3 (seed 42), `UFFOptimizeMolecule(maxIters=1000)`",
            note="zchem's default torsion preferences are its own, not ETKDG's experimental tables",
        ),
        Op(
            "uff",
            "UFF optimization from the same start (`uff --optimize`)",
            400,
            lambda f: ["uff", "--optimize", "-o", "/dev/null", f],
            None,
            False,
            prep="sdf_uff",
            z_timed="start-up, read SD file, optimize (max 200 iterations), write SD",
            rd_timed="read SD file (`removeHs=False`), `UFFOptimizeMolecule(maxIters=200)`",
        ),
        Op(
            "mmff",
            "MMFF94 optimization from the same start (`mmff --optimize`)",
            400,
            lambda f: ["mmff", "--optimize", "-o", "/dev/null", f],
            None,
            False,
            prep="sdf_mmff",
            z_timed="start-up, read SD file, optimize (max 200 iterations), write SD",
            rd_timed="read SD file (`removeHs=False`), `MMFFOptimizeMolecule(maxIters=200)`",
        ),
        Op(
            "mcs",
            "maximum common substructure, 200 pairs",
            200,
            lambda f: ["mcs", f],
            None,
            False,
            prep="pairs",
        ),
        Op(
            "featurize",
            "`featurize` Morgan 2048 matrix (.npy) vs RDKit + NumPy loop",
            20000,
            lambda f: [
                "featurize",
                "--spec",
                "morgan:radius=2,size=2048",
                "-o",
                str(WORK / "zchem_features.npy"),
                f,
            ],
            rd_featurize,
            True,
            rd_timed="parse, `GetFingerprintAsNumPy` into a float32 array, `np.save`",
            z_timed="start-up, read file, parse, fingerprint, write .npy and its sidecar files",
        ),
        Op(
            "inchi",
            "InChI (requires a -Dinchi build)",
            5000,
            lambda f: ["inchi", f],
            _each(lambda m: Chem.MolToInchi(m)),
            False,
            zbin="inchi",
            rd_timed="parse, `MolToInchi`",
        ),
    ]
    return ops


# ---------------------------------------------------------------- inputs per kind


def make_input(op: Op, pool: list[str], zchem: str) -> tuple[Path, list[str]]:
    """Input file for the zchem side and the list the RDKit side iterates over."""
    if op.prep == "smiles":
        items = pool[: op.n]
        return write_smi(f"in_{op.key}.smi", items), items
    if op.prep == "stereo":
        items: list[str] = []
        for s in pool:
            m = Chem.MolFromSmiles(s)
            if m is None:
                continue
            Chem.RemoveStereochemistry(m)
            n = len(Chem.FindPotentialStereo(m))
            if 1 <= n <= 4:
                items.append(Chem.MolToSmiles(m))
            if len(items) == op.n:
                break
        return write_smi(f"in_{op.key}.smi", items), items
    if op.prep in ("sdf_uff", "sdf_mmff"):
        path = WORK / f"start_{op.prep}_{op.n}.sdf"
        if not path.exists():
            w = Chem.SDWriter(str(path))
            ps = AllChem.ETKDGv3()
            ps.randomSeed = 7
            count = 0
            for s in pool:
                m = Chem.MolFromSmiles(s)
                if m is None or m.GetNumHeavyAtoms() > 40:
                    continue
                mh = Chem.AddHs(m)
                if op.prep == "sdf_mmff":
                    from rdkit.Chem import rdForceFieldHelpers

                    if not rdForceFieldHelpers.MMFFHasAllMoleculeParams(mh):
                        continue
                if AllChem.EmbedMolecule(mh, ps) != 0:
                    continue
                w.write(mh)
                count += 1
                if count == op.n:
                    break
            w.close()
        return path, [str(path)]
    if op.prep == "pairs":
        return make_pairs(pool, op.n), []
    raise ValueError(op.prep)


def make_pairs(pool: list[str], n: int) -> Path:
    """n pairs of molecules of 25 to 45 heavy atoms: each base molecule with its
    most Morgan-similar partner out of 150 random candidates."""
    path = WORK / f"mcs_pairs_v2_{n}.tsv"
    if path.exists():
        return path
    rng = random.Random(SEED)
    cand = [s for s in pool if 25 <= (Chem.MolFromSmiles(s).GetNumHeavyAtoms()) <= 45]
    fps = {s: _MORGAN.GetFingerprint(Chem.MolFromSmiles(s)) for s in cand[:3000]}
    cand = cand[:3000]
    pairs = []
    for _ in range(n):
        a = rng.choice(cand)
        others = rng.sample(cand, 150)
        b = max(
            (o for o in others if o != a),
            key=lambda o: DataStructs.TanimotoSimilarity(fps[a], fps[o]),
        )
        pairs.append(f"{a}\t{b}")
    path.write_text("\n".join(pairs) + "\n")
    return path


# ---------------------------------------------------------------- timing


# A one-minute load average below this counts as a quiet machine in the
# generated document.
QUIET_LOAD = 3.0


def load() -> float:
    return os.getloadavg()[0]


def run_zchem(binary: str, args: list[str], threads: int | None) -> float:
    cmd = [binary, args[0]] + (["--threads", str(threads)] if threads is not None else []) + args[1:]
    t = time.perf_counter()
    r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
    dt = time.perf_counter() - t
    if r.returncode not in (0, 2):
        raise RuntimeError(f"{shlex.join(cmd)} exited {r.returncode}")
    return dt


def measure(label: str, once: Callable[[], float]) -> dict:
    """Up to MAX_ROUNDS rounds of REPEAT runs; the first round within the
    spread limit is kept; otherwise the last one is kept and flagged."""
    rounds = []
    for _k in range(MAX_ROUNDS):
        l0 = load()
        times = [once() for _ in range(REPEAT)]
        spread = (max(times) - min(times)) / min(times)
        rounds.append({"times": times, "spread": spread, "load": [l0, load()]})
        print(
            f"    {label}: {' '.join(f'{t:.3f}' for t in times)}  spread {spread * 100:.0f}%  load {l0:.1f}->{load():.1f}",
            flush=True,
        )
        if spread <= SPREAD_LIMIT:
            break
    last = rounds[-1]
    return {
        "best": min(last["times"]),
        "times": last["times"],
        "spread": last["spread"],
        "rounds": len(rounds),
        "reliable": last["spread"] <= SPREAD_LIMIT,
        "load": last["load"],
        "all_rounds": [r["spread"] for r in rounds],
    }


# MCS: RDKit in a killable child process --------------------------------------


def _mcs_child(pairs: list[tuple[str, str]], timeout: int, q) -> None:
    from rdkit.Chem import rdFMCS

    RDLogger.DisableLog("rdApp.*")
    for i, (a, b) in enumerate(pairs):
        ms = [Chem.MolFromSmiles(a), Chem.MolFromSmiles(b)]
        t = time.perf_counter()
        res = rdFMCS.FindMCS(ms, timeout=timeout)
        q.put((i, time.perf_counter() - t, bool(res.canceled)))
    q.put(None)


def rdkit_mcs_round(pairs: list[tuple[str, str]], timeout: int, hard: float) -> dict[int, float | None]:
    """Per-pair seconds (parse + FindMCS); None for a pair that hit RDKit's
    timeout or had to be killed. The child is killed if a pair takes longer
    than `hard` seconds, and restarted after it."""
    out: dict[int, float | None] = {}
    todo = list(range(len(pairs)))
    ctx = mp.get_context("spawn")
    while todo:
        q = ctx.Queue()
        p = ctx.Process(target=_mcs_child, args=([pairs[i] for i in todo], timeout, q))
        p.start()
        got = 0
        try:
            while True:
                try:
                    item = q.get(timeout=hard)
                except queue.Empty:
                    # no progress in `hard` seconds: this pair is stuck
                    out[todo[got]] = None
                    got += 1
                    break
                if item is None:
                    got = len(todo)
                    break
                i, dt, canceled = item
                out[todo[i]] = None if canceled else dt
                got = i + 1
        finally:
            if p.is_alive():
                p.kill()
            p.join()
        todo = todo[got:]
    return out


def zchem_mcs_round(binary: str, pairs: list[tuple[str, str]], hard: float) -> dict[int, float | None]:
    out: dict[int, float | None] = {}
    for i, (a, b) in enumerate(pairs):
        f = WORK / "mcs_one.smi"
        f.write_text(f"{a}\n{b}\n")
        t = time.perf_counter()
        try:
            r = subprocess.run(
                [binary, "mcs", str(f)],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                timeout=hard,
                check=False,
            )
            out[i] = time.perf_counter() - t if r.returncode == 0 else None
        except subprocess.TimeoutExpired:
            out[i] = None
    return out


def bench_mcs(op: Op, path: Path, zchem: str) -> dict:
    pairs = [tuple(ln.split("\t")) for ln in path.read_text().splitlines()]
    timeout = 2  # RDKit's own FindMCS timeout, seconds per pair
    rd_rounds, z_rounds = [], []
    for k in range(REPEAT):
        print(f"    mcs round {k + 1}", flush=True)
        rd_rounds.append(rdkit_mcs_round(pairs, timeout, hard=3 * timeout + 5))
        z_rounds.append(zchem_mcs_round(zchem, pairs, hard=60))
    # pairs both toolkits finished in every round
    ok = [i for i in range(len(pairs)) if all(r[i] is not None for r in rd_rounds + z_rounds)]
    rd_cancel = sum(1 for i in range(len(pairs)) if any(r[i] is None for r in rd_rounds))
    z_cancel = sum(1 for i in range(len(pairs)) if any(r[i] is None for r in z_rounds))

    def agg(rounds):
        tot = [sum(r[i] for i in ok) for r in rounds]
        return {
            "best": min(tot),
            "times": tot,
            "spread": (max(tot) - min(tot)) / min(tot),
            "rounds": 1,
            "reliable": (max(tot) - min(tot)) / min(tot) <= SPREAD_LIMIT,
            "load": [load(), load()],
        }

    cut = [
        i for i in range(len(pairs)) if any(r[i] is None for r in rd_rounds) and all(r[i] is not None for r in z_rounds)
    ]
    z_on_cut = sum(min(r[i] for r in z_rounds) for i in cut)
    return {
        "z_on_rd_cancel": z_on_cut,
        "rd_cancel_pairs_zchem_finished": len(cut),
        "rd": agg(rd_rounds),
        "z1": agg(z_rounds),
        "n": len(ok),
        "pairs": len(pairs),
        "rd_cancel": rd_cancel,
        "z_cancel": z_cancel,
    }


# ---------------------------------------------------------------- one operation


def bench_op(op: Op, pool: list[str], zchem: str, inchi_zchem: str | None) -> dict | None:
    binary = zchem
    if op.zbin == "inchi":
        if not inchi_zchem:
            print(f"  {op.key}: skipped (no --inchi-zchem)")
            return None
        binary = inchi_zchem
    path, items = make_input(op, pool, zchem)
    n = len(items) if op.prep in ("smiles", "stereo") else op.n
    res: dict = {
        "title": op.title,
        "n": n,
        "z_timed": op.z_timed,
        "rd_timed": op.rd_timed,
        "note": op.note,
        "threads": op.threads,
    }
    if op.prep == "pairs":
        m = bench_mcs(op, path, binary)
        res.update(
            {
                "n": m["n"],
                "rd": m["rd"],
                "z1": m["z1"],
                "mcs_pairs": m["pairs"],
                "rd_cancel": m["rd_cancel"],
                "z_cancel": m["z_cancel"],
                "z_on_rd_cancel": m["z_on_rd_cancel"],
                "rd_cancel_z_done": m["rd_cancel_pairs_zchem_finished"],
            }
        )
        res["z_timed"] = "one process per pair: start-up, parse two SMILES, MCS (default options), write"
        res["rd_timed"] = (
            "parse two SMILES, `FindMCS(timeout=2)` in a child process; pairs with a cancel on either side left out of both sums"
        )
        return res
    args = op.zargs(str(path))
    # the zchem command must produce output
    chk = subprocess.run([binary] + args, capture_output=True, check=False)
    if chk.returncode not in (0, 2):
        print(f"  {op.key}: zchem exited {chk.returncode}: {chk.stderr[:200]!r}")
        return None
    print(f"  {op.key} (n={n})")
    res["z1"] = measure("zchem 1T ", lambda: run_zchem(binary, args, 1 if op.threads else None))
    if op.threads:
        res["zN"] = measure("zchem all", lambda: run_zchem(binary, args, 0))
    # RDKit
    if op.key == "scaffold":
        res["rd"] = rdkit_scaffold(path)
    elif op.prep in ("sdf_uff", "sdf_mmff"):
        fn = rd_uff if op.prep == "sdf_uff" else rd_mmff
        res["rd"] = measure("RDKit    ", lambda: timeit(lambda: fn(str(path))))
    else:
        held: list = []
        res["rd"] = measure("RDKit    ", lambda: timeit(lambda: held.append(op.rd(items))))
        if op.key == "embed":
            res["note"] += (
                f"; conformers produced: zchem {embed_records(binary, str(path))} of {n}, RDKit {held[-1]} of {n}"
            )
    return res


def embed_records(binary: str, path: str) -> int:
    r = subprocess.run([binary, "embed", path], capture_output=True, check=False)
    return r.stdout.count(b"$$$$")


def timeit(f: Callable[[], None]) -> float:
    t = time.perf_counter()
    f()
    return time.perf_counter() - t


def rdkit_scaffold(path: Path) -> dict:
    cmd = [
        "uv",
        "run",
        "--no-project",
        "--with",
        FALLBACK_RDKIT,
        "python",
        "-I",
        "-c",
        SCAFFOLD_CODE,
        str(path),
    ]
    r = subprocess.run(cmd, capture_output=True, text=True, check=True)
    d = json.loads(r.stdout.strip().splitlines()[-1])
    times = d["times"]
    spread = (max(times) - min(times)) / min(times)
    print(f"    RDKit {d['version']}: {' '.join(f'{t:.3f}' for t in times)} spread {spread * 100:.0f}%")
    return {
        "best": min(times),
        "times": times,
        "spread": spread,
        "rounds": 1,
        "reliable": spread <= SPREAD_LIMIT,
        "load": [load(), load()],
        "version": d["version"],
    }


# ---------------------------------------------------------------- memory


def peak_rss(binary: str, args: list[str], threads: int | None) -> float:
    cmd = (
        ["/usr/bin/time", "-l", binary, args[0]]
        + (["--threads", str(threads)] if threads is not None else [])
        + args[1:]
    )
    r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, check=False)
    m = re.search(r"(\d+)\s+maximum resident set size", r.stderr)
    return int(m.group(1)) / 2**20 if m else float("nan")


MEMORY_OPS = [
    "canon",
    "desc_rdkit217",
    "mordred",
    "fp_morgan",
    "standardize",
    "tautomer",
    "brics",
    "featurize",
    "embed",
]


def bench_memory(ops: list[Op], pool: list[str], zchem: str) -> dict:
    out = {}
    byk = {o.key: o for o in ops}
    for k in MEMORY_OPS:
        op = byk[k]
        path, items = make_input(op, pool, zchem)
        args = op.zargs(str(path))
        n = len(items)
        one = peak_rss(zchem, args, 1 if op.threads else None)
        allt = peak_rss(zchem, args, 0) if op.threads else None
        out[k] = {"n": n, "rss1": one, "rssN": allt}
        print(
            f"  mem {k}: n={n} 1T {one:.0f} MiB, all {allt if allt is None else round(allt)} MiB",
            flush=True,
        )
    return out


# ---------------------------------------------------------------- similarity index


def bench_index(zchem: str, smi: Path, size: int) -> str:
    """bench_index.py bench on `size` lines: the first lines of the input
    when it has that many, else the input plus RDKit-made variants
    (`bench_index.py corpus`)."""
    corpus = WORK / "index_corpus.smi"
    base = smi
    idx = ROOT / "scripts" / "bench_index.py"
    if corpus.exists() and sum(1 for _ in corpus.open()) != size:
        corpus.unlink()
    lines = [ln for ln in smi.read_text().splitlines() if ln.strip()]
    if not corpus.exists() and len(lines) >= size:
        corpus.write_text("\n".join(lines[:size]) + "\n")
    elif not corpus.exists():
        subprocess.run(
            [
                "uv",
                "run",
                str(idx),
                "corpus",
                str(base),
                "-o",
                str(corpus),
                "--size",
                str(size),
            ],
            check=True,
            stdout=subprocess.DEVNULL,
        )
    r = subprocess.run(
        [
            "uv",
            "run",
            str(idx),
            "--zchem",
            zchem,
            "bench",
            str(corpus),
            "--queries",
            "500",
            "--rdkit-queries",
            "10",
            "--repeat",
            "3",
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    return r.stdout


# ---------------------------------------------------------------- docs


def environment(zchem: str) -> dict:
    def sh(*a: str) -> str:
        try:
            return subprocess.run(a, capture_output=True, text=True, check=False).stdout.strip()
        except OSError:
            return "?"

    try:
        from importlib.metadata import version

        import mordred  # noqa: F401

        mv = version("mordredcommunity")
    except (ImportError, OSError):
        mv = "not installed"
    import numpy

    return {
        "defender": defender(),
        "process_start_ms": process_start_ms(zchem),
        "date": time.strftime("%Y-%m-%d %H:%M"),
        "machine": machine_name(),
        "cores": os.cpu_count(),
        "memory_gib": round(int(sh("sysctl", "-n", "hw.memsize") or 0) / 2**30),
        "os": f"{platform.system()} {platform.release()} (macOS {platform.mac_ver()[0]})"
        if platform.system() == "Darwin"
        else platform.platform(),
        "zig": sh("zig", "version"),
        "zchem_commit": sh("git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"),
        "rdkit": rdBase.rdkitVersion,
        "python": platform.python_version(),
        "numpy": numpy.__version__,
        "mordredcommunity": mv,
        "load_start": load(),
    }


def command_text(cmdline: str, inp: dict) -> str:
    """A recorded command line for the document: home paths shortened and
    the --input-note text, quoted under Input, replaced by TEXT."""
    text = cmdline.replace(str(ROOT.parent.parent.parent) + "/", "")
    if inp.get("note"):
        text = text.replace(shlex.quote(inp["note"]), "TEXT")
    return text


def machine_name() -> str:
    try:
        r = subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True, check=False)
        name = r.stdout.strip()
    except OSError:
        name = ""
    return name or platform.processor() or platform.machine()


def defender() -> str:
    """Microsoft Defender's real-time protection, which scans every process
    start and file read: "on", "off", or "not installed"."""
    try:
        r = subprocess.run(
            ["mdatp", "health", "--field", "real_time_protection_enabled"],
            capture_output=True,
            text=True,
            check=False,
            timeout=30,
        )
    except (OSError, subprocess.TimeoutExpired):
        return "not installed"
    v = r.stdout.strip().split()[0] if r.stdout.strip() else ""
    return {"true": "on", "false": "off"}.get(v, f"unknown ({r.stdout.strip() or r.stderr.strip()})")


def process_start_ms(zchem: str) -> float:
    """Median wall time of `zchem --help`, 31 runs: what starting one process
    costs on this machine (with any real-time scanning)."""
    ts = []
    for _ in range(31):
        t = time.perf_counter()
        subprocess.run([zchem, "--help"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
        ts.append(time.perf_counter() - t)
    ts.sort()
    return ts[len(ts) // 2] * 1000


def fmt_rate(n: int, m: dict) -> str:
    if not m["reliable"]:
        return f"unreliable (spread {m['spread'] * 100:.0f}%)"
    r = n / m["best"]
    return f"{r:,.0f}" if r >= 10 else f"{r:.1f}"


def render(
    results: dict,
    env: dict,
    inp: dict,
    pool: dict,
    cmdline: str,
    memory: dict | None,
    index_out: dict | None,
    order: list[str],
) -> str:
    L: list[str] = []
    a = L.append
    a("# Benchmarks")
    a("")
    a("Generated by `scripts/bench_all.py --write-docs`; do not edit by hand.")
    a("")
    a("## Method")
    a("")
    a(
        f"Input: `{inp['path']}`, {inp['lines']:,} lines (SHA-256 `{inp['sha256'][:16]}...`)"
        + (f": {inp['note']}." if inp.get("note") else ".")
    )
    a(f"The file is shuffled with a fixed seed ({SEED}) and read in that order, keeping ordinary organic molecules")
    a(
        f"(elements {', '.join(sorted(ALLOWED, key=lambda e: Chem.GetPeriodicTable().GetAtomicNumber(e)))}; 1 to 60 heavy atoms)"
    )
    if pool:
        a(
            f"until {pool['kept']:,} are found ({pool['scanned']:,} lines read, {pool['scanned'] - pool['kept']:,} left out);"
        )
    else:
        a(f"until {POOL_SIZE:,} are found;")
    a("every operation takes the first N of them, N chosen so the RDKit side runs for a few seconds.")
    a("")
    a("What is timed (also in each table row's notes):")
    a("")
    a("- **zchem**: a whole process of the ReleaseFast command-line tool per run (`zchem COMMAND [--threads K] FILE`,")
    a("  output to `/dev/null`). Process start-up, reading the file, parsing the SMILES, the operation and writing the")
    a("  result are all inside the time.")
    a(
        "- **RDKit**: one Python process, **single-threaded** (RDKit's Python API does not use threads for any of these)."
    )
    a(
        "  Parsing SMILES is inside the time wherever the zchem command parses; the import, reading the file into a list and"
    )
    a(
        "  writing results are outside. Output formatting costs RDKit nothing where it only builds objects (fingerprints) but"
    )
    a('  costs zchem the text it writes; the table\'s "RDKit timed" column says what each side does.')
    a(
        "- Each measurement runs three times; the table gives the best time and the spread (max - min) / min of the three."
    )
    a("  A round with a spread above 20% is repeated (at most twice more); if none stays within 20% the measurement is")
    a("  flagged **unreliable** and no number is quoted.")
    a("- Headline ratio: zchem on **one thread** against RDKit on one thread: `RDKit time / zchem time`. A value below")
    a("  1 means zchem is slower. Scaling is zchem's own all-threads speed-up over its one-thread run (`--threads 0`,")
    a("  all cores), for commands that have `--threads`; it is not a comparison with RDKit.")
    if env["load_start"] < QUIET_LOAD:
        a("- The machine was otherwise idle when the run started. The load average at the start and end")
    else:
        a(
            "- The machine was not idle: other jobs were running during the measurements. The load average at the start and end"
        )
    a(
        "  of each measurement is in the JSON next to the run (`work/bench/results.json`, not committed); the spread column is"
    )
    if env["load_start"] < QUIET_LOAD:
        a("  the guard against anything that started later.")
    else:
        a("  the guard against it. Re-run on a quiet machine before quoting a number elsewhere.")
    a("")
    a("## Environment")
    a("")
    a(f"- Machine: {env['machine']}, {env['cores']} logical cores, {env['memory_gib']} GiB")
    a(f"- OS: {env['os']}")
    a(f"- zchem: commit {env['zchem_commit']}, Zig {env['zig']}, `zig build -Doptimize=ReleaseFast`")
    a(
        f"- RDKit {env['rdkit']} (Python {env['python']}, NumPy {env['numpy']}, mordredcommunity {env['mordredcommunity']});"
    )
    a(f"  the scaffold row uses RDKit {FALLBACK_RDKIT.split('==')[1]} because 2026.09's `MurckoDecompose` raises")
    a(f"- Run on {env['date']}; load average (1 min) when the run started: {env['load_start']:.1f}")
    if "defender" in env:
        a(
            f"- Real-time malware scanning (Microsoft Defender): {env['defender']}. Starting one zchem process"
            f" (`zchem --help`) took {env['process_start_ms']:.1f} ms (median of 31);"
        )
        a("  every zchem time above includes one such start, the RDKit times none.")
    a(f"- Command: `{cmdline}`")
    a("")
    a("## Results")
    a("")
    a("Rates are molecules (or pairs) per second, best of three. Ratio = RDKit time / zchem time, both on one thread.")
    a("")
    a(
        "| Operation | N | RDKit /s | zchem 1 thread /s | ratio (1 thread) | zchem all threads /s | scaling | spreads RDKit / z1 / zN |"
    )
    a("|---|---:|---:|---:|---:|---:|---:|---|")
    notes: list[str] = []
    slower: list[str] = []
    for k in order:
        r = results.get(k)
        if not r:
            continue
        n = r["n"]
        rd, z1, zn = r["rd"], r["z1"], r.get("zN")
        ok = rd["reliable"] and z1["reliable"]
        ratio = f"{rd['best'] / z1['best']:.2f}" if ok else "unreliable"
        if ok and rd["best"] / z1["best"] < 1:
            ratio = f"**{ratio} (zchem slower)**"
            slower.append(f"{r['title']} ({rd['best'] / z1['best']:.2f})")
        if zn:
            zcell = fmt_rate(n, zn)
            sc = f"{z1['best'] / zn['best']:.1f}x" if z1["reliable"] and zn["reliable"] else "unreliable"
        else:
            zcell, sc = "no `--threads`", "-"
        sp = f"{rd['spread'] * 100:.0f}% / {z1['spread'] * 100:.0f}%" + (f" / {zn['spread'] * 100:.0f}%" if zn else "")
        title = r["title"]
        if k == "mcs":
            title += f" ({r['mcs_pairs']} drawn, {r['n']} compared)"
        a(f"| {title} | {n} | {fmt_rate(n, rd)} | {fmt_rate(n, z1)} | {ratio} | {zcell} | {sc} | {sp} |")
        notes.append(
            f"- **{r['title']}**. zchem timed: {r['z_timed']}. RDKit timed: {r['rd_timed']}."
            + (f" {r['note']}." if r["note"] else "")
            + (
                f" MCS cancels (RDKit 2 s timeout / zchem): {r['rd_cancel']} / {r['z_cancel']}; zchem finished {r['rd_cancel_z_done']} of the pairs RDKit cancelled in {r['z_on_rd_cancel']:.2f} s in total (RDKit spent at least 2 s on each); the one-thread rates above leave those pairs out."
                if k == "mcs"
                else ""
            )
        )
    a("")
    a("### What each row times")
    a("")
    L.extend(notes)
    a("")
    a("## Where zchem is slower than RDKit")
    a("")
    if slower:
        for s in slower:
            a(f"- {s}")
    else:
        a("No measured, reliable one-thread row has RDKit ahead.")
    a("")
    unrel = [
        f"{r['title']}: "
        + ", ".join(
            nm
            for nm, m in (
                ("RDKit", r["rd"]),
                ("zchem 1 thread", r["z1"]),
                ("zchem all threads", r.get("zN")),
            )
            if m and not m["reliable"]
        )
        for r in results.values()
        if any(m and not m["reliable"] for m in (r["rd"], r["z1"], r.get("zN")))
    ]
    a("## Flagged unreliable")
    a("")
    if unrel:
        for u in unrel:
            a(f"- {u}")
    else:
        a("None: every quoted measurement stayed within a 20% spread.")
    a("")
    if memory:
        a("## Peak memory")
        a("")
        a("Maximum resident set size of the zchem process (`/usr/bin/time -l`), same input as the rows above, one run.")
        a("")
        a("| Operation | N | 1 thread (MiB) | all threads (MiB) |")
        a("|---|---:|---:|---:|")
        for k, m in memory.items():
            rss_n = "-" if m["rssN"] is None else f"{m['rssN']:.0f}"
            a(f"| {results.get(k, {}).get('title', k)} | {m['n']} | {m['rss1']:.0f} | {rss_n} |")
        a("")
    if index_out:
        a("## Similarity search")
        a("")
        a(
            f"Output of `scripts/bench_index.py bench` on the first {index_out['size']:,} lines of the input"
            + (" (padded with RDKit-made variants by `bench_index.py corpus`)" if index_out["padded"] else "")
            + ","
        )
        a("500 queries, 10 RDKit queries, best of three. See that script for what it times.")
        a("")
        a("```text")
        a(index_out["output"].rstrip().replace(str(ROOT) + "/", ""))
        a("```")
        a("")
    a("## Not measured")
    a("")
    if "inchi" not in results:
        a("- InChI, unless run with `--inchi-zchem PATH` (a `-Dinchi` build); skipped otherwise.")
    for s in NOT_MEASURED:
        a(f"- {s}")
    if env["load_start"] >= QUIET_LOAD:
        a("- Anything on a quiet machine: these numbers were taken while other jobs were running.")
    a("")
    return "\n".join(L)


NOT_MEASURED = [
    "Reactions, resonance, MMPA, RECAP, clustering and picking, 3D descriptors, alignment, shape and the many other commands: no equivalent RDKit loop was written.",
    "RDKit multi-process runs (`multiprocessing`, `rdkit.Chem.PandasTools` parallelism): RDKit is measured on one thread only; the all-threads zchem column is not a like-for-like comparison.",
    "Large-molecule worst cases: see `scripts/stress.py`.",
]

ORDER = [
    "canon",
    "desc_basic",
    "desc_rdkit217",
    "mordred",
    "fp_morgan",
    "fp_rdkit",
    "fp_pattern",
    "fp_maccs",
    "fp_atompair",
    "fp_torsion",
    "match_benzene",
    "match_acid",
    "match_amine",
    "match_amide",
    "standardize",
    "tautomer",
    "scaffold",
    "brics",
    "stereoisomers",
    "inchi",
    "depict",
    "embed",
    "uff",
    "mmff",
    "mcs",
    "featurize",
]


# ---------------------------------------------------------------- main


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--zchem", default=str(ROOT / "zig-out/bin/zchem"))
    ap.add_argument("--inchi-zchem", help="a zchem built with -Dinchi; enables the InChI row")
    ap.add_argument("--smi", type=Path, default=ROOT / "work" / "chembl.smi")
    ap.add_argument(
        "--input-note",
        help="what the input is and how to rebuild it (the generated document quotes it); kept in the results file",
    )
    ap.add_argument("--ops", help="comma-separated operation keys (default: all); --list shows them")
    ap.add_argument("--list", action="store_true")
    ap.add_argument(
        "--memory",
        action="store_true",
        help="measure peak RSS of zchem on a few operations",
    )
    ap.add_argument(
        "--index",
        action="store_true",
        help="run bench_index.py bench on --index-size lines of the input",
    )
    ap.add_argument("--index-size", type=int, default=1_000_000)
    ap.add_argument("--results", type=Path, default=WORK / "results.json")
    ap.add_argument(
        "--write-docs",
        type=Path,
        help="render this Markdown file from the results file",
    )
    ap.add_argument("--scale", type=float, default=1.0, help="multiply every N (a quick run: 0.1)")
    args = ap.parse_args()

    ops = operations()
    if args.list:
        for o in ops:
            print(f"{o.key:16} N={o.n:<6} {o.title}")
        return
    WORK.mkdir(parents=True, exist_ok=True)
    state = json.loads(args.results.read_text()) if args.results.exists() else {"results": {}}
    cmdline = "uv run scripts/bench_all.py " + " ".join(shlex.quote(a) for a in sys.argv[1:])
    measuring = args.ops is not None or args.memory or args.index or not args.write_docs
    info = None
    if measuring:
        info = input_info(args.smi, args.input_note)
        old = state.get("input")
        if old and old["sha256"] != info["sha256"]:
            sys.exit(f"{args.results} holds results for another input ({old['path']}); use another --results file")
        if old and args.input_note is None:
            info["note"] = old.get("note")
        old_machine = state.get("env", {}).get("machine")
        if old_machine and old_machine != machine_name():
            sys.exit(f"{args.results} holds results from another machine ({old_machine}); use another --results file")
        state["input"] = info

    selected = args.ops.split(",") if args.ops else None
    ran = selected is not None or not (args.memory or args.index or args.write_docs)
    if ran:
        pool = build_pool(args.smi, info)
        env = environment(args.zchem)
        print(
            f"pool {len(pool)} molecules; load {env['load_start']:.1f}; RDKit {env['rdkit']}",
            flush=True,
        )
        state["env"] = env
        state.setdefault("cmdlines", [])
        state["cmdlines"].append(cmdline)
        for op in ops:
            if selected and op.key not in selected:
                continue
            if args.scale != 1.0:
                op.n = max(10, int(op.n * args.scale))
            if op.key == "mordred":
                pass
            r = bench_op(op, pool, args.zchem, args.inchi_zchem)
            if r:
                state["results"][op.key] = r
                args.results.write_text(json.dumps(state, indent=1))
    if (args.memory or args.index) and not ran:
        state.setdefault("cmdlines", []).append(cmdline)
    if args.memory:
        pool = build_pool(args.smi, info)
        state["memory"] = bench_memory(ops, pool, args.zchem)
        args.results.write_text(json.dumps(state, indent=1))
    if args.index:
        lines = info["lines"]
        state["index"] = {
            "output": bench_index(args.zchem, args.smi, args.index_size),
            "size": args.index_size,
            "padded": lines < args.index_size,
        }
        args.results.write_text(json.dumps(state, indent=1))
    if args.write_docs:
        text = render(
            state["results"],
            state["env"],
            state["input"],
            pool_stats(),
            " ; ".join(dict.fromkeys(command_text(c, state["input"]) for c in state["cmdlines"])),
            state.get("memory"),
            state.get("index"),
            ORDER,
        )
        args.write_docs.write_text(text)
        print(f"wrote {args.write_docs}")


if __name__ == "__main__":
    main()
