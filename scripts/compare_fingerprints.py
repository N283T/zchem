#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of the layered, ErG, 2D pharmacophore and MinHash
fingerprints and of the similarity measures against RDKit.

Only ordinary organic molecules are compared (H, B, C, N, O, F, Si, P, S,
Cl, Br, I; at most `--max-heavy` heavy atoms; RDKit must read them). zchem
reads the same SMILES, so both toolkits see the atoms in the same order.
Per fingerprint, the number of molecules whose result differs:

- layered: `zchem fp --type layered` against `Chem.LayeredFingerprint`
  (2048 bits);
- erg: `zchem fp --type erg` against `rdReducedGraphs.GetErGFingerprint`,
  element by element within 1e-6;
- gobbi, gobbi_counts: `zchem fp --type gobbi` against
  `Generate.Gen2DFingerprint` with `Gobbi_Pharm2D.factory` (bit ids of the
  sparse vector, and counts with `useCounts`);
- pharm2d: `zchem fp --type pharm2d` against a `SigFactory` over
  `BaseFeatures.fdef` with bins (0,2), (2,5), (5,8) (RDKit Book example)
  and `trianglePruneBins=False` (with pruning RDKit raises on many
  molecules, see `src/fingerprint_pharm2d.zig`);
- gobbi_bo, pharm2d_bo: the same two with `--bond-order` against
  factories with `includeBondOrder=True`;
- mhfp: `zchem fp --type mhfp` against `MHFPEncoder().EncodeMol` (2048
  permutations, radius 3);
- secfp: `zchem fp --type secfp` against `MHFPEncoder().EncodeSECFPMol`
  (2048 bits);
- sim: every similarity measure of `zchem sim --metric` against
  `DataStructs` on Morgan bits and counts, within 1e-9, of each molecule
  against the first one.

Mismatches are written to `OUT/STEM.NAME.tsv`. A molecule whose marks on
the bridgeheads of an achiral cage zchem drops ("Cage bridgeheads" in
docs/rdkit-differences.md; `compare_rdkit.cage_inputs`) is given to RDKit
again without those marks; a difference that goes away then is counted in
the `cage` column (`OUT/STEM.NAME.cage.tsv`) instead.

Usage:
    uv run scripts/compare_fingerprints.py FILE.smi [--limit N]
        [--max-heavy N] [--only NAME,...] [--zchem PATH] [--out DIR]
        [--jobs N]
"""

from __future__ import annotations

import argparse
import functools
import multiprocessing
import os
import subprocess
import sys
import tempfile
from pathlib import Path

from rdkit import Chem, DataStructs, RDConfig, RDLogger
from rdkit.Chem import ChemicalFeatures, rdFingerprintGenerator, rdMHFPFingerprint, rdReducedGraphs
from rdkit.Chem.Pharm2D import Generate, Gobbi_Pharm2D
from rdkit.Chem.Pharm2D.SigFactory import SigFactory

from compare_rdkit import cage_inputs

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
# Read the input the way RDKit does (lone-pair centres with a ring-closure digit).
DIALECT = ["--smiles-dialect", "rdkit"]
ALL = [
    "layered",
    "erg",
    "gobbi",
    "gobbi_counts",
    "pharm2d",
    "gobbi_bo",
    "pharm2d_bo",
    "mhfp",
    "secfp",
    "sim",
]


def read_smiles(path: Path, limit: int | None) -> list[str]:
    out: list[str] = []
    with path.open() as fh:
        for line in fh:
            parts = line.split()
            if not parts or parts[0].lower() in {"smiles", "smi"}:
                continue
            out.append(parts[0])
            if limit and len(out) >= limit:
                break
    return out


def is_ordinary(mol: Chem.Mol, max_heavy: int) -> bool:
    return mol.GetNumHeavyAtoms() <= max_heavy and all(a.GetAtomicNum() in ORGANIC for a in mol.GetAtoms())


def run_zchem(zchem: str, args: list[str], smiles: list[str]) -> list[str]:
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        # A trailing marker column keeps empty output distinguishable.
        fh.write("".join(f"{s}\tx\n" for s in smiles))
        tmp = fh.name
    try:
        proc = subprocess.run([zchem, *args, *DIALECT, tmp], capture_output=True, text=True, check=False)
    finally:
        Path(tmp).unlink()
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem {' '.join(args)} failed ({proc.returncode}):\n{proc.stderr[-2000:]}")
    lines = proc.stdout.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if len(lines) != len(smiles):
        sys.exit(f"zchem {' '.join(args)}: {len(lines)} lines for {len(smiles)} molecules")
    return [ln.split("\t")[0] for ln in lines]


def ints(text: str) -> list[int]:
    return [int(x) for x in text.split(",")] if text else []


def counts(text: str) -> dict[int, int]:
    out: dict[int, int] = {}
    for item in text.split(",") if text else []:
        k, v = item.split(":")
        out[int(k)] = int(v)
    return out


# ---------------------------------------------------------------------------
# RDKit's side, one function per fingerprint: the value for one molecule, in
# the form zchem's output is parsed into.


def rd_layered(mol):
    return list(Chem.LayeredFingerprint(mol, fpSize=2048).GetOnBits())


def rd_erg(mol):
    return [float(x) for x in rdReducedGraphs.GetErGFingerprint(mol)]


def rd_gobbi(mol):
    return list(Generate.Gen2DFingerprint(mol, Gobbi_Pharm2D.factory).GetOnBits())


_gobbi_counts = None


def rd_gobbi_counts(mol):
    global _gobbi_counts
    if _gobbi_counts is None:
        f = SigFactory(
            Gobbi_Pharm2D.factory.featFactory,
            minPointCount=2,
            maxPointCount=3,
            useCounts=True,
        )
        f.SetBins(Gobbi_Pharm2D.defaultBins)
        f.Init()
        _gobbi_counts = f
    fp = Generate.Gen2DFingerprint(mol, _gobbi_counts)
    return dict(fp.GetNonzeroElements())


_base = None


def rd_pharm2d(mol):
    global _base
    if _base is None:
        feats = ChemicalFeatures.BuildFeatureFactory(os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef"))
        _base = SigFactory(feats, minPointCount=2, maxPointCount=3, trianglePruneBins=False)
        _base.SetBins([(0, 2), (2, 5), (5, 8)])
        _base.Init()
    return list(Generate.Gen2DFingerprint(mol, _base).GetOnBits())


_gobbi_bo = None


def rd_gobbi_bo(mol):
    global _gobbi_bo
    if _gobbi_bo is None:
        f = SigFactory(
            Gobbi_Pharm2D.factory.featFactory,
            minPointCount=2,
            maxPointCount=3,
            includeBondOrder=True,
        )
        f.SetBins(Gobbi_Pharm2D.defaultBins)
        f.Init()
        _gobbi_bo = f
    return list(Generate.Gen2DFingerprint(mol, _gobbi_bo).GetOnBits())


_base_bo = None


def rd_pharm2d_bo(mol):
    global _base_bo
    if _base_bo is None:
        feats = ChemicalFeatures.BuildFeatureFactory(os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef"))
        _base_bo = SigFactory(
            feats,
            minPointCount=2,
            maxPointCount=3,
            trianglePruneBins=False,
            includeBondOrder=True,
        )
        _base_bo.SetBins([(0, 2), (2, 5), (5, 8)])
        _base_bo.Init()
    return list(Generate.Gen2DFingerprint(mol, _base_bo).GetOnBits())


_encoder = None


def encoder():
    global _encoder
    if _encoder is None:
        _encoder = rdMHFPFingerprint.MHFPEncoder(2048, 42)
    return _encoder


def rd_mhfp(mol):
    return list(encoder().EncodeMol(mol))


def rd_secfp(mol):
    return list(encoder().EncodeSECFPMol(mol).GetOnBits())


def floats_equal(a: list[float], b: list[float]) -> bool:
    return len(a) == len(b) and all(abs(x - y) <= 1e-6 for x, y in zip(a, b))


def rdkit_value(name: str, smi: str):
    """RDKit's value for one SMILES, in a worker process; None when RDKit
    raises."""
    try:
        return FINGERPRINTS[name][2](Chem.MolFromSmiles(smi))
    except Exception:  # noqa: BLE001
        return None


# name: (zchem arguments, parser of zchem's output, RDKit, comparison)
FINGERPRINTS = {
    "layered": (
        ["fp", "--type", "layered", "--format", "bits"],
        ints,
        rd_layered,
        None,
    ),
    "erg": (
        ["fp", "--type", "erg"],
        lambda t: [float(x) for x in t.split(",")],
        rd_erg,
        floats_equal,
    ),
    "gobbi": (["fp", "--type", "gobbi", "--format", "bits"], ints, rd_gobbi, None),
    "gobbi_counts": (
        ["fp", "--type", "gobbi", "--format", "counts"],
        counts,
        rd_gobbi_counts,
        None,
    ),
    "pharm2d": (
        ["fp", "--type", "pharm2d", "--format", "bits"],
        ints,
        rd_pharm2d,
        None,
    ),
    "gobbi_bo": (
        ["fp", "--type", "gobbi", "--bond-order", "--format", "bits"],
        ints,
        rd_gobbi_bo,
        None,
    ),
    "pharm2d_bo": (
        ["fp", "--type", "pharm2d", "--bond-order", "--format", "bits"],
        ints,
        rd_pharm2d_bo,
        None,
    ),
    "mhfp": (["fp", "--type", "mhfp"], ints, rd_mhfp, None),
    "secfp": (["fp", "--type", "secfp", "--format", "bits"], ints, rd_secfp, None),
}


# ---------------------------------------------------------------------------
# Similarity.

BIT_METRICS = {
    "tanimoto": DataStructs.TanimotoSimilarity,
    "dice": DataStructs.DiceSimilarity,
    "cosine": DataStructs.CosineSimilarity,
    "sokal": DataStructs.SokalSimilarity,
    "russel": DataStructs.RusselSimilarity,
    "kulczynski": DataStructs.KulczynskiSimilarity,
    "mcconnaughey": DataStructs.McConnaugheySimilarity,
    "braun-blanquet": DataStructs.BraunBlanquetSimilarity,
    "tversky": lambda a, b: DataStructs.TverskySimilarity(a, b, 0.3, 0.7),
}
COUNT_METRICS = {
    "tanimoto": DataStructs.TanimotoSimilarity,
    "dice": DataStructs.DiceSimilarity,
    "tversky": lambda a, b: DataStructs.TverskySimilarity(a, b, 0.3, 0.7),
}


def compare_similarity(zchem: str, smiles: list[str], mols, report) -> None:
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    query = mols[0]
    qbits = gen.GetFingerprint(query)
    qcounts = gen.GetSparseCountFingerprint(query)
    for counted, metrics in ((False, BIT_METRICS), (True, COUNT_METRICS)):
        for name, func in metrics.items():
            args = ["sim", "--metric", name, "--digits", "17"]
            if name == "tversky":
                args = ["sim", "--tversky", "0.3,0.7", "--digits", "17"]
            if counted:
                args.append("--counts")
            out = run_zchem(zchem, [*args, smiles[0]], smiles)
            label = f"sim_{'counts_' if counted else ''}{name}"
            bad = []
            for smi, mol, text in zip(smiles, mols, out):
                if counted:
                    expected = func(qcounts, gen.GetSparseCountFingerprint(mol))
                else:
                    expected = func(qbits, gen.GetFingerprint(mol))
                if not text or abs(float(text) - expected) > 1e-9:
                    bad.append((smi, text, repr(expected)))
            report(label, len(smiles), bad)


# ---------------------------------------------------------------------------


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("file", type=Path)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--max-heavy", type=int, default=70)
    ap.add_argument("--only", help="comma-separated: " + ",".join(ALL))
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/fingerprints"))
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    args = ap.parse_args()
    only = args.only.split(",") if args.only else ALL
    for name in only:
        if name not in ALL:
            sys.exit(f"unknown fingerprint {name}")

    smiles: list[str] = []
    mols: list[Chem.Mol] = []
    for smi in read_smiles(args.file, args.limit):
        mol = Chem.MolFromSmiles(smi)
        if mol is None or mol.GetNumAtoms() == 0 or not is_ordinary(mol, args.max_heavy):
            continue
        smiles.append(smi)
        mols.append(mol)
    print(f"{len(smiles)} molecules", flush=True)
    args.out.mkdir(parents=True, exist_ok=True)

    cages = {i: Chem.MolToSmiles(m) for i, m in cage_inputs(args.zchem, smiles, DIALECT).items()}
    print(f"{len(cages)} cage inputs (marks on locked bridgeheads zchem drops)", flush=True)

    def report(name: str, total: int, bad: list[tuple], cage: list[tuple] | None = None) -> None:
        cage = cage or []
        print(f"{name:20s} {total:8d} {len(bad):8d} {len(cage):6d}", flush=True)
        for suffix, rows in (("", bad), (".cage", cage)):
            path = args.out / f"{args.file.stem}.{name}{suffix}.tsv"
            with path.open("w") as fh:
                for row in rows:
                    fh.write("\t".join(str(x) for x in row) + "\n")

    print(f"{'fingerprint':20s} {'compared':>8s} {'differ':>8s} {'cage':>6s}")
    for name in only:
        if name == "sim":
            compare_similarity(args.zchem, smiles, mols, report)
            continue
        zargs, parse, _, equal = FINGERPRINTS[name]
        bad = []
        cage = []
        rd_errors = 0
        # In chunks: a MinHash is 2048 numbers per molecule.
        step = 2000
        with multiprocessing.Pool(args.jobs) as pool:
            for begin in range(0, len(smiles), step):
                chunk = smiles[begin : begin + step]
                out = run_zchem(args.zchem, zargs, chunk)
                results = pool.map(functools.partial(rdkit_value, name), chunk, chunksize=32)
                for i, smi, expected, text in zip(range(begin, begin + step), chunk, results, out):
                    if expected is None:
                        # Counted, not compared.
                        rd_errors += 1
                        continue
                    got = parse(text) if text or name != "erg" else None
                    ok = got is not None and (equal(got, expected) if equal else got == expected)
                    if not ok and i in cages and got is not None:
                        again = rdkit_value(name, cages[i])
                        if again is not None and (equal(got, again) if equal else got == again):
                            cage.append((smi, text, ""))
                            continue
                    if not ok:
                        if name == "mhfp":
                            # The positions that differ, not 2048 numbers.
                            text = ",".join(str(i) for i, (x, y) in enumerate(zip(got or [], expected)) if x != y)
                        bad.append((smi, text, "" if name == "mhfp" else expected))
        report(name, len(smiles) - rd_errors, bad, cage)
        if rd_errors:
            print(f"{'':20s} RDKit failed on {rd_errors}")


if __name__ == "__main__":
    main()
