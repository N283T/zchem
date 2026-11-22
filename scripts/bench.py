#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Throughput of canonicalizing a SMILES file: zchem versus RDKit.

Both read every SMILES, perceive the molecule and write canonical SMILES.
zchem is timed as a whole process (including start-up and I/O); RDKit is
timed inside one Python process, excluding the import and file reading.

Usage:
    zig build -Doptimize=ReleaseFast
    uv run scripts/bench.py FILE.smi [--zchem PATH] [--repeat N]
"""

from __future__ import annotations

import argparse
import subprocess
import time
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--repeat", type=int, default=3)
    args = ap.parse_args()

    smiles = [line.split()[0] for line in args.file.read_text().splitlines() if line.split()]

    best_z = float("inf")
    for _ in range(args.repeat):
        t = time.perf_counter()
        subprocess.run([args.zchem, "canon", str(args.file)], capture_output=True, check=False)
        best_z = min(best_z, time.perf_counter() - t)

    best_r = float("inf")
    for _ in range(args.repeat):
        t = time.perf_counter()
        for s in smiles:
            mol = Chem.MolFromSmiles(s)
            if mol is not None:
                Chem.MolToSmiles(mol)
        best_r = min(best_r, time.perf_counter() - t)

    n = len(smiles)
    print(f"molecules  {n}")
    print(f"zchem      {best_z:7.2f} s  {n / best_z:9.0f} mol/s")
    print(f"RDKit      {best_r:7.2f} s  {n / best_r:9.0f} mol/s")
    print(f"ratio      {best_r / best_z:7.1f}x")


if __name__ == "__main__":
    main()
