#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Check zchem's SMILES reading against the InChI stored in the wwPDB CCD.

Every component in the Chemical Component Dictionary carries SMILES written
by OpenEye and by CACTVS and an InChI computed from the model itself. The
InChI is ground truth that does not pass through any SMILES reader, so it can
arbitrate when zchem and RDKit read a SMILES differently.

For each SMILES this compares three InChIs: the stored one, the one RDKit
derives from the SMILES directly, and the one RDKit derives from zchem's
canonical SMILES of it (zchem's output uses only unambiguous constructs).

Usage:
    uv run scripts/compare_ccd_inchi.py components.cif.gz [--program OpenEye]
                                        [--limit N] [--zchem PATH] [--out DIR]
"""

from __future__ import annotations

import argparse
import gzip
import shlex
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")


def read_ccd(path: Path, program: str) -> list[tuple[str, str, str]]:
    smiles: dict[str, str] = {}
    inchi: dict[str, str] = {}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            is_smiles = " SMILES_CANONICAL " in line and program in line
            is_inchi = " InChI " in line and "InChI=" in line
            if not (is_smiles or is_inchi):
                continue
            try:
                f = shlex.split(line)
            except ValueError:
                continue
            if len(f) != 5:
                continue
            if f[1] == "SMILES_CANONICAL" and f[2].startswith(program):
                smiles[f[0]] = f[4]
            elif f[1] == "InChI":
                inchi[f[0]] = f[4]
    return [(cid, smiles[cid], inchi[cid]) for cid in smiles if cid in inchi]


def run_zchem(zchem: str, smiles: list[str]) -> list[str | None]:
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        fh.write("".join(f"{s}\tx\n" for s in smiles))
        tmp = fh.name
    try:
        proc = subprocess.run([zchem, "canon", tmp], capture_output=True, text=True, check=False)
    finally:
        Path(tmp).unlink()
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem failed ({proc.returncode}):\n{proc.stderr[-2000:]}")
    lines = proc.stdout.split("\n")[: len(smiles)]
    failed = {int(e.split(":")[0][5:]) - 1 for e in proc.stderr.splitlines() if e.startswith("line ")}
    return [None if i in failed else ln.rsplit("\t", 1)[0] for i, ln in enumerate(lines)]


def to_inchi(smiles: str | None) -> str | None:
    if smiles is None:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        return Chem.MolToInchi(mol) or None
    except Exception:  # noqa: BLE001 - InChI can fail on odd inputs
        return None


def stereo_layers(inchi: str) -> tuple[str, ...]:
    return tuple(p for p in inchi.split("/") if p[:1] in "btms")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ccd", type=Path)
    ap.add_argument("--program", default="OpenEye", help="OpenEye or CACTVS")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare"))
    args = ap.parse_args()

    rows = read_ccd(args.ccd, args.program)
    if args.limit:
        rows = rows[: args.limit]
    z_out = run_zchem(args.zchem, [r[1] for r in rows])

    stats: Counter[str] = Counter()
    only_rdkit: list[str] = []
    only_zchem: list[str] = []
    neither: list[str] = []
    for (cid, smi, truth), zc in zip(rows, z_out):
        direct = to_inchi(smi)
        via = to_inchi(zc)
        if direct is None or via is None:
            stats["skipped"] += 1
            continue
        # Only molecules whose constitution RDKit reproduces are informative;
        # the rest differ from the stored InChI for unrelated reasons
        # (protonation, metals, tautomers).
        if direct.split("/")[1:3] != truth.split("/")[1:3]:
            stats["constitution_differs"] += 1
            continue
        stats["compared"] += 1
        t, d, v = stereo_layers(truth), stereo_layers(direct), stereo_layers(via)
        row = f"{cid}\t{smi}\t{zc}\t{'/'.join(t)}\t{'/'.join(d)}\t{'/'.join(v)}"
        if d == t and v == t:
            stats["both_agree"] += 1
        elif v == t:
            stats["only_zchem"] += 1
            only_zchem.append(row)
        elif d == t:
            stats["only_rdkit"] += 1
            only_rdkit.append(row)
        else:
            stats["neither"] += 1
            neither.append(row)

    args.out.mkdir(parents=True, exist_ok=True)
    tag = f"ccd_inchi_{args.program.lower()}"
    (args.out / f"{tag}.only_rdkit.tsv").write_text("".join(r + "\n" for r in only_rdkit))
    (args.out / f"{tag}.only_zchem.tsv").write_text("".join(r + "\n" for r in only_zchem))
    (args.out / f"{tag}.neither.tsv").write_text("".join(r + "\n" for r in neither))

    print(f"program                         {args.program}")
    print(f"components                      {len(rows)}")
    print(f"skipped (parse or InChI error)  {stats['skipped']}")
    print(f"constitution differs from CCD   {stats['constitution_differs']}")
    print(f"stereo compared                 {stats['compared']}")
    print(f"  zchem and RDKit match CCD     {stats['both_agree']}")
    print(f"  only zchem matches CCD        {stats['only_zchem']}")
    print(f"  only RDKit matches CCD        {stats['only_rdkit']}")
    print(f"  neither matches CCD           {stats['neither']}")
    print(f"details                         {args.out}/{tag}.*.tsv")


if __name__ == "__main__":
    main()
