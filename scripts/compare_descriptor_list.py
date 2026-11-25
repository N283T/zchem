#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of `zchem desc --rdkit` against `Descriptors.CalcMolDescriptors`.

Every molecule of the input that RDKit reads, that has at most MAX_HEAVY heavy
atoms and only H, B, C, N, O, F, Si, P, S, Cl, Br, I atoms (no metals, no
dummy atoms) is run through both toolkits. For each of the 217 descriptors the
script counts the molecules whose values differ by more than a relative
tolerance (default 1e-6; an absolute floor of 1e-9 covers values near zero) and
writes them to `OUT/STEM.NAME.tsv` as `SMILES<TAB>zchem<TAB>RDKit`. A value one
side reports and the other does not (NaN, `None`) counts as a difference.

A molecule whose stereo marks on the bridgeheads of an achiral cage zchem
drops ("Cage bridgeheads" in docs/rdkit-differences.md;
`compare_rdkit.cage_inputs`) is also given to RDKit without those marks; a
difference that goes away then is counted as `cage`, not as a mismatch, and
written to `OUT/STEM.NAME.cage.tsv`. `differ_on_cage` counts the mismatches
that remain on such inputs (RDKit's value does not depend on those marks,
as `SPS`, whose potential stereocentres include such bridgeheads).

The summary lists only the descriptors with mismatches (or cage
differences); the first line says how many molecules were compared.

Usage:
    uv run scripts/compare_descriptor_list.py FILE.smi [--limit N] [--sample N]
        [--seed S] [--rtol X] [--max-heavy N] [--zchem PATH] [--out DIR]
        [--jobs N] [--write-reference TSV]
"""

from __future__ import annotations

import argparse
import math
import random
import subprocess
import sys
import tempfile
from multiprocessing import Pool
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

from compare_rdkit import cage_inputs

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
ABS_FLOOR = 1e-9


def ordinary(smiles: str, max_heavy: int) -> bool:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumHeavyAtoms() > max_heavy or mol.GetNumAtoms() == 0:
        return False
    return all(a.GetAtomicNum() in ORGANIC for a in mol.GetAtoms())


def rdkit_values(smiles: str | Chem.Mol) -> list[float | None]:
    mol = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else smiles
    res = Descriptors.CalcMolDescriptors(mol)
    out = []
    for name, _ in Descriptors._descList:
        v = res[name]
        out.append(None if v is None or (isinstance(v, float) and math.isnan(v)) else float(v))
    return out


def differ(z: float | None, r: float | None, rtol: float) -> bool:
    if z is None or r is None:
        return z is not r
    if math.isinf(z) or math.isinf(r):
        return z != r
    return abs(z - r) > ABS_FLOOR + rtol * abs(r)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--limit", type=int, help="read only the first N lines")
    ap.add_argument("--sample", type=int, help="compare a random sample of N molecules")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--rtol", type=float, default=1e-6)
    ap.add_argument("--max-heavy", type=int, default=70)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare_list"))
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument(
        "--write-reference",
        type=Path,
        metavar="TSV",
        help="write RDKit's values for the molecules (SMILES, then one column per "
        "descriptor, empty for None) and stop; src/testdata/descriptor_list.tsv is "
        "made from src/testdata/descriptor_list.smi this way",
    )
    args = ap.parse_args()

    smiles = []
    for line in args.file.read_text().splitlines():
        if line.strip():
            smiles.append(line.split()[0])
    if args.limit:
        smiles = smiles[: args.limit]
    with Pool(args.jobs) as pool:
        keep = pool.starmap(ordinary, [(s, args.max_heavy) for s in smiles], chunksize=256)
    smiles = [s for s, k in zip(smiles, keep) if k]
    if args.sample and args.sample < len(smiles):
        smiles = random.Random(args.seed).sample(smiles, args.sample)
    print(f"molecules compared: {len(smiles)}")

    if args.write_reference:
        header = "\t".join(["smiles"] + [n for n, _ in Descriptors._descList])
        with open(args.write_reference, "w") as f:
            f.write(header + "\n")
            for smi in smiles:
                cells = ["" if v is None else repr(v) for v in rdkit_values(smi)]
                f.write("\t".join([smi] + cells) + "\n")
        return

    names = [n for n, _ in Descriptors._descList]
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "in.smi"
        src.write_text("\n".join(smiles) + "\n")
        proc = subprocess.run(
            [args.zchem, "desc", "--rdkit", str(src)],
            capture_output=True,
            text=True,
            check=True,
        )
    rows = proc.stdout.splitlines()
    header = rows[0].split("\t")
    # The last header cell names the input's name column (empty here).
    if header[-1] == "name":
        header.pop()
    if header[1:] != names:
        sys.exit("zchem and RDKit disagree on the descriptor names or their order")
    rows = rows[1:]
    if len(rows) != len(smiles):
        sys.exit(f"zchem wrote {len(rows)} rows for {len(smiles)} molecules")

    with Pool(args.jobs) as pool:
        expected = pool.map(rdkit_values, smiles, chunksize=64)
    cages = cage_inputs(args.zchem, smiles)
    print(
        f"cage inputs: {len(cages)}  (marks on locked bridgeheads zchem drops; RDKit also given the input without them)"
    )

    bad: dict[str, list[tuple[str, str, float | None]]] = {n: [] for n in names}
    cage: dict[str, list[tuple[str, str, float | None]]] = {n: [] for n in names}
    on_cage = dict.fromkeys(names, 0)
    for i, (smi, row, ref) in enumerate(zip(smiles, rows, expected)):
        cells = row.split("\t")[1:]
        variant = None
        for k, (name, cell, r) in enumerate(zip(names, cells, ref)):
            z = float(cell) if cell else None
            if differ(z, r, args.rtol):
                if i in cages:
                    if variant is None:
                        variant = rdkit_values(cages[i])
                    if not differ(z, variant[k], args.rtol):
                        cage[name].append((smi, cell, r))
                        continue
                    on_cage[name] += 1
                bad[name].append((smi, cell, r))

    args.out.mkdir(parents=True, exist_ok=True)
    stem = args.file.stem
    total = 0
    print(f"{'descriptor':34s} {'differ':>6s} {'cage':>5s} {'differ_on_cage':>14s}")
    for name in names:
        items = bad[name]
        if not items and not cage[name]:
            continue
        if items:
            total += 1
        print(f"{name:34s} {len(items):6d} {len(cage[name]):5d} {on_cage[name]:14d}")
        for suffix, rows_out in (("", items), (".cage", cage[name])):
            with open(args.out / f"{stem}.{name}{suffix}.tsv", "w") as f:
                for smi, cell, r in rows_out:
                    f.write(f"{smi}\t{cell}\t{'' if r is None else repr(r)}\n")
    print(f"descriptors with mismatches: {total} of {len(names)}")


if __name__ == "__main__":
    main()
