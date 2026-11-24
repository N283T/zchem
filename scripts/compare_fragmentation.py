#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of `zchem brics`, `zchem recap` and `zchem
stereoisomers` against RDKit.

Only ordinary organic molecules are compared: elements H, B, C, N, O, F,
Si, P, S, Cl, Br and I, at most `--max-atoms` heavy atoms (60). For each,
the sets of RDKit-canonical SMILES (stereo included) are compared:

- brics         `zchem brics` and `BRICS.BRICSDecompose(mol)`
- brics_all     `--all-nodes` and `BRICSDecompose(mol, keepNonLeafNodes=True)`
- brics_break   `--break` and `Chem.MolToSmiles(BRICS.BreakBRICSBonds(mol))`
- recap         `zchem recap` and `Recap.RecapDecompose(mol).GetLeaves()`
- recap_all     `--all` and `RecapDecompose(mol).GetAllChildren()`
- stereo        `zchem stereoisomers` and `EnumerateStereoisomers(mol)`
- stereo_all    `--all-centres` and `onlyUnassigned=False`

Stereoisomers are only compared for molecules whose
`GetStereoisomerCount` is at most `--max-stereo` (256): beyond 1024 RDKit
samples at random. A second line, "by InChI", counts the molecules whose
isomers differ as sets of standard InChI: the toolkits can write the same
isomer with different marks (ring stereo, cages), and InChI tells those
apart from real differences (`ITEM.inchi.tsv`, with the two counts). See
"Fragmentation and stereoisomers" in `docs/rdkit-differences.md`.

Cage bridgeheads: zchem drops the marks on the locked bridgeheads of an
achiral cage that the rest of the molecule does not tell apart (a tropane
without the 3-position, memantine; see "Cage bridgeheads" in
`docs/rdkit-differences.md`), RDKit keeps them. Where zchem reads the input
as the input without such marks (`compare_rdkit.cage_variants`), RDKit is
given that molecule too; their number is printed as `cage inputs`. A
molecule whose results differ only by such marks on the products (RDKit's
products become zchem's once marks on locked bridgeheads are removed) is
counted as `cage`, not `differ`.

Order independence: every molecule is also written with its atoms in
`--shuffles` random orders, and zchem's output for those must be the same
text as for the original (`order_dependent`).

Mismatches are written to `OUT/STEM.ITEM.tsv` as
`SMILES<TAB>only zchem<TAB>only RDKit`.

Usage:
    uv run scripts/compare_fragmentation.py FILE.smi [--limit N]
        [--sample N] [--seed S] [--items brics,recap,...] [--shuffles K]
        [--max-atoms N] [--max-stereo N] [--jobs N] [--zchem PATH]
        [--out DIR]
"""

from __future__ import annotations

import argparse
import multiprocessing
import random
import subprocess
import sys
import tempfile
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import BRICS, Recap
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    GetStereoisomerCount,
    StereoEnumerationOptions,
)

from compare_rdkit import cage_variants

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
ITEMS = [
    "brics",
    "brics_all",
    "brics_break",
    "recap",
    "recap_all",
    "stereo",
    "stereo_all",
]
ZCHEM_ARGS = {
    "brics": ["brics"],
    "brics_all": ["brics", "--all-nodes"],
    "brics_break": ["brics", "--break"],
    "recap": ["recap"],
    "recap_all": ["recap", "--all"],
    "stereo": ["stereoisomers"],
    "stereo_all": ["stereoisomers", "--all-centres"],
}
# Read the input the way RDKit does (lone-pair centres with a ring-closure digit).
DIALECT = ["--smiles-dialect", "rdkit"]
MAX_STEREO = 256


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


def is_organic(mol: Chem.Mol, max_atoms: int) -> bool:
    if mol.GetNumHeavyAtoms() > max_atoms or mol.GetNumHeavyAtoms() == 0:
        return False
    return all(a.GetAtomicNum() in ORGANIC for a in mol.GetAtoms())


def canonical(text: str) -> str:
    """RDKit's canonical SMILES. For some ring stereo (a ring with a mark on
    every other atom) RDKit's canonical form of its own canonical SMILES is
    a second string, and back: the smaller of the two is taken."""
    mol = Chem.MolFromSmiles(text)
    if mol is None:
        return "ERR"
    first = Chem.MolToSmiles(mol)
    again = Chem.MolFromSmiles(first)
    second = Chem.MolToSmiles(again) if again is not None else first
    return min(first, second)


def canonical_set(texts) -> tuple[str, ...]:
    return tuple(sorted({canonical(t) for t in texts}))


def oracle(job: tuple[str, list[str], int]) -> dict[str, tuple[str, ...] | None]:
    """RDKit's answer per item: a sorted tuple of canonical SMILES, None when
    the item is not compared for this molecule, ("ERR",) when RDKit raises."""
    smiles, items, max_stereo = job
    mol = Chem.MolFromSmiles(smiles)
    out: dict[str, tuple[str, ...] | None] = {}
    for item in items:
        try:
            if item == "brics":
                out[item] = canonical_set(BRICS.BRICSDecompose(Chem.Mol(mol)))
            elif item == "brics_all":
                out[item] = canonical_set(BRICS.BRICSDecompose(Chem.Mol(mol), keepNonLeafNodes=True))
            elif item == "brics_break":
                out[item] = (canonical(Chem.MolToSmiles(BRICS.BreakBRICSBonds(Chem.Mol(mol)))),)
            elif item in ("recap", "recap_all"):
                tree = Recap.RecapDecompose(Chem.Mol(mol))
                nodes = tree.GetLeaves() if item == "recap" else tree.GetAllChildren()
                out[item] = canonical_set(nodes.keys())
            elif item in ("stereo", "stereo_all"):
                opts = StereoEnumerationOptions(onlyUnassigned=item == "stereo")
                if GetStereoisomerCount(mol, opts) > max_stereo:
                    out[item] = None
                    continue
                isomers = EnumerateStereoisomers(Chem.Mol(mol), options=opts)
                out[item] = canonical_set(Chem.MolToSmiles(x) for x in isomers)
        except Exception:  # noqa: BLE001 - RDKit raises many kinds
            out[item] = ("ERR",)
    return out


def only_cage_marks(only_z: list[str], only_r: list[str]) -> bool:
    """Whether RDKit's products become zchem's, one for one, once marks on
    locked cage bridgeheads are removed from them."""
    if not only_r or len(only_z) != len(only_r):
        return False
    left = set(only_z)
    for r in only_r:
        mol = Chem.MolFromSmiles(r)
        if mol is None:
            return False
        match = next(
            (c for v in cage_variants(mol) if (c := canonical(Chem.MolToSmiles(v))) in left),
            None,
        )
        if match is None:
            return False
        left.remove(match)
    return True


def inchi_set(smiles) -> tuple[str, ...]:
    """Standard InChI of each SMILES: two isomers written with different
    marks (ring stereo, cages) have the same InChI."""
    out = set()
    for s in smiles:
        mol = Chem.MolFromSmiles(s)
        out.add("ERR" if mol is None else Chem.MolToInchi(mol))
    return tuple(sorted(out))


def shuffled(smiles: str, rng: random.Random) -> str:
    mol = Chem.MolFromSmiles(smiles)
    order = list(range(mol.GetNumAtoms()))
    rng.shuffle(order)
    return Chem.MolToSmiles(Chem.RenumberAtoms(mol, order), canonical=False)


def run_zchem(zchem: str, args: list[str], smiles: list[str]) -> tuple[list[list[str]], set[int]]:
    """zchem's output per input line (split at spaces) and the lines it
    reported failures for (zero-based)."""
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
        sys.exit(f"zchem {' '.join(args)} returned {len(lines)} lines for {len(smiles)} inputs")
    failed = set()
    for ln in proc.stderr.splitlines():
        if ln.startswith("line "):
            failed.add(int(ln.split()[1].rstrip(":")) - 1)
    return [ln.removesuffix("\tx").split() for ln in lines], failed


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--sample", type=int, help="compare a random sample of this many molecules")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--items", default=",".join(ITEMS))
    ap.add_argument("--shuffles", type=int, default=1)
    ap.add_argument("--max-atoms", type=int, default=60)
    ap.add_argument("--max-stereo", type=int, default=MAX_STEREO)
    ap.add_argument("--jobs", type=int, default=max(1, multiprocessing.cpu_count() - 2))
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare"))
    args = ap.parse_args()
    items = [i for i in args.items.split(",") if i]
    for i in items:
        if i not in ITEMS:
            sys.exit(f"unknown item {i} (one of {', '.join(ITEMS)})")

    read = read_smiles(args.file, args.limit)
    smiles = []
    for s in read:
        mol = Chem.MolFromSmiles(s)
        if mol is not None and is_organic(mol, args.max_atoms):
            smiles.append(s)
    selected = len(smiles)
    if args.sample and args.sample < len(smiles):
        smiles = random.Random(args.seed).sample(smiles, args.sample)

    rng = random.Random(args.seed)
    shuffles = [[shuffled(s, rng) for s in smiles] for _ in range(args.shuffles)]
    # The shuffled SMILES are written by RDKit, which drops marks it does
    # not take for stereo (and zchem may): where zchem's canonical SMILES of
    # a shuffle differs from that of the input, the molecule is left out of
    # the order check.
    canon_in = run_zchem(args.zchem, ["canon"], smiles)[0]
    changed = set()
    for sh in shuffles:
        for i, line in enumerate(run_zchem(args.zchem, ["canon"], sh)[0]):
            if line != canon_in[i]:
                changed.add(i)

    # RDKit gets the molecule zchem reads where the two differ only by
    # marks on locked cage bridgeheads.
    oracle_input = list(smiles)
    cage_inputs = 0
    for i, s in enumerate(smiles):
        if not canon_in[i] or canonical(s) == canonical(canon_in[i][0]):
            continue
        target = canonical(canon_in[i][0])
        for variant in cage_variants(Chem.MolFromSmiles(s)):
            text = Chem.MolToSmiles(variant)
            if canonical(text) == target:
                oracle_input[i] = text
                cage_inputs += 1
                break

    with multiprocessing.Pool(args.jobs) as pool:
        expected = pool.map(oracle, [(s, items, args.max_stereo) for s in oracle_input], chunksize=16)

    args.out.mkdir(parents=True, exist_ok=True)
    print(f"file        {args.file}")
    print(f"molecules   {len(read)}  ({selected} organic, up to {args.max_atoms} heavy atoms; {len(smiles)} compared)")
    print(f"shuffles    {args.shuffles}  ({len(changed)} molecules read differently once shuffled, not order-checked)")
    print(f"cage inputs {cage_inputs}  (marks on locked bridgeheads zchem drops; RDKit given the same molecule)")
    print(f"{'item':14s}{'compared':>9s}{'differ':>8s}{'cage':>6s}{'z_fail':>8s}{'rd_fail':>8s}{'order_dep':>10s}")
    for item in items:
        got, z_failed = run_zchem(args.zchem, ZCHEM_ARGS[item], smiles)
        others = [run_zchem(args.zchem, ZCHEM_ARGS[item], sh)[0] for sh in shuffles]
        compared = differ = cage = rd_fail = order_dep = 0
        rows: list[str] = []
        dep_rows: list[str] = []
        inchi_rows: list[str] = []
        for i, smi in enumerate(smiles):
            want = expected[i].get(item)
            if want is None:
                continue
            if i not in changed and any(sorted(o[i]) != sorted(got[i]) for o in others):
                order_dep += 1
                dep_rows.append(f"{smi}\t{' '.join(got[i])}\t{' | '.join(' '.join(o[i]) for o in others)}")
            if want == ("ERR",):
                rd_fail += 1
                continue
            if i in z_failed:
                continue
            compared += 1
            mine = canonical_set(got[i]) if item != "brics_break" else (canonical(got[i][0]) if got[i] else "",)
            if mine != want:
                only_z = sorted(set(mine) - set(want))
                only_r = sorted(set(want) - set(mine))
                if only_cage_marks(only_z, only_r):
                    cage += 1
                    continue
                differ += 1
                rows.append(f"{smi}\t{' '.join(only_z)}\t{' '.join(only_r)}")
                if item.startswith("stereo"):
                    mine_i, want_i = inchi_set(mine), inchi_set(want)
                    if mine_i != want_i:
                        inchi_rows.append(f"{smi}\t{len(mine)}\t{len(want)}\t{' '.join(only_z)}\t{' '.join(only_r)}")
        (args.out / f"{args.file.stem}.{item}.tsv").write_text("".join(r + "\n" for r in rows))
        (args.out / f"{args.file.stem}.{item}.order.tsv").write_text("".join(r + "\n" for r in dep_rows))
        print(f"{item:14s}{compared:9d}{differ:8d}{cage:6d}{len(z_failed):8d}{rd_fail:8d}{order_dep:10d}")
        if item.startswith("stereo"):
            (args.out / f"{args.file.stem}.{item}.inchi.tsv").write_text("".join(r + "\n" for r in inchi_rows))
            print(f"{'  by InChI':14s}{compared:9d}{len(inchi_rows):8d}")
    print(f"details     {args.out}/{args.file.stem}.ITEM.tsv (and ITEM.order.tsv)")


if __name__ == "__main__":
    main()
