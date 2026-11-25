#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of `zchem scaffold` against RDKit's Murcko scaffolds.

For every SMILES both toolkits accept, this compares the canonical SMILES
(RDKit's canonical form, stereo included) of

- the Murcko scaffold: `zchem scaffold` and
  `MurckoScaffold.GetScaffoldForMol`;
- the generic scaffold: `zchem scaffold --generic` and
  `MakeScaffoldGeneric(GetScaffoldForMol(mol))`.

RDKit 2026.09.2 cannot be the oracle for the first: its `MurckoDecompose`
raises "bad any cast" for every molecule (it reads a path matrix that
`getDistanceMat` no longer caches). When that happens the RDKit scaffolds
are computed by a child process that runs RDKit 2025.9.1 (same algorithm),
and read back and canonicalized with the main RDKit.

It prints the number of molecules that differ and writes them to
`OUT/STEM.ITEM.tsv` as `SMILES<TAB>zchem<TAB>RDKit`. A scaffold that differs
only by marks on the bridgeheads of an achiral cage, which zchem drops
("Cage bridgeheads" in docs/rdkit-differences.md; RDKit's scaffold without
them, `compare_rdkit.cage_variants`, is zchem's), is counted as `cage`
(`OUT/STEM.ITEM.cage.tsv`): also when the input's cage is chiral and only
the scaffold, its substituents cut off, is not.

Usage:
    uv run scripts/compare_scaffold.py FILE.smi [--limit N] [--zchem PATH]
                                       [--out DIR]
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

from compare_rdkit import cage_variants

RDLogger.DisableLog("rdApp.*")

FALLBACK_RDKIT = "rdkit==2025.9.1"
# Read the input the way RDKit does (lone-pair centres with a ring-closure digit).
DIALECT = ["--smiles-dialect", "rdkit"]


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


def rdkit_scaffolds(smiles: str) -> tuple[str, str]:
    """Murcko and generic scaffold as SMILES text; "ERR" where RDKit raises."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return "ERR", "ERR"
    try:
        scaffold = MurckoScaffold.GetScaffoldForMol(mol)
        murcko = Chem.MolToSmiles(scaffold)
    except (RuntimeError, ValueError):
        return "ERR", "ERR"
    try:
        generic = Chem.MolToSmiles(MurckoScaffold.MakeScaffoldGeneric(scaffold))
    except (RuntimeError, ValueError):
        generic = "ERR"
    return murcko, generic


def helper(inp: Path, out: Path) -> None:
    with inp.open() as fh, out.open("w") as dst:
        for line in fh:
            murcko, generic = rdkit_scaffolds(line.rstrip("\n"))
            dst.write(f"{murcko}\t{generic}\n")


def oracle(smiles: list[str]) -> list[tuple[str, str]]:
    """RDKit scaffolds, from this process or, when its MurckoDecompose is
    broken, from the fallback release."""
    probe = rdkit_scaffolds("c1ccccc1")[0]
    if probe != "ERR":
        return [rdkit_scaffolds(s) for s in smiles]
    print(
        f"note: MurckoDecompose fails in this RDKit; using {FALLBACK_RDKIT}",
        file=sys.stderr,
    )
    with tempfile.TemporaryDirectory() as tmp:
        inp, out = Path(tmp) / "in.smi", Path(tmp) / "out.tsv"
        inp.write_text("".join(f"{s}\n" for s in smiles))
        subprocess.run(
            [
                "uv",
                "run",
                "--no-project",
                "--with",
                FALLBACK_RDKIT,
                "python",
                __file__,
                "--helper",
                str(inp),
                str(out),
            ],
            check=True,
        )
        rows = [ln.split("\t") for ln in out.read_text().split("\n")[: len(smiles)]]
    return [(r[0], r[1]) for r in rows]


def canonical(text: str) -> str:
    """RDKit's canonical SMILES of `text`; "ERR" when RDKit cannot read it."""
    if text == "ERR":
        return text
    if text == "":
        return ""
    mol = Chem.MolFromSmiles(text)
    return "ERR" if mol is None else Chem.MolToSmiles(mol)


def run_zchem(zchem: str, args: list[str], smiles: list[str]) -> list[str]:
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        # A trailing marker column keeps empty output distinguishable.
        fh.write("".join(f"{s}\tx\n" for s in smiles))
        tmp = fh.name
    try:
        proc = subprocess.run([zchem, *args, tmp], capture_output=True, text=True, check=False)
    finally:
        Path(tmp).unlink()
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem {' '.join(args)} failed ({proc.returncode}):\n{proc.stderr[-2000:]}")
    lines = proc.stdout.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if len(lines) != len(smiles):
        sys.exit(f"zchem {' '.join(args)} returned {len(lines)} lines for {len(smiles)} inputs")
    return [ln.removesuffix("\tx") for ln in lines]


def main() -> None:
    if len(sys.argv) == 4 and sys.argv[1] == "--helper":
        helper(Path(sys.argv[2]), Path(sys.argv[3]))
        return
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare"))
    args = ap.parse_args()

    smiles = read_smiles(args.file, args.limit)
    zchem_out = {
        "scaffold": run_zchem(args.zchem, ["scaffold", *DIALECT], smiles),
        "scaffold_generic": run_zchem(args.zchem, ["scaffold", "--generic", *DIALECT], smiles),
    }
    expected = oracle(smiles)
    rdkit_out = {
        "scaffold": [e[0] for e in expected],
        "scaffold_generic": [e[1] for e in expected],
    }

    mismatches: dict[str, list[str]] = {name: [] for name in zchem_out}
    cage: dict[str, list[str]] = {name: [] for name in zchem_out}
    skipped = 0
    compared = 0
    for i, smi in enumerate(smiles):
        if Chem.MolFromSmiles(smi) is None:
            skipped += 1
            continue
        compared += 1
        for name in zchem_out:
            want = canonical(rdkit_out[name][i])
            if want == "ERR":
                # RDKit raised (valence check of the scaffold): nothing to compare.
                continue
            got = canonical(zchem_out[name][i])
            if got != want:
                mol = Chem.MolFromSmiles(want)
                only_cage = mol is not None and any(canonical(Chem.MolToSmiles(v)) == got for v in cage_variants(mol))
                (cage if only_cage else mismatches)[name].append(f"{smi}\t{got}\t{want}")

    args.out.mkdir(parents=True, exist_ok=True)
    print(f"file       {args.file}")
    print(f"molecules  {len(smiles)}")
    print(f"compared   {compared}  (parsed by RDKit; {skipped} not)")
    print(f"mismatches {'':19s}{'differ':>7s}{'cage':>6s}")
    for name, rows in mismatches.items():
        (args.out / f"{args.file.stem}.{name}.tsv").write_text("".join(r + "\n" for r in rows))
        (args.out / f"{args.file.stem}.{name}.cage.tsv").write_text("".join(r + "\n" for r in cage[name]))
        print(f"  {name:28s}{len(rows):7d}{len(cage[name]):6d}")
    print(f"details    {args.out}/{args.file.stem}.*.tsv")


if __name__ == "__main__":
    main()
