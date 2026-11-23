#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
"""Order independence of `zchem canon` on molecules with dummy atoms.

Atoms of the input SMILES are replaced by `*` at random (aromatic atoms only,
or any atom with `--any`). Every mutant zchem accepts is then checked the way
`compare_rdkit.py` checks `self`: the canonical SMILES is written again in
shuffled atom orders (`--shuffle`) and each of those, and the canonical
SMILES itself, must canonicalize to the same string.

    order_dependent  some atom order gave a different canonical SMILES
    unreadable       zchem could not read what it wrote

Both must be 0. Failures go to `OUT/order_dependent.tsv` and
`OUT/unreadable.tsv` (input, canonical SMILES, first offending string).

Usage:
    uv run scripts/fuzz_dummies.py FILE.smi [--any] [--per N] [--max K]
                                   [--seed S] [--shuffles 1,2,3] [--limit N]
                                   [--zchem PATH] [--out DIR]
"""

from __future__ import annotations

import argparse
import random
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ANY_ATOM = re.compile(r"\[[^\]]*\]|Cl|Br|[BCNOPSFI]|[cnops]")
AROMATIC_BRACKET = re.compile(r"\[\d*(se|te|[bcnops])[@H+\-\d]*\]")


def atom_spans(smiles: str, any_atom: bool) -> list[tuple[int, int]]:
    """Positions of the atoms that may be replaced."""
    spans = []
    for m in ANY_ATOM.finditer(smiles):
        token = m.group()
        aromatic = bool(AROMATIC_BRACKET.fullmatch(token)) if token.startswith("[") else token.islower()
        if any_atom or aromatic:
            spans.append(m.span())
    return spans


def mutate(smiles: str, rng: random.Random, count: int, any_atom: bool) -> str | None:
    spans = atom_spans(smiles, any_atom)
    if not spans:
        return None
    for start, end in sorted(rng.sample(spans, min(count, len(spans))), reverse=True):
        smiles = smiles[:start] + "*" + smiles[end:]
    return smiles


def run_zchem(zchem: str, smiles: list[str], extra: list[str]) -> list[str | None]:
    """Runs `zchem canon` on a batch; a failed line comes back as None."""
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        # A trailing marker column keeps empty SMILES lines distinguishable.
        fh.write("".join(f"{s}\tx\n" for s in smiles))
        tmp = fh.name
    try:
        proc = subprocess.run([zchem, "canon", *extra, tmp], capture_output=True, text=True, check=False)
    finally:
        Path(tmp).unlink()
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem failed ({proc.returncode}):\n{proc.stderr[-2000:]}")
    lines = proc.stdout.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if len(lines) != len(smiles):
        sys.exit(f"zchem returned {len(lines)} lines for {len(smiles)} inputs")
    failed: set[int] = set()
    for err in proc.stderr.splitlines():
        if err.startswith("line "):
            failed.add(int(err.split(":")[0][5:]) - 1)
    return [None if i in failed else ln.rsplit("\t", 1)[0] for i, ln in enumerate(lines)]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--any", action="store_true", help="replace any atom, not only aromatic ones")
    ap.add_argument("--per", type=int, default=4, help="mutants per input SMILES")
    ap.add_argument("--max", type=int, default=3, help="most atoms replaced in one mutant")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--shuffles", default="1,2,3,4,5", help="seeds for `zchem canon --shuffle`")
    ap.add_argument("--limit", type=int, help="number of input SMILES to use")
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/fuzz_dummies"))
    args = ap.parse_args()

    rng = random.Random(args.seed)
    mutants: dict[str, None] = {}
    n_inputs = 0
    with args.file.open() as fh:
        for line in fh:
            parts = line.split()
            if not parts or parts[0].lower() in {"smiles", "smi"}:
                continue
            n_inputs += 1
            for j in range(args.per):
                mutant = mutate(parts[0], rng, 1 + j % args.max, args.any)
                if mutant:
                    mutants[mutant] = None
            if args.limit and n_inputs >= args.limit:
                break
    smiles = list(mutants)

    canon = run_zchem(args.zchem, smiles, [])
    accepted = [i for i, c in enumerate(canon) if c is not None]
    good = [canon[i] or "" for i in accepted]
    differ: dict[int, str] = {}
    unreadable: dict[int, str] = {}

    def compare(written: list[str | None]) -> None:
        again = run_zchem(args.zchem, [w or "" for w in written], [])
        for i, reference, w, a in zip(accepted, good, written, again):
            if w is None or a is None:
                unreadable.setdefault(i, w or "(not written)")
            elif a != reference:
                differ.setdefault(i, f"{w}\t{a}")

    compare(list(good))
    for seed in args.shuffles.split(","):
        compare(run_zchem(args.zchem, good, ["--shuffle", seed]))

    args.out.mkdir(parents=True, exist_ok=True)
    for name, found in (("order_dependent", differ), ("unreadable", unreadable)):
        with (args.out / f"{name}.tsv").open("w") as fh:
            for i in sorted(found):
                fh.write(f"{smiles[i]}\t{canon[i]}\t{found[i]}\n")
    print(f"mutants={len(smiles)} accepted={len(accepted)} order_dependent={len(differ)} unreadable={len(unreadable)}")


if __name__ == "__main__":
    main()
