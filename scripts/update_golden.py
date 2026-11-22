#!/usr/bin/env python3
"""Regenerate the canonical column of src/testdata/ccd_sample.tsv.

Run after a deliberate change to zchem's canonical SMILES, then review the
diff: every changed line is a molecule whose canonical form moved.

Usage:
    zig build -Doptimize=ReleaseSafe && python3 scripts/update_golden.py
"""

import subprocess
import sys
from pathlib import Path

PATH = Path("src/testdata/ccd_sample.tsv")


def main() -> None:
    rows = [line.split("\t") for line in PATH.read_text().splitlines() if line]
    proc = subprocess.run(
        ["zig-out/bin/zchem", "canon"],
        input="".join(f"{r[1]}\tx\n" for r in rows),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        sys.exit(f"zchem canon failed on the sample:\n{proc.stderr[-2000:]}")
    out = proc.stdout.splitlines()
    changed = 0
    with PATH.open("w") as fh:
        for row, line in zip(rows, out):
            canon = line.rsplit("\t", 1)[0]
            changed += canon != row[2]
            fh.write(f"{row[0]}\t{row[1]}\t{canon}\n")
    print(f"{len(rows)} molecules, {changed} canonical forms changed")


if __name__ == "__main__":
    main()
