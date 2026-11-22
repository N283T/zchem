#!/usr/bin/env python3
"""Extract SMILES from the wwPDB Chemical Component Dictionary.

Usage:
    python3 scripts/extract_ccd_smiles.py components.cif.gz [PROGRAM] > ccd.smi

Writes `SMILES<TAB>COMP_ID` for every `SMILES_CANONICAL` descriptor produced
by PROGRAM (default: OpenEye; the other common one is CACTVS). Descriptors
spanning several lines are skipped.
"""

import gzip
import shlex
import sys


def main() -> None:
    path = sys.argv[1]
    program = sys.argv[2] if len(sys.argv) > 2 else "OpenEye"
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if " SMILES_CANONICAL " not in line or program not in line:
                continue
            try:
                fields = shlex.split(line)
            except ValueError:
                continue
            # comp_id type program program_version descriptor
            if len(fields) != 5 or fields[1] != "SMILES_CANONICAL":
                continue
            if not fields[2].startswith(program):
                continue
            print(f"{fields[4]}\t{fields[0]}")


if __name__ == "__main__":
    main()
