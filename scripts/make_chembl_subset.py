#!/usr/bin/env python3
"""A fixed subset of ChEMBL as a SMILES file, the benchmark input.

Reads `chembl_NN_chemreps.txt.gz` (ChEMBL's chemical representations file:
chembl_id, canonical_smiles, standard_inchi, standard_inchi_key) and writes
`SMILES<TAB>CHEMBL_ID` lines for the N compounds whose SHA-256 of
"SEED:CHEMBL_ID" sorts first. The choice depends only on the identifiers, the
seed and N, not on the order of the file, so the same release, seed and size
give the same subset (in the same order) on every machine. Compounds without
a SMILES (some biologics) are skipped before the draw.

Usage:
    aria2c -x 8 https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/chembl_37_chemreps.txt.gz
    python3 scripts/make_chembl_subset.py chembl_37_chemreps.txt.gz -n 1000000 > work/chembl.smi
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import sys


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("chemreps", help="chembl_NN_chemreps.txt.gz")
    ap.add_argument("-n", type=int, default=1_000_000, help="number of compounds (default 1,000,000)")
    ap.add_argument("--seed", default="zchem-bench", help="text mixed into the hash (default zchem-bench)")
    args = ap.parse_args()

    keyed: list[tuple[bytes, str, str]] = []
    with gzip.open(args.chemreps, "rt", encoding="utf-8") as f:
        header = f.readline().rstrip("\n").split("\t")
        if header[:2] != ["chembl_id", "canonical_smiles"]:
            sys.exit(f"unexpected header: {header}")
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 2 or not cols[1]:
                continue
            ident, smiles = cols[0], cols[1]
            key = hashlib.sha256(f"{args.seed}:{ident}".encode()).digest()
            keyed.append((key, ident, smiles))
    keyed.sort()
    out = sys.stdout
    for _, ident, smiles in keyed[: args.n]:
        out.write(f"{smiles}\t{ident}\n")
    print(f"{len(keyed)} compounds with SMILES, wrote {min(args.n, len(keyed))}", file=sys.stderr)


if __name__ == "__main__":
    main()
