#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["mmpdb", "rdkit"]
# ///
"""Differential test of `zchem mmp-index` against `mmpdb`.

Builds an MMP database with `mmpdb fragment` + `mmpdb index` and compares the
radius-0 transformation rules, pair counts, and all 12 property delta statistics
(count, avg, std, kurtosis, skewness, min, q1, median, q3, max, paired_t,
p_value) against `zchem mmp-index rules`.

Usage:
    uv run scripts/compare_mmp_index.py [--zchem PATH] [--tol TOL]
"""

from __future__ import annotations

import argparse
import sqlite3
import subprocess
import sys
import tempfile
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

# Diverse congeneric series covering 1-cut, H-replacements, 2-cut linkers,
# and 3-cut cores with realistic non-constant property deltas (MolLogP + TPSA).
SERIES = [
    ("c1", "c1ccccc1"),
    ("c2", "Cc1ccccc1"),
    ("c3", "CCc1ccccc1"),
    ("c4", "Oc1ccccc1"),
    ("c5", "COc1ccccc1"),
    ("c6", "Fc1ccccc1"),
    ("c7", "Clc1ccccc1"),
    ("c8", "Nc1ccccc1"),
    ("c9", "Cc1ccc(O)cc1"),
    ("c10", "Cc1ccc(F)cc1"),
    ("c11", "Cc1ccc(Cl)cc1"),
    ("c12", "Cc1ccc(N)cc1"),
    ("c13", "Cc1ccc(OC)cc1"),
    ("c14", "Oc1ccc(F)cc1"),
    ("c15", "Oc1ccc(Cl)cc1"),
    ("c16", "Oc1ccc(N)cc1"),
    ("c17", "Fc1ccc(Cl)cc1"),
    ("c18", "Fc1ccc(N)cc1"),
    ("c19", "Clc1ccc(N)cc1"),
    ("c20", "c1ccc(Cc2ccccc2)cc1"),
    ("c21", "c1ccc(Oc2ccccc2)cc1"),
    ("c22", "c1ccc(Nc2ccccc2)cc1"),
    ("c23", "c1ccc(Sc2ccccc2)cc1"),
    ("c24", "Cc1ccc(Cc2ccccc2)cc1"),
    ("c25", "Cc1ccc(Oc2ccccc2)cc1"),
    ("c26", "Cc1ccc(Nc2ccccc2)cc1"),
    ("c27", "Oc1ccc(Cc2ccccc2)cc1"),
    ("c28", "Oc1ccc(Oc2ccccc2)cc1"),
    ("c29", "Oc1ccc(Nc2ccccc2)cc1"),
    ("c30", "Cc1cc(O)cc(F)c1"),
    ("c31", "Cc1cc(O)cc(Cl)c1"),
    ("c32", "Cc1cc(N)cc(F)c1"),
    ("c33", "Cc1cc(N)cc(Cl)c1"),
]


def canon_rdkit(smi: str) -> str:
    if smi in ("[*:1][H]", "[H][*:1]"):
        return "[*:1][H]"
    m = Chem.MolFromSmiles(smi)
    assert m is not None, f"RDKit cannot parse {smi}"
    return Chem.MolToSmiles(m, canonical=True)


def close(a: float | None, b: float | None, tol: float) -> bool:
    if a is None and b is None:
        return True
    if a is None or b is None:
        return False
    return abs(a - b) <= tol or abs(a - b) <= tol * max(abs(a), abs(b))


def parse_opt_float(text: str) -> float | None:
    s = text.strip()
    return None if not s else float(s)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--tol", type=float, default=1e-4)
    args = ap.parse_args()
    RDLogger.DisableLog("rdApp.*")

    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        smi_path = p / "mols.smi"
        props_path = p / "props.tsv"
        frag_path = p / "mols.fragdb"
        db_path = p / "mols.mmpdb"

        smi_lines = []
        prop_lines = ["ID\tlogP\tTPSA\tScore"]
        for i, (cid, smi) in enumerate(SERIES):
            mol = Chem.MolFromSmiles(smi)
            # Small deterministic per-compound noise so std/kurtosis/skewness/t/p are non-degenerate.
            noise = ((i * 37) % 11 - 5) * 0.017
            logp = round(Descriptors.MolLogP(mol) + noise, 5)
            tpsa = round(Descriptors.TPSA(mol) + noise * 3.0, 5)
            score = round(logp * 1.3 - tpsa * 0.02 + ((i * 19) % 7) * 0.05, 5)
            smi_lines.append(f"{smi} {cid}")
            prop_lines.append(f"{cid}\t{logp}\t{tpsa}\t{score}")
        smi_path.write_text("\n".join(smi_lines) + "\n")
        props_path.write_text("\n".join(prop_lines) + "\n")

        # Run mmpdb with `--cut-smarts cut_AlkylChains` (matches RDKit MMPA cut pattern).
        subprocess.run(
            ["mmpdb", "-q", "fragment", "--cut-smarts", "cut_AlkylChains", str(smi_path), "-o", str(frag_path)],
            check=True,
        )
        subprocess.run(
            [
                "mmpdb",
                "-q",
                "index",
                str(frag_path),
                "-o",
                str(db_path),
                "--properties",
                str(props_path),
                "--symmetric",
                "--max-radius",
                "0",
                "--max-variable-heavies",
                "10",
            ],
            check=True,
        )

        # Load mmpdb radius-0 property rules.
        con = sqlite3.connect(str(db_path))
        mmpdb_rules: dict[tuple[str, str, str], tuple] = {}
        for row in con.execute(
            """
            SELECT rs1.smiles, rs2.smiles, pn.name,
                   s.count, s.avg, s.std, s.kurtosis, s.skewness,
                   s.min, s.q1, s.median, s.q3, s.max, s.paired_t, s.p_value
            FROM rule_environment_statistics s
            JOIN rule_environment re ON s.rule_environment_id = re.id
            JOIN rule r ON re.rule_id = r.id
            JOIN rule_smiles rs1 ON r.from_smiles_id = rs1.id
            JOIN rule_smiles rs2 ON r.to_smiles_id = rs2.id
            JOIN property_name pn ON s.property_name_id = pn.id
            WHERE re.radius = 0
            """
        ):
            key = (canon_rdkit(row[0]), canon_rdkit(row[1]), row[2])
            mmpdb_rules[key] = row[3:]
        con.close()

        # Run zchem mmp-index rules.
        res = subprocess.run(
            [
                args.zchem,
                "mmp-index",
                "rules",
                "--pattern",
                "cut_AlkylChains",
                "--props",
                str(props_path),
                "--max-variable-heavies",
                "10",
                "--max-radius",
                "0",
                str(smi_path),
            ],
            check=False,
            capture_output=True,
            text=True,
        )
        if res.returncode != 0:
            sys.exit(f"zchem mmp-index failed: {res.stderr}")

        z_rules: dict[tuple[str, str, str], tuple] = {}
        lines = res.stdout.splitlines()
        for ln in lines[1:]:
            cols = ln.split("\t")
            key = (canon_rdkit(cols[0]), canon_rdkit(cols[1]), cols[4])
            vals = (
                int(cols[5]),
                float(cols[6]),
                parse_opt_float(cols[7]),
                parse_opt_float(cols[8]),
                parse_opt_float(cols[9]),
                float(cols[10]),
                float(cols[11]),
                float(cols[12]),
                float(cols[13]),
                float(cols[14]),
                parse_opt_float(cols[15]),
                parse_opt_float(cols[16]),
            )
            z_rules[key] = vals

        shared = sorted(set(mmpdb_rules) & set(z_rules))
        only_mmpdb = sorted(set(mmpdb_rules) - set(z_rules))
        only_zchem = sorted(set(z_rules) - set(mmpdb_rules))

        stat_names = (
            "count",
            "avg",
            "std",
            "kurtosis",
            "skewness",
            "min",
            "q1",
            "median",
            "q3",
            "max",
            "paired_t",
            "p_value",
        )
        stat_fails = 0
        count_mismatches = 0
        for key in shared:
            rv = mmpdb_rules[key]
            zv = z_rules[key]
            if rv[0] != zv[0]:
                count_mismatches += 1
                if count_mismatches <= 5:
                    print(f"  COUNT_DIFF {key}: mmpdb={rv[0]} zchem={zv[0]}", file=sys.stderr)
                continue
            bad = []
            for name, a, b in zip(stat_names[1:], rv[1:], zv[1:]):
                # Skip degenerate near-zero variance t/p/kurtosis/skewness noise.
                if name in ("kurtosis", "skewness", "paired_t", "p_value") and rv[2] is not None and rv[2] < 1e-12:
                    continue
                if not close(a, b, args.tol):
                    bad.append(f"{name}:mmpdb={a},z={b}")
            if bad:
                stat_fails += 1
                if stat_fails <= 5:
                    print(f"  STAT_DIFF {key} (n={rv[0]}): {' '.join(bad)}", file=sys.stderr)

        print(
            f"compounds={len(SERIES)} mmpdb_rules={len(mmpdb_rules)} zchem_rules={len(z_rules)} "
            f"shared={len(shared)} only_mmpdb={len(only_mmpdb)} only_zchem={len(only_zchem)} "
            f"count_diff={count_mismatches} stat_diff={stat_fails}"
        )
        if only_mmpdb:
            print(f"  sample only_mmpdb: {only_mmpdb[:5]}", file=sys.stderr)
        if only_zchem:
            print(f"  sample only_zchem: {only_zchem[:5]}", file=sys.stderr)

        # Require every mmpdb rule to be found with identical counts and stats.
        return 1 if (len(only_mmpdb) > 0 or count_mismatches > 0 or stat_fails > 0) else 0


if __name__ == "__main__":
    raise SystemExit(main())
