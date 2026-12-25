#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["crem", "rdkit"]
# ///
"""Differential test of `zchem frag-replace` (`build`, `mutate`, `grow`, `link`)
against the Python `crem` package.

Builds equivalent context-keyed fragment databases from the same corpus in both
`crem` (SQLite) and `zchem frag-replace build` (TSV) across radii 1, 2 and 3,
then compares the generated product sets for `mutate`, `grow` and `link`.

Usage:
    uv run scripts/compare_frag_replace.py [--zchem PATH]
"""

from __future__ import annotations

import argparse
import sqlite3
import subprocess
import sys
import tempfile
from pathlib import Path

from crem import crem as cr
from crem.mol_context import get_std_context_core_permutations
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMMPA

CORPUS = [
    "c1ccccc1",
    "Cc1ccccc1",
    "CCc1ccccc1",
    "CCCc1ccccc1",
    "Oc1ccccc1",
    "COc1ccccc1",
    "CCOc1ccccc1",
    "Fc1ccccc1",
    "Clc1ccccc1",
    "Brc1ccccc1",
    "Nc1ccccc1",
    "CNc1ccccc1",
    "CN(C)c1ccccc1",
    "O=C(O)c1ccccc1",
    "COC(=O)c1ccccc1",
    "CC(=O)Nc1ccccc1",
    "Cc1ccc(O)cc1",
    "Cc1ccc(F)cc1",
    "Cc1ccc(Cl)cc1",
    "Cc1ccc(N)cc1",
    "Cc1ccc(OC)cc1",
    "Oc1ccc(F)cc1",
    "Oc1ccc(Cl)cc1",
    "Fc1ccc(Cl)cc1",
    "c1ccc(Cc2ccccc2)cc1",
    "c1ccc(Oc2ccccc2)cc1",
    "c1ccc(Nc2ccccc2)cc1",
    "c1ccc(Sc2ccccc2)cc1",
    "c1ccc(CCc2ccccc2)cc1",
    "c1ccc(COc2ccccc2)cc1",
    "c1ccc(CNc2ccccc2)cc1",
    "c1ccc(C(=O)Nc2ccccc2)cc1",
    "Cc1ccc(Oc2ccc(F)cc2)cc1",
    "Cc1ccc(Cc2ccc(O)cc2)cc1",
    "c1ccncc1",
    "Cc1ccncc1",
    "Oc1ccncc1",
    "Fc1ccncc1",
    "Clc1ccncc1",
    "Cc1cc(O)cc(F)c1",
    "Cc1cc(O)cc(Cl)c1",
    "Cc1cc(N)cc(F)c1",
    "Cc1cc(N)cc(Cl)c1",
]

MUTATE_QUERIES = [
    "Cc1ccccc1",
    "Cc1ccc(O)cc1",
    "c1ccc(Oc2ccccc2)cc1",
    "Cc1ccncc1",
    "Cc1cc(O)cc(F)c1",
]

GROW_QUERIES = [
    "c1ccccc1",
    "Cc1ccccc1",
    "c1ccncc1",
    "Oc1ccccc1",
]

LINK_QUERIES = [
    ("c1ccccc1", "c1ccccc1"),
    ("Cc1ccccc1", "Fc1ccccc1"),
    ("c1ccccc1", "c1ccncc1"),
]


def canon(smi: str) -> str:
    m = Chem.MolFromSmiles(smi)
    assert m is not None, f"RDKit failed to parse product: {smi}"
    return Chem.MolToSmiles(m, isomericSmiles=False, canonical=True)


def build_crem_db(corpus: list[str], db_path: Path, radii: tuple[int, ...]) -> None:
    con = sqlite3.connect(str(db_path))
    for r in radii:
        con.execute(
            f"CREATE TABLE radius{r} (env TEXT, core_smi TEXT, core_num_atoms INTEGER, core_sma TEXT, freq INTEGER)"
        )
        counts: dict[tuple[str, str, int], int] = {}
        for smi in corpus:
            m = Chem.MolFromSmiles(smi)
            frags = rdMMPA.FragmentMol(m, pattern="[!#1]!@!=!#[!#1]", maxCuts=3, resultsAsMols=False, maxCutBonds=30)
            for core, chains in frags:
                if not core:
                    parts = chains.split(".")
                    if len(parts) == 2:
                        for ctx, c in ((parts[0], parts[1]), (parts[1], parts[0])):
                            env, cores = get_std_context_core_permutations(ctx, c, r, False)
                            if env and cores:
                                n = Chem.MolFromSmiles(cores[0]).GetNumHeavyAtoms()
                                counts[(env, cores[0], n)] = counts.get((env, cores[0], n), 0) + 1
                else:
                    env, cores = get_std_context_core_permutations(chains, core, r, False)
                    if env and cores:
                        n = Chem.MolFromSmiles(cores[0]).GetNumHeavyAtoms()
                        for cs in cores:
                            counts[(env, cs, n)] = counts.get((env, cs, n), 0) + 1
        for (env, cs, n), freq in counts.items():
            con.execute(f"INSERT INTO radius{r} VALUES (?, ?, ?, ?, ?)", (env, cs, n, "", freq))
        con.execute(f"CREATE INDEX idx_r{r}_env ON radius{r}(env)")
    con.commit()
    con.close()


def run_zchem(zchem: str, args: list[str], stdin: str | None = None) -> str:
    res = subprocess.run([zchem, *args], input=stdin, check=False, capture_output=True, text=True)
    if res.returncode != 0:
        sys.exit(f"zchem {' '.join(args)} failed (rc={res.returncode}): {res.stderr}")
    return res.stdout


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    args = ap.parse_args()
    RDLogger.DisableLog("rdApp.*")

    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        corpus_path = p / "corpus.smi"
        z_db_path = p / "frags.tsv"
        crem_db_path = p / "frags.db"

        corpus_path.write_text("\n".join(CORPUS) + "\n")
        build_crem_db(CORPUS, crem_db_path, (1, 2, 3))
        run_zchem(
            args.zchem,
            ["frag-replace", "build", "--min-radius", "1", "--max-radius", "3", "-o", str(z_db_path), str(corpus_path)],
        )

        total_fail = 0
        for radius in (1, 2, 3):
            # 1. Mutate (heavy-atom replacements: min_size=1, max_size=5, min_inc=-3, max_inc=3).
            mut_fail = 0
            mut_total = 0
            for q in MUTATE_QUERIES:
                crem_set = {
                    canon(s)
                    for s in cr.mutate_mol(
                        Chem.MolFromSmiles(q),
                        str(crem_db_path),
                        radius=radius,
                        min_size=1,
                        max_size=5,
                        min_inc=-3,
                        max_inc=3,
                    )
                }
                z_out = run_zchem(
                    args.zchem,
                    [
                        "frag-replace",
                        "mutate",
                        "--db",
                        str(z_db_path),
                        "--radius",
                        str(radius),
                        "--min-size",
                        "1",
                        "--max-size",
                        "5",
                        "--min-inc",
                        "-3",
                        "--max-inc",
                        "3",
                    ],
                    stdin=q + "\n",
                )
                z_set = {canon(ln.split("\t")[0]) for ln in z_out.splitlines() if ln.strip()}
                mut_total += len(crem_set)
                if crem_set != z_set:
                    mut_fail += 1
                    print(
                        f"  DIFF mutate r={radius} {q}: only_crem={sorted(crem_set - z_set)[:5]} "
                        f"only_z={sorted(z_set - crem_set)[:5]}",
                        file=sys.stderr,
                    )

            # 2. Grow (min_atoms=1, max_atoms=5).
            grow_fail = 0
            grow_total = 0
            for q in GROW_QUERIES:
                crem_set = {
                    canon(s)
                    for s in cr.grow_mol(
                        Chem.MolFromSmiles(q),
                        str(crem_db_path),
                        radius=radius,
                        min_atoms=1,
                        max_atoms=5,
                    )
                }
                z_out = run_zchem(
                    args.zchem,
                    [
                        "frag-replace",
                        "grow",
                        "--db",
                        str(z_db_path),
                        "--radius",
                        str(radius),
                        "--min-atoms",
                        "1",
                        "--max-atoms",
                        "5",
                    ],
                    stdin=q + "\n",
                )
                z_set = {canon(ln.split("\t")[0]) for ln in z_out.splitlines() if ln.strip()}
                grow_total += len(crem_set)
                if crem_set != z_set:
                    grow_fail += 1
                    print(
                        f"  DIFF grow r={radius} {q}: only_crem={sorted(crem_set - z_set)[:5]} "
                        f"only_z={sorted(z_set - crem_set)[:5]}",
                        file=sys.stderr,
                    )

            # 3. Link (min_atoms=1, max_atoms=5).
            link_fail = 0
            link_total = 0
            for q1, q2 in LINK_QUERIES:
                crem_set = {
                    canon(s)
                    for s in cr.link_mols(
                        Chem.MolFromSmiles(q1),
                        Chem.MolFromSmiles(q2),
                        str(crem_db_path),
                        radius=radius,
                        min_atoms=1,
                        max_atoms=5,
                    )
                }
                z_out = run_zchem(
                    args.zchem,
                    [
                        "frag-replace",
                        "link",
                        "--db",
                        str(z_db_path),
                        "--radius",
                        str(radius),
                        "--min-atoms",
                        "1",
                        "--max-atoms",
                        "5",
                        q1,
                        q2,
                    ],
                )
                z_set = {canon(ln.split("\t")[0]) for ln in z_out.splitlines() if ln.strip()}
                link_total += len(crem_set)
                if crem_set != z_set:
                    link_fail += 1
                    print(
                        f"  DIFF link r={radius} ({q1},{q2}): only_crem={sorted(crem_set - z_set)[:5]} "
                        f"only_z={sorted(z_set - crem_set)[:5]}",
                        file=sys.stderr,
                    )

            total_fail += mut_fail + grow_fail + link_fail
            print(
                f"radius={radius}  mutate={mut_fail}/{len(MUTATE_QUERIES)} (n={mut_total})  "
                f"grow={grow_fail}/{len(GROW_QUERIES)} (n={grow_total})  "
                f"link={link_fail}/{len(LINK_QUERIES)} (n={link_total})"
            )

        return 1 if total_fail > 0 else 0


if __name__ == "__main__":
    raise SystemExit(main())
