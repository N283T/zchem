#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of chemical features, drug-likeness rules and the SA
score against RDKit.

Only ordinary organic molecules are compared (H, B, C, N, O, F, Si, P, S,
Cl, Br, I; at most `--max-heavy` heavy atoms; RDKit must read them). For
each one:

- features: the multiset of (family, type, sorted atom ids) of
  `zchem features` against `ChemicalFeatures.BuildFeatureFactory` with
  RDKit's `BaseFeatures.fdef`;
- sa_score: `zchem sascore` against `sascorer.calculateScore` (the module
  ships in the wheel under `RDConfig.RDContribDir`), tolerance `--tol`;
- rules: the verdict and failed criteria of `zchem rules` against the same
  rules (the limits of `src/rules.zig`) computed from RDKit's descriptors:
  `Descriptors.MolWt`, `Crippen.MolLogP` and `MolMR`, `CalcTPSA`,
  `NHOHCount`, `NOCount`, `CalcNumHBD`, `CalcNumHBA`,
  `CalcNumRotatableBonds`, `CalcNumRings`, `CalcNumHeteroatoms` and the
  atom count of the molecule with hydrogens added;
- self: zchem's own features, rules and score for the same molecule written
  by RDKit as a SMILES with random atom order, atom ids mapped back, against
  the result for the original order (order independence).

It prints the number of molecules that differ per item and writes them to
`OUT/STEM.ITEM.tsv`. An SA score that differs only because zchem drops the
marks on the bridgeheads of an achiral cage ("Cage bridgeheads" in
docs/rdkit-differences.md: RDKit's score of the input without those marks,
`compare_rdkit.cage_inputs`, agrees) is counted as `sa_score_cage` instead.

Usage:
    uv run scripts/compare_features.py FILE.smi [--limit N] [--max-heavy N]
                                       [--tol X] [--zchem PATH] [--out DIR]
                                       [--seed N]
"""

from __future__ import annotations

import argparse
import collections
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from rdkit import Chem, RDConfig, RDLogger
from rdkit.Chem import (
    ChemicalFeatures,
    Crippen,
    Descriptors,
    Lipinski,
    rdMolDescriptors,
)

RDLogger.DisableLog("rdApp.*")
sys.path.append(str(Path(RDConfig.RDContribDir) / "SA_Score"))
import sascorer  # noqa: E402

from compare_rdkit import cage_inputs  # noqa: E402

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
# Read the input the way RDKit does (lone-pair centres with a ring-closure digit).
DIALECT = ["--smiles-dialect", "rdkit"]
RULES = ["lipinski", "veber", "ghose", "egan", "muegge", "lead_like", "rule_of_three"]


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


def is_ordinary(mol: Chem.Mol, max_heavy: int) -> bool:
    return mol.GetNumHeavyAtoms() <= max_heavy and all(a.GetAtomicNum() in ORGANIC for a in mol.GetAtoms())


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
    return [ln.removesuffix("\tx") for ln in lines]


# ---------------------------------------------------------------------------
# Features.

Feature = tuple[str, str, tuple[int, ...]]


def parse_features(text: str, relabel: list[int] | None = None) -> collections.Counter[Feature]:
    """Reads `FAMILY/TYPE:IDS|...` (the part before the first tab)."""
    out: collections.Counter[Feature] = collections.Counter()
    head = text.split("\t", 1)[0]
    if not head:
        return out
    for item in head.split("|"):
        name, ids = item.split(":")
        family, type_name = name.split("/")
        atoms = [int(x) for x in ids.split("@")[0].split(",")]
        if relabel is not None:
            atoms = [relabel[a] for a in atoms]
        out[(family, type_name, tuple(sorted(atoms)))] += 1
    return out


def rdkit_features(factory, mol: Chem.Mol) -> collections.Counter[Feature]:
    out: collections.Counter[Feature] = collections.Counter()
    for f in factory.GetFeaturesForMol(mol):
        out[(f.GetFamily(), f.GetType(), tuple(sorted(f.GetAtomIds())))] += 1
    return out


def fmt_features(c: collections.Counter[Feature]) -> str:
    return "|".join(
        f"{fam}/{typ}:{','.join(map(str, ids))}" for (fam, typ, ids), n in sorted(c.items()) for _ in range(n)
    )


# ---------------------------------------------------------------------------
# Rules, from RDKit's descriptors (the limits are those of src/rules.zig).


def above(failed: set[str], name: str, value: float, limit: float) -> None:
    if value > limit:
        failed.add(name)


def outside(failed: set[str], name: str, value: float, low: float, high: float) -> None:
    if value < low or value > high:
        failed.add(name)


def rdkit_rules(mol: Chem.Mol) -> dict[str, tuple[bool, frozenset[str]]]:
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    mr = Crippen.MolMR(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    nhoh = Lipinski.NHOHCount(mol)
    no = Lipinski.NOCount(mol)
    hbd = rdMolDescriptors.CalcNumHBD(mol)
    hba = rdMolDescriptors.CalcNumHBA(mol)
    rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
    rings = rdMolDescriptors.CalcNumRings(mol)
    carbons = sum(a.GetAtomicNum() == 6 for a in mol.GetAtoms())
    hetero = rdMolDescriptors.CalcNumHeteroatoms(mol)
    atoms = Chem.AddHs(mol).GetNumAtoms()

    out: dict[str, tuple[bool, frozenset[str]]] = {}

    f: set[str] = set()
    above(f, "mol_weight", mw, 500)
    above(f, "logp", logp, 5)
    above(f, "h_bond_donors", nhoh, 5)
    above(f, "h_bond_acceptors", no, 10)
    out["lipinski"] = (len(f) <= 1, frozenset(f))

    f = set()
    above(f, "rotatable_bonds", rot, 10)
    above(f, "tpsa", tpsa, 140)
    out["veber"] = (not f, frozenset(f))

    f = set()
    outside(f, "mol_weight", mw, 160, 480)
    outside(f, "logp", logp, -0.4, 5.6)
    outside(f, "molar_refractivity", mr, 40, 130)
    outside(f, "atom_count", atoms, 20, 70)
    out["ghose"] = (not f, frozenset(f))

    f = set()
    above(f, "logp", logp, 5.88)
    above(f, "tpsa", tpsa, 131.6)
    out["egan"] = (not f, frozenset(f))

    f = set()
    outside(f, "mol_weight", mw, 200, 600)
    outside(f, "logp", logp, -2, 5)
    above(f, "tpsa", tpsa, 150)
    above(f, "rings", rings, 7)
    if carbons <= 4:
        f.add("carbons")
    if hetero <= 1:
        f.add("heteroatoms")
    above(f, "rotatable_bonds", rot, 15)
    above(f, "h_bond_acceptors", no, 10)
    above(f, "h_bond_donors", nhoh, 5)
    out["muegge"] = (not f, frozenset(f))

    f = set()
    outside(f, "mol_weight", mw, 250, 350)
    above(f, "logp", logp, 3.5)
    above(f, "rotatable_bonds", rot, 7)
    out["lead_like"] = (not f, frozenset(f))

    f = set()
    above(f, "mol_weight", mw, 300)
    above(f, "logp", logp, 3)
    above(f, "h_bond_donors", hbd, 3)
    above(f, "h_bond_acceptors", hba, 3)
    above(f, "rotatable_bonds", rot, 3)
    out["rule_of_three"] = (not f, frozenset(f))
    return out


def parse_rules(cells: list[str]) -> dict[str, tuple[bool, frozenset[str]]]:
    out: dict[str, tuple[bool, frozenset[str]]] = {}
    for name, cell in zip(RULES, cells):
        verdict, _, crit = cell.partition(":")
        out[name] = (verdict == "pass", frozenset(c for c in crit.split(",") if c))
    return out


def fmt_rules(r: dict[str, tuple[bool, frozenset[str]]], names: list[str]) -> str:
    return " ".join(f"{n}={'pass' if r[n][0] else 'fail'}:{','.join(sorted(r[n][1]))}" for n in names)


# ---------------------------------------------------------------------------


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--max-heavy", type=int, default=70)
    ap.add_argument("--tol", type=float, default=1e-4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare"))
    args = ap.parse_args()

    factory = ChemicalFeatures.BuildFeatureFactory(str(Path(RDConfig.RDDataDir) / "BaseFeatures.fdef"))

    smiles: list[str] = []
    mols: list[Chem.Mol] = []
    skipped = 0
    for smi in read_smiles(args.file, args.limit):
        mol = Chem.MolFromSmiles(smi)
        if mol is None or not is_ordinary(mol, args.max_heavy):
            skipped += 1
            continue
        smiles.append(smi)
        mols.append(mol)

    # Random atom order: the SMILES and, for each atom of it, the id it has
    # in the original.
    shuffled: list[str] = []
    orders: list[list[int]] = []
    for mol in mols:
        m = Chem.Mol(mol)
        text = Chem.MolToSmiles(m, canonical=False, doRandom=True)
        order = json.loads(m.GetProp("_smilesAtomOutputOrder"))
        shuffled.append(text)
        orders.append(order)

    z_feat = run_zchem(args.zchem, ["features", *DIALECT], smiles)
    z_feat_shuf = run_zchem(args.zchem, ["features", *DIALECT], shuffled)
    z_rules = run_zchem(args.zchem, ["rules", *DIALECT], smiles)[1:]
    z_rules_shuf = run_zchem(args.zchem, ["rules", *DIALECT], shuffled)[1:]
    z_sa = run_zchem(args.zchem, ["sascore", *DIALECT], smiles)[1:]
    z_sa_shuf = run_zchem(args.zchem, ["sascore", *DIALECT], shuffled)[1:]
    cages = cage_inputs(args.zchem, smiles, DIALECT)

    rows: dict[str, list[str]] = {
        k: []
        for k in (
            "features",
            "rules",
            "sa_score",
            "sa_score_cage",
            "self_features",
            "self_rules",
            "self_sa_score",
        )
    }
    by_rule: collections.Counter[str] = collections.Counter()
    by_family: collections.Counter[str] = collections.Counter()
    sa_max = 0.0
    n_features = 0
    n_zero_unreadable = 0

    for i, (smi, mol) in enumerate(zip(smiles, mols)):
        want = rdkit_features(factory, mol)
        n_features += sum(want.values())
        got = parse_features(z_feat[i])
        if got != want:
            only_z = got - want
            only_r = want - got
            for fam, _, _ in list(only_z) + list(only_r):
                by_family[fam] += 1
            rows["features"].append(f"{smi}\tzchem+ {fmt_features(only_z)}\tRDKit+ {fmt_features(only_r)}")
        got_shuf = parse_features(z_feat_shuf[i], relabel=orders[i])
        if got_shuf != got:
            rows["self_features"].append(f"{shuffled[i]}\t{fmt_features(got_shuf)}\t{fmt_features(got)}")

        cells = z_rules[i].split("\t")[1:]
        if len(cells) < len(RULES) or not cells[0]:
            n_zero_unreadable += 1
            continue
        got_rules = parse_rules(cells)
        want_rules = rdkit_rules(mol)
        bad = [r for r in RULES if got_rules[r] != want_rules[r]]
        if bad:
            for r in bad:
                by_rule[r] += 1
            rows["rules"].append(f"{smi}\tzchem {fmt_rules(got_rules, bad)}\tRDKit {fmt_rules(want_rules, bad)}")
        shuf_cells = z_rules_shuf[i].split("\t")[1:]
        if parse_rules(shuf_cells) != got_rules:
            rows["self_rules"].append(f"{shuffled[i]}\t{smi}")

        want_sa = sascorer.calculateScore(mol)
        got_sa = float(z_sa[i].split("\t")[1])
        sa_max = max(sa_max, abs(got_sa - want_sa))
        if abs(got_sa - want_sa) > args.tol:
            kind = "sa_score"
            if i in cages and abs(got_sa - sascorer.calculateScore(cages[i])) <= args.tol:
                kind = "sa_score_cage"
            rows[kind].append(f"{smi}\t{got_sa:.6f}\t{want_sa:.6f}\t{got_sa - want_sa:+.6f}")
        got_sa_shuf = float(z_sa_shuf[i].split("\t")[1])
        if abs(got_sa_shuf - got_sa) > 1e-9:
            rows["self_sa_score"].append(f"{shuffled[i]}\t{got_sa_shuf:.6f}\t{got_sa:.6f}")

    args.out.mkdir(parents=True, exist_ok=True)
    print(f"file       {args.file}")
    print(f"compared   {len(smiles)}  ({skipped} skipped: not read by RDKit, other elements or too large)")
    print(f"features   {n_features} in RDKit's results")
    print("mismatches")
    for name, items in rows.items():
        (args.out / f"{args.file.stem}.{name}.tsv").write_text("".join(r + "\n" for r in items))
        print(f"  {name:16s}{len(items):7d}")
    print(f"feature mismatches by family  {dict(by_family)}")
    print(f"rule mismatches by rule       {dict(by_rule)}")
    print(f"largest SA score difference   {sa_max:.2e}")
    print(f"details    {args.out}/{args.file.stem}.*.tsv")


if __name__ == "__main__":
    main()
