#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Check of `--smiles-dialect rdkit`: zchem reading SMILES written by RDKit.

Every molecule of the input file is read by RDKit and written again with
`Chem.MolToSmiles`, canonical and `--random K` times in random atom order.
zchem canonicalizes each of these strings twice, with the default dialect
and with `--smiles-dialect rdkit`, and RDKit reads zchem's output back. That
molecule is compared with the one RDKit reads from the string it wrote, by
InChI and by RDKit's canonical SMILES (InChI ignores some of the centres
concerned, RDKit's canonical SMILES has quirks of its own, see `rt` in
compare_rdkit.py).

Columns:

    written    SMILES written by RDKit (molecules x (1 + K))
    affected   of these, the ones zchem canonicalizes differently in the
               two dialects: they have a stereocentre RDKit inverts (three
               neighbours, no hydrogen, one ring-closure digit, no multiple
               bond)
    zrej       strings zchem rejects (either dialect)
    cage       strings zchem reads without the marks on the bridgeheads of
               an achiral cage ("Cage bridgeheads" in
               docs/rdkit-differences.md): RDKit's molecule without them
               (`compare_rdkit.cage_variants`) is the reference for these

and for each of `inchi` and `smiles`:

    default    mismatches with the default dialect
    lonepair   of these, the ones that go away when lone-pair centres of
               RDKit's molecule are inverted (the reading difference)
    rdkit      mismatches with `--smiles-dialect rdkit`
    new        of these, strings that are no mismatch with the default
               dialect

For `inchi`, `default` must equal `lonepair` and `rdkit` must be 0. For
`smiles`, `new` must be 0 and `rdkit` must equal `default` minus `lonepair`:
what is left with the option are mismatches the option has nothing to do
with.

Usage:
    uv run scripts/compare_smiles_dialect.py FILE.smi [--limit N] [--random K]
                                             [--zchem PATH] [--out DIR]
"""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger

from compare_rdkit import cage_variants, lone_pair_variants, read_smiles, run_zchem

RDLogger.DisableLog("rdApp.*")


def inchi(mol: Chem.Mol | None) -> str | None:
    if mol is None:
        return None
    try:
        return Chem.MolToInchi(mol) or None
    except Exception:  # noqa: BLE001 - InChI can fail on odd inputs
        return None


def canonical(mol: Chem.Mol | None) -> str | None:
    return None if mol is None else Chem.MolToSmiles(mol)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--random", type=int, default=2, help="randomized SMILES per molecule")
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare"))
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    Chem.rdBase.SeedRandomNumberGenerator(args.seed)
    written: list[str] = []
    refs: list[Chem.Mol] = []
    for smi in read_smiles(args.file, args.limit):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        strings = [Chem.MolToSmiles(mol)]
        strings += [Chem.MolToSmiles(mol, doRandom=True) for _ in range(args.random)]
        for s in strings:
            # What RDKit means by a string is what it reads from it.
            ref = Chem.MolFromSmiles(s)
            if ref is not None:
                written.append(s)
                refs.append(ref)

    as_default = run_zchem(args.zchem, written, [])
    as_rdkit = run_zchem(args.zchem, written, ["--smiles-dialect", "rdkit"])

    stats: Counter[str] = Counter()
    rows: dict[str, list[str]] = {"default": [], "rdkit": [], "rejected": []}
    judges = {"inchi": inchi, "smiles": canonical}
    for s, ref, zd, zr in zip(written, refs, as_default, as_rdkit):
        if zd is None or zr is None:
            stats["zrej"] += 1
            rows["rejected"].append(s)
            continue
        stats["affected"] += zd != zr
        back_default = Chem.MolFromSmiles(zd)
        back_rdkit = back_default if zr == zd else Chem.MolFromSmiles(zr)
        got_rdkit = canonical(back_rdkit)
        if got_rdkit is not None and got_rdkit != canonical(ref) and "@" in s:
            cage = next((v for v in cage_variants(ref) if canonical(v) == got_rdkit), None)
            if cage is not None:
                stats["cage"] += 1
                ref = cage
        variants: list[Chem.Mol] | None = None
        for name, judge in judges.items():
            want = judge(ref)
            if want is None:
                continue
            got = judge(back_default)
            default_bad = got != want
            if default_bad:
                if variants is None:
                    variants = lone_pair_variants(ref)
                explained = any(judge(v) == got for v in variants)
                stats[f"{name}_default"] += 1
                stats[f"{name}_lonepair"] += explained
                rows["default"].append(f"{name}\t{'lonepair' if explained else 'other'}\t{s}\t{zd}")
            if judge(back_rdkit) != want:
                stats[f"{name}_rdkit"] += 1
                stats[f"{name}_new"] += not default_bad
                rows["rdkit"].append(f"{name}\t{'known' if default_bad else 'new'}\t{s}\t{zr}")

    args.out.mkdir(parents=True, exist_ok=True)
    for name, lines in rows.items():
        (args.out / f"{args.file.stem}.dialect_{name}.tsv").write_text("".join(r + "\n" for r in lines))
    parts = [
        f"written={len(written)}",
        f"affected={stats['affected']}",
        f"zrej={stats['zrej']}",
        f"cage={stats['cage']}",
    ]
    for name in judges:
        parts.append(
            f"{name}: default={stats[f'{name}_default']} lonepair={stats[f'{name}_lonepair']} "
            f"rdkit={stats[f'{name}_rdkit']} new={stats[f'{name}_new']}"
        )
    print(f"{args.file.name}: " + " ".join(parts))


if __name__ == "__main__":
    main()
