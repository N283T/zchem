#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of `zchem match` against RDKit substructure search.

Every pattern is matched against every molecule by both toolkits and three
things are compared:

1. parse agreement - zchem and RDKit accept or reject the same patterns (and
                     the same molecules);
2. has match       - whether the pattern occurs in the molecule;
3. match count     - the number of unique matches (RDKit `uniquify=True`).

Patterns come from the SMARTS collections that ship with RDKit: the
functional group hierarchy, fragment descriptors, WEHI PAINS (as written, and
with explicit hydrogens merged into their neighbours, which is how they are
meant to be used), Crippen atom types, Richard Lewis' filters, MACCS keys,
BRICS environments and RECAP bond definitions. With `--rdkit-src` the filter
catalogs compiled into RDKit (Brenk, NIH, ZINC, ChEMBL alerts) are added.

With `--smiles-queries N`, N small molecules of the input file are used as
queries instead, the way RDKit uses a molecule as a pattern. With
`--smiles-as-smarts N` their SMILES are read as SMARTS by both toolkits,
which exercises stereo in patterns when combined with `--chirality`.

A molecule zchem reads without the marks on the bridgeheads of an achiral
cage ("Cage bridgeheads" in docs/rdkit-differences.md;
`compare_rdkit.cage_input_texts`) is given to RDKit without them too: with
`--chirality` a marked query atom would otherwise find a mark in RDKit's
molecule that zchem's does not have. Their number is printed as `cage
targets`; with `--smiles-queries` the same holds for the queries (`cage
queries`).

Usage:
    uv run scripts/compare_substruct.py FILE.smi [--mols N] [--seed S]
        [--chirality] [--smiles-queries N | --smiles-as-smarts N]
        [--patterns FILE] [--max-matches N] [--jobs N]
        [--rdkit-src DIR] [--zchem PATH] [--out DIR]
"""

from __future__ import annotations

import argparse
import csv
import multiprocessing
import random
import re
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDConfig, RDLogger, rdBase
from rdkit.Chem import BRICS, MACCSkeys, Recap

from compare_rdkit import cage_input_texts

RDLogger.DisableLog("rdApp.*")

Pattern = tuple[str, str, str]  # source, name, SMARTS


def read_smiles(path: Path) -> list[str]:
    out: list[str] = []
    with path.open() as fh:
        for line in fh:
            parts = line.split()
            if not parts or parts[0].lower() in {"smiles", "smi"}:
                continue
            out.append(parts[0])
    return out


def merged_hydrogens(smarts: str) -> str | None:
    """Rewrites explicit [#1] atoms as hydrogen counts on their neighbours."""
    try:
        mol = Chem.MolFromSmarts(smarts)
        if mol is None:
            return None
        return Chem.MolToSmarts(Chem.MergeQueryHs(mol))
    except Exception:
        return None


def load_patterns(data: Path, rdkit_src: Path | None) -> list[Pattern]:
    pats: list[Pattern] = []

    for line in (data / "Functional_Group_Hierarchy.txt").read_text().splitlines():
        cols = line.split("\t")
        if line.startswith("//") or len(cols) < 2:
            continue
        pats.append(("fgroup_hierarchy", cols[0], cols[1]))

    for line in (data / "FragmentDescriptors.csv").read_text().splitlines():
        cols = line.split("\t")
        if line.startswith("#") or len(cols) < 3:
            continue
        pats.append(("fragment_descriptors", cols[0], cols[-1]))

    with (data / "Pains" / "wehi_pains.csv").open() as fh:
        for row in csv.reader(fh):
            if len(row) < 2:
                continue
            pats.append(("wehi_pains", row[1], row[0]))
            merged = merged_hydrogens(row[0])
            if merged:
                pats.append(("wehi_pains_merged_hs", row[1], merged))

    for line in (data / "Crippen.txt").read_text().splitlines():
        cols = line.split("\t")
        if line.startswith("#") or len(cols) < 2:
            continue
        pats.append(("crippen", cols[0], cols[1]))

    for line in (data / "SmartsLib" / "RLewis_smarts.txt").read_text().splitlines():
        cols = line.split()
        if line.startswith("#") or not cols:
            continue
        pats.append(("rlewis", cols[1] if len(cols) > 1 else "", cols[0]))

    for key, (smarts, _count) in sorted(MACCSkeys.smartsPatts.items()):
        if smarts != "?":
            pats.append(("maccs", str(key), smarts))

    for name, smarts in sorted(BRICS.environs.items()):
        pats.append(("brics", name, smarts))

    for i, rxn in enumerate(Recap.reactionDefs):
        # Only the reactant side is a substructure pattern.
        pats.append(("recap", str(i), rxn.split(">>")[0]))

    if rdkit_src is not None:
        entry = re.compile(r'\{\s*"((?:[^"\\]|\\.)*)"\s*,\s*"((?:[^"\\]|\\.)*)"')
        for path in sorted((rdkit_src / "Code" / "GraphMol" / "FilterCatalog").glob("*.in")):
            if path.stem.startswith("pains"):
                continue  # same patterns as wehi_pains.csv
            for name, smarts in entry.findall(path.read_text()):
                pats.append((path.stem, name, smarts.replace("\\\\", "\\")))

    seen: set[str] = set()
    unique: list[Pattern] = []
    for source, name, smarts in pats:
        # zchem's pattern file is line and whitespace delimited.
        if not smarts or smarts in seen or smarts.startswith("#") or any(c.isspace() for c in smarts):
            continue
        seen.add(smarts)
        unique.append((source, name, smarts))
    return unique


def pick_smiles_queries(smiles: list[str], n: int, rng: random.Random) -> list[Pattern]:
    small = []
    for smi in smiles:
        mol = Chem.MolFromSmiles(smi)
        if mol is not None and 3 <= mol.GetNumAtoms() <= 12:
            small.append(smi)
    small = sorted(set(small))
    rng.shuffle(small)
    return [("smiles", str(i), smi) for i, smi in enumerate(small[:n])]


def run_zchem(zchem: str, patterns: list[str], smiles: list[str], extra: list[str]):
    """Returns (pattern_ok, rows); a row is None when zchem rejects the molecule."""
    with tempfile.TemporaryDirectory() as tmp:
        pat_path = Path(tmp) / "patterns.txt"
        mol_path = Path(tmp) / "mols.smi"
        pat_path.write_text("".join(p + "\n" for p in patterns))
        mol_path.write_text("".join(s + "\n" for s in smiles))
        proc = subprocess.run(
            [zchem, "match", "--count", "-f", str(pat_path), *extra, str(mol_path)],
            capture_output=True,
            text=True,
        )
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem failed ({proc.returncode}): {proc.stderr[:2000]}")
    pattern_ok = [True] * len(patterns)
    for line in proc.stderr.splitlines():
        m = re.match(r"pattern (\d+):", line)
        if m:
            pattern_ok[int(m.group(1)) - 1] = False
    lines = proc.stdout.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if len(lines) != len(smiles):
        sys.exit(f"zchem returned {len(lines)} lines for {len(smiles)} molecules")
    rows: list[list[int | None] | None] = []
    for line in lines:
        cols = line.split("\t")[: len(patterns)]
        if all(c == "" for c in cols):
            # A rejected molecule has no counts at all.
            rows.append(None)
        else:
            rows.append([int(c) if c != "" else None for c in cols])
    return pattern_ok, rows


_queries: list = []
_params = None


def _init_worker(patterns: list[str], as_smiles: bool, chirality: bool, max_matches: int) -> None:
    global _queries, _params
    RDLogger.DisableLog("rdApp.*")
    _queries = [parse_query(p, as_smiles) for p in patterns]
    _params = Chem.SubstructMatchParameters()
    _params.useChirality = chirality
    _params.uniquify = True
    _params.maxMatches = max_matches


def parse_query(pattern: str, as_smiles: bool):
    try:
        return Chem.MolFromSmiles(pattern) if as_smiles else Chem.MolFromSmarts(pattern)
    except Exception:
        return None


def _rdkit_row(smi: str):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    return [None if q is None else len(mol.GetSubstructMatches(q, _params)) for q in _queries]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument(
        "--mols",
        type=int,
        default=3000,
        help="number of molecules sampled from FILE (0 = all)",
    )
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument(
        "--chirality",
        action="store_true",
        help="match with use_chirality / useChirality",
    )
    ap.add_argument(
        "--smiles-queries",
        type=int,
        default=0,
        metavar="N",
        help="use N small molecules of FILE as queries",
    )
    ap.add_argument(
        "--smiles-as-smarts",
        type=int,
        default=0,
        metavar="N",
        help="read the SMILES of N small molecules of FILE as SMARTS",
    )
    ap.add_argument(
        "--patterns", type=Path, default=None, help="SMARTS file, one per line, instead of the RDKit collections"
    )
    ap.add_argument("--max-matches", type=int, default=1000)
    ap.add_argument("--jobs", type=int, default=multiprocessing.cpu_count())
    ap.add_argument("--rdkit-data", type=Path, default=Path(RDConfig.RDDataDir))
    ap.add_argument(
        "--rdkit-src",
        type=Path,
        default=None,
        help="RDKit source tree, for the filter catalogs",
    )
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=None, help="directory for mismatch tables")
    ap.add_argument("--show", type=int, default=15, help="examples printed per category")
    args = ap.parse_args()

    rng = random.Random(args.seed)
    all_smiles = read_smiles(args.file)
    smiles = all_smiles
    if args.mols and args.mols < len(all_smiles):
        smiles = rng.sample(all_smiles, args.mols)

    as_smiles = args.smiles_queries > 0
    if as_smiles:
        patterns = pick_smiles_queries(all_smiles, args.smiles_queries, rng)
    elif args.smiles_as_smarts:
        patterns = pick_smiles_queries(all_smiles, args.smiles_as_smarts, rng)
    elif args.patterns is not None:
        lines = [line.split() for line in args.patterns.read_text().splitlines()]
        patterns = [("file", str(i), cols[0]) for i, cols in enumerate(lines) if cols and not cols[0].startswith("#")]
    else:
        patterns = load_patterns(args.rdkit_data, args.rdkit_src)
    texts = [p[2] for p in patterns]
    print(
        f"RDKit {rdBase.rdkitVersion}: {len(patterns)} patterns x {len(smiles)} molecules",
        file=sys.stderr,
    )

    extra = ["--max-matches", str(args.max_matches)]
    if args.chirality:
        extra.append("--chirality")
    if as_smiles:
        extra.append("--smiles")
    z_ok, z_rows = run_zchem(args.zchem, texts, smiles, extra)

    r_ok = [parse_query(t, as_smiles) is not None for t in texts]
    cages = cage_input_texts(args.zchem, smiles)
    print(f"cage targets: {len(cages)} (RDKit given them without the bridgehead marks zchem drops)", file=sys.stderr)
    r_targets = [cages.get(i, s) for i, s in enumerate(smiles)]
    # A molecule used as a query is read like any other.
    r_texts = texts
    if as_smiles:
        cage_queries = cage_input_texts(args.zchem, texts)
        print(f"cage queries: {len(cage_queries)}", file=sys.stderr)
        r_texts = [cage_queries.get(i, t) for i, t in enumerate(texts)]
    with multiprocessing.Pool(args.jobs, _init_worker, (r_texts, as_smiles, args.chirality, args.max_matches)) as pool:
        r_rows = pool.map(_rdkit_row, r_targets, chunksize=16)

    stats: Counter[str] = Counter()
    pattern_parse: list[tuple[str, Pattern]] = []
    for pat, z, r in zip(patterns, z_ok, r_ok):
        if z and r:
            stats["patterns both accept"] += 1
        elif not z and not r:
            stats["patterns both reject"] += 1
        else:
            kind = "patterns only zchem accepts" if z else "patterns only RDKit accepts"
            stats[kind] += 1
            pattern_parse.append((kind, pat))

    mol_parse: list[tuple[str, str]] = []
    mismatches: list[tuple[str, Pattern, str, int, int]] = []
    by_pattern: Counter[int] = Counter()
    by_source_pairs: Counter[str] = Counter()
    by_source_bad: Counter[str] = Counter()
    for smi, zr, rr in zip(smiles, z_rows, r_rows):
        if zr is None or rr is None:
            if zr is None and rr is None:
                stats["molecules both reject"] += 1
            else:
                kind = "molecules only RDKit accepts" if zr is None else "molecules only zchem accepts"
                stats[kind] += 1
                mol_parse.append((kind, smi))
            continue
        stats["molecules compared"] += 1
        for pi, (zc, rc) in enumerate(zip(zr, rr)):
            if zc is None or rc is None:
                continue
            stats["pairs compared"] += 1
            by_source_pairs[patterns[pi][0]] += 1
            if rc > 0:
                stats["pairs matching in RDKit"] += 1
            if zc == rc:
                continue
            if (zc > 0) != (rc > 0):
                kind = "has-match: only zchem" if zc > 0 else "has-match: only RDKit"
            else:
                kind = "count differs"
            stats[kind] += 1
            by_pattern[pi] += 1
            by_source_bad[patterns[pi][0]] += 1
            mismatches.append((kind, patterns[pi], smi, zc, rc))

    for key in sorted(stats):
        print(f"{key:32} {stats[key]}")
    print()
    print("pairs and mismatches by pattern source:")
    for source in sorted(by_source_pairs):
        print(f"  {source:24} {by_source_pairs[source]:>10} {by_source_bad[source]:>8}")

    if pattern_parse:
        print()
        for kind, (source, _name, smarts) in pattern_parse[: args.show * 4]:
            print(f"{kind}: [{source}] {smarts}")
    if mol_parse:
        print()
        for kind, smi in mol_parse[: args.show]:
            print(f"{kind}: {smi}")
    if by_pattern:
        print()
        print("patterns with most mismatches:")
        for pi, n in by_pattern.most_common(args.show):
            print(f"  {n:6}  [{patterns[pi][0]}] {patterns[pi][2]}")
        print()
        shown: Counter[str] = Counter()
        for kind, (source, _name, smarts), smi, zc, rc in mismatches:
            shown[kind] += 1
            if shown[kind] <= args.show:
                print(f"{kind}: zchem={zc} rdkit={rc} [{source}] {smarts}  {smi}")

    if args.out is not None:
        args.out.mkdir(parents=True, exist_ok=True)
        with (args.out / "mismatches.tsv").open("w") as fh:
            fh.write("kind\tsource\tname\tpattern\tsmiles\tzchem\trdkit\n")
            for kind, (source, name, smarts), smi, zc, rc in mismatches:
                fh.write(f"{kind}\t{source}\t{name}\t{smarts}\t{smi}\t{zc}\t{rc}\n")
        with (args.out / "parse.tsv").open("w") as fh:
            for kind, (source, name, smarts) in pattern_parse:
                fh.write(f"{kind}\t{source}\t{name}\t{smarts}\n")
            for kind, smi in mol_parse:
                fh.write(f"{kind}\t\t\t{smi}\n")
    return 1 if mismatches or pattern_parse else 0


if __name__ == "__main__":
    sys.exit(main())
