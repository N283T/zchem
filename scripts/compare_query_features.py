#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of query Mol blocks (`zchem match --query-mol`)
against RDKit's `MolFromMolBlock` + `GetSubstructMatches`.

    uv run scripts/compare_query_features.py work/ccd_openeye.smi \\
        --rdkit-src ~/ghq/github.com/rdkit/rdkit [--brief]

Molecules: the first `--molecules` ordinary organic molecules of the file
(elements H B C N O F Si P S Cl Br I, at most 50 heavy atoms). Matches are
compared as sets of atom sets (uniquified, at most 1000 per molecule).

Parts:

  files   every Mol file of RDKit's FileParsers test data that RDKit reads
          as a molecule with query features (an atom or bond with
          HasQuery()): zchem reads it with `--query-mol`. Rows per feature
          kind found in the file (a file counts for each of its kinds).
  gen     generated queries: random molecules with random atoms and bonds
          turned into each query feature in a V2000 block (and RDKit's V3000
          rewrite of it). `hydrogens`: the molecule with its hydrogen atoms
          drawn (which the reader removes as RDKit's `removeHs` does), and
          an `A` atom or an any bond.
  generic generic groups (`zchem match --generic`; RDKit's
          SetGenericQueriesFromProperties and useGenericMatchers), only
          with `--parts generic`: RDKit's cases of generic_tests.cpp (`*C=O`
          with each label as CXSMARTS, as a V2000 block with a SUP group and
          with the label as atom symbol; expected counts), then each label
          on the dummies of a few cores, as CXSMARTS and SUP blocks, against
          the molecules. ring_order counts pairs of a ring group and a
          molecule where RDKit's ring system depends on the order of its
          ring list (see "Generic groups" in docs/rdkit-differences.md).
  write   for every query of `files` and `gen` that zchem reads: zchem
          writes it back as V2000 and V3000 (`--write-mol`, `--write-v3000`)
          and as SMARTS (`--write-smarts`); RDKit reads that and must find
          the same matches as with the original block.

Columns: n (queries), z_fail (zchem cannot read it), differ (some molecule
with different matches), pairs and pair_differ (molecule-query pairs).
For `write`, w_fail is a query zchem could not write and rd_fail one RDKit
cannot read back.
"""

from __future__ import annotations

import argparse
import random
import re
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
MAX_MATCHES = 1000


def load_molecules(path: Path, limit: int) -> list[tuple[str, Chem.Mol]]:
    out = []
    with path.open() as fh:
        for line in fh:
            parts = line.split()
            if not parts:
                continue
            smi = parts[0]
            m = Chem.MolFromSmiles(smi)
            if m is None or m.GetNumAtoms() == 0 or m.GetNumAtoms() > 50:
                continue
            if any(a.GetAtomicNum() not in ORGANIC for a in m.GetAtoms()):
                continue
            if "." in smi:
                continue
            out.append((smi, m))
            if len(out) >= limit:
                break
    return out


def rd_matches(q: Chem.Mol, mols) -> list[frozenset]:
    res = []
    for _, m in mols:
        ms = m.GetSubstructMatches(q, uniquify=True, maxMatches=MAX_MATCHES)
        res.append(frozenset(frozenset(t) for t in ms))
    return res


def z_run(
    zchem: str, args: list[str], stdin_path: Path | None = None
) -> tuple[int, str]:
    proc = subprocess.run(
        [zchem, *args] + ([str(stdin_path)] if stdin_path else []),
        capture_output=True,
        text=True,
    )
    return proc.returncode, proc.stdout


def z_matches(
    zchem: str, block_path: Path, smi_path: Path, n: int
) -> list[frozenset] | None:
    code, out = z_run(
        zchem, ["match", "--query-mol", str(block_path), "--matches"], smi_path
    )
    lines = out.splitlines()
    if len(lines) != n:
        return None
    res = []
    for line in lines:
        field = line.split("\t", 1)[0]
        sets = set()
        if field:
            for t in field.split(";"):
                sets.add(frozenset(int(x) for x in t.split(",")))
        res.append(frozenset(sets))
    return res


def has_query(m: Chem.Mol) -> bool:
    return any(a.HasQuery() for a in m.GetAtoms()) or any(
        b.HasQuery() for b in m.GetBonds()
    )


GENERIC = {"A", "AH", "Q", "QH", "X", "XH", "M", "MH"}


def feature_kinds(text: str) -> set[str]:
    """Query features named in a Mol block, by kind."""
    kinds = set()
    lines = text.splitlines()
    v3000 = any("V3000" in ln for ln in lines[:4])
    if not v3000 and len(lines) > 3:
        try:
            na = int(lines[3][0:3])
            nb = int(lines[3][3:6])
        except ValueError:
            return {"other"}
        for ln in lines[4 : 4 + na]:
            sym = ln[31:34].strip()
            if sym in GENERIC:
                kinds.add("generic_" + sym)
            elif sym == "*":
                kinds.add("star")
            elif sym == "L":
                kinds.add("list")
            elif sym.startswith("R"):
                kinds.add("rgroup")
            if ln[42:45].strip() not in ("", "0"):
                kinds.add("hcount")
        for ln in lines[4 + na : 4 + na + nb]:
            t = ln[6:9].strip()
            if t in {"5", "6", "7", "8"}:
                kinds.add("bond_" + t)
            if ln[15:18].strip() in {"1", "2"}:
                kinds.add("topology")
        for ln in lines[4 + na + nb :]:
            for key, kind in (
                ("M  ALS", "list"),
                ("M  RBC", "rbc"),
                ("M  SUB", "subst"),
                ("M  UNS", "unsat"),
                ("M  RGP", "rgroup"),
                ("SMARTSQ", "smartsq"),
            ):
                if ln.startswith(key) or (key == "SMARTSQ" and key in ln):
                    kinds.add(kind)
            if ln.startswith("M  ALS") and len(ln) > 14 and ln[14] == "T":
                kinds.add("not_list")
    else:
        body = "\n".join(lines)
        if re.search(r"M  V30 \d+ \"?NOT", body):
            kinds.add("not_list")
        if re.search(r"M  V30 \d+ \[", body):
            kinds.add("list")
        for sym in GENERIC:
            if re.search(rf"M  V30 \d+ {sym} ", body):
                kinds.add("generic_" + sym)
        if re.search(r"M  V30 \d+ \* ", body):
            kinds.add("star")
        if "RGROUPS=" in body or re.search(r"M  V30 \d+ R#? ", body):
            kinds.add("rgroup")
        for key, kind in (
            ("HCOUNT=", "hcount"),
            ("RBCNT=", "rbc"),
            ("SUBST=", "subst"),
            ("UNSAT=", "unsat"),
            ("TOPO=", "topology"),
            ("SMARTSQ", "smartsq"),
        ):
            if key in body:
                kinds.add(kind)
        in_bonds = False
        for ln in lines:
            if ln.startswith("M  V30 BEGIN BOND"):
                in_bonds = True
            elif ln.startswith("M  V30 END BOND"):
                in_bonds = False
            elif in_bonds:
                parts = ln.split()
                if len(parts) > 3 and parts[3] in {"5", "6", "7", "8"}:
                    kinds.add("bond_" + parts[3])
        kinds.add("v3000")
    return kinds or {"other"}


class Tally:
    def __init__(self) -> None:
        self.rows: dict[str, Counter] = defaultdict(Counter)
        self.examples: dict[str, list[str]] = defaultdict(list)

    def add(self, kinds, key: str, value: int = 1, example: str | None = None) -> None:
        for k in kinds:
            self.rows[k][key] += value
            if (
                example
                and len(self.examples[k]) < 5
                and key
                in (
                    "z_fail",
                    "differ",
                    "w_fail",
                    "rd_fail",
                    "pair_differ",
                    "ring_order",
                )
            ):
                self.examples[k].append(f"{key}: {example}")

    def print(self, title: str, cols: list[str], brief: bool) -> None:
        print(f"== {title}")
        for k in sorted(self.rows):
            r = self.rows[k]
            print(f"  {k:<14} " + "  ".join(f"{c}={r[c]}" for c in cols))
            if not brief:
                for e in self.examples[k]:
                    print(f"      {e}")


def compare_block(
    text: str,
    label: str,
    kinds,
    zchem: str,
    tmp: Path,
    smi_path: Path,
    mols,
    tally: Tally,
    write_tally: Tally | None,
):
    q = Chem.MolFromMolBlock(text)
    if q is None:
        return None
    rd = rd_matches(q, mols)
    block = tmp / "q.mol"
    block.write_text(text)
    tally.add(kinds, "n")
    z = z_matches(zchem, block, smi_path, len(mols))
    if z is None:
        tally.add(kinds, "z_fail", example=label)
        return None
    diff = sum(1 for a, b in zip(rd, z) if a != b)
    tally.add(kinds, "pairs", len(mols))
    tally.add(kinds, "pair_differ", diff)
    if diff:
        first = next(i for i, (a, b) in enumerate(zip(rd, z)) if a != b)
        tally.add(
            kinds,
            "differ",
            example=f"{label} ({diff} molecules, e.g. {mols[first][0]}: rdkit {len(rd[first])} zchem {len(z[first])})",
        )
    if write_tally is None:
        return rd
    for mode, flag in (
        ("v2000", "--write-mol"),
        ("v3000", "--write-v3000"),
        ("smarts", "--write-smarts"),
    ):
        wk = [f"{mode}:{k}" for k in kinds]
        write_tally.add(wk, "n")
        code, out = z_run(zchem, ["match", "--query-mol", str(block), flag])
        if code != 0 or not out.strip():
            write_tally.add(wk, "w_fail", example=label)
            continue
        back = (
            Chem.MolFromSmarts(out.strip())
            if mode == "smarts"
            else Chem.MolFromMolBlock(out)
        )
        if back is None:
            write_tally.add(wk, "rd_fail", example=label)
            continue
        if rd_matches(back, mols) != rd:
            write_tally.add(wk, "differ", example=label)
    return rd


# ----------------------------------------------------------------------
# Generated queries (V2000 text edits of RDKit's blocks)


def v2000_lines(m: Chem.Mol) -> list[str]:
    Chem.Kekulize(m, clearAromaticFlags=True)
    return Chem.MolToMolBlock(m, forceV3000=False).splitlines()


def make_query(m: Chem.Mol, feature: str, rng: random.Random) -> str | None:
    m = Chem.Mol(m)
    if feature == "hydrogens":
        m = Chem.AddHs(m)
    lines = v2000_lines(m)
    na, nb = m.GetNumAtoms(), m.GetNumBonds()
    end = lines.index("M  END")
    props: list[str] = []
    ai = rng.randrange(na)
    atom_line = 4 + ai

    def set_symbol(sym: str) -> None:
        ln = lines[atom_line]
        lines[atom_line] = ln[:31] + f"{sym:<3}" + ln[34:]

    def set_bond(t: int | None = None, topo: int | None = None) -> bool:
        if nb == 0:
            return False
        bi = rng.randrange(nb)
        ln = lines[4 + na + bi]
        ln = ln.ljust(21)
        if t is not None:
            ln = ln[:6] + f"{t:>3}" + ln[9:]
        if topo is not None:
            ln = ln[:15] + f"{topo:>3}" + ln[18:]
        lines[4 + na + bi] = ln.rstrip() if topo is None else ln
        return True

    if feature in GENERIC:
        set_symbol(feature)
    elif feature in ("list", "not_list"):
        set_symbol("L")
        elems = rng.sample(["C", "N", "O", "S", "Cl", "F", "P"], rng.randint(2, 4))
        flag = "T" if feature == "not_list" else "F"
        props.append(
            f"M  ALS {ai + 1:>3}{len(elems):>3} {flag} "
            + "".join(f"{e:<4}" for e in elems)
        )
    elif feature.startswith("bond_"):
        if not set_bond(t=int(feature[5:])):
            return None
    elif feature in ("ring", "chain"):
        if not set_bond(topo=1 if feature == "ring" else 2):
            return None
    elif feature == "rbc":
        v = rng.choice([-1, -2, 1, 2, 3, 4])
        props.append(f"M  RBC  1 {ai + 1:>3} {v:>3}")
    elif feature == "subst":
        v = rng.choice([-1, -2, 1, 2, 3, 4])
        props.append(f"M  SUB  1 {ai + 1:>3} {v:>3}")
    elif feature == "unsat":
        props.append(f"M  UNS  1 {ai + 1:>3}   1")
    elif feature == "hcount":
        v = rng.choice([1, 2, 3])
        ln = lines[atom_line]
        lines[atom_line] = ln[:42] + f"{v:>3}" + ln[45:]
    elif feature == "hydrogens":
        # Hydrogen atoms drawn, which RDKit's reader removes (or keeps:
        # next to a query atom, on a query bond, fixing a double bond),
        # plus an `A` atom or an any bond somewhere.
        extra = rng.choice(["none", "A", "bond_8"])
        if extra == "A":
            set_symbol("A")
        elif extra == "bond_8":
            set_bond(t=8)
    else:
        raise ValueError(feature)
    lines[end:end] = props
    return "\n".join(lines) + "\n"


FEATURES = sorted(GENERIC) + [
    "list",
    "not_list",
    "bond_5",
    "bond_6",
    "bond_7",
    "bond_8",
    "ring",
    "chain",
    "rbc",
    "subst",
    "unsat",
    "hcount",
    "hydrogens",
]
# --- part generic -----------------------------------------------------------

GENERIC_LABELS = [
    "G", "GH", "G*", "GH*", "ALK", "ALH", "AEL", "AEH", "AYL", "AYH",
    "CBC", "CBH", "CAL", "CAH", "CEL", "CEH", "ARY", "ARH", "CYC", "CYH",
    "ACY", "ACH", "ABC", "ABH", "AHC", "AHH", "AOX", "AOH", "CHC", "CHH",
    "HAR", "HAH", "CXX", "CXH",
]  # fmt: skip
RING_GROUPS = {
    "CBC", "CBH", "CAL", "CAH", "CEL", "CEH", "ARY", "ARH", "CYC", "CYH",
    "CHC", "CHH", "HAR", "HAH", "CXX", "CXH",
}  # fmt: skip
# Cores with one or two attachment dummies, as SMILES.
GENERIC_CORES = [
    "*C=O",
    "*O",
    "*N",
    "*C(=O)O",
    "*C(=O)N*",
    "*S(=O)(=O)*",
    "*c1ccccc1",
    "*N*",
    "*OC",
    "*C#N",
]


def generic_block(core: str, labels: list[str | None], symbols: bool) -> str:
    """A V2000 block of `core`: each labelled dummy a `*` in a SUP
    S-group, or (`symbols`) with the label as its atom symbol."""
    m = Chem.MolFromSmiles(core)
    lines = Chem.MolToMolBlock(m).splitlines()
    sup = []
    for i in range(m.GetNumAtoms()):
        if m.GetAtomWithIdx(i).GetAtomicNum() != 0:
            continue
        line = lines[4 + i]
        label = labels[i]
        sym = label if (symbols and label) else "*"
        lines[4 + i] = line[:31] + sym.ljust(3) + line[34:]
        if label and not symbols:
            sup.append((i + 1, label))
    end = lines.index("M  END")
    extra = []
    if sup:
        extra.append(
            f"M  STY  {len(sup)}" + "".join(f" {k + 1:3d} SUP" for k in range(len(sup)))
        )
        for k, (atom, label) in enumerate(sup):
            extra.append(f"M  SAL {k + 1:3d}  1 {atom:3d}")
            extra.append(f"M  SMT {k + 1:3d} {label}")
    return "\n".join(lines[:end] + extra + lines[end:]) + "\n"


def rd_generic_matches(q: Chem.Mol, mols) -> list[frozenset]:
    ps = Chem.SubstructMatchParameters()
    ps.useGenericMatchers = True
    ps.maxMatches = MAX_MATCHES
    ps.uniquify = True
    return [
        frozenset(frozenset(t) for t in m.GetSubstructMatches(q, ps)) for _, m in mols
    ]


def z_generic(zchem: str, args: list[str], smi_path: Path, n: int):
    _, out = z_run(zchem, ["match", "--generic", "--matches", *args], smi_path)
    lines = out.splitlines()
    if len(lines) != n:
        return None
    res = []
    for line in lines:
        field = line.split("\t", 1)[0]
        sets = set()
        if field:
            for t in field.split(";"):
                sets.add(frozenset(int(x) for x in t.split(",")))
        res.append(frozenset(sets))
    return res


def ring_order_dependent(m: Chem.Mol) -> bool:
    """Whether RDKit's FusedRingMatch can see another ring system than
    zchem's at some ring atom: RDKit starts from the first ring through the
    atom (one of two systems at a spiro atom) and collects the fused rings
    in one pass over its ring list; zchem starts from every ring through
    the atom and repeats the pass until nothing is added."""
    rings = [set(r) for r in m.GetRingInfo().AtomRings()]

    def collect(start: int, rdkit: bool) -> set[int]:
        seen: set[int] = set()
        for r in rings:
            if start in r:
                seen |= r
                if rdkit:
                    break
        added = True
        while added:
            added = False
            for r in rings:
                new = r - seen
                if new and len(r) - len(new) >= 2:
                    seen |= r
                    added = True
            if rdkit:
                break
        return seen

    for a in range(m.GetNumAtoms()):
        if any(a in r for r in rings) and collect(a, True) != collect(a, False):
            return True
    return False


def rdkit_release_file(rdkit_src: Path, rel: str) -> str:
    proc = subprocess.run(
        ["git", "-C", str(rdkit_src), "show", f"Release_2026_09_2:{rel}"],
        capture_output=True,
        text=True,
    )
    if proc.returncode == 0:
        return proc.stdout
    return (rdkit_src / rel).read_text()


def run_generic(args, tmp: Path, mols, smi_path: Path) -> None:
    # RDKit's own cases: `*C=O` with the label, targets read with
    # removeHs=False, expected counts from generic_tests.cpp.
    src = rdkit_release_file(
        args.rdkit_src, "Code/GraphMol/GenericGroups/generic_tests.cpp"
    )
    by_label: dict[str, list[tuple[str, int]]] = defaultdict(list)
    for chunk in src.split("TEST_CASE(")[1:]:
        labels = re.findall(r'runTest\("([^"]+)", tests\)', chunk)
        pairs = re.findall(r'\{"([^"]+)",\s*(\d+)\}', chunk)
        for label in labels:
            for smi, n in pairs:
                by_label[label].append((smi, int(n)))
    targets = sorted({smi for tests in by_label.values() for smi, _ in tests})
    tpath = tmp / "generic_targets.smi"
    tpath.write_text("".join(s + "\n" for s in targets))
    params = Chem.SmilesParserParams()
    params.removeHs = False
    tmols = [(s, Chem.MolFromSmiles(s, params)) for s in targets]
    index = {s: i for i, s in enumerate(targets)}
    sup = tmp / "generic_sup.mol"
    sym = tmp / "generic_sym.mol"
    tally = Tally()
    for label, tests in sorted(by_label.items()):
        sup.write_text(generic_block("*C=O", [label, None, None], False))
        sym.write_text(generic_block("*C=O", [label, None, None], True))
        forms = [
            ("cxsmarts", [f"*C=O |${label};;$|"]),
            ("sup", ["--query-mol", str(sup)]),
        ]
        if len(label) <= 3:
            forms.append(("symbol", ["--query-mol", str(sym)]))
        q = Chem.MolFromSmarts(f"*C=O |${label};;$|")
        Chem.SetGenericQueriesFromProperties(q)
        rd = rd_generic_matches(q, tmols)
        for form, zargs in forms:
            z = z_generic(args.zchem, ["--keep-hs", *zargs], tpath, len(targets))
            for smi, n in tests:
                tally.add([form], "n")
                got_rd = len(rd[index[smi]])
                if got_rd != n:
                    tally.add(
                        [form],
                        "rd_wrong",
                        example=f"{label} {smi} rdkit={got_rd} expected={n}",
                    )
                if z is None:
                    tally.add([form], "z_fail", example=f"{label} {smi}")
                    continue
                got = len(z[index[smi]])
                if got != n:
                    tally.add(
                        [form],
                        "differ",
                        example=f"{label} {smi} zchem={got} expected={n}",
                    )
    tally.print(
        "generic groups: RDKit's test cases",
        ["n", "rd_wrong", "z_fail", "differ"],
        args.brief,
    )

    # Generated queries: each core with the label on its dummies, as
    # CXSMARTS and as a V2000 block with SUP groups, against the molecules.
    misses = [ring_order_dependent(m) for _, m in mols]
    block = tmp / "generic_q.mol"
    tally = Tally()
    for label in GENERIC_LABELS:
        for core in GENERIC_CORES:
            m = Chem.MolFromSmiles(core)
            labels = [label if a.GetAtomicNum() == 0 else None for a in m.GetAtoms()]
            cx = core + " |$" + ";".join(lab or "" for lab in labels) + "$|"
            block.write_text(generic_block(core, labels, False))
            for form in ("cxsmarts", "sup"):
                if form == "cxsmarts":
                    q = Chem.MolFromSmarts(cx)
                    zargs = [cx]
                else:
                    q = Chem.MolFromMolBlock(block.read_text())
                    zargs = ["--query-mol", str(block)]
                if q is None:
                    continue
                Chem.SetGenericQueriesFromProperties(q)
                rd = rd_generic_matches(q, mols)
                z = z_generic(args.zchem, zargs, smi_path, len(mols))
                tally.add([label], "n")
                if z is None:
                    tally.add([label], "z_fail", example=f"{form} {cx}")
                    continue
                tally.add([label], "pairs", len(mols))
                tally.add([label], "rd_hits", sum(1 for r in rd if r))
                bad = [i for i in range(len(mols)) if z[i] != rd[i]]
                if not bad:
                    continue
                tally.add([label], "differ")
                for i in bad:
                    kind = (
                        "ring_order"
                        if label in RING_GROUPS and misses[i]
                        else "pair_differ"
                    )
                    tally.add(
                        [label],
                        kind,
                        example=f"{form} {cx} on {mols[i][0]} zchem={len(z[i])} rdkit={len(rd[i])}",
                    )
    tally.print(
        "generic groups: generated queries",
        ["n", "z_fail", "differ", "pairs", "rd_hits", "pair_differ", "ring_order"],
        args.brief,
    )


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("file", type=Path)
    ap.add_argument(
        "--rdkit-src", type=Path, default=Path.home() / "ghq/github.com/rdkit/rdkit"
    )
    ap.add_argument("--molecules", type=int, default=3000)
    ap.add_argument(
        "--per-feature",
        type=int,
        default=12,
        help="generated queries per feature and version",
    )
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--parts", default="files,gen")
    ap.add_argument("--no-write", action="store_true")
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--brief", action="store_true")
    args = ap.parse_args()

    mols = load_molecules(args.file, args.molecules)
    rng = random.Random(args.seed)
    parts = set(args.parts.split(","))
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        smi_path = tmp / "mols.smi"
        smi_path.write_text("".join(s + "\n" for s, _ in mols))
        print(f"{len(mols)} molecules")
        write_tally = None if args.no_write else Tally()

        if "files" in parts:
            tally = Tally()
            data = args.rdkit_src / "Code/GraphMol/FileParsers/test_data"
            for path in sorted(data.rglob("*.mol")):
                try:
                    text = path.read_text(errors="replace")
                except OSError:
                    continue
                q = Chem.MolFromMolBlock(text)
                if q is None or not has_query(q):
                    continue
                kinds = feature_kinds(text)
                compare_block(
                    text,
                    path.name,
                    kinds,
                    args.zchem,
                    tmp,
                    smi_path,
                    mols,
                    tally,
                    write_tally,
                )
            tally.print(
                "RDKit test files with query features",
                ["n", "z_fail", "differ", "pairs", "pair_differ"],
                args.brief,
            )

        if "gen" in parts:
            tally = Tally()
            small = [(s, m) for s, m in mols if m.GetNumAtoms() <= 25]
            for feature in FEATURES:
                for k in range(args.per_feature):
                    _, m = small[rng.randrange(len(small))]
                    text = make_query(m, feature, rng)
                    if text is None:
                        continue
                    q = Chem.MolFromMolBlock(text)
                    if q is None:
                        continue
                    compare_block(
                        text,
                        f"{feature}#{k} v2000",
                        [feature + ":v2000"],
                        args.zchem,
                        tmp,
                        smi_path,
                        mols,
                        tally,
                        write_tally,
                    )
                    try:
                        v3 = Chem.MolToV3KMolBlock(q, kekulize=False)
                    except Exception:
                        continue
                    compare_block(
                        v3,
                        f"{feature}#{k} v3000",
                        [feature + ":v3000"],
                        args.zchem,
                        tmp,
                        smi_path,
                        mols,
                        tally,
                        None,
                    )
            tally.print(
                "generated queries",
                ["n", "z_fail", "differ", "pairs", "pair_differ"],
                args.brief,
            )

        if "generic" in parts:
            run_generic(args, tmp, mols, smi_path)

        if write_tally is not None:
            write_tally.print(
                "written by zchem, read by RDKit",
                ["n", "w_fail", "rd_fail", "differ"],
                args.brief,
            )
    return 0


if __name__ == "__main__":
    sys.exit(main())
