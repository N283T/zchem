#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of zchem's writers and query tools against RDKit.

The input is restricted to ordinary organic molecules (H, B, C, N, O, F,
Si, P, S, Cl, Br, I; no charges on metals because there are no metals; at
most --max-heavy heavy atoms) that both toolkits read.

Parts (`--parts`, default all):

smiles   Every SMILES variant zchem writes (`zchem canon` with --kekule,
         --all-bonds-explicit, --all-hs-explicit, --no-canonical,
         --rooted-at, and --shuffle, RDKit's doRandom, for --seeds seeds) is
         read by RDKit and compared with RDKit's reading of zchem's default
         canonical SMILES, by RDKit canonical SMILES and by InChI.
         `kekule_aromatic` counts Kekule strings with an aromatic atom,
         `random_canon` random strings zchem does not canonicalize back to
         its canonical SMILES. `fragment` compares `--atoms-field` output
         for a random connected subset of atoms with RDKit's
         MolFragmentToSmiles, both as RDKit canonical SMILES of the strings
         read without sanitization (no stereo).
smarts   Each pattern of the SMARTS collections `compare_substruct.py` uses
         is read by zchem and written back (`zchem smarts --smarts`); RDKit
         reads the original and the written pattern and both must match the
         same atom sets in --mols molecules. `mol_smarts` does the same for
         small molecules written as SMARTS (`zchem smarts`) against the
         molecule itself used as a pattern by RDKit.
adjust   Small molecules of the input are adjusted by zchem (`zchem smarts
         --adjust`) and by RDKit's AdjustQueryProperties for each parameter
         set below; RDKit matches both queries against --mols molecules and
         the atom sets must agree.
abbrev   `zchem abbreviate` (default abbreviations, linkers, labels)
         against CondenseMolAbbreviations and LabelMolAbbreviations, as
         RDKit canonical CXSMILES and as label lists.

Usage:
    uv run scripts/compare_writers.py FILE.smi [--limit N] [--parts LIST]
        [--seeds K] [--mols N] [--queries N] [--rdkit-src DIR]
        [--zchem PATH] [--brief]
"""

from __future__ import annotations

import argparse
import importlib.util
import multiprocessing
import random
import subprocess
import sys
import tempfile
from collections import Counter, deque
from pathlib import Path

from rdkit import Chem, RDConfig, RDLogger, rdBase
from rdkit.Chem import rdAbbreviations

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}

ADJUST_SPECS = [
    "",
    "adjustDegree=0",
    "adjustDegreeFlags=IGNORENONE",
    "adjustDegreeFlags=IGNORERINGS",
    "adjustDegree=0,adjustRingCount=1",
    "adjustDegree=0,adjustRingCount=1,adjustRingCountFlags=IGNORENONE",
    "adjustDegree=0,makeAtomsGeneric=1",
    "adjustDegree=0,makeAtomsGeneric=1,makeAtomsGenericFlags=IGNORERINGS",
    "adjustDegree=0,makeBondsGeneric=1",
    "makeBondsGeneric=1,makeBondsGenericFlags=IGNORECHAINS",
    "adjustDegree=0,adjustHeavyDegree=1,adjustHeavyDegreeFlags=IGNORENONE",
    "adjustDegree=0,adjustRingChain=1",
    "adjustRingChain=1,adjustRingChainFlags=IGNORERINGS",
    "adjustDegree=0,adjustConjugatedFiveRings=1",
    "adjustDegree=0,adjustSingleBondsToDegreeOneNeighbors=1",
    "adjustDegree=0,adjustSingleBondsBetweenAromaticAtoms=1",
    "adjustConjugatedFiveRings=1,adjustSingleBondsBetweenAromaticAtoms=1,adjustSingleBondsToDegreeOneNeighbors=1",
    "aromatizeIfPossible=0,makeDummiesQueries=0,adjustRingCount=1,adjustHeavyDegree=1",
]


def rdkit_params(spec: str):
    p = Chem.AdjustQueryParameters()
    for pair in filter(None, spec.split(",")):
        key, value = pair.split("=")
        if key.endswith("Flags"):
            flags = 0
            for name in value.split("|"):
                flags |= int(getattr(Chem.AdjustQueryWhichFlags, "ADJUST_" + name))
            setattr(
                p,
                key,
                Chem.AdjustQueryWhichFlags(flags)
                if flags in Chem.AdjustQueryWhichFlags.values
                else flags,
            )
        else:
            setattr(p, key, value == "1")
    return p


def read_input(path: Path, max_heavy: int) -> list[str]:
    out: list[str] = []
    for line in path.read_text().splitlines():
        parts = line.split()
        if not parts or parts[0].lower() in {"smiles", "smi"}:
            continue
        smi = parts[0]
        mol = Chem.MolFromSmiles(smi)
        if mol is None or mol.GetNumAtoms() > max_heavy or mol.GetNumAtoms() < 2:
            continue
        if any(a.GetAtomicNum() not in ORGANIC for a in mol.GetAtoms()):
            continue
        if any(a.GetAtomicNum() == 1 for a in mol.GetAtoms()):
            continue  # explicit hydrogen atoms: atom indices would differ
        if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
            continue
        out.append(smi)
    return out


def run(zchem: str, command: list[str], lines: list[str]) -> list[str | None]:
    """Runs a zchem command over lines; failed lines come back as None."""
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
        fh.write("".join(f"{s}\tx\n" for s in lines))
        tmp = fh.name
    try:
        proc = subprocess.run(
            [zchem, *command, tmp], capture_output=True, text=True, check=False
        )
    finally:
        Path(tmp).unlink()
    if proc.returncode not in (0, 2):
        sys.exit(
            f"zchem {' '.join(command)} failed ({proc.returncode}):\n{proc.stderr[-2000:]}"
        )
    out = proc.stdout.split("\n")
    if out and out[-1] == "":
        out.pop()
    if len(out) != len(lines):
        sys.exit(f"zchem {' '.join(command)}: {len(out)} lines for {len(lines)} inputs")
    failed = set()
    for err in proc.stderr.splitlines():
        if err.startswith("line "):
            failed.add(int(err.split(":")[0][5:]) - 1)
    return [None if i in failed else ln.rsplit("\tx", 1)[0] for i, ln in enumerate(out)]


def rd_key(smi: str | None):
    if not smi:
        return None, None
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None, None
    try:
        inchi = Chem.MolToInchi(mol)
    except Exception:
        inchi = ""
    return Chem.MolToSmiles(mol), inchi


def _key_batch(batch: list[str | None]):
    return [rd_key(s) for s in batch]


def keys_parallel(pool, smiles: list[str | None]):
    chunk = 200
    parts = pool.map(
        _key_batch, [smiles[i : i + chunk] for i in range(0, len(smiles), chunk)]
    )
    return [k for part in parts for k in part]


def report(title: str, counts: Counter, examples: dict, brief: bool, show: int = 5):
    line = " ".join(f"{k}={v}" for k, v in counts.items())
    print(f"{title}: {line}")
    if brief:
        return
    for key, items in examples.items():
        for item in items[:show]:
            print(f"  {key}: {item}")


def connected_subset(mol: Chem.Mol, rng: random.Random) -> list[int]:
    n = mol.GetNumAtoms()
    size = rng.randint(2, max(2, n - 1))
    start = rng.randrange(n)
    seen = [start]
    frontier = deque([start])
    while frontier and len(seen) < size:
        a = frontier.popleft()
        nbrs = [
            x.GetIdx()
            for x in mol.GetAtomWithIdx(a).GetNeighbors()
            if x.GetIdx() not in seen
        ]
        rng.shuffle(nbrs)
        for b in nbrs:
            if len(seen) >= size:
                break
            seen.append(b)
            frontier.append(b)
    return sorted(seen)


def unsanitized(smi: str | None):
    if smi is None:
        return None
    mol = Chem.MolFromSmiles(smi, sanitize=False)
    if mol is None:
        return None
    mol.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(mol)
    return mol


def same_fragment(a: str | None, b: str | None) -> bool:
    """Whether two unsanitized SMILES describe the same graph: atoms with the
    same element, aromaticity and hydrogen count, bonds of the same type.
    RDKit's canonical SMILES of an unsanitized molecule is not canonical."""
    ma, mb = unsanitized(a), unsanitized(b)
    if ma is None or mb is None:
        return ma is None and mb is None
    if ma.GetNumAtoms() != mb.GetNumAtoms() or ma.GetNumBonds() != mb.GetNumBonds():
        return False

    def atoms(m):
        return sorted(
            (
                x.GetAtomicNum(),
                x.GetIsAromatic(),
                x.GetTotalNumHs(),
                x.GetFormalCharge(),
            )
            for x in m.GetAtoms()
        )

    if atoms(ma) != atoms(mb):
        return False
    return ma.HasSubstructMatch(mb) and mb.HasSubstructMatch(ma)


def part_smiles(args, smiles: list[str], pool) -> None:
    zc = args.zchem
    ref = run(zc, ["canon"], smiles)
    ref_keys = keys_parallel(pool, ref)
    rng = random.Random(args.seed)
    roots = [rng.randrange(Chem.MolFromSmiles(s).GetNumAtoms()) for s in smiles]
    variants: list[tuple[str, list[str]]] = [
        ("kekule", ["--kekule"]),
        ("all_bonds", ["--all-bonds-explicit"]),
        ("all_hs", ["--all-hs-explicit"]),
        ("noncanon", ["--no-canonical"]),
        ("kekule_noncanon", ["--kekule", "--no-canonical", "--all-bonds-explicit"]),
    ]
    variants += [
        (f"random{k}", ["--shuffle", str(1000 + k)]) for k in range(args.seeds)
    ]
    counts: Counter = Counter()
    examples: dict[str, list] = {}

    def check(name: str, out: list[str | None], inputs: list[str]):
        keys = keys_parallel(pool, out)
        for i, (o, k, r) in enumerate(zip(out, keys, ref_keys)):
            if r[0] is None:
                continue
            counts[name] += 1
            if o is None:
                counts[name + "_zfail"] += 1
                examples.setdefault(name + "_zfail", []).append(inputs[i])
            elif k[0] is None:
                counts[name + "_rfail"] += 1
                examples.setdefault(name + "_rfail", []).append(f"{inputs[i]} -> {o}")
            else:
                if k[0] != r[0]:
                    counts[name + "_smiles"] += 1
                    examples.setdefault(name + "_smiles", []).append(
                        f"{inputs[i]} -> {o}"
                    )
                if k[1] != r[1]:
                    counts[name + "_inchi"] += 1
                    examples.setdefault(name + "_inchi", []).append(
                        f"{inputs[i]} -> {o}"
                    )

    for name, opts in variants:
        out = run(zc, ["canon", *opts], smiles)
        check(name, out, smiles)
        if name.startswith("kekule"):
            for s, o in zip(smiles, out):
                m = Chem.MolFromSmiles(o, sanitize=False) if o else None
                if m is not None and any(a.GetIsAromatic() for a in m.GetAtoms()):
                    counts["kekule_aromatic"] += 1
                    examples.setdefault("kekule_aromatic", []).append(f"{s} -> {o}")
        if name.startswith("random"):
            back = run(zc, ["canon"], [o or "C" for o in out])
            for s, o, b, r in zip(smiles, out, back, ref):
                if o is not None and b != r:
                    counts["random_canon"] += 1
                    examples.setdefault("random_canon", []).append(f"{s} -> {o} -> {b}")
    # Rooted output, one root per molecule.
    rooted = [None] * len(smiles)
    by_root: dict[int, list[int]] = {}
    for i, r in enumerate(roots):
        by_root.setdefault(r, []).append(i)
    for r, idxs in by_root.items():
        out = run(zc, ["canon", "--rooted-at", str(r)], [smiles[i] for i in idxs])
        for i, o in zip(idxs, out):
            rooted[i] = o
    check("rooted", rooted, smiles)
    for s, o, r in zip(smiles, rooted, roots):
        if o is None:
            continue
        # The first atom written is the root (same index in both readers).
        mol = Chem.MolFromSmiles(s)
        sym = mol.GetAtomWithIdx(r).GetSymbol()
        written = o.lstrip("[").lstrip("0123456789")
        if not written.lower().startswith(sym.lower()):
            counts["rooted_first"] += 1
            examples.setdefault("rooted_first", []).append(f"{s} root {r} -> {o}")

    # Fragments.
    subsets = []
    for s in smiles:
        mol = Chem.MolFromSmiles(s)
        subsets.append(connected_subset(mol, rng))
    lines = [f"{s}\t{','.join(map(str, sub))}" for s, sub in zip(smiles, subsets)]
    out = run(zc, ["canon", "--no-isomeric", "--atoms-field"], lines)
    for s, sub, o in zip(smiles, subsets, out):
        counts["fragment"] += 1
        mol = Chem.MolFromSmiles(s)
        rd = Chem.MolFragmentToSmiles(mol, atomsToUse=sub, isomericSmiles=False)
        if not same_fragment(o.split("\t")[0] if o else None, rd):
            counts["fragment_differ"] += 1
            examples.setdefault("fragment_differ", []).append(
                f"{s} {sub}: zchem {o} rdkit {rd}"
            )
    report("smiles", counts, examples, args.brief, args.show)


def load_patterns(args):
    spec = importlib.util.spec_from_file_location(
        "compare_substruct", Path(__file__).with_name("compare_substruct.py")
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return [p[2] for p in mod.load_patterns(Path(RDConfig.RDDataDir), args.rdkit_src)]


_targets: list = []


def _init_targets(smiles: list[str]):
    global _targets
    _targets = [Chem.MolFromSmiles(s) for s in smiles]


def _compare_queries(pair):
    """Indices of targets where the two queries match different atom sets."""
    a_text, a_kind, b_text, b_kind, spec = pair
    a = make_query(a_text, a_kind, spec)
    b = make_query(b_text, b_kind, spec)
    if a is None or b is None:
        return None
    bad = []
    hits = 0
    for i, t in enumerate(_targets):
        ma = {
            frozenset(m)
            for m in t.GetSubstructMatches(a, uniquify=True, maxMatches=1000)
        }
        mb = {
            frozenset(m)
            for m in t.GetSubstructMatches(b, uniquify=True, maxMatches=1000)
        }
        hits += bool(ma or mb)
        if ma != mb:
            bad.append(i)
    return bad, hits


def make_query(text: str, kind: str, spec: str):
    if kind == "smarts":
        return Chem.MolFromSmarts(text)
    mol = Chem.MolFromSmiles(text)
    if mol is None:
        return None
    if kind == "adjust":
        return Chem.AdjustQueryProperties(mol, rdkit_params(spec))
    return mol


def compare_pairs(args, pairs, targets, title, labels):
    counts: Counter = Counter()
    examples: dict[str, list] = {}
    with multiprocessing.Pool(
        args.jobs, initializer=_init_targets, initargs=(targets,)
    ) as pool:
        results = pool.map(_compare_queries, pairs, chunksize=4)
    for (a_text, a_kind, b_text, _bk, _spec), res, label in zip(pairs, results, labels):
        counts["pairs"] += 1
        if res is not None:
            res, hits = res
            counts["hits"] += hits
            counts["matching_pairs"] += hits > 0
        if res is None:
            counts["rd_unreadable"] += 1
            examples.setdefault("rd_unreadable", []).append(
                f"{label}: {a_text} -> {b_text}"
            )
        elif res:
            # A molecule's single bond written `/` or `\` reads back as
            # single or aromatic, in RDKit's own MolToSmarts too.
            kind = "differ"
            if a_kind == "mol" and ("/" in b_text or "\\" in b_text):
                kind = "direction"
            counts[kind] += 1
            examples.setdefault(kind, []).append(
                f"{label}: {a_text} -> {b_text} ({len(res)} molecules, e.g. {targets[res[0]]})"
            )
    report(title, counts, examples, args.brief, args.show)
    return counts


def part_smarts(args, smiles: list[str], rng) -> None:
    patterns = load_patterns(args)
    written = run(args.zchem, ["smarts", "--smarts"], patterns)
    targets = rng.sample(smiles, min(args.mols, len(smiles)))
    pairs, labels = [], []
    zfail = 0
    for p, w in zip(patterns, written):
        if Chem.MolFromSmarts(p) is None:
            continue
        if w is None:
            zfail += 1
            continue
        pairs.append((p, "smarts", w, "smarts", ""))
        labels.append("pattern")
    print(
        f"smarts: {len(patterns)} patterns, {zfail} not read by zchem, {len(targets)} molecules"
    )
    compare_pairs(args, pairs, targets, "smarts", labels)

    small = [
        s for s in smiles if Chem.MolFromSmiles(s).GetNumAtoms() <= args.query_atoms
    ]
    queries = rng.sample(small, min(args.queries, len(small)))
    written = run(args.zchem, ["smarts"], queries)
    pairs = [(q, "mol", w, "smarts", "") for q, w in zip(queries, written) if w]
    compare_pairs(args, pairs, targets, "mol_smarts", ["mol"] * len(pairs))


def part_adjust(args, smiles: list[str], rng) -> None:
    small = [
        s for s in smiles if Chem.MolFromSmiles(s).GetNumAtoms() <= args.query_atoms
    ]
    queries = rng.sample(small, min(args.queries, len(small)))
    targets = rng.sample(smiles, min(args.mols, len(smiles)))
    total: Counter = Counter()
    for spec in ADJUST_SPECS:
        written = run(args.zchem, ["smarts", "--adjust", spec or "default"], queries)
        pairs = [
            (q, "adjust", w, "smarts", spec) for q, w in zip(queries, written) if w
        ]
        counts = compare_pairs(
            args,
            pairs,
            targets,
            f"adjust[{spec or 'default'}]",
            [spec or "default"] * len(pairs),
        )
        total.update(counts)
    print("adjust total: " + " ".join(f"{k}={v}" for k, v in total.items()))


def rd_cx_canon(cx: str | None) -> str | None:
    if not cx:
        return None
    mol = Chem.MolFromSmiles(cx)
    if mol is None:
        return None
    return Chem.MolToCXSmiles(mol)


def lone_pair_centre(mol: Chem.Mol) -> bool:
    return any(
        a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
        and a.GetDegree() == 3
        and a.GetTotalNumHs() == 0
        for a in mol.GetAtoms()
    )


def part_abbrev(args, smiles: list[str]) -> None:
    counts: Counter = Counter()
    examples: dict[str, list] = {}
    for name, opts, defs in (
        ("abbrev", [], rdAbbreviations.GetDefaultAbbreviations()),
        ("linkers", ["--linkers"], rdAbbreviations.GetDefaultLinkers()),
    ):
        out = run(args.zchem, ["abbreviate", *opts], smiles)
        labels = run(args.zchem, ["abbreviate", "--label", *opts], smiles)
        for s, o, lab in zip(smiles, out, labels):
            mol = Chem.MolFromSmiles(s)
            counts[name] += 1
            try:
                condensed = rdAbbreviations.CondenseMolAbbreviations(mol, defs)
            except RuntimeError:
                # RDKit's own invariant checks fail on some linker matches.
                counts[name + "_rd_error"] += 1
                continue
            # RDKit leaves the chiral tag of the atom that became the dummy,
            # and its writer then drops the dummy's hydrogens; clear it.
            for a in condensed.GetAtoms():
                if a.GetAtomicNum() == 0 and a.HasProp("atomLabel"):
                    a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            rd = rd_cx_canon(Chem.MolToCXSmiles(condensed))
            z = rd_cx_canon(o.split("\t")[0] if o else None)
            if rd is None:
                counts[name + "_rd_unreadable"] += 1
            elif rd != z and lone_pair_centre(mol):
                # RDKit reads the input's lone-pair centres with a digit
                # the other way round (see compare_rdkit.py).
                counts[name + "_lonepair"] += 1
            elif rd != z:
                counts[name + "_differ"] += 1
                examples.setdefault(name + "_differ", []).append(
                    f"{s}: zchem {o} rdkit {rd}"
                )
            if rd is not None and "$" in rd:
                counts[name + "_condensed"] += 1
            labelled = rdAbbreviations.LabelMolAbbreviations(mol, defs)
            rd_labels = sorted(
                f"{sg.GetProp('LABEL')}:{','.join(map(str, sorted(sg.GetAtoms())))}"
                for sg in Chem.GetMolSubstanceGroups(labelled)
            )
            z_labels = sorted(
                f"{item.split(':')[0]}:{','.join(map(str, sorted(int(x) for x in item.split(':')[1].split(','))))}"
                for item in (
                    lab.split("\t")[0].split("|") if lab and lab.split("\t")[0] else []
                )
            )
            if rd_labels != z_labels:
                counts[name + "_labels_differ"] += 1
                examples.setdefault(name + "_labels_differ", []).append(
                    f"{s}: zchem {z_labels} rdkit {rd_labels}"
                )
    report("abbreviations", counts, examples, args.brief, args.show)


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("file", type=Path)
    ap.add_argument(
        "--limit",
        type=int,
        default=10000,
        help="molecules sampled for the SMILES and abbreviation parts (0 = all)",
    )
    ap.add_argument("--max-heavy", type=int, default=60)
    ap.add_argument("--parts", default="smiles,smarts,adjust,abbrev")
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument(
        "--mols", type=int, default=2000, help="target molecules for the matching parts"
    )
    ap.add_argument(
        "--queries", type=int, default=150, help="molecules used as queries"
    )
    ap.add_argument(
        "--query-atoms", type=int, default=10, help="largest molecule used as a query"
    )
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--jobs", type=int, default=multiprocessing.cpu_count())
    ap.add_argument("--rdkit-src", type=Path, default=None)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--brief", action="store_true")
    ap.add_argument("--show", type=int, default=8)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    smiles = read_input(args.file, args.max_heavy)
    sample = (
        smiles
        if not args.limit or args.limit >= len(smiles)
        else rng.sample(smiles, args.limit)
    )
    print(
        f"RDKit {rdBase.rdkitVersion}: {len(smiles)} organic molecules, {len(sample)} sampled",
        file=sys.stderr,
    )
    parts = set(args.parts.split(","))
    if "smiles" in parts:
        with multiprocessing.Pool(args.jobs) as pool:
            part_smiles(args, sample, pool)
    if "smarts" in parts:
        part_smarts(args, smiles, rng)
    if "adjust" in parts:
        part_adjust(args, smiles, rng)
    if "abbrev" in parts:
        part_abbrev(args, sample)
    if "tautomer" in parts:
        part_tautomer(args, smiles, rng)
    return 0


def _tautomer_counts(pair):
    """RDKit's TautomerQuery match counts of one query over the targets."""
    from rdkit.Chem import rdTautomerQuery

    query, _ = pair
    tq = rdTautomerQuery.TautomerQuery(Chem.MolFromSmiles(query))
    return [len(tq.GetSubstructMatches(t)) for t in _targets]


def part_tautomer(args, smiles: list[str], rng) -> None:
    """`zchem match --tautomer --count` against RDKit's TautomerQuery."""
    small = [
        s
        for s in smiles
        if Chem.MolFromSmiles(s).GetNumAtoms() <= args.query_atoms
        and any(c in s for c in "NOS")
    ]
    queries = rng.sample(small, min(args.queries, len(small)))
    targets = rng.sample(smiles, min(args.mols, len(smiles)))
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        fh.write("".join(q + "\n" for q in queries))
        pattern_file = fh.name
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        fh.write("".join(t + "\n" for t in targets))
        target_file = fh.name
    try:
        proc = subprocess.run(
            [
                args.zchem,
                "match",
                "--tautomer",
                "--count",
                "-f",
                pattern_file,
                target_file,
            ],
            capture_output=True,
            text=True,
            check=False,
        )
    finally:
        Path(pattern_file).unlink()
        Path(target_file).unlink()
    rows = [line.split("\t")[: len(queries)] for line in proc.stdout.splitlines()]
    with multiprocessing.Pool(
        args.jobs, initializer=_init_targets, initargs=(targets,)
    ) as pool:
        rd = pool.map(_tautomer_counts, [(q, None) for q in queries], chunksize=2)
    counts: Counter = Counter()
    examples: dict[str, list] = {}
    for qi, q in enumerate(queries):
        counts["queries"] += 1
        bad = [ti for ti in range(len(targets)) if rows[ti][qi] != str(rd[qi][ti])]
        hits = sum(
            1
            for ti in range(len(targets))
            if rd[qi][ti] or rows[ti][qi] not in ("0", "")
        )
        counts["hits"] += hits
        if bad:
            counts["differ"] += 1
            ti = bad[0]
            examples.setdefault("differ", []).append(
                f"{q} in {targets[ti]}: zchem {rows[ti][qi]} rdkit {rd[qi][ti]} ({len(bad)} molecules)"
            )
    report("tautomer", counts, examples, args.brief, args.show)


if __name__ == "__main__":
    sys.exit(main())
