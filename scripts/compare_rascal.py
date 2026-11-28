#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of `zchem rascal`, `zchem fraggle` and `zchem sublib`.

(a) RascalMCES. Pairs of similar molecules (Morgan Tanimoto 0.5 to 0.95)
    are run through RDKit's rdRascalMCES and `zchem rascal` with several
    option sets. Compared: bonds, atoms, Johnson similarity, number of
    fragments and largest fragment size (the particular MCES among equal
    ones may differ, but it is RDKit's own choice when the atom order is
    the same); with allBestMCESs the number of results and the multiset of
    their sizes. The SMARTS zchem writes must match both molecules (checked
    with RDKit). A pair either toolkit gives up on (RDKit's `timeout`,
    zchem's `--time-limit`) is counted as timeout and not compared. With
    shuffled SMILES, `zchem rascal --canonical` must give the same numbers
    as on the original SMILES.
(b) Fraggle: `GetFraggleSimilarity` against `zchem fraggle` on pairs.
    `fragment tie` is a different part of equal similarity, `fragment
    cage` one that is RDKit's (or a tied one) without the marks on the
    bridgeheads of an achiral cage, which zchem drops ("Cage bridgeheads"
    in docs/rdkit-differences.md); `fragment differs` must be 0.
(c) Substructure library: hits of `zchem sublib search` against a plain
    loop of RDKit substructure matches over the SMARTS collections of
    compare_substruct.py, for one thread and for all.
(d) Clustering: `RascalCluster` and `RascalButinaCluster` against `zchem
    rascal-cluster` (with and without --butina) on sets of molecules (one
    molecule, its nearest Morgan neighbours and a few unrelated ones). The
    clusters must be the same sets (the fuzzy method's last cluster, the
    molecules without a neighbour, compared on its own); their order and
    the order of their members are information, since RDKit leaves ties to
    std::sort. A set that differs is run again with the molecules in
    zchem's bond order: a different MCES among equal ones changes a pair's
    similarity once small fragments are dropped. `threads_differ` compares
    zchem's output on one thread and on all.

Usage:
    uv run scripts/compare_rascal.py FILE.smi [--part a|b|c|d|all] [--pairs N]
        [--cluster-sets N] [--cluster-size N] [--seed S] [--timeout SEC]
        [--zchem PATH] [--show N]
"""

from __future__ import annotations

import argparse
import random
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

from rdkit import Chem, DataStructs, RDConfig, RDLogger, rdBase
from rdkit.Chem import rdFingerprintGenerator, rdRascalMCES

from compare_rdkit import cage_variants

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53}


def read_smiles(path: Path) -> list[str]:
    out: list[str] = []
    with path.open() as fh:
        for line in fh:
            parts = line.split()
            if not parts or parts[0].lower() in {"smiles", "smi"}:
                continue
            out.append(parts[0])
    return out


def ordinary(mol, max_heavy: int = 50) -> bool:
    if mol is None or not 6 <= mol.GetNumHeavyAtoms() <= max_heavy:
        return False
    if len(Chem.GetMolFrags(mol)) != 1:
        return False
    return all(a.GetAtomicNum() in ORGANIC for a in mol.GetAtoms())


def make_pairs(
    smiles: list[str], n: int, rng: random.Random, lo: float = 0.5, hi: float = 0.95
) -> list[tuple[str, str]]:
    """Pairs of ordinary molecules with Morgan Tanimoto in lo to hi."""
    pool = rng.sample(smiles, min(len(smiles), 30000))
    mols, kept = [], []
    for smi in pool:
        m = Chem.MolFromSmiles(smi)
        if ordinary(m):
            mols.append(m)
            kept.append(smi)
        if len(mols) >= 6000:
            break
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fps = [gen.GetFingerprint(m) for m in mols]
    pairs: list[tuple[str, str]] = []
    order = list(range(len(mols)))
    rng.shuffle(order)
    for i in order:
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps)
        cands = [j for j, s in enumerate(sims) if j != i and lo <= s <= hi]
        if cands:
            pairs.append((kept[i], kept[rng.choice(cands)]))
        if len(pairs) >= n:
            break
    return pairs


# (name, RDKit attribute settings, zchem arguments)
OPTION_SETS: list[tuple[str, dict, list[str]]] = [
    ("default", {}, []),
    ("thr0.5", {"similarityThreshold": 0.5}, ["--threshold", "0.5"]),
    (
        "single_largest_frag",
        {"similarityThreshold": 0.5, "singleLargestFrag": True},
        ["--threshold", "0.5", "--single-largest-frag"],
    ),
    (
        "ring_matches_ring_only",
        {"similarityThreshold": 0.5, "ringMatchesRingOnly": True},
        ["--threshold", "0.5", "--ring-matches-ring-only"],
    ),
    (
        "complete_smallest_rings",
        {"similarityThreshold": 0.5, "completeSmallestRings": True},
        ["--threshold", "0.5", "--complete-smallest-rings"],
    ),
    (
        "no_complete_aromatic",
        {"similarityThreshold": 0.5, "completeAromaticRings": False},
        ["--threshold", "0.5", "--no-complete-aromatic-rings"],
    ),
    (
        "exact_connections",
        {"similarityThreshold": 0.5, "exactConnectionsMatch": True},
        ["--threshold", "0.5", "--exact-connections"],
    ),
    (
        "min_frag_size3",
        {"similarityThreshold": 0.5, "minFragSize": 3},
        ["--threshold", "0.5", "--min-frag-size", "3"],
    ),
    (
        "max_frag_sep2",
        {"similarityThreshold": 0.5, "maxFragSeparation": 2},
        ["--threshold", "0.5", "--max-frag-separation", "2"],
    ),
    (
        "all_best",
        {"similarityThreshold": 0.5, "allBestMCESs": True},
        ["--threshold", "0.5", "--all-best"],
    ),
    (
        "ignore_bond_orders",
        {"similarityThreshold": 0.5, "ignoreBondOrders": True},
        ["--threshold", "0.5", "--ignore-bond-orders"],
    ),
    (
        "atom_aromaticity",
        {"similarityThreshold": 0.5, "ignoreAtomAromaticity": False},
        ["--threshold", "0.5", "--atom-aromaticity"],
    ),
    (
        "equivalent_atoms",
        {"similarityThreshold": 0.5, "equivalentAtoms": "[F,Cl,Br,I] [N,O,S] [c,n]"},
        ["--threshold", "0.5", "--equivalent-atoms", "[F,Cl,Br,I] [N,O,S] [c,n]"],
    ),
    # RDKit's Python wrapper does not expose doEquivBondPruning: the pruned
    # search is compared with RDKit's full one, which must find MCESs of the
    # same number of bonds (another of the equal ones may be returned).
    (
        "equiv_bond_pruning",
        {"similarityThreshold": 0.5},
        ["--threshold", "0.5", "--equiv-bond-pruning"],
    ),
]


def zchem_rascal(zchem: str, pairs: list[tuple[str, str]], extra: list[str], limit: float):
    """Rows of `zchem rascal`: {pair index: [row dict, ...]}."""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "pairs.smi"
        path.write_text("".join(f"{a} {b}\n" for a, b in pairs))
        proc = subprocess.run(
            [
                zchem,
                "rascal",
                "--time-limit",
                str(limit),
                "--return-empty",
                *extra,
                str(path),
            ],
            capture_output=True,
            text=True,
        )
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem rascal failed ({proc.returncode}): {proc.stderr[:2000]}")
    rows: dict[int, list[dict]] = {}
    for line in proc.stdout.splitlines()[1:]:
        c = line.split("\t")
        i = int(c[0]) - 1
        if c[1] == "-":
            rows.setdefault(i, [])
            continue
        rows.setdefault(i, []).append(
            {
                "sim": float(c[2]),
                "bonds": int(c[3]),
                "atoms": int(c[4]),
                "frags": int(c[5]),
                "largest": int(c[6]),
                "tier1": None if c[7] == "-" else float(c[7]),
                "tier2": None if c[8] == "-" else float(c[8]),
                "timed_out": c[9] == "1",
                "smarts": c[10],
            }
        )
    return rows


def zchem_bond_order(mol):
    """The molecule with its bonds in the order zchem's SMILES reader numbers
    them: a ring-closure bond right after the atom that closes it, where
    RDKit numbers all of them after the chain bonds, and from the opening
    atom to the closing one, where RDKit starts it at the closing atom."""
    bonds = sorted(mol.GetBonds(), key=lambda b: max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
    rw = Chem.RWMol()
    for a in mol.GetAtoms():
        rw.AddAtom(Chem.Atom(a))
    for b in bonds:
        x, y = sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
        rw.AddBond(x, y, b.GetBondType())
        rw.GetBondBetweenAtoms(x, y).SetIsAromatic(b.GetIsAromatic())
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out


def rdkit_rascal(pair: tuple[str, str], attrs: dict, timeout: int, zorder: bool = False):
    m1, m2 = Chem.MolFromSmiles(pair[0]), Chem.MolFromSmiles(pair[1])
    if zorder:
        m1, m2 = zchem_bond_order(m1), zchem_bond_order(m2)
    opts = rdRascalMCES.RascalOptions()
    opts.timeout = timeout
    opts.returnEmptyMCES = True
    for k, v in attrs.items():
        setattr(opts, k, v)
    res = rdRascalMCES.FindMCES(m1, m2, opts)
    out = []
    for r in res:
        out.append(
            {
                "sim": r.similarity,
                "bonds": len(r.bondMatches()),
                "atoms": len(r.atomMatches()),
                "frags": r.numFragments,
                "largest": r.largestFragmentSize,
                "timed_out": r.timedOut,
            }
        )
    return out


def key(r: dict) -> tuple:
    return (r["bonds"], r["atoms"], r["frags"], r["largest"])


def part_a(args, smiles: list[str], rng: random.Random) -> int:
    pairs = make_pairs(smiles, args.pairs, rng)
    print(f"(a) RascalMCES: {len(pairs)} pairs", file=sys.stderr)
    bad = 0
    mols = [(Chem.MolFromSmiles(a), Chem.MolFromSmiles(b)) for a, b in pairs]
    for name, attrs, extra in OPTION_SETS:
        z = zchem_rascal(args.zchem, pairs, extra, args.timeout)
        stats: Counter[str] = Counter()
        examples: list[str] = []
        for i, pair in enumerate(pairs):
            r = rdkit_rascal(pair, attrs, args.timeout)
            zr = list(z.get(i, []))
            r_has = bool(r) and r[0]["bonds"] > 0
            z_has = bool(zr) and zr[0]["bonds"] > 0
            if any(x["timed_out"] for x in r):
                stats["rdkit timeout"] += 1
                continue
            if any(x["timed_out"] for x in zr):
                stats["zchem timeout"] += 1
                continue
            if not r_has and not z_has:
                stats["both none"] += 1
                continue
            if r_has != z_has:
                stats["only one found"] += 1
                examples.append(f"  {name} only-one rd={r_has} z={z_has} {pair[0]} {pair[1]}")
                continue
            if name == "all_best":
                rk = Counter(key(x) for x in r)
                zk = Counter(key(x) for x in zr)
                same = len(r) == len(zr) and {(k[0], k[1]) for k in rk} == {(k[0], k[1]) for k in zk}
                stats["compared"] += 1
                if not same:
                    stats["differ"] += 1
                    examples.append(
                        f"  {name} rd={sorted(rk)[:3]}({len(r)}) z={sorted(zk)[:3]}({len(zr)}) {pair[0]} {pair[1]}"
                    )
                    continue
            else:
                stats["compared"] += 1
                if name == "equiv_bond_pruning" and key(r[0]) != key(zr[0]) and r[0]["bonds"] == zr[0]["bonds"]:
                    stats["tie choice (pruning)"] += 1
                elif key(r[0]) != key(zr[0]) or abs(r[0]["sim"] - zr[0]["sim"]) > 2e-6:
                    # Same MCES size, another of the equal ones: the first
                    # found depends on the order of the bonds, and RDKit's
                    # SMILES reader numbers ring-closure bonds last.
                    r2 = rdkit_rascal(pair, attrs, args.timeout, zorder=True)
                    if r2 and r2[0]["timed_out"]:
                        stats["rdkit timeout"] += 1
                    elif r2 and key(r2[0]) == key(zr[0]) and abs(r2[0]["sim"] - zr[0]["sim"]) <= 2e-6:
                        stats["tie choice (RDKit agrees with zchem's bond order)"] += 1
                        if r[0]["bonds"] != zr[0]["bonds"]:
                            stats["  of which the bond count"] += 1
                    else:
                        stats["differ"] += 1
                        stats["differs even with zchem's bond order"] += 1
                        examples.append(
                            f"  {name} differs rd={key(r[0])} rd(zchem order)={key(r2[0]) if r2 else None} z={key(zr[0])} {pair[0]} {pair[1]}"
                        )
                    continue
            # The SMARTS must match both molecules.
            smarts = zr[0]["smarts"]
            q = Chem.MolFromSmarts(smarts)
            if q is None or not (mols[i][0].HasSubstructMatch(q) and mols[i][1].HasSubstructMatch(q)):
                stats["smarts"] += 1
                examples.append(f"  {name} smarts {smarts} {pair[0]} {pair[1]}")
        line = " ".join(f"{k}={v}" for k, v in sorted(stats.items()))
        print(f"{name:24s} {line}")
        for e in examples[: args.show]:
            print(e)
        bad += stats["differ"] + stats["only one found"] + stats["smarts"]

    # Order independence: shuffled SMILES with --canonical.
    shuffled = []
    for a, b in pairs:
        ma, mb = Chem.MolFromSmiles(a), Chem.MolFromSmiles(b)
        shuffled.append((Chem.MolToSmiles(ma, doRandom=True), Chem.MolToSmiles(mb, doRandom=True)))
    for name, _attrs, extra in OPTION_SETS:
        if name in {"all_best"}:
            continue
        base = zchem_rascal(args.zchem, pairs, extra + ["--canonical"], args.timeout)
        shuf = zchem_rascal(args.zchem, shuffled, extra + ["--canonical"], args.timeout)
        plain = zchem_rascal(args.zchem, shuffled, extra, args.timeout)
        orig = zchem_rascal(args.zchem, pairs, extra, args.timeout)
        dep = dep_plain = n = 0
        for i in range(len(pairs)):
            b, s = base.get(i, []), shuf.get(i, [])
            if any(x and x[0]["timed_out"] for x in (b, s, orig.get(i, []), plain.get(i, []))):
                continue
            n += 1
            kb = key(b[0]) if b and b[0]["bonds"] else None
            ks = key(s[0]) if s and s[0]["bonds"] else None
            if kb != ks:
                dep += 1
                if dep <= 3:
                    print(f"  order-dependent ({name}, --canonical): {pairs[i]} {kb} vs {shuffled[i]} {ks}")
            o, p = orig.get(i, []), plain.get(i, [])
            bo = o[0]["bonds"] if o else 0
            bp = p[0]["bonds"] if p else 0
            if bo != bp:
                dep_plain += 1
        print(
            f"shuffle {name:24s} compared={n} canonical_dependent={dep} bonds_dependent_without_canonical={dep_plain}"
        )
        bad += dep + dep_plain
    return bad


def canon_parts(text: str | None) -> tuple[str, ...]:
    """RDKit canonical SMILES of the dot-separated parts of a Fraggle part."""
    if not text or text == "-":
        return ()
    out = []
    for part in text.split("."):
        m = Chem.MolFromSmiles(part)
        out.append(Chem.MolToSmiles(m) if m is not None else part)
    return tuple(sorted(out))


def ties(pair, sim: float) -> set[str]:
    """Parts of the query whose own similarity equals `sim` (by RDKit)."""
    from rdkit.Chem.Fraggle import FraggleSim

    q, m = Chem.MolFromSmiles(pair[0]), Chem.MolFromSmiles(pair[1])
    qsmi = Chem.MolToSmiles(q, True)
    found = set()
    for frag in FraggleSim.generate_fraggle_fragmentation(q):
        _, fsim = FraggleSim.compute_fraggle_similarity_for_subs(m, q, qsmi, frag)
        if abs(fsim - sim) <= 1e-6:
            found.add(frag)
    return {canon_parts_key(f) for f in found}


def canon_parts_key(text: str) -> str:
    return ".".join(canon_parts(text))


def cage_keys(keys: set[str]) -> set[str]:
    """The parts without the marks on the bridgeheads of an achiral cage,
    which zchem drops ("Cage bridgeheads" in docs/rdkit-differences.md)."""
    out = set()
    for k in keys:
        m = Chem.MolFromSmiles(k) if k else None
        if m is not None:
            out.update(canon_parts_key(Chem.MolToSmiles(v)) for v in cage_variants(m))
    return out


def _fraggle_one(pair):
    from rdkit.Chem.Fraggle import FraggleSim

    try:
        q, m = Chem.MolFromSmiles(pair[0]), Chem.MolFromSmiles(pair[1])
        sim, frag = FraggleSim.GetFraggleSimilarity(q, m)
        return sim, frag
    except Exception as exc:  # RDKit raises for fragments it cannot read
        return None, str(exc)[:80]


def part_b(args, smiles: list[str], rng: random.Random) -> int:
    import multiprocessing

    pairs = make_pairs(smiles, args.fraggle_pairs, rng, 0.2, 0.9)
    print(f"(b) Fraggle: {len(pairs)} pairs", file=sys.stderr)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "pairs.smi"
        path.write_text("".join(f"{a} {b}\n" for a, b in pairs))
        proc = subprocess.run([args.zchem, "fraggle", str(path)], capture_output=True, text=True)
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem fraggle failed ({proc.returncode}): {proc.stderr[:2000]}")
    z: dict[int, tuple[float, str]] = {}
    for line in proc.stdout.splitlines()[1:]:
        c = line.split("\t")
        z[int(c[0]) - 1] = (float(c[1]), c[2])
    with multiprocessing.Pool() as pool:
        r = pool.map(_fraggle_one, pairs, chunksize=4)
    stats: Counter[str] = Counter()
    shown = 0
    for i, (pair, (rsim, rfrag)) in enumerate(zip(pairs, r)):
        if rsim is None:
            stats["rdkit raised"] += 1
            if i in z:
                stats["rdkit raised, zchem answered"] += 1
            continue
        if i not in z:
            stats["zchem failed, rdkit answered"] += 1
            continue
        zsim, zfrag = z[i]
        stats["compared"] += 1
        bad = None
        if abs(zsim - rsim) > 1e-6:
            bad = "similarity"
        elif (rfrag or "-") != zfrag and canon_parts(rfrag) != canon_parts(zfrag):
            # zchem's SMILES text is its own; a different part with the
            # same similarity is a tie between parts, resolved by the sort
            # order of the text.
            tied = ties(pair, zsim)
            if canon_parts_key(zfrag) in tied:
                bad = "fragment tie"
            elif canon_parts_key(zfrag) in cage_keys(tied | {canon_parts_key(rfrag)}) or any(
                canon_parts_key(zfrag) in ties((Chem.MolToSmiles(q), Chem.MolToSmiles(t)), zsim)
                for q in [Chem.MolFromSmiles(pair[0]), *cage_variants(Chem.MolFromSmiles(pair[0]))]
                for t in [Chem.MolFromSmiles(pair[1]), *cage_variants(Chem.MolFromSmiles(pair[1]))]
            ):
                # The same part with the marks on the bridgeheads of an
                # achiral cage removed, or a tie of the pair without them
                # (a cut through the cage leaves atoms that were
                # bridgeheads).
                bad = "fragment cage"
            else:
                bad = "fragment"
        if bad:
            stats[bad + " differs"] += 1
            if shown < args.show:
                shown += 1
                print(f"  {bad}: rd={rsim:.6f} {rfrag} z={zsim:.6f} {zfrag} {pair[0]} {pair[1]}")
    # Order independence: the same pairs written in a random atom order.
    shuffled = [
        (Chem.MolToSmiles(Chem.MolFromSmiles(a), doRandom=True), Chem.MolToSmiles(Chem.MolFromSmiles(b), doRandom=True))
        for a, b in pairs
    ]
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "pairs.smi"
        path.write_text("".join(f"{a} {b}\n" for a, b in shuffled))
        proc = subprocess.run([args.zchem, "fraggle", str(path)], capture_output=True, text=True)
    zs: dict[int, tuple[float, str]] = {}
    for line in proc.stdout.splitlines()[1:]:
        c = line.split("\t")
        zs[int(c[0]) - 1] = (float(c[1]), c[2])
    for i in z:
        stats["shuffled compared"] += 1
        if i not in zs or abs(zs[i][0] - z[i][0]) > 1e-9 or zs[i][1] != z[i][1]:
            stats["order dependent"] += 1
    print("fraggle " + " ".join(f"{k}={v}" for k, v in sorted(stats.items())))
    return (
        stats["similarity differs"]
        + stats["fragment differs"]
        + stats["zchem failed, rdkit answered"]
        + stats["order dependent"]
    )


def part_c(args, smiles: list[str], rng: random.Random) -> int:
    """`zchem sublib search` against a plain loop of `zchem match`."""
    import concurrent.futures

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from compare_substruct import load_patterns, run_zchem

    pool_smiles = rng.sample(smiles, min(len(smiles), args.library_mols * 3))
    mols = [smi for smi in pool_smiles if ordinary(Chem.MolFromSmiles(smi))][: args.library_mols]
    patterns = [p[2] for p in load_patterns(Path(RDConfig.RDDataDir), None)]
    print(f"(c) substructure library: {len(patterns)} patterns x {len(mols)} molecules", file=sys.stderr)
    ok, rows = run_zchem(args.zchem, patterns, mols, ["--max-matches", "1"])
    stats: Counter[str] = Counter()
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "mols.smi"
        src.write_text("".join(f"{smi} {i}\n" for i, smi in enumerate(mols)))
        libs = {}
        for holder in ("binary", "smiles"):
            lib = Path(tmp) / f"{holder}.zsl"
            proc = subprocess.run(
                [args.zchem, "sublib", "build", "--holder", holder, str(src), "-o", str(lib)],
                capture_output=True,
                text=True,
            )
            if proc.returncode not in (0, 2):
                sys.exit(f"sublib build failed: {proc.stderr[:1000]}")
            libs[holder] = lib

        def search(job):
            lib, pattern, threads = job
            proc = subprocess.run(
                [args.zchem, "sublib", "search", str(lib), "--smarts", pattern, "--threads", str(threads)],
                capture_output=True,
                text=True,
            )
            if proc.returncode != 0:
                return None
            lines = proc.stdout.splitlines()[1:]
            return [int(x.split("\t")[1]) for x in lines]

        jobs = []
        for k, pattern in enumerate(patterns):
            if not ok[k]:
                stats["pattern rejected"] += 1
                continue
            plain = [i for i, row in enumerate(rows) if row is not None and row[k]]
            for holder, lib in libs.items():
                for threads in (1, 0):
                    jobs.append((plain, holder, threads, (lib, pattern, threads), k))
        with concurrent.futures.ThreadPoolExecutor(8) as ex:
            results = list(ex.map(lambda j: search(j[3]), jobs))
        shown = 0
        for (plain, holder, threads, _, k), got in zip(jobs, results):
            stats[f"searches ({holder}, threads={threads or 'all'})"] += 1
            if got is None:
                stats["search failed"] += 1
            elif got != plain:
                stats["hits differ"] += 1
                if shown < args.show:
                    shown += 1
                    print(f"  {holder} threads={threads} {patterns[k]}: lib={len(got)} plain={len(plain)}")
            else:
                stats["hits equal"] += 1
                if got == sorted(got):
                    stats["ascending"] += 1
    print("sublib " + " ".join(f"{k}={v}" for k, v in sorted(stats.items())))
    return stats["hits differ"] + stats["search failed"]


def make_cluster_sets(smiles: list[str], n_sets: int, size: int, rng: random.Random) -> list[list[str]]:
    """Sets of molecules with structure to cluster: a random molecule, its
    nearest Morgan neighbours, and a few unrelated molecules."""
    pool = rng.sample(smiles, min(len(smiles), 30000))
    mols, kept = [], []
    for smi in pool:
        m = Chem.MolFromSmiles(smi)
        if ordinary(m, max_heavy=35):
            mols.append(m)
            kept.append(smi)
        if len(mols) >= 8000:
            break
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fps = [gen.GetFingerprint(m) for m in mols]
    sets = []
    tries = 0
    while len(sets) < n_sets and tries < 50 * n_sets:
        tries += 1
        i = rng.randrange(len(mols))
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps)
        near = sorted((j for j, s in enumerate(sims) if j != i and s >= 0.35), key=lambda j: -sims[j])
        near = near[: size - 1 - size // 8]
        if len(near) < size // 3:
            continue
        chosen = [i, *near]
        chosen += rng.sample(range(len(mols)), size - len(chosen))
        rng.shuffle(chosen)
        sets.append([kept[j] for j in chosen])
    return sets


def zchem_clusters(zchem: str, smis: list[str], extra: list[str], limit: float) -> list[list[int]]:
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "set.smi"
        path.write_text("".join(f"{s}\n" for s in smis))
        proc = subprocess.run(
            [zchem, "rascal-cluster", "--time-limit", str(limit), *extra, str(path)],
            capture_output=True,
            text=True,
        )
    if proc.returncode != 0:
        sys.exit(f"zchem rascal-cluster failed ({proc.returncode}): {proc.stderr[:2000]}")
    return [[int(x) - 1 for x in line.split()] for line in proc.stdout.split("\n")[:-1]]


def same_clusters(rd: list[list[int]], z: list[list[int]], fuzzy: bool) -> bool:
    """The same clusters as sets; the fuzzy method's last cluster (the
    molecules without a neighbour) must be the last one."""
    if fuzzy:
        if not rd or not z or sorted(rd[-1]) != sorted(z[-1]):
            return False
        rd, z = rd[:-1], z[:-1]
    return Counter(frozenset(c) for c in rd) == Counter(frozenset(c) for c in z)


def part_d(args, smiles: list[str], rng: random.Random) -> int:
    """RascalCluster and RascalButinaCluster against `zchem rascal-cluster`.
    Clusters are compared as sets of members; the order of the clusters and
    of their members is reported as information (RDKit's std::sort leaves
    ties in an order of its own)."""
    sets = make_cluster_sets(smiles, args.cluster_sets, args.cluster_size, rng)
    print(f"(d) RascalCluster: {len(sets)} sets of {args.cluster_size} molecules", file=sys.stderr)
    bad = 0
    copts = rdRascalMCES.RascalClusterOptions()
    copts.numThreads = -1
    for name, extra in (("cluster", []), ("butina", ["--butina"])):
        stats: Counter[str] = Counter()
        examples: list[str] = []
        run = rdRascalMCES.RascalCluster if name == "cluster" else rdRascalMCES.RascalButinaCluster
        fuzzy = name == "cluster"
        for smis in sets:
            mols = [Chem.MolFromSmiles(s) for s in smis]
            rd = [list(c) for c in run(mols, copts)]
            z = zchem_clusters(args.zchem, smis, extra, args.timeout * 6)
            zt = zchem_clusters(args.zchem, smis, [*extra, "--threads", "0"], args.timeout * 6)
            stats["sets"] += 1
            stats["clusters"] += len(rd)
            if zt != z:
                stats["threads_differ"] += 1
            if not same_clusters(rd, z, fuzzy):
                # The MCES of a pair, and with it its similarity once small
                # fragments are dropped, can be another of several equal
                # ones: RDKit's search order follows the bond order (see
                # part a). With zchem's bond order RDKit must agree.
                rdz = [list(c) for c in run([zchem_bond_order(m) for m in mols], copts)]
                if same_clusters(rdz, z, fuzzy):
                    stats["MCES tie choice (RDKit agrees with zchem's bond order)"] += 1
                    continue
                stats["differ"] += 1
                examples.append(f"  {name} rd={rd} rd(zchem order)={rdz} z={z} {' '.join(smis)}")
                continue
            if rd != z:
                stats["order (info)"] += 1
        line = " ".join(f"{k}={v}" for k, v in sorted(stats.items()))
        print(f"{name:24s} {line}")
        for e in examples[: args.show]:
            print(e)
        bad += stats["differ"] + stats["threads_differ"]
    return bad


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--part", default="all", choices=["a", "b", "c", "d", "all"])
    ap.add_argument("--cluster-sets", type=int, default=20)
    ap.add_argument("--cluster-size", type=int, default=30)
    ap.add_argument("--pairs", type=int, default=300)
    ap.add_argument("--fraggle-pairs", type=int, default=2000)
    ap.add_argument("--library-mols", type=int, default=3000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--timeout", type=int, default=10, help="seconds per pair, both toolkits")
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--show", type=int, default=8)
    args = ap.parse_args()
    rng = random.Random(args.seed)
    smiles = read_smiles(args.file)
    print(f"RDKit {rdBase.rdkitVersion}", file=sys.stderr)
    bad = 0
    if args.part in ("a", "all"):
        bad += part_a(args, smiles, rng)
    if args.part in ("b", "all"):
        bad += part_b(args, smiles, rng)
    if args.part in ("c", "all"):
        bad += part_c(args, smiles, rng)
    if args.part in ("d", "all"):
        bad += part_d(args, smiles, rng)
    print(f"total problems: {bad}")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
