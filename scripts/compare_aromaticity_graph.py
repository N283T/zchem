#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit", "numpy"]
# ///
"""Differential test of `zchem aromaticity` and `zchem graph` against RDKit.

Ordinary organic molecules only (no metals, at most --max-heavy heavy atoms)
are taken from a SMILES file. zchem reads the same SMILES in the same atom
order as RDKit, so atom and bond indices correspond.

a) Aromaticity models. For every model (simple, mdl, mmff94, rdkit) the set of
   aromatic atoms and aromatic bonds after
   `Kekulize(m, clearAromaticFlags=True); SetAromaticity(m, model)` is compared
   with `zchem aromaticity --model M --flags`. A difference is classed as
   `ring_set` when RDKit's symmetrized SSSR and zchem's relevant cycles are
   not the same set of rings for that molecule (cages and macrocycles: a known
   difference), and `other` otherwise.
b) Graph utilities: topological and bond-order distance matrices, 3D distance
   matrices of an RDKit-embedded conformer, shortest paths (same length,
   valid path), `FindAllPathsOfLengthN` and `FindAllSubgraphsOfLengthN` as
   sets of bond sets, the number of `FindUniqueSubgraphsOfLengthN`, and
   `FindAtomEnvironmentOfRadiusN`.
c) Symmetry: the partition of the atoms by `CanonicalRankAtoms(breakTies=False)`
   against zchem's symmetry classes (the toolkits' refinements can differ in
   power: counted, with examples), and the number of automorphisms against
   `len(GetSubstructMatches(m, m, uniquify=False, maxMatches=cap))`.

    uv run scripts/compare_aromaticity_graph.py work/ccd_openeye.smi
"""

import argparse
import multiprocessing
import os
import random
import subprocess
import sys
import tempfile
from collections import Counter

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53}
MODELS = {
    "simple": Chem.AromaticityModel.AROMATICITY_SIMPLE,
    "mdl": Chem.AromaticityModel.AROMATICITY_MDL,
    "mmff94": Chem.AromaticityModel.AROMATICITY_MMFF94,
    "rdkit": Chem.AromaticityModel.AROMATICITY_RDKIT,
}
AUT_CAP = 5000


def load(path, max_heavy, sample, seed):
    mols = []
    with open(path) as f:
        for line in f:
            parts = line.split()
            if not parts:
                continue
            m = Chem.MolFromSmiles(parts[0])
            if m is None or m.GetNumAtoms() == 0 or m.GetNumAtoms() > max_heavy:
                continue
            if any(a.GetAtomicNum() not in ORGANIC for a in m.GetAtoms()):
                continue
            mols.append((parts[0], m))
    if sample and len(mols) > sample:
        random.Random(seed).shuffle(mols)
        mols = sorted(mols[:sample], key=lambda t: t[0])
    return mols


def run(zchem, args, text):
    p = subprocess.run([zchem] + args, input=text, capture_output=True, text=True)
    if p.returncode not in (0, 2):
        sys.exit(f"zchem {' '.join(args)} failed: {p.stderr[:500]}")
    return p.stdout.splitlines(), p.stderr


def smi_text(mols):
    return "".join(f"{s} {i}\n" for i, (s, _) in enumerate(mols))


def by_name(lines):
    out = {}
    for ln in lines:
        f = ln.split("\t")
        out[int(f[0])] = f[1:]
    return out


def ring_sets(rows):
    """zchem rings output: relevant cycles per molecule as sets of atom sets."""
    out = {}
    for i, f in by_name(rows).items():
        rings = set()
        if len(f) > 1 and f[1]:
            for r in f[1].split(";"):
                rings.add(frozenset(int(x) for x in r.split(":")[0].split(",")))
        out[i] = rings
    return out


def part(classes):
    groups = {}
    for i, c in enumerate(classes):
        groups.setdefault(c, []).append(i)
    return frozenset(frozenset(g) for g in groups.values())


def _variants_worker(smi, model, limit, queue):
    out = set()
    m = Chem.MolFromSmiles(smi)
    try:
        sup = Chem.ResonanceMolSupplier(m, Chem.KEKULE_ALL, limit)
        for rm in sup:
            if rm is None:
                continue
            rm = Chem.Mol(rm)
            Chem.Kekulize(rm, clearAromaticFlags=True)
            Chem.SetAromaticity(rm, model)
            out.add(frozenset(a.GetIdx() for a in rm.GetAtoms() if a.GetIsAromatic()))
    except Exception:
        pass
    queue.put(out)


def kekule_variants(smi, model, limit=200, timeout=8):
    """The aromatic atom sets RDKit gets for `model` from every Kekule
    structure of the molecule (the toolkits may pick different ones and MMFF's
    rule reads the double bonds as drawn). Enumerating them can take very long
    for large ring systems, so it runs in a child process that is given up on
    after `timeout` seconds (empty result)."""
    ctx = multiprocessing.get_context("fork")
    queue = ctx.Queue()
    proc = ctx.Process(target=_variants_worker, args=(smi, model, limit, queue))
    proc.start()
    try:
        return queue.get(timeout=timeout)
    except Exception:
        return set()
    finally:
        proc.kill()
        proc.join()


def zchem_variants(zchem, name, m, tries=24):
    """The aromatic atom sets zchem gets for the same molecule written with
    shuffled atom orders (its Kekule structure follows the atom order), in the
    numbering of `m`. If RDKit's own set is among them, the two toolkits
    differ only in which Kekule structure they happened to pick."""
    rng = random.Random(11)
    n = m.GetNumAtoms()
    orders, lines = [], []
    for _ in range(tries):
        perm = list(range(n))
        rng.shuffle(perm)
        mm = Chem.RenumberAtoms(m, perm)  # new atom i is old atom perm[i]
        smi = Chem.MolToSmiles(mm, canonical=False, isomericSmiles=False)
        written = list(mm.GetPropsAsDict(True, True)["_smilesAtomOutputOrder"])
        orders.append([perm[a] for a in written])  # position in the string -> old atom
        lines.append(f"{smi} {len(lines)}\n")
    rows, _ = run(zchem, ["aromaticity", "--model", name, "--flags"], "".join(lines))
    out = set()
    for k, f in by_name(rows).items():
        if f[0] == "-":
            out.add(frozenset())
        else:
            out.add(frozenset(orders[k][int(x)] for x in f[0].split(",")))
    return out


def kekule_dependent(m, model, tries=24):
    """Does RDKit's own result for `model` change with the atom order (and so
    with the Kekule structure it happens to find)? Results are compared in the
    numbering of `m`."""
    seen = set()
    rng = random.Random(7)
    n = m.GetNumAtoms()
    for _ in range(tries):
        order = list(range(n))
        rng.shuffle(order)
        mm = Chem.RenumberAtoms(m, order)  # new atom i is old atom order[i]
        try:
            Chem.Kekulize(mm, clearAromaticFlags=True)
            Chem.SetAromaticity(mm, model)
        except Exception:
            continue
        seen.add(
            frozenset(order[a.GetIdx()] for a in mm.GetAtoms() if a.GetIsAromatic())
        )
        if len(seen) > 1:
            return True
    return False


def check_aromaticity(zchem, mols, text, rings_z, report):
    print("\n== a) aromaticity models")
    n_ring_set = sum(
        1
        for i, (_, m) in enumerate(mols)
        if {frozenset(r) for r in m.GetRingInfo().AtomRings()} != rings_z.get(i, set())
    )
    print(
        f"molecules whose RDKit SSSR differs from zchem's relevant cycles: {n_ring_set}"
    )
    report["ring_set_differs"] = n_ring_set
    for name, model in MODELS.items():
        rows, err = run(zchem, ["aromaticity", "--model", name, "--flags"], text)
        z = by_name(rows)
        c = Counter()
        examples = {}
        for i, (smi, m) in enumerate(mols):
            if i not in z:
                c["zchem_failed"] += 1
                examples.setdefault("zchem_failed", []).append(smi)
                continue
            mm = Chem.Mol(m)
            try:
                Chem.Kekulize(mm, clearAromaticFlags=True)
                Chem.SetAromaticity(mm, model)
            except Exception:
                c["rdkit_failed"] += 1
                continue
            ra = {a.GetIdx() for a in mm.GetAtoms() if a.GetIsAromatic()}
            rb = {
                tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())))
                for b in mm.GetBonds()
                if b.GetIsAromatic()
            }
            fa, fb = z[i]
            za = set() if fa == "-" else {int(x) for x in fa.split(",")}
            zb = (
                set()
                if fb == "-"
                else {tuple(int(y) for y in x.split("-")) for x in fb.split(",")}
            )
            if ra == za and rb == zb:
                c["equal"] += 1
                continue
            rd_rings = {frozenset(r) for r in m.GetRingInfo().AtomRings()}
            if rd_rings != rings_z.get(i, set()):
                kind = "ring_set"
            elif ra in zchem_variants(zchem, name, m):
                kind = "zchem_kekule_dependent"
            elif za in kekule_variants(smi, model):
                kind = "other_kekule_structure"
            elif kekule_dependent(m, model):
                kind = "kekule_dependent"
            else:
                kind = "other"
            c[kind] += 1
            examples.setdefault(kind, []).append((smi, sorted(ra ^ za)))
        total = sum(c.values())
        print(
            f"{name:7s} n={total} " + " ".join(f"{k}={v}" for k, v in sorted(c.items()))
        )
        for kind, ex in examples.items():
            if kind != "other":
                continue
            for e in ex[:4]:
                print(f"    {kind}: {e}")
        report[f"arom_{name}"] = c


def floats(s):
    return np.array([float(x) for x in s.split()])


def check_distances(zchem, mols, text, report):
    print("\n== b) distance matrices")
    for label, extra, kw in (
        ("topological", [], {}),
        ("bond_order", ["--bond-order"], {"useBO": True}),
    ):
        rows, _ = run(zchem, ["graph", "distances"] + extra, text)
        z = by_name(rows)
        bad = 0
        for i, (smi, m) in enumerate(mols):
            n = m.GetNumAtoms()
            f = z.get(i)
            rd = Chem.GetDistanceMatrix(m, **kw)
            if f is None or int(f[0]) != n:
                bad += 1
                continue
            zd = floats(f[1]).reshape(n, n)
            if not np.allclose(rd, zd, rtol=1e-9, atol=1e-6):
                bad += 1
                if bad <= 3:
                    print(f"    {label} differs: {smi}")
        print(f"{label:12s} n={len(mols)} mismatch={bad}")
        report[f"dist_{label}"] = bad


def check_3d(zchem, mols, count, seed, report):
    sub = mols[:count]
    ok = []
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "conf.sdf")
        w = Chem.SDWriter(path)
        for i, (smi, m) in enumerate(mols):
            if len(ok) >= count:
                break
            mh = Chem.AddHs(m)
            if AllChem.EmbedMolecule(mh, randomSeed=seed) != 0:
                continue
            mh = Chem.RemoveHs(mh)
            mh.SetProp("_Name", str(len(ok)))
            w.write(mh)
            ok.append(mh)
        w.close()
        rows, err = run(zchem, ["graph", "distances", "--3d", path], "")
    z = by_name(rows)
    bad = 0
    for i, mh in enumerate(ok):
        n = mh.GetNumAtoms()
        f = z.get(i)
        if f is None or int(f[0]) != n:
            bad += 1
            continue
        rd = Chem.Get3DDistanceMatrix(mh)
        zd = floats(f[1]).reshape(n, n)
        if not np.allclose(rd, zd, atol=2e-3):
            bad += 1
    print(f"3d           n={len(ok)} mismatch={bad}")
    report["dist_3d"] = bad


def check_shortest(zchem, mols, text, report):
    print("\n== b) shortest paths")
    rows, _ = run(zchem, ["graph", "paths", "--mode", "shortest"], text)
    z = by_name(rows)
    bad = n_paths = 0
    for i, (smi, m) in enumerate(mols):
        f = z.get(i)
        if f is None:
            bad += 1
            continue
        for item in f[1].split(";") if len(f) > 1 and f[1] else []:
            pair, _, atoms = item.partition(":")
            a, b = (int(x) for x in pair.split("-"))
            zp = [int(x) for x in atoms.split(",")] if atoms else []
            rp = list(Chem.GetShortestPath(m, a, b))
            n_paths += 1
            valid = len(set(zp)) == len(zp) and all(
                m.GetBondBetweenAtoms(x, y) is not None for x, y in zip(zp, zp[1:])
            )
            if zp:
                valid = valid and zp[0] == a and zp[-1] == b
            if len(zp) != len(rp) or not valid:
                bad += 1
    print(f"shortest     paths={n_paths} mismatch={bad}")
    report["shortest"] = bad


def pair(text):
    a, b = text.split("-")
    return (int(a), int(b))


def bondsets(field):
    """zchem path list (bonds as A-B) to a list of frozensets of atom pairs."""
    out = []
    if field:
        for p in field.split(";"):
            out.append(frozenset(pair(x) for x in p.split(",")))
    return out


def rd_pairs(m, bonds):
    """RDKit bond indices to a frozenset of atom pairs."""
    out = []
    for i in bonds:
        b = m.GetBondWithIdx(i)
        out.append(tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))))
    return frozenset(out)


def check_paths(zchem, mols, text, lengths, sub_lengths, report):
    print("\n== b) paths, subgraphs, environments")
    for n in lengths:
        rows, _ = run(
            zchem, ["graph", "paths", "--bond-atoms", "--length", str(n)], text
        )
        z = by_name(rows)
        bad = 0
        for i, (smi, m) in enumerate(mols):
            f = z.get(i)
            rd = {
                rd_pairs(m, p)
                for p in Chem.FindAllPathsOfLengthN(m, n, useBonds=True, useHs=False)
            }
            zs = set(bondsets(f[1])) if f and len(f) > 1 else set()
            if f is None or int(f[0]) != len(zs) or rd != zs:
                bad += 1
                if bad <= 2:
                    print(
                        f"    paths N={n} differ: {smi} rdkit={len(rd)} zchem={len(zs)}"
                    )
        print(f"paths N={n}    n={len(mols)} mismatch={bad}")
        report[f"paths_{n}"] = bad
    small = [(s, m) for s, m in mols if m.GetNumAtoms() <= 30]
    small_text = smi_text(small)
    for n in sub_lengths:
        rows, _ = run(
            zchem,
            [
                "graph",
                "paths",
                "--bond-atoms",
                "--mode",
                "subgraphs",
                "--length",
                str(n),
            ],
            small_text,
        )
        z = by_name(rows)
        urows, _ = run(
            zchem,
            ["graph", "paths", "--mode", "unique", "--length", str(n)],
            small_text,
        )
        uz = by_name(urows)
        bad = ubad = 0
        for i, (smi, m) in enumerate(small):
            f = z.get(i)
            rd = {
                rd_pairs(m, p)
                for p in Chem.FindAllSubgraphsOfLengthN(m, n, useHs=False)
            }
            zs = set(bondsets(f[1])) if f and len(f) > 1 else set()
            if f is None or int(f[0]) != len(zs) or rd != zs:
                bad += 1
                if bad <= 2:
                    print(
                        f"    subgraphs N={n} differ: {smi} rdkit={len(rd)} zchem={len(zs)}"
                    )
            ru = len(Chem.FindUniqueSubgraphsOfLengthN(m, n, useHs=False, useBO=True))
            if int(uz[i][0]) != ru:
                ubad += 1
        print(
            f"subgraphs N={n} n={len(small)} mismatch={bad}   unique-count mismatch={ubad}"
        )
        report[f"subgraphs_{n}"] = bad
        report[f"unique_{n}"] = ubad
    for r in (1, 2, 3):
        rows, _ = run(
            zchem,
            ["graph", "paths", "--bond-atoms", "--mode", "env", "--radius", str(r)],
            small_text,
        )
        z = by_name(rows)
        bad = 0
        for i, (smi, m) in enumerate(small):
            envs = {}
            for item in z[i][1].split(";"):
                a, _, bs = item.partition(":")
                envs[int(a)] = (
                    frozenset(pair(x) for x in bs.split(",")) if bs else frozenset()
                )
            for a in range(m.GetNumAtoms()):
                rd = rd_pairs(m, Chem.FindAtomEnvironmentOfRadiusN(m, r, a))
                if rd != envs.get(a):
                    bad += 1
                    break
        print(f"env radius={r} n={len(small)} mismatch={bad}")
        report[f"env_{r}"] = bad


def check_symmetry(zchem, mols, text, report):
    print("\n== c) symmetry classes and automorphisms")
    rows, _ = run(zchem, ["graph", "symmetry"], text)
    z = by_name(rows)
    same = coarser = finer = other = 0
    examples = []
    for i, (smi, m) in enumerate(mols):
        zc = [int(x) for x in z[i][0].split()]
        rc = list(Chem.CanonicalRankAtoms(m, breakTies=False))
        pz, pr = part(zc), part(rc)
        if pz == pr:
            same += 1
        else:
            # zchem finer: every zchem class lies inside an RDKit class.
            z_in_r = all(any(g <= h for h in pr) for g in pz)
            r_in_z = all(any(h <= g for g in pz) for h in pr)
            if z_in_r:
                finer += 1
            elif r_in_z:
                coarser += 1
            else:
                other += 1
            if len(examples) < 5:
                examples.append(smi)
    print(
        f"classes      n={len(mols)} same={same} zchem_finer={finer} zchem_coarser={coarser} crossing={other}"
    )
    for e in examples:
        print(f"    differs: {e}")
    report["sym_same"] = same
    report["sym_other"] = finer + coarser + other

    rows, _ = run(zchem, ["graph", "automorphisms", "--max", str(AUT_CAP)], text)
    z = by_name(rows)
    equal = differ = skipped = 0
    orbit_bad = 0
    shown = 0
    for i, (smi, m) in enumerate(mols):
        count, complete = z[i][0], z[i][1]
        rd = len(m.GetSubstructMatches(m, uniquify=False, maxMatches=AUT_CAP))
        if rd >= AUT_CAP or complete == "0":
            skipped += 1
        elif rd == int(count):
            equal += 1
        else:
            differ += 1
            if shown < 5:
                shown += 1
                print(f"    automorphisms differ: {smi} rdkit={rd} zchem={count}")
    print(
        f"automorphisms n={len(mols)} equal={equal} differ={differ} skipped(cap)={skipped}"
    )
    report["aut_differ"] = differ

    # Orbits refine the classes (a consistency check of zchem against itself).
    srows, _ = run(zchem, ["graph", "symmetry", "--no-stereo"], text)
    sz = by_name(srows)
    for i, (smi, m) in enumerate(mols):
        if z[i][1] == "0":
            continue
        orbit = [int(x) for x in z[i][2].split()]
        cls = [int(x) for x in sz[i][0].split()]
        for a, o in enumerate(orbit):
            if cls[a] != cls[o]:
                orbit_bad += 1
                break
    print(
        f"orbits       merging atoms of different classes (hydrogen counts, as in a mol-as-query match): {orbit_bad}"
    )
    report["orbit_bad"] = orbit_bad


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("smiles")
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--max-heavy", type=int, default=60)
    ap.add_argument("--sample", type=int, default=8000, help="molecules (0 for all)")
    ap.add_argument(
        "--graph-sample",
        type=int,
        default=1500,
        help="molecules for the path and 3D parts",
    )
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--only", default="", help="comma list of a,b,c to run")
    args = ap.parse_args()
    parts = set(args.only.split(",")) if args.only else {"a", "b", "c"}

    mols = load(args.smiles, args.max_heavy, args.sample, args.seed)
    text = smi_text(mols)
    print(f"{len(mols)} molecules")
    report = {}
    if "a" in parts:
        rows, _ = run(args.zchem, ["graph", "rings"], text)
        check_aromaticity(args.zchem, mols, text, ring_sets(rows), report)
    gmols = (
        mols
        if len(mols) <= args.graph_sample
        else random.Random(args.seed).sample(mols, args.graph_sample)
    )
    gmols = sorted(gmols, key=lambda t: t[0])
    gtext = smi_text(gmols)
    if "b" in parts:
        check_distances(args.zchem, mols, text, report)
        check_3d(args.zchem, gmols, 300, args.seed, report)
        check_shortest(args.zchem, gmols, gtext, report)
        check_paths(args.zchem, gmols, gtext, [2, 3, 4, 5, 6], [2, 3, 4, 5], report)
    if "c" in parts:
        check_symmetry(args.zchem, mols, text, report)
    print(
        "\nsummary",
        {k: (dict(v) if isinstance(v, Counter) else v) for k, v in report.items()},
    )


if __name__ == "__main__":
    main()
