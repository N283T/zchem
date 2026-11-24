#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit==2025.9.1", "scaffoldgraph", "numpy"]
# ///
"""Differential tests of `zchem scaffold-tree`, `zchem ifg` and `zchem rings`.

  tree    the chain of scaffolds of every molecule (RDKit canonical SMILES per
          level) against ScaffoldGraph's `tree_frags_from_mol`, and the
          order independence of zchem's chain on randomized SMILES;
  ifg     functional groups against RDKit's `Contrib/IFG/ifg.py` (atom sets
          and the `atoms` and `type` strings);
  rings   ring systems (atoms, rings, largest ring, kind, aromaticity)
          against RDKit's SSSR;
  pucker  Cremer-Pople parameters of zchem against an independent numpy
          implementation of the paper's formulas on RDKit-embedded
          conformers, and constructed rings with known answers.

RDKit is pinned to 2025.9.1 because ScaffoldGraph calls `MurckoDecompose`,
which raises in 2026.09.2 (see scripts/compare_scaffold.py). If
`scaffoldgraph` cannot be installed, put a clone on PYTHONPATH.

Only ordinary organic molecules are used (H, B, C, N, O, F, Si, P, S, Cl, Se,
Br, I; 3 to 60 heavy atoms).

Usage:
    uv run scripts/compare_scaffold_tree.py [tree|ifg|rings|pucker|all] FILE.smi
        [--limit N] [--sample N] [--seed S] [--zchem PATH] [--out DIR]
"""

from __future__ import annotations

import argparse
import math
import random
import subprocess
import sys
import tempfile
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53}
ROOT = Path(__file__).resolve().parent.parent


def read_smiles(
    path: Path, limit: int | None, sample: int | None, seed: int
) -> list[str]:
    """Ordinary organic molecules RDKit reads, as SMILES strings."""
    out: list[str] = []
    with path.open() as fh:
        for line in fh:
            parts = line.split()
            if not parts or parts[0].lower() in {"smiles", "smi"}:
                continue
            out.append(parts[0])
    if limit:
        out = out[:limit]
    keep = []
    for s in out:
        m = Chem.MolFromSmiles(s)
        if m is None or not 3 <= m.GetNumHeavyAtoms() <= 60:
            continue
        if any(a.GetAtomicNum() not in ORGANIC for a in m.GetAtoms()):
            continue
        keep.append(s)
    if sample and sample < len(keep):
        keep = random.Random(seed).sample(keep, sample)
    return keep


def run_zchem(zchem: str, args: list[str], text: str) -> str:
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        fh.write(text)
        name = fh.name
    try:
        p = subprocess.run([zchem, *args, name], capture_output=True, text=True)
    finally:
        Path(name).unlink()
    return p.stdout


def canon(smiles: str) -> str | None:
    m = Chem.MolFromSmiles(smiles)
    return Chem.MolToSmiles(m) if m is not None else None


# ---------------------------------------------------------------------------
# scaffold tree


_ORIG12: dict = {}


def patch_rule12() -> None:
    """ScaffoldGraph's rule 12 calls `collect_linker_atoms` on the child
    scaffold itself, whose `correct_atom_props` then gives ring atoms of the
    child (the very molecule that is output) an explicit hydrogen: an
    N-substituted `n` becomes `[nH]` with three neighbours. Undo that side
    effect so the chain can be compared."""
    from scaffoldgraph.prioritization import original_rules

    orig = _ORIG12.setdefault("condition", original_rules.OriginalRule12.condition)

    def condition(self, child, parent):
        atoms = [
            (a.GetNumExplicitHs(), a.GetNoImplicit(), a.GetChiralTag())
            for a in child.mol.GetAtoms()
        ]
        try:
            return orig(self, child, parent)
        finally:
            for a, (h, ni, ct) in zip(child.mol.GetAtoms(), atoms):
                a.SetNumExplicitHs(h)
                a.SetNoImplicit(ni)
                a.SetChiralTag(ct)

    original_rules.OriginalRule12.condition = condition


def unpatch_rule12() -> None:
    from scaffoldgraph.prioritization import original_rules

    if "condition" in _ORIG12:
        original_rules.OriginalRule12.condition = _ORIG12["condition"]


def sg_chain(smiles: str, patch: bool = True):
    from scaffoldgraph.tree import tree_frags_from_mol

    if patch:
        patch_rule12()
    else:
        unpatch_rule12()

    m = Chem.MolFromSmiles(smiles)
    try:
        mols = tree_frags_from_mol(m)
    except Exception as exc:  # noqa: BLE001
        return None, repr(exc)
    chain, rules = [], []
    for i, x in enumerate(mols):
        s = Chem.MolToSmiles(x)
        if not s:
            continue
        chain.append(s)
        if i > 0:
            r = (
                x.GetProp("prioritization_rule")
                if x.HasProp("prioritization_rule")
                else "?"
            )
            rules.append(
                r.replace("original rule ", "").replace("last remaining", "last")
            )
    return (chain, rules), None


def parse_chains(text: str) -> dict[int, tuple[list[str], list[str]]]:
    out = {}
    for line in text.splitlines():
        cols = line.split("\t")
        if len(cols) != 4:
            continue
        rules = [] if cols[3] == "-" else cols[3].split()
        out[int(cols[0])] = (cols[2].split(), rules)
    return out


def classify(z, s):
    zc, zr = z
    sc, sr = s
    zcc = [canon(x) for x in zc]
    scc = [canon(x) for x in sc]
    if zcc == scc:
        return "same", None
    if zcc[0] != scc[0]:
        return "first_scaffold", 0
    n = min(len(zcc), len(scc))
    for i in range(1, n):
        if zcc[i] != scc[i]:
            zrule = zr[i - 1] if i - 1 < len(zr) else "?"
            srule = sr[i - 1] if i - 1 < len(sr) else "?"
            if zrule == "13" or srule == "13":
                return "tiebreak_13", i
            return f"rule_{zrule}_vs_{srule}", i
    return "length", n


def tree_test(args, smiles: list[str]) -> int:
    text = "".join(f"{s}\t{i}\n" for i, s in enumerate(smiles))
    zchem = args.zchem
    zout = parse_chains(
        run_zchem(zchem, ["scaffold-tree", "--smiles-dialect", "rdkit"], text)
    )
    with Pool() as pool:
        sres = pool.map(sg_chain, smiles, chunksize=50)
        raw = pool.starmap(sg_chain, [(x, False) for x in smiles], chunksize=50)
    artifacts = sum(
        1 for res, _ in raw if res and any(canon(x) is None for x in res[0])
    )
    classes = Counter()
    examples: dict[str, list] = {}
    n_cyclic = 0
    n_with_13 = sum(1 for v in zout.values() if "13" in v[1])
    for i, (res, err) in enumerate(sres):
        if res is None:
            classes["sg_error"] += 1
            continue
        chain, rules = res
        if not chain:
            classes["acyclic" if i not in zout else "zchem_only"] += 1
            continue
        n_cyclic += 1
        if i not in zout:
            classes["zchem_missing"] += 1
            examples.setdefault("zchem_missing", []).append((smiles[i], chain, None))
            continue
        k, level = classify(zout[i], (chain, rules))
        classes[k] += 1
        if k != "same":
            examples.setdefault(k, []).append(
                (smiles[i], zout[i], (chain, rules), level)
            )
    print(f"tree: {len(smiles)} molecules, {n_cyclic} with a ring")
    print(
        f"  (ScaffoldGraph as shipped writes an unreadable scaffold for {artifacts}: rule 12 side effect, undone below)"
    )
    for k, v in sorted(classes.items(), key=lambda kv: -kv[1]):
        print(f"  {k:28s} {v}")
    print(
        f"  molecules where zchem's chain used rule 13 (tie on SMILES order): {n_with_13}"
    )
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / "scaffold_tree_differences.tsv").open("w") as fh:
        for k, lst in examples.items():
            for ex in lst:
                fh.write(f"{k}\t{ex[0]}\t{ex[1]}\t{ex[2] if len(ex) > 2 else ''}\n")
    # Order independence: zchem on randomized SMILES against zchem on the
    # canonical-order input.
    rnd = random.Random(args.seed)
    shuffled = []
    for i, s in enumerate(smiles[: args.shuffle]):
        m = Chem.MolFromSmiles(s)
        shuffled.append(
            Chem.MolToSmiles(m, canonical=False, doRandom=True)
            if rnd.random() < 2
            else s
        )
    stext = "".join(f"{s}\t{i}\n" for i, s in enumerate(shuffled))
    sz = parse_chains(
        run_zchem(zchem, ["scaffold-tree", "--smiles-dialect", "rdkit"], stext)
    )
    dep = 0
    for i in range(len(shuffled)):
        if (i in zout) != (i in sz) or (i in zout and zout[i][0] != sz[i][0]):
            dep += 1
            if dep <= 5:
                print("  order dependent:", smiles[i], shuffled[i])
    print(f"  order_dependent (zchem, {len(shuffled)} randomized SMILES): {dep}")
    return 0


# ---------------------------------------------------------------------------
# functional groups


def ifg_rdkit(smiles: str):
    sys.path.insert(0, str(Path(__import__("rdkit").RDConfig.RDContribDir) / "IFG"))
    from ifg import identify_functional_groups

    m = Chem.MolFromSmiles(smiles)
    return [
        (tuple(sorted(g.atomIds)), g.atoms, g.type)
        for g in identify_functional_groups(m)
    ]


def norm_fragment(s: str) -> str:
    """Canonical text of a fragment SMILES that is not a valid molecule (an
    aromatic atom outside a ring, say): aromaticity is moved from the atoms
    to the bond types and an atom-map mark, so that both toolkits' strings
    for the same fragment normalize alike."""
    m = Chem.MolFromSmiles(s, sanitize=False)
    if m is None:
        return s
    try:
        arom = [a.GetIsAromatic() for a in m.GetAtoms()]
        m.UpdatePropertyCache(strict=False)
        for b in m.GetBonds():
            if b.GetIsAromatic():
                b.SetBondType(Chem.BondType.AROMATIC)
            b.SetIsAromatic(False)
        # zchem writes the strings without stereo (see src/functional_groups.zig).
        for b in m.GetBonds():
            b.SetBondDir(Chem.BondDir.NONE)
            b.SetStereo(Chem.BondStereo.STEREONONE)
        for a, ar in zip(m.GetAtoms(), arom):
            a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            a.SetIsAromatic(False)
            if ar:
                a.SetAtomMapNum(1)
        return Chem.MolToSmiles(m)
    except Exception:  # noqa: BLE001
        return s


def ifg_test(args, smiles: list[str]) -> int:
    text = "".join(f"{s}\t{i}\n" for i, s in enumerate(smiles))
    out = run_zchem(args.zchem, ["ifg", "--smiles-dialect", "rdkit"], text)
    z: dict[int, list] = {}
    for line in out.splitlines():
        c = line.split("\t")
        z.setdefault(int(c[0]), []).append(
            (tuple(sorted(int(x) for x in c[1].split())), c[2], c[3])
        )
    classes = Counter()
    ex: dict[str, list] = {}
    for i, s in enumerate(smiles):
        r = sorted(ifg_rdkit(s))
        zz = sorted(z.get(i, []))
        if [x[0] for x in r] != [x[0] for x in zz]:
            k = "atoms"
        else:
            k = "same"
            for a, b in zip(r, zz):
                if norm_fragment(a[1]) != norm_fragment(b[1]) or norm_fragment(
                    a[2]
                ) != norm_fragment(b[2]):
                    k = "strings"
        classes[k] += 1
        if k != "same":
            ex.setdefault(k, []).append((s, r, zz))
    print(f"ifg: {len(smiles)} molecules")
    for k, v in classes.items():
        print(f"  {k:12s} {v}")
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / "ifg_differences.tsv").open("w") as fh:
        for k, lst in ex.items():
            for e in lst:
                fh.write(f"{k}\t{e[0]}\t{e[1]}\t{e[2]}\n")
    return 0


# ---------------------------------------------------------------------------
# puckering


def cremer_pople(coords: np.ndarray):
    """Cremer and Pople, JACS 97, 1354 (1975): returns Q, the (q_m, phi_m)
    list for m = 2..floor((N-1)/2), the extra q_{N/2} of even rings, and the
    displacements z_j. Atom j runs 1..N in the order given."""
    n = len(coords)
    r = coords - coords.mean(axis=0)
    j = np.arange(n)
    ang = 2 * np.pi * j / n
    rp = (r * np.sin(ang)[:, None]).sum(axis=0)
    rpp = (r * np.cos(ang)[:, None]).sum(axis=0)
    normal = np.cross(rp, rpp)
    normal /= np.linalg.norm(normal)
    z = r @ normal
    modes = []
    for m in range(2, (n - 1) // 2 + 1):
        a = math.sqrt(2.0 / n) * (z * np.cos(m * ang)).sum()
        b = -math.sqrt(2.0 / n) * (z * np.sin(m * ang)).sum()
        modes.append((m, math.hypot(a, b), math.degrees(math.atan2(b, a)) % 360.0))
    extra = None
    if n % 2 == 0:
        extra = math.sqrt(1.0 / n) * (z * np.where(j % 2 == 0, 1.0, -1.0)).sum()
    return float(np.sqrt((z**2).sum())), modes, extra, z


def ring_torsions(coords: np.ndarray) -> list[float]:
    """Signed ring torsion angles (degrees) of consecutive atoms."""
    n = len(coords)
    out = []
    for i in range(n):
        p0, p1, p2, p3 = (coords[(i + k) % n] for k in range(4))
        b0, b1, b2 = p1 - p0, p2 - p1, p3 - p2
        n1, n2 = np.cross(b0, b1), np.cross(b1, b2)
        m1 = np.cross(n1, b1 / np.linalg.norm(b1))
        out.append(math.degrees(math.atan2(np.dot(m1, n2), np.dot(n1, n2))))
    return out


def plane_rms(coords: np.ndarray) -> float:
    r = coords - coords.mean(axis=0)
    w = np.linalg.eigvalsh(r.T @ r)
    return math.sqrt(max(w[0], 0.0) / len(coords))


def ring_row(coords: np.ndarray):
    q_tot, modes, extra, _ = cremer_pople(coords)
    n = len(coords)
    theta = phi = None
    if n == 6:
        q2, p2 = modes[0][1], modes[0][2]
        q3 = extra
        theta = math.degrees(math.atan2(q2, q3)) % 360.0
        theta = math.degrees(math.acos(q3 / q_tot)) if q_tot > 0 else 0.0
        phi = p2
    return q_tot, theta, phi, modes, extra, plane_rms(coords)


def saturated_ring_molecules(smiles: list[str], count: int, seed: int):
    out = []
    for s in smiles:
        m = Chem.MolFromSmiles(s)
        if m.GetNumHeavyAtoms() > 30:
            continue
        ri = m.GetRingInfo()
        ok = False
        for ring in ri.AtomRings():
            if len(ring) in (5, 6, 7) and all(
                m.GetAtomWithIdx(a).GetHybridization() == Chem.HybridizationType.SP3
                and not m.GetAtomWithIdx(a).GetIsAromatic()
                for a in ring
            ):
                ok = True
        if ok:
            out.append(s)
    rnd = random.Random(seed)
    rnd.shuffle(out)
    return out[:count]


def embed_sdf(smiles: list[str], seed: int) -> tuple[str, list[str]]:
    blocks, names = [], []
    for i, s in enumerate(smiles):
        m = Chem.AddHs(Chem.MolFromSmiles(s))
        if AllChem.EmbedMolecule(m, randomSeed=seed + i) != 0:
            continue
        m = Chem.RemoveHs(m)
        m.SetProp("_Name", f"m{i}")
        blocks.append(Chem.MolToMolBlock(m) + "$$$$\n")
        names.append(f"m{i}")
    return "".join(blocks), names


def zchem_rings(zchem: str, sdf_text: str):
    with tempfile.NamedTemporaryFile("w", suffix=".sdf", delete=False) as fh:
        fh.write(sdf_text)
        name = fh.name
    try:
        p = subprocess.run(
            [zchem, "rings", "--pucker", name], capture_output=True, text=True
        )
    finally:
        Path(name).unlink()
    return p.stdout


def parse_pucker(text: str):
    rows = []
    header = None
    for line in text.splitlines():
        c = line.split("\t")
        if header is None:
            header = c
            continue
        rows.append(dict(zip(header, c)))
    return rows


def mol_coords(block_text: str):
    out = {}
    suppl = Chem.SDMolSupplier()
    suppl.SetData(block_text, sanitize=False, removeHs=False)
    for m in suppl:
        out[m.GetProp("_Name")] = m
    return out


def close(a: float, b: float, tol: float) -> bool:
    return abs(a - b) <= tol


def angle_close(a: float, b: float, tol: float) -> bool:
    d = abs(a - b) % 360.0
    return min(d, 360.0 - d) <= tol


def ideal_ring(
    n: int, radius: float, q: list[tuple[int, float, float]], extra: float | None = None
) -> np.ndarray:
    """A ring built from Cremer-Pople coordinates: atoms on a circle run clockwise (the normal of the paper then points up), z from
    the paper's inverse formula z_j = sqrt(2/N) sum q_m cos(phi_m + 2 pi m (j-1)/N)
    (+ sqrt(1/N) q_{N/2} (-1)^(j-1))."""
    pts = []
    for j in range(n):
        ang = 2 * math.pi * j / n
        z = sum(
            math.sqrt(2.0 / n) * qm * math.cos(math.radians(pm) + m * ang)
            for m, qm, pm in q
        )
        if extra is not None:
            z += math.sqrt(1.0 / n) * extra * (-1) ** j
        pts.append((radius * math.cos(ang), -radius * math.sin(ang), z))
    return np.array(pts)


def ring_molblock(coords: np.ndarray, name: str) -> str:
    n = len(coords)
    lines = [name, "  zchem", "", f"{n:3d}{n:3d}  0  0  0  0  0  0  0  0999 V2000"]
    for x, y, z in coords:
        lines.append(
            f"{x:10.4f}{y:10.4f}{z:10.4f} C   0  0  0  0  0  0  0  0  0  0  0  0"
        )
    for i in range(n):
        lines.append(f"{i + 1:3d}{(i + 1) % n + 1:3d}  1  0")
    lines.append("M  END")
    lines.append("$$$$")
    return "\n".join(lines) + "\n"


def _sph(q_total: float, theta: float, phi: float):
    """CP modes of a 6-ring from Q, theta, phi (degrees)."""
    t = math.radians(theta)
    return [(2, q_total * math.sin(t), phi)], q_total * math.cos(t)


# (name, ring size, modes [(m, q, phi)], q_{N/2}, expected conformation,
#  expected theta or None). Known answers of Cremer and Pople's paper:
# chair theta 0 or 180, boat 90 with phi a multiple of 60, twist-boat 90
# with phi 30 + 60 k, half-chair 50.8, envelope 54.7 (and 125.3, 129.2 for the
# inverted forms).
SANITY = [
    ("chair", 6, *_sph(0.63, 0.0, 0.0), "chair", 0.0),
    ("chair-down", 6, *_sph(0.63, 180.0, 0.0), "chair", 180.0),
    ("boat", 6, *_sph(0.63, 90.0, 0.0), "boat", 90.0),
    ("boat-60", 6, *_sph(0.63, 90.0, 60.0), "boat", 90.0),
    ("boat-240", 6, *_sph(0.63, 90.0, 240.0), "boat", 90.0),
    ("twist-boat", 6, *_sph(0.63, 90.0, 30.0), "twist-boat", 90.0),
    ("twist-boat-150", 6, *_sph(0.63, 90.0, 150.0), "twist-boat", 90.0),
    ("half-chair", 6, *_sph(0.55, 50.8, 30.0), "half-chair", 50.8),
    ("half-chair-inv", 6, *_sph(0.55, 129.2, 90.0), "half-chair", 129.2),
    ("envelope6", 6, *_sph(0.55, 54.7, 0.0), "envelope", 54.7),
    ("envelope6-inv", 6, *_sph(0.55, 125.3, 120.0), "envelope", 125.3),
    ("flat6", 6, [(2, 0.0, 0.0)], 0.001, "planar", None),
    ("envelope", 5, [(2, 0.4, 0.0)], None, "envelope", None),
    ("envelope-72", 5, [(2, 0.4, 72.0)], None, "envelope", None),
    ("twist5", 5, [(2, 0.4, 18.0)], None, "twist", None),
    ("twist5-90", 5, [(2, 0.4, 90.0)], None, "twist", None),
]


def pucker_test(args, smiles: list[str]) -> int:
    mols = saturated_ring_molecules(smiles, args.pucker_molecules, args.seed)
    sdf, names = embed_sdf(mols, args.seed)
    ref = mol_coords(sdf)
    out = zchem_rings(args.zchem, sdf)
    rows = parse_pucker(out)
    bad = Counter()
    checked = 0
    worst = Counter()
    labels = Counter()
    for row in rows:
        m = ref[row["name"]]
        conf = m.GetConformer()
        atoms = [int(x) for x in row["atoms"].split()]
        coords = np.array([list(conf.GetAtomPosition(a)) for a in atoms])
        q_tot, theta, phi, modes, extra, rms = ring_row(coords)
        n = len(atoms)
        checked += 1
        checks = [
            ("Q", close(q_tot, float(row["Q"]), 2e-4), abs(q_tot - float(row["Q"]))),
            ("rms", close(rms, float(row["rms"]), 2e-4), abs(rms - float(row["rms"]))),
        ]
        if n == 6:
            checks.append(
                (
                    "theta",
                    angle_close(theta, float(row["theta"]), 0.05) or q_tot < 1e-3,
                    0,
                )
            )
            checks.append(
                (
                    "phi",
                    angle_close(phi, float(row["phi"]), 0.05)
                    or q_tot < 1e-3
                    or theta < 0.5
                    or theta > 179.5,
                    0,
                )
            )
        if n in (5, 6, 7):
            q2 = float(row["q2"])
            checks.append(("q2", close(modes[0][1], q2, 2e-4), abs(modes[0][1] - q2)))
            if modes[0][1] > 1e-3:
                checks.append(
                    ("phi2", angle_close(modes[0][2], float(row["phi2"]), 0.05), 0)
                )
        labels[(n, row["conformation"])] += 1
        if n == 6 and row["conformation"] == "chair":
            # Independent check of the label: the six ring torsions of a
            # chair alternate in sign.
            t = ring_torsions(coords)
            checks.append(
                ("chair_torsions", all(t[i] * t[(i + 1) % 6] < 0 for i in range(6)), 0)
            )
        for k, ok, d in checks:
            worst[k] = max(worst[k], d)
            if not ok:
                bad[k] += 1
                if bad[k] <= 3:
                    print(f"  mismatch {k}: {row}")
    print(
        f"pucker: {len(names)} embedded molecules, {checked} rings checked against the numpy implementation"
    )
    for k in ["Q", "rms", "theta", "phi", "q2", "phi2", "chair_torsions"]:
        print(f"  {k:6s} mismatches {bad[k]}   max abs diff {worst[k]:.2e}")
    print(
        "  conformations of the embedded rings: "
        + ", ".join(f"{n}-ring {c} {v}" for (n, c), v in sorted(labels.items()))
    )
    # Constructed rings with known parameters.
    blocks = ""
    for name, n, modes, qex, _, _ in SANITY:
        blocks += ring_molblock(ideal_ring(n, 1.45, modes, qex), name)
    rows = parse_pucker(zchem_rings(args.zchem, blocks))
    by = {r["name"]: r for r in rows}
    fails = 0
    for name, n, modes, qex, want, want_theta in SANITY:
        r = by.get(name)
        got = r["conformation"] if r else None
        ok = got == want
        if r and want_theta is not None:
            ok = ok and abs(float(r["theta"]) - want_theta) < 0.01
        # The parameters put in come back.
        if r and n == 5:
            ok = (
                ok
                and abs(float(r["q2"]) - modes[0][1]) < 1e-3
                and abs(float(r["phi2"]) - modes[0][2]) < 0.01
            )
        fails += not ok
        print(
            f"  sanity {name:15s} want {want:10s} got {got} {r['notation'] if r else ''} {'ok' if ok else 'FAIL'}"
        )
    print(f"  sanity failures: {fails}")
    return 0


def rdkit_systems(m):
    """Ring systems from RDKit's symmetrized SSSR: (atoms, n SSSR rings,
    largest ring, kind, aromatic) per system, sorted."""
    rings = [set(r) for r in Chem.GetSymmSSSR(m)]
    sssr = [set(r) for r in Chem.GetSSSR(m)]
    systems: list[list[set]] = []
    for r in rings:
        hit = [sys_ for sys_ in systems if any(r & x for x in sys_)]
        merged = [r]
        for h in hit:
            merged.extend(h)
            systems.remove(h)
        systems.append(merged)
    out = []
    for sys_ in systems:
        atoms = set().union(*sys_)
        mine = [r for r in sssr if r <= atoms]
        spiro = fused = bridged = False
        for i, a in enumerate(sys_):
            for b in sys_[i + 1 :]:
                k = len(a & b)
                spiro |= k == 1
                fused |= k == 2
                bridged |= k >= 3
        kind = (
            "bridged"
            if bridged
            else "fused-spiro"
            if spiro and fused
            else "fused"
            if fused
            else "spiro"
            if spiro
            else "monocyclic"
        )
        arom = all(
            all(m.GetBondBetweenAtoms(r[j], r[(j + 1) % len(r)]).GetIsAromatic() for j in range(len(r)))
            for r in map(list, [x for x in Chem.GetSSSR(m) if set(x) <= atoms])
        )
        out.append((len(atoms), len(mine), max(len(r) for r in mine), kind, int(arom)))
    return sorted(out)


def rings_test(args, smiles: list[str]) -> int:
    text = "".join(f"{s}\t{i}\n" for i, s in enumerate(smiles))
    out = run_zchem(args.zchem, ["rings", "--smiles-dialect", "rdkit"], text)
    z: dict[int, list] = {}
    for line in out.splitlines()[1:]:
        c = line.split("\t")
        z.setdefault(int(c[0]), []).append((int(c[4]), int(c[2]), int(c[7]), c[3], int(c[8])))
    classes = Counter()
    examples = []
    for i, s in enumerate(smiles):
        m = Chem.MolFromSmiles(s)
        r = rdkit_systems(m)
        zz = sorted(z.get(i, []))
        if r == zz:
            classes["same"] += 1
            continue
        # Differences in the number of SSSR rings only (cages: RDKit's
        # symmetrized SSSR and zchem's relevant cycles) are listed apart.
        if [x[0] for x in r] == [x[0] for x in zz]:
            classes["ring_set_or_kind"] += 1
        else:
            classes["systems"] += 1
        examples.append((s, r, zz))
    print(f"rings: {len(smiles)} molecules, ring systems against RDKit's SSSR")
    for k, v in classes.items():
        print(f"  {k:18s} {v}")
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / "rings_differences.tsv").open("w") as fh:
        for e in examples:
            fh.write(f"{e[0]}\t{e[1]}\t{e[2]}\n")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=["tree", "ifg", "rings", "pucker", "all"])
    ap.add_argument("file", type=Path)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--sample", type=int)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--shuffle", type=int, default=3000)
    ap.add_argument("--pucker-molecules", type=int, default=300)
    ap.add_argument("--zchem", default=str(ROOT / "zig-out" / "bin" / "zchem"))
    ap.add_argument("--out", default=str(ROOT / "work" / "scaffold_tree"))
    args = ap.parse_args()
    smiles = read_smiles(args.file, args.limit, args.sample, args.seed)
    if args.what in ("tree", "all"):
        tree_test(args, smiles)
    if args.what in ("ifg", "all"):
        ifg_test(args, smiles)
    if args.what in ("rings", "all"):
        rings_test(args, smiles)
    if args.what in ("pucker", "all"):
        pucker_test(args, smiles)
    return 0


if __name__ == "__main__":
    sys.exit(main())
