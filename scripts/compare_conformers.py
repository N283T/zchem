# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit", "numpy"]
# ///
"""Differential test of zchem's conformer tools against RDKit.

  uv run scripts/compare_conformers.py work/ccd_openeye.smi [--zchem PATH]

Parts (all on ordinary organic molecules, at most 40 heavy atoms, geometries
embedded by RDKit's ETKDG with hydrogens):

  constraints  distance, angle, torsion and position constraints and fixed
               atoms, UFF and MMFF94: the energy with the constraint at the
               same coordinates (1e-3 kcal/mol at the input geometry, 1e-2 at
               zchem's minimized one, which Molfile rounds to 4 decimals) and
               the constrained quantity after minimization in both
  lbfgs        L-BFGS against dense BFGS in zchem on the same starts: final
               energies, timings by size
  scan         `zchem torsion-scan` against RDKit's relaxed scan with
               MMFFAddTorsionConstraint (same procedure: each point starts
               from the previous minimized geometry)
  rms          the RMSD matrix against GetBestRMS, Butina clusters on that
               matrix against rdkit.ML.Cluster.Butina, Boltzmann weights
               against numpy
"""

import argparse
import os
import random
import subprocess
import sys
import tempfile
import time
from collections import defaultdict

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign, rdMolTransforms
from rdkit.ForceField import rdForceField
from rdkit.ML.Cluster import Butina

RDLogger.DisableLog("rdApp.*")
Chem.SetDefaultPickleProperties(Chem.PropertyPickleOptions.AllProps)

ORGANIC = {"H", "C", "N", "O", "S", "F", "Cl", "Br", "P", "I"}
KB = 0.0019872041


def read_smiles(path, limit, seed, max_heavy=40, min_heavy=4):
    lines = [l.rstrip("\n") for l in open(path)]
    random.Random(seed).shuffle(lines)
    out = []
    for l in lines:
        smi, _, name = l.partition("\t")
        if "." in smi:
            continue
        m = Chem.MolFromSmiles(smi)
        if m is None or not (min_heavy <= m.GetNumHeavyAtoms() <= max_heavy):
            continue
        if any(a.GetSymbol() not in ORGANIC for a in m.GetAtoms()):
            continue
        out.append((smi, name or smi))
        if len(out) >= limit:
            break
    return out


def embed(item):
    smi, name = item
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    ps = AllChem.ETKDGv3()
    ps.randomSeed = 7
    if AllChem.EmbedMolecule(m, ps) != 0:
        return None
    if not AllChem.MMFFHasAllMoleculeParams(m) or not AllChem.UFFHasAllMoleculeParams(
        m
    ):
        return None
    m.SetProp("_Name", name)
    return m


def embed_many(items, procs):
    from multiprocessing import Pool

    with Pool(procs) as p:
        mols = p.map(embed, items, chunksize=8)
    return [m for m in mols if m is not None]


def write_sdf(mols, path, props=None):
    w = Chem.SDWriter(path)
    for m in mols:
        w.write(m)
    w.close()


def run(zchem, *args, check=True):
    r = subprocess.run([zchem, *map(str, args)], capture_output=True, text=True)
    if check and r.returncode not in (0, 2):
        raise RuntimeError(f"zchem {' '.join(map(str, args))}: {r.stderr}")
    return r.stdout, r.stderr


def table(text):
    lines = [l.split("\t") for l in text.strip().split("\n") if l]
    head = lines[0]
    return [dict(zip(head, row)) for row in lines[1:]]


def rd_field(mol, kind):
    if kind == "uff":
        return AllChem.UFFGetMoleculeForceField(mol)
    return AllChem.MMFFGetMoleculeForceField(
        mol, AllChem.MMFFGetMoleculeProperties(mol)
    )


def wrap(a):
    return (a + 180.0) % 360.0 - 180.0


# ---------------------------------------------------------------------------
# constraints


def quantity(conf, spec, origin):
    t = spec[0]
    a = spec[1]
    if t == "distance":
        return (
            rdMolTransforms.GetBondLength(conf, a[0], a[1])
            if False
            else float(
                np.linalg.norm(
                    np.array(conf.GetAtomPosition(a[0]))
                    - np.array(conf.GetAtomPosition(a[1]))
                )
            )
        )
    if t == "angle":
        return rdMolTransforms.GetAngleDeg(conf, *a)
    if t == "torsion":
        return rdMolTransforms.GetDihedralDeg(conf, *a)
    if t == "position":
        return float(np.linalg.norm(np.array(conf.GetAtomPosition(a[0])) - origin))
    return 0.0


def random_spec(mol, kind_name, rng, relative):
    n = mol.GetNumAtoms()
    conf = mol.GetConformer()
    if kind_name == "distance":
        i, j = rng.sample(range(n), 2)
        d = float(
            np.linalg.norm(
                np.array(conf.GetAtomPosition(i)) - np.array(conf.GetAtomPosition(j))
            )
        )
        delta = rng.choice([-0.5, -0.3, 0.3, 0.6])
        lo, hi = (delta, delta) if relative else (max(d + delta, 0.5),) * 2
        return (
            "distance",
            (i, j),
            lo,
            hi,
            500.0,
            d + delta if not relative else d + delta,
        )
    if kind_name == "angle":
        paths = [
            (a.GetIdx(), b.GetIdx(), c.GetIdx())
            for b in mol.GetAtoms()
            for a in b.GetNeighbors()
            for c in b.GetNeighbors()
            if a.GetIdx() < c.GetIdx()
        ]
        i, j, k = rng.choice(paths)
        a0 = rdMolTransforms.GetAngleDeg(conf, i, j, k)
        delta = rng.choice([-12.0, -6.0, 8.0, 12.0])
        t = min(max(a0 + delta, 30.0), 165.0)
        if relative:
            return ("angle", (i, j, k), t - a0, t - a0, 100.0, t)
        return ("angle", (i, j, k), t, t, 100.0, t)
    if kind_name == "torsion":
        paths = []
        for bd in mol.GetBonds():
            if bd.IsInRing():
                continue
            j, k = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()
            for a in mol.GetAtomWithIdx(j).GetNeighbors():
                for d in mol.GetAtomWithIdx(k).GetNeighbors():
                    if a.GetIdx() != k and d.GetIdx() != j and a.GetIdx() != d.GetIdx():
                        paths.append((a.GetIdx(), j, k, d.GetIdx()))
        if not paths:
            return None
        i, j, k, l = rng.choice(paths)
        a0 = rdMolTransforms.GetDihedralDeg(conf, i, j, k, l)
        delta = rng.choice([-50.0, -25.0, 30.0, 60.0, 120.0])
        t = wrap(a0 + delta)
        if relative:
            return ("torsion", (i, j, k, l), delta, delta, 100.0, t)
        return ("torsion", (i, j, k, l), t, t, 100.0, t)
    if kind_name == "position":
        i = rng.randrange(n)
        return ("position", (i,), 0.0, 0.05, 20.0, 0.05)
    if kind_name == "fixed":
        return ("fixed", tuple(sorted(rng.sample(range(n), min(3, n)))), 0, 0, 0, 0)


def zchem_args(spec, relative):
    t, a, lo, hi, k, _ = spec
    j = lambda xs: ",".join(map(str, xs))
    if t == "distance":
        return ["--distance", f"{j(a)},{lo},{hi},{k}"] + (
            ["--relative"] if relative else []
        )
    if t == "angle":
        return ["--angle", f"{j(a)},{lo},{hi},{k}"] + (
            ["--relative"] if relative else []
        )
    if t == "torsion":
        return ["--torsion", f"{j(a)},{lo},{hi},{k}"] + (
            ["--relative"] if relative else []
        )
    if t == "position":
        return ["--position", f"{a[0]},{hi},{k}"]
    return ["--fixed", j(a)]


def add_rdkit_constraint(ff, kind, spec, relative):
    t, a, lo, hi, k, _ = spec
    p = "UFF" if kind == "uff" else "MMFF"
    if t == "distance":
        getattr(ff, p + "AddDistanceConstraint")(*a, relative, lo, hi, k)
    elif t == "angle":
        getattr(ff, p + "AddAngleConstraint")(*a, relative, lo, hi, k)
    elif t == "torsion":
        getattr(ff, p + "AddTorsionConstraint")(*a, relative, lo, hi, k)
    elif t == "position":
        getattr(ff, p + "AddPositionConstraint")(a[0], hi, k)
    else:
        for i in a:
            ff.AddFixedPoint(i)


def part_constraints(zchem, mols, tmp, rng, report):
    # (kind, constraint) -> [n, energy_start_err, energy_end_err, q_z_err, q_r_err, ...]
    stats = defaultdict(lambda: defaultdict(list))
    worst = []
    for kind in ("uff", "mmff94"):
        for ctype in ("distance", "angle", "torsion", "position", "fixed"):
            for mi, mol in enumerate(mols):
                relative = ctype in ("distance", "angle", "torsion") and mi % 2 == 1
                spec = random_spec(mol, ctype, rng, relative)
                if spec is None:
                    continue
                inp = os.path.join(tmp, "c_in.sdf")
                out = os.path.join(tmp, "c_out.sdf")
                write_sdf([mol], inp)
                m0 = next(Chem.SDMolSupplier(inp, removeHs=False, sanitize=True))
                stdout, _ = run(
                    zchem,
                    "conformers",
                    "constrain",
                    inp,
                    "--force-field",
                    kind,
                    "--minimize",
                    "--max-iters",
                    3000,
                    "-o",
                    out,
                    *zchem_args(spec, relative),
                )
                rows = table(stdout)
                if not rows:
                    stats[(kind, ctype)]["zfail"].append(1)
                    continue
                z = rows[0]
                # energy at the input coordinates
                ff = rd_field(m0, kind)
                add_rdkit_constraint(ff, kind, spec, relative)
                ff.Initialize()
                e0 = ff.CalcEnergy()
                stats[(kind, ctype)]["e_start"].append(
                    abs(e0 - float(z["energy_start"]))
                )
                origin = (
                    np.array(m0.GetConformer().GetAtomPosition(spec[1][0]))
                    if ctype == "position"
                    else None
                )
                # energy at zchem's minimized coordinates
                zm = next(Chem.SDMolSupplier(out, removeHs=False, sanitize=True))
                pos = [float(x) for p in zm.GetConformer().GetPositions() for x in p]
                e1 = ff.CalcEnergy(pos)
                stats[(kind, ctype)]["e_end"].append(abs(e1 - float(z["energy_end"])))
                # RDKit's own minimization
                rm = Chem.Mol(m0)
                ff2 = rd_field(rm, kind)
                add_rdkit_constraint(ff2, kind, spec, relative)
                ff2.Initialize()
                conv = ff2.Minimize(maxIts=3000, forceTol=1e-4)
                rq = quantity(rm.GetConformer(), spec, origin)
                zq = quantity(zm.GetConformer(), spec, origin)
                if ctype in ("distance", "angle", "torsion"):
                    tgt = spec[5]
                    if ctype == "torsion":
                        errz, errr = abs(wrap(zq - tgt)), abs(wrap(rq - tgt))
                    else:
                        errz, errr = abs(zq - tgt), abs(rq - tgt)
                    stats[(kind, ctype)]["q_zchem"].append(errz)
                    stats[(kind, ctype)]["q_rdkit"].append(errr)
                elif ctype == "position":
                    stats[(kind, ctype)]["q_zchem"].append(max(zq - spec[5], 0.0))
                    stats[(kind, ctype)]["q_rdkit"].append(max(rq - spec[5], 0.0))
                else:
                    moved = lambda a, b: max(
                        float(
                            np.linalg.norm(
                                np.array(a.GetConformer().GetAtomPosition(i))
                                - np.array(b.GetConformer().GetAtomPosition(i))
                            )
                        )
                        for i in spec[1]
                    )
                    stats[(kind, ctype)]["q_zchem"].append(moved(m0, zm))
                    stats[(kind, ctype)]["q_rdkit"].append(moved(m0, rm))
                # final energies of the constrained minima (ff2 is bound to rm)
                stats[(kind, ctype)]["e_min_diff"].append(float(z["energy_end"]) - ff2.CalcEnergy())
                q_z = stats[(kind, ctype)]["q_zchem"][-1]
                if abs(e1 - float(z["energy_end"])) > 1e-2 or q_z > 1.0 + 20 * (ctype == "distance"):
                    worst.append((kind, ctype, mi, mol.GetProp("_Name"), spec[:4], relative, "e_end rdkit/zchem", e1, float(z["energy_end"]), "q", q_z, "converged", z["converged"], z["iterations"]))
                if abs(e0 - float(z["energy_start"])) > 1e-3:
                    worst.append((kind, ctype, mi, e0, float(z["energy_start"])))
    report.append(
        "constraints: |zchem - RDKit| of the energy at the input coordinates (limit 1e-3) and at zchem's minimized ones (1e-2);"
    )
    report.append(
        "  constrained quantity after minimization: error from the target in zchem and RDKit (distance 0.05 A, angles 1 deg; position: excess over"
    )
    report.append(
        "  max displacement; fixed: largest move of a fixed atom); e_min: zchem constrained minimum - RDKit's, kcal/mol"
    )
    report.append(
        f"  {'ff':7} {'type':9} {'n':>4} {'e_start max':>11} {'e_end max':>10} {'q zchem max':>11} {'q rdkit max':>11} {'e_min mean':>10} {'e_min >0.05':>11}"
    )
    for key, s in sorted(stats.items()):
        n = len(s["e_start"])
        if n == 0:
            report.append(f"  {key[0]:7} {key[1]:9} zchem failed on all")
            continue
        report.append(
            f"  {key[0]:7} {key[1]:9} {n:4d} {max(s['e_start']):11.2e} {max(s['e_end']):10.2e} {max(s['q_zchem']):11.3g} {max(s['q_rdkit']):11.3g} "
            f"{np.mean(s['e_min_diff']):10.3f} {sum(1 for d in s['e_min_diff'] if d > 0.05):11d}"
        )
        if s.get("zfail"):
            report.append(f"    zchem failed on {len(s['zfail'])}")
    for w in worst[:20]:
        report.append(f"  case: {w}")


# ---------------------------------------------------------------------------
# L-BFGS


def part_lbfgs(zchem, mols, tmp, report):
    inp = os.path.join(tmp, "l_in.sdf")
    write_sdf(mols, inp)
    nat = [m.GetNumAtoms() for m in mols]
    # starts: the embedded geometries as they are, and the same after a UFF
    # optimization (what the embedder hands to a refinement)
    pre = os.path.join(tmp, "l_uff.sdf")
    out, _ = run(zchem, "uff", "--optimize", inp)
    open(pre, "w").write(out)
    for kind, label, inp in (
        ("mmff94", "raw start", inp),
        ("uff", "raw start", inp),
        ("mmff94", "UFF-optimized start", pre),
    ):
        zb, _ = run(
            zchem,
            "conformers",
            "constrain",
            inp,
            "--force-field",
            kind,
            "--minimize",
            "--max-iters",
            5000,
        )
        zl, _ = run(
            zchem,
            "conformers",
            "constrain",
            inp,
            "--force-field",
            kind,
            "--lbfgs",
            "--max-iters",
            5000,
        )
        b, l = table(zb), table(zl)
        eb = np.array([float(r["energy_end"]) for r in b])
        el = np.array([float(r["energy_end"]) for r in l])
        tb = np.array([float(r["time_ms"]) for r in b])
        tl = np.array([float(r["time_ms"]) for r in l])
        cb = np.array([int(r["converged"]) for r in b])
        cl = np.array([int(r["converged"]) for r in l])
        ib = np.array([int(r["iterations"]) for r in b])
        il = np.array([int(r["iterations"]) for r in l])
        diff = el - eb
        report.append(
            f"lbfgs {kind}, {label}: {len(b)} molecules; L-BFGS minus BFGS final energy (kcal/mol): "
            f"lower {np.sum(diff < -0.05)}, within 0.05 {np.sum(np.abs(diff) <= 0.05)}, higher by more than 0.05: {np.sum(diff > 0.05)}"
        )
        report.append(
            f"  not converged: BFGS {np.sum(cb == 0)}, L-BFGS {np.sum(cl == 0)}; mean iterations BFGS {ib.mean():.0f}, L-BFGS {il.mean():.0f}"
        )
        worse = np.argsort(-diff)[:5]
        for i in worse:
            if diff[i] > 0.05:
                report.append(
                    f"    higher: record {i + 1} ({nat[i]} atoms) {diff[i]:+.3f} (BFGS {eb[i]:.3f}, L-BFGS {el[i]:.3f}, converged {cb[i]}/{cl[i]})"
                )
        nat_a = np.array(nat)
        for lo, hi in ((0, 30), (30, 50), (50, 80), (80, 150)):
            sel = (nat_a >= lo) & (nat_a < hi)
            if sel.sum() == 0:
                continue
            report.append(
                f"  {lo:3d}-{hi:3d} atoms: n={sel.sum():3d}  time BFGS {tb[sel].mean():8.2f} ms  L-BFGS {tl[sel].mean():8.2f} ms  "
                f"(median ratio {np.median(tl[sel] / np.maximum(tb[sel], 1e-3)):.2f})"
            )


# ---------------------------------------------------------------------------
# torsion scan


def rotatable_quartets(mol, rng, count):
    patt = Chem.MolFromSmarts(
        "[!$([NH]!@C(=O))&!D1&!$(*#*)]-&!@[!$([NH]!@C(=O))&!D1&!$(*#*)]"
    )
    out = []
    for j, k in mol.GetSubstructMatches(patt):
        a = [
            x.GetIdx() for x in mol.GetAtomWithIdx(j).GetNeighbors() if x.GetIdx() != k
        ]
        d = [
            x.GetIdx() for x in mol.GetAtomWithIdx(k).GetNeighbors() if x.GetIdx() != j
        ]
        if a and d:
            out.append((rng.choice(a), j, k, rng.choice(d)))
    rng.shuffle(out)
    return out[:count]


def rdkit_scan(mol, atoms, step, k=100.0):
    m = Chem.Mol(mol)
    props = AllChem.MMFFGetMoleculeProperties(m)
    conf = m.GetConformer()
    angles = np.arange(-180.0, 180.0 + 1e-9, step)
    es, conv, ach = [], [], []
    for a in angles:
        rdMolTransforms.SetDihedralDeg(conf, *atoms, float(a))
        ff = AllChem.MMFFGetMoleculeForceField(m, props)
        ff.MMFFAddTorsionConstraint(*atoms, False, float(a), float(a), k)
        ff.Initialize()
        r = ff.Minimize(maxIts=2000, forceTol=1e-4)
        ff0 = AllChem.MMFFGetMoleculeForceField(m, props)
        es.append(ff0.CalcEnergy())
        conv.append(r == 0)
        ach.append(rdMolTransforms.GetDihedralDeg(conf, *atoms))
    return angles, np.array(es), np.array(conv), np.array(ach)


def part_scan(zchem, mols, tmp, rng, report, count):
    cases = []
    for smi in (
        "CCCC",
        "c1ccc(cc1)c1ccccc1",
        "ClCCCl",
        "CC(C)CC(=O)OC",
        "c1ccccc1C(=O)N",
    ):
        m = embed((smi, smi))
        if m is not None:
            q = rotatable_quartets(m, rng, 1) if smi != "CCCC" else [(0, 1, 2, 3)]
            if smi == "c1ccc(cc1)c1ccccc1":
                q = [(1, 2, 7, 8)]
            if q:
                cases.append((smi, m, q[0]))
    for m in mols:
        for q in rotatable_quartets(m, rng, 1):
            cases.append((m.GetProp("_Name"), m, q))
        if len(cases) >= count + 5:
            break
    ok, bad, skipped = 0, [], 0
    maxdiffs = []
    t_z = t_r = 0.0
    for name, mol, atoms in cases:
        inp = os.path.join(tmp, "s_in.sdf")
        write_sdf([mol], inp)
        m0 = next(Chem.SDMolSupplier(inp, removeHs=False))
        t = time.time()
        stdout, err = run(
            zchem,
            "torsion-scan",
            "--atoms",
            ",".join(map(str, atoms)),
            "--step",
            10,
            "--force-field",
            "mmff94",
            inp,
        )
        t_z += time.time() - t
        rows = table(stdout)
        if not rows:
            skipped += 1
            bad.append((name, atoms, "zchem: " + err.strip()))
            continue
        t = time.time()
        angles, er, cr, ar = rdkit_scan(m0, atoms, 10.0)
        t_r += time.time() - t
        ez = np.array([float(r["energy"]) for r in rows])
        cz = np.array([int(r["converged"]) for r in rows]).astype(bool)
        az = np.array([float(r["achieved"]) for r in rows])
        both = cz & cr
        rz, rr = ez - ez.min(), er - er.min()
        # relative energies are only comparable when both found the same minimum point
        d = np.abs(rz - rr)[both]
        md = d.max() if len(d) else float("nan")
        maxdiffs.append(md)
        if len(d) and md <= 0.1:
            ok += 1
        else:
            bad.append(
                (
                    name,
                    atoms,
                    f"max |diff| {md:.3f} over {both.sum()} converged of {len(angles)}; zchem converged {cz.sum()}, RDKit {cr.sum()}",
                )
            )
    md = np.array([x for x in maxdiffs if not np.isnan(x)])
    report.append(
        f"scan: {len(cases)} scans (butane, biphenyl, 1,2-dichloroethane, ester, benzamide and random rotatable bonds), 37 points each, MMFF94, k=100"
    )
    report.append(
        f"  profiles within 0.1 kcal/mol where both converged: {ok}/{len(cases)}; median max |diff| {np.median(md):.4f}, 90th percentile {np.percentile(md, 90):.4f}"
    )
    report.append(
        f"  wall time of all scans: zchem {t_z:.1f} s (process starts included), RDKit {t_r:.1f} s"
    )
    for b in bad[:12]:
        report.append(f"  not matching: {b}")


# ---------------------------------------------------------------------------
# RMSD, Butina, Boltzmann


def part_rms(zchem, mols, tmp, report, nconf=8):
    max_rms, n_pairs = 0.0, 0
    clus_ok = clus_n = 0
    boltz_err = 0.0
    bad = []
    for m in mols:
        mh = Chem.Mol(m)
        mh.RemoveAllConformers()
        ps = AllChem.ETKDGv3()
        ps.randomSeed = 11
        cids = list(AllChem.EmbedMultipleConfs(mh, nconf, ps))
        if len(cids) < 3:
            continue
        res = AllChem.MMFFOptimizeMoleculeConfs(mh, maxIters=2000)
        w = Chem.SDWriter(os.path.join(tmp, "r_in.sdf"))
        for cid, (conv, e) in zip(cids, res):
            mh.SetProp("ENERGY", f"{e:.6f}")
            mh.SetProp("_Name", "m")
            w.write(mh, confId=cid)
        w.close()
        inp = os.path.join(tmp, "r_in.sdf")
        sup = [x for x in Chem.SDMolSupplier(inp, removeHs=False)]
        energies = np.array([float(x.GetProp("ENERGY")) for x in sup])
        mat = os.path.join(tmp, "r_mat.tsv")
        stdout, _ = run(
            zchem, "conformers", "cluster", inp, "--rms", 1.0, "--matrix", mat
        )
        rows = table(stdout)
        n = len(sup)
        zm = {}
        for l in open(mat):
            s, i, j, v = l.split("\t")
            zm[(int(i) - 1, int(j) - 1)] = float(v)
        heavy = [Chem.RemoveHs(x) for x in sup]
        dists = []
        for i in range(1, n):
            for j in range(i):
                probe = Chem.Mol(heavy[i])
                rd = rdMolAlign.GetBestRMS(probe, Chem.Mol(heavy[j]))
                dd = abs(rd - zm[(i, j)])
                if dd > max_rms:
                    max_rms = dd
                if dd > 1e-4:
                    bad.append((m.GetProp("_Name"), i, j, rd, zm[(i, j)]))
                n_pairs += 1
                dists.append(zm[(i, j)])
        rd_clusters = Butina.ClusterData(
            dists, n, 1.0, isDistData=True, reordering=False
        )
        rd_sets = sorted(tuple(sorted(c)) for c in rd_clusters)
        by_cluster = defaultdict(list)
        for r in rows:
            by_cluster[r["cluster"]].append(int(r["conformer"]) - 1)
        z_sets = sorted(tuple(sorted(c)) for c in by_cluster.values())
        clus_n += 1
        if rd_sets == z_sets:
            clus_ok += 1
        else:
            bad.append((m.GetProp("_Name"), "clusters differ", rd_sets, z_sets))
        # representatives: the lowest energy of each cluster
        for c in by_cluster.values():
            rep = [
                int(r["conformer"]) - 1
                for r in rows
                if r["cluster"] == r["cluster"]
                and r["representative"] == "1"
                and int(r["conformer"]) - 1 in c
            ]
            if rep != [min(c, key=lambda i: (energies[i], i))]:
                bad.append((m.GetProp("_Name"), "representative", c, rep))
        # Boltzmann
        T = 350.0
        stdout, _ = run(zchem, "conformers", "boltzmann", inp, "--temperature", T)
        brows = table(stdout)
        wz = np.array([float(r["weight"]) for r in brows])
        wn = np.exp(-(energies - energies.min()) / (KB * T))
        wn /= wn.sum()
        boltz_err = max(boltz_err, float(np.abs(wz - wn).max()))
        # an energy window
        stdout, _ = run(zchem, "conformers", "boltzmann", inp, "--window", 1.5)
        brows = table(stdout)
        kept = [i for i, e in enumerate(energies) if e - energies.min() <= 1.5]
        if [int(r["conformer"]) - 1 for r in brows] != kept:
            bad.append((m.GetProp("_Name"), "window"))
    report.append(
        f"rms: {n_pairs} pairs of conformers (RDKit ETKDG + MMFF, heavy atoms): max |zchem - GetBestRMS| = {max_rms:.2e}"
    )
    report.append(
        f"  Butina clusters (cutoff 1.0) equal to rdkit.ML.Cluster.Butina on the same matrix: {clus_ok}/{clus_n}"
    )
    report.append(f"  Boltzmann weights (350 K) vs numpy: max |diff| {boltz_err:.2e}")
    for b in bad[:10]:
        report.append(f"  mismatch: {b}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("smiles")
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--parts", default="constraints,lbfgs,scan,rms")
    ap.add_argument("--n-constraints", type=int, default=100)
    ap.add_argument("--n-lbfgs", type=int, default=500)
    ap.add_argument("--n-scan", type=int, default=100)
    ap.add_argument("--n-rms", type=int, default=60)
    ap.add_argument("--seed", type=int, default=3)
    ap.add_argument("--procs", type=int, default=8)
    args = ap.parse_args()
    parts = args.parts.split(",")
    need = max(
        args.n_constraints if "constraints" in parts else 0,
        args.n_lbfgs if "lbfgs" in parts else 0,
        args.n_scan if "scan" in parts else 0,
        args.n_rms if "rms" in parts else 0,
    )
    items = read_smiles(args.smiles, int(need * 1.3) + 20, args.seed)
    t = time.time()
    mols = embed_many(items, args.procs)
    print(f"{len(mols)} molecules embedded in {time.time() - t:.0f} s", file=sys.stderr)
    rng = random.Random(args.seed)
    report = []
    with tempfile.TemporaryDirectory() as tmp:
        if "constraints" in parts:
            part_constraints(args.zchem, mols[: args.n_constraints], tmp, rng, report)
        if "lbfgs" in parts:
            # the 500 molecules and some of the largest
            big = sorted(mols, key=lambda m: -m.GetNumAtoms())[:60]
            part_lbfgs(args.zchem, mols[: args.n_lbfgs] + big, tmp, report)
        if "scan" in parts:
            part_scan(
                args.zchem, mols[: args.n_scan * 3], tmp, rng, report, args.n_scan
            )
        if "rms" in parts:
            part_rms(args.zchem, mols[: args.n_rms], tmp, report)
    print("\n".join(report))


if __name__ == "__main__":
    main()
