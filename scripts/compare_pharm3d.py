#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit", "numpy"]
# ///
"""Test of zchem's 3D pharmacophores and feature maps against RDKit.

RDKit embeds `--conformers` conformers (ETKDG, fixed seed) of a random sample
of ordinary organic molecules (H C N O F P S Cl Br I, one fragment, up to
`--max-heavy` heavy atoms) and writes them as SD files, one record per
conformer, hydrogens removed. Both toolkits read those files, so they see
the same coordinates (4 decimals) and the same atoms.

(a) Pharmacophores. A pharmacophore is drawn from the chemical features of
one conformer: 3 or 4 of them, bounds on every pair = the actual distance
+- 0.5 (written with 6 decimals; the oracle uses the same numbers). The
oracle is RDKit's `EmbedLib.MatchPharmacophoreToMol` (features by family),
`CombiEnum` and `ChemicalFeatures.GetAtomMatch` (no atom shared), then the
distance bounds on the positions of the features of the conformer
(`feat.GetPos()`). `zchem pharm3d match` must list the same assignments, in
the same order, on the other conformers of the molecule and on conformers of
other molecules. With `--2d` the topological bounds of `Check2DBounds` are
applied as well (distance +- 1 bond).

  pharm_total      pharmacophore / target pairs compared
  pharm_nonempty   of which RDKit finds at least one assignment
  pharm_set        different sets of assignments (atoms compared as sets)
  pharm_order      the same set in another order (the features of one
                   definition listed in another order by the SMARTS matcher;
                   informational)
  pharm_atom_order assignments equal, but the atoms of a feature listed in
                   another order (the order of the SMARTS match, e.g. the
                   ring atoms of an imidazole PosIonizable); counted, and
                   compared as sorted atom sets
  pharm_fail       zchem exits with an error or the output cannot be read

(b) Feature maps. The reference map holds the RDKit features of one
conformer (random weights) with random parameters per family and each
profile (Gaussian, Triangle, Box) and score mode (All, Best, Closest); it is
written in the text format and read by `zchem featmap score --map`. Scores
of the other conformers and other molecules are compared with
`FeatMap.ScoreFeats` (tolerance `--tol`). For Closest the oracle is
ScoreFeats with RDKit's stale loop variable fixed (see
`docs/rdkit-differences.md`); `map_closest_rdkit` counts the probes for
which RDKit's own Closest differs from that.

  map_total, map_score, map_fail
  map_ref          the same through `--ref` (all features, one weight,
                   uniform parameters, `--mode`, `--profile`)

(c) Text format. Maps with comments, odd spacing, mixed-case keywords and
directions are parsed by RDKit and by `zchem featmap write --map` (whose
output RDKit parses again); the two RDKit maps must be identical. Also the
map `zchem featmap write --ref` makes must equal the one RDKit builds, and
`zchem featmap merge` must give RDKit's `MergeFeatPoints` and
`CombineFeatMaps` results.

  text_total, text_diff
  write_ref_diff
  merge_total, merge_diff

(d) Embedding (`--embed-every K`: every K-th molecule). A pharmacophore of
2 to 4 features of the first conformer, bounds = distance +- `--embed-margin`,
is embedded onto the same molecule (atoms of the features as RDKit finds
them) by RDKit's `EmbedLib.EmbedPharmacophore` (count 5) and by `zchem
pharm3d embed --match` (count 5, optimized and `--no-optimize`). The
coordinates are not compared, only whether the conformers keep the bounds:
a conformer is `met` when no distance between the centroids of two
features' atoms misses its bounds by more than 0.1 A. RDKit's function
never checks this itself (its distance-geometry coordinates are returned as
they are).

  emb_total        pharmacophore / molecule pairs
  emb_rd_smooth    RDKit cannot smooth the bounds (ValueError)
  emb_z_smooth     zchem reports contradictory bounds
  emb_rd_conf, emb_rd_met              RDKit conformers, of which met
  emb_z_conf, emb_z_met                zchem conformers (UFF), of which met
  emb_zdg_conf, emb_zdg_met            zchem without optimization
  emb_z_worse      RDKit has a met conformer and zchem (UFF) none
  emb_z_fail       zchem exits with an error or its output does not fit
"""

import argparse
import os
import random
import subprocess
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

from rdkit import Chem, RDConfig, RDLogger
from rdkit.Chem import AllChem, ChemicalFeatures
from rdkit.Chem.FeatMaps import FeatMapParser, FeatMaps, FeatMapUtils

RDLogger.DisableLog("rdApp.*")

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DEFAULT_INPUT = "/Users/nagaet/ghq/github.com/N283T/zchem/work/ccd_openeye.smi"
ALLOWED = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53}
FAMILIES = [
    "Donor",
    "Acceptor",
    "NegIonizable",
    "PosIonizable",
    "ZnBinder",
    "Aromatic",
    "Hydrophobe",
    "LumpedHydrophobe",
]

FACTORY = None


def factory():
    global FACTORY
    if FACTORY is None:
        fdef = os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef")
        FACTORY = ChemicalFeatures.BuildFeatureFactory(fdef)
    return FACTORY


# --------------------------------------------------------------------------
# Data set.


def embed_one(args):
    idx, name, smiles, n_conf, seed = args
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = seed
    cids = list(AllChem.EmbedMultipleConfs(mol, n_conf, ps))
    if len(cids) < n_conf:
        return None
    mol = Chem.RemoveHs(mol)
    blocks = []
    for k, cid in enumerate(cids):
        m = Chem.Mol(mol, confId=cid) if False else Chem.Mol(mol)
        m.RemoveAllConformers()
        m.AddConformer(Chem.Conformer(mol.GetConformer(cid)), assignId=True)
        m.SetProp("_Name", f"m{idx}_c{k}")
        blocks.append(Chem.MolToMolBlock(m) + "$$$$\n")
    return idx, name, blocks


def load_set(path, sample, max_heavy, n_conf, seed, workdir, jobs):
    rng = random.Random(seed)
    cands = []
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) < 1:
                continue
            smi = parts[0]
            name = parts[1] if len(parts) > 1 else smi
            if "." in smi:
                continue
            cands.append((smi, name))
    rng.shuffle(cands)
    todo = []
    for smi, name in cands:
        if len(todo) >= int(sample * 1.15) + 20:
            break
        mol = Chem.MolFromSmiles(smi)
        if mol is None or mol.GetNumHeavyAtoms() > max_heavy or mol.GetNumHeavyAtoms() < 4:
            continue
        if any(a.GetAtomicNum() not in ALLOWED for a in mol.GetAtoms()):
            continue
        todo.append((len(todo), name, smi, n_conf, seed))
    out = []
    with ProcessPoolExecutor(jobs) as ex:
        for r in ex.map(embed_one, todo, chunksize=8):
            if r is not None:
                out.append(r)
            if len(out) >= sample:
                break
    out = out[:sample]
    files = []
    sd_dir = workdir / "sd"
    sd_dir.mkdir(parents=True, exist_ok=True)
    for idx, name, blocks in out:
        p = sd_dir / f"m{idx}.sdf"
        p.write_text("".join(blocks))
        files.append((idx, name, p))
    return files


def read_sd(path):
    sup = Chem.SDMolSupplier(str(path), removeHs=False)
    return list(sup)


# --------------------------------------------------------------------------
# zchem.


def zchem(exe, args, stdin=None):
    r = subprocess.run([exe] + args, capture_output=True, text=True, input=stdin)
    return r.returncode, r.stdout, r.stderr


def feats_of(mol, family=None):
    f = factory()
    if family is None:
        return list(f.GetFeaturesForMol(mol))
    return list(f.GetFeaturesForMol(mol, includeOnly=family))


# --------------------------------------------------------------------------
# (a) pharmacophores.


def topo_dm(mol):
    return Chem.GetDistanceMatrix(mol, False, False, False)


def rd_matches(mol, families, lo, hi, lo2d=None, hi2d=None, use2d=False):
    """RDKit's MatchPharmacophoreToMol + CombiEnum + GetAtomMatch + bounds."""
    from rdkit.Chem.Pharm3D import EmbedLib

    fam_feats = {fam: feats_of(mol, fam) for fam in set(families)}
    lists = []
    for fam in families:
        if not fam_feats[fam]:
            return []
        lists.append(fam_feats[fam])
    dm = topo_dm(mol) if use2d else None
    res = []
    n = len(families)
    for combo in EmbedLib.CombiEnum(lists):
        atom_match = ChemicalFeatures.GetAtomMatch(combo)
        if not atom_match:
            continue
        ok = True
        for i in range(n):
            for j in range(i + 1, n):
                d = (combo[i].GetPos() - combo[j].GetPos()).Length()
                if d < lo[(i, j)] or d > hi[(i, j)]:
                    ok = False
                if use2d:
                    dij = min(dm[a, b] for a in atom_match[i] for b in atom_match[j])
                    if dij < lo2d[(i, j)] or dij > hi2d[(i, j)]:
                        ok = False
            if not ok:
                break
        if ok:
            res.append(tuple(tuple(a) for a in atom_match))
    return res


def parse_zchem_matches(line_assign):
    """`F@1,2 G@3|...` -> list of tuples of atom tuples; families dropped."""
    if not line_assign:
        return []
    out = []
    for m in line_assign.split("|"):
        out.append(tuple(tuple(int(x) for x in f.split("@")[1].split(",")) for f in m.split(" ")))
    return out


def norm(matches):
    return [tuple(tuple(sorted(f)) for f in m) for m in matches]


def pharmacophore_case(exe, rng, ref_mol, targets, tmp, use2d, margin=0.5):
    """targets: list of (label, mol, sd_text). Returns stats dict."""
    feats = feats_of(ref_mol)
    if len(feats) < 3:
        return None
    k = rng.choice([3, 4]) if len(feats) >= 4 else 3
    picked = rng.sample(feats, k)
    families = [f.GetFamily() for f in picked]
    lo, hi, lo2, hi2 = {}, {}, {}, {}
    dm = topo_dm(ref_mol)
    for i in range(k):
        for j in range(i + 1, k):
            d = (picked[i].GetPos() - picked[j].GetPos()).Length()
            lo[(i, j)] = float(f"{max(d - margin, 0.0):.6f}")
            hi[(i, j)] = float(f"{d + margin:.6f}")
            t = min(dm[a, b] for a in picked[i].GetAtomIds() for b in picked[j].GetAtomIds())
            lo2[(i, j)] = max(int(t) - 1, 0)
            hi2[(i, j)] = int(t) + 1
    bounds = ",".join(f"{i}-{j}:{lo[(i, j)]:.6f}-{hi[(i, j)]:.6f}" for (i, j) in lo)
    args = ["pharm3d", "match", "--features", ",".join(families), "--bounds", bounds]
    if use2d:
        args += [
            "--use-2d",
            "--bounds2d",
            ",".join(f"{i}-{j}:{lo2[(i, j)]}-{hi2[(i, j)]}" for (i, j) in lo2),
        ]
    sd = tmp / f"targets_{rng.randrange(1 << 60)}.sdf"
    sd.write_text("".join(t[2] for t in targets))
    code, out, err = zchem(exe, args + [str(sd)])
    sd.unlink()
    stats = Counter()
    if code != 0:
        stats["pharm_fail"] += len(targets)
        print(f"FAIL {args}\n{err}", file=sys.stderr)
        return stats
    rows = [l.split("\t") for l in out.splitlines()[1:]]
    if len(rows) != len(targets):
        stats["pharm_fail"] += len(targets)
        return stats
    for (label, mol, _), row in zip(targets, rows):
        stats["pharm_total"] += 1
        rd = rd_matches(mol, families, lo, hi, lo2, hi2, use2d)
        z = parse_zchem_matches(row[3] if len(row) > 3 else "")
        if rd:
            stats["pharm_nonempty"] += 1
        rn, zn = norm(rd), norm(z)
        if sorted(rn) != sorted(zn):
            stats["pharm_set"] += 1
            if stats["pharm_set"] <= 5:
                print(
                    f"SET {label} {families} {bounds}\n  rdkit {rd}\n  zchem {z}",
                    file=sys.stderr,
                )
        elif rn != zn:
            # The same assignments, listed in another order: the features
            # of a definition come in the order the SMARTS matcher finds
            # them.
            stats["pharm_order"] += 1
        elif rd != z:
            # The same features, the atoms of one listed in another order
            # (the order of the SMARTS match).
            stats["pharm_atom_order"] += 1
    return stats


# --------------------------------------------------------------------------
# (d) embedding.


def centroid_violation(coords, atom_match, lo, hi):
    """Largest amount by which a feature-centroid distance misses its bounds."""
    import numpy as np

    cents = [np.mean([coords[a] for a in atoms], axis=0) for atoms in atom_match]
    worst = 0.0
    for i in range(len(cents)):
        for j in range(i + 1, len(cents)):
            d = float(np.linalg.norm(cents[i] - cents[j]))
            worst = max(worst, lo[(i, j)] - d, d - hi[(i, j)])
    return worst


def embed_case(exe, rng, ref_mol, margin, tmp, count=5, tol=0.1):
    from rdkit import Geometry
    from rdkit.Chem.Pharm3D import EmbedLib, Pharmacophore

    feats = feats_of(ref_mol)
    # Features that share an atom cannot both be in one pharmacophore.
    rng.shuffle(feats)
    picked = []
    for f in feats:
        if any(set(f.GetAtomIds()) & set(g.GetAtomIds()) for g in picked):
            continue
        picked.append(f)
        if len(picked) == 4:
            break
    if len(picked) < 2:
        return None
    k = rng.choice(range(2, len(picked) + 1))
    picked = picked[:k]
    atom_match = [list(f.GetAtomIds()) for f in picked]
    lo, hi = {}, {}
    free = [
        ChemicalFeatures.FreeChemicalFeature(f.GetFamily(), f.GetType(), Geometry.Point3D(*f.GetPos())) for f in picked
    ]
    pc = Pharmacophore.Pharmacophore(free)
    for i in range(k):
        for j in range(i + 1, k):
            d = (picked[i].GetPos() - picked[j].GetPos()).Length()
            lo[(i, j)] = float(f"{max(d - margin, 0.0):.6f}")
            hi[(i, j)] = float(f"{d + margin:.6f}")
            pc.setLowerBound(i, j, lo[(i, j)])
            pc.setUpperBound(i, j, hi[(i, j)])
    st = Counter()
    st["emb_total"] += 1
    mol = Chem.Mol(ref_mol)
    mol.RemoveAllConformers()
    rd_met = 0
    try:
        _bm, embeds, _nfail = EmbedLib.EmbedPharmacophore(mol, atom_match, pc, randomSeed=1, count=count, silent=True)
    except ValueError:
        st["emb_rd_smooth"] += 1
        embeds = []
    for e in embeds:
        st["emb_rd_conf"] += 1
        pos = e.GetConformer().GetPositions()
        if centroid_violation(pos, atom_match, lo, hi) <= tol:
            rd_met += 1
    st["emb_rd_met"] += rd_met

    # zchem reads a SMILES of the same molecule; the atoms in its order.
    smi = Chem.MolToSmiles(mol, canonical=False)
    order = list(mol.GetPropsAsDict(True, True)["_smilesAtomOutputOrder"])
    zidx = {rd: z for z, rd in enumerate(order)}
    zmatch = [[zidx[a] for a in atoms] for atoms in atom_match]
    families = ",".join(f.GetFamily() for f in picked)
    bounds = ",".join(f"{i}-{j}:{lo[(i, j)]:.6f}-{hi[(i, j)]:.6f}" for (i, j) in lo)
    match = ";".join(",".join(str(a) for a in atoms) for atoms in zmatch)
    z_met = 0
    for opt in (True, False):
        args = ["pharm3d", "embed", "--features", families, "--bounds", bounds, "--match", match]
        args += ["--count", str(count), "--seed", "1"]
        if not opt:
            args.append("--no-optimize")
        code, out, err = zchem(exe, args, stdin=f"{smi} case\n")
        pre = "emb_z" if opt else "emb_zdg"
        if code not in (0, 2) or (code == 2 and "contradict" not in err and "no conformer" not in err):
            st["emb_z_fail"] += 1
            print(f"EMBED FAIL {smi} {args}\n{err}", file=sys.stderr)
            continue
        if "contradict" in err:
            if opt:
                st["emb_z_smooth"] += 1
                print(f"EMBED SMOOTH {smi} {families} {bounds} --match {match}", file=sys.stderr)
            continue
        sup = Chem.SDMolSupplier()
        sup.SetData(out, removeHs=False, sanitize=False)
        for m in sup:
            if m is None:
                st["emb_z_fail"] += 1
                continue
            st[pre + "_conf"] += 1
            pos = m.GetConformer().GetPositions()
            if centroid_violation(pos, zmatch, lo, hi) <= tol:
                st[pre + "_met"] += 1
                if opt:
                    z_met += 1
    if rd_met > 0 and z_met == 0:
        st["emb_z_worse"] += 1
        print(f"EMBED WORSE {smi} {families} {bounds} --match {match}", file=sys.stderr)
    return st


# --------------------------------------------------------------------------
# (b) feature maps.


def fm_text(mode, dirmode, params, points):
    lines = [f"ScoreMode={mode}", f"DirScoreMode={dirmode}"]
    if params:
        lines.append("BeginParams")
        for fam, (r, w, prof) in params.items():
            lines.append(f"  family={fam} radius={r!r} width={w!r} profile={prof}")
        lines.append("EndParams")
    lines.append("BeginPoints")
    for fam, pos, wt, dirs in points:
        s = f"  family={fam} pos=({pos[0]!r}, {pos[1]!r}, {pos[2]!r}) weight={wt!r}"
        for d in dirs:
            s += f" dir=({d[0]!r}, {d[1]!r}, {d[2]!r})"
        lines.append(s)
    lines.append("EndPoints")
    return "\n".join(lines) + "\n"


def rd_score(fm_text_, probe_feats, fix_closest):
    fm = FeatMapParser.FeatMapParser(data=fm_text_).Parse()
    probes = list(probe_feats)
    if fix_closest and fm.scoreMode == FeatMaps.FeatMapScoreMode.Closest:
        return score_closest_fixed(fm, probes)
    return fm.ScoreFeats(probes)


def score_closest_fixed(fm, probes):
    """ScoreFeats in Closest mode with the stale `sFeat` replaced by the
    closest map point."""
    tot = 0.0
    for o in probes:
        best, bi = 1000.0, -1
        for si, s in enumerate(fm._feats):
            if s.GetFamily() == o.GetFamily():
                d = s.GetDist2(o)
                if d < best:
                    best, bi = d, si
        if bi > -1:
            tot += fm.GetFeatFeatScore(fm._feats[bi], o, typeMatch=False)
    return tot


def map_case(exe, rng, ref_mol, targets, tmp, tol, mode, profile):
    feats = feats_of(ref_mol)
    if not feats:
        return None
    fams = sorted({f.GetFamily() for f in feats})
    params = {}
    for fam in fams:
        params[fam] = (
            round(rng.uniform(1.0, 3.5), 3),
            round(rng.uniform(0.5, 2.5), 3),
            profile,
        )
    points = []
    for f in feats:
        p = f.GetPos()
        points.append((f.GetFamily(), (p.x, p.y, p.z), round(rng.uniform(0.2, 2.0), 3), []))
    text = fm_text(mode, "Ignore", params, points)
    mp = tmp / f"map_{rng.randrange(1 << 60)}.fm"
    mp.write_text(text)
    sd = tmp / f"probe_{rng.randrange(1 << 60)}.sdf"
    sd.write_text("".join(t[2] for t in targets))
    code, out, err = zchem(exe, ["featmap", "score", "--map", str(mp), str(sd)])
    mp.unlink()
    sd.unlink()
    stats = Counter()
    if code != 0:
        stats["map_fail"] += len(targets)
        print(f"FAIL featmap score {mode} {profile}\n{err}", file=sys.stderr)
        return stats
    rows = [l.split("\t") for l in out.splitlines()[1:]]
    if len(rows) != len(targets):
        stats["map_fail"] += len(targets)
        return stats
    for (label, mol, _), row in zip(targets, rows):
        stats["map_total"] += 1
        probe = feats_of(mol)
        expected = rd_score(text, probe, True)
        z = float(row[2])
        if abs(expected - z) > tol:
            stats["map_score"] += 1
            if stats["map_score"] <= 5:
                print(
                    f"SCORE {label} {mode} {profile}: rdkit {expected} zchem {z}",
                    file=sys.stderr,
                )
        if mode == "Closest":
            raw = rd_score(text, probe, False) if probe_ok_closest(text, probe) else expected
            if abs(raw - expected) > 1e-9:
                stats["map_closest_rdkit"] += 1
    return stats


def probe_ok_closest(text, probe):
    try:
        rd_score(text, probe, False)
        return True
    except Exception:
        return False


def map_ref_case(exe, rng, ref_path, ref_mol, targets, tmp, tol):
    mode = rng.choice(["all", "closest", "best"])
    profile = rng.choice(["gaussian", "triangle", "box"])
    radius = round(rng.uniform(1.0, 3.5), 3)
    width = round(rng.uniform(0.5, 2.5), 3)
    weight = round(rng.uniform(0.3, 2.0), 3)
    sd = tmp / f"probe_{rng.randrange(1 << 60)}.sdf"
    sd.write_text("".join(t[2] for t in targets))
    code, out, err = zchem(
        exe,
        [
            "featmap",
            "score",
            "--ref",
            str(ref_path),
            "--mode",
            mode,
            "--profile",
            profile,
            "--radius",
            str(radius),
            "--width",
            str(width),
            "--weight",
            str(weight),
            str(sd),
        ],
    )
    sd.unlink()
    stats = Counter()
    if code != 0:
        stats["map_fail"] += len(targets)
        print(f"FAIL featmap --ref\n{err}", file=sys.stderr)
        return stats
    # RDKit map from all conformer-0... the reference file's every record.
    ref_feats = []
    for m in read_sd(ref_path):
        ref_feats.extend(feats_of(m))
    pname = {"gaussian": "Gaussian", "triangle": "Triangle", "box": "Box"}[profile]
    params = dict.fromkeys(FAMILIES, (radius, width, pname))
    points = [(f.GetFamily(), tuple(f.GetPos()), weight, []) for f in ref_feats]
    text = fm_text(mode.capitalize(), "Ignore", params, points)
    rows = [l.split("\t") for l in out.splitlines()[1:]]
    for (label, mol, _), row in zip(targets, rows):
        stats["map_ref_total"] += 1
        expected = rd_score(text, feats_of(mol), True)
        if abs(expected - float(row[2])) > tol:
            stats["map_ref"] += 1
            if stats["map_ref"] <= 5:
                print(
                    f"REF {label} {mode} {profile}: rdkit {expected} zchem {row[2]}",
                    file=sys.stderr,
                )
    return stats


# --------------------------------------------------------------------------
# (c) text format and utilities.


def fm_signature(fm):
    sig = [fm.scoreMode, fm.dirScoreMode]
    for fam in sorted(fm.params):
        p = fm.params[fam]
        sig.append((fam, p.radius, p.width, p.featProfile))
    for p in fm.GetFeatures():
        pos = p.GetPos()
        sig.append(
            (
                p.GetFamily(),
                pos.x,
                pos.y,
                pos.z,
                p.weight,
                tuple(tuple(d) for d in p.featDirs),
            )
        )
    return sig


def random_text(rng, with_dirs=True):
    fams = rng.sample(FAMILIES, rng.randint(2, 4))
    lines = ["# a map", ""]
    lines.append(
        rng.choice(["ScoreMode=", "scoremode = ", "SCOREMODE= "])
        + rng.choice(["All", "Closest", "Best"])
        + "  # trailing"
    )
    lines.append(
        rng.choice(["DirScoreMode=", "dirscoremode ="]) + rng.choice(["Ignore", "DotFullRange", "DotPosRange"])
    )
    lines.append(rng.choice(["BeginParams", "beginparams"]))
    for fam in fams:
        bits = [f"family={fam}"]
        if rng.random() < 0.8:
            bits.append(f"radius = {rng.uniform(1, 4):.4f}")
        if rng.random() < 0.8:
            bits.append(f"width={rng.uniform(0.3, 3):.3f}")
        if rng.random() < 0.8:
            bits.append(f"profile={rng.choice(['Gaussian', 'Triangle', 'Box'])}")
        lines.append("   " + "  ".join(bits))
    lines.append("EndParams")
    lines.append(rng.choice(["BeginPoints", "BEGINPOINTS"]))
    for _ in range(rng.randint(3, 12)):
        fam = rng.choice(fams)
        x, y, z = (round(rng.uniform(-6, 6), 3) for _ in range(3))
        pos = rng.choice([f"({x}, {y}, {z})", f"({x},{y},{z})", f"{x},{y},{z}"])
        bits = [f"family={fam}", f"pos={pos}", f"weight={rng.uniform(0.1, 2):.3f}"]
        if with_dirs:
            for _ in range(rng.choice([0, 0, 1, 2])):
                bits.append(f"dir=({rng.randint(-1, 1)}, {rng.randint(-1, 1)}, {rng.randint(0, 1)})")
        lines.append("  " + " ".join(bits))
    lines.append("EndPoints")
    return "\n".join(lines) + "\n"


def text_case(exe, rng, tmp):
    stats = Counter()
    text = random_text(rng)
    fm = FeatMapParser.FeatMapParser(data=text).Parse()
    p = tmp / f"t_{rng.randrange(1 << 60)}.fm"
    p.write_text(text)
    code, out, err = zchem(exe, ["featmap", "write", "--map", str(p)])
    p.unlink()
    stats["text_total"] += 1
    if code != 0:
        stats["text_diff"] += 1
        print(f"TEXT fail {err}\n{text}", file=sys.stderr)
        return stats
    fm2 = FeatMapParser.FeatMapParser(data=out).Parse()
    if fm_signature(fm) != fm_signature(fm2):
        stats["text_diff"] += 1
        if stats["text_diff"] <= 3:
            print(f"TEXT differ\n{text}\n--\n{out}", file=sys.stderr)
    return stats


def merge_case(exe, rng, tmp):
    stats = Counter()
    fams = rng.sample(FAMILIES, 3)

    def one():
        params = {
            f: (
                round(rng.uniform(1, 3), 3),
                round(rng.uniform(0.5, 2), 3),
                rng.choice(["Gaussian", "Triangle", "Box"]),
            )
            for f in fams
        }
        pts = []
        for _ in range(rng.randint(4, 14)):
            pts.append(
                (
                    rng.choice(fams),
                    tuple(round(rng.uniform(-3, 3), 3) for _ in range(3)),
                    round(rng.uniform(0.2, 2), 3),
                    [],
                )
            )
        return fm_text("All", "Ignore", params, pts)

    t1, t2 = one(), one()
    metric = rng.choice(["distance", "overlap"])
    tol = round(rng.uniform(0.8, 2.0), 2) if metric == "distance" else round(rng.uniform(0.05, 0.5), 3)
    method = rng.choice(["weighted_average", "average", "use_larger"])
    two = rng.random() < 0.5
    p1, p2 = (
        tmp / f"a_{rng.randrange(1 << 60)}.fm",
        tmp / f"b_{rng.randrange(1 << 60)}.fm",
    )
    p1.write_text(t1)
    p2.write_text(t2)
    mm = {
        "weighted_average": FeatMapUtils.MergeMethod.WeightedAverage,
        "average": FeatMapUtils.MergeMethod.Average,
        "use_larger": FeatMapUtils.MergeMethod.UseLarger,
    }[method]
    mt = {
        "distance": FeatMapUtils.MergeMetric.Distance,
        "overlap": FeatMapUtils.MergeMetric.Overlap,
    }[metric]
    fm1 = FeatMapParser.FeatMapParser(data=t1).Parse()
    fm2 = FeatMapParser.FeatMapParser(data=t2).Parse()
    args = [
        "featmap",
        "merge",
        "--metric",
        metric,
        "--tol",
        str(tol),
        "--method",
        method,
        "--map",
        str(p1),
    ]
    n_in = fm1.GetNumFeatures() + (fm2.GetNumFeatures() if two else 0)
    if two:
        args += ["--map2", str(p2)]
        res = FeatMapUtils.CombineFeatMaps(fm1, fm2, mergeMetric=mt, mergeTol=tol)
        # CombineFeatMaps merges with the default method (weighted average).
        if method != "weighted_average":
            args[args.index(method)] = "weighted_average"
    else:
        FeatMapUtils.MergeFeatPoints(fm1, mergeMetric=mt, mergeTol=tol, mergeMethod=mm)
        res = fm1
    code, out, err = zchem(exe, args)
    p1.unlink()
    p2.unlink()
    stats["merge_total"] += 1
    if res.GetNumFeatures() < n_in:
        stats["merge_merged"] += 1
    if code != 0:
        stats["merge_diff"] += 1
        print(f"MERGE fail {args}\n{err}", file=sys.stderr)
        return stats
    z = FeatMapParser.FeatMapParser(data=out).Parse()
    a, b = fm_signature(res), fm_signature(z)
    ok = len(a) == len(b)
    if ok:
        for x, y in zip(a, b):
            if isinstance(x, tuple) and len(x) >= 5 and isinstance(y, tuple):
                if x[0] != y[0] or any(abs(u - v) > 1e-9 for u, v in zip(x[1:5], y[1:5])):
                    ok = False
            elif isinstance(x, tuple) and len(x) == 4:
                if x[0] != y[0] or any(abs(u - v) > 1e-12 for u, v in zip(x[1:3], y[1:3])) or x[3] != y[3]:
                    ok = False
    if not ok:
        stats["merge_diff"] += 1
        if stats["merge_diff"] <= 3:
            print(
                f"MERGE differ {args}\n{t1}\n{t2}\n-- rdkit\n{fm_text_of(res)}\n-- zchem\n{out}",
                file=sys.stderr,
            )
    return stats


def fm_text_of(fm):
    return str(fm)


def write_ref_case(exe, ref_path, tmp, weight=1.25):
    stats = Counter()
    code, out, err = zchem(
        exe,
        [
            "featmap",
            "write",
            "--ref",
            str(ref_path),
            "--weight",
            str(weight),
            "--radius",
            "2.0",
            "--width",
            "1.5",
            "--profile",
            "triangle",
            "--mode",
            "best",
        ],
    )
    if code != 0:
        stats["write_ref_diff"] += 1
        print(f"WRITE fail {err}", file=sys.stderr)
        return stats
    fm = FeatMapParser.FeatMapParser(data=out).Parse()
    exp = []
    for m in read_sd(ref_path):
        for f in feats_of(m):
            exp.append((f.GetFamily(), tuple(f.GetPos()), weight))
    got = [(p.GetFamily(), tuple(p.GetPos()), p.weight) for p in fm.GetFeatures()]
    # As a multiset: the features of a definition come in the order of the
    # SMARTS matcher.
    key = lambda t: (t[0], round(t[1][0], 6), round(t[1][1], 6), round(t[1][2], 6))
    exp.sort(key=key)
    got.sort(key=key)
    ok = len(exp) == len(got) and all(
        a[0] == b[0] and a[2] == b[2] and all(abs(u - v) < 1e-9 for u, v in zip(a[1], b[1])) for a, b in zip(exp, got)
    )
    ok = ok and fm.scoreMode == FeatMaps.FeatMapScoreMode.Best
    ok = ok and all(
        p.radius == 2.0 and p.width == 1.5 and p.featProfile == FeatMaps.FeatMapParams.FeatProfile.Triangle
        for p in fm.params.values()
    )
    stats["write_ref_total"] += 1
    if not ok:
        stats["write_ref_diff"] += 1
    return stats


# --------------------------------------------------------------------------


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", nargs="?", default=DEFAULT_INPUT)
    ap.add_argument("--zchem", default=str(ROOT / "zig-out/bin/zchem"))
    ap.add_argument("--sample", type=int, default=1000)
    ap.add_argument("--max-heavy", type=int, default=40)
    ap.add_argument("--conformers", type=int, default=3)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--others", type=int, default=4, help="other molecules per pharmacophore")
    ap.add_argument("--tol", type=float, default=1e-6)
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--workdir", default=str(ROOT / "work/pharm3d"))
    ap.add_argument("--reuse", action="store_true", help="reuse the SD files in the work directory")
    ap.add_argument("--embed-every", type=int, default=3, help="embedding test on every K-th molecule (0: none)")
    ap.add_argument("--embed-margin", type=float, default=0.5)
    ap.add_argument("--only-embed", action="store_true", help="run part (d) only")
    args = ap.parse_args()

    workdir = Path(args.workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    tmp = workdir / "tmp"
    tmp.mkdir(exist_ok=True)
    exe = args.zchem
    if args.reuse and (workdir / "sd").exists():
        files = [(int(p.stem[1:]), p.stem, p) for p in sorted((workdir / "sd").glob("m*.sdf"))][: args.sample]
    else:
        files = load_set(
            args.input,
            args.sample,
            args.max_heavy,
            args.conformers,
            args.seed,
            workdir,
            args.jobs,
        )
    print(f"molecules: {len(files)}", file=sys.stderr)
    mols = {}
    texts = {}
    for idx, _name, p in files:
        ms = read_sd(p)
        if any(m is None for m in ms):
            continue
        mols[idx] = ms
        blocks = p.read_text().split("$$$$\n")
        texts[idx] = [b + "$$$$\n" for b in blocks if b.strip()]
    idxs = sorted(mols)
    paths = {idx: p for idx, _, p in files}
    totals = Counter()

    def work(idx):
        rng = random.Random(args.seed * 1000003 + idx)
        st = Counter()
        ms, tx = mols[idx], texts[idx]
        ref = ms[0]
        others = rng.sample(idxs, min(args.others, len(idxs)))
        others = [o for o in others if o != idx]
        targets = [(f"m{idx}_c{k}", ms[k], tx[k]) for k in range(1, len(ms))]
        targets += [(f"m{o}_c0", mols[o][0], texts[o][0]) for o in others]
        if args.embed_every > 0 and idx % args.embed_every == 0:
            r = embed_case(exe, random.Random(args.seed * 7919 + idx), ref, args.embed_margin, tmp)
            if r:
                st.update(r)
        if args.only_embed:
            return st
        for use2d in (False, True):
            for margin in (0.5, 2.0):
                r = pharmacophore_case(exe, rng, ref, targets, tmp, use2d, margin)
                if r:
                    st.update(r)
        for mode in ("All", "Best", "Closest"):
            for profile in ("Gaussian", "Triangle", "Box"):
                if rng.random() < 0.34:
                    r = map_case(exe, rng, ref, targets, tmp, args.tol, mode, profile)
                    if r:
                        st.update(r)
        r = map_ref_case(exe, rng, paths[idx], ref, targets, tmp, args.tol)
        if r:
            st.update(r)
        if idx % 5 == 0:
            st.update(text_case(exe, rng, tmp))
            for _ in range(3):
                st.update(merge_case(exe, rng, tmp))
            st.update(write_ref_case(exe, paths[idx], tmp))
        return st

    with ThreadPoolExecutor(args.jobs) as ex:
        for st in ex.map(work, idxs):
            totals.update(st)

    cols = [
        "pharm_total",
        "pharm_nonempty",
        "pharm_set",
        "pharm_order",
        "pharm_atom_order",
        "pharm_fail",
        "map_total",
        "map_score",
        "map_fail",
        "map_closest_rdkit",
        "map_ref_total",
        "map_ref",
        "text_total",
        "text_diff",
        "write_ref_total",
        "write_ref_diff",
        "merge_total",
        "merge_merged",
        "merge_diff",
        "emb_total",
        "emb_rd_smooth",
        "emb_z_smooth",
        "emb_rd_conf",
        "emb_rd_met",
        "emb_z_conf",
        "emb_z_met",
        "emb_zdg_conf",
        "emb_zdg_met",
        "emb_z_worse",
        "emb_z_fail",
    ]
    print("molecules", len(idxs))
    for c in cols:
        print(f"{c}\t{totals.get(c, 0)}")
    bad = sum(
        totals.get(c, 0)
        for c in [
            "pharm_set",
            "pharm_fail",
            "map_score",
            "map_fail",
            "map_ref",
            "text_diff",
            "write_ref_diff",
            "merge_diff",
            "emb_z_fail",
        ]
    )
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
