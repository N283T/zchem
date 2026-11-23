#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit", "numpy"]
# ///
"""Torsion fingerprints, ETKDG torsion preferences and Open3DAlign against RDKit.

The molecules are a random sample (`--sample`) of the ordinary organic
molecules of the input file: H, B, C, N, O, F, Si, P, S, Cl, Br and I only,
one fragment, at most `--max-heavy` heavy atoms.

`tfd`: RDKit embeds each molecule twice (ETKDGv3, hydrogens as atoms) and
writes the first conformer to one SD file and the second, atoms shuffled, to
another. Both toolkits read those files (hydrogens kept) and compute the
torsion lists, weights, angles and the TFD between the two records
(`GetTFDBetweenMolecules`, `zchem tfd --details`), under four settings:
the defaults, `--no-weights --max-dev spec`, `--symm-radius 1` and
`--keep-colinear`. Columns, per setting:

  pairs        molecule pairs compared
  rd_fail      RDKit raises (no central bond: no atom with two heavy
               neighbours next to another); zchem must fail on the same
  z_fail       zchem fails where RDKit does not
  lists        torsion lists differ (quartets of a bond as a set, rings by
               their atoms; the normalization within 1e-6)
  weights      a weight differs by more than 1e-4
  angles       an angle differs by more than 1e-4 degrees
  tfd          the TFD differs by more than 1e-4
  mapping      the TFD differs, but another match of the reference onto the
               probe gives zchem's value in RDKit: the two toolkits take
               different first matches in a symmetric molecule

`matrix`: `--matrix` molecules get five conformers each, written as the
records of one SD file; `zchem tfd FILE` against `GetTFDMatrix`. `differ`
counts molecules with an entry more than 1e-4 away.

`prefs`: ETKDG's experimental torsions, `rdDistGeom.GetExperimentalTorsions`
(ETKDGv3 and srETKDGv3 parameters, hydrogens added) against `zchem embed
--exp-torsions`, keyed by the central bond:

  terms        RDKit's torsions
  differ       molecules with any of the next three
  only_rdkit, only_zchem   bonds with a torsion in one toolkit only
  pattern      the same bond, another pattern
  atoms        the same bond and pattern, other end atoms (another match of
               the pattern; informational)
  params       RDKit's SMARTS, signs or force constants differ from zchem's
               table entry of that index

`quality`: conformers of `--quality` molecules from `zchem embed` with
`--torsions zchem` and `etkdg_v3`, with and without the UFF step (`_dg`),
and RDKit's first ETKDGv3 conformer (`rdkit_dg`) and the lowest UFF energy
of `--rd-confs` ETKDGv3 conformers each UFF-optimized (`rdkit_best`, the
reference). Per configuration: molecules embedded and failed, stereo read
back by RDKit that differs from the input (canonical SMILES and InChI),
conformers with a bond more than 0.1 A off its UFF length, an angle more
than 20 degrees off, a contact below 1.5 A; the UFF energy per heavy atom
above RDKit's conformer of the same stage, the TFD and the heavy-atom RMSD
to the reference (median and 95th percentile), and the seconds taken.

`o3a`: `--o3a` pairs of similar molecules (Morgan Tanimoto 0.4 to 0.95),
each an MMFF-optimized ETKDGv3 conformer; `rdMolAlign.GetO3A` and
`GetCrippenO3A` against `zchem align --o3a|--crippen --table`. `matches`
counts pairs whose matched atoms differ, `score` scores more than 1e-5
(relative) apart, `rmsd` RMSDs more than 1e-4 A apart, `worse` pairs where
zchem's score is lower by more than 0.01.

Rows behind each count are written to `--out`.

Usage:
    uv run scripts/compare_torsions.py FILE.smi [--sample N] [--zchem PATH]
        [--out DIR] [--parts tfd,matrix,prefs,quality,o3a] [--quality N]
        [--rd-confs N] [--processes N] [--o3a N]
"""

from __future__ import annotations

import argparse
import random
import subprocess
import sys
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDistGeom
from rdkit.Chem import TorsionFingerprints as TF

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare_embed as ce  # noqa: E402 - the helpers of the embedding test

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}


def choose(path: Path, sample: int, max_heavy: int, seed: int) -> list[tuple[str, str]]:
    """(SMILES, name) of ordinary organic molecules, a random sample."""
    lines = [ln.split() for ln in path.read_text().splitlines() if ln.strip()]
    random.Random(seed).shuffle(lines)
    chosen: list[tuple[str, str]] = []
    for f in lines:
        if len(chosen) >= sample:
            break
        if "." in f[0]:
            continue
        mol = Chem.MolFromSmiles(f[0])
        if mol is None:
            continue
        heavy = mol.GetNumHeavyAtoms()
        if heavy < 2 or heavy > max_heavy:
            continue
        if any(a.GetAtomicNum() not in ORGANIC for a in mol.GetAtoms()):
            continue
        if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
            continue
        chosen.append((f[0], f[1] if len(f) > 1 else ""))
    return chosen


def run(
    cmd: list[str], stdin: str | None = None, timeout: int = 7200
) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        cmd, input=stdin, capture_output=True, text=True, timeout=timeout
    )


def write_rows(path: Path, header: str, rows: list[str]) -> None:
    path.write_text(header + "\n" + "".join(r + "\n" for r in rows))


def etkdg(seed: int) -> AllChem.EmbedParameters:
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    return params


def block(mol: Chem.Mol, conf_id: int, name: str) -> str:
    m = Chem.Mol(mol, confId=conf_id) if False else Chem.Mol(mol)
    conf = Chem.Conformer(mol.GetConformer(conf_id))
    m.RemoveAllConformers()
    m.AddConformer(conf, assignId=True)
    m.SetProp("_Name", name)
    return Chem.MolToMolBlock(m) + "$$$$\n"


# ---------------------------------------------------------------------------
# TFD


SETTINGS = [
    ("default", [], {}),
    (
        "spec_noweights",
        ["--no-weights", "--max-dev", "spec"],
        {"useWeights": False, "maxDev": "spec"},
    ),
    ("radius1", ["--symm-radius", "1"], {"symmRadius": 1}),
    ("colinear", ["--keep-colinear"], {"ignoreColinearBonds": False}),
]


def angle_diff(a: float, b: float) -> float:
    d = abs(a - b) % 360.0
    return min(d, 360.0 - d)


def rdkit_details(ref: Chem.Mol, probe: Chem.Mol, kw: dict):
    """RDKit's torsion lists, weights, angles of both and TFD."""
    max_dev = kw.get("maxDev", "equal")
    radius = kw.get("symmRadius", 2)
    colinear = kw.get("ignoreColinearBonds", True)
    use_weights = kw.get("useWeights", True)
    tl, tlr = TF.CalculateTorsionLists(
        ref, maxDev=max_dev, symmRadius=radius, ignoreColinearBonds=colinear
    )
    weights = (
        TF.CalculateTorsionWeights(ref, ignoreColinearBonds=colinear)
        if use_weights
        else None
    )
    probe2 = TF._getSameAtomOrder(ref, probe)
    a1 = TF.CalculateTorsionAngles(ref, tl, tlr)
    a2 = TF.CalculateTorsionAngles(probe2, tl, tlr)
    value = TF.GetTFDBetweenMolecules(
        ref,
        probe,
        useWeights=use_weights,
        maxDev=max_dev,
        symmRadius=radius,
        ignoreColinearBonds=colinear,
    )
    return tl, tlr, weights, a1, a2, value


def parse_details(fields: list[str]):
    """zchem's torsions [(ring, [quartets], maxdev)], weights, angles."""
    torsions = []
    if fields[0]:
        for item in fields[0].split(" "):
            ring = item.startswith("r")
            body, dev = item.lstrip("r").rsplit(":", 1)
            quartets = [tuple(int(x) for x in q.split("-")) for q in body.split(",")]
            torsions.append((ring, quartets, float(dev)))
    weights = [float(x) for x in fields[1].split()] if fields[1] else None
    a1 = [float(x) for x in fields[2].split()] if fields[2] else []
    a2 = [float(x) for x in fields[3].split()] if fields[3] else []
    return torsions, weights, a1, a2


def compare_pair(rd, z) -> list[str]:
    """Which checks fail for one pair."""
    tl, tlr, rweights, ra1, ra2, rvalue = rd
    zvalue, (ztors, zweights, za1, za2) = z
    bad = []
    znon = [t for t in ztors if not t[0]]
    zring = [t for t in ztors if t[0]]
    # Angles of zchem, split per torsion.
    zang1, zang2, k = [], [], 0
    for t in ztors:
        width = 1 if t[0] else len(t[1])
        zang1.append(za1[k : k + width])
        zang2.append(za2[k : k + width])
        k += width
    lists_ok = len(znon) == len(tl) and len(zring) == len(tlr)
    if lists_ok:
        for (q, dev), zt in zip(tl, znon):
            if sorted(tuple(x) for x in q) != sorted(zt[1]) or abs(dev - zt[2]) > 1e-6:
                lists_ok = False
    # Rings paired by atom set.
    ring_map = {}
    if lists_ok:
        zkeys = [frozenset(a for q in zt[1] for a in q) for zt in zring]
        for i, (q, dev) in enumerate(tlr):
            key = frozenset(a for x in q for a in x)
            if key not in zkeys:
                lists_ok = False
                break
            j = zkeys.index(key)
            ring_map[i] = j
            if abs(dev - zring[j][2]) > 1e-6:
                lists_ok = False
    if not lists_ok:
        return ["lists"]
    # Order: zchem's index of RDKit's torsion i.
    order = list(range(len(tl))) + [len(tl) + ring_map[i] for i in range(len(tlr))]
    if rweights is not None:
        if zweights is None or len(zweights) != len(rweights):
            bad.append("weights")
        elif any(
            abs(rweights[i] - zweights[order[i]]) > 1e-4 for i in range(len(rweights))
        ):
            bad.append("weights")
    # The reference's angles; the probe's depend on which match maps it
    # onto the reference, which the TFD check below sorts out.
    for i, (vals, _) in enumerate(ra1):
        if not same_angles(vals, zang1[order[i]]):
            bad.append("angles")
            break
    if abs(rvalue - zvalue) > 1e-4:
        bad.append("tfd")
    return bad


def same_angles(a: list[float], b: list[float]) -> bool:
    """The same angles in any order, to 1e-4 degrees."""
    if len(a) != len(b):
        return False
    rest = list(b)
    for x in a:
        hit = next((k for k, y in enumerate(rest) if angle_diff(x, y) <= 1e-4), None)
        if hit is None:
            return False
        rest.pop(hit)
    return True


def tfd_any_match(ref: Chem.Mol, probe: Chem.Mol, kw: dict, value: float) -> bool:
    """Whether some match of the reference onto the probe gives `value`:
    RDKit takes the first match, zchem its own first, and in a symmetric
    molecule they can pair different bonds."""
    # Torsions are measured between heavy atoms only, so the matches of the
    # heavy atoms are the ones that matter (with hydrogens there are far
    # too many).
    ref_heavy = [a.GetIdx() for a in ref.GetAtoms() if a.GetAtomicNum() != 1]
    probe_heavy = [a.GetIdx() for a in probe.GetAtoms() if a.GetAtomicNum() != 1]
    ref_h = Chem.RemoveHs(ref)
    probe_h = Chem.RemoveHs(probe)
    if ref_h.GetNumAtoms() != len(ref_heavy) or probe_h.GetNumAtoms() != len(
        probe_heavy
    ):
        return False
    for match in probe_h.GetSubstructMatches(ref_h, uniquify=False, maxMatches=20000):
        m = Chem.Mol(ref)
        conf = m.GetConformer()
        pc = probe.GetConformer()
        for i, j in enumerate(match):
            conf.SetAtomPosition(ref_heavy[i], pc.GetAtomPosition(probe_heavy[j]))
        got = TF.GetTFDBetweenMolecules(
            ref,
            m,
            useWeights=kw.get("useWeights", True),
            maxDev=kw.get("maxDev", "equal"),
            symmRadius=kw.get("symmRadius", 2),
            ignoreColinearBonds=kw.get("ignoreColinearBonds", True),
        )
        if abs(got - value) <= 1e-4:
            return True
    return False


def part_tfd(chosen, args, out: Path) -> None:
    rng = random.Random(args.seed)
    ref_blocks, probe_blocks, rd_mols = [], [], []
    for idx, (smi, _) in enumerate(chosen):
        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        cids = list(AllChem.EmbedMultipleConfs(mol, 2, etkdg(0xF00D + idx)))
        if len(cids) < 2:
            continue
        perm = list(range(mol.GetNumAtoms()))
        rng.shuffle(perm)
        ref_text = block(mol, cids[0], str(idx))
        shuffled = Chem.RenumberAtoms(mol, perm)
        probe_text = block(shuffled, cids[1], str(idx))
        ref_blocks.append(ref_text)
        probe_blocks.append(probe_text)
    (out / "tfd_ref.sdf").write_text("".join(ref_blocks))
    (out / "tfd_probe.sdf").write_text("".join(probe_blocks))
    refs = list(Chem.SDMolSupplier(str(out / "tfd_ref.sdf"), removeHs=False))
    probes = list(Chem.SDMolSupplier(str(out / "tfd_probe.sdf"), removeHs=False))

    print(
        f"{'setting':16s} {'pairs':>6s} {'rd_fail':>8s} {'z_fail':>7s} {'lists':>6s} {'weights':>8s} {'angles':>7s} {'tfd':>5s} {'mapping':>8s}"
    )
    for name, flags, kw in SETTINGS:
        proc = run(
            [
                args.zchem,
                "tfd",
                "--details",
                *flags,
                str(out / "tfd_ref.sdf"),
                str(out / "tfd_probe.sdf"),
            ]
        )
        lines = proc.stdout.splitlines()
        counts = {
            k: 0
            for k in (
                "pairs",
                "rd_fail",
                "z_fail",
                "lists",
                "weights",
                "angles",
                "tfd",
                "mapping",
            )
        }
        rows = []
        for i, (ref, probe) in enumerate(zip(refs, probes)):
            fields = lines[i].split("\t") if i < len(lines) else [""]
            title = ref.GetProp("_Name")
            counts["pairs"] += 1
            try:
                rd = rdkit_details(ref, probe, kw)
            except Exception as e:  # noqa: BLE001 - RDKit's script raises plain exceptions
                counts["rd_fail"] += 1
                if fields[0] != "":
                    rows.append(f"rd_fail_z_ok\t{title}\t{type(e).__name__}")
                continue
            if fields[0] == "" or len(fields) < 6:
                counts["z_fail"] += 1
                rows.append(f"z_fail\t{title}")
                continue
            z = (float(fields[0]), parse_details(fields[2:6]))
            for b in compare_pair(rd, z):
                if b == "tfd" and tfd_any_match(ref, probe, kw, z[0]):
                    b = "mapping"
                counts[b] += 1
                rows.append(
                    f"{b}\t{title}\t{rd[5]:.6f}\t{z[0]:.6f}\t{Chem.MolToSmiles(Chem.RemoveHs(ref))}"
                )
        write_rows(out / f"tfd_{name}.tsv", "check\tname\trdkit\tzchem\tsmiles", rows)
        print(
            f"{name:16s} "
            + " ".join(
                f"{counts[k]:>{w}d}" for k, w in zip(counts, (6, 8, 7, 6, 8, 7, 5, 8))
            )
        )


def part_matrix(chosen, args, out: Path) -> None:
    differ = 0
    tested = 0
    rows = []
    for idx, (smi, _) in enumerate(chosen[: args.matrix]):
        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        cids = list(AllChem.EmbedMultipleConfs(mol, 5, etkdg(0xBEEF + idx)))
        if len(cids) < 5:
            continue
        path = out / "tfd_matrix.sdf"
        path.write_text("".join(block(mol, c, f"{idx}_{c}") for c in cids))
        confs = list(Chem.SDMolSupplier(str(path), removeHs=False))
        multi = Chem.Mol(confs[0])
        multi.RemoveAllConformers()
        for c in confs:
            multi.AddConformer(Chem.Conformer(c.GetConformer()), assignId=True)
        try:
            expected = TF.GetTFDMatrix(multi)
        except Exception:  # noqa: BLE001
            continue
        tested += 1
        proc = run([args.zchem, "tfd", str(path)])
        got = [float(x) for x in proc.stdout.split()]
        if len(got) != len(expected) or any(
            abs(a - b) > 1e-4 for a, b in zip(got, expected)
        ):
            differ += 1
            rows.append(f"{idx}\t{smi}\t{expected}\t{got}")
    write_rows(out / "tfd_matrix.tsv", "index\tsmiles\trdkit\tzchem", rows)
    print(f"matrix: tested {tested} differ {differ}")


# ---------------------------------------------------------------------------
# Experimental torsion preferences


def zchem_table(path: Path) -> list[tuple[str, list[int], list[float]]]:
    """The patterns of src/embed_torsions_data.zig in table order:
    version 2, small rings, macrocycles."""
    import re

    text = path.read_text()
    tables = {}
    for name, body in re.findall(
        r"pub const (\w+) = \[_\]Entry\{\n(.*?)\n\};", text, flags=re.S
    ):
        rows = []
        for m in re.finditer(
            r'\.smarts = "((?:[^"\\]|\\.)*)", \.signs = \.\{ ([^}]*) \}, \.v = \.\{ ([^}]*) \}',
            body,
        ):
            smarts = m.group(1).replace('\\"', '"').replace("\\\\", "\\")
            rows.append(
                (
                    smarts,
                    [int(x) for x in m.group(2).split(",")],
                    [float(x) for x in m.group(3).split(",")],
                )
            )
        tables[name] = rows
    return tables["v2"], tables["small_rings"], tables["macrocycles"]


def part_prefs(chosen, args, out: Path, small_rings: bool) -> None:
    """GetExperimentalTorsions against `zchem embed --exp-torsions`."""
    v2, sr, mc = zchem_table(Path("src/embed_torsions_data.zig"))
    table = v2 + (sr if small_rings else mc)
    params = AllChem.srETKDGv3() if small_rings else AllChem.ETKDGv3()
    name = "sr_etkdg_v3" if small_rings else "etkdg_v3"
    smi = "".join(f"{s}\t{i}\n" for i, (s, _) in enumerate(chosen))
    proc = run(
        [
            args.zchem,
            "embed",
            "--smiles-dialect",
            "rdkit",
            "--exp-torsions",
            "--torsions",
            name,
        ],
        stdin=smi,
    )
    zlines = proc.stdout.splitlines()
    counts = {
        k: 0
        for k in (
            "molecules",
            "terms",
            "differ",
            "only_rdkit",
            "only_zchem",
            "pattern",
            "atoms",
            "params",
            "hcount",
        )
    }
    rows = []
    for i, (s, _) in enumerate(chosen):
        mol = Chem.AddHs(Chem.MolFromSmiles(s))
        counts["molecules"] += 1
        rd = {}
        for d in rdDistGeom.GetExperimentalTorsions(mol, params):
            a = tuple(d["atomIndices"])
            rd[frozenset(a[1:3])] = (d["torsionIndex"], a)
            entry = table[d["torsionIndex"]] if d["torsionIndex"] < len(table) else None
            if (
                entry is None
                or entry[0] != d["smarts"]
                or list(entry[1]) != list(d["signs"])
                or any(abs(x - y) > 1e-9 for x, y in zip(entry[2], d["V"]))
            ):
                counts["params"] += 1
                rows.append(f"params\t{i}\t{d['torsionIndex']}\t{d['smarts']}")
        fields = zlines[i].split("\t") if i < len(zlines) else [""]
        z = {}
        if fields[0]:
            for item in fields[0].split(" "):
                bond, pattern, atoms = item.split(":")
                a = tuple(int(x) for x in atoms.split("-"))
                z[frozenset(a[1:3])] = (int(pattern), a)
        counts["terms"] += len(rd)
        bad = False
        for key in rd.keys() - z.keys():
            counts["only_rdkit"] += 1
            bad = True
            p = rd[key][0]
            rows.append(f"only_rdkit\t{i}\t{rd[key][1]}\t{p}\t{table[p][0]}\t{s}")
        for key in z.keys() - rd.keys():
            counts["only_zchem"] += 1
            bad = True
            p = z[key][0]
            rows.append(f"only_zchem\t{i}\t{z[key][1]}\t{p}\t{table[p][0]}\t{s}")
        for key in rd.keys() & z.keys():
            if rd[key][0] != z[key][0]:
                counts["pattern"] += 1
                bad = True
                rows.append(
                    f"pattern\t{i}\t{rd[key]}\t{z[key]}\t{table[rd[key][0]][0]}\t{table[z[key][0]][0]}\t{s}"
                )
            elif rd[key][1] != z[key][1]:
                # The same pattern on the same bond from another match: a
                # torsion through other end atoms.
                counts["atoms"] += 1
                rows.append(
                    f"atoms\t{i}\t{rd[key]}\t{z[key]}\t{table[rd[key][0]][0]}\t{s}"
                )
        counts["differ"] += bad
    write_rows(
        out / f"prefs_{name}.tsv", "check\tindex\trdkit\tzchem\tsmarts\tsmiles", rows
    )
    print(
        f"prefs {name}: "
        + " ".join(f"{k} {v}" for k, v in counts.items() if k != "hcount")
    )


# ---------------------------------------------------------------------------
# Conformer quality


def rdkit_reference(job):
    """RDKit's conformers of one molecule: the first ETKDGv3 conformer as it
    comes out of distance geometry, and the lowest UFF energy of
    `n` ETKDGv3 conformers, each optimized."""
    idx, smi, n = job
    RDLogger.DisableLog("rdApp.*")
    mol = Chem.AddHs(Chem.MolFromSmiles(smi))
    params = etkdg(0xC0FFEE + idx)
    cids = list(AllChem.EmbedMultipleConfs(mol, n, params))
    if not cids:
        return idx, None, None, None, None
    raw = Chem.MolToMolBlock(mol, confId=cids[0])
    raw_e = ce.uff_energy(Chem.Mol(mol, confId=cids[0]))
    res = AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=1000)
    best, best_e = None, None
    for cid, (_, e) in zip(cids, res):
        if best_e is None or e < best_e:
            best, best_e = cid, e
    return idx, raw, raw_e, Chem.MolToMolBlock(mol, confId=best), best_e


def conformer_of(template: Chem.Mol, block: str) -> Chem.Mol | None:
    return ce.with_positions(template, block)


def quantiles(values: list[float], qs=(50, 95)) -> str:
    if not values:
        return "-"
    import numpy as np

    return "/".join(f"{np.percentile(values, q):.3f}" for q in qs)


def part_quality(chosen, args, out: Path) -> None:
    """zchem's two torsion modes against each other and against RDKit."""
    import time
    from multiprocessing import Pool

    from rdkit.Chem import rdMolAlign

    mols = chosen[: args.quality]
    jobs = [(i, s, args.rd_confs) for i, (s, _) in enumerate(mols)]
    t0 = time.time()
    with Pool(args.processes) as pool:
        ref = {r[0]: r for r in pool.map(rdkit_reference, jobs, chunksize=4)}
    rd_seconds = time.time() - t0
    smi = "".join(f"{s}\t{i}\n" for i, (s, _) in enumerate(mols))
    configs = [
        ("zchem", ["--torsions", "zchem"]),
        ("etkdg_v3", ["--torsions", "etkdg_v3"]),
        ("zchem_dg", ["--torsions", "zchem", "--no-optimize"]),
        ("etkdg_v3_dg", ["--torsions", "etkdg_v3", "--no-optimize"]),
    ]
    blocks = {}
    seconds = {}
    for name, flags in configs:
        t0 = time.time()
        proc = run(
            [args.zchem, "embed", "--smiles-dialect", "rdkit", *flags], stdin=smi
        )
        seconds[name] = time.time() - t0
        blocks[name] = ce.read_sdf(proc.stdout)
    # RDKit's own rows: its first conformer raw and optimized-lowest.
    blocks["rdkit_dg"] = {i: r[1] for i, r in ref.items() if r[1] is not None}
    blocks["rdkit_best"] = {i: r[3] for i, r in ref.items() if r[3] is not None}
    seconds["rdkit_dg"] = seconds["rdkit_best"] = rd_seconds

    header = f"{'config':12s} {'embedded':>8s} {'failed':>6s} {'stereo':>6s} {'bond':>5s} {'angle':>5s} {'contact':>7s} {'dE/heavy 50/95':>16s} {'TFD 50/95':>12s} {'RMSD 50/95':>12s} {'seconds':>8s}"
    print(
        f"quality: {len(mols)} molecules, RDKit lowest UFF energy of {args.rd_confs} ETKDGv3 conformers as reference"
    )
    print(header)
    rows = []
    for name in [
        "zchem",
        "etkdg_v3",
        "rdkit_best",
        "zchem_dg",
        "etkdg_v3_dg",
        "rdkit_dg",
    ]:
        got = blocks[name]
        embedded = failed = stereo = bond = angle = contact = 0
        de, tfds, rmsds = [], [], []
        for i, (s, _) in enumerate(mols):
            r = ref.get(i)
            if i not in got:
                failed += 1
                rows.append(f"{name}\tfailed\t{i}\t{s}")
                continue
            embedded += 1
            reference = Chem.MolFromSmiles(s)
            template = Chem.AddHs(reference)
            conf = conformer_of(template, got[i])
            if conf is None:
                rows.append(f"{name}\tatoms\t{i}\t{s}")
                continue
            msmi, minchi = ce.masked_smiles(reference, got[i])
            if msmi != Chem.MolToSmiles(reference) and minchi != Chem.MolToInchi(
                reference
            ):
                stereo += 1
                rows.append(f"{name}\tstereo\t{i}\t{s}\t{msmi}")
            b_max, _, a_max, _, c_min = ce.geometry(conf)
            bond += b_max > 0.1
            angle += a_max > 20.0
            contact += c_min < 1.5
            if r is None or r[3] is None:
                continue
            best = conformer_of(template, r[3])
            heavy = reference.GetNumAtoms()
            e = ce.uff_energy(conf)
            # Against RDKit's conformer of the same stage: raw against raw,
            # optimized against the lowest optimized.
            ref_e = r[2] if name.endswith("_dg") else r[4]
            if e is not None and ref_e is not None:
                de.append((e - ref_e) / heavy)
            if name == "rdkit_best":
                continue
            pair = Chem.Mol(template)
            pair.RemoveAllConformers()
            pair.AddConformer(Chem.Conformer(best.GetConformer()), assignId=True)
            pair.AddConformer(Chem.Conformer(conf.GetConformer()), assignId=True)
            try:
                tfds.append(TF.GetTFDBetweenConformers(pair, [0], [1])[0])
            except Exception:  # noqa: BLE001 - no central bond and the like
                pass
            try:
                rmsds.append(
                    rdMolAlign.GetBestRMS(
                        Chem.RemoveHs(conf), Chem.RemoveHs(best), maxMatches=1000
                    )
                )
            except Exception:  # noqa: BLE001
                pass
        print(
            f"{name:12s} {embedded:>8d} {failed:>6d} {stereo:>6d} {bond:>5d} {angle:>5d} {contact:>7d} "
            f"{quantiles(de):>16s} {quantiles(tfds):>12s} {quantiles(rmsds):>12s} {seconds[name]:>8.1f}"
        )
    write_rows(out / "quality.tsv", "config\tcheck\tindex\tsmiles\tdetail", rows)


# ---------------------------------------------------------------------------
# Open3DAlign


def similar_pairs(chosen, n: int, seed: int) -> list[tuple[int, int, float]]:
    """Pairs (probe, reference, Tanimoto) of different molecules of the
    sample that are similar (Morgan radius 2, 0.4 to 0.95): each molecule's
    nearest neighbour, at most `n`."""
    from rdkit import DataStructs
    from rdkit.Chem import rdFingerprintGenerator

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fps = [gen.GetFingerprint(Chem.MolFromSmiles(s)) for s, _ in chosen]
    order = list(range(len(chosen)))
    random.Random(seed).shuffle(order)
    pairs = []
    used = set()
    for i in order:
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps)
        best, best_sim = None, 0.0
        for j, s in enumerate(sims):
            if j != i and 0.4 <= s < 0.95 and s > best_sim:
                best, best_sim = j, s
        if best is None or (best, i) in used:
            continue
        used.add((i, best))
        pairs.append((i, best, best_sim))
        if len(pairs) >= n:
            break
    return pairs


def mmff_conformer(smi: str, seed: int) -> Chem.Mol | None:
    mol = Chem.AddHs(Chem.MolFromSmiles(smi))
    if AllChem.EmbedMolecule(mol, etkdg(seed)) < 0:
        return None
    AllChem.MMFFOptimizeMolecule(mol, maxIters=1000)
    return mol


def part_o3a(chosen, args, out: Path) -> None:
    """GetO3A and GetCrippenO3A against `zchem align --table`."""
    from rdkit.Chem import rdMolAlign
    from rdkit.Chem import rdMolDescriptors
    from rdkit.Chem import rdForceFieldHelpers as ffh

    pairs = similar_pairs(chosen, args.o3a, args.seed)
    ref_blocks, prb_blocks, kept = [], [], []
    for k, (i, j, sim) in enumerate(pairs):
        prb = mmff_conformer(chosen[i][0], 0xABC + i)
        ref = mmff_conformer(chosen[j][0], 0xABC + j)
        if prb is None or ref is None:
            continue
        if not ffh.MMFFHasAllMoleculeParams(prb) or not ffh.MMFFHasAllMoleculeParams(
            ref
        ):
            continue
        prb.SetProp("_Name", str(k))
        ref.SetProp("_Name", str(k))
        prb_blocks.append(Chem.MolToMolBlock(prb) + "$$$$\n")
        ref_blocks.append(Chem.MolToMolBlock(ref) + "$$$$\n")
        kept.append((i, j, sim))
    (out / "o3a_ref.sdf").write_text("".join(ref_blocks))
    (out / "o3a_probe.sdf").write_text("".join(prb_blocks))
    refs = list(Chem.SDMolSupplier(str(out / "o3a_ref.sdf"), removeHs=False))
    prbs = list(Chem.SDMolSupplier(str(out / "o3a_probe.sdf"), removeHs=False))
    print(
        f"o3a: {len(kept)} pairs of similar molecules (Tanimoto 0.4 to 0.95), MMFF-optimized ETKDGv3 conformers"
    )
    print(
        f"{'scheme':12s} {'pairs':>6s} {'z_fail':>6s} {'matches':>8s} {'score':>6s} {'rmsd':>6s} {'max_dscore':>11s} {'max_drmsd':>10s} {'worse':>6s}"
    )
    settings = [
        ("mmff", ["--o3a"], {}),
        ("crippen", ["--crippen"], {}),
        ("mmff_reflect", ["--o3a", "--reflect"], {"reflect": True}),
        ("mmff_acc3", ["--o3a", "--accuracy", "3"], {"options": 3}),
        ("crip_acc1", ["--crippen", "--accuracy", "1"], {"options": 1}),
        ("mmff_local", ["--o3a", "--local"], {"options": 4}),
    ]
    for scheme, flags, kw in settings:
        proc = run(
            [
                args.zchem,
                "align",
                *flags,
                "--table",
                str(out / "o3a_ref.sdf"),
                str(out / "o3a_probe.sdf"),
            ]
        )
        zl = proc.stdout.splitlines()
        counts = dict.fromkeys(
            ("pairs", "z_fail", "matches", "score", "rmsd", "worse"), 0
        )
        max_ds = max_dr = 0.0
        rows = []
        for k, (ref, prb) in enumerate(zip(refs, prbs)):
            counts["pairs"] += 1
            # Fresh copies of both: RDKit's MMFF set-up leaves marks on a
            # molecule that change a later GetCrippenO3A on it.
            p = Chem.Mol(prb)
            r = Chem.Mol(ref)
            if scheme.startswith("mmff"):
                o = rdMolAlign.GetO3A(p, r, **kw)
            else:
                o = rdMolAlign.GetCrippenO3A(p, r, **kw)
            rd_rmsd = o.Align()
            rd_score = o.Score()
            rd_matches = sorted((int(a), int(b)) for a, b in o.Matches())
            f = zl[k].split("\t") if k < len(zl) else [""]
            if not f[0]:
                counts["z_fail"] += 1
                rows.append(f"{scheme}\tz_fail\t{k}")
                continue
            z_score, z_rmsd = float(f[0]), float(f[1])
            z_matches = (
                sorted(tuple(int(x) for x in m.split(":")) for m in f[2].split(","))
                if f[2]
                else []
            )
            ds = abs(z_score - rd_score)
            dr = abs(z_rmsd - rd_rmsd)
            bad = []
            if z_matches != rd_matches:
                bad.append("matches")
            # The score is printed to six decimals.
            if ds > 1e-5 * max(1.0, abs(rd_score)):
                bad.append("score")
                max_ds = max(max_ds, ds)
            if dr > 1e-4:
                bad.append("rmsd")
                max_dr = max(max_dr, dr)
            if z_score < rd_score - 0.01:
                bad.append("worse")
            for b in bad:
                counts[b] += 1
            if bad:
                i, j, sim = kept[k]
                rows.append(
                    f"{scheme}\t{','.join(bad)}\t{k}\t{rd_score:.6f}\t{z_score:.6f}\t{rd_rmsd:.6f}\t{z_rmsd:.6f}\t{len(rd_matches)}\t{len(z_matches)}\t{chosen[i][0]}\t{chosen[j][0]}"
                )
        write_rows(
            out / f"o3a_{scheme}.tsv",
            "scheme\tcheck\tpair\trd_score\tz_score\trd_rmsd\tz_rmsd\trd_n\tz_n\tprobe\tref",
            rows,
        )
        print(
            f"{scheme:12s} {counts['pairs']:>6d} {counts['z_fail']:>6d} {counts['matches']:>8d} {counts['score']:>6d} {counts['rmsd']:>6d} {max_ds:>11.6f} {max_dr:>10.6f} {counts['worse']:>6d}"
        )
    _ = rdMolDescriptors


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("smiles", type=Path)
    parser.add_argument("--sample", type=int, default=2000)
    parser.add_argument("--max-heavy", type=int, default=50)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--matrix", type=int, default=100)
    parser.add_argument("--zchem", default="zig-out/bin/zchem")
    parser.add_argument("--out", type=Path, default=Path("work/compare_torsions"))
    parser.add_argument("--parts", default="tfd,matrix,prefs,quality,o3a")
    parser.add_argument(
        "--quality", type=int, default=2000, help="molecules of the quality part"
    )
    parser.add_argument(
        "--rd-confs",
        type=int,
        default=20,
        help="RDKit conformers per molecule for the reference",
    )
    parser.add_argument("--processes", type=int, default=8)
    parser.add_argument(
        "--o3a", type=int, default=300, help="molecule pairs of the o3a part"
    )
    args = parser.parse_args()
    RDLogger.DisableLog("rdApp.*")
    args.out.mkdir(parents=True, exist_ok=True)
    chosen = choose(args.smiles, args.sample, args.max_heavy, args.seed)
    (args.out / "sample.smi").write_text("".join(f"{s}\t{n}\n" for s, n in chosen))
    print(f"molecules: {len(chosen)}")
    parts = args.parts.split(",")
    if "tfd" in parts:
        part_tfd(chosen, args, args.out)
    if "matrix" in parts:
        part_matrix(chosen, args, args.out)
    if "prefs" in parts:
        part_prefs(chosen, args, args.out, False)
        part_prefs(chosen, args, args.out, True)
    if "quality" in parts:
        part_quality(chosen, args, args.out)
    if "o3a" in parts:
        part_o3a(chosen, args, args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
