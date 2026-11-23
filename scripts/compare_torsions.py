#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit", "numpy"]
# ///
"""Torsion fingerprints (TFD) against RDKit's TorsionFingerprints.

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

Rows behind each count are written to `--out`.

Usage:
    uv run scripts/compare_torsions.py FILE.smi [--sample N] [--zchem PATH]
                                       [--out DIR] [--parts tfd,matrix]
"""

from __future__ import annotations

import argparse
import random
import subprocess
import sys
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem import TorsionFingerprints as TF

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
    parser.add_argument("--parts", default="tfd,matrix")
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
    return 0


if __name__ == "__main__":
    sys.exit(main())
