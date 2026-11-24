#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Test of zchem's 3D descriptor vectors, solvent accessible surface area and
double cubic lattice volume against RDKit.

The molecules are a random sample of the input file restricted to ordinary
organic molecules: elements H, B, C, N, O, F, Si, P, S, Cl, Br and I, one
fragment, at most `--max-heavy` heavy atoms. RDKit embeds one conformer of
each (ETKDGv3, hydrogens as atoms, fixed seed per molecule) and writes it
to `conformers.sdf`; RDKit computes every value on the molecule read back
from that block, so both toolkits see the same rounded coordinates, and
zchem reads the file.

Families, each element compared (a mismatch is more than `--rtol` relative
and `--atol` absolute; NaN equals NaN):

  autocorr3d  CalcAUTOCORR3D, 80 values     `zchem desc3d-vec --type autocorr3d`
  rdf         CalcRDF, 210                  `... --type rdf`
  morse       CalcMORSE, 224                `... --type morse`
  whim        CalcWHIM, 114 (threshold 0.001)
  getaway     CalcGETAWAY, 273 (precision 2)
  autocorr2d  CalcAUTOCORR2D, 192, on the SMILES as written (no hydrogen
              atoms) and with hydrogens as atoms (`--add-hs`)
  coulomb     CalcCoulombMat, every entry
  sasa        rdFreeSASA.CalcSASA, Shrake-Rupley with ptable van der Waals
              radii, 100 points, probes `--probes`: total and every atom
              (`zchem sasa --per-atom`)
  dclv        DoubleCubicLatticeVolume: surface area, volume, vdW volume,
              compactness, packing density, polar area and volume (N, O,
              S, P and their hydrogens)

The count printed for a family is the number of molecules with a
mismatching element; the elements are in `--out/FAMILY.tsv` (molecule
index, SMILES, element, RDKit value, zchem value).

Usage:
    uv run scripts/compare_desc3d_vectors.py FILE.smi [--sample N]
        [--zchem PATH] [--out DIR] [--reuse] [--brief]
"""

from __future__ import annotations

import argparse
import math
import random
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdFreeSASA, rdMolDescriptors

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
DCLV_NAMES = [
    "surface_area",
    "volume",
    "vdw_volume",
    "compactness",
    "packing_density",
    "polar_surface_area",
    "polar_volume",
]
VECTORS = {
    "autocorr3d": rdMolDescriptors.CalcAUTOCORR3D,
    "rdf": rdMolDescriptors.CalcRDF,
    "morse": rdMolDescriptors.CalcMORSE,
    "whim": rdMolDescriptors.CalcWHIM,
    "getaway": rdMolDescriptors.CalcGETAWAY,
}


def choose(path: Path, sample: int, max_heavy: int, seed: int) -> list[str]:
    lines = [ln.split()[0] for ln in path.read_text().splitlines() if ln.strip()]
    random.Random(seed).shuffle(lines)
    chosen: list[str] = []
    for smi in lines:
        if len(chosen) >= sample:
            break
        if "." in smi:
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        if mol.GetNumHeavyAtoms() < 2 or mol.GetNumHeavyAtoms() > max_heavy:
            continue
        if any(a.GetAtomicNum() not in ORGANIC for a in mol.GetAtoms()):
            continue
        if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
            continue
        chosen.append(smi)
    return chosen


def work(args: tuple[int, str, list[float]]) -> dict | None:
    """Embed one molecule and compute every RDKit value on it."""
    i, smi, probes = args
    RDLogger.DisableLog("rdApp.*")
    mol = Chem.AddHs(Chem.MolFromSmiles(smi))
    params = AllChem.ETKDGv3()
    params.randomSeed = 1000 + i
    if AllChem.EmbedMolecule(mol, params) != 0:
        return None
    mol.SetProp("_Name", str(i))
    block = Chem.MolToMolBlock(mol)
    m = Chem.MolFromMolBlock(block, removeHs=False)
    out: dict = {"block": block}
    for name, fn in VECTORS.items():
        try:
            out[name] = list(fn(m))
        except Exception as exc:  # noqa: BLE001
            out[name] = f"error: {exc}"
    heavy = Chem.MolFromSmiles(smi)
    out["autocorr2d"] = list(rdMolDescriptors.CalcAUTOCORR2D(heavy))
    out["autocorr2d_h"] = list(rdMolDescriptors.CalcAUTOCORR2D(Chem.AddHs(heavy)))
    n = m.GetNumAtoms()
    cm = rdMolDescriptors.CalcCoulombMat(m)
    out["coulomb"] = [[float(x) for x in row] for row in cm]
    ptable = Chem.GetPeriodicTable()
    radii = [ptable.GetRvdw(a.GetAtomicNum()) for a in m.GetAtoms()]
    for p in probes:
        opts = rdFreeSASA.SASAOpts()
        opts.algorithm = rdFreeSASA.SASAAlgorithm.ShrakeRupley
        opts.probeRadius = p
        total = rdFreeSASA.CalcSASA(m, radii, confIdx=-1, opts=opts)
        out[f"sasa_{p}"] = [total] + [float(a.GetProp("SASA")) for a in m.GetAtoms()]
    dc = rdMolDescriptors.DoubleCubicLatticeVolume(m, False, True, 1.4, -1)
    out["dclv"] = [
        dc.GetSurfaceArea(),
        dc.GetVolume(),
        dc.GetVDWVolume(),
        dc.GetCompactness(),
        dc.GetPackingDensity(),
        dc.GetPolarSurfaceArea(True, True),
        dc.GetPolarVolume(True, True),
    ]
    out["n_atoms"] = n
    return out


def close(a: float, b: float, rtol: float, atol: float) -> bool:
    if math.isnan(a) or math.isnan(b):
        return math.isnan(a) and math.isnan(b)
    if math.isinf(a) or math.isinf(b):
        return a == b
    d = abs(a - b)
    return d <= atol or d <= rtol * max(abs(a), abs(b))


def run_zchem(zchem: str, args: list[str]) -> str:
    res = subprocess.run([zchem, *args], check=False, capture_output=True, text=True)
    if res.returncode not in (0, 2):
        sys.exit(f"zchem {' '.join(args)} failed: {res.stderr}")
    return res.stdout


def rows(text: str) -> list[list[str]]:
    return [ln.split("\t") for ln in text.splitlines()][1:]


def parse(cells: list[str], count: int) -> list[float] | None:
    vals = cells[:count]
    if len(vals) < count or any(c == "" for c in vals):
        return None
    return [float(c) for c in vals]


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("smiles", type=Path)
    ap.add_argument("--sample", type=int, default=1500)
    ap.add_argument("--max-heavy", type=int, default=50)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--rtol", type=float, default=1e-5)
    ap.add_argument("--atol", type=float, default=1e-6)
    ap.add_argument("--probes", default="1.4,0.8")
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare_desc3d_vectors"))
    ap.add_argument("--brief", action="store_true")
    args = ap.parse_args()
    RDLogger.DisableLog("rdApp.*")
    args.out.mkdir(parents=True, exist_ok=True)
    probes = [float(p) for p in args.probes.split(",")]

    chosen = choose(args.smiles, args.sample, args.max_heavy, args.seed)
    t0 = time.time()
    with ProcessPoolExecutor(args.jobs) as pool:
        results = list(
            pool.map(work, [(i, s, probes) for i, s in enumerate(chosen)], chunksize=8)
        )
    rd_seconds = time.time() - t0
    ids = [i for i, r in enumerate(results) if r is not None]
    embed_failed = len(chosen) - len(ids)
    sdf = args.out / "conformers.sdf"
    sdf.write_text("".join(results[i]["block"] + "$$$$\n" for i in ids))
    smi_path = args.out / "sample.smi"
    smi_path.write_text("".join(f"{chosen[i]}\t{i}\n" for i in ids))

    counts: dict[str, int] = {}
    elements: dict[str, int] = {}
    out_rows: dict[str, list[str]] = {}
    max_rel: dict[str, float] = {}

    def compare(
        family: str, k: int, rd: list[float], z: list[float] | None, labels=None
    ):
        counts.setdefault(family, 0)
        elements.setdefault(family, 0)
        max_rel.setdefault(family, 0.0)
        bad = 0
        if z is None or len(z) != len(rd):
            counts[family] += 1
            out_rows.setdefault(family, []).append(
                f"{ids[k]}\t{chosen[ids[k]]}\tmissing\t\t"
            )
            return
        for e, (a, b) in enumerate(zip(rd, z)):
            if not close(a, b, args.rtol, args.atol):
                bad += 1
                label = labels[e] if labels else str(e)
                out_rows.setdefault(family, []).append(
                    f"{ids[k]}\t{chosen[ids[k]]}\t{label}\t{a!r}\t{b!r}"
                )
            elif a != 0 and not (math.isnan(a) or math.isinf(a)):
                max_rel[family] = max(max_rel[family], abs(a - b) / abs(a))
        if bad:
            counts[family] += 1
            elements[family] += bad

    # Vectors.
    t0 = time.time()
    zr: dict[str, list[list[str]]] = {}
    for name in VECTORS:
        zr[name] = rows(run_zchem(args.zchem, ["desc3d-vec", "--type", name, str(sdf)]))
    z_seconds = time.time() - t0
    for name in VECTORS:
        counts.setdefault(name, 0)
        for k, i in enumerate(ids):
            rd = results[i][name]
            if isinstance(rd, str):
                counts.setdefault(name + "_rdkit_error", 0)
                counts[name + "_rdkit_error"] += 1
                continue
            z = parse(zr[name][k], len(rd)) if k < len(zr[name]) else None
            compare(name, k, rd, z)

    # AUTOCORR2D.
    for key, extra in (("autocorr2d", []), ("autocorr2d_h", ["--add-hs"])):
        table = rows(
            run_zchem(
                args.zchem,
                ["desc3d-vec", "--type", "autocorr2d", *extra, str(smi_path)],
            )
        )
        counts.setdefault(key, 0)
        for k, i in enumerate(ids):
            z = parse(table[k], 192) if k < len(table) else None
            compare(key, k, results[i][key], z)

    # Coulomb matrix: rows "atom, values, name".
    ctable = run_zchem(args.zchem, ["desc3d-vec", "--type", "coulomb", str(sdf)])
    by_name: dict[str, list[list[float]]] = {}
    for ln in ctable.splitlines()[1:]:
        f = ln.split("\t")
        by_name.setdefault(f[2], []).append([float(x) for x in f[1].split()])
    counts.setdefault("coulomb", 0)
    for k, i in enumerate(ids):
        rd = [x for row in results[i]["coulomb"] for x in row]
        zm = by_name.get(str(i))
        z = [x for row in zm for x in row] if zm else None
        compare("coulomb", k, rd, z)

    # SASA.
    for p in probes:
        key = f"sasa_{p}"
        total = rows(run_zchem(args.zchem, ["sasa", "--probe", str(p), str(sdf)]))
        per = run_zchem(args.zchem, ["sasa", "--probe", str(p), "--per-atom", str(sdf)])
        atoms: dict[str, list[float]] = {}
        for ln in per.splitlines()[1:]:
            f = ln.split("\t")
            atoms.setdefault(f[0], []).append(float(f[3]))
        counts.setdefault(key, 0)
        for k, i in enumerate(ids):
            rd = results[i][key]
            z = None
            if k < len(total) and total[k][0] != "" and str(i) in atoms:
                z = [float(total[k][0])] + atoms[str(i)]
            compare(key, k, rd, z, ["total"] + [str(a) for a in range(len(rd) - 1)])

    # DCLV.
    dtable = rows(run_zchem(args.zchem, ["dclv", str(sdf)]))
    counts.setdefault("dclv", 0)
    for k, i in enumerate(ids):
        z = parse(dtable[k], 7) if k < len(dtable) else None
        compare("dclv", k, results[i]["dclv"], z, DCLV_NAMES)

    for family, lines in out_rows.items():
        (args.out / f"{family}.tsv").write_text("\n".join(lines) + "\n")

    print(
        f"molecules {len(chosen)}, embedded {len(ids)} (embed_failed {embed_failed}); "
        f"RDKit {rd_seconds:.0f} s, zchem vectors {z_seconds:.0f} s"
    )
    width = max(len(k) for k in counts)
    for family in sorted(counts):
        print(
            f"  {family:<{width}}  molecules {counts[family]:>5}  "
            f"elements {elements.get(family, 0):>6}  max_rel_ok {max_rel.get(family, 0.0):.2e}"
        )
    if not args.brief:
        print(f"details in {args.out}/")


if __name__ == "__main__":
    main()
