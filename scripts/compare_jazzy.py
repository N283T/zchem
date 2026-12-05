#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10,<3.13"
# dependencies = ["jazzy==0.1.3", "kallisto==1.0.10"]
# ///
"""Test of `zchem jazzy` against the Jazzy package (0.1.3, with kallisto
1.0.10 and the RDKit 2024.03.1 it pins).

The molecules are a random sample of the input file restricted to ordinary
organic molecules (H, B, C, N, O, F, Si, P, S, Cl, As, Se, Br, I; at most
`--max-heavy` heavy atoms), plus `--big` built chains with more than 257 atoms
once hydrogens are added (embedded with ETKDGv3 from random coordinates). Jazzy embeds each as it
does for a SMILES (RDKit's ETDG, seed 11, no minimization); the coordinates
are rounded to the four decimals of a Mol block, Jazzy computes on that
molecule and zchem reads the block from `conformers.sdf`.

Compared per atom: `eeq`, `alp`, `num_lp`, `sdc`, `sdx`, `sa` and the
hybridization of the heavy atoms; per molecule: `sdc`, `sdx`, `sa`, `dga`,
`dgp`, `dgi`, `dgtot`. Jazzy rounds every atomic value to four decimals and
computes the energies from the rounded values, so a value that falls on the
other side of a rounding boundary (the charges come out of two different
linear solvers) moves an energy by up to 0.01 kJ/mol. The lines:

  n            molecules compared
  embed_fail   molecules RDKit did not embed (left out)
  fail_both    molecules both refuse (the same molecules)
  fail_jazzy   only Jazzy refuses                         must stay at 0
  fail_zchem   only zchem refuses                         must stay at 0
  atoms        molecules with an atomic value more than one unit of the
               last decimal apart, or another lone pair count or
               hybridization                              must stay at 0
  rounding     molecules with an atomic value one unit apart (informational)
  rings        molecules whose `dga` (and `dgtot`) differs by a whole
               number of ring terms and nothing else: Jazzy's RDKit counts
               the rings of its symmetrized SSSR, zchem every relevant
               cycle, as RDKit does since 2024.09 (informational)
  molecule     molecules with a strength sum or an energy apart: more than
               1e-4 without `rounding`, more than 0.05 with it
                                                          must stay at 0
  big          molecules with more than 257 atoms; there kallisto counts
               every atom from index 257 on as its own neighbour (`i is j`
               on Python integers), which zchem does not. They are compared
               with kallisto's loop corrected (`big_atoms`, `big_molecule`
               must stay at 0); `big_as_shipped` counts those where the
               package as shipped gives other numbers (informational).

Details go to `--out/differences.tsv`.

Usage:
    uv run scripts/compare_jazzy.py FILE.smi [--sample N] [--big N]
        [--zchem PATH] [--out DIR] [--seed N] [--jobs N]
"""

from __future__ import annotations

import argparse
import math
import os
import random
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ALLOWED = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 33, 34, 35, 53}
VECTOR = ["sdc", "sdx", "sa", "dga", "dgp", "dgi", "dgtot"]
ATOM_FLOATS = ["eeq", "alp", "sdc", "sdx", "sa"]
HYBRIDIZATION = ["unspecified", "s", "sp", "sp2", "sp3", "sp2d", "sp3d", "sp3d2", "other"]
BIG = 257
GR = -3.643
# Chains of more than 257 atoms that RDKit embeds without trouble.
BIG_MOLECULES = [
    "C" * 90,
    "OCC" * 40 + "O",
    "NCC(=O)" * 40 + "O",
    "CC(C)" * 30 + "C",
    "c1ccccc1" + "CCOC(=O)CCN" * 14 + "c1ccncc1",
    "C(F)(F)" * 45 + "CCO" + "CCCC" * 12,
]


def corrected_coordination_numbers(at, coords, cntype, threshold):
    """kallisto's `getCoordinationNumbers` for `cov`, with `i == j`."""
    import numpy as np
    from kallisto.data import covalent_radius as rcov
    from kallisto.data import pauling_en
    from scipy import special

    assert cntype == "cov"
    nat = len(at)
    cns = np.zeros(shape=(nat,), dtype=np.float64)
    k4 = 4.10451
    k5 = 19.08857
    k6 = 2 * 11.28174**2
    kn = 7.50
    for i in range(nat):
        ia = at[i] - 1
        for j in range(nat):
            if i == j:
                continue
            ja = at[j] - 1
            dx = coords[j][0] - coords[i][0]
            dy = coords[j][1] - coords[i][1]
            dz = coords[j][2] - coords[i][2]
            r_squared = dx * dx + dy * dy + dz * dz
            if r_squared > threshold:
                continue
            r = np.sqrt(r_squared)
            rco = rcov[ia] + rcov[ja]
            den = k4 * np.exp(-((np.abs(pauling_en[ia] - pauling_en[ja]) + k5) ** 2) / k6)
            cns[i] += den * 0.5 * (1 + special.erf(-kn * (r - rco) / rco))
    return cns


def jazzy_values(mol) -> dict:
    """What Jazzy computes on a molecule: the vector, the atomic map, or
    the name of the exception."""
    from jazzy.api import config
    from jazzy.config import ROUNDING_DIGITS
    from jazzy.core import (
        calculate_delta_apolar,
        calculate_delta_interaction,
        calculate_delta_polar,
        calculate_polar_strength_map,
        get_charges_from_kallisto_molecule,
        get_covalent_atom_idxs,
        kallisto_molecule_from_rdkit_molecule,
    )
    from jazzy.helpers import sum_atomic_map
    from rdkit.Chem import rdMolDescriptors

    out: dict = {"rings": rdMolDescriptors.CalcNumRings(mol)}
    try:
        kallisto_mol = kallisto_molecule_from_rdkit_molecule(mol)
        nbrs = get_covalent_atom_idxs(mol)
        charges = get_charges_from_kallisto_molecule(kallisto_mol, 0)
        atomic_map = calculate_polar_strength_map(mol, kallisto_mol, nbrs, charges)
        out["atoms"] = [
            {**{k: a[k] for k in ATOM_FLOATS}, "num_lp": a["num_lp"], "z": a["z"], "hyb": a["hyb"]}
            for a in atomic_map.values()
        ]
        vector = dict(sum_atomic_map(atomic_map))
    except Exception as exc:  # noqa: BLE001
        out["error"] = type(exc).__name__
        return out
    try:
        dga = calculate_delta_apolar(mol, atomic_map, config.g0, config.gs, config.gr, config.gpi1, config.gpi2)
        dgp = calculate_delta_polar(atomic_map, nbrs, config.gd, config.ga, config.expd, config.expa)
        dgi = calculate_delta_interaction(mol, atomic_map, nbrs, config.gi, config.expa, config.f)
        vector["dga"] = round(dga, ROUNDING_DIGITS)
        vector["dgp"] = round(dgp, ROUNDING_DIGITS)
        vector["dgi"] = round(dgi, ROUNDING_DIGITS)
        vector["dgtot"] = round(dga + dgp + dgi, ROUNDING_DIGITS)
        out["vector"] = vector
    except Exception as exc:  # noqa: BLE001
        out["error"] = type(exc).__name__
    return out


def work(task: tuple[int, str, bool]) -> dict:
    index, smiles, big = task
    from jazzy.core import rdkit_molecule_from_smiles
    from rdkit import Chem, RDLogger
    from rdkit.Geometry import Point3D

    RDLogger.DisableLog("rdApp.*")
    import logging

    logging.disable(logging.CRITICAL)
    if big:
        # Jazzy's ETDG gives up on long chains; any conformer will do here.
        from rdkit.Chem import rdDistGeom

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise SystemExit(f"bad built molecule: {smiles}")
        mol = Chem.AddHs(mol)
        params = rdDistGeom.ETKDGv3()
        params.randomSeed = 11
        params.useRandomCoords = True
        if rdDistGeom.EmbedMolecule(mol, params) == -1:
            mol = None
    else:
        try:
            mol = rdkit_molecule_from_smiles(smiles)
        except Exception:  # noqa: BLE001
            mol = None
    if mol is None:
        return {"index": index, "smiles": smiles, "block": None}
    mol.SetProp("_Name", f"m{index}")
    # The four decimals of the Mol block, for Jazzy too.
    conformer = mol.GetConformer()
    for k in range(mol.GetNumAtoms()):
        at = conformer.GetAtomPosition(k)
        conformer.SetAtomPosition(k, Point3D(round(at.x, 4), round(at.y, 4), round(at.z, 4)))
    block = Chem.MolToMolBlock(mol)
    result = {"index": index, "smiles": smiles, "block": block, "big": big}
    if big:
        import kallisto.methods

        shipped = kallisto.methods.getCoordinationNumbers
        result["shipped"] = jazzy_values(mol)
        kallisto.methods.getCoordinationNumbers = corrected_coordination_numbers
        try:
            result["jazzy"] = jazzy_values(mol)
        finally:
            kallisto.methods.getCoordinationNumbers = shipped
    else:
        result["jazzy"] = jazzy_values(mol)
    return result


def select(path: Path, sample: int, big: int, max_heavy: int, seed: int) -> list[tuple[int, str, bool]]:
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    lines = [line.split()[0] for line in path.read_text().splitlines() if line.strip()]
    order = list(range(len(lines)))
    random.Random(seed).shuffle(order)
    tasks: list[tuple[int, str, bool]] = []
    for i in order:
        if len(tasks) >= sample:
            break
        mol = Chem.MolFromSmiles(lines[i])
        if mol is None or mol.GetNumHeavyAtoms() > max_heavy or mol.GetNumHeavyAtoms() == 0:
            continue
        if any(a.GetAtomicNum() not in ALLOWED for a in mol.GetAtoms()):
            continue
        if Chem.AddHs(mol).GetNumAtoms() > BIG:
            continue
        tasks.append((i, lines[i], False))
    for k, smiles in enumerate(BIG_MOLECULES[:big]):
        tasks.append((len(lines) + k, smiles, True))
    return tasks


def run_zchem(zchem: str, sdf: Path, extra: list[str]) -> list[list[str]]:
    done = subprocess.run([zchem, "jazzy", *extra, str(sdf)], capture_output=True, text=True)
    if done.returncode not in (0, 2):
        raise SystemExit(f"zchem jazzy {' '.join(extra)} failed ({done.returncode}): {done.stderr[:500]}")
    return [line.split("\t") for line in done.stdout.splitlines()[1:]]


def distance(a: float, b: float) -> float:
    """|a - b|, infinite when either is not a finite number.

    A NaN compares false with everything, so `abs(a - b) > tolerance` would
    let one through as agreement.
    """
    if not (math.isfinite(a) and math.isfinite(b)):
        return math.inf
    return abs(a - b)


def compare(result: dict, z_vector: list[str] | None, z_atoms: list[list[str]], details: list[str]) -> dict:
    """Flags for one molecule."""
    name = f"m{result['index']}"
    jazzy = result["jazzy"]
    flags = {"atoms": False, "rounding": False, "rings": False, "molecule": False}
    j_fail = "vector" not in jazzy
    z_fail = z_vector is None
    flags["fail_both"] = j_fail and z_fail
    flags["fail_jazzy"] = j_fail and not z_fail
    flags["fail_zchem"] = z_fail and not j_fail
    if j_fail != z_fail:
        details.append(
            f"{name}\t{result['smiles']}\tfailure\tjazzy={jazzy.get('error')}\tzchem={'fail' if z_fail else 'ok'}"
        )
    if "atoms" in jazzy:
        if len(z_atoms) != len(jazzy["atoms"]):
            flags["atoms"] = True
            details.append(f"{name}\t{result['smiles']}\tatom count\t{len(jazzy['atoms'])}\t{len(z_atoms)}")
        else:
            for k, (ja, za) in enumerate(zip(jazzy["atoms"], z_atoms)):
                values = dict(zip(["eeq", "alp", "hyb", "num_lp", "sdc", "sdx", "sa"], za[4:]))
                for key in ATOM_FLOATS:
                    delta = distance(ja[key], float(values[key]))
                    if delta > 1.5e-4:
                        flags["atoms"] = True
                        details.append(f"{name}\t{result['smiles']}\tatom {k} {key}\t{ja[key]}\t{values[key]}")
                    elif delta > 0.5e-4:
                        flags["rounding"] = True
                if ja["num_lp"] != int(values["num_lp"]):
                    flags["atoms"] = True
                    details.append(f"{name}\t{result['smiles']}\tatom {k} num_lp\t{ja['num_lp']}\t{values['num_lp']}")
                if ja["z"] != 1 and ja["hyb"] != values["hyb"]:
                    flags["atoms"] = True
                    details.append(f"{name}\t{result['smiles']}\tatom {k} hyb\t{ja['hyb']}\t{values['hyb']}")
    if not j_fail and not z_fail:
        tolerance = 0.05 if flags["rounding"] else 1.5e-4
        expected = dict(jazzy["vector"])
        shift = (float(z_vector[3]) - expected["dga"]) / GR
        extra = round(shift) if math.isfinite(shift) else 0
        if extra != 0 and distance(expected["dga"] + extra * GR, float(z_vector[3])) <= tolerance:
            flags["rings"] = True
            details.append(f"{name}\t{result['smiles']}\trings\t{jazzy['rings']}\t{jazzy['rings'] + extra}")
            expected["dga"] += extra * GR
            expected["dgtot"] += extra * GR
        for key, text in zip(VECTOR, z_vector):
            if distance(expected[key], float(text)) > tolerance:
                flags["molecule"] = True
                details.append(f"{name}\t{result['smiles']}\t{key}\t{jazzy['vector'][key]}\t{text}")
    return flags


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("file", type=Path)
    parser.add_argument("--sample", type=int, default=3000)
    parser.add_argument("--big", type=int, default=len(BIG_MOLECULES))
    parser.add_argument("--max-heavy", type=int, default=60)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--zchem", default="zig-out/bin/zchem")
    parser.add_argument("--out", type=Path, default=Path("work/jazzy"))
    parser.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    args = parser.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    tasks = select(args.file, args.sample, args.big, args.max_heavy, args.seed)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(work, tasks, chunksize=8))
    embedded = [r for r in results if r["block"] is not None]
    sdf = args.out / "conformers.sdf"
    sdf.write_text("".join(r["block"] + "$$$$\n" for r in embedded))

    vectors: dict[str, list[str] | None] = {}
    for row in run_zchem(args.zchem, sdf, []):
        vectors[row[-1]] = None if row[0] == "" else row[:-1]
    atoms: dict[str, list[list[str]]] = {}
    for row in run_zchem(args.zchem, sdf, ["--atoms"]):
        atoms.setdefault(row[0], []).append(row)

    details: list[str] = []
    counts = dict.fromkeys(["fail_both", "fail_jazzy", "fail_zchem", "atoms", "rounding", "rings", "molecule"], 0)
    big = {"big": 0, "big_atoms": 0, "big_molecule": 0, "big_fail": 0, "big_as_shipped": 0}
    n = 0
    for r in embedded:
        name = f"m{r['index']}"
        flags = compare(r, vectors.get(name), atoms.get(name, []), details)
        if r["big"]:
            big["big"] += 1
            big["big_atoms"] += flags["atoms"]
            big["big_molecule"] += flags["molecule"]
            big["big_fail"] += flags["fail_jazzy"] or flags["fail_zchem"]
            big["big_as_shipped"] += r["shipped"] != r["jazzy"]
        else:
            n += 1
            for key in counts:
                counts[key] += flags[key]
    (args.out / "differences.tsv").write_text("\n".join(details) + ("\n" if details else ""))

    print(f"n\t{n}")
    print(f"embed_fail\t{len(results) - len(embedded)}")
    for key, value in counts.items():
        print(f"{key}\t{value}")
    for key, value in big.items():
        print(f"{key}\t{value}")
    bad = sum(counts[k] for k in ("fail_jazzy", "fail_zchem", "atoms", "molecule"))
    bad += big["big_atoms"] + big["big_molecule"] + big["big_fail"]
    print("check passed" if bad == 0 else f"check FAILED ({bad}); see {args.out / 'differences.tsv'}")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
