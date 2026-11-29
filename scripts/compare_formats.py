#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of zchem's XYZ, PDB and Mol2 readers and of its bond
perception from 3D coordinates.

Ordinary organic molecules are taken from a SMILES file (elements H, B, C,
N, O, F, Si, P, S, Cl, Br, I; at most --max-heavy heavy atoms): a random
sample of --sample molecules plus up to --charged molecules with a formal
charge. RDKit embeds each with explicit hydrogens (ETKDG, fixed seed). The
reference is the InChI of the embedded molecule with its stereo read from
the geometry; the comparisons are by InChI, as RDKit computes it from
zchem's canonical SMILES.

Formats (one line each in the report):

  xyz        RDKit's XYZ block; zchem determines bonds for the molecule's
             net charge (`zchem convert --charge Q`)
  xyz_rdkit  RDKit's `rdDetermineBonds.DetermineBonds` on the same block
  pdb        RDKit's PDB block (CONECT with bond orders)
  pdb_conect RDKit's PDB block with CONECT but no orders (flavor 8): zchem
             determines the orders, with the charges of columns 79-80
  pdb_bare   no CONECT records at all: bonds from distances, then orders
  mol2       zchem's Mol2 writer (from RDKit's Mol block), read back by zchem
  mol2_ob    Open Babel's Mol2 writer (`uv run --with openbabel-wheel`), read
             by zchem; skipped when Open Babel cannot be run

Columns: `fail` (zchem rejects the file), `diff` (InChI differs from the
reference), split into `diff_const` (also without the stereo layers) and
`diff_stereo` (stereo layers only), and `cage` counts the `diff_stereo`
cases whose InChI is the reference's without the marks on the bridgeheads
of an achiral cage, which zchem drops ("Cage bridgeheads" in
docs/rdkit-differences.md; `compare_rdkit.cage_variants`); `resonance` counts the `diff_const`
cases that are another resonance form of the reference (same atoms,
hydrogens and net charge, charges and bond orders placed differently). For XYZ, `self` counts molecules whose
zchem reading changes when the atoms of the file are shuffled, and the
cross table compares zchem and RDKit against the reference: `z_right`
(zchem right, RDKit wrong or failed), `rd_right` (the reverse) and
`both_wrong`; `rd_right_cage` and `both_wrong_cage` are the ones where
zchem's reading is such a cage variant. `embed_fail` molecules are skipped.

Usage:
    uv run scripts/compare_formats.py FILE.smi [--sample N] [--charged N]
        [--seed S] [--max-heavy N] [--zchem PATH] [--out DIR] [--brief]
        [--no-openbabel] [--rdkit-iterations N]
"""

from __future__ import annotations

import argparse
import multiprocessing as mp
import random
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDetermineBonds

from compare_rdkit import cage_variants

RDLogger.DisableLog("rdApp.*")

ALLOWED = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}


def inchi(mol: Chem.Mol | None) -> str | None:
    if mol is None:
        return None
    try:
        return Chem.MolToInchi(mol) or None
    except Exception:  # noqa: BLE001 - InChI can fail on odd inputs
        return None


def skeleton(mol: Chem.Mol | None) -> str | None:
    """The graph with every hydrogen, all bonds single and no charges, and
    the net charge: equal for two resonance forms of one species."""
    if mol is None:
        return None
    try:
        m = Chem.RWMol(Chem.AddHs(mol))
        net = Chem.GetFormalCharge(m)
        for b in m.GetBonds():
            b.SetBondType(Chem.BondType.SINGLE)
            b.SetIsAromatic(False)
        for a in m.GetAtoms():
            a.SetFormalCharge(0)
            a.SetIsAromatic(False)
            a.SetNoImplicit(True)
            a.SetNumRadicalElectrons(0)
            a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        m.UpdatePropertyCache(strict=False)
        return f"{Chem.MolToSmiles(m, isomericSmiles=False)} {net}"
    except Exception:  # noqa: BLE001
        return None


def strip_stereo(key: str | None) -> str | None:
    if key is None:
        return None
    return "/".join(p for p in key.split("/") if p[:1] not in {"b", "t", "m", "s"})


def select(path: Path, n: int, n_charged: int, seed: int, max_heavy: int) -> list[str]:
    plain: list[str] = []
    charged: list[str] = []
    seen: set[str] = set()
    with path.open() as fh:
        for line in fh:
            parts = line.split()
            if not parts or parts[0] in seen:
                continue
            seen.add(parts[0])
            mol = Chem.MolFromSmiles(parts[0])
            if mol is None or mol.GetNumAtoms() < 2 or mol.GetNumAtoms() > max_heavy:
                continue
            if any(a.GetAtomicNum() not in ALLOWED or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
                continue
            if any(a.GetFormalCharge() for a in mol.GetAtoms()):
                charged.append(parts[0])
            else:
                plain.append(parts[0])
    rng = random.Random(seed)
    rng.shuffle(plain)
    rng.shuffle(charged)
    return plain[:n] + charged[:n_charged]


def prepare(job: tuple[int, str, int, int]) -> dict:
    idx, smi, seed, rd_iters = job
    name = f"m{idx}"
    mol = Chem.MolFromSmiles(smi)
    mh = Chem.AddHs(mol)
    try:
        ok = AllChem.EmbedMolecule(mh, randomSeed=seed + idx, maxAttempts=10) == 0
    except Exception:  # noqa: BLE001
        ok = False
    if not ok:
        return {"name": name, "smiles": smi, "embed_fail": True}
    Chem.AssignStereochemistryFrom3D(mh)
    mh.SetProp("_Name", name)
    charge = Chem.GetFormalCharge(mh)
    xyz = Chem.MolToXYZBlock(mh)
    xyz = xyz.split("\n", 2)
    xyz = f"{xyz[0]}\n{name}\n{xyz[2]}"
    rng = random.Random(seed * 7919 + idx)
    order = list(range(mh.GetNumAtoms()))
    rng.shuffle(order)
    shuffled = Chem.RenumberAtoms(mh, order)
    sxyz = Chem.MolToXYZBlock(shuffled).split("\n", 2)
    sxyz = f"{sxyz[0]}\n{name}\n{sxyz[2]}"

    rd: str | None = None
    rd_skel: str | None = None
    rd_error = ""
    start = time.perf_counter()
    try:
        mx = Chem.MolFromXYZBlock(xyz)
        rdDetermineBonds.DetermineBonds(mx, charge=charge, maxIterations=rd_iters)
        rd = inchi(mx)
        rd_skel = skeleton(mx)
        if rd is None:
            rd_error = "inchi"
    except Exception as e:  # noqa: BLE001
        rd_error = type(e).__name__
    rd_time = time.perf_counter() - start

    return {
        "name": name,
        "smiles": smi,
        "charge": charge,
        "ref": inchi(mh),
        "ref_skel": skeleton(mh),
        "ref_cage": sorted({k for v in cage_variants(Chem.RemoveHs(mh)) if (k := inchi(v)) is not None}),
        "xyz": xyz,
        "xyz_shuffled": sxyz,
        "pdb": Chem.MolToPDBBlock(mh),
        "pdb_conect": Chem.MolToPDBBlock(mh, flavor=8),
        # Flavor 2 still lists the bonds of higher order; drop those too.
        "pdb_bare": "".join(
            line for line in Chem.MolToPDBBlock(mh, flavor=2).splitlines(keepends=True) if not line.startswith("CONECT")
        ),
        "molblock": Chem.MolToMolBlock(mh),
        "rd": rd,
        "rd_skel": rd_skel,
        "rd_error": rd_error,
        "rd_time": rd_time,
    }


def run(cmd: list[str]) -> subprocess.CompletedProcess[str]:
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode not in (0, 2):
        sys.exit(f"{' '.join(cmd)} failed ({proc.returncode}):\n{proc.stderr[-2000:]}")
    return proc


def zchem_read(zchem: str, fmt: str, path: Path, extra: list[str] | None = None) -> tuple[dict[str, str], list[str]]:
    proc = run([zchem, "convert", "--in", fmt, "--out", "smi", *(extra or []), str(path)])
    out: dict[str, str] = {}
    for line in proc.stdout.splitlines():
        smi, _, name = line.partition("\t")
        if name:
            out[name.strip()] = smi
    return out, proc.stderr.splitlines()


def openbabel_mol2(sdf: Path, mol2: Path) -> bool:
    code = (
        "import sys\n"
        "from openbabel import pybel\n"
        "out = pybel.Outputfile('mol2', sys.argv[2], overwrite=True)\n"
        "for m in pybel.readfile('sdf', sys.argv[1]):\n"
        "    out.write(m)\n"
        "out.close()\n"
    )
    cmd = [
        "uv",
        "run",
        "--no-project",
        "--with",
        "openbabel-wheel",
        "python",
        "-c",
        code,
        str(sdf),
        str(mol2),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    return proc.returncode == 0 and mol2.exists()


def judge(records: list[dict], smiles: dict[str, str], skels: dict[str, str | None]) -> dict[str, str | None]:
    """InChI of zchem's reading of each record, by name; None when zchem
    failed. Fills `skels` with the skeleton of each reading."""
    out: dict[str, str | None] = {}
    for r in records:
        smi = smiles.get(r["name"])
        mol = Chem.MolFromSmiles(smi) if smi is not None else None
        out[r["name"]] = inchi(mol) if smi is not None else None
        skels[r["name"]] = skeleton(mol)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("smiles", type=Path)
    ap.add_argument("--sample", type=int, default=3000)
    ap.add_argument("--charged", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--max-heavy", type=int, default=40)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/formats"))
    ap.add_argument("--brief", action="store_true", help="counts only, no examples")
    ap.add_argument("--no-openbabel", action="store_true")
    ap.add_argument(
        "--rdkit-iterations",
        type=int,
        default=100000,
        help="maxIterations for DetermineBonds",
    )
    ap.add_argument("--processes", type=int, default=max(1, (mp.cpu_count() or 2) - 1))
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    smiles = select(args.smiles, args.sample, args.charged, args.seed, args.max_heavy)
    jobs = [(i, s, args.seed, args.rdkit_iterations) for i, s in enumerate(smiles)]
    with mp.Pool(args.processes) as pool:
        prepared = pool.map(prepare, jobs, chunksize=8)
    records = [r for r in prepared if not r.get("embed_fail")]
    n_charged = sum(1 for r in records if any(c in r["smiles"] for c in "+-"))
    print(f"molecules: {len(records)} ({n_charged} charged), embed_fail: {len(prepared) - len(records)}")

    # XYZ: one file per net charge.
    zchem_xyz: dict[str, str] = {}
    zchem_xyz_shuffled: dict[str, str] = {}
    for q in sorted({r["charge"] for r in records}):
        part = [r for r in records if r["charge"] == q]
        for key, target in (("xyz", zchem_xyz), ("xyz_shuffled", zchem_xyz_shuffled)):
            path = args.out / f"{key}_q{q}.xyz"
            path.write_text("".join(r[key] for r in part))
            got, _ = zchem_read(args.zchem, "xyz", path, ["--charge", str(q)])
            target.update(got)

    results: dict[str, dict[str, str | None]] = {}
    skels: dict[str, dict[str, str | None]] = {}
    skels["xyz"] = {}
    results["xyz"] = judge(records, zchem_xyz, skels["xyz"])
    results["xyz_rdkit"] = {r["name"]: r["rd"] for r in records}
    skels["xyz_rdkit"] = {r["name"]: r["rd_skel"] for r in records}
    for key in ("pdb", "pdb_conect", "pdb_bare"):
        path = args.out / f"{key}.pdb"
        path.write_text("".join(r[key] for r in records))
        got, _ = zchem_read(args.zchem, "pdb", path)
        skels[key] = {}
        results[key] = judge(records, got, skels[key])

    sdf = args.out / "input.sdf"
    sdf.write_text("".join(r["molblock"] + "$$$$\n" for r in records))
    mol2 = args.out / "zchem.mol2"
    run(
        [
            args.zchem,
            "convert",
            "--keep-hs",
            "--in",
            "sdf",
            "--out",
            "mol2",
            str(sdf),
            "-o",
            str(mol2),
        ]
    )
    got, _ = zchem_read(args.zchem, "mol2", mol2)
    skels["mol2"] = {}
    results["mol2"] = judge(records, got, skels["mol2"])
    if not args.no_openbabel:
        ob = args.out / "openbabel.mol2"
        if openbabel_mol2(sdf, ob):
            got, _ = zchem_read(args.zchem, "mol2", ob)
            skels["mol2_ob"] = {}
            results["mol2_ob"] = judge(records, got, skels["mol2_ob"])
        else:
            print("Open Babel could not be run; mol2_ob skipped")

    print(
        f"{'format':<11} {'n':>6} {'fail':>6} {'diff':>6} {'diff_const':>11} {'resonance':>10} {'diff_stereo':>12} {'cage':>5}"
    )
    examples: dict[str, list[str]] = {}
    for key, res in results.items():
        c: Counter[str] = Counter()
        for r in records:
            got = res.get(r["name"])
            if got is None:
                c["fail"] += 1
                examples.setdefault(f"{key}_fail", []).append(f"{r['name']}\t{r['smiles']}\t{r.get('rd_error', '')}")
            elif got != r["ref"]:
                c["diff"] += 1
                kind = "diff_const" if strip_stereo(got) != strip_stereo(r["ref"]) else "diff_stereo"
                c[kind] += 1
                if kind == "diff_stereo" and got in r["ref_cage"]:
                    c["cage"] += 1
                    kind = "diff_cage"
                if kind == "diff_const" and skels[key].get(r["name"]) == r["ref_skel"]:
                    c["resonance"] += 1
                    kind = "diff_resonance"
                examples.setdefault(f"{key}_{kind}", []).append(f"{r['name']}\t{r['smiles']}\t{r['ref']}\t{got}")
        print(
            f"{key:<11} {len(records):>6} {c['fail']:>6} {c['diff']:>6} {c['diff_const']:>11} {c['resonance']:>10} {c['diff_stereo']:>12} {c['cage']:>5}"
        )

    # zchem against RDKit on XYZ, both judged by the reference.
    cross: Counter[str] = Counter()
    for r in records:
        z_ok = results["xyz"].get(r["name"]) == r["ref"]
        rd_ok = r["rd"] == r["ref"]
        z_cage = results["xyz"].get(r["name"]) in r["ref_cage"]
        if z_ok and not rd_ok:
            cross["z_right"] += 1
            examples.setdefault("xyz_z_right", []).append(f"{r['name']}\t{r['smiles']}\t{r['rd_error'] or r['rd']}")
        elif rd_ok and not z_ok:
            cross["rd_right"] += 1
            cross["rd_right_cage"] += z_cage
            examples.setdefault("xyz_rd_right", []).append(
                f"{r['name']}\t{r['smiles']}\t{results['xyz'].get(r['name'])}"
            )
        elif not z_ok and not rd_ok:
            cross["both_wrong"] += 1
            cross["both_wrong_cage"] += z_cage
            examples.setdefault("xyz_both_wrong", []).append(f"{r['name']}\t{r['smiles']}")
    self_diff = 0
    for r in records:
        a = zchem_xyz.get(r["name"])
        b = zchem_xyz_shuffled.get(r["name"])
        if a != b:
            self_diff += 1
            examples.setdefault("xyz_self", []).append(f"{r['name']}\t{r['smiles']}\t{a}\t{b}")
    rd_errors = Counter(r["rd_error"] for r in records if r["rd_error"])
    rd_slow = sorted(records, key=lambda r: -r["rd_time"])[:3]
    print(
        f"xyz cross: z_right {cross['z_right']}, rd_right {cross['rd_right']} (cage {cross['rd_right_cage']}),"
        f" both_wrong {cross['both_wrong']} (cage {cross['both_wrong_cage']}); self {self_diff}"
    )
    if rd_errors:
        print("rdkit errors: " + ", ".join(f"{k} {v}" for k, v in rd_errors.most_common()))
    print("rdkit slowest: " + ", ".join(f"{r['name']} {r['rd_time']:.1f}s" for r in rd_slow))

    for key, lines in sorted(examples.items()):
        (args.out / f"{key}.tsv").write_text("\n".join(lines) + "\n")
        if not args.brief:
            print(f"\n{key} ({len(lines)}):")
            for line in lines[:5]:
                print("  " + line)


if __name__ == "__main__":
    main()
