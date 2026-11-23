#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Test of zchem's 3D descriptors, RMSD and multi-conformer generation
against RDKit.

The molecules are a random sample of the input file restricted to ordinary
organic molecules: elements H, B, C, N, O, F, Si, P, S, Cl, Br and I, one
fragment, at most `--max-heavy` heavy atoms.

Descriptors and RMSD. RDKit embeds two conformers of each molecule
(ETKDGv3, hydrogens as atoms) and writes them to `a.sdf` and `b.sdf`. RDKit
computes its values on the molecules read back from those files, so both
toolkits see the same rounded coordinates; zchem gets the files through
`zchem desc3d` and `zchem rms`. A value differs when it is off by more than
`--tol` absolute and relative:

  PMI1 .. PBF     `Descriptors3D` on conformer a, hydrogens included
  best_heavy      GetBestRMS(b, a) without hydrogens (symmetry-aware,
                  conjugated terminal groups symmetrized):
                  `zchem rms --heavy`
  inplace_heavy   CalcRMS(b, a) without hydrogens, no superposition:
                  `zchem rms --heavy --no-align`
  identity_all    AlignMol(b, a) atom i onto atom i, hydrogens included:
                  `zchem rms --no-symmetry`
  identity_heavy  the same over heavy atoms: `zchem rms --heavy --no-symmetry`

Conformer sets. `zchem embed --all --conformers K --prune-rms T` runs twice
on the first `--multi` molecules (SMILES read the RDKit way):

  nondeterministic  1 when the two outputs differ
  conformers        conformers written, and molecules with more than one
  prune_violations  pairs of conformers of one molecule whose RDKit
                    GetBestRMS (heavy atoms) is below T
  stereo_changed    conformers whose centres or double bonds, read by RDKit
                    from the 3D coordinates, carry another CIP label than
                    the input gives them (only marks the input sets)
  embed_failed      molecules zchem wrote no conformer for

Rows behind each count are written to `--out`, one TSV file per check.

Usage:
    uv run scripts/compare_3d.py FILE.smi [--sample N] [--multi N]
                                 [--zchem PATH] [--out DIR] [--brief]
"""

from __future__ import annotations

import argparse
import random
import subprocess
import sys
import time
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors3D, rdMolAlign

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}

DESCRIPTORS = [
    ("PMI1", Descriptors3D.PMI1),
    ("PMI2", Descriptors3D.PMI2),
    ("PMI3", Descriptors3D.PMI3),
    ("NPR1", Descriptors3D.NPR1),
    ("NPR2", Descriptors3D.NPR2),
    ("RadiusOfGyration", Descriptors3D.RadiusOfGyration),
    ("InertialShapeFactor", Descriptors3D.InertialShapeFactor),
    ("Eccentricity", Descriptors3D.Eccentricity),
    ("Asphericity", Descriptors3D.Asphericity),
    ("SpherocityIndex", Descriptors3D.SpherocityIndex),
    ("PBF", Descriptors3D.PBF),
]

RMS_KINDS = {
    "best_heavy": ["--heavy"],
    "inplace_heavy": ["--heavy", "--no-align"],
    "identity_all": ["--no-symmetry"],
    "identity_heavy": ["--heavy", "--no-symmetry"],
}


def choose(path: Path, sample: int, max_heavy: int, seed: int) -> list[tuple[str, str]]:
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


def single(mol: Chem.Mol, cid: int) -> Chem.Mol:
    out = Chem.Mol(mol)
    conf = Chem.Conformer(mol.GetConformer(cid))
    out.RemoveAllConformers()
    out.AddConformer(conf, assignId=True)
    return out


def close(a: float, b: float, tol: float) -> bool:
    return abs(a - b) <= tol or abs(a - b) <= tol * max(abs(a), abs(b))


def run_zchem(zchem: str, args: list[str]) -> str:
    res = subprocess.run([zchem, *args], check=False, capture_output=True, text=True)
    if res.returncode not in (0, 2):
        sys.exit(f"zchem {' '.join(args)} failed: {res.stderr}")
    return res.stdout


def read_table(text: str) -> list[list[str]]:
    return [ln.split("\t") for ln in text.splitlines()]


def records(text: str) -> list[str]:
    return [r for r in text.split("$$$$\n") if r.strip()]


def field(record: str, name: str) -> str | None:
    lines = record.splitlines()
    for i, ln in enumerate(lines):
        if ln.startswith(">") and f"<{name}>" in ln and i + 1 < len(lines):
            return lines[i + 1]
    return None


def cip_labels(mol: Chem.Mol) -> tuple[dict[int, str], dict[tuple[int, int], str]]:
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    atoms = {
        a.GetIdx(): a.GetProp("_CIPCode")
        for a in mol.GetAtoms()
        if a.HasProp("_CIPCode")
    }
    bonds = {}
    for b in mol.GetBonds():
        st = b.GetStereo()
        if st in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
            key = tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())))
            bonds[key] = "E" if st == Chem.BondStereo.STEREOE else "Z"
    return atoms, bonds


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("smiles", type=Path)
    ap.add_argument("--sample", type=int, default=2000)
    ap.add_argument("--max-heavy", type=int, default=50)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--tol", type=float, default=1e-4)
    ap.add_argument(
        "--multi", type=int, default=200, help="molecules for the conformer-set checks"
    )
    ap.add_argument("--conformers", type=int, default=10)
    ap.add_argument("--prune", type=float, default=0.5)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare_3d"))
    ap.add_argument("--brief", action="store_true")
    args = ap.parse_args()
    RDLogger.DisableLog("rdApp.*")
    args.out.mkdir(parents=True, exist_ok=True)

    chosen = choose(args.smiles, args.sample, args.max_heavy, args.seed)
    (args.out / "sample.smi").write_text(
        "".join(f"{s}\t{i}\n" for i, (s, _) in enumerate(chosen))
    )

    # RDKit conformers, written and read back.
    t0 = time.time()
    blocks_a: list[str] = []
    blocks_b: list[str] = []
    ids: list[int] = []
    rd_fail = 0
    for i, (smi, _) in enumerate(chosen):
        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        params = AllChem.ETKDGv3()
        params.randomSeed = 1000 + i
        cids = list(AllChem.EmbedMultipleConfs(mol, 2, params))
        if len(cids) < 2:
            rd_fail += 1
            continue
        mol.SetProp("_Name", str(i))
        blocks_a.append(Chem.MolToMolBlock(single(mol, cids[0])))
        blocks_b.append(Chem.MolToMolBlock(single(mol, cids[1])))
        ids.append(i)
    a_path = args.out / "a.sdf"
    b_path = args.out / "b.sdf"
    a_path.write_text("".join(b + "$$$$\n" for b in blocks_a))
    b_path.write_text("".join(b + "$$$$\n" for b in blocks_b))
    rd_seconds = time.time() - t0

    # RDKit's values on the molecules as read back.
    rd_desc: list[list[float]] = []
    rd_rms: dict[str, list[float]] = {k: [] for k in RMS_KINDS}
    for ba, bb in zip(blocks_a, blocks_b):
        ma = Chem.MolFromMolBlock(ba, removeHs=False)
        mb = Chem.MolFromMolBlock(bb, removeHs=False)
        rd_desc.append([f(ma) for _, f in DESCRIPTORS])
        ha = Chem.RemoveHs(ma)
        hb = Chem.RemoveHs(mb)
        rd_rms["best_heavy"].append(rdMolAlign.GetBestRMS(Chem.Mol(hb), ha))
        rd_rms["inplace_heavy"].append(rdMolAlign.CalcRMS(Chem.Mol(hb), ha))
        n = ma.GetNumAtoms()
        rd_rms["identity_all"].append(
            rdMolAlign.AlignMol(Chem.Mol(mb), ma, atomMap=[(k, k) for k in range(n)])
        )
        heavy = [(k, k) for k in range(n) if ma.GetAtomWithIdx(k).GetAtomicNum() != 1]
        rd_rms["identity_heavy"].append(
            rdMolAlign.AlignMol(Chem.Mol(mb), ma, atomMap=heavy)
        )

    # zchem's.
    t0 = time.time()
    z_desc = read_table(run_zchem(args.zchem, ["desc3d", str(a_path)]))[1:]
    z_rms = {
        k: read_table(run_zchem(args.zchem, ["rms", *opts, str(a_path), str(b_path)]))
        for k, opts in RMS_KINDS.items()
    }
    z_seconds = time.time() - t0

    counts: dict[str, int] = {}
    rows: dict[str, list[str]] = {}

    def report(name: str, row: str) -> None:
        counts[name] = counts.get(name, 0) + 1
        rows.setdefault(name, []).append(row)

    for k, (name, _) in enumerate(DESCRIPTORS):
        counts.setdefault(name, 0)
        for j, i in enumerate(ids):
            cell = z_desc[j][k] if j < len(z_desc) else ""
            rv = rd_desc[j][k]
            if cell == "" or not close(float(cell), rv, args.tol):
                report(name, f"{i}\t{chosen[i][0]}\t{rv:.8f}\t{cell}")
    for kind in RMS_KINDS:
        counts.setdefault(kind, 0)
        for j, i in enumerate(ids):
            cell = z_rms[kind][j][0] if j < len(z_rms[kind]) else ""
            rv = rd_rms[kind][j]
            if cell == "" or not close(float(cell), rv, args.tol):
                report(kind, f"{i}\t{chosen[i][0]}\t{rv:.8f}\t{cell}")

    # Hydrogens placed on heavy-atom coordinates.
    heavy_blocks: list[str] = []
    rd_h: list[Chem.Mol] = []
    for j, ba in enumerate(blocks_a):
        m = Chem.MolFromMolBlock(ba)
        heavy_blocks.append(Chem.MolToMolBlock(m))
        rd_h.append(Chem.AddHs(Chem.MolFromMolBlock(heavy_blocks[-1]), addCoords=True))
    heavy_path = args.out / "heavy.sdf"
    heavy_path.write_text("".join(b + "$$$$\n" for b in heavy_blocks))
    z_h = records(run_zchem(args.zchem, ["addhs", str(heavy_path)]))
    counts["h_layout"] = 0
    counts["h_coords"] = 0
    h_max = 0.0
    for j, i in enumerate(ids):
        zm = (
            Chem.MolFromMolBlock(z_h[j], removeHs=False, sanitize=False)
            if j < len(z_h)
            else None
        )
        rm = rd_h[j]
        if (
            zm is None
            or zm.GetNumAtoms() != rm.GetNumAtoms()
            or any(
                a.GetAtomicNum() != b.GetAtomicNum()
                for a, b in zip(zm.GetAtoms(), rm.GetAtoms())
            )
        ):
            report("h_layout", f"{i}\t{chosen[i][0]}")
            continue
        zc = zm.GetConformer()
        rc = rm.GetConformer()
        dev = max(
            (zc.GetAtomPosition(k) - rc.GetAtomPosition(k)).Length()
            for k in range(rm.GetNumAtoms())
        )
        h_max = max(h_max, dev)
        if dev > 1e-3:
            report("h_coords", f"{i}\t{chosen[i][0]}\t{dev:.5f}")

    # Conformer sets.
    multi = chosen[: args.multi]
    multi_path = args.out / "multi.smi"
    multi_path.write_text("".join(f"{s}\t{i}\n" for i, (s, _) in enumerate(multi)))
    embed_args = [
        "embed",
        "--smiles-dialect",
        "rdkit",
        "--all",
        "--conformers",
        str(args.conformers),
        "--prune-rms",
        str(args.prune),
        str(multi_path),
    ]
    t0 = time.time()
    first = run_zchem(args.zchem, embed_args)
    multi_seconds = time.time() - t0
    second = run_zchem(args.zchem, embed_args)
    (args.out / "multi.sdf").write_text(first)
    counts["nondeterministic"] = int(first != second)
    groups: dict[int, list[str]] = {}
    for rec in records(first):
        groups.setdefault(int(rec.split("\n", 1)[0].strip()), []).append(rec)
    counts["embed_failed"] = 0
    for i in range(len(multi)):
        if i not in groups:
            report("embed_failed", f"{i}\t{multi[i][0]}")
    n_conf = sum(len(v) for v in groups.values())
    several = sum(1 for v in groups.values() if len(v) > 1)
    counts["prune_violations"] = 0
    counts["stereo_changed"] = 0
    for i, recs in groups.items():
        mols = [Chem.MolFromMolBlock(r) for r in recs]
        heavy = [m for m in mols if m is not None]
        for p in range(len(heavy)):
            for q in range(p):
                rms = rdMolAlign.GetBestRMS(Chem.Mol(heavy[p]), heavy[q])
                if rms < args.prune - 1e-6:
                    report(
                        "prune_violations",
                        f"{i}\t{multi[i][0]}\t{q + 1}\t{p + 1}\t{rms:.5f}",
                    )
        inp = Chem.MolFromSmiles(multi[i][0])
        in_atoms, in_bonds = cip_labels(inp)
        for c, m in enumerate(mols):
            if m is None:
                report("stereo_changed", f"{i}\t{multi[i][0]}\t{c + 1}\tunreadable")
                continue
            atoms, bonds = cip_labels(m)
            bad = [
                f"{a}:{lab}>{atoms.get(a, '-')}"
                for a, lab in in_atoms.items()
                if atoms.get(a) != lab
            ]
            bad += [
                f"{b[0]}-{b[1]}:{lab}>{bonds.get(b, '-')}"
                for b, lab in in_bonds.items()
                if bonds.get(b) != lab
            ]
            if bad:
                report(
                    "stereo_changed", f"{i}\t{multi[i][0]}\t{c + 1}\t{' '.join(bad)}"
                )

    for name, lines in rows.items():
        (args.out / f"{name}.tsv").write_text("\n".join(lines) + "\n")
    print(f"molecules {len(chosen)}  rdkit_embedded {len(ids)}  rdkit_failed {rd_fail}")
    print(
        f"seconds  rdkit_embed {rd_seconds:.1f}  zchem_desc_rms {z_seconds:.1f}  zchem_multi {multi_seconds:.1f}"
    )
    print("descriptors  " + "  ".join(f"{n} {counts[n]}" for n, _ in DESCRIPTORS))
    print("rms  " + "  ".join(f"{k} {counts[k]}" for k in RMS_KINDS))
    print(
        f"addhs  h_layout {counts['h_layout']}  h_coords {counts['h_coords']}  max_deviation {h_max:.5f}"
    )
    print(
        f"multi  molecules {len(multi)}  conformers {n_conf}  several {several}  "
        f"nondeterministic {counts['nondeterministic']}  prune_violations {counts['prune_violations']}  "
        f"stereo_changed {counts['stereo_changed']}  embed_failed {counts['embed_failed']}"
    )
    if not args.brief:
        for name, lines in rows.items():
            print(f"\n{name}:")
            for ln in lines[:10]:
                print("  " + ln)


if __name__ == "__main__":
    main()
