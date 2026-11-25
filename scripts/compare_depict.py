#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit", "numpy"]
# ///
"""Round-trip and quality test of zchem's 2D coordinate generation.

Every SMILES of the input file goes through `zchem convert --in smi --out
sdf`, which draws the molecule and writes the drawing as a Mol block with
wedge bonds. The block has to carry the whole molecule, stereo included:

  layout_fail   zchem reads the SMILES but writes no Mol block for it
  zchem         zchem reads its block back to a different canonical SMILES
                than it gets from the input SMILES
  rdkit_fail    RDKit cannot read the block
  rdkit_inchi   RDKit reads the block to a molecule whose InChI differs from
                the InChI of the input SMILES
    ..stereo    of those, the ones that differ only in the stereo layers
    ..flagged   of those, the ones zchem itself reported as not drawable
    ..rdkit_too of those, the ones where RDKit's own depiction of the SMILES
                does not survive the same round trip either
    ..reader    of those, the ones where zchem reads RDKit's depiction of the
                SMILES as a different molecule than the SMILES itself: the
                toolkits disagree about the input, whatever the drawing
    ..cage      of those, the ones whose InChI is that of the SMILES without
                the marks on the bridgeheads of an achiral cage, which zchem
                drops ("Cage bridgeheads" in docs/rdkit-differences.md), but
                for a double bond on the cage the drawing gives a
                configuration
    ..other     of those, the ones none of the four explains
  flagged       molecules for which zchem reported stereo it could not draw
  no_inchi      molecules without a reference InChI (not compared)

Geometric quality, in units of the bond length of the drawing (1.5), counted
as molecules with at least one defect and as defects in total:

  close_atoms   two atoms closer than 0.3 bond lengths
  short_bond    a bond shorter than 0.5 bond lengths
  long_bond     a bond longer than 2 bond lengths
  atom_on_bond  an atom closer than `--on-bond` (default 0.15) bond lengths
                to a bond it is not part of, between the ends of that bond

Rows behind each count are written to `--out` as one TSV file per check,
starting with the record number, which is the title of the molecule in
`zchem.sdf` in the same directory.

Usage:
    uv run scripts/compare_depict.py FILE.smi [--limit N] [--zchem PATH]
                                     [--out DIR] [--no-rdkit-control]
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

from compare_rdkit import cage_variants

RDLogger.DisableLog("rdApp.*")

BOND_LENGTH = 1.5


def read_smiles(path: Path, limit: int | None) -> list[str]:
    out: list[str] = []
    with path.open() as fh:
        for line in fh:
            parts = line.split()
            if not parts or parts[0].lower() in {"smiles", "smi"}:
                continue
            out.append(parts[0])
            if limit and len(out) >= limit:
                break
    return out


def inchi(mol: Chem.Mol | None) -> str | None:
    if mol is None:
        return None
    try:
        return Chem.MolToInchi(mol) or None
    except Exception:  # noqa: BLE001 - InChI can fail on odd inputs
        return None


def run(cmd: list[str]) -> subprocess.CompletedProcess[str]:
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode not in (0, 2):
        sys.exit(f"{' '.join(cmd)} failed ({proc.returncode}):\n{proc.stderr[-2000:]}")
    return proc


def titled_smiles(stdout: str) -> dict[int, str]:
    out: dict[int, str] = {}
    for line in stdout.splitlines():
        smi, _, name = line.partition("\t")
        # A SMILES zchem rejects comes back as an empty one.
        if name and smi:
            out[int(name)] = smi
    return out


def split_sdf(text: str) -> dict[int, str]:
    out: dict[int, str] = {}
    for rec in text.split("$$$$\n"):
        if rec.strip():
            out[int(rec.split("\n", 1)[0].strip())] = rec
    return out


def stereo_free(value: str) -> str:
    """An InChI without its stereo layers."""
    return "/".join(p for p in value.split("/") if p[:1] not in {"b", "t", "m", "s"})


def geometry_defects(block: str, on_bond: float) -> Counter[str]:
    """Counts drawing defects in a Mol block."""
    found: Counter[str] = Counter()
    mol = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
    if mol is None or mol.GetNumAtoms() < 2:
        return found
    xy = mol.GetConformer().GetPositions()[:, :2] / BOND_LENGTH
    n = len(xy)
    bonds = np.array([(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()], dtype=int).reshape(-1, 2)
    delta = xy[:, None, :] - xy[None, :, :]
    dist = np.sqrt((delta**2).sum(-1))
    upper = np.triu(np.ones((n, n), dtype=bool), 1)
    found["close_atoms"] = int((upper & (dist < 0.3)).sum())
    if len(bonds) == 0:
        return found
    lengths = dist[bonds[:, 0], bonds[:, 1]]
    found["short_bond"] = int((lengths < 0.5).sum())
    found["long_bond"] = int((lengths > 2.0).sum())

    # Distance of every atom to every bond, where the foot of the
    # perpendicular falls between the ends of the bond.
    a = xy[bonds[:, 0]]
    axis = xy[bonds[:, 1]] - a
    len_sq = (axis**2).sum(-1)
    ok = len_sq > 1e-12
    rel = xy[:, None, :] - a[None, :, :]
    t = np.divide(
        (rel * axis[None]).sum(-1),
        len_sq[None],
        where=ok[None],
        out=np.zeros((n, len(bonds))),
    )
    cross = np.abs(rel[..., 0] * axis[None, :, 1] - rel[..., 1] * axis[None, :, 0])
    perp = np.divide(
        cross,
        np.sqrt(len_sq)[None],
        where=ok[None],
        out=np.full((n, len(bonds)), np.inf),
    )
    hit = (t > 0) & (t < 1) & (perp < on_bond)
    hit[bonds[:, 0], np.arange(len(bonds))] = False
    hit[bonds[:, 1], np.arange(len(bonds))] = False
    found["atom_on_bond"] = int(hit.sum())
    return found


GEOMETRY = ("close_atoms", "short_bond", "long_bond", "atom_on_bond")
CHECKS = (
    "layout_fail",
    "zchem",
    "rdkit_fail",
    "rdkit_inchi",
    "rdkit_inchi_stereo",
    "rdkit_inchi_flagged",
    "rdkit_inchi_rdkit_too",
    "rdkit_inchi_reader",
    "rdkit_inchi_cage",
    "rdkit_inchi_other",
    "flagged",
    "no_inchi",
)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare_depict"))
    ap.add_argument("--on-bond", type=float, default=0.15)
    ap.add_argument(
        "--no-rdkit-control",
        action="store_true",
        help="skip the round trip of RDKit's own depiction for mismatches",
    )
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    smiles = read_smiles(args.file, args.limit)
    src = args.out / "input.smi"
    src.write_text("".join(f"{s}\t{i}\n" for i, s in enumerate(smiles)))
    sdf = args.out / "zchem.sdf"

    t0 = time.perf_counter()
    z_canon = titled_smiles(run([args.zchem, "canon", str(src)]).stdout)
    t1 = time.perf_counter()
    drawn = run([args.zchem, "convert", "--in", "smi", "--out", "sdf", "-o", str(sdf), str(src)])
    t2 = time.perf_counter()
    z_back = titled_smiles(run([args.zchem, "convert", "--in", "sdf", "--out", "smi", str(sdf)]).stdout)
    blocks = split_sdf(sdf.read_text())

    flagged: dict[int, str] = {}
    for line in drawn.stderr.splitlines():
        m = re.search(r"record \d+: (stereo not drawn.*): (\d+)$", line)
        if m:
            flagged[int(m.group(2))] = m.group(1)

    stats: Counter[str] = Counter()
    rows: dict[str, list[str]] = {}

    def fail(check: str, row: str) -> None:
        stats[check] += 1
        rows.setdefault(check, []).append(row)

    geometry_mols: Counter[str] = Counter()
    geometry_total: Counter[str] = Counter()
    mismatches: list[tuple[int, str, str | None, bool, str | None]] = []
    for i, smi in enumerate(smiles):
        if i not in z_canon:
            stats["zchem_rejects_smiles"] += 1
            continue
        stats["total"] += 1
        if i in flagged:
            fail("flagged", f"{i}\t{smi}\t{flagged[i]}")
        block = blocks.get(i)
        if block is None:
            fail("layout_fail", f"{i}\t{smi}")
            continue
        if z_back.get(i) != z_canon[i]:
            fail(
                "zchem",
                f"{i}\t{smi}\t{z_canon[i]}\t{z_back.get(i)}\t{flagged.get(i, '')}",
            )

        defects = geometry_defects(block, args.on_bond)
        for name in GEOMETRY:
            if defects[name]:
                geometry_mols[name] += 1
                geometry_total[name] += defects[name]
                rows.setdefault(name, []).append(f"{i}\t{smi}\t{defects[name]}")

        ref = Chem.MolFromSmiles(smi)
        if ref is None:
            stats["rdkit_rejects_smiles"] += 1
            continue
        ref_inchi = inchi(ref)
        if ref_inchi is None:
            stats["no_inchi"] += 1
            continue
        mol = Chem.MolFromMolBlock(block)
        if mol is None:
            fail("rdkit_fail", f"{i}\t{smi}")
            continue
        got = inchi(mol)
        if got == ref_inchi:
            continue
        stereo_only = got is not None and stereo_free(got) == stereo_free(ref_inchi)
        own_block = None
        if not args.no_rdkit_control:
            own = Chem.Mol(ref)
            AllChem.Compute2DCoords(own)
            own_block = Chem.MolToMolBlock(own)
        mismatches.append((i, ref_inchi, got, stereo_only, own_block))

    # Controls for the InChI mismatches: does RDKit's own drawing of the
    # SMILES survive in RDKit, and does zchem read that drawing as the
    # molecule it reads from the SMILES?
    control = args.out / "rdkit_control.sdf"
    control.write_text("".join(f"{i}{b[b.index(chr(10)) :]}$$$$\n" for i, _, _, _, b in mismatches if b))
    z_control = titled_smiles(run([args.zchem, "convert", "--in", "sdf", "--out", "smi", str(control)]).stdout)
    for i, ref_inchi, got, stereo_only, own_block in mismatches:
        rdkit_too = own_block is not None and inchi(Chem.MolFromMolBlock(own_block)) != ref_inchi
        reader = own_block is not None and z_control.get(i) != z_canon[i]
        # With the bridgehead marks gone a double bond on the cage has no
        # stereo for zchem, and the InChI library reads a configuration from
        # the drawing instead (ZQH in "Cage bridgeheads").
        cage = got is not None and any(
            inchi(v) in (got, re.sub(r"/b[^/]*", "", got)) for v in cage_variants(Chem.MolFromSmiles(smiles[i]))
        )
        why = [
            name
            for name, hit in (
                ("stereo", stereo_only),
                ("flagged", i in flagged),
                ("rdkit_too", rdkit_too),
                ("reader", reader),
                ("cage", cage),
            )
            if hit
        ]
        unexplained = not (i in flagged or rdkit_too or reader or cage)
        fail(
            "rdkit_inchi",
            f"{i}\t{smiles[i]}\t{ref_inchi}\t{got}\t{','.join(why)}\t{'other' if unexplained else ''}",
        )
        stats["rdkit_inchi_stereo"] += stereo_only
        stats["rdkit_inchi_flagged"] += i in flagged
        stats["rdkit_inchi_rdkit_too"] += rdkit_too
        stats["rdkit_inchi_reader"] += reader
        stats["rdkit_inchi_cage"] += cage
        stats["rdkit_inchi_other"] += unexplained

    for name, lines in rows.items():
        (args.out / f"{name}.tsv").write_text("\n".join(lines) + "\n")

    total = stats["total"]
    print(
        f"molecules: {total} (zchem rejects {stats['zchem_rejects_smiles']} SMILES, "
        f"RDKit rejects {stats['rdkit_rejects_smiles']})"
    )
    for name in CHECKS:
        print(f"  {name:<22} {stats[name]}")
    print("geometry (molecules / defects):")
    for name in GEOMETRY:
        print(f"  {name:<22} {geometry_mols[name]} / {geometry_total[name]}")
    draw_time = t2 - t1
    print(
        f"time: canon {t1 - t0:.2f} s, smi -> sdf {draw_time:.2f} s "
        f"({total / draw_time:.0f} molecules/s including parsing and writing)"
    )
    print(f"details in {args.out}/")


if __name__ == "__main__":
    main()
