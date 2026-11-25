#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit", "gemmi", "ccd2rdmol"]
# ///
"""Check `zchem ccd` against ccd2rdmol + RDKit and the InChI stored in the CCD.

`zchem ccd` builds every component from its atom and bond tables and its 3D
coordinates. ccd2rdmol does the same with RDKit. The InChI the dictionary
stores for the component was computed from the same tables by other software,
so it arbitrates between the two.

For each component this takes three InChIs: the stored one, the one RDKit
derives from zchem's SMILES, and the one RDKit derives from the canonical
SMILES of the ccd2rdmol molecule. The summary counts

    zfail      zchem fails, ccd2rdmol sanitizes
    rdfail     zchem succeeds, ccd2rdmol does not sanitize
    both_fail  neither succeeds
    agree      both succeed and both InChIs equal the stored one
    only_z     only zchem's InChI equals the stored one
    only_rd    only ccd2rdmol's InChI equals the stored one
    same       neither equals the stored one, and they equal each other
    differ     all three differ
    no_inchi   both succeed but the component stores no standard InChI;
               split into same and differ by comparing the two
    *_cage     only_rd, differ and no_inchi_differ where zchem's InChI is
               RDKit's of the ccd2rdmol molecule without the marks on
               locked bridgeheads of an achiral cage, which zchem drops
               (`compare_rdkit.cage_variants`; "Cage bridgeheads" in
               docs/rdkit-differences.md)

`--no-stereo` compares the InChIs without their stereo layers, which tells
graph differences from stereo differences.

Usage:
    uv run scripts/compare_ccd.py components.cif.gz [--limit N] [--zchem PATH]
                                  [--out DIR] [--jobs N] [--no-stereo]
"""

from __future__ import annotations

import argparse
import gzip
import multiprocessing
import subprocess
import sys
from collections import Counter
from pathlib import Path
from typing import TextIO

import gemmi
from ccd2rdmol import read_ccd_block
from rdkit import Chem, RDLogger

from compare_rdkit import cage_variants

RDLogger.DisableLog("rdApp.*")

_document: gemmi.cif.Document | None = None
_zchem: dict[str, str] = {}
_no_stereo = False


def strip_stereo(inchi: str) -> str:
    layers = inchi.split("/")
    return "/".join(x for x in layers if x[:1] not in "btms")


def inchi_of(mol: Chem.Mol | None) -> str | None:
    if mol is None:
        return None
    try:
        inchi = Chem.MolToInchi(mol)
    except Exception:  # noqa: BLE001 - RDKit raises several unrelated types here
        return None
    if not inchi:
        return None
    return strip_stereo(inchi) if _no_stereo else inchi


def stored_inchi(block: gemmi.cif.Block) -> str | None:
    table = block.find("_pdbx_chem_comp_descriptor.", ["type", "descriptor"])
    for row in table:
        if row[0] == "InChI":
            inchi = gemmi.cif.as_string(row[1])
            # Old components store a non-standard InChI, which cannot be
            # compared with a standard one.
            if not inchi.startswith("InChI=1S/"):
                return None
            return strip_stereo(inchi) if _no_stereo else inchi
    return None


def classify(index: int) -> tuple[str, str, str, str, str, str]:
    assert _document is not None
    block = _document[index]
    name = block.name
    z_smiles = _zchem.get(name, "")
    z_inchi = inchi_of(Chem.MolFromSmiles(z_smiles)) if z_smiles else None
    rd_smiles = ""
    rd_inchi = None
    try:
        result = read_ccd_block(block, sanitize_mol=True, add_conformers=True)
        if result.sanitized and result.mol is not None:
            rd_smiles = Chem.MolToSmiles(result.mol)
            # From the SMILES, not from the molecule: with a conformer on
            # the molecule RDKit hands the coordinates to InChI, which then
            # reports stereo the molecule itself does not carry.
            rd_inchi = inchi_of(Chem.MolFromSmiles(rd_smiles))
    except Exception:  # noqa: BLE001 - any failure of the oracle is a failure to convert
        rd_smiles = ""
    stored = stored_inchi(block)

    z_ok = bool(z_smiles)
    rd_ok = bool(rd_smiles)
    cage = (
        z_ok
        and rd_ok
        and z_inchi != rd_inchi
        and any(inchi_of(v) == z_inchi for v in cage_variants(Chem.MolFromSmiles(rd_smiles)))
    )
    if not z_ok and not rd_ok:
        category = "both_fail"
    elif not z_ok:
        category = "zfail"
    elif not rd_ok:
        category = "rdfail"
    elif stored is None:
        category = "no_inchi_same" if z_inchi == rd_inchi else "no_inchi_cage" if cage else "no_inchi_differ"
    elif z_inchi == stored and rd_inchi == stored:
        category = "agree"
    elif z_inchi == stored:
        category = "only_z"
    elif rd_inchi == stored:
        category = "only_rd_cage" if cage else "only_rd"
    elif z_inchi == rd_inchi:
        category = "same"
    else:
        category = "differ_cage" if cage else "differ"
    return (
        name,
        category,
        z_smiles,
        rd_smiles,
        stored or "",
        f"{z_inchi or ''}\t{rd_inchi or ''}",
    )


def main() -> int:
    global _document, _no_stereo
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("ccd", type=Path)
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--zchem", type=Path, default=Path("zig-out/bin/zchem"))
    parser.add_argument("--out", type=Path, default=Path("work/compare_ccd"))
    parser.add_argument("--jobs", type=int, default=multiprocessing.cpu_count())
    parser.add_argument("--no-stereo", action="store_true")
    args = parser.parse_args()
    _no_stereo = args.no_stereo

    opener = gzip.open if args.ccd.suffix == ".gz" else open
    with opener(args.ccd, "rb") as handle:
        run = subprocess.run([args.zchem, "ccd"], input=handle.read(), capture_output=True, check=False)
    run.stdout, run.stderr = run.stdout.decode(), run.stderr.decode()
    if run.returncode not in (0, 2):
        sys.stderr.write(run.stderr)
        return 1
    for line in run.stdout.splitlines():
        smiles, _, name = line.partition("\t")
        _zchem[name] = smiles

    _document = gemmi.cif.read(str(args.ccd))
    count = len(_document)
    if args.limit:
        count = min(count, args.limit)

    args.out.mkdir(parents=True, exist_ok=True)
    counts: Counter[str] = Counter()
    files: dict[str, TextIO] = {}
    with multiprocessing.get_context("fork").Pool(args.jobs) as pool:
        for name, category, z_smiles, rd_smiles, stored, inchis in pool.imap(classify, range(count), chunksize=256):
            counts[category] += 1
            if category == "agree":
                continue
            if category not in files:
                files[category] = (args.out / f"{category}.tsv").open("w")
            files[category].write(f"{name}\t{z_smiles}\t{rd_smiles}\t{stored}\t{inchis}\n")
    for handle in files.values():
        handle.close()

    print(f"components {count}")
    order = [
        "agree",
        "only_z",
        "only_rd",
        "only_rd_cage",
        "same",
        "differ",
        "differ_cage",
        "zfail",
        "rdfail",
        "both_fail",
        "no_inchi_same",
        "no_inchi_differ",
        "no_inchi_cage",
    ]
    for category in order:
        print(f"{category:16s}{counts[category]:7d}")
    print(f"details in {args.out}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
