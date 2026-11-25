#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of `zchem inchi` (zchem built with -Dinchi=PATH).

zchem links the IUPAC InChI library and hands it its own molecule: atoms,
Kekule bonds, hydrogen counts and stereo as 0D parities from its chirality
tags and cis/trans marks. This script checks that translation, on ordinary
organic molecules only (H B C N O F Si P S Cl Br I, up to --max-heavy heavy
atoms, one SMILES per line followed by an id):

  rdkit   zchem's InChI and InChIKey against RDKit's MolToInchi of the same
          SMILES. A difference is classified:
            lonepair   zchem agrees with RDKit once it reads the SMILES with
                       --smiles-dialect rdkit (lone-pair centres with a
                       ring-closure digit, see docs/rdkit-differences.md)
            cage       zchem's InChI is RDKit's InChI of the SMILES without
                       the marks on locked bridgeheads of an achiral cage,
                       which zchem drops and RDKit and InChI keep
                       (`compare_rdkit.cage_variants`; "Cage bridgeheads"
                       in docs/rdkit-differences.md)
            perceive   zchem's InChI is RDKit's InChI of zchem's canonical
                       SMILES: the two toolkits read the molecule
                       differently (stereo perception), the InChI step agrees
            stereo / main   anything else, by the first layer that differs
                       (a fault in the InChI translation if it is zchem's)
  ccd     with --ccd: the InChI the wwPDB Chemical Component Dictionary
          stores for the component, computed from its model, against
          zchem's InChI of the SMILES and of `zchem ccd` (the component
          built from its atom table and 3D coordinates), and RDKit's of the
          SMILES. Counted where the stored InChI is standard. Where only
          RDKit's matches and zchem's is that of the SMILES without cage
          bridgehead marks, the component counts as `only_rdkit_cage`.
  roundtrip   InChI -> zchem molecule -> InChI must be unchanged
              (`zchem convert --in inchi --out inchi`); RDKit's own round trip
              (InchiToMol, MolToInchi) is shown for reference
  self    order independence: the InChI of zchem's SMILES written in
          shuffled atom orders (`zchem canon --shuffle`) must not change

Usage:
    uv run scripts/compare_inchi.py work/ccd_openeye.smi [--ccd components.cif.gz]
        [--zchem zig-out/bin/zchem] [--limit N] [--max-heavy 70] [--out DIR]
"""

from __future__ import annotations

import argparse
import gzip
import shlex
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import inchi as rd_inchi

from compare_rdkit import cage_variants

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}


def read_smiles(path: Path, limit: int | None) -> list[tuple[str, str]]:
    rows = []
    for line in path.read_text().splitlines():
        parts = line.split()
        if not parts:
            continue
        rows.append((parts[0], parts[1] if len(parts) > 1 else str(len(rows))))
        if limit and len(rows) >= limit:
            break
    return rows


def organic(mol: Chem.Mol, max_heavy: int) -> bool:
    if mol.GetNumHeavyAtoms() > max_heavy or mol.GetNumHeavyAtoms() == 0:
        return False
    return all(a.GetAtomicNum() in ORGANIC for a in mol.GetAtoms())


def rd_to_inchi(mol: Chem.Mol | None) -> str | None:
    if mol is None:
        return None
    try:
        return Chem.MolToInchi(mol) or None
    except Exception:  # noqa: BLE001 - the library can fail on odd input
        return None


def run(zchem: str, args: list[str], lines: list[str]) -> tuple[list[str], str]:
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
        fh.write("".join(f"{s}\n" for s in lines))
        tmp = fh.name
    try:
        proc = subprocess.run([zchem, *args, tmp], capture_output=True, text=True, check=False)
    finally:
        Path(tmp).unlink()
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem {' '.join(args)} failed ({proc.returncode}):\n{proc.stderr[-2000:]}")
    return proc.stdout.split("\n"), proc.stderr


def zchem_inchi(zchem: str, smiles: list[str], extra: list[str] | None = None) -> list[tuple[str | None, str | None]]:
    """(InChI, key) per SMILES; None where zchem failed."""
    out, _ = run(zchem, ["inchi", "--key", *(extra or [])], [f"{s}\tx" for s in smiles])
    res: list[tuple[str | None, str | None]] = []
    for line in out[: len(smiles)]:
        f = line.split("\t")
        res.append((f[0] or None, f[1] if len(f) > 1 and f[1] else None))
    return res


def zchem_canon(zchem: str, smiles: list[str], extra: list[str]) -> list[str | None]:
    out, err = run(zchem, ["canon", *extra], [f"{s}\tx" for s in smiles])
    failed = {int(e.split(":")[0][5:]) - 1 for e in err.splitlines() if e.startswith("line ")}
    return [None if i in failed else ln.rsplit("\t", 1)[0] for i, ln in enumerate(out[: len(smiles)])]


def first_difference(a: str, b: str) -> str:
    la, lb = a.split("/"), b.split("/")
    for x, y in zip(la, lb):
        if x != y:
            return x[:1] if x[:1] == y[:1] else f"{x[:1]}|{y[:1]}"
    # One has layers the other lacks: the first of them.
    longer = la if len(la) > len(lb) else lb
    return longer[min(len(la), len(lb))][:1]


def layer_kind(a: str, b: str) -> str:
    """'stereo' when the first layer that differs is /b, /t, /m or /s."""
    d = first_difference(a, b)
    return "stereo" if d[:1] in "btms" else "main"


def read_ccd(path: Path) -> tuple[dict[str, str], list[str]]:
    """Stored InChI per component, and the component blocks' text for zchem ccd."""
    inchi: dict[str, str] = {}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if " InChI " not in line or "InChI=" not in line:
                continue
            try:
                f = shlex.split(line)
            except ValueError:
                continue
            if len(f) == 5 and f[1] == "InChI":
                inchi[f[0]] = f[4]
    return inchi, []


def zchem_ccd_smiles(zchem: str, path: Path) -> dict[str, str]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as fh:
        data = fh.read()
    proc = subprocess.run([zchem, "ccd", "-"], input=data, capture_output=True, check=False)
    stdout = proc.stdout.decode("utf-8", errors="replace")
    res = {}
    for line in stdout.splitlines():
        f = line.split("\t")
        if len(f) == 2 and f[0]:
            res[f[1]] = f[0]
    return res


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("smiles", type=Path)
    ap.add_argument("--ccd", type=Path, help="components.cif(.gz) for the stored InChI")
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--max-heavy", type=int, default=70)
    ap.add_argument("--seeds", default="1,2", help="shuffle seeds for the order check")
    ap.add_argument("--out", type=Path, default=Path("work/compare"))
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    rows = []
    skipped = Counter()
    for smi, cid in read_smiles(args.smiles, args.limit):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            skipped["rdkit_unreadable"] += 1
        elif not organic(mol, args.max_heavy):
            skipped["not_organic"] += 1
        else:
            rows.append((smi, cid, mol))
    smiles = [r[0] for r in rows]
    print(f"rdkit {rdBase.rdkitVersion} (InChI {rd_inchi.GetInchiVersion()})")
    print(f"molecules {len(rows)} organic, skipped {dict(skipped)}")

    z = zchem_inchi(args.zchem, smiles)
    z_rd = zchem_inchi(args.zchem, smiles, ["--smiles-dialect", "rdkit"])
    z_can = zchem_canon(args.zchem, smiles, [])

    # (a) against RDKit
    stats: Counter[str] = Counter()
    details: dict[str, list[str]] = {}
    rd_inchis: list[str | None] = []
    for (smi, cid, mol), (zi, zk), (zi_rd, _), zc in zip(rows, z, z_rd, z_can):
        ri = rd_to_inchi(mol)
        rd_inchis.append(ri)
        if ri is None:
            kind = "rdkit_fail" if zi is not None else "both_fail"
        elif zi is None:
            kind = "zchem_fail"
        elif zi == ri:
            rk = rd_inchi.InchiToInchiKey(ri)
            kind = "same" if rk == zk else "key"
        elif zi_rd == ri:
            kind = "lonepair"
        elif any(rd_to_inchi(v) == zi for v in cage_variants(mol)):
            kind = "cage"
        elif zc is not None and rd_to_inchi(Chem.MolFromSmiles(zc)) == zi:
            kind = "perceive"
        else:
            kind = layer_kind(zi, ri)
        stats[kind] += 1
        if kind != "same":
            details.setdefault(kind, []).append(f"{cid}\t{smi}\t{zi}\t{ri}\t{zc}")
    print(
        "rdkit      "
        + " ".join(
            f"{k}={stats[k]}"
            for k in (
                "same",
                "lonepair",
                "cage",
                "perceive",
                "stereo",
                "main",
                "key",
                "zchem_fail",
                "rdkit_fail",
                "both_fail",
            )
        )
    )
    for kind, lines in details.items():
        (args.out / f"inchi_rdkit.{kind}.tsv").write_text("".join(f"{x}\n" for x in lines))

    # (c) round trip
    ok = [(cid, zi) for (_, cid, _), (zi, _) in zip(rows, z) if zi]
    out, _ = run(
        args.zchem,
        ["convert", "--in", "inchi", "--out", "inchi"],
        [f"{zi}\t{cid}" for cid, zi in ok],
    )
    back: dict[str, str] = {}
    for line in out:
        f = line.split("\t")
        if len(f) == 2:
            back[f[1]] = f[0]
    rt = Counter()
    rt_lines = []
    for cid, zi in ok:
        b = back.get(cid)
        if b == zi:
            rt["same"] += 1
            continue
        rm = Chem.MolFromInchi(zi)
        rdk = rd_to_inchi(rm)
        kind = ("fail" if b is None else "differ") + ("_rdkit_too" if rdk != zi else "")
        rt[kind] += 1
        rt_lines.append(f"{cid}\t{zi}\t{b}\t{rdk}")
    print(
        "roundtrip  "
        + " ".join(f"{k}={rt[k]}" for k in ("same", "differ", "differ_rdkit_too", "fail", "fail_rdkit_too"))
    )
    (args.out / "inchi_roundtrip.tsv").write_text("".join(f"{x}\n" for x in rt_lines))

    # (d) order independence
    self_bad = []
    for seed in args.seeds.split(","):
        shuffled = zchem_canon(args.zchem, smiles, ["--shuffle", seed])
        idx = [i for i, s in enumerate(shuffled) if s]
        zs = zchem_inchi(args.zchem, [shuffled[i] for i in idx])
        for i, (si, _) in zip(idx, zs):
            if si != z[i][0]:
                self_bad.append(f"{rows[i][1]}\t{seed}\t{rows[i][0]}\t{shuffled[i]}\t{z[i][0]}\t{si}")
    print(f"self       order_dependent={len(self_bad)}")
    (args.out / "inchi_self.tsv").write_text("".join(f"{x}\n" for x in self_bad))

    # (b) the CCD's stored InChI
    if args.ccd:
        stored, _ = read_ccd(args.ccd)
        built = zchem_ccd_smiles(args.zchem, args.ccd)
        ids = [r[1] for r in rows]
        built_list = [built.get(cid) for cid in ids]
        have = [i for i, s in enumerate(built_list) if s]
        zb = dict(zip(have, zchem_inchi(args.zchem, [built_list[i] for i in have])))
        cs = Counter()
        ccd_lines: dict[str, list[str]] = {}
        for i, (smi, cid, _) in enumerate(rows):
            truth = stored.get(cid)
            if not truth or not truth.startswith("InChI=1S/"):
                cs["no_stored"] += 1
                continue
            cs["compared"] += 1
            zs_ok = z[i][0] == truth
            rd_ok = rd_inchis[i] == truth
            zb_i = zb.get(i, (None, None))[0]
            zb_ok = zb_i == truth
            cs["smiles_zchem"] += zs_ok
            cs["smiles_rdkit"] += rd_ok
            cs["model_zchem"] += zb_ok
            if zs_ok != rd_ok:
                key = "only_zchem" if zs_ok else "only_rdkit"
                if key == "only_rdkit" and any(rd_to_inchi(v) == z[i][0] for v in cage_variants(rows[i][2])):
                    key = "only_rdkit_cage"
                cs[key] += 1
                ccd_lines.setdefault(key, []).append(f"{cid}\t{smi}\t{truth}\t{z[i][0]}\t{rd_inchis[i]}")
            if not zb_ok:
                # RDKit's InChI of the same SMILES equal to zchem's: the InChI
                # step agrees, the molecule built from the model is what
                # differs from the stored InChI.
                if zb_i is None:
                    kind = "model_fail"
                elif rd_to_inchi(Chem.MolFromSmiles(built_list[i])) == zb_i:
                    kind = "model_same_mol"
                else:
                    kind = "model_" + layer_kind(zb_i, truth)
                cs[kind] += 1
                ccd_lines.setdefault(kind, []).append(f"{cid}\t{built_list[i]}\t{truth}\t{zb_i}")
        print(
            "ccd        "
            + " ".join(
                f"{k}={cs[k]}"
                for k in (
                    "compared",
                    "smiles_zchem",
                    "smiles_rdkit",
                    "only_zchem",
                    "only_rdkit",
                    "only_rdkit_cage",
                    "model_zchem",
                    "model_same_mol",
                    "model_main",
                    "model_stereo",
                    "model_fail",
                )
            )
        )
        for kind, lines in ccd_lines.items():
            (args.out / f"inchi_ccd.{kind}.tsv").write_text("".join(f"{x}\n" for x in lines))
    print(f"details    {args.out}/inchi_*.tsv")


if __name__ == "__main__":
    main()
