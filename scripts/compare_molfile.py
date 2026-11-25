#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of zchem's Molfile/SDF reader and writer against RDKit.

Every SMILES of the input file is turned into a Mol block by RDKit: a 2D
depiction with wedge bonds for all of them, and an embedded 3D geometry with
explicit hydrogens for a subset (`--embed`). The reference for a Mol block is
what RDKit reads back from it, since a depiction can lose stereo that the
SMILES had. Checks, each counted separately for 2D and 3D:

  read_fail   zchem rejects a Mol block RDKit reads
  read        zchem's reading of the block (as SMILES, parsed by RDKit) differs
              from RDKit's reading, by RDKit canonical SMILES
  read_inchi  the same, judged by InChI
  self        zchem's reading of the block differs from zchem's reading of the
              original SMILES while RDKit's two readings agree. No SMILES
              crosses between the toolkits here, so known differences in
              SMILES interpretation do not show up
  write_fail  zchem cannot write the molecule back as a Mol block, or RDKit
              cannot read what it wrote
  write       RDKit's reading of the block zchem wrote differs from its
              reading of the original block (canonical SMILES)
  write_inchi the same, judged by InChI
  reread      zchem reads its own block as a different molecule

`cage` counts molecules where every difference in `read`, `read_inchi`,
`write` and `write_inchi` is zchem dropping marks on the locked
bridgeheads of an achiral cage that RDKit and InChI keep (RDKit's reading
becomes zchem's once such marks are removed, `compare_rdkit.cage_variants`;
see "Cage bridgeheads" in docs/rdkit-differences.md); those are not
counted in the four columns. The match is by canonical SMILES;
`cage_inchi` counts the cage molecules whose InChI still differs from
that of the input without those marks (and, for the block zchem writes,
from that of the input block: from 3D coordinates InChI reads the
bridgeheads again) (informational: InChI reads a
drawn double bond next to an unmarked cage as cis or trans, see "Cage
bridgeheads").

`rdkit_loss` counts blocks RDKit itself reads back differently from the
SMILES they were made from (informational).

Usage:
    uv run scripts/compare_molfile.py FILE.smi [--limit N] [--embed N]
                                      [--hs] [--v3000] [--zchem PATH]
                                      [--out DIR] [--brief]
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

from compare_rdkit import cage_variants

RDLogger.DisableLog("rdApp.*")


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


def canon(mol: Chem.Mol | None) -> str | None:
    return Chem.MolToSmiles(mol) if mol is not None else None


def inchi(mol: Chem.Mol | None) -> str | None:
    if mol is None:
        return None
    try:
        return Chem.MolToInchi(mol) or None
    except Exception:  # noqa: BLE001 - InChI can fail on odd inputs
        return None


def block_2d(mol: Chem.Mol, explicit_hs: bool, v3000: bool) -> str | None:
    m = Chem.AddHs(mol) if explicit_hs else Chem.Mol(mol)
    try:
        AllChem.Compute2DCoords(m)
        return Chem.MolToMolBlock(m, forceV3000=v3000)
    except Exception:  # noqa: BLE001
        return None


def block_3d(mol: Chem.Mol, seed: int, v3000: bool) -> str | None:
    m = Chem.AddHs(mol)
    try:
        if AllChem.EmbedMolecule(m, randomSeed=seed, maxAttempts=20) != 0:
            return None
        return Chem.MolToMolBlock(m, forceV3000=v3000)
    except Exception:  # noqa: BLE001
        return None


def with_title(block: str, title: str) -> str:
    return title + block[block.index("\n") :]


def run(cmd: list[str], stdin: str | None = None) -> subprocess.CompletedProcess[str]:
    proc = subprocess.run(cmd, input=stdin, capture_output=True, text=True, check=False)
    if proc.returncode not in (0, 2):
        sys.exit(f"{' '.join(cmd)} failed ({proc.returncode}):\n{proc.stderr[-2000:]}")
    return proc


def zchem_smiles_from_sdf(zchem: str, sdf: Path) -> dict[str, str]:
    """Reads an SD file with zchem; returns canonical SMILES by record title."""
    proc = run([zchem, "convert", "--in", "sdf", "--out", "smi", str(sdf)])
    out: dict[str, str] = {}
    for line in proc.stdout.splitlines():
        smi, _, name = line.partition("\t")
        if name:
            out[name] = smi
    return out


def zchem_canon(zchem: str, smiles: list[str], tmp: Path) -> list[str | None]:
    tmp.write_text("".join(f"{s}\t{i}\n" for i, s in enumerate(smiles)))
    proc = run([zchem, "canon", str(tmp)])
    out: list[str | None] = [None] * len(smiles)
    for line in proc.stdout.splitlines():
        smi, _, name = line.partition("\t")
        if smi:
            out[int(name)] = smi
    return out


def only_cage_marks(ref: Chem.Mol, mol: Chem.Mol | None) -> bool:
    """Whether `mol` is `ref` without the marks on some locked cage
    bridgeheads, by canonical SMILES."""
    if mol is None:
        return False
    return any(canon(v) == canon(mol) for v in cage_variants(ref))


def cage_inchi_differs(ref: Chem.Mol, mol: Chem.Mol | None) -> bool:
    """Whether no variant of `ref` without cage marks has the InChI of `mol`."""
    if mol is None:
        return False
    return all(inchi(v) != inchi(mol) for v in cage_variants(ref))


def split_sdf(text: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for rec in text.split("$$$$\n"):
        if rec.strip():
            out[rec.split("\n", 1)[0].strip()] = rec
    return out


def compare(
    kind: str,
    items: list[tuple[int, str, str]],
    smiles: list[str],
    z_smi: list[str | None],
    r_smi: list[str],
    args: argparse.Namespace,
    stats: Counter[str],
    failures: dict[str, list[str]],
) -> None:
    """`items` are (index, title, Mol block) for one kind of block (2d or 3d)."""

    def fail(check: str, row: str) -> None:
        stats[f"{kind}_{check}"] += 1
        failures.setdefault(f"{kind}.{check}", []).append(row)

    work: Path = args.out
    sdf_in = work / f"{kind}.in.sdf"
    sdf_out = work / f"{kind}.zchem.sdf"
    sdf_in.write_text("".join(with_title(b, t) + "$$$$\n" for _, t, b in items))
    z_read = zchem_smiles_from_sdf(args.zchem, sdf_in)
    run(
        [
            args.zchem,
            "convert",
            "--in",
            "sdf",
            "--out",
            "sdf",
            "-o",
            str(sdf_out),
            str(sdf_in),
        ]
    )
    z_blocks = split_sdf(sdf_out.read_text())
    z_reread = zchem_smiles_from_sdf(args.zchem, sdf_out)

    for i, title, block in items:
        ref = Chem.MolFromMolBlock(block)
        if ref is None:
            stats[f"{kind}_rdkit_rejects_own_block"] += 1
            continue
        stats[f"{kind}_total"] += 1
        ref_smi = canon(ref)
        ref_inchi = inchi(ref)
        rdkit_stable = ref_smi == r_smi[i]
        if not rdkit_stable:
            fail("rdkit_loss", f"{smiles[i]}\t{r_smi[i]}\t{ref_smi}")

        zs = z_read.get(title)
        if zs is None:
            fail("read_fail", smiles[i])
            continue
        back = Chem.MolFromSmiles(zs)
        got = canon(back)
        zb = z_blocks.get(title)
        zmol = Chem.MolFromMolBlock(zb) if zb is not None else None
        read_differs = got != ref_smi or (ref_inchi is not None and inchi(back) != ref_inchi)
        write_differs = zmol is not None and (
            canon(zmol) != ref_smi or (ref_inchi is not None and inchi(zmol) != ref_inchi)
        )
        cage = (
            (read_differs or write_differs)
            and (not read_differs or only_cage_marks(ref, back))
            and (not write_differs or only_cage_marks(ref, zmol))
        )
        if cage:
            fail("cage", f"{smiles[i]}\t{ref_smi}\t{got}\t{canon(zmol)}")
            if cage_inchi_differs(ref, back) or (inchi(zmol) != ref_inchi and cage_inchi_differs(ref, zmol)):
                fail("cage_inchi", f"{smiles[i]}\t{ref_inchi}\t{inchi(back)}\t{inchi(zmol)}")
        if not cage and got != ref_smi:
            fail("read", f"{smiles[i]}\t{zs}\t{ref_smi}\t{got}")
        if not cage and ref_inchi is not None and inchi(back) != ref_inchi:
            fail("read_inchi", f"{smiles[i]}\t{zs}\t{ref_inchi}\t{inchi(back)}")
        if rdkit_stable and z_smi[i] is not None and zs != z_smi[i]:
            fail("self", f"{smiles[i]}\t{z_smi[i]}\t{zs}")

        if zmol is None:
            fail("write_fail", smiles[i])
            continue
        if not cage and canon(zmol) != ref_smi:
            fail("write", f"{smiles[i]}\t{ref_smi}\t{canon(zmol)}")
        if not cage and ref_inchi is not None and inchi(zmol) != ref_inchi:
            fail("write_inchi", f"{smiles[i]}\t{ref_inchi}\t{inchi(zmol)}")
        if z_reread.get(title) != zs:
            fail("reread", f"{smiles[i]}\t{zs}\t{z_reread.get(title)}")


CHECKS = (
    "rdkit_loss",
    "read_fail",
    "read",
    "read_inchi",
    "self",
    "write_fail",
    "write",
    "write_inchi",
    "cage",
    "cage_inchi",
    "reread",
)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--limit", type=int)
    ap.add_argument(
        "--embed",
        type=int,
        default=2000,
        help="number of molecules to embed in 3D (0: none)",
    )
    ap.add_argument("--max-atoms", type=int, default=60, help="heavy-atom limit for 3D embedding")
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare_molfile"))
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--hs", action="store_true", help="draw the 2D blocks with explicit hydrogens")
    ap.add_argument("--v3000", action="store_true", help="have RDKit write V3000 blocks")
    ap.add_argument("--brief", action="store_true", help="one summary line per kind")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    all_smiles = read_smiles(args.file, args.limit)
    smiles: list[str] = []
    mols: list[Chem.Mol] = []
    for s in all_smiles:
        m = Chem.MolFromSmiles(s)
        if m is not None and m.GetNumAtoms() > 0:
            smiles.append(s)
            mols.append(m)
    r_smi = [Chem.MolToSmiles(m) for m in mols]
    z_smi = zchem_canon(args.zchem, smiles, args.out / "input.smi")

    stats: Counter[str] = Counter()
    failures: dict[str, list[str]] = {}

    items_2d = []
    for i, m in enumerate(mols):
        block = block_2d(m, args.hs, args.v3000)
        if block is not None:
            items_2d.append((i, str(i), block))
    compare("2d", items_2d, smiles, z_smi, r_smi, args, stats, failures)

    items_3d = []
    if args.embed > 0:
        # Spread the subset over the file and prefer molecules with stereo.
        candidates = [
            i
            for i, m in enumerate(mols)
            if m.GetNumHeavyAtoms() <= args.max_atoms and ("@" in r_smi[i] or "/" in r_smi[i] or "\\" in r_smi[i])
        ]
        step = max(1, len(candidates) // args.embed)
        for i in candidates[::step][: args.embed]:
            block = block_3d(mols[i], args.seed, args.v3000)
            if block is not None:
                items_3d.append((i, str(i), block))
        compare("3d", items_3d, smiles, z_smi, r_smi, args, stats, failures)

    for name, rows in failures.items():
        (args.out / f"{args.file.stem}.{name}.tsv").write_text("".join(r + "\n" for r in rows))

    for kind in ("2d", "3d"):
        if not stats[f"{kind}_total"]:
            continue
        if args.brief:
            print(
                f"{args.file.name} {kind}: n={stats[f'{kind}_total']} "
                + " ".join(f"{c}={stats[f'{kind}_{c}']}" for c in CHECKS)
            )
            continue
        print(f"{kind} Mol blocks         {stats[f'{kind}_total']}")
        for c in CHECKS:
            print(f"  {c:<18}  {stats[f'{kind}_{c}']}")
    if not args.brief:
        print(f"details               {args.out}/{args.file.stem}.*.tsv")


if __name__ == "__main__":
    main()
