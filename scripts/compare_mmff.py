#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Test of zchem's MMFF94 and MMFF94s against RDKit.

Corpus mode (FILE.smi): a random sample (`--sample`) of the ordinary organic
molecules of the file (elements H, C, N, O, F, Si, P, S, Cl, Br, I, one
fragment or several, up to `--max-heavy` heavy atoms). RDKit adds hydrogens,
embeds a conformer (ETKDGv3, not optimized, so that every term is away from
its minimum) and writes a Mol block; RDKit reads the block back and computes
its MMFF properties and energies (`MMFFGetMoleculeProperties`,
`MMFFGetMoleculeForceField`), `zchem mmff` does the same from the block.
Molecules RDKit has no MMFF types for are left out (`rdkit_untyped`).

Suite mode (`--sdf FILE.sdf`): the records of an SD file as they are, for
RDKit's copy of the MMFF94 validation suite
(`Code/ForceField/MMFF/test_data/MMFF94_dative.sdf` and the like). With
`--log` (the suite's `MMFF94_reference.log` or `MMFF94s_reference.log`)
zchem's terms are also compared with the energies of the reference
implementation, computed with non-bonded terms between fragments, as the
suite does (`--interfragment` is then implied).

For each variant (`--variants`, default both):

  zfail         zchem gives no energy (no type for some atom, or the block
                does not read)
  types         molecules with an atom whose MMFF type differs
  charges       molecules with a partial charge off by more than 1e-4
  bond ... ele  molecules whose energy of that kind of term differs by more
                than 1e-3 kcal/mol (relative above 1000)
  total         the same for the total energy
  log_*         (suite mode with --log) the same against the reference log,
                at 0.01 kcal/mol: the SD files hold coordinates to four
                decimals, and energies at those coordinates differ from the
                log by up to about 0.008 (RDKit's as much as zchem's)
  optimized     (with --optimize N) both minimize from the same start for
                at most N iterations: molecules where the final energies
                differ by more than `--opt-tol` (0.05 kcal/mol by default;
                the two minimizers are the same algorithm, but stop on a
                gradient test and amplify rounding differences on flat
                surfaces), and `not_converged` when either one ran out of
                iterations (those are not compared)

Two known causes are counted for every list of differences:

  rdkit_reread  (corpus mode) molecules for which RDKit gets another MMFF
                energy when it reads the molecule from SMILES instead of
                the block: RDKit takes every four-coordinate atom of a 3D
                block for sp3 (hybridization is set while the atom carries
                a chiral tag from the coordinates), so a hypervalent sulfur
                is sp3 from the block and sp3d from SMILES, which decides
                whether torsions about its bonds exist. zchem computes the
                hybridization from the molecule, which is RDKit's answer
                from SMILES. Listed on their own, and as `rdkit_reread N`
                after each count
  kekule N      of the molecules listed, those whose RDKit types change with
                the Kekule structure MMFF's aromaticity model starts from
                (RDKit's own result then depends on which Kekule structure
                its `Kekulize` picks, zchem's on which its `kekulize` picks)

Rows behind each count go to `--out` (one TSV file per check), with the
blocks in `input.sdf`.

Usage:
    uv run scripts/compare_mmff.py FILE.smi [--sample N] [--max-heavy N]
                                   [--seed N] [--optimize N] [--zchem PATH]
                                   [--out DIR] [--brief]
    uv run scripts/compare_mmff.py --sdf FILE.sdf [--log FILE.log] ...
"""

from __future__ import annotations

import argparse
import random
import subprocess
import sys
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem import rdForceFieldHelpers as ffh

ORGANIC = {1, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
TERMS = ["bond", "angle", "stretch_bend", "oop", "torsion", "vdw", "electrostatic"]
SETTERS = {
    "bond": "SetMMFFBondTerm",
    "angle": "SetMMFFAngleTerm",
    "stretch_bend": "SetMMFFStretchBendTerm",
    "oop": "SetMMFFOopTerm",
    "torsion": "SetMMFFTorsionTerm",
    "vdw": "SetMMFFVdWTerm",
    "electrostatic": "SetMMFFEleTerm",
}
VARIANT_NAMES = {"mmff94": "MMFF94", "mmff94s": "MMFF94s"}


def choose(path: Path, sample: int, max_heavy: int, seed: int) -> list[tuple[str, str]]:
    lines = [ln.split() for ln in path.read_text().splitlines() if ln.strip()]
    random.Random(seed).shuffle(lines)
    chosen = []
    for f in lines:
        if len(chosen) >= sample:
            break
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


def embed(smiles: str, seed: int) -> str | None:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.maxIterations = 200
    if AllChem.EmbedMolecule(mol, params) != 0:
        return None
    return Chem.MolToMolBlock(mol)


def reread_energy(
    smiles: str, block: str, variant: str, interfrag: bool
) -> float | None:
    """RDKit's MMFF energy of the molecule as read from SMILES (hydrogens
    added, so in the atom order of the block) at the block's coordinates."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    other = read_block(block)
    if other is None or other.GetNumAtoms() != mol.GetNumAtoms():
        return None
    mol.RemoveAllConformers()
    mol.AddConformer(Chem.Conformer(other.GetConformer()), assignId=True)
    props = ffh.MMFFGetMoleculeProperties(mol, mmffVariant=VARIANT_NAMES[variant])
    if props is None:
        return None
    ff = ffh.MMFFGetMoleculeForceField(
        mol, props, ignoreInterfragInteractions=not interfrag
    )
    return ff.CalcEnergy()


def kekule_dependent(block: str) -> bool:
    """Whether RDKit's MMFF types of the molecule change with the Kekule
    structure its aromaticity model starts from."""
    mol = read_block(block)
    if mol is None:
        return False
    found = set()
    seen = set()
    for res in Chem.ResonanceMolSupplier(mol, Chem.KEKULE_ALL):
        r = Chem.RWMol(res)
        for a in r.GetAtoms():
            a.SetIsAromatic(False)
        for b in r.GetBonds():
            b.SetIsAromatic(False)
        key = tuple(str(b.GetBondType()) for b in r.GetBonds())
        if key in seen:
            continue
        seen.add(key)
        Chem.GetSymmSSSR(r)
        r.UpdatePropertyCache(False)
        for a, b in zip(r.GetAtoms(), mol.GetAtoms()):
            a.SetHybridization(b.GetHybridization())
        r.SetProp("_MMFFSanitized", "1")
        props = ffh.MMFFGetMoleculeProperties(r)
        if props is None:
            continue
        found.add(tuple(props.GetMMFFAtomType(i) for i in range(r.GetNumAtoms())))
        if len(found) > 1 or len(seen) > 64:
            break
    return len(found) > 1


def read_block(block: str) -> Chem.Mol | None:
    try:
        return Chem.MolFromMolBlock(block, removeHs=False)
    except Exception:  # noqa: BLE001
        return None


def reference(block: str, variant: str, interfrag: bool, opt_iters: int) -> dict | None:
    """RDKit's types, charges and energies for one block, None when RDKit
    has no MMFF types for it."""
    mol = read_block(block)
    if mol is None:
        return None
    props = ffh.MMFFGetMoleculeProperties(mol, mmffVariant=VARIANT_NAMES[variant])
    if props is None:
        return None
    out = {
        "types": [props.GetMMFFAtomType(i) for i in range(mol.GetNumAtoms())],
        "charges": [props.GetMMFFPartialCharge(i) for i in range(mol.GetNumAtoms())],
    }
    ff = ffh.MMFFGetMoleculeForceField(
        mol, props, ignoreInterfragInteractions=not interfrag
    )
    out["total"] = ff.CalcEnergy()
    for term in TERMS:
        p = ffh.MMFFGetMoleculeProperties(mol, mmffVariant=VARIANT_NAMES[variant])
        for other in TERMS:
            getattr(p, SETTERS[other])(other == term)
        f = ffh.MMFFGetMoleculeForceField(
            mol, p, ignoreInterfragInteractions=not interfrag
        )
        out[term] = f.CalcEnergy()
    if opt_iters > 0:
        m = Chem.Mol(mol)
        p = ffh.MMFFGetMoleculeProperties(m, mmffVariant=VARIANT_NAMES[variant])
        f = ffh.MMFFGetMoleculeForceField(
            m, p, ignoreInterfragInteractions=not interfrag
        )
        status = f.Minimize(maxIts=opt_iters)
        out["optimized"] = f.CalcEnergy()
        out["opt_converged"] = status == 0
    return out


def run(cmd: list[str], stdin: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        cmd, input=stdin, capture_output=True, text=True, timeout=7200
    )


def parse_table(text: str) -> list[dict | None]:
    rows: list[dict | None] = []
    for line in text.splitlines()[1:]:
        f = line.split("\t")
        if len(f) < 11 or f[0] == "":
            rows.append(None)
            continue
        row = {t: float(v) for t, v in zip(["total", *TERMS], f[:8])}
        row["types"] = [int(x) for x in f[8].split(",")] if f[8] else []
        row["charges"] = [float(x) for x in f[9].split(",")] if f[9] else []
        rows.append(row)
    return rows


def parse_optimized(text: str) -> list[tuple[float, bool] | None]:
    out: list[tuple[float, bool] | None] = []
    for record in text.split("$$$$\n"):
        if not record.strip():
            continue
        energy = None
        converged = False
        lines = record.splitlines()
        for i, line in enumerate(lines):
            if line.startswith(">") and "<MMFF_ENERGY>" in line:
                energy = float(lines[i + 1])
            if line.startswith(">") and "<MMFF_CONVERGED>" in line:
                converged = lines[i + 1].strip() == "1"
        out.append(None if energy is None else (energy, converged))
    return out


def parse_log(path: Path) -> dict[str, dict]:
    """Totals per molecule of the reference implementation's log."""
    keys = {
        "TOTAL BOND STRAIN ENERGY": "bond",
        "TOTAL ANGLE STRAIN ENERGY": "angle",
        "TOTAL STRETCH-BEND STRAIN ENERGY": "stretch_bend",
        "TOTAL OUT-OF-PLANE STRAIN ENERGY": "oop",
        "TOTAL TORSION STRAIN ENERGY": "torsion",
    }
    out: dict[str, dict] = {}
    for record in path.read_text().split("****"):
        lines = [ln for ln in record.splitlines()]
        stripped = [ln.strip() for ln in lines if ln.strip()]
        if not stripped:
            continue
        name = stripped[0]
        e: dict = {}
        for ln in stripped:
            if ln.startswith("Total ENERGY (Kcal)"):
                e["total"] = float(ln.split()[-1])
            elif ln.startswith("Net vdW"):
                e["vdw"] = float(ln.split()[-1])
            elif ln.startswith("Electrostatic"):
                e["electrostatic"] = float(ln.split()[-1])
            else:
                for k, v in keys.items():
                    if ln.startswith(k):
                        e[v] = float(ln.split("=")[-1])
        if "total" in e:
            out[name] = e
    return out


def differs(a: float, b: float, tol: float) -> bool:
    return abs(a - b) > tol * max(1.0, abs(b) / 1000.0)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("smi", nargs="?", type=Path)
    ap.add_argument(
        "--sdf", type=Path, help="compare the records of this SD file as they are"
    )
    ap.add_argument(
        "--log", type=Path, help="reference log of the MMFF94 validation suite"
    )
    ap.add_argument("--sample", type=int, default=3000)
    ap.add_argument("--max-heavy", type=int, default=50)
    ap.add_argument("--seed", type=int, default=20261124)
    ap.add_argument("--variants", default="mmff94,mmff94s")
    ap.add_argument(
        "--optimize",
        type=int,
        default=0,
        metavar="N",
        help="also minimize, at most N iterations",
    )
    ap.add_argument("--opt-tol", type=float, default=0.05)
    ap.add_argument(
        "--interfragment",
        action="store_true",
        help="non-bonded terms between fragments too",
    )
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare_mmff"))
    ap.add_argument("--brief", action="store_true")
    args = ap.parse_args()
    RDLogger.DisableLog("rdApp.*")
    interfrag = args.interfragment or args.log is not None

    names: list[str] = []
    blocks: list[str] = []
    smiles_of: dict[str, str] = {}
    if args.sdf:
        for record in args.sdf.read_text().split("$$$$\n"):
            if not record.strip():
                continue
            block = record.split("M  END", 1)[0] + "M  END\n"
            block = block.lstrip("\n")
            names.append(block.split("\n", 1)[0].strip())
            blocks.append(block)
    elif args.smi:
        for n, (smiles, name) in enumerate(
            choose(args.smi, args.sample, args.max_heavy, args.seed)
        ):
            block = embed(smiles, args.seed)
            if block is None:
                continue
            names.append(f"{n}")
            smiles_of[f"{n}"] = smiles
            blocks.append(f"{n}\n" + block.split("\n", 1)[1])
    else:
        ap.error("a SMILES file or --sdf is needed")

    args.out.mkdir(parents=True, exist_ok=True)
    sdf_text = "".join(b + "$$$$\n" for b in blocks)
    (args.out / "input.sdf").write_text(sdf_text)
    log = parse_log(args.log) if args.log else None

    for variant in args.variants.split(","):
        refs = [reference(b, variant, interfrag, args.optimize) for b in blocks]
        cmd = [args.zchem, "mmff", "--variant", variant]
        if interfrag:
            cmd.append("--interfragment")
        res = run(cmd, sdf_text)
        rows = parse_table(res.stdout)
        if len(rows) != len(blocks):
            sys.exit(
                f"zchem mmff: {len(rows)} rows for {len(blocks)} records\n{res.stderr[-2000:]}"
            )
        opt_rows: list = [None] * len(blocks)
        if args.optimize > 0:
            ores = run(
                [*cmd, "--optimize", "--max-iters", str(args.optimize)], sdf_text
            )
            parsed = parse_optimized(ores.stdout)
            # Records zchem cannot optimize are left out of its output.
            k = 0
            for i, row in enumerate(rows):
                if row is not None and k < len(parsed):
                    opt_rows[i] = parsed[k]
                    k += 1

        counts: dict[str, list[str]] = {
            k: []
            for k in [
                "rdkit_untyped",
                "zfail",
                "types",
                "charges",
                *TERMS,
                "total",
                *([f"log_{t}" for t in ["total", *TERMS]] if log else []),
                *(["optimized", "not_converged"] if args.optimize else []),
            ]
        }
        n_compared = 0
        # Molecules RDKit gives another energy when it reads them from SMILES
        # (hybridization, see the module documentation).
        reread: set[str] = set()
        for name, block, ref in zip(names, blocks, refs):
            if ref is None or name not in smiles_of:
                continue
            e = reread_energy(smiles_of[name], block, variant, interfrag)
            if e is not None and differs(e, ref["total"], 1e-3):
                reread.add(name)
        counts["rdkit_reread"] = sorted(
            reread, key=lambda x: int(x) if x.isdigit() else 0
        )
        kekule: dict[str, bool] = {}
        for name, ref, row in zip(names, refs, rows):
            if log is not None and name in log and row is not None:
                for t, v in log[name].items():
                    tol = 0.01
                    if abs(row[t] - v) > tol:
                        counts[f"log_{t}"].append(f"{name}\t{row[t]:.5f}\t{v:.5f}")
            if ref is None:
                counts["rdkit_untyped"].append(name)
                continue
            if row is None:
                counts["zfail"].append(name)
                continue
            n_compared += 1
            if row["types"] != ref["types"]:
                diff = [
                    f"{i}:{a}/{b}"
                    for i, (a, b) in enumerate(zip(row["types"], ref["types"]))
                    if a != b
                ]
                counts["types"].append(f"{name}\t{' '.join(diff)}")
            if len(row["charges"]) == len(ref["charges"]):
                worst = max(
                    (abs(a - b) for a, b in zip(row["charges"], ref["charges"])),
                    default=0.0,
                )
                if worst > 1e-4:
                    counts["charges"].append(f"{name}\t{worst:.6f}")
            for t in [*TERMS, "total"]:
                if differs(row[t], ref[t], 1e-3):
                    counts[t].append(f"{name}\t{row[t]:.6f}\t{ref[t]:.6f}")
        if args.optimize:
            for name, ref, opt in zip(names, refs, opt_rows):
                if ref is None or opt is None:
                    continue
                energy, converged = opt
                if not converged or not ref["opt_converged"]:
                    counts["not_converged"].append(
                        f"{name}\t{int(converged)}\t{int(ref['opt_converged'])}"
                    )
                    continue
                if differs(energy, ref["optimized"], args.opt_tol):
                    counts["optimized"].append(
                        f"{name}\t{energy:.6f}\t{ref['optimized']:.6f}"
                    )

        block_of = dict(zip(names, blocks))
        print(f"{variant}: {len(blocks)} molecules, {n_compared} compared")
        for k, v in counts.items():
            extra = ""
            if k in ("types", "charges", *TERMS, "total", "optimized"):
                listed = [x.split("\t", 1)[0] for x in v]
                for x in listed:
                    if x not in kekule:
                        kekule[x] = kekule_dependent(block_of[x])
                n_reread = sum(1 for x in listed if x in reread)
                n_kekule = sum(1 for x in listed if kekule[x])
                extra = f"  (rdkit_reread {n_reread}, kekule {n_kekule})"
            print(f"  {k:<16} {len(v)}{extra}")
            (args.out / f"{variant}_{k}.tsv").write_text("".join(x + "\n" for x in v))
            if not args.brief:
                for x in v[:5]:
                    print(f"      {x}")


if __name__ == "__main__":
    main()
