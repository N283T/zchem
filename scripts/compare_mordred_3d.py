#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["mordredcommunity", "rdkit"]
# ///
"""Differential test of `zchem mordred --3d` against mordred's 3D descriptors.

From a SMILES file this keeps ordinary organic molecules (elements H, B, C,
N, O, F, Si, P, S, Cl, Br, I, at most MAX_HEAVY heavy atoms), takes a fixed
random sample, and lets RDKit embed each with its hydrogens (ETKDGv3, fixed
seed) into an SD file. Both toolkits then read that file with the hydrogen
atoms kept, so they see the same coordinates to the four decimals of the
Molfile: mordredcommunity computes the families of
`Calculator(descriptors, ignore_3D=False)` that have 3D descriptors (CPSA,
GeometricalIndex, GravitationalIndex, MoRSE, MomentOfInertia, PBF;
`--families A,B` for others, `--families all` for all 1,826 descriptors)
and zchem `mordred --3d`.

Values are compared as in `compare_mordred.py`: both missing agree, one
missing is a mismatch, numbers agree within ABS_TOL + REL_TOL * |m|, with
that script's looser relative tolerance for its eigen-decomposition and
Autocorrelation families. The 3D families all use the strict one. The SD
file and mordred's results are cached under OUT; mismatches go to
`OUT/STEM.mismatch.tsv`. The last line counts the molecules with a mismatch
for which RDKit's hybridization read from the Mol block differs from that of
a re-sanitized copy (`rdkit_reread`): RDKit keeps the sp3 it assigns while a
four-coordinate atom carries a chirality tag from the coordinates, which
changes Gasteiger charges and so CPSA (see docs/mordred-differences.md).

`--write-reference TSV` takes an SD file instead and writes mordred's values
(all 1,826 descriptors) for each of its records, the unit test data of
`src/mordred/tests.zig`.

Usage:
    uv run scripts/compare_mordred_3d.py FILE.smi [--sample N] [--seed S]
        [--max-heavy K] [--families A,B] [--nproc P] [--zchem PATH]
        [--out DIR] [--brief]
    uv run scripts/compare_mordred_3d.py FILE.sdf --write-reference TSV
"""

from __future__ import annotations

import argparse
import math
import multiprocessing
import os
import random
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_mordred import ABS_TOL, LOOSE_FAMILIES, LOOSE_REL_TOL, REL_TOL  # noqa: E402

FAMILIES_3D = [
    "CPSA",
    "GeometricalIndex",
    "GravitationalIndex",
    "MoRSE",
    "MomentOfInertia",
    "PBF",
]
ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}

_calc = None


def _init_worker(families: list[str] | None) -> None:
    global _calc
    from mordred import Calculator, descriptors
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")
    _calc = Calculator(descriptors, ignore_3D=False)
    if families:
        _calc.descriptors = [
            d for d in _calc.descriptors if d.__module__.split(".")[-1] in families
        ]


def _run_block(block: str) -> list[str] | None:
    import warnings

    from rdkit import Chem

    mol = Chem.MolFromMolBlock(block, removeHs=False)
    if mol is None:
        return None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = _calc(mol)
    out = []
    for v in result.values():
        if hasattr(v, "error"):
            out.append(
                "!"
                + type(v.error).__name__
                + ":"
                + str(v.error).replace("\t", " ").replace("\n", " ")[:80]
            )
        else:
            # MomentOfInertia comes from np.linalg.eig, as a complex number
            # with a zero imaginary part.
            f = (
                float(v.real)
                if isinstance(v, complex) or hasattr(v, "imag")
                else float(v)
            )
            out.append("" if math.isnan(f) else repr(f))
    return out


def _embed(item: tuple[str, str, int]) -> str | None:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem

    RDLogger.DisableLog("rdApp.*")
    smiles, name, seed = item
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.maxIterations = 200
    if AllChem.EmbedMolecule(mol, params) != 0:
        return None
    mol.SetProp("_Name", name)
    return Chem.MolToMolBlock(mol)


def organic(smiles: str, max_heavy: int) -> bool:
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumAtoms() > max_heavy:
        return False
    return all(a.GetAtomicNum() in ORGANIC for a in mol.GetAtoms())


def descriptor_table(families: list[str] | None) -> list[tuple[str, str]]:
    from mordred import Calculator, descriptors

    calc = Calculator(descriptors, ignore_3D=False)
    return [
        (d.__module__.split(".")[-1], str(d))
        for d in calc.descriptors
        if not families or d.__module__.split(".")[-1] in families
    ]


def read_blocks(path: Path) -> list[str]:
    """Mol blocks of an SD file, without the `$$$$` lines."""
    blocks = []
    current: list[str] = []
    for line in path.read_text().splitlines(keepends=True):
        if line.startswith("$$$$"):
            blocks.append("".join(current))
            current = []
        else:
            current.append(line)
    return blocks


def rdkit_reread(block: str) -> bool:
    """Whether RDKit's hybridization of the molecule read from the Mol block
    differs from that of a re-sanitized copy."""
    from rdkit import Chem

    mol = Chem.MolFromMolBlock(block, removeHs=False)
    if mol is None:
        return False
    copy = Chem.Mol(mol)
    Chem.SanitizeMol(copy)
    return any(
        a.GetHybridization() != b.GetHybridization()
        for a, b in zip(mol.GetAtoms(), copy.GetAtoms())
    )


def block_name(block: str) -> str:
    return block.split("\n", 1)[0].strip()


def write_reference(sdf: Path, path: Path) -> None:
    """mordred's values for every record of a small SD file."""
    _init_worker(None)
    names = [n for _, n in descriptor_table(None)]
    with path.open("w") as f:
        f.write("name\t" + "\t".join(names) + "\n")
        for block in read_blocks(sdf):
            row = _run_block(block)
            f.write(
                block_name(block)
                + "\t"
                + "\t".join("" if v.startswith("!") else v for v in row)
                + "\n"
            )


def agree(z: str, m: str, rel: float) -> bool:
    z_missing = z == ""
    m_missing = m == "" or m.startswith("!")
    if z_missing or m_missing:
        return z_missing and m_missing
    zf, mf = float(z), float(m)
    if math.isinf(mf) or math.isinf(zf):
        return zf == mf
    return abs(zf - mf) <= ABS_TOL + rel * abs(mf)


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("input", type=Path)
    ap.add_argument(
        "--sample",
        type=int,
        default=2000,
        help="random sample size (0: every organic molecule)",
    )
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--max-heavy", type=int, default=50)
    ap.add_argument(
        "--families",
        default=",".join(FAMILIES_3D),
        help="comma-separated mordred modules",
    )
    ap.add_argument("--nproc", type=int, default=os.cpu_count())
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/mordred3d"))
    ap.add_argument(
        "--brief", action="store_true", help="table only, no example mismatches"
    )
    ap.add_argument(
        "--write-reference",
        type=Path,
        help="write mordred's values for the records of the SD file and stop",
    )
    args = ap.parse_args()

    if args.write_reference:
        write_reference(args.input, args.write_reference)
        return 0

    families = (
        None if args.families == "all" else [f for f in args.families.split(",") if f]
    )
    args.out.mkdir(parents=True, exist_ok=True)
    tag = f"{args.input.stem}.n{args.sample}.s{args.seed}.h{args.max_heavy}"
    sdf = args.out / f"{tag}.sdf"
    if not sdf.exists():
        entries = []
        for i, line in enumerate(args.input.read_text().splitlines()):
            parts = line.split()
            if parts:
                entries.append((parts[0], parts[1] if len(parts) > 1 else str(i)))
        with multiprocessing.Pool(args.nproc) as pool:
            keep = pool.starmap(
                organic, [(s, args.max_heavy) for s, _ in entries], chunksize=256
            )
        entries = [e for e, k in zip(entries, keep) if k]
        if args.sample and args.sample < len(entries):
            idx = sorted(
                random.Random(args.seed).sample(range(len(entries)), args.sample)
            )
            entries = [entries[i] for i in idx]
        with multiprocessing.Pool(args.nproc) as pool:
            blocks = pool.map(
                _embed, [(s, n, args.seed) for s, n in entries], chunksize=4
            )
        failed = sum(b is None for b in blocks)
        sdf.write_text("".join(b + "$$$$\n" for b in blocks if b is not None))
        print(f"{len(entries)} molecules, {failed} not embedded", file=sys.stderr)

    blocks = read_blocks(sdf)
    smiles_of = {}
    fam_tag = "-".join(sorted(families)) if families else "all"
    ref_path = args.out / f"{tag}.{fam_tag}.ref.tsv"
    names = [n for _, n in descriptor_table(families)]
    if ref_path.exists():
        lines = ref_path.read_text().splitlines()
        ref_time = float(lines[0].split("\t")[0].split("=")[1])
        ref = {line.split("\t")[0]: line.split("\t")[1:] for line in lines[1:]}
    else:
        start = time.perf_counter()
        with multiprocessing.Pool(
            args.nproc, initializer=_init_worker, initargs=(families,)
        ) as pool:
            results = pool.map(_run_block, blocks, chunksize=2)
        ref_time = time.perf_counter() - start
        ref = {}
        with ref_path.open("w") as f:
            f.write(f"time={ref_time:.3f}\t" + "\t".join(names) + "\n")
            for block, r in zip(blocks, results):
                if r is None:
                    continue
                ref[block_name(block)] = r
                f.write(block_name(block) + "\t" + "\t".join(r) + "\n")

    start = time.perf_counter()
    z_rows = {}
    with subprocess.Popen(
        [args.zchem, "mordred", "--3d", str(sdf)],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
    ) as proc:
        header = proc.stdout.readline().rstrip("\n").split("\t")[1:]
        # The last header cell names the name (record title) column.
        if header and header[-1] == "name":
            header.pop()
        n = len(header)
        wanted = set(names)
        keep = [i for i, name in enumerate(header) if name in wanted]
        for line in proc.stdout:
            cells = line.rstrip("\n").split("\t")
            z_rows[cells[n + 1]] = [cells[1 + i] for i in keep]
            smiles_of[cells[n + 1]] = cells[0]
    z_time = time.perf_counter() - start
    z_names = [header[i] for i in keep]
    z_col = {name: i for i, name in enumerate(z_names)}
    if [x for x in names if x in z_col] != z_names:
        print("zchem's descriptor order differs from mordred's", file=sys.stderr)

    family_of = dict((nm, f) for f, nm in descriptor_table(families))
    stats: dict[str, list[int]] = {}
    max_rel: dict[str, float] = {}
    order: list[str] = []
    mismatch_lines = []
    molecules = [m for m in ref if m in z_rows]
    for j, name in enumerate(names):
        fam = family_of[name]
        if fam not in stats:
            stats[fam] = [0, 0, 0, 0]
            max_rel[fam] = 0.0
            order.append(fam)
        st = stats[fam]
        st[0] += 1
        if name not in z_col:
            continue
        st[1] += 1
        st[3] = len(molecules)
        rel = LOOSE_REL_TOL if fam in LOOSE_FAMILIES else REL_TOL
        k = z_col[name]
        for mol in molecules:
            z = z_rows[mol][k]
            m = ref[mol][j]
            if not agree(z, m, rel):
                st[2] += 1
                mismatch_lines.append(f"{mol}\t{smiles_of[mol]}\t{name}\t{z}\t{m}\n")
            elif (
                z != ""
                and m != ""
                and abs(float(m)) >= 1e-6
                and not math.isinf(float(m))
            ):
                max_rel[fam] = max(
                    max_rel[fam], abs(float(z) - float(m)) / abs(float(m))
                )

    (args.out / f"{tag}.{fam_tag}.mismatch.tsv").write_text("".join(mismatch_lines))
    print(
        f"{'family':28} {'mordred':>7} {'zchem':>6} {'mols':>6} {'mismatch':>8} {'mols_bad':>8} {'max_rel':>8}"
    )
    bad_mols_of: dict[str, set[str]] = {}
    for line in mismatch_lines:
        mol, _, name = line.split("\t")[:3]
        bad_mols_of.setdefault(family_of[name], set()).add(mol)
    total = [0, 0, 0]
    for fam in order:
        d, impl, mm, nm = stats[fam]
        total[0] += d
        total[1] += impl
        total[2] += mm
        bad = len(bad_mols_of.get(fam, ()))
        print(f"{fam:28} {d:7} {impl:6} {nm:6} {mm:8} {bad:8} {max_rel[fam]:8.1e}")
    print(f"{'total':28} {total[0]:7} {total[1]:6} {len(molecules):6} {total[2]:8}")
    print(
        f"mordred: {ref_time:.1f} s for {len(ref)} molecules (nproc={args.nproc}); zchem: {z_time:.2f} s, 1 thread"
    )
    bad_mols = {line.split("\t")[0] for line in mismatch_lines}
    block_of = {block_name(b): b for b in blocks}
    reread = sorted(m for m in bad_mols if rdkit_reread(block_of[m]))
    print(
        f"molecules with a mismatch: {len(bad_mols)}, rdkit_reread: {len(reread)}"
        + (f" ({' '.join(reread[:10])})" if reread else "")
    )
    if not args.brief:
        shown: dict[str, int] = {}
        for line in mismatch_lines:
            name = line.split("\t")[2]
            if shown.get(name, 0) < 3:
                shown[name] = shown.get(name, 0) + 1
                print(line, end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
