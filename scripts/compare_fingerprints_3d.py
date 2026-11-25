#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit", "numpy", "scipy", "e3fp", "mapchiral", "mmh3"]
# ///
"""Differential test of the fingerprints of 3D conformers and of MAP4C.

RDKit embeds one conformer with hydrogens (ETKDG, fixed seed) of each
ordinary organic molecule (H, B, C, N, O, F, Si, P, S, Cl, Br, I; at most
`--max-heavy` heavy atoms) and writes them to an SD file, which both
toolkits read. Per test, the number of molecules whose result differs;
mismatches go to `OUT/STEM.NAME.tsv`.

Tests (see `--only`):

- pharm3d: `zchem fp --type gobbi3d|pharm3d` against RDKit's
  `Gen2DFingerprint(mol, factory, dMat=Chem.Get3DDistanceMatrix(mol))` for
  the Gobbi factory, the BaseFeatures factory and custom bins, counts and
  bit ids. Molecules for which RDKit raises (a scaffold of bins pruned by
  the triangle inequality) are counted as `rd_error` and not compared.
- e3fp: `zchem fp --type e3fp` against `e3fp.pipeline.fprints_from_mol`
  for the same conformer (SD read the way e3fp reads it, hydrogens
  removed): unfolded and folded bits, counts, and the options of the
  package. Needs the `e3fp` and `mmh3` packages.
- e3fp_conformers: molecules with several conformers, written as
  consecutive records of one name; `--first N` and `--conformers union`
  against `fprints_from_mol(mol, {"first": N})` of the e3fp package, whose
  per-conformer fingerprints are united (bits) or added (counts) here, as
  the package has no fingerprint of a whole molecule.
- electroshape: `zchem fp --type electroshape` against
  `oddt.shape.electroshape` (ODDT 0.7, `shape.py` taken from the PyPI
  source distribution; it is loaded alone, as the package does not build
  with current tools), given RDKit's Gasteiger charges (12 iterations;
  ODDT's own default is 50) and float32 coordinates and charges as ODDT
  stores them. Values must agree to 1e-4.
- map4c: `zchem fp --type map4c` against `mapchiral.encode` (needs the
  `mapchiral` package), same permutations and seed.

Usage:
    uv run scripts/compare_fingerprints_3d.py FILE.smi [--limit N]
        [--max-heavy N] [--only NAME,...] [--zchem PATH] [--out DIR]
        [--jobs N] [--oddt-shape PATH]
"""

from __future__ import annotations

import argparse
import functools
import io
import logging
import multiprocessing
import os
import subprocess
import sys
import tarfile
import urllib.request
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdPartialCharges
from rdkit.Chem.Pharm2D import Gobbi_Pharm2D, SigFactory

RDLogger.DisableLog("rdApp.*")
logging.disable(logging.CRITICAL)

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
SEED = 42


def read_smiles(path: Path) -> list[str]:
    out: list[str] = []
    with path.open() as fh:
        for line in fh:
            parts = line.split()
            if not parts or parts[0].lower() in {"smiles", "smi"}:
                continue
            out.append(parts[0])
    return out


def embed(smi: str, max_heavy: int) -> str | None:
    """A Mol block with hydrogens and one conformer, or None."""
    mol = Chem.MolFromSmiles(smi)
    if mol is None or mol.GetNumHeavyAtoms() > max_heavy or mol.GetNumHeavyAtoms() < 2:
        return None
    if any(a.GetAtomicNum() not in ORGANIC for a in mol.GetAtoms()):
        return None
    if len(Chem.GetMolFrags(mol)) > 1:
        return None
    mh = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = SEED
    ps.maxIterations = 50
    if AllChem.EmbedMolecule(mh, ps) != 0:
        return None
    return Chem.MolToMolBlock(mh)


def make_sdf(smiles: list[str], limit: int, max_heavy: int, jobs: int, path: Path) -> int:
    """Embeds molecules until `limit` conformers exist; returns the count."""
    count = 0
    start = 0
    with multiprocessing.Pool(jobs) as pool, path.open("w") as fh:
        while count < limit and start < len(smiles):
            batch = smiles[start : start + max(2 * (limit - count), 64)]
            start += len(batch)
            blocks = pool.map(functools.partial(embed, max_heavy=max_heavy), batch, chunksize=8)
            for block in blocks:
                if block is None or count >= limit:
                    continue
                fh.write(f"mol{count}\n" + block.split("\n", 1)[1] + "$$$$\n")
                count += 1
    return count


def run_zchem(zchem: str, args: list[str], sdf: Path) -> list[str]:
    proc = subprocess.run([zchem, "fp", *args, str(sdf)], capture_output=True, text=True)
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem fp {' '.join(args)} failed: {proc.stderr[:500]}")
    lines = proc.stdout.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    return [line.split("\t")[0] for line in lines]


def report(
    name: str,
    total: int,
    bad: list[tuple[int, str, str]],
    out: Path,
    stem: str,
    extra: str = "",
) -> int:
    print(f"{name:34s} {len(bad):6d} / {total}{extra}")
    if bad:
        with (out / f"{stem}.{name}.tsv").open("w") as fh:
            for i, a, b in bad[:500]:
                fh.write(f"{i}\tzchem={a}\treference={b}\n")
    return len(bad)


# ---------------------------------------------------------------------------
# Pharmacophores


def _base_fdef_text() -> str:
    from rdkit import RDConfig

    with open(os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef")) as fh:
        return fh.read()


def base_factory(bins, max_points=3):
    from rdkit.Chem import ChemicalFeatures

    fact = SigFactory.SigFactory(
        ChemicalFeatures.BuildFeatureFactoryFromString(_base_fdef_text()),
        minPointCount=2,
        maxPointCount=max_points,
        trianglePruneBins=False,
    )
    fact.SetBins(bins)
    fact.useCounts = True
    fact.Init()
    return fact


def pharm_reference(args):
    sdf, indices, which, bins = args
    from rdkit.Chem.Pharm2D import Generate

    if which == "gobbi":
        fact = Gobbi_Pharm2D.factory
        fact.useCounts = True
        fact.Init()
    else:
        fact = base_factory(bins, 2 if which == "base2" else 3)
    sup = Chem.SDMolSupplier(str(sdf), removeHs=False)
    out = []
    for i in indices:
        mol = sup[i]
        try:
            sig = Generate.Gen2DFingerprint(mol, fact, dMat=Chem.Get3DDistanceMatrix(mol))
            out.append(sorted(sig.GetNonzeroElements().items()))
        except Exception:  # noqa: BLE001
            out.append(None)
    return out


def fmt_counts(items) -> str:
    return ",".join(f"{k}:{v}" for k, v in items)


def test_pharm3d(args, sdf: Path, n: int, pool) -> int:
    chunks = [list(range(i, min(i + 25, n))) for i in range(0, n, 25)]
    total_bad = 0
    cases = [
        ("gobbi3d", ["--type", "gobbi3d"], "gobbi", None),
        ("pharm3d", ["--type", "pharm3d"], "base", [(0, 2), (2, 5), (5, 8)]),
        (
            "pharm3d_bins",
            ["--type", "pharm3d", "--bins", "0-3,3-6,6-9,9-12"],
            "base",
            [(0, 3), (3, 6), (6, 9), (9, 12)],
        ),
        (
            "pharm3d_2pt",
            ["--type", "pharm3d", "--bins", "1-4,4-8,8-16", "--max-points", "2"],
            "base2",
            [(1, 4), (4, 8), (8, 16)],
        ),
    ]
    for name, zargs, which, bins in cases:
        ref = [x for part in pool.map(pharm_reference, [(sdf, c, which, bins) for c in chunks]) for x in part]
        z = run_zchem(args.zchem, [*zargs, "--format", "counts"], sdf)
        bad = []
        skipped = 0
        for i, (a, r) in enumerate(zip(z, ref)):
            if r is None:
                skipped += 1
                continue
            if a != fmt_counts(r):
                bad.append((i, a[:200], fmt_counts(r)[:200]))
        # Bit ids are the keys of the counts.
        zbits = run_zchem(args.zchem, zargs, sdf)
        for i, (a, r) in enumerate(zip(zbits, ref)):
            if r is not None and a != ",".join(str(k) for k, _ in r):
                bad.append((i, "bits:" + a[:200], ""))
        total_bad += report(name, n - skipped, bad, args.out, args.stem, f"   rd_error {skipped}")
    return total_bad


# ---------------------------------------------------------------------------
# E3FP

E3FP_CASES = [
    ("e3fp_keep_hs", ["--keep-hs"], {"_keep_hs": True}),
    ("e3fp_unfolded", [], {}),
    ("e3fp_4096", ["--size", "4096"], {"bits": 4096}),
    (
        "e3fp_1024_level3",
        ["--size", "1024", "--level", "3"],
        {"bits": 1024, "level": 3},
    ),
    ("e3fp_nostereo", ["--no-stereo"], {"stereo": False}),
    ("e3fp_nodisc", ["--no-disconnected"], {"include_disconnected": False}),
    (
        "e3fp_rdkit_inv",
        ["--rdkit-invariants", "--size", "2048"],
        {"rdkit_invariants": True, "bits": 2048},
    ),
    (
        "e3fp_rm1_level2",
        ["--radius-multiplier", "1.0", "--level", "2"],
        {"radius_multiplier": 1.0, "level": 2},
    ),
    ("e3fp_converge", ["--level", "-1", "--size", "4096"], {"level": -1, "bits": 4096}),
]


def embed_conformers(smi: str, max_heavy: int, n_confs: int):
    """Mol blocks of up to `n_confs` conformers (ETKDG, fixed seed) of a
    molecule with hydrogens, or None."""
    mol = Chem.MolFromSmiles(smi)
    if mol is None or mol.GetNumHeavyAtoms() > max_heavy or mol.GetNumHeavyAtoms() < 2:
        return None
    if any(a.GetAtomicNum() not in ORGANIC for a in mol.GetAtoms()):
        return None
    if len(Chem.GetMolFrags(mol)) > 1:
        return None
    mh = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = SEED
    ps.maxIterations = 50
    ids = list(AllChem.EmbedMultipleConfs(mh, n_confs, ps))
    if len(ids) < 2:
        return None
    return [Chem.MolToMolBlock(mh, confId=i) for i in ids]


def make_multi_sdf(smiles: list[str], limit: int, max_heavy: int, jobs: int, path: Path) -> list[int]:
    """Writes molecules with 2 to 4 conformers, one record per conformer, all
    named `molN`; returns the number of records of each molecule."""
    sizes: list[int] = []
    start = 0
    with multiprocessing.Pool(jobs) as pool, path.open("w") as fh:
        while len(sizes) < limit and start < len(smiles):
            batch = smiles[start : start + max(2 * (limit - len(sizes)), 64)]
            start += len(batch)
            for blocks in pool.map(
                functools.partial(embed_conformers, max_heavy=max_heavy, n_confs=4), batch, chunksize=4
            ):
                if blocks is None or len(sizes) >= limit:
                    continue
                for block in blocks:
                    fh.write(f"mol{len(sizes)}\n" + block.split("\n", 1)[1] + "$$$$\n")
                sizes.append(len(blocks))
    return sizes


def e3fp_conformers_reference(args):
    """For each molecule (given by its first record and its conformer count)
    the fingerprints of its conformers, the package's way."""
    sdf, groups, params, counts, first = args
    from e3fp.pipeline import fprints_from_mol

    sup = Chem.SDMolSupplier(str(sdf), removeHs=True)
    out = []
    for begin, size in groups:
        try:
            mol = Chem.Mol(sup[begin])
            mol.RemoveAllConformers()
            for i in range(begin, begin + size):
                mol.AddConformer(sup[i].GetConformer(), assignId=True)
            fps = fprints_from_mol(mol, {"first": first, "counts": counts, **params})
            if counts:
                out.append([sorted((int(k), int(v)) for k, v in fp.counts.items()) for fp in fps])
            else:
                out.append([sorted(int(x) for x in fp.indices) for fp in fps])
        except Exception as exc:  # noqa: BLE001
            out.append(("error", repr(exc)[:100]))
    return out


E3FP_CONFORMER_CASES = [
    # name, zchem options, e3fp parameters, counts, first, union
    ("e3fp_conf_each", [], {}, False, -1, False),
    ("e3fp_conf_first2", ["--first", "2"], {}, False, 2, False),
    ("e3fp_conf_union", ["--conformers", "union"], {}, False, -1, True),
    ("e3fp_conf_union_counts", ["--conformers", "union"], {}, True, -1, True),
    (
        "e3fp_conf_union_first3_4096_counts",
        ["--conformers", "union", "--first", "3", "--size", "4096"],
        {"bits": 4096},
        True,
        3,
        True,
    ),
    (
        "e3fp_conf_union_first1_level3",
        ["--conformers", "union", "--first", "1", "--level", "3"],
        {"level": 3},
        False,
        1,
        True,
    ),
]


def test_e3fp_conformers(args, smiles: list[str], pool) -> int:
    sdf = args.out / f"{args.stem}.multi.sdf"
    if args.reuse and sdf.exists() and (args.out / f"{args.stem}.multi.sizes").exists():
        sizes = [int(x) for x in (args.out / f"{args.stem}.multi.sizes").read_text().split()]
    else:
        sizes = make_multi_sdf(smiles, max(args.limit // 4, 50), args.max_heavy, args.jobs, sdf)
        (args.out / f"{args.stem}.multi.sizes").write_text(" ".join(map(str, sizes)))
    print(f"molecules with conformers: {len(sizes)} ({sum(sizes)} records)")
    starts = [sum(sizes[:i]) for i in range(len(sizes))]
    groups = list(zip(starts, sizes))
    chunks = [groups[i : i + 10] for i in range(0, len(groups), 10)]
    total_bad = 0
    for name, zargs, params, counts, first, union in E3FP_CONFORMER_CASES:
        ref = [
            x
            for part in pool.map(e3fp_conformers_reference, [(sdf, c, params, counts, first) for c in chunks])
            for x in part
        ]
        z = run_zchem(
            args.zchem,
            ["--type", "e3fp", *zargs, *(["--format", "counts"] if counts else [])],
            sdf,
        )

        def text(items, counts=counts):
            return ",".join(f"{k}:{v}" for k, v in items) if counts else ",".join(str(k) for k in items)

        want: list[str] = []
        errors = 0
        skip_groups = set()
        for gi, r in enumerate(ref):
            if isinstance(r, tuple):
                errors += 1
                skip_groups.add(gi)
                # Keep the line count: zchem still writes lines for it.
                want += [None] * (1 if union else min(sizes[gi], first if first > 0 else sizes[gi]))
            elif union:
                merged: dict[int, int] = {}
                for fp in r:
                    for item in fp:
                        k, v = item if counts else (item, 1)
                        merged[k] = merged.get(k, 0) + v
                want.append(text(sorted(merged.items()) if counts else sorted(merged)))
            else:
                want += [text(fp) for fp in r]
        bad = []
        if len(z) != len(want):
            bad.append((-1, f"{len(z)} lines", f"{len(want)} lines"))
        else:
            for i, (a, w) in enumerate(zip(z, want)):
                if w is not None and a != w:
                    bad.append((i, a[:300], w[:300]))
        total_bad += report(name, len(groups) - errors, bad, args.out, args.stem, f"   ref_error {errors}")
    return total_bad


def e3fp_reference(args):
    sdf, indices, params, counts = args
    from e3fp.pipeline import fprints_from_mol

    params = dict(params)
    keep_hs = params.pop("_keep_hs", False)
    # Hydrogens removed, as e3fp reads SD files.
    sup = Chem.SDMolSupplier(str(sdf), removeHs=not keep_hs)
    out = []
    for i in indices:
        mol = sup[i]
        try:
            fp = fprints_from_mol(mol, {"first": 1, "counts": counts, **params})[0]
            if counts:
                out.append(sorted((int(k), int(v)) for k, v in fp.counts.items()))
            else:
                out.append([int(x) for x in fp.indices])
        except Exception as exc:  # noqa: BLE001
            out.append(("error", repr(exc)[:100]))
    return out


def test_e3fp(args, sdf: Path, n: int, pool) -> int:
    chunks = [list(range(i, min(i + 25, n))) for i in range(0, n, 25)]
    total_bad = 0
    for name, zargs, params in E3FP_CASES:
        for counts in (False, True):
            if counts and name not in ("e3fp_unfolded", "e3fp_4096"):
                continue
            label = name + ("_counts" if counts else "")
            ref = [x for part in pool.map(e3fp_reference, [(sdf, c, params, counts) for c in chunks]) for x in part]
            z = run_zchem(
                args.zchem,
                ["--type", "e3fp", *zargs, *(["--format", "counts"] if counts else [])],
                sdf,
            )
            bad = []
            errors = 0
            for i, (a, r) in enumerate(zip(z, ref)):
                if isinstance(r, tuple):
                    errors += 1
                    continue
                want = ",".join(f"{k}:{v}" for k, v in r) if counts else ",".join(str(k) for k in sorted(r))
                if a != want:
                    bad.append((i, a[:300], want[:300]))
            total_bad += report(label, n - errors, bad, args.out, args.stem, f"   ref_error {errors}")
    return total_bad


# ---------------------------------------------------------------------------
# ElectroShape


def load_oddt_shape(path: str | None, cache: Path):
    import importlib.util

    target = Path(path) if path else cache / "oddt_shape.py"
    if not target.exists():
        meta = __import__("json").load(urllib.request.urlopen("https://pypi.org/pypi/oddt/0.7/json"))
        url = next(f["url"] for f in meta["urls"] if f["packagetype"] == "sdist")
        data = urllib.request.urlopen(url).read()
        with tarfile.open(fileobj=io.BytesIO(data)) as tar:
            member = next(m for m in tar.getmembers() if m.name.endswith("oddt/shape.py"))
            target.write_bytes(tar.extractfile(member).read())
    spec = importlib.util.spec_from_file_location("oddt_shape", target)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class FakeMol:
    """The parts of ODDT's Molecule that `electroshape` reads."""

    def __init__(self, coords, charge):
        self.atom_dict = {"coords": coords, "charge": charge}
        self.title = ""


def test_electroshape(args, sdf: Path, n: int) -> int:
    shape = load_oddt_shape(args.oddt_shape, args.out)
    z = run_zchem(args.zchem, ["--type", "electroshape"], sdf)
    sup = Chem.SDMolSupplier(str(sdf), removeHs=False)
    bad = []
    skipped = 0
    worst = 0.0
    for i in range(n):
        mol = sup[i]
        rdPartialCharges.ComputeGasteigerCharges(mol, 12)
        coords = np.array(mol.GetConformer().GetPositions(), dtype=np.float32)
        charge = np.array(
            [a.GetDoubleProp("_GasteigerCharge") if a.GetAtomicNum() > 1 else 0.0 for a in mol.GetAtoms()],
            dtype=np.float32,
        )
        with np.errstate(all="ignore"):
            want = shape.electroshape(FakeMol(coords, charge))
        if not z[i]:
            skipped += 1
            continue
        got = np.array([float(x) for x in z[i].split(",")])
        if np.isnan(want).any() or np.isnan(got).any():
            if not (np.isnan(want) == np.isnan(got)).all():
                bad.append((i, z[i][:200], str(list(want))[:200]))
            skipped += 1
            continue
        diff = float(np.max(np.abs(got - want)))
        worst = max(worst, diff)
        if diff > 1e-4:
            bad.append((i, z[i][:200], ",".join(f"{x:.8f}" for x in want)[:200]))
    return report(
        "electroshape",
        n - skipped,
        bad,
        args.out,
        args.stem,
        f"   skipped {skipped}  max_abs_diff {worst:.2e}",
    )


# ---------------------------------------------------------------------------
# MAP4C


def map4c_reference(args):
    (smiles,) = args
    import mapchiral.mapchiral as mc

    out = []
    for smi in smiles:
        mol = Chem.MolFromSmiles(smi)
        try:
            out.append(",".join(str(int(x)) for x in mc.encode(mol, max_radius=2, n_permutations=1024, mapping=False)))
        except Exception:  # noqa: BLE001
            out.append(None)
    return out


def test_map4c(args, smiles: list[str], pool) -> int:
    ref = pool.map(map4c_reference, [(smiles[i : i + 50],) for i in range(0, len(smiles), 50)])
    ref = [x for part in ref for x in part]
    smi_path = args.out / f"{args.stem}.map4c.smi"
    smi_path.write_text("\n".join(f"{s} m{i}" for i, s in enumerate(smiles)) + "\n")
    proc = subprocess.run(
        [
            args.zchem,
            "fp",
            "--type",
            "map4c",
            "--smiles-dialect",
            "rdkit",
            str(smi_path),
        ],
        capture_output=True,
        text=True,
    )
    z = [line.split("\t")[0].split(" ")[0] for line in proc.stdout.split("\n")[: len(smiles)]]
    bad = [(i, a[:100], (r or "")[:100]) for i, (a, r) in enumerate(zip(z, ref)) if r is not None and a != r]
    skipped = sum(r is None for r in ref)
    return report(
        "map4c",
        len(smiles) - skipped,
        bad,
        args.out,
        args.stem,
        f"   ref_error {skipped}",
    )


# ---------------------------------------------------------------------------


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--limit", type=int, default=1000, help="molecules (conformers) to compare")
    ap.add_argument("--max-heavy", type=int, default=40)
    ap.add_argument("--only", default="pharm3d,e3fp,e3fp_conformers,electroshape,map4c")
    ap.add_argument(
        "--zchem",
        default=str(Path(__file__).resolve().parent.parent / "zig-out" / "bin" / "zchem"),
    )
    ap.add_argument("--out", type=Path, default=Path("work/fp3d"))
    ap.add_argument("--reuse", action="store_true", help="use the conformers file of an earlier run")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    ap.add_argument(
        "--oddt-shape",
        default=None,
        help="oddt/shape.py of ODDT 0.7 (default: downloaded from PyPI)",
    )
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    args.stem = args.file.stem
    only = set(args.only.split(","))

    smiles = read_smiles(args.file)
    sdf = args.out / f"{args.stem}.conformers.sdf"
    if only & {"pharm3d", "e3fp", "electroshape"}:
        # Candidates beyond the limit make up for failed embeddings.
        if args.reuse and sdf.exists():
            n = sdf.read_text().count("$$$$")
        else:
            n = make_sdf(smiles, args.limit, args.max_heavy, args.jobs, sdf)
        print(f"conformers: {n}")
    total = 0
    with multiprocessing.Pool(args.jobs) as pool:
        if "pharm3d" in only:
            total += test_pharm3d(args, sdf, n, pool)
        if "e3fp" in only:
            total += test_e3fp(args, sdf, n, pool)
        if "e3fp_conformers" in only:
            total += test_e3fp_conformers(args, smiles, pool)
        if "electroshape" in only:
            total += test_electroshape(args, sdf, n)
        if "map4c" in only:
            ok = [
                s
                for s in smiles
                if (m := Chem.MolFromSmiles(s)) is not None
                and all(a.GetAtomicNum() in ORGANIC for a in m.GetAtoms())
                and 2 <= m.GetNumHeavyAtoms() <= args.max_heavy
            ]
            total += test_map4c(args, ok[: args.limit], pool)
    print(f"total mismatches: {total}")
    return 0 if total == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
