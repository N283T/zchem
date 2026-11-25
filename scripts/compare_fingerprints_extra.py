#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit", "numpy", "mapchiral", "mmh3", "scipy"]
# ///
"""Differential test of the fingerprints that are not in compare_fingerprints.py:
MQN, MAP4, MAP4C, E3FP, and the Morgan, atom-pair and torsion generator
options with their additional outputs.

Only ordinary organic molecules are compared (H, B, C, N, O, F, Si, P, S,
Cl, Br, I; at most `--max-heavy` heavy atoms; RDKit must read them), as in
compare_fingerprints.py. Per test, the number of molecules whose result
differs; mismatches go to `OUT/STEM.NAME.tsv`. A molecule whose marks on the
bridgeheads of an achiral cage zchem drops ("Cage bridgeheads" in
docs/rdkit-differences.md; `compare_rdkit.cage_input_texts`, atoms in the
same order, and as RDKit's canonical SMILES) is given to the reference again
without those marks; a
difference that goes away then is counted in the `cage` column
(`OUT/STEM.NAME.cage.tsv`) instead.

Tests (see `--only`):

- mqn: `zchem fp --type mqn` against `rdMolDescriptors.MQNs_`.

Usage:
    uv run scripts/compare_fingerprints_extra.py FILE.smi [--limit N]
        [--max-heavy N] [--only NAME,...] [--zchem PATH] [--out DIR]
        [--jobs N]
"""

from __future__ import annotations

import argparse
import functools
import multiprocessing
import os
import random
import subprocess
import sys
import tempfile
import zlib
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator as rfg
from rdkit.Chem import rdMHFPFingerprint, rdMolDescriptors

from compare_rdkit import cage_input_texts

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
# Read the input the way RDKit does (lone-pair centres with a ring-closure digit).
DIALECT = ["--smiles-dialect", "rdkit"]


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


def is_ordinary(mol: Chem.Mol, max_heavy: int) -> bool:
    return mol.GetNumHeavyAtoms() <= max_heavy and all(a.GetAtomicNum() in ORGANIC for a in mol.GetAtoms())


def run_zchem(zchem: str, args: list[str], lines: list[str]) -> list[str]:
    """Runs zchem over input lines (SMILES, optionally with more columns) and
    returns the first output column of each."""
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        # A trailing marker column keeps empty output distinguishable.
        fh.write("".join(f"{s}\tx\n" for s in lines))
        tmp = fh.name
    try:
        proc = subprocess.run([zchem, *args, *DIALECT, tmp], capture_output=True, text=True, check=False)
    finally:
        Path(tmp).unlink()
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem {' '.join(args)} failed ({proc.returncode}):\n{proc.stderr[-2000:]}")
    out = proc.stdout.split("\n")
    if out and out[-1] == "":
        out.pop()
    if len(out) != len(lines):
        sys.exit(f"zchem {' '.join(args)}: {len(out)} lines for {len(lines)} inputs")
    return out


def ints(text: str) -> list[int]:
    return [int(x) for x in text.split("\t")[0].split(",")] if text.split("\t")[0] else []


# ---------------------------------------------------------------------------
# RDKit's (or the reference's) side: the value for one input line (SMILES,
# then optional columns), in the form zchem's output is parsed into.


def rd_mqn(line: str):
    return list(rdMolDescriptors.MQNs_(Chem.MolFromSmiles(line.split("\t")[0])))


def from_atoms_for(smi: str, n_atoms: int) -> list[int]:
    """A reproducible, non-empty subset of the atoms."""
    rng = random.Random(zlib.crc32(smi.encode()))
    k = rng.randint(1, max(1, n_atoms // 2))
    return sorted(rng.sample(range(n_atoms), k))


def ignore_atoms_for(smi: str, n_atoms: int) -> list[int]:
    rng = random.Random(zlib.crc32(smi.encode()) + 1)
    k = rng.randint(1, max(1, n_atoms // 4))
    return sorted(rng.sample(range(n_atoms), k))


# --- MAP4 ---------------------------------------------------------------

MAP4_SRC = Path.home() / "ghq/github.com/reymond-group/map4"
_map4_calc = None


def map4_calculator():
    """MAP4Calculator of the reference with tmap and mhfp stubbed out: only its
    shingling (`_calculate`) is used."""
    global _map4_calc
    if _map4_calc is None:
        import types

        tmap = types.ModuleType("tmap")
        tmap.Minhash = lambda d: None
        sys.modules.setdefault("tmap", tmap)
        mhfp = types.ModuleType("mhfp")
        enc = types.ModuleType("mhfp.encoder")
        enc.MHFPEncoder = lambda d: None
        sys.modules.setdefault("mhfp", mhfp)
        sys.modules.setdefault("mhfp.encoder", enc)
        sys.path.insert(0, str(MAP4_SRC))
        from map4.map4 import MAP4Calculator

        _map4_calc = MAP4Calculator(1024)
    return _map4_calc


def rd_map4_shingles(line: str):
    mol = Chem.MolFromSmiles(line.split("\t")[0])
    return sorted(x.decode() for x in map4_calculator()._calculate(mol))


_enc = {}


def rd_map4(line: str):
    """The reference's shingles, MinHashed with RDKit's MHFP MinHash (see
    src/fingerprint_map4.zig for why not TMAP's)."""
    if 1024 not in _enc:
        _enc[1024] = rdMHFPFingerprint.MHFPEncoder(1024, 42)
    mol = Chem.MolFromSmiles(line.split("\t")[0])
    shingles = map4_calculator()._calculate(mol)
    return list(_enc[1024].FromStringArray(shingles))


# --- Generator options and additional outputs ---------------------------


def fmt_bitinfo(info) -> str:
    return ";".join(f"{bit}:" + ",".join(sorted(f"{a}.{b}" for a, b in info[bit])) for bit in sorted(info))


def fmt_atomtobits(per_atom) -> str:
    return ";".join(f"{i}:" + ",".join(sorted(str(b) for b in bits)) for i, bits in enumerate(per_atom))


def fmt_atomcounts(counts) -> str:
    return ";".join(f"{i}:{c}" for i, c in enumerate(counts))


def norm_path(path) -> str:
    """A path written the same whichever way it was walked."""
    path = [str(a) for a in path]
    return ".".join(min(path, path[::-1]))


def fmt_paths(paths) -> str:
    return ";".join(f"{bit}:" + ",".join(sorted(norm_path(p) for p in paths[bit])) for bit in sorted(paths))


def normalize_paths(text: str) -> str:
    """The same for zchem's `bitpaths` and `atomsperbit` text."""
    text = text.split("\t")[0]
    out = []
    for entry in text.split(";") if text else []:
        bit, _, rest = entry.partition(":")
        paths = sorted(norm_path(p.split(".")) for p in rest.split(",") if p)
        out.append(f"{bit}:" + ",".join(paths))
    return ";".join(out)


ADDITIONAL = {
    "bitinfo": lambda ao: fmt_bitinfo(ao.GetBitInfoMap()),
    "atomtobits": lambda ao: fmt_atomtobits(ao.GetAtomToBits()),
    "atomcounts": lambda ao: fmt_atomcounts(ao.GetAtomCounts()),
    "bitpaths": lambda ao: fmt_paths(ao.GetBitPaths()),
    "atomsperbit": lambda ao: fmt_paths(dict(ao.GetAtomsPerBit().items())),
}
ALLOCATE = {
    "bitinfo": "AllocateBitInfoMap",
    "atomtobits": "AllocateAtomToBits",
    "atomcounts": "AllocateAtomCounts",
    "bitpaths": "AllocateBitPaths",
    "atomsperbit": "AllocateAtomsPerBit",
}


def make_generator(kind: str, opts: dict):
    opts = dict(opts)
    inv = opts.pop("inv", None)
    if kind == "morgan":
        if inv == "feature":
            opts["atomInvariantsGenerator"] = rfg.GetMorganFeatureAtomInvGen()
        elif inv == "noring":
            opts["atomInvariantsGenerator"] = rfg.GetMorganAtomInvGen(includeRingMembership=False)
        return rfg.GetMorganGenerator(radius=2, fpSize=2048, **opts)
    if kind == "atompair":
        return rfg.GetAtomPairGenerator(fpSize=2048, **opts)
    if kind == "torsion":
        return rfg.GetTopologicalTorsionGenerator(fpSize=2048, **opts)
    raise ValueError(kind)


_gens = {}


def rd_generator(name: str, line: str):
    """RDKit's value for the generator test `name`: the on bits, or one table
    of the additional output."""
    kind, opts, from_atoms, additional = GENERATOR_TESTS[name]
    if name not in _gens:
        _gens[name] = make_generator(kind, opts)
    gen = _gens[name]
    # The atom lists of the line (`input_lines`), or made from the SMILES.
    smi, *cols = line.split("\t")
    mol = Chem.MolFromSmiles(smi)
    kwargs = {}
    if from_atoms in ("from", "both"):
        given = cols.pop(0) if cols else None
        kwargs["fromAtoms"] = ints(given) if given is not None else from_atoms_for(smi, mol.GetNumAtoms())
    if from_atoms in ("ignore", "both"):
        given = cols.pop(0) if cols else None
        kwargs["ignoreAtoms"] = ints(given) if given is not None else ignore_atoms_for(smi, mol.GetNumAtoms())
    if additional:
        ao = rfg.AdditionalOutput()
        getattr(ao, ALLOCATE[additional])()
        gen.GetFingerprint(mol, additionalOutput=ao, **kwargs)
        return ADDITIONAL[additional](ao)
    return list(gen.GetFingerprint(mol, **kwargs).GetOnBits())


def generator_flags(kind: str, opts: dict) -> list[str]:
    flags = []
    if opts.get("useBondTypes") is False:
        flags.append("--no-bond-types")
    if opts.get("inv") == "noring":
        flags.append("--no-ring-membership")
    if opts.get("inv") == "feature":
        flags.append("--features")
    if opts.get("onlyNonzeroInvariants"):
        flags.append("--only-nonzero")
    if opts.get("includeRedundantEnvironments"):
        flags.append("--redundant")
    if opts.get("includeChirality"):
        flags.append("--chirality")
    if opts.get("countSimulation") and kind == "morgan":
        flags.append("--count-simulation")
    if opts.get("countSimulation") is False and kind != "morgan":
        flags.append("--no-count-simulation")
    return flags


# name: (generator kind, RDKit options, uses fromAtoms, additional output)
GENERATOR_TESTS = {
    "morgan_nobondtypes": ("morgan", {"useBondTypes": False}, False, None),
    "morgan_noring": ("morgan", {"inv": "noring"}, False, None),
    "morgan_redundant": ("morgan", {"includeRedundantEnvironments": True}, False, None),
    "morgan_countsim": ("morgan", {"countSimulation": True}, False, None),
    "morgan_fcfp_nonzero": (
        "morgan",
        {"inv": "feature", "onlyNonzeroInvariants": True},
        False,
        None,
    ),
    "morgan_fcfp_nonzero_redundant": (
        "morgan",
        {
            "inv": "feature",
            "onlyNonzeroInvariants": True,
            "includeRedundantEnvironments": True,
        },
        False,
        None,
    ),
    "morgan_chiral_nobondtypes": (
        "morgan",
        {"includeChirality": True, "useBondTypes": False},
        False,
        None,
    ),
    "morgan_fromatoms": ("morgan", {}, "from", None),
    "morgan_fromatoms_redundant": (
        "morgan",
        {"includeRedundantEnvironments": True},
        "from",
        None,
    ),
    "morgan_bitinfo": ("morgan", {}, False, "bitinfo"),
    "morgan_atomtobits": ("morgan", {}, False, "atomtobits"),
    "morgan_atomcounts": ("morgan", {}, False, "atomcounts"),
    "morgan_bitinfo_countsim": (
        "morgan",
        {"countSimulation": True},
        False,
        "bitinfo",
    ),
    "morgan_atomtobits_countsim": (
        "morgan",
        {"countSimulation": True},
        False,
        "atomtobits",
    ),
    "morgan_bitinfo_redundant_fromatoms": (
        "morgan",
        {"includeRedundantEnvironments": True},
        "from",
        "bitinfo",
    ),
    "atompair_fromatoms": ("atompair", {}, "from", None),
    "atompair_ignoreatoms": ("atompair", {}, "ignore", None),
    "atompair_from_ignore_chiral": (
        "atompair",
        {"includeChirality": True},
        "both",
        None,
    ),
    "atompair_nocountsim_from": ("atompair", {"countSimulation": False}, "from", None),
    "atompair_bitinfo": ("atompair", {}, None, "bitinfo"),
    "atompair_atomtobits": ("atompair", {}, None, "atomtobits"),
    "atompair_atomcounts": ("atompair", {}, None, "atomcounts"),
    "atompair_bitinfo_nocountsim": (
        "atompair",
        {"countSimulation": False},
        None,
        "bitinfo",
    ),
    "atompair_bitinfo_from_ignore": ("atompair", {}, "both", "bitinfo"),
    "torsion_fromatoms": ("torsion", {}, "from", None),
    "torsion_ignoreatoms": ("torsion", {}, "ignore", None),
    "torsion_from_ignore_chiral": (
        "torsion",
        {"includeChirality": True},
        "both",
        None,
    ),
    "torsion_atomtobits": ("torsion", {}, None, "atomtobits"),
    "torsion_atomcounts": ("torsion", {}, None, "atomcounts"),
    "torsion_bitpaths": ("torsion", {}, None, "bitpaths"),
    "torsion_atomsperbit": ("torsion", {}, None, "atomsperbit"),
    "torsion_bitpaths_nocountsim_from": (
        "torsion",
        {"countSimulation": False},
        "from",
        "bitpaths",
    ),
}


def generator_zargs(name: str) -> list[str]:
    kind, opts, from_atoms, additional = GENERATOR_TESTS[name]
    args = ["fp", "--type", kind, *generator_flags(kind, opts)]
    if from_atoms in ("from", "both"):
        args.append("--from-atoms-field")
    if from_atoms in ("ignore", "both"):
        args.append("--ignore-atoms-field")
    if additional:
        args += ["--additional", additional]
    else:
        args += ["--format", "bits"]
    return args


def first_column(text: str) -> str:
    return text.split("\t")[0]


# name: (zchem arguments, parser of zchem's output (first column), reference)
TESTS = {
    "mqn": (["fp", "--type", "mqn"], ints, rd_mqn),
    "map4_shingles": (
        ["fp", "--type", "map4", "--shingles"],
        lambda t: sorted(first_column(t).split("\x1f")) if first_column(t) else [],
        rd_map4_shingles,
    ),
    "map4": (["fp", "--type", "map4"], ints, rd_map4),
}
for _name, _spec in GENERATOR_TESTS.items():
    TESTS[_name] = (
        generator_zargs(_name),
        (normalize_paths if _spec[3] in ("bitpaths", "atomsperbit") else first_column) if _spec[3] else ints,
        functools.partial(rd_generator, _name),
    )


def reference(name: str, line: str):
    try:
        return TESTS[name][2](line)
    except Exception:  # noqa: BLE001
        return None


def input_lines(name: str, smiles: list[str]) -> list[str]:
    """Input lines of a test: SMILES, and for fromAtoms the atom indices."""
    if name not in GENERATOR_TESTS or not GENERATOR_TESTS[name][2]:
        return smiles
    which = GENERATOR_TESTS[name][2]
    out = []
    for smi in smiles:
        n = Chem.MolFromSmiles(smi).GetNumAtoms()
        cols = []
        if which in ("from", "both", True):
            cols.append(",".join(map(str, from_atoms_for(smi, n))))
        if which in ("ignore", "both"):
            cols.append(",".join(map(str, ignore_atoms_for(smi, n))))
        out.append(smi + "\t" + "\t".join(cols))
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("file", type=Path)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--max-heavy", type=int, default=60)
    ap.add_argument("--only", help="comma-separated: " + ",".join(TESTS))
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/fingerprints_extra"))
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    args = ap.parse_args()
    only = args.only.split(",") if args.only else list(TESTS)
    for name in only:
        if name not in TESTS:
            sys.exit(f"unknown test {name}")

    smiles: list[str] = []
    for smi in read_smiles(args.file, args.limit):
        mol = Chem.MolFromSmiles(smi)
        if mol is None or mol.GetNumAtoms() == 0 or not is_ordinary(mol, args.max_heavy):
            continue
        smiles.append(smi)
    print(f"{len(smiles)} molecules", flush=True)
    args.out.mkdir(parents=True, exist_ok=True)

    # The input without the marks, atoms in place (what the chiral generators
    # see) and as RDKit's canonical SMILES (implicit hydrogens, what the MAP4
    # reference writes into its shingles).
    cages = {
        i: (text, Chem.MolToSmiles(Chem.MolFromSmiles(text)))
        for i, text in cage_input_texts(args.zchem, smiles, DIALECT).items()
    }
    print(f"{len(cages)} cage inputs (marks on locked bridgeheads zchem drops)", flush=True)

    print(f"{'test':24s} {'compared':>8s} {'differ':>8s} {'cage':>6s}")
    for name in only:
        zargs, parse, _ = TESTS[name]
        bad = []
        cage = []
        rd_errors = 0
        step = 2000
        with multiprocessing.Pool(args.jobs) as pool:
            for begin in range(0, len(smiles), step):
                chunk = input_lines(name, smiles[begin : begin + step])
                out = run_zchem(args.zchem, zargs, chunk)
                results = pool.map(functools.partial(reference, name), chunk, chunksize=32)
                for i, smi, expected, text in zip(range(begin, begin + step), chunk, results, out):
                    if expected is None:
                        rd_errors += 1
                        continue
                    got = parse(text)
                    if got != expected:
                        if i in cages and any(
                            reference(name, text + smi[len(smiles[i]) :]) == got for text in cages[i]
                        ):
                            cage.append((smi, text.split("\t")[0], expected))
                            continue
                        bad.append((smi, text.split("\t")[0], expected))
        print(f"{name:24s} {len(smiles) - rd_errors:8d} {len(bad):8d} {len(cage):6d}", flush=True)
        for suffix, rows in (("", bad), (".cage", cage)):
            with (args.out / f"{args.file.stem}.{name}{suffix}.tsv").open("w") as fh:
                for row in rows:
                    fh.write("\t".join(str(x) for x in row) + "\n")
        if rd_errors:
            print(f"{'':24s} reference failed on {rd_errors}")


if __name__ == "__main__":
    main()
