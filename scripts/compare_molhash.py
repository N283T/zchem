#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of `zchem molhash`, `zchem reghash` and JSON interchange
against RDKit.

Input: a SMILES file (first column), restricted to ordinary organic molecules
(H, B, C, N, O, F, Si, P, S, Cl, Br, I; no metals; at most --max-heavy heavy
atoms).

Parts (`--parts`, default all):

hashes     For every hash function of `rdMolHash`, zchem's hash against RDKit's
           for each input molecule. Hashes that are not SMILES (formula,
           counts, degree vector, charge, small-world indices, Arthor order)
           are compared literally. For the others the hash is a SMILES with
           a suffix (`_3_0`): the suffix is compared literally and the SMILES
           is read by RDKit (without sanitization, the hashes are radicals and
           the like) and written back in RDKit's canonical form, on both sides.
partition  The molecules plus generated variants (shuffled atom orders,
           tautomers from `TautomerEnumerator`, protomers, stereoisomers) are
           put into classes by zchem's hash and by RDKit's, for every
           function: the two partitions must be the same. The count is the
           molecules whose class is not the same set under both. The
           molecules where RDKit's own hash depends on the order of the atoms
           (it keeps chirality tags when a neighbour is replaced) are counted
           apart, as are the classes where zchem's hash changes under a
           reordering (which must not happen).
reghash    The registration hash (`RegistrationHash.GetMolHash`, all layers,
           the stereo-insensitive and the tautomer-insensitive scheme, v1
           and v2 tautomer hashes): the same partition test over the input
           and its variants, with enhanced stereo groups added to some.
json       RDKit writes `MolsToJSON`, zchem reads it and writes JSON back,
           RDKit reads that: InChI unchanged both ways, coordinates equal
           within 1e-4.
atrop      Not in the default set; FILE is not read. The molecules of RDKit's
           atropisomer test files (`--atrop-data`), as RDKit's CXSMILES
           without coordinates: every SMILES hash with CXSMILES
           (`useCxSmiles`, `zchem molhash --cx`), the atropisomer marks of
           both read by RDKit (unsanitized) and compared relative to the
           canonical ranks. `marks_rd` and `marks_z` count hashes with a
           mark, `differ` those whose marks (or SMILES) differ, apart from
           `symmetric` and `rd_text` (see the table).

Usage:
    uv run scripts/compare_molhash.py FILE.smi [--parts hashes,partition,...]
        [--limit N] [--variants N] [--zchem PATH] [--out DIR]
"""

from __future__ import annotations

import argparse
import contextlib
import random
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import RegistrationHash as RH
from rdkit.Chem import rdMolHash
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)
from rdkit.Chem.MolStandardize import rdMolStandardize

from compare_rdkit import cage_variants

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
DIALECT = ["--smiles-dialect", "rdkit"]
HF = rdMolHash.HashFunction

# Function name, number of `_` fields in the suffix (None: not a SMILES).
FUNCTIONS: list[tuple[str, int | None]] = [
    ("AnonymousGraph", 0),
    ("ElementGraph", 0),
    ("CanonicalSmiles", 0),
    ("MurckoScaffold", 0),
    ("ExtendedMurcko", 0),
    ("MolFormula", None),
    ("AtomBondCounts", None),
    ("DegreeVector", None),
    ("Mesomer", 1),
    ("HetAtomTautomer", 2),
    ("HetAtomProtomer", 1),
    ("RedoxPair", 0),
    ("Regioisomer", 0),
    ("NetCharge", None),
    ("SmallWorldIndexBR", None),
    ("SmallWorldIndexBRL", None),
    ("ArthorSubstructureOrder", None),
    ("HetAtomTautomerv2", 2),
    ("HetAtomProtomerv2", 1),
]


def read_smiles(path: Path, limit: int | None, max_heavy: int, seed: int) -> list[str]:
    out: list[str] = []
    with path.open() as fh:
        for line in fh:
            parts = line.split()
            if not parts or parts[0].lower() in {"smiles", "smi"}:
                continue
            out.append(parts[0])
    keep: list[str] = []
    for smi in out:
        m = Chem.MolFromSmiles(smi)
        if m is None or m.GetNumHeavyAtoms() > max_heavy:
            continue
        if any(a.GetAtomicNum() not in ORGANIC and a.GetAtomicNum() != 0 for a in m.GetAtoms()):
            continue
        if any(a.GetAtomicNum() == 0 for a in m.GetAtoms()):
            continue
        keep.append(smi)
    if limit and len(keep) > limit:
        random.Random(seed).shuffle(keep)
        keep = keep[:limit]
    return keep


def run_zchem(zchem: str, args: list[str], smiles: list[str], columns: int) -> list[list[str]]:
    """Runs a zchem command over SMILES, one per line, and splits the lines."""
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        fh.write("".join(f"{s}\n" for s in smiles))
        tmp = fh.name
    try:
        proc = subprocess.run([zchem, *args, *DIALECT, tmp], capture_output=True, text=True, check=False)
    finally:
        Path(tmp).unlink()
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem {' '.join(args)} failed ({proc.returncode}):\n{proc.stderr[-2000:]}")
    lines = proc.stdout.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if len(lines) != len(smiles):
        sys.exit(f"zchem {' '.join(args)} returned {len(lines)} lines for {len(smiles)} inputs")
    rows = []
    for ln in lines:
        cols = ln.split("\t")
        # The first column is the input (which may hold a space for CXSMILES).
        rows.append(cols[1 : 1 + columns] + [""] * (columns - len(cols[1:])))
    return rows


def normalize(text: str, nsuffix: int | None) -> str | None:
    """Comparable form of a hash string: the SMILES part in RDKit's canonical
    form (the hashes are radicals with explicit hydrogens, so they are read
    without sanitization), the suffix as is. None when RDKit cannot read it."""
    if nsuffix is None:
        return text
    parts = text.rsplit("_", nsuffix) if nsuffix else [text]
    smi, suffix = parts[0], parts[1:]
    if smi == "":
        return "_".join(suffix)
    m = Chem.MolFromSmiles(smi, sanitize=False)
    if m is None:
        return None
    m.UpdatePropertyCache(False)
    try:
        m = Chem.RemoveHs(m, sanitize=False)
    except Exception:  # noqa: BLE001
        return None
    m.UpdatePropertyCache(False)
    Chem.FastFindRings(m)
    # The marks are the hash's: let MolToSmiles keep them all instead of
    # cleaning the ones its legacy perception finds meaningless.
    m.SetIntProp("_StereochemDone", 1)
    canon = Chem.MolToSmiles(m)
    return "_".join([canon, *suffix])


def rdkit_hash(mol: Chem.Mol, name: str) -> str:
    try:
        return rdMolHash.MolHash(Chem.Mol(mol), getattr(HF, name))
    except Exception:  # noqa: BLE001 - RDKit raises for hashes it cannot form
        return "ERR"


# -- part: hashes -----------------------------------------------------------


def rdkit_order_dependent(smi: str, name: str, nsuf: int | None, tries: int = 24) -> bool:
    """Whether RDKit's own hash of the molecule changes when its SMILES is
    written in other atom orders (it does where a chirality tag outlives the
    replacement of a neighbour)."""
    mol = Chem.MolFromSmiles(smi)
    base = normalize(rdkit_hash(mol, name), nsuf)
    for _ in range(tries):
        other = Chem.MolFromSmiles(Chem.MolToSmiles(mol, doRandom=True))
        if other is not None and normalize(rdkit_hash(other, name), nsuf) != base:
            return True
    return False


def part_hashes(zchem: str, smiles: list[str], names: list[str], out: Path, stem: str) -> None:
    funcs = [f for f in FUNCTIONS if f[0] in names]
    zrows = run_zchem(
        zchem,
        ["molhash", "--function", ",".join(f[0] for f in funcs)],
        smiles,
        len(funcs),
    )
    mism: dict[str, list[str]] = defaultdict(list)
    unreadable: dict[str, int] = defaultdict(int)
    rd_err: dict[str, int] = defaultdict(int)
    rd_order: dict[str, int] = defaultdict(int)
    dir_text: dict[str, int] = defaultdict(int)
    cage: dict[str, int] = defaultdict(int)
    for smi, zrow in zip(smiles, zrows):
        mol = Chem.MolFromSmiles(smi)
        for (name, nsuf), zh in zip(funcs, zrow):
            rh = rdkit_hash(mol, name)
            if rh == "ERR":
                rd_err[name] += 1
                continue
            a = normalize(zh, nsuf)
            b = normalize(rh, nsuf)
            if a is None:
                unreadable[name] += 1
                mism[name].append(f"{smi}\tUNREADABLE {zh}\t{rh}")
            elif a != b:
                if name.endswith("v2") and ("/" in zh or "\\" in zh):
                    # The v2 hashes write aromatic bonds in the tautomeric
                    # system and keep E/Z on exocyclic double bonds; a
                    # direction mark on an aromatic bond is read as a single
                    # bond, and the two toolkits mark different bonds.
                    dir_text[name] += 1
                    continue
                if rdkit_order_dependent(smi, name, nsuf):
                    rd_order[name] += 1
                    continue
                if any(normalize(rdkit_hash(v, name), nsuf) == a for v in cage_variants(mol)):
                    # zchem dropped bridgehead marks of an achiral cage
                    # that RDKit keeps (docs: "Cage bridgeheads").
                    cage[name] += 1
                    continue
                mism[name].append(f"{smi}\t{zh}\t{rh}")
    print("\n== per-function comparison (molecules where the hashes differ)")
    print("   rd_order: differ, but RDKit's own hash depends on the atom order")
    print("   dir_text: differ, v2 text with direction marks (lossy when read back)")
    print("   cage: differ, RDKit's hash of the input without the cage bridgehead marks zchem drops is zchem's")
    print(
        f"{'function':28s}{'differ':>8s}{'rd_order':>10s}{'dir_text':>10s}{'cage':>6s}{'unreadable':>12s}{'rdkit_err':>11s}"
    )
    for name, _ in funcs:
        rows = mism[name]
        (out / f"{stem}.{name}.tsv").write_text("".join(r + "\n" for r in rows))
        print(
            f"{name:28s}{len(rows):8d}{rd_order[name]:10d}{dir_text[name]:10d}{cage[name]:6d}{unreadable[name]:12d}{rd_err[name]:11d}"
        )


# -- variants -----------------------------------------------------------------

PROTOMER_SMARTS = [
    # (pattern, charge change on atom 0)
    ("[CX3](=O)[OX2H1]", "deprotonate"),
    (
        "[NX3;H2,H1;!$(N-[C,S,P]=[O,S,N]);!$(N-a);!$(N-N);!$(N-O);!$(N-C=C)]",
        "protonate",
    ),
]


def protomers(mol: Chem.Mol) -> list[Chem.Mol]:
    out = []
    for patt, kind in PROTOMER_SMARTS:
        q = Chem.MolFromSmarts(patt)
        for match in mol.GetSubstructMatches(q):
            rw = Chem.RWMol(mol)
            atom = rw.GetAtomWithIdx(match[-1] if kind == "deprotonate" else match[0])
            atom.SetFormalCharge(atom.GetFormalCharge() + (-1 if kind == "deprotonate" else 1))
            atom.SetNoImplicit(False)
            atom.SetNumExplicitHs(0)
            if Chem.SanitizeMol(rw, catchErrors=True) != Chem.SanitizeFlags.SANITIZE_NONE:
                continue
            out.append(rw.GetMol())
            break
    return out


def make_variants(smi: str, rng: random.Random, tautomers: bool) -> list[tuple[str, str]]:
    """(kind, SMILES) variants of a molecule: other atom orders, other
    tautomers and protomers, other stereoisomers."""
    mol = Chem.MolFromSmiles(smi)
    out: list[tuple[str, str]] = []
    for _ in range(2):
        out.append(("shuffle", Chem.MolToSmiles(mol, doRandom=True)))
    if tautomers:
        with contextlib.suppress(Exception):
            te = rdMolStandardize.TautomerEnumerator()
            te.SetMaxTautomers(12)
            te.SetMaxTransforms(60)
            seen = {Chem.MolToSmiles(mol)}
            for t in te.Enumerate(mol):
                s = Chem.MolToSmiles(t)
                if s not in seen and len(seen) < 5:
                    seen.add(s)
                    out.append(("tautomer", s))
    for p in protomers(mol):
        out.append(("protomer", Chem.MolToSmiles(p)))
        # And a tautomer of the protomer written another way round.
        out.append(("protomer_shuffle", Chem.MolToSmiles(p, doRandom=True)))
    with contextlib.suppress(Exception):
        opts = StereoEnumerationOptions(onlyUnassigned=False, maxIsomers=4, rand=rng.randint(0, 2**31), unique=True)
        for iso in EnumerateStereoisomers(mol, options=opts):
            out.append(("stereo", Chem.MolToSmiles(iso)))
    return out


def build_pool(smiles: list[str], n_variants: int, seed: int) -> list[tuple[int, str, str]]:
    """(origin index, kind, SMILES); kind 'orig' for the molecule itself."""
    rng = random.Random(seed)
    pool = [(i, "orig", s) for i, s in enumerate(smiles)]
    base = list(range(len(smiles)))
    rng.shuffle(base)
    for i in base[:n_variants]:
        for kind, s in make_variants(smiles[i], rng, tautomers=True):
            pool.append((i, kind, s))
    return pool


def partition_diff(zkeys: list[str | None], rkeys: list[str | None]) -> list[int]:
    """Indices of the items whose class (set of items with the same key) is
    not the same set in the two partitions. Items with a None key in either
    are left out."""
    idx = [i for i in range(len(zkeys)) if zkeys[i] is not None and rkeys[i] is not None]
    zsize: dict[str, int] = defaultdict(int)
    rsize: dict[str, int] = defaultdict(int)
    both: dict[tuple[str, str], int] = defaultdict(int)
    for i in idx:
        zsize[zkeys[i]] += 1
        rsize[rkeys[i]] += 1
        both[(zkeys[i], rkeys[i])] += 1
    return [
        i for i in idx if both[(zkeys[i], rkeys[i])] != zsize[zkeys[i]] or both[(zkeys[i], rkeys[i])] != rsize[rkeys[i]]
    ]


def unstable_origins(pool: list[tuple[int, str, str]], keys: list[str | None], kinds: set[str]) -> set[int]:
    """Origins whose variants of the given kinds (atom order only) do not
    all have the same key as the original."""
    first: dict[int, str | None] = {}
    bad: set[int] = set()
    for (origin, kind, _), key in zip(pool, keys):
        if kind == "orig":
            first[origin] = key
    for (origin, kind, _), key in zip(pool, keys):
        if kind in kinds and key is not None and first.get(origin) is not None and key != first[origin]:
            bad.add(origin)
    return bad


def cage_items(pool: list[tuple[int, str, str]], mols: list, zcanon: list[str | None]) -> list[int]:
    """The pool items of the origins where zchem reads the molecule or one of
    its variants (RDKit's stereoisomers of a cage are among them) without
    marks on the locked bridgeheads of an achiral cage that RDKit keeps: zchem's
    canonical SMILES is not RDKit's, but RDKit's of the input without such
    marks (see "Cage bridgeheads" in docs/rdkit-differences.md)."""
    origins: set[int] = set()
    for (origin, _, _), mol, zk in zip(pool, mols, zcanon):
        if mol is None or zk is None:
            continue
        if normalize(rdkit_hash(mol, "CanonicalSmiles"), 0) == zk:
            continue
        if any(normalize(rdkit_hash(v, "CanonicalSmiles"), 0) == zk for v in cage_variants(mol)):
            origins.add(origin)
    return [i for i, p in enumerate(pool) if p[0] in origins]


def report_partition(
    title: str,
    names: list[str],
    pool: list[tuple[int, str, str]],
    zkeys: dict[str, list[str | None]],
    rkeys: dict[str, list[str | None]],
    out: Path,
    stem: str,
    base: list[int] | None = None,
    extra_rd_bad: dict[str, set[int]] | None = None,
    cage: list[int] | None = None,
) -> None:
    """Compares the partitions of the pool for every name. `base` lists the
    pool items whose origin is left out everywhere: the molecules whose plain
    canonical SMILES already disagrees between the toolkits (stereo or
    aromaticity perception, documented in rdkit-differences.md), which would
    show up in every hash."""
    origins = len({p[0] for p in pool})
    left_cage = {pool[i][0] for i in (cage or [])}
    left_base = {pool[i][0] for i in (base or [])} - left_cage
    print(f"\n== {title}: partition of {len(pool)} molecules ({origins} origins)")
    print(f"   {len(left_base)} origins left out: their canonical SMILES differ between the toolkits")
    print(f"   {len(left_cage)} origins left out: cage bridgehead marks zchem drops (cage)")
    print("   rd_order: origins left out per function, RDKit's own hash depends on the atom order")
    print(f"{'function':28s}{'classes_z':>10s}{'classes_rd':>11s}{'rd_order':>10s}{'z_order':>9s}{'differ':>8s}")
    for name in names:
        zk, rk = zkeys[name], rkeys[name]
        rd_bad = unstable_origins(pool, rk, {"shuffle"})
        if extra_rd_bad and name in extra_rd_bad:
            rd_bad = rd_bad | extra_rd_bad[name]
        z_bad = unstable_origins(pool, zk, {"shuffle"})
        left = left_base | left_cage | rd_bad
        keep = [i for i in range(len(pool)) if pool[i][0] not in left]
        zc = [zk[i] for i in keep]
        rc = [rk[i] for i in keep]
        diff = [keep[j] for j in partition_diff(zc, rc)]
        rows = [f"{pool[i][2]}\torigin={pool[i][0]}\t{pool[i][1]}\t{zk[i]}\t{rk[i]}" for i in diff]
        (out / f"{stem}.{name}.tsv").write_text("".join(r + "\n" for r in rows))
        z_rows = [
            f"{pool[i][2]}\torigin={pool[i][0]}\t{pool[i][1]}\t{zk[i]}"
            for i in range(len(pool))
            if pool[i][0] in z_bad and pool[i][1] in ("orig", "shuffle")
        ]
        (out / f"{stem}.{name}.z_order.tsv").write_text("".join(r + "\n" for r in z_rows))
        print(
            f"{name:28s}{len({k for k in zc if k is not None}):10d}"
            f"{len({k for k in rc if k is not None}):11d}{len(rd_bad):10d}"
            f"{len(z_bad):9d}{len(diff):8d}"
        )


def part_partition(
    zchem: str,
    smiles: list[str],
    names: list[str],
    n_variants: int,
    seed: int,
    out: Path,
    stem: str,
) -> None:
    pool = build_pool(smiles, n_variants, seed)
    texts = [p[2] for p in pool]
    # The plain canonical SMILES always goes along: it tells which molecules
    # the toolkits already see differently.
    funcs = [f for f in FUNCTIONS if f[0] in names or f[0] == "CanonicalSmiles"]
    zrows = run_zchem(
        zchem,
        ["molhash", "--function", ",".join(f[0] for f in funcs)],
        texts,
        len(funcs),
    )
    zkeys: dict[str, list[str | None]] = {f[0]: [] for f in funcs}
    rkeys: dict[str, list[str | None]] = {f[0]: [] for f in funcs}
    nsuf_of = dict(FUNCTIONS)
    mols = [Chem.MolFromSmiles(t) for t in texts]
    for mol, zrow in zip(mols, zrows):
        for (name, _), zh in zip(funcs, zrow):
            # zchem's key goes through the same reading as RDKit's: reading
            # without sanitization loses some detail, on both sides alike.
            zkeys[name].append(normalize(zh, nsuf_of[name]))
            rh = rdkit_hash(mol, name) if mol is not None else "ERR"
            # RDKit's text is not canonical (bond directions of removed
            # stereo double bonds survive and change the atom order), so its
            # key is the text read and written again.
            rn = None if rh == "ERR" else normalize(rh, nsuf_of[name])
            rkeys[name].append(rn)
    # RDKit's keys are RDKit's own strings; z keys are zchem's: only the
    # partitions are compared.
    base = partition_diff(zkeys["CanonicalSmiles"], rkeys["CanonicalSmiles"])
    cage = cage_items(pool, mols, zkeys["CanonicalSmiles"])
    # Where RDKit's hash depends on the atom order, a couple of shuffles may
    # miss it: look harder at those functions.
    extra: dict[str, set[int]] = {}
    for name in ("MurckoScaffold", "Regioisomer"):
        if name not in zkeys:
            continue
        bad: set[int] = set()
        for (origin, kind, text), key in zip(pool, rkeys[name]):
            if kind != "orig" or key is None:
                continue
            if rdkit_order_dependent(text, name, nsuf_of[name], tries=12):
                bad.add(origin)
        extra[name] = bad
    report_partition(
        "hash functions",
        [f[0] for f in funcs],
        pool,
        zkeys,
        rkeys,
        out,
        stem + ".partition",
        base,
        extra,
        cage=cage,
    )


# -- part: registration hash ------------------------------------------------------

LAYER_NAMES = [
    "CANONICAL_SMILES",
    "ESCAPE",
    "FORMULA",
    "NO_STEREO_SMILES",
    "NO_STEREO_TAUTOMER_HASH",
    "SGROUP_DATA",
    "TAUTOMER_HASH",
]
SCHEMES = {
    "all": RH.HashScheme.ALL_LAYERS,
    "stereo_insensitive": RH.HashScheme.STEREO_INSENSITIVE_LAYERS,
    "tautomer_insensitive": RH.HashScheme.TAUTOMER_INSENSITIVE_LAYERS,
}
CX = Chem.CXSmilesFields.CX_ENHANCEDSTEREO


def make_groups(mol: Chem.Mol, rng: random.Random) -> list[tuple[str, str]]:
    """Variants of a molecule with at least two stereocentres that carry
    enhanced stereo groups: random groups of every kind, the same with the
    marks of the first AND/OR group inverted (the same registration), and in
    another atom order. The groups are written as a CXSMILES block."""
    centers = [c for c, _ in Chem.FindMolChiralCenters(mol, includeUnassigned=False, useLegacyImplementation=False)]
    if len(centers) < 2:
        return []
    smi = Chem.MolToSmiles(mol)
    order = [int(x) for x in mol.GetProp("_smilesAtomOutputOrder")[1:-1].split(",") if x]
    pos = {atom: i for i, atom in enumerate(order)}
    rng.shuffle(centers)
    rest, fields, k = list(centers), [], 0
    n_and = n_or = 0
    while rest:
        n = rng.randint(1, len(rest))
        kind = ["a", "&", "o"][k] if k < 3 else rng.choice(["&", "o"])
        members = ",".join(str(pos[c]) for c in sorted(rest[:n], key=lambda c: pos[c]))
        if kind == "a":
            fields.append(f"a:{members}")
        elif kind == "&":
            n_and += 1
            fields.append(f"&{n_and}:{members}")
        else:
            n_or += 1
            fields.append(f"o{n_or}:{members}")
        rest = rest[n:]
        k += 1
    m = Chem.MolFromSmiles(f"{smi} |{','.join(fields)}|")
    if m is None:
        return []
    ps = Chem.SmilesWriteParams()
    out = [("groups", Chem.MolToCXSmiles(m, ps, CX))]
    first = [g for g in m.GetStereoGroups() if g.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE]
    if first:
        inv = Chem.RWMol(m)
        for a in first[0].GetAtoms():
            inv.GetAtomWithIdx(a.GetIdx()).InvertChirality()
        out.append(("groups_inverted", Chem.MolToCXSmiles(inv, ps, CX)))
    ps2 = Chem.SmilesWriteParams()
    ps2.doRandom = True
    out.append(("groups_shuffle", Chem.MolToCXSmiles(m, ps2, CX)))
    return out


def rdkit_reg(mol: Chem.Mol, v2: bool) -> dict[str, str] | None:
    try:
        layers = RH.GetMolLayers(mol, enable_tautomer_hash_v2=v2)
    except Exception:  # noqa: BLE001
        return None
    return {name: RH.GetMolHash(layers, scheme) for name, scheme in SCHEMES.items()}


def part_reghash(
    zchem: str,
    smiles: list[str],
    n_variants: int,
    seed: int,
    out: Path,
    stem: str,
) -> None:
    pool = build_pool(smiles, n_variants, seed)
    rng = random.Random(seed + 1)
    # Enhanced stereo groups go on a share of the molecules with several
    # stereocentres.
    extra: list[tuple[int, str, str]] = []
    for origin, kind, s in list(pool):
        if kind != "orig" or rng.random() > 0.2:
            continue
        for k, t in make_groups(Chem.MolFromSmiles(s), rng):
            extra.append((origin, k, t))
    pool += extra
    texts = [p[2] for p in pool]
    mols = [Chem.MolFromSmiles(t) for t in texts]
    names = list(SCHEMES)
    print(f"\n   {len(extra)} variants with enhanced stereo groups")
    # Molecules whose plain canonical SMILES the toolkits already see
    # differently (cage stereo and the like) are left out.
    zc = run_zchem(zchem, ["molhash", "--function", "CanonicalSmiles"], texts, 1)
    base_items = partition_diff(
        [normalize(r[0], 0) if m is not None else None for r, m in zip(zc, mols)],
        [normalize(rdkit_hash(m, "CanonicalSmiles"), 0) if m is not None else None for m in mols],
    )
    cage = cage_items(pool, mols, [normalize(r[0], 0) if m is not None else None for r, m in zip(zc, mols)])
    for v2 in (False, True):
        tag = "v2" if v2 else "v1"
        zrows = run_zchem(zchem, ["reghash"] + (["--v2"] if v2 else []), texts, 3)
        zkeys: dict[str, list[str | None]] = {s: [] for s in names}
        rkeys: dict[str, list[str | None]] = {s: [] for s in names}
        for mol, zrow in zip(mols, zrows):
            r = rdkit_reg(mol, v2) if mol is not None else None
            for k, s in enumerate(names):
                zkeys[s].append(zrow[k] or None)
                rkeys[s].append(r[s] if r else None)
        report_partition(
            f"registration hash {tag} (SHA1 of RDKit's layers as they are)",
            names,
            pool,
            zkeys,
            rkeys,
            out,
            f"{stem}.reg_{tag}",
            base_items,
            cage=cage,
        )


# -- part: json ---------------------------------------------------------------------


def inchi(mol: Chem.Mol) -> str:
    from rdkit.Chem import inchi as rdinchi

    try:
        return rdinchi.MolToInchi(mol) or ""
    except Exception:  # noqa: BLE001
        return ""


def coords_close(a: Chem.Mol, b: Chem.Mol, tol: float = 1e-4) -> bool:
    """Positions of the first conformer, atom by atom."""
    if a.GetNumConformers() == 0 or b.GetNumConformers() == 0:
        return a.GetNumConformers() == b.GetNumConformers()
    pa, pb = a.GetConformer().GetPositions(), b.GetConformer().GetPositions()
    return pa.shape == pb.shape and abs(pa - pb).max(initial=0.0) <= tol


def zchem_json(zchem: str, args: list[str], text: str, suffix: str) -> str | None:
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / f"in{suffix}"
        src.write_text(text)
        proc = subprocess.run(
            [zchem, "convert", *args, str(src)],
            capture_output=True,
            text=True,
            check=False,
        )
    if proc.returncode != 0:
        return None
    return proc.stdout


def part_json(zchem: str, smiles: list[str], limit: int, seed: int, out: Path, stem: str) -> None:
    """Both directions: RDKit's JSON through zchem and back to RDKit, and
    zchem's JSON (from SMILES, with and without coordinates) read by RDKit."""
    from rdkit.Chem import AllChem

    rng = random.Random(seed)
    pool = list(smiles)
    rng.shuffle(pool)
    mols: list[Chem.Mol] = []
    kinds: list[str] = []
    for i, s in enumerate(pool[:limit]):
        m = Chem.MolFromSmiles(s)
        if m is None:
            continue
        m.SetProp("_Name", f"m{i}")
        kind = "none"
        if i % 3 == 0:
            Chem.rdDepictor.Compute2DCoords(m)
            kind = "2d"
        elif i % 3 == 1:
            mh = Chem.AddHs(m)
            if AllChem.EmbedMolecule(mh, randomSeed=7) == 0:
                m = mh
                kind = "3d"
        mols.append(m)
        kinds.append(kind)
    stats: dict[str, int] = defaultdict(int)
    rows: list[str] = []

    # RDKit -> zchem -> RDKit, in blocks of molecules so a failure is local.
    block = 50
    for lo in range(0, len(mols), block):
        chunk = mols[lo : lo + block]
        doc = Chem.MolsToJSON(chunk)
        res = zchem_json(zchem, ["--in", "json", "--out", "json"], doc, ".json")
        if res is None:
            # Find the molecules one by one.
            for m, kind in zip(chunk, kinds[lo : lo + block]):
                one = zchem_json(
                    zchem,
                    ["--in", "json", "--out", "json"],
                    Chem.MolsToJSON([m]),
                    ".json",
                )
                stats["molecules"] += 1
                if one is None:
                    stats["zchem_fail"] += 1
                    rows.append(f"{Chem.MolToSmiles(Chem.RemoveHs(m))}\tzchem_fail")
                    continue
                check_json(m, kind, Chem.JSONToMols(one)[0], stats, rows)
            continue
        back = Chem.JSONToMols(res)
        if len(back) != len(chunk):
            stats["count"] += 1
            rows.append(f"block {lo}\tcount {len(back)} of {len(chunk)}")
            continue
        for m, kind, b in zip(chunk, kinds[lo : lo + block], back):
            stats["molecules"] += 1
            check_json(m, kind, b, stats, rows)

    # zchem -> RDKit: JSON written from SMILES.
    texts = [Chem.MolToSmiles(m) for m in mols]
    res = zchem_json(
        zchem,
        ["--in", "smi", "--out", "json"],
        "".join(f"{t}\n" for t in texts),
        ".smi",
    )
    if res is None:
        stats["smiles_to_json_fail"] += 1
    else:
        back = Chem.JSONToMols(res)
        if len(back) != len(texts):
            stats["smiles_to_json_count"] += 1
        for t, b in zip(texts, back):
            m = Chem.MolFromSmiles(t)
            stats["smiles_to_json"] += 1
            if inchi(m) != inchi(b) and only_cage_marks(m, b):
                stats["smiles_to_json_inchi_cage"] += 1
            elif inchi(m) != inchi(b):
                stats["smiles_to_json_inchi"] += 1
                rows.append(f"{t}\tinchi_from_smiles\t{inchi(m)}\t{inchi(b)}")
    # Enhanced stereo groups: the CXSMILES must come back the same.
    grp_rng = random.Random(seed + 2)
    group_mols = []
    for m in mols:
        base = Chem.MolFromSmiles(Chem.MolToSmiles(Chem.RemoveHs(m)))
        for k, t in make_groups(base, grp_rng):
            if k == "groups":
                group_mols.append(Chem.MolFromSmiles(t))
        if len(group_mols) >= 150:
            break
    if group_mols:
        res = zchem_json(
            zchem,
            ["--in", "json", "--out", "json"],
            Chem.MolsToJSON(group_mols),
            ".json",
        )
        if res is None:
            stats["groups_zchem_fail"] += 1
        else:
            for before, after in zip(group_mols, Chem.JSONToMols(res)):
                stats["groups"] += 1
                if Chem.MolToCXSmiles(before) != Chem.MolToCXSmiles(after) and any(
                    Chem.MolToCXSmiles(v) == Chem.MolToCXSmiles(after) for v in cage_variants(before, cx=True)
                ):
                    stats["groups_differ_cage"] += 1
                elif Chem.MolToCXSmiles(before) != Chem.MolToCXSmiles(after):
                    stats["groups_differ"] += 1
                    rows.append(f"{Chem.MolToCXSmiles(before)}\tgroups\t{Chem.MolToCXSmiles(after)}")
    (out / f"{stem}.json.tsv").write_text("".join(r + "\n" for r in rows))
    print(
        f"\n== json interchange ({len(mols)} molecules: {kinds.count('2d')} with 2D, {kinds.count('3d')} with 3D coordinates)"
    )
    for k, v in sorted(stats.items()):
        print(f"  {k:26s}{v:7d}")


def only_cage_marks(src: Chem.Mol, back: Chem.Mol) -> bool:
    """Whether `back` is `src` without marks on locked cage bridgeheads
    (canonical SMILES of the heavy atoms)."""
    want = Chem.MolToSmiles(Chem.RemoveHs(back))
    return any(Chem.MolToSmiles(v) == want for v in cage_variants(Chem.RemoveHs(src)))


def check_json(src: Chem.Mol, kind: str, back: Chem.Mol, stats: dict[str, int], rows: list[str]) -> None:
    """InChI of the molecule before and after, and the coordinates."""
    a, b = inchi(src), inchi(back)
    smi = Chem.MolToSmiles(Chem.RemoveHs(src))
    if a != b and only_cage_marks(src, back):
        stats["inchi_roundtrip_cage"] += 1
    elif a != b:
        stats["inchi_roundtrip"] += 1
        rows.append(f"{smi}\tinchi\t{a}\t{b}")
    if kind != "none":
        # zchem folds hydrogen atoms into counts: compare heavy atoms.
        heavy = [i for i, at in enumerate(src.GetAtoms()) if at.GetAtomicNum() != 1]
        ps = src.GetConformer().GetPositions()[heavy]
        pb = back.GetConformer().GetPositions() if back.GetNumConformers() else None
        if pb is None or pb.shape[0] < len(heavy):
            stats["coords_missing"] += 1
            rows.append(f"{smi}\tcoords_missing")
        else:
            nh = [i for i, at in enumerate(back.GetAtoms()) if at.GetAtomicNum() != 1]
            if abs(ps - pb[nh]).max(initial=0.0) > 1e-4:
                stats["coords"] += 1
                rows.append(f"{smi}\tcoords")
            else:
                stats["coords_ok"] += 1
    else:
        stats["no_coords_ok"] += int(back.GetNumConformers() == 0)


# -- part: atropisomers -------------------------------------------------------


def read_atrop_hash(text: str, nsuffix: int) -> tuple[Chem.Mol, tuple] | None:
    """A CXSMILES hash read by RDKit without sanitization (suffix and
    extension block apart), and its suffix."""
    smi, _, cx = text.partition(" ")
    parts = smi.rsplit("_", nsuffix) if nsuffix else [smi]
    m = Chem.MolFromSmiles(f"{parts[0]} {cx}".strip(), sanitize=False)
    if m is None:
        return None
    return m, tuple(parts[1:])


def atrop_hash_key(text: str, nsuffix: int, drop_symmetric: bool = False) -> tuple | None:
    """The SMILES of a CXSMILES hash in RDKit's canonical form, with its
    atropisomer marks relative to the canonical ranks
    (`compare_stereo_extended.atrop_key`)."""
    from compare_stereo_extended import atrop_key

    read = read_atrop_hash(text, nsuffix)
    if read is None:
        return None
    m, suffix = read
    m.UpdatePropertyCache(False)
    Chem.FastFindRings(m)
    # Unsanitized (no hybridization), RDKit takes a wedge in a radical
    # form as a mark on every other single bond at its narrow end; none of
    # a ring under eight atoms or at an atom with four neighbours (a CH2)
    # can be an atropisomer.
    # (`FastFindRings` gives no smallest rings: the SSSR decides.)
    small = set()
    for ring in Chem.GetSymmSSSR(m):
        if len(ring) < 8:
            ring = list(ring)
            small.update(frozenset((ring[i], ring[i - 1])) for i in range(len(ring)))
    for b in m.GetBonds():
        if b.GetStereo() in (Chem.BondStereo.STEREOATROPCW, Chem.BondStereo.STEREOATROPCCW):
            pair = frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
            if pair in small or max(b.GetBeginAtom().GetTotalDegree(), b.GetEndAtom().GetTotalDegree()) > 3:
                b.SetStereo(Chem.BondStereo.STEREONONE)
    m.SetIntProp("_StereochemDone", 1)
    return (atrop_key(m, drop_symmetric=drop_symmetric), suffix)


def rdkit_text_unstable(text: str, nsuffix: int, rng: random.Random, tries: int = 8) -> bool:
    """Whether RDKit's CXSMILES of the molecule behind its hash `text`
    means another atropisomer for some atom order: its writer without
    coordinates refers a mark to the atom numbers, not to the written
    order, so such a hash text need not mean the molecule it was made
    from."""
    read = read_atrop_hash(text, nsuffix)
    if read is None:
        return False
    m, _ = read
    base = atrop_hash_key(Chem.MolToCXSmiles(m), 0)
    for _ in range(tries):
        order = list(range(m.GetNumAtoms()))
        rng.shuffle(order)
        if atrop_hash_key(Chem.MolToCXSmiles(Chem.RenumberAtoms(m, order)), 0) != base:
            return True
    return False


def part_atrop(zchem: str, data: Path, names: list[str], out: Path) -> None:
    from compare_stereo_extended import no_conf

    funcs = [f for f in FUNCTIONS if f[0] in names and f[1] is not None]
    texts = []
    for path in sorted(p for p in data.iterdir() if p.suffix in (".sdf", ".mol") and ".expected" not in p.name):
        for ref in Chem.SDMolSupplier(str(path), removeHs=True):
            if ref is not None:
                texts.append(Chem.MolToCXSmiles(no_conf(ref)))
    zrows = run_zchem(zchem, ["molhash", "--cx", "--function", ",".join(f[0] for f in funcs)], texts, len(funcs))
    print(f"\n== atropisomers: {len(texts)} molecules of {data}, hashes with CXSMILES")
    print("   symmetric: zchem drops a mark whose end has two equivalent substituents (deliberate)")
    print("   rd_text: RDKit's text of its hash molecule means another atropisomer in other atom orders")
    print(f"{'function':28s}{'marks_rd':>10s}{'marks_z':>9s}{'symmetric':>11s}{'rd_text':>9s}{'differ':>8s}")
    rng = random.Random(1)
    for k, (name, nsuf) in enumerate(funcs):
        rows = []
        marks_rd = marks_z = symmetric = rd_text = 0
        for t, zrow in zip(texts, zrows):
            mol = Chem.MolFromSmiles(t)
            try:
                rh = rdMolHash.MolHash(Chem.Mol(mol), getattr(HF, name), True)
            except Exception:  # noqa: BLE001
                continue
            a = atrop_hash_key(zrow[k], nsuf)
            b = atrop_hash_key(rh, nsuf)
            marks_z += a is not None and bool(a[0][1])
            marks_rd += b is not None and bool(b[0][1])
            if a == b:
                continue
            if a is not None and a == atrop_hash_key(rh, nsuf, drop_symmetric=True):
                symmetric += 1
            elif rdkit_text_unstable(rh, nsuf, rng):
                rd_text += 1
            else:
                rows.append(f"{t}\t{zrow[k]}\t{rh}")
        (out / f"atrop.molhash.{name}.tsv").write_text("".join(r + "\n" for r in rows))
        print(f"{name:28s}{marks_rd:10d}{marks_z:9d}{symmetric:11d}{rd_text:9d}{len(rows):8d}")
    print(f"details    {out}/atrop.molhash.*.tsv")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--parts", default="hashes,partition,reghash,json")
    ap.add_argument("--limit", type=int, help="random subset of this many molecules")
    ap.add_argument("--variants", type=int, default=3000, help="molecules that get variants")
    ap.add_argument("--json-limit", type=int, default=1500)
    ap.add_argument("--max-heavy", type=int, default=60)
    ap.add_argument("--functions", default="all")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare"))
    ap.add_argument(
        "--atrop-data",
        type=Path,
        default=Path("work/atrop_data/atropisomers"),
        help="RDKit's Code/GraphMol/FileParsers/test_data/atropisomers (Release_2026_09_2)",
    )
    args = ap.parse_args()

    parts = set(args.parts.split(","))
    names = [f[0] for f in FUNCTIONS] if args.functions == "all" else args.functions.split(",")
    args.out.mkdir(parents=True, exist_ok=True)
    if "atrop" in parts:
        part_atrop(args.zchem, args.atrop_data, names, args.out)
        parts.discard("atrop")
        if not parts:
            return
    smiles = read_smiles(args.file, args.limit, args.max_heavy, args.seed)
    stem = args.file.stem
    print(f"file       {args.file}")
    print(f"molecules  {len(smiles)}  (organic, up to {args.max_heavy} heavy atoms)")
    if "hashes" in parts:
        part_hashes(args.zchem, smiles, names, args.out, stem + ".molhash")
    if "partition" in parts:
        part_partition(
            args.zchem,
            smiles,
            names,
            args.variants,
            args.seed,
            args.out,
            stem + ".molhash",
        )
    if "reghash" in parts:
        part_reghash(args.zchem, smiles, args.variants, args.seed, args.out, stem)
    if "json" in parts:
        part_json(args.zchem, smiles, args.json_limit, args.seed, args.out, stem)
    print(f"\ndetails    {args.out}/{stem}.*.tsv")


if __name__ == "__main__":
    main()
