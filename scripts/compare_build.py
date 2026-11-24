#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of `zchem brics-build`, `zchem molzip` and `zchem
enumerate` against RDKit.

Only ordinary organic molecules are used: elements H, B, C, N, O, F, Si, P,
S, Cl, Br and I, at most `--max-atoms` heavy atoms (40).

- brics_build1, brics_build2, brics_build_partial
    Groups of 2 to 4 molecules are BRICS-decomposed by RDKit and the
    fragments handed to both `BRICS.BRICSBuild(frags, scrambleReagents=
    False, maxDepth=D)` and `zchem brics-build --max-depth D`: depth 1, 2,
    and depth 1 with `onlyCompleteMols=False` (`--partial`). The sets of
    RDKit-canonical SMILES are compared. A group where either side makes
    more than `--cap` molecules is skipped (`capped`). The fragments are
    also given to zchem with the atoms of each written in a random order and
    the fragments in a random order; the result must be the same set
    (`order_dep`).
- molzip_mapnum, molzip_isotope, molzip_fragment
    A random subset (1 to 4) of the non-aromatic bonds of each molecule is
    cut with `FragmentOnBonds`, labelled by atom map number, isotope (one
    label per cut, on both dummies) or RDKit's default labels, and put
    together again by both toolkits. Columns: `restore_rd` and `restore_z`
    count results with the InChI (stereo included) of the molecule,
    `differ` the results whose RDKit canonical SMILES differ between the
    two, `z_fail` and `rd_fail` the cases a toolkit refuses. For
    `fragment`, the fragments are written with their atoms in the order of
    their SMILES so that the labels, atom indices, mean the same in the
    text. The map number runs are also checked for order independence.
- enumerate_files, enumerate_gen
    `zchem enumerate` against `rdMolEnumerator.Enumerate` on the Mol files
    RDKit ships in `--rdkit-src` (`Code/GraphMol/MolEnumerator/test_data`
    and the files of the same kind in `Code/GraphMol/FileParsers/test_data`)
    and on files generated here, stereo included: a ring or a chain with
    position variation bonds (on carbons, or on the nitrogens of an
    aromatic ring: posn), link nodes and repeat units. The products are
    compared with their stereo. `parent lacking` counts differing sets
    where one toolkit lacks the molecule as drawn (every unit once), which
    a correct enumeration with a count range covering 1 contains; `only
    zchem` blocks whose RDKit products do not sanitize.
- enumerate_v2000
    The same on V2000 files: RDKit's test files with `M  LIN` or SRU
    S-groups, and the generated link node and repeat unit blocks written
    by RDKit as V2000 (`M  LIN` added from the LINKNODE lines).
- enumerate_cx_files, enumerate_cx_gen
    `zchem enumerate --smiles` against `Enumerate(MolFromSmiles(cx))` on
    CXSMILES with `LN:`, `m:` and `Sg:` fields: the literals of RDKit's
    `enumerator_catch.cpp` and `cxsmiles_test.cpp` and RDKit's CXSMILES of
    the Mol blocks of `enumerator_catch.cpp` (files), and of the generated
    blocks above (gen). RDKit writes no `m:`; it is added from the ENDPTS
    bonds. Atoms keep their input order (`canonical=False`).
- cx_roundtrip
    The CXSMILES of both enumerate_cx items read and written by `zchem
    convert --cx` (canonical and in input order) and read back by RDKit;
    see `item_cx_roundtrip`. `features` and `fields` must be 0; `mol` may
    only list inputs whose block has a wedge and RDKit drops a cis/trans
    mark of the SMILES (see "Building, joining and enumerating" in
    docs/rdkit-differences.md).

Mismatches are written to `OUT/STEM.ITEM.tsv`.

Usage:
    uv run scripts/compare_build.py FILE.smi [--sample N] [--seed S]
        [--items ITEM,...] [--max-atoms N] [--jobs N] [--zchem PATH]
        [--rdkit-src DIR] [--out DIR]
"""

from __future__ import annotations

import argparse
import itertools
import multiprocessing
import random
import subprocess
import sys
import tempfile
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import BRICS, rdmolops

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
ITEMS = [
    "brics_build1",
    "brics_build2",
    "brics_build_partial",
    "molzip_mapnum",
    "molzip_isotope",
    "molzip_fragment",
    "enumerate_files",
    "enumerate_gen",
    "enumerate_v2000",
    "enumerate_cx_files",
    "enumerate_cx_gen",
    "cx_roundtrip",
]
DIALECT = ["--smiles-dialect", "rdkit"]
ZCHEM = "zig-out/bin/zchem"
CAP = 3000


def read_smiles(path: Path) -> list[str]:
    out: list[str] = []
    with path.open() as fh:
        for line in fh:
            parts = line.split()
            if parts and parts[0].lower() not in {"smiles", "smi"}:
                out.append(parts[0])
    return out


def is_organic(mol: Chem.Mol, max_atoms: int) -> bool:
    if mol.GetNumHeavyAtoms() > max_atoms or mol.GetNumHeavyAtoms() < 3:
        return False
    return all(a.GetAtomicNum() in ORGANIC for a in mol.GetAtoms())


def canonical(text: str) -> str:
    """RDKit's canonical SMILES (the smaller of two passes, see
    compare_fragmentation.py)."""
    mol = Chem.MolFromSmiles(text)
    if mol is None:
        return "ERR"
    first = Chem.MolToSmiles(mol)
    again = Chem.MolFromSmiles(first)
    second = Chem.MolToSmiles(again) if again is not None else first
    return min(first, second)


def canon_set(texts) -> tuple[str, ...]:
    return tuple(sorted({canonical(t) for t in texts}))


def inchi(mol: Chem.Mol) -> str:
    return Chem.MolToInchi(mol)


def shuffled(smiles: str, rng: random.Random) -> str:
    mol = Chem.MolFromSmiles(smiles)
    order = list(range(mol.GetNumAtoms()))
    rng.shuffle(order)
    return Chem.MolToSmiles(Chem.RenumberAtoms(mol, order), canonical=False)


def run(zchem: str, args: list[str], path: str) -> subprocess.CompletedProcess:
    return subprocess.run([zchem, *args, *DIALECT, path], capture_output=True, text=True, check=False)


def run_text(zchem: str, args: list[str], lines: list[str]) -> subprocess.CompletedProcess:
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        fh.write("".join(f"{s}\n" for s in lines))
        tmp = fh.name
    try:
        return run(zchem, args, tmp)
    finally:
        Path(tmp).unlink()


# ---------------------------------------------------------------------------
# BRICSBuild


def build_group(job):
    """One group of molecules: RDKit's and zchem's built sets."""
    smiles, depth, partial, seed, zchem = job
    frags: list[str] = []
    for s in smiles:
        mol = Chem.MolFromSmiles(s)
        frags.extend(BRICS.BRICSDecompose(mol))
    frags = sorted(set(frags))
    if not frags or len(frags) > 14:
        return ("skip", s, None, None, None)
    mols = [Chem.MolFromSmiles(f) for f in frags]
    if any(m is None for m in mols):
        return ("skip", ".".join(smiles), None, None, None)
    gen = BRICS.BRICSBuild(mols, onlyCompleteMols=not partial, scrambleReagents=False, maxDepth=depth)
    try:
        rd = list(itertools.islice(gen, CAP + 1))
    except Exception:  # noqa: BLE001
        return ("rd_fail", ".".join(smiles), None, None, None)
    if len(rd) > CAP:
        return ("capped", ".".join(smiles), None, None, None)
    want = canon_set(Chem.MolToSmiles(m) for m in rd)
    args = ["brics-build", "--max-depth", str(depth), "--limit", str(CAP + 1)]
    if partial:
        args.append("--partial")
    proc = run_text(zchem, args, frags)
    if proc.returncode not in (0,):
        return ("z_fail", ".".join(smiles), None, None, proc.stderr[:200])
    out = [x for x in proc.stdout.split("\n") if x]
    if len(out) > CAP:
        return ("capped", ".".join(smiles), None, None, None)
    got = canon_set(out)
    # Order independence: random atom order and fragment order.
    rng = random.Random(seed)
    sh = [shuffled(f, rng) for f in frags]
    rng.shuffle(sh)
    proc2 = run_text(zchem, args, sh)
    order_dep = canon_set(x for x in proc2.stdout.split("\n") if x) != got
    return ("ok", ".".join(smiles), want, got, order_dep, frags)


def item_brics_build(smiles, depth, partial, args, pool):
    rng = random.Random(args.seed)
    jobs = []
    pool_smiles = list(smiles)
    n_groups = max(1, len(pool_smiles) // 3)
    for _k in range(n_groups):
        size = rng.choice([2, 3, 4])
        group = rng.sample(pool_smiles, size)
        jobs.append((group, depth, partial, rng.randrange(1 << 30), args.zchem))
    compared = differ = capped = z_fail = rd_fail = order_dep = skipped = 0
    rows = []
    for res in pool.imap_unordered(build_group, jobs, chunksize=2):
        kind = res[0]
        if kind == "skip":
            skipped += 1
        elif kind == "capped":
            capped += 1
        elif kind == "z_fail":
            z_fail += 1
            rows.append(f"{res[1]}\tZFAIL\t{res[4]}")
        elif kind == "rd_fail":
            rd_fail += 1
        else:
            _, key, want, got, dep, frags = res
            compared += 1
            if dep:
                order_dep += 1
                rows.append(f"{key}\tORDER\t{' '.join(frags)}")
            if want != got:
                differ += 1
                only_z = sorted(set(got) - set(want))
                only_r = sorted(set(want) - set(got))
                rows.append(f"{key}\t{' '.join(only_z)}\t{' '.join(only_r)}\t{' '.join(frags)}")
    return (
        f"{compared:9d}{differ:8d}{z_fail:8d}{rd_fail:8d}{order_dep:10d}  capped {capped} skipped {skipped}",
        rows,
    )


# ---------------------------------------------------------------------------
# molzip


def smiles_order(mol: Chem.Mol) -> list[int]:
    """Atom indices in the order Chem.MolToSmiles(canonical=False) writes them."""
    Chem.MolToSmiles(mol, canonical=False)
    return list(mol.GetPropsAsDict(True, True)["_smilesAtomOutputOrder"])


def zip_case(job):
    """Cuts one molecule at random bonds; returns the text zchem is given and
    RDKit's zipped molecule (canonical SMILES and InChI) with the InChI of
    the original."""
    smi, mode, seed = job
    mol = Chem.MolFromSmiles(smi)
    if any(a.GetAtomicNum() == 1 for a in mol.GetAtoms()):
        return None  # explicit hydrogens: zchem's reader folds them away
    rng = random.Random(seed)
    bonds = [b.GetIdx() for b in mol.GetBonds() if not b.GetIsAromatic()]
    if not bonds:
        return None
    cut = rng.sample(bonds, rng.randint(1, min(4, len(bonds))))
    p = rdmolops.MolzipParams()
    ref = None
    if mode == "fragment":
        frag = rdmolops.FragmentOnBonds(mol, cut)
        p.label = rdmolops.MolzipLabel.FragmentOnBonds
        # The labels are atom indices. In the text the atoms are in the
        # order it writes them (dummies among them), and zchem counts the
        # atoms that are not dummies: renumber the labels to that count, and
        # give RDKit the molecule with its atoms in that order.
        n = mol.GetNumAtoms()
        order = smiles_order(frag)
        real = [i for i in order if i < n]
        position = {old: new for new, old in enumerate(real)}
        for a in frag.GetAtoms():
            if a.GetAtomicNum() == 0:
                a.SetIsotope(position[a.GetIsotope()])
        ref = Chem.RenumberAtoms(frag, real + list(range(n, frag.GetNumAtoms())))
    else:
        labels = [(k + 1, k + 1) for k in range(len(cut))]
        frag = rdmolops.FragmentOnBonds(mol, cut, dummyLabels=labels)
        if mode == "mapnum":
            for a in frag.GetAtoms():
                if a.GetAtomicNum() == 0:
                    a.SetAtomMapNum(a.GetIsotope())
                    a.SetIsotope(0)
            p.label = rdmolops.MolzipLabel.AtomMapNumber
        else:
            p.label = rdmolops.MolzipLabel.Isotope
    text = Chem.MolToSmiles(frag, canonical=False)
    # What RDKit does with the molecule as the text describes it; for the
    # fragment labels, which are atom indices, with the molecule itself.
    if ref is None:
        ref = Chem.MolFromSmiles(text)
    if ref is None:
        return None
    try:
        z = rdmolops.molzip(Chem.Mol(ref), p)
        Chem.SanitizeMol(z)
        rd_smi, rd_inchi = Chem.MolToSmiles(z), inchi(z)
    except Exception:  # noqa: BLE001
        rd_smi = rd_inchi = None
    return smi, text, rd_smi, rd_inchi, inchi(Chem.MolFromSmiles(smi))


def item_molzip(smiles, mode, args, pool):
    rng = random.Random(args.seed)
    jobs = [(s, mode, rng.randrange(1 << 30)) for s in smiles]
    refs = [c for c in pool.map(zip_case, jobs, chunksize=32) if c]
    label = {"mapnum": "mapnum", "isotope": "isotope", "fragment": "fragment"}[mode]
    texts = [r[1] for r in refs]
    proc = run_text(args.zchem, ["molzip", "--label", label], texts)
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem molzip failed ({proc.returncode}): {proc.stderr[-1000:]}")
    lines = proc.stdout.split("\n")
    lines.pop()
    if len(lines) != len(texts):
        sys.exit(f"zchem molzip returned {len(lines)} lines for {len(texts)} inputs")
    failed = set()
    for ln in proc.stderr.splitlines():
        if ln.startswith("line "):
            failed.add(int(ln.split()[1].rstrip(":")) - 1)
    # Order independence (atom map numbers only; the atoms of the other
    # modes are named by position).
    order_dep = 0
    if mode != "fragment":
        sh = []
        for t in texts:
            m = Chem.MolFromSmiles(t)
            order = list(range(m.GetNumAtoms()))
            rng.shuffle(order)
            sh.append(Chem.MolToSmiles(Chem.RenumberAtoms(m, order), canonical=False))
        proc2 = run_text(args.zchem, ["molzip", "--label", label], sh)
        lines2 = proc2.stdout.split("\n")
        lines2.pop()
        for a, b in zip(lines, lines2):
            if a != b:
                order_dep += 1
    n = len(refs)
    restore_rd = restore_z = differ = z_fail = rd_fail = rd_lost = 0
    rows = []
    for i, (smi, text, rd_smi, rd_inchi, orig_inchi) in enumerate(refs):
        if rd_smi is None:
            rd_fail += 1
        elif rd_inchi == orig_inchi:
            restore_rd += 1
        if i in failed:
            z_fail += 1
            rows.append(f"{smi}\t{text}\tZFAIL")
            continue
        z = Chem.MolFromSmiles(lines[i])
        if z is not None and inchi(z) == orig_inchi:
            restore_z += 1
        if rd_smi is None:
            continue
        if canonical(lines[i]) != canonical(rd_smi):
            differ += 1
            tag = ""
            if z is not None and inchi(z) == orig_inchi and rd_inchi != orig_inchi:
                rd_lost += 1
                tag = "\tRDKIT_LOST_BONDS"
            rows.append(f"{smi}\t{text}\t{lines[i]}\t{rd_smi}{tag}")
    return (
        f"{n:9d}{differ:8d}{z_fail:8d}{rd_fail:8d}{order_dep:10d}  restore_rd {restore_rd} restore_z {restore_z} (differ with only zchem restoring: {rd_lost})",
        rows,
    )


# ---------------------------------------------------------------------------


def rd_enumerate(block: str):
    """RDKit's Enumerate of one Mol block: sorted canonical SMILES, None
    when RDKit cannot read or enumerate it, "SANITIZE" when its results do
    not sanitize."""
    from rdkit.Chem import rdMolEnumerator  # noqa: PLC0415

    mol = Chem.MolFromMolBlock(block, sanitize=True, removeHs=True)
    if mol is None:
        return None
    try:
        bundle = rdMolEnumerator.Enumerate(mol)
    except Exception:  # noqa: BLE001
        return None
    out = []
    for m in bundle:
        try:
            m = Chem.Mol(m)
            Chem.SanitizeMol(m)
            out.append(canonical(Chem.MolToSmiles(m)))
        except Exception:  # noqa: BLE001
            return "SANITIZE"
    return tuple(sorted(out))


def _rd_worker(block, queue):
    queue.put(rd_enumerate(block))


def rd_enumerate_isolated(block: str):
    """rd_enumerate in a child process: RDKit's Enumerate can crash on some
    link nodes in rings (a segmentation fault); the result is then "CRASH"."""
    ctx = multiprocessing.get_context("fork")
    queue = ctx.Queue()
    proc = ctx.Process(target=_rd_worker, args=(block, queue))
    proc.start()
    proc.join(60)
    if proc.is_alive():
        proc.kill()
        proc.join()
        return "CRASH"
    if proc.exitcode != 0 or queue.empty():
        return "CRASH"
    return queue.get()


def run_enumerate(zchem: str, blocks: list[str]):
    """zchem enumerate over the blocks: per block the sorted canonical
    SMILES, and the failure messages by block."""
    with tempfile.NamedTemporaryFile("w", suffix=".sdf", delete=False) as fh:
        for b in blocks:
            fh.write(b.rstrip("\n") + "\n")
            if "M  END" not in b:
                fh.write("M  END\n")
            fh.write("$$$$\n")
        tmp = fh.name
    try:
        proc = subprocess.run([zchem, "enumerate", tmp], capture_output=True, text=True, check=False)
    finally:
        Path(tmp).unlink()
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem enumerate failed ({proc.returncode}): {proc.stderr[-1000:]}")
    got: list[list[str]] = [[] for _ in blocks]
    for ln in proc.stdout.splitlines():
        smi, _, num = ln.split("\t")
        got[int(num) - 1].append(canonical(smi))
    failed: dict[int, str] = {}
    for ln in proc.stderr.splitlines():
        if ln.startswith("record "):
            num = int(ln.split()[1].rstrip(":"))
            failed[num - 1] = ln
    return [tuple(sorted(g)) for g in got], failed


def permute_v3000(block: str, perm: list[int]) -> str:
    """The Mol block with atom k (1-based) renumbered perm[k - 1] + 1 and the
    atom lines in the new order."""
    import re  # noqa: PLC0415

    def m(n: str) -> str:
        return str(perm[int(n) - 1] + 1)

    def mlist(mm) -> str:
        items = mm.group(1).split()
        return "(" + " ".join(items[:1] + [m(x) for x in items[1:]]) + ")"

    out: list[str] = []
    atoms: list[tuple[int, str]] = []
    in_atoms = False
    in_bonds = False
    for ln in block.split("\n"):
        if ln.startswith("M  V30 BEGIN ATOM"):
            in_atoms = True
            out.append(ln)
            out.append("@@ATOMS@@")
            continue
        if ln.startswith("M  V30 END ATOM"):
            in_atoms = False
            atoms.sort()
            out[out.index("@@ATOMS@@")] = "\n".join(t for _, t in atoms)
            out.append(ln)
            continue
        if ln.startswith("M  V30 BEGIN BOND"):
            in_bonds = True
        elif ln.startswith("M  V30 END BOND"):
            in_bonds = False
        if in_atoms:
            parts = ln.split(" ", 4)
            new = m(parts[2])
            atoms.append((int(new), f"M  V30 {new} {parts[4]}"))
            continue
        if in_bonds and ln.startswith("M  V30 ") and not ln.startswith("M  V30 BEGIN"):
            p = ln.split(" ")
            p[5], p[6] = m(p[5]), m(p[6])
            ln = " ".join(p)
            ln = re.sub(r"ENDPTS=(\([^)]*\))", lambda mm: "ENDPTS=" + mlist(mm), ln)
        elif ln.startswith("M  V30 LINKNODE"):
            p = ln.split(" ")
            for k in range(6, 10):
                p[k] = m(p[k])
            ln = " ".join(p)
        elif " SRU " in ln:
            ln = re.sub(r"ATOMS=(\([^)]*\))", lambda mm: "ATOMS=" + mlist(mm), ln)
        out.append(ln)
    return "\n".join(out)


def generated_block(smi: str, kind: str, rng: random.Random):
    """A V3000 block made from the molecule: kind pos, posn, link, sru or
    sruhh. posn puts the attachment points on the nitrogens of an aromatic
    ring (and sometimes on its carbons too)."""
    mol = Chem.MolFromSmiles(smi)
    if mol is None or mol.GetNumHeavyAtoms() > 24:
        return None
    aromatic_n = {a.GetIdx() for a in mol.GetAtoms() if a.GetIsAromatic() and a.GetAtomicNum() == 7}
    Chem.Kekulize(mol, clearAromaticFlags=True)
    if kind in ("pos", "posn"):
        rings = [r for r in mol.GetRingInfo().AtomRings() if len(r) in (5, 6)]
        if kind == "posn":
            rings = [r for r in rings if aromatic_n & set(r)]
        if not rings:
            return None
        ring = rng.choice(rings)
        # Carbons with a hydrogen to give up.
        free = [
            i for i in ring if mol.GetAtomWithIdx(i).GetAtomicNum() == 6 and mol.GetAtomWithIdx(i).GetTotalNumHs() > 0
        ]
        if kind == "posn":
            free = [i for i in ring if i in aromatic_n] + (free if rng.random() < 0.5 else [])
        if len(free) < 2:
            return None
        ends = free if kind == "posn" else rng.sample(free, rng.randint(2, min(4, len(free))))
        rw = Chem.RWMol(mol)
        x = rw.AddAtom(Chem.Atom(rng.choice([6, 7, 8, 9, 17])))
        d = rw.AddAtom(Chem.Atom(0))
        rw.AddBond(x, d, Chem.BondType.SINGLE)
        lines = Chem.MolToV3KMolBlock(rw.GetMol(), kekulize=False).split("\n")
        want = f"M  V30 {rw.GetNumBonds()} 1 {x + 1} {d + 1}"
        for i, ln in enumerate(lines):
            if ln.startswith(want):
                lines[i] += f" ENDPTS=({len(ends)} {' '.join(str(e + 1) for e in ends)}) ATTACH=ANY"
                return "\n".join(lines)
        return None
    ring_ok = kind == "link"
    candidates = [
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetDegree() == 2
        and (ring_ok or not a.IsInRing())
        and a.GetAtomicNum() in (6, 7, 8, 16)
        and all(b.GetBondType() == Chem.BondType.SINGLE for b in a.GetBonds())
        and a.GetFormalCharge() == 0
    ]
    if not candidates:
        return None
    v = rng.choice(candidates)
    lines = Chem.MolToV3KMolBlock(mol, kekulize=False).split("\n")
    nbrs = [n.GetIdx() for n in mol.GetAtomWithIdx(v).GetNeighbors()]
    end_bond = next(i for i, ln in enumerate(lines) if ln.startswith("M  V30 END BOND"))
    if kind == "link":
        lo = rng.randint(1, 2)
        hi = lo + rng.randint(0, 3)
        lines.insert(
            end_bond + 1,
            f"M  V30 LINKNODE {lo} {hi} 2 {v + 1} {nbrs[0] + 1} {v + 1} {nbrs[1] + 1}",
        )
        return "\n".join(lines)
    atoms = [v]
    # A second atom of the chain makes head-to-head meaningful.
    pairs = [n for n in nbrs if n in candidates]
    if pairs and (kind == "sruhh" or rng.random() < 0.5):
        w = pairs[0]
        atoms.append(w)
    elif kind == "sruhh":
        return None
    inside = set(atoms)
    cross = []
    for a in atoms:
        for n in mol.GetAtomWithIdx(a).GetNeighbors():
            if n.GetIdx() not in inside:
                cross.append(mol.GetBondBetweenAtoms(a, n.GetIdx()).GetIdx() + 1)
    if len(cross) != 2:
        return None
    bonds = cross
    label = rng.choice(["", " LABEL=2", " LABEL=3", ' LABEL="1-3"', " LABEL=n", " LABEL=2-4"])
    connect = "HH" if kind == "sruhh" else "HT"
    counts = next(i for i, ln in enumerate(lines) if ln.startswith("M  V30 COUNTS"))
    p = lines[counts].split(" ")
    p[6] = "1"
    lines[counts] = " ".join(p)
    sg = [
        "M  V30 BEGIN SGROUP",
        f"M  V30 1 SRU 0 ATOMS=({len(atoms)} {' '.join(str(a + 1) for a in atoms)}) XBONDS=(2 {bonds[0]} {bonds[1]}) CONNECT={connect}{label}",
        "M  V30 END SGROUP",
    ]
    lines[end_bond + 1 : end_bond + 1] = sg
    return "\n".join(lines)


def v2000_block(block: str):
    """The V3000 block as V2000 (RDKit's writer, `M  LIN` added from the
    LINKNODE lines), or None when V2000 cannot say it: position variation,
    link nodes starting at more than one repeat."""
    if "ENDPTS" in block:
        return None
    mol = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
    if mol is None:
        return None
    links = []
    if mol.HasProp("molFileLinkNodes"):
        for spec in mol.GetProp("molFileLinkNodes").split("|"):
            f = [int(x) for x in spec.split()]
            if f[0] != 1 or f[2] != 2 or f[3] != f[5]:
                return None
            links.append(f"{f[3]:>4}{f[1]:>4}{f[4]:>4}{f[6]:>4}")
        mol.ClearProp("molFileLinkNodes")
    text = Chem.MolToMolBlock(mol, kekulize=False)
    if "V2000" not in text:
        return None
    if links:
        lin = f"M  LIN{len(links):>3}" + "".join(links)
        text = text.replace("M  END", lin + "\nM  END")
    return text


def parent_smiles(block: str):
    """RDKit's canonical SMILES of the molecule as drawn: the product with
    every repeat unit and link node taken once."""
    mol = Chem.MolFromMolBlock(block)
    return canonical(Chem.MolToSmiles(mol)) if mol is not None else None


def v2000_files(args):
    """RDKit's V2000 test files with M  LIN or SRU S-groups."""
    import re  # noqa: PLC0415

    blocks, names = [], []
    data = args.rdkit_src / "Code/GraphMol/FileParsers"
    for path in sorted((data / "sgroup_test_data").glob("*.mol")):
        text = path.read_text()
        if "M  LIN" in text or re.search(r"M  STY.*SRU", text):
            blocks.append(text)
            names.append(path.name)
    src = (data / "file_parsers_catch.cpp").read_text()
    for k, b in enumerate(re.findall(r'R"CTAB\((.*?)\)CTAB"', src, re.S)):
        if "V2000" in b and ("M  LIN" in b or re.search(r"M  STY.*SRU", b)):
            blocks.append(b)
            names.append(f"file_parsers_catch#{k}")
    return blocks, names


def item_enumerate(item, args, smiles=()):
    import re  # noqa: PLC0415

    rows: list[str] = []
    blocks: list[str] = []
    names: list[str] = []
    if item == "enumerate_files":
        src = args.rdkit_src / "Code/GraphMol/MolEnumerator/enumerator_catch.cpp"
        for k, b in enumerate(re.findall(r'R"CTAB\((.*?)\)CTAB"', src.read_text(), re.S)):
            blocks.append(b)
            names.append(f"enumerator_catch#{k}")
    elif item == "enumerate_v2000":
        blocks, names = v2000_files(args)
        rng = random.Random(args.seed)
        for s in smiles:
            kind = rng.choice(["link", "sru", "sruhh"])
            b = generated_block(s, kind, rng)
            b = v2000_block(b) if b else None
            if b:
                blocks.append(b)
                names.append(f"{kind}:{s}")
    else:
        rng = random.Random(args.seed)
        kinds = ["pos", "posn", "link", "sru", "sruhh"]
        for s in smiles:
            kind = rng.choice(kinds)
            b = generated_block(s, kind, rng)
            if b:
                blocks.append(b)
                names.append(f"{kind}:{s}")
    want = [rd_enumerate_isolated(b) for b in blocks]
    got, failed = run_enumerate(args.zchem, blocks)
    # Order independence: the same block with the atoms renumbered.
    rng2 = random.Random(args.seed + 1)
    perm_blocks = []
    for b in blocks:
        mm = re.search(r"M  V30 COUNTS (\d+)", b)
        n = int(mm.group(1)) if mm else 0
        perm = list(range(n))
        rng2.shuffle(perm)
        try:
            perm_blocks.append(permute_v3000(b, perm) if n else b)
        except Exception:  # noqa: BLE001
            perm_blocks.append(b)
    got2, _ = run_enumerate(args.zchem, perm_blocks)
    compared = differ = z_fail = rd_fail = order_dep = produced = z_only = 0
    parent = {"z": 0, "rd": 0}
    kinds_seen: dict[str, int] = {}
    for i, name in enumerate(names):
        w = want[i]
        if w is None or w in ("SANITIZE", "CRASH"):
            rd_fail += 1
            if w == "CRASH":
                rows.append(f"{name}\tRDKIT_CRASH")
            elif i not in failed and got[i]:
                z_only += 1
                rows.append(f"{name}\tRDKIT_{w}\tzchem {len(got[i])}")
            continue
        if i in failed:
            z_fail += 1
            rows.append(f"{name}\tZFAIL\t{failed[i]}")
            continue
        compared += 1
        produced += len(w)
        kind = name.split(":")[0]
        if ":" in name:
            kinds_seen[kind] = kinds_seen.get(kind, 0) + 1
        if got2[i] != got[i]:
            order_dep += 1
            rows.append(f"{name}\tORDER")
        if got[i] != w:
            differ += 1
            only_z = sorted(set(got[i]) - set(w))
            only_r = sorted(set(w) - set(got[i]))
            # The product with every unit taken once is the molecule as
            # drawn: the toolkit that lacks it got the stereo wrong.
            lacks = ""
            if ":" in name and kind != "pos" and kind != "posn":
                drawn = parent_smiles(blocks[i])
                if drawn in w and drawn not in got[i]:
                    parent["z"] += 1
                    lacks = "ZCHEM_LACKS_PARENT"
                elif drawn in got[i] and drawn not in w:
                    parent["rd"] += 1
                    lacks = "RDKIT_LACKS_PARENT"
            rows.append(f"{name}\t{len(got[i])}/{len(w)}\t{lacks}\t{' '.join(only_z)}\t{' '.join(only_r)}")
    return (
        f"{compared:9d}{differ:8d}{z_fail:8d}{rd_fail:8d}{order_dep:10d}  molecules {produced}"
        + f", parent lacking: zchem {parent['z']} rdkit {parent['rd']}, only zchem {z_only}"
        + (f" ({', '.join(f'{k} {v}' for k, v in sorted(kinds_seen.items()))})" if item != "enumerate_files" else ""),
        rows,
    )


def cx_from_block(block: str):
    """The CXSMILES RDKit writes for a Mol block with link nodes, repeat
    units or position variation (atoms in input order: RDKit's canonical
    writer misplaces LN: and Sg: indices when it reorders atoms). RDKit's
    writer has no m: field; it is added here from the ENDPTS bonds."""
    mol = Chem.MolFromMolBlock(block, sanitize=True, removeHs=True)
    if mol is None:
        return None
    Chem.MolToSmiles(mol, canonical=False)  # sets _smilesAtomOutputOrder
    order = [int(x) for x in mol.GetProp("_smilesAtomOutputOrder").strip("[]").split(",") if x]
    cx = Chem.MolToCXSmiles(mol, canonical=False)
    pos = {a: i for i, a in enumerate(order)}
    extra = []
    for b in mol.GetBonds():
        if not b.HasProp("_MolFileBondEndPts"):
            continue
        ends = b.GetProp("_MolFileBondEndPts").strip("()").split()[1:]
        dummy = b.GetBeginAtom() if b.GetBeginAtom().GetAtomicNum() == 0 else b.GetEndAtom()
        if dummy.GetDegree() != 1:
            return None
        extra.append(f"{pos[dummy.GetIdx()]}:" + ".".join(str(pos[int(e) - 1]) for e in ends))
    if extra:
        field = "m:" + ",".join(extra)
        if cx.endswith("|"):
            cx = cx[:-1] + "," + field + "|"
        else:
            cx += " |" + field + "|"
    if not any(f in cx for f in ("LN:", "m:", "Sg:")):
        return None
    return cx


def rd_enumerate_cx(cx: str):
    """RDKit's Enumerate of MolFromSmiles(cx), as rd_enumerate."""
    from rdkit.Chem import rdMolEnumerator  # noqa: PLC0415

    mol = Chem.MolFromSmiles(cx)
    if mol is None:
        return None
    try:
        bundle = rdMolEnumerator.Enumerate(mol)
    except Exception:  # noqa: BLE001
        return None
    out = []
    for m in bundle:
        try:
            m = Chem.Mol(m)
            Chem.SanitizeMol(m)
            out.append(canonical(Chem.MolToSmiles(m)))
        except Exception:  # noqa: BLE001
            return "SANITIZE"
    return tuple(sorted(out))


def _rd_cx_worker(cx, queue):
    queue.put(rd_enumerate_cx(cx))


def rd_enumerate_cx_isolated(cx: str):
    ctx = multiprocessing.get_context("fork")
    queue = ctx.Queue()
    proc = ctx.Process(target=_rd_cx_worker, args=(cx, queue))
    proc.start()
    proc.join(60)
    if proc.is_alive():
        proc.kill()
        proc.join()
        return "CRASH"
    if proc.exitcode != 0 or queue.empty():
        return "CRASH"
    return queue.get()


def run_enumerate_cx(zchem: str, lines: list[str]):
    """zchem enumerate --smiles over the CXSMILES: per line the sorted
    canonical SMILES, and the failure messages."""
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
        for cx in lines:
            fh.write(cx + "\n")
        tmp = fh.name
    try:
        proc = subprocess.run(
            [zchem, "enumerate", "--smiles", tmp],
            capture_output=True,
            text=True,
            check=False,
        )
    finally:
        Path(tmp).unlink()
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem enumerate failed ({proc.returncode}): {proc.stderr[-1000:]}")
    got: list[list[str]] = [[] for _ in lines]
    for ln in proc.stdout.splitlines():
        smi, _, num = ln.split("\t")
        got[int(num) - 1].append(canonical(smi))
    failed: dict[int, str] = {}
    for ln in proc.stderr.splitlines():
        if ln.startswith("line "):
            failed[int(ln.split()[1].rstrip(":")) - 1] = ln
    return [tuple(sorted(g)) for g in got], failed


def cx_lines(files: bool, args, smiles=()):
    """CXSMILES with LN:, m: and Sg: fields: those of RDKit's tests and
    RDKit's CXSMILES of its test Mol blocks (files), or of the generated
    blocks; and their names."""
    import re  # noqa: PLC0415

    lines: list[str] = []
    names: list[str] = []
    if files:
        for rel in (
            "Code/GraphMol/MolEnumerator/enumerator_catch.cpp",
            "Code/GraphMol/SmilesParse/cxsmiles_test.cpp",
        ):
            src = (args.rdkit_src / rel).read_text()
            for k, lit in enumerate(re.findall(r'"([^"\n]*\|[^"\n]*\|)"_smiles', src)):
                if any(f in lit for f in ("LN:", "m:", "Sg:n")):
                    lines.append(lit)
                    names.append(f"{Path(rel).stem}:literal#{k}")
            if rel.endswith("enumerator_catch.cpp"):
                for k, b in enumerate(re.findall(r'R"CTAB\((.*?)\)CTAB"', src, re.S)):
                    cx = cx_from_block(b)
                    if cx:
                        lines.append(cx)
                        names.append(f"enumerator_catch#{k}")
    else:
        rng = random.Random(args.seed)
        kinds = ["pos", "posn", "link", "sru", "sruhh"]
        for s in smiles:
            kind = rng.choice(kinds)
            b = generated_block(s, kind, rng)
            cx = cx_from_block(b) if b else None
            if cx:
                lines.append(cx)
                names.append(f"{kind}:{s}")
    return lines, names


def item_enumerate_cx(item, args, smiles=()):
    """zchem enumerate --smiles against RDKit's Enumerate on CXSMILES with
    LN:, m: and Sg: fields: those of RDKit's tests, RDKit's CXSMILES of the
    test Mol blocks (enumerate_cx_files) or of generated ones
    (enumerate_cx_gen)."""
    rows: list[str] = []
    lines, names = cx_lines(item == "enumerate_cx_files", args, smiles)
    want = [rd_enumerate_cx_isolated(cx) for cx in lines]
    got, failed = run_enumerate_cx(args.zchem, lines)
    compared = differ = z_fail = rd_fail = produced = z_only = 0
    parent = {"z": 0, "rd": 0}
    kinds_seen: dict[str, int] = {}
    for i, name in enumerate(names):
        w = want[i]
        if w is None or w in ("SANITIZE", "CRASH"):
            rd_fail += 1
            if i not in failed and got[i]:
                z_only += 1
            rows.append(f"{name}\tRDKIT_{w}\t{lines[i]}\tzchem {len(got[i])}")
            continue
        if i in failed:
            z_fail += 1
            rows.append(f"{name}\tZFAIL\t{failed[i]}\t{lines[i]}")
            continue
        compared += 1
        produced += len(w)
        kind = name.split(":")[0]
        kinds_seen[kind] = kinds_seen.get(kind, 0) + 1
        if got[i] != w:
            differ += 1
            only_z = sorted(set(got[i]) - set(w))
            only_r = sorted(set(w) - set(got[i]))
            lacks = ""
            if ":" in name and kind not in ("pos", "posn"):
                drawn = canonical(lines[i])
                if drawn in w and drawn not in got[i]:
                    parent["z"] += 1
                    lacks = "ZCHEM_LACKS_PARENT"
                elif drawn in got[i] and drawn not in w:
                    parent["rd"] += 1
                    lacks = "RDKIT_LACKS_PARENT"
            rows.append(f"{name}\t{len(got[i])}/{len(w)}\t{lacks}\t{lines[i]}\t{' '.join(only_z)}\t{' '.join(only_r)}")
    return (
        f"{compared:9d}{differ:8d}{z_fail:8d}{rd_fail:8d}{0:10d}  molecules {produced}"
        + f", parent lacking: zchem {parent['z']} rdkit {parent['rd']}, only zchem {z_only}"
        + (f" ({', '.join(f'{k} {v}' for k, v in sorted(kinds_seen.items()))})" if item == "enumerate_cx_gen" else ""),
        rows,
    )


def flat(products) -> tuple[str, ...]:
    """The products without stereo, as a sorted tuple."""
    out = set()
    for smi in products:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            out.add("ERR")
            continue
        Chem.RemoveStereochemistry(m)
        out.add(canonical(Chem.MolToSmiles(m)))
    return tuple(sorted(out))


def item_cx_roundtrip(args, smiles=()):
    """RDKit's CXSMILES with LN:, m: and Sg: fields (both sets of
    enumerate_cx_*) read and written by `zchem convert --cx`, canonical and
    in input order, then read back by RDKit. `mol`: RDKit's molecule of
    zchem's text differs from that of the input (canonical SMILES with
    stereo); `features`: RDKit's Enumerate of zchem's text differs from its
    Enumerate of the input (products compared without stereo, since RDKit's
    stereo in them depends on the atom order); `stereo`: the same with
    stereo, informational; `fields`: zchem dropped a field kind the input
    had."""
    rows: list[str] = []
    lines, names = cx_lines(True, args)
    more, more_names = cx_lines(False, args, smiles)
    lines += more
    names += more_names
    want = [rd_enumerate_cx_isolated(cx) for cx in lines]
    out = []
    for mode in ([], ["--no-canonical"]):
        with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
            for k, cx in enumerate(lines):
                fh.write(f"{cx}\tL{k}\n")
            tmp = fh.name
        try:
            proc = subprocess.run(
                [args.zchem, "convert", "--cx", *mode, *DIALECT, tmp], capture_output=True, text=True, check=False
            )
        finally:
            Path(tmp).unlink()
        texts: dict[int, str] = {}
        for ln in proc.stdout.splitlines():
            text, _, tag = ln.rpartition("\t")
            texts[int(tag[1:])] = text
        out.append(texts)
    summary = []
    for mode, texts in zip(("canonical", "input_order"), out, strict=True):
        compared = z_fail = rd_fail = mol = features = stereo = fields = 0
        for i, name in enumerate(names):
            w = want[i]
            if w is None or w in ("SANITIZE", "CRASH"):
                rd_fail += 1
                continue
            if i not in texts:
                z_fail += 1
                rows.append(f"{mode}\t{name}\tZFAIL\t{lines[i]}")
                continue
            compared += 1
            text = texts[i]
            if canonical(text) != canonical(lines[i]):
                mol += 1
                rows.append(f"{mode}\t{name}\tMOL\t{lines[i]}\t{text}")
            for f in ("LN:", "m:", "Sg:n"):
                if f in lines[i] and f not in text:
                    fields += 1
                    rows.append(f"{mode}\t{name}\tFIELDS\t{lines[i]}\t{text}")
                    break
            back = rd_enumerate_cx_isolated(text)
            if not isinstance(back, tuple) or flat(back) != flat(w):
                features += 1
                rows.append(f"{mode}\t{name}\tFEATURES\t{lines[i]}\t{text}\t{back}\t{w}")
            elif back != w:
                stereo += 1
                rows.append(f"{mode}\t{name}\tSTEREO\t{lines[i]}\t{text}")
        summary.append(
            f"{mode} compared {compared} z_fail {z_fail} rd_fail {rd_fail} mol {mol} features {features} "
            f"fields {fields} stereo {stereo}"
        )
    return "  " + "; ".join(summary), rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--sample", type=int, default=300)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--items", default=",".join(ITEMS))
    ap.add_argument("--max-atoms", type=int, default=40)
    ap.add_argument("--jobs", type=int, default=max(1, multiprocessing.cpu_count() - 2))
    ap.add_argument("--zchem", default=ZCHEM)
    ap.add_argument("--rdkit-src", type=Path, default=Path.home() / "ghq/github.com/rdkit/rdkit")
    ap.add_argument("--out", type=Path, default=Path("work/compare"))
    args = ap.parse_args()
    items = [i for i in args.items.split(",") if i]
    for i in items:
        if i not in ITEMS:
            sys.exit(f"unknown item {i} (one of {', '.join(ITEMS)})")

    read = read_smiles(args.file)
    smiles = []
    for s in read:
        mol = Chem.MolFromSmiles(s)
        if mol is not None and is_organic(mol, args.max_atoms):
            smiles.append(s)
    selected = len(smiles)
    if args.sample and args.sample < len(smiles):
        smiles = random.Random(args.seed).sample(smiles, args.sample)

    args.out.mkdir(parents=True, exist_ok=True)
    print(f"file        {args.file}")
    print(f"molecules   {len(read)}  ({selected} organic, up to {args.max_atoms} heavy atoms; {len(smiles)} sampled)")
    print(f"{'item':20s}{'compared':>9s}{'differ':>8s}{'z_fail':>8s}{'rd_fail':>8s}{'order_dep':>10s}")
    with multiprocessing.Pool(args.jobs) as pool:
        for item in items:
            if item.startswith("brics_build"):
                depth = 2 if item == "brics_build2" else 1
                summary, rows = item_brics_build(smiles, depth, item == "brics_build_partial", args, pool)
            elif item.startswith("molzip"):
                summary, rows = item_molzip(smiles, item.split("_")[1], args, pool)
            elif item == "cx_roundtrip":
                summary, rows = item_cx_roundtrip(args, smiles)
            elif item.startswith("enumerate_cx"):
                summary, rows = item_enumerate_cx(item, args, smiles)
            else:
                summary, rows = item_enumerate(item, args, smiles)
            (args.out / f"{args.file.stem}.{item}.tsv").write_text("".join(r + "\n" for r in rows))
            print(f"{item:20s}{summary}")
    print(f"details     {args.out}/{args.file.stem}.ITEM.tsv")


if __name__ == "__main__":
    main()
