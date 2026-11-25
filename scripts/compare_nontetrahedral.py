#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of zchem's non-tetrahedral stereo against RDKit.

Square planar (`@SP1` to `@SP3`), trigonal bipyramidal (`@TB1` to `@TB20`)
and octahedral (`@OH1` to `@OH30`) centres, generated: Pt and Pd with four
or three ligands, P and As with five, Co, Fe, Ru, Rh and Ir with six or
five, from a pool of monodentate ligands (halides, water, ammonia, methyl,
cyanide, pyridine, phosphine) and ethylenediamine or oxalate chelates;
every permutation number with several ligand sets, some all different,
some with repeated ligands (cis/trans, fac/mer). Then pairs of centres
joined through ethylenediamine with two kinds of ligand (`--dimers`),
whose equivalent neighbours the canonical ranking has to settle together,
and centres with two or three chelates (`--chelated`: tris-chelates are
chiral; some are pairs of centres), whose equivalent donor atoms are not
interchangeable one by one.

Part `smiles`: RDKit reads each generated SMILES and writes it in random
atom orders (renumbered atoms, non-canonical; and `doRandom`); zchem reads
every variant and writes canonical SMILES (`zchem canon`), which RDKit
reads back. Part `3d`: ligand atoms placed at ideal positions (square
planar, T-shape, trigonal bipyramid, see-saw, octahedron, square pyramid;
slightly disturbed, randomly rotated) around a centre, written by RDKit as
a Mol block with the atoms in random order; RDKit reads it (its
`assignChiralTypesFrom3D`), and so does zchem (`zchem convert --in sdf`).

The stereo is compared as a descriptor that needs no atom mapping: for
every marked centre, its symmetry class (RDKit's `CanonicalRankAtoms`
without ties broken or chirality), the shape and the permutation number
for the neighbours sorted by class, the smallest of the numbers the
centre has when equivalent neighbours (and empty places) trade places.
RDKit's canonical SMILES compares numbers in its own neighbour order,
which is not canonical when neighbours are equivalent.

Counts:

  rd_fail   RDKit rejects the generated input (skipped)
  rd_self   RDKit's reading of its own random SMILES has another
            descriptor than the molecule it wrote (checks the descriptor;
            must be 0)
  rd_order  RDKit's own canonical SMILES differ between the variants
            (informational: its canonical ranking does not look at the
            permutation numbers, and its writer takes them as they come)
  zfail     zchem rejects a variant
  self      zchem's canonical SMILES differ between the variants of one
            molecule (order dependence)
  rfail     RDKit cannot read zchem's output
  graph     RDKit's non-isomeric canonical SMILES of zchem's output
            differs from the input's
  stereo    the descriptors differ (marks lost, added or changed)

Details go to `--out` (default work/compare_nontetrahedral), one TSV per
check.

Usage:
    uv run scripts/compare_nontetrahedral.py [--parts smiles,3d]
        [--variants N] [--seed S] [--zchem PATH] [--out DIR] [--brief]
"""

from __future__ import annotations

import argparse
import itertools
import math
import random
import subprocess
import sys
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import rdchem
from rdkit.Geometry import Point3D

RDLogger.DisableLog("rdApp.*")

# RDKit's tables (Code/GraphMol/NontetrahedralStereo.cpp): the permutation
# number after swapping positions x < y, one column per pair (0,1), (0,2),
# ..., (1,2), ...
SWAP_SQUAREPLANAR = [
    (0, 0, 0, 0, 0, 0),
    (3, 1, 2, 2, 1, 3),
    (2, 3, 1, 1, 3, 2),
    (1, 2, 3, 3, 2, 1),
]
SWAP_TRIGONALBIPYRAMIDAL = [
    (0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    (9, 20, 17, 2, 2, 2, 7, 2, 6, 3),
    (11, 15, 18, 1, 1, 1, 8, 1, 5, 4),
    (10, 19, 4, 18, 4, 8, 4, 5, 4, 1),
    (12, 16, 3, 17, 3, 7, 3, 6, 3, 2),
    (13, 6, 16, 20, 7, 6, 6, 3, 2, 6),
    (14, 5, 19, 15, 8, 5, 5, 4, 1, 5),
    (8, 14, 10, 11, 5, 4, 1, 8, 8, 8),
    (7, 13, 12, 9, 6, 3, 2, 7, 7, 7),
    (1, 11, 11, 8, 15, 18, 11, 11, 14, 10),
    (3, 12, 7, 12, 16, 12, 17, 13, 12, 9),
    (2, 9, 9, 7, 20, 17, 9, 9, 13, 12),
    (4, 10, 8, 10, 19, 10, 18, 14, 10, 11),
    (5, 8, 14, 14, 14, 19, 15, 10, 11, 14),
    (6, 7, 13, 13, 13, 16, 20, 12, 9, 13),
    (20, 2, 20, 6, 9, 20, 13, 17, 20, 16),
    (19, 4, 5, 19, 10, 14, 19, 19, 18, 15),
    (18, 18, 1, 4, 18, 11, 10, 15, 19, 18),
    (17, 17, 2, 3, 17, 9, 12, 20, 16, 17),
    (16, 3, 6, 16, 12, 13, 16, 16, 17, 20),
    (15, 1, 15, 5, 11, 15, 14, 18, 15, 19),
]
SWAP_OCTAHEDRAL = [
    (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    (17, 16, 30, 21, 2, 14, 2, 10, 25, 8, 2, 22, 4, 7, 3),
    (7, 3, 25, 22, 1, 4, 1, 8, 30, 10, 1, 21, 14, 17, 16),
    (18, 2, 29, 16, 22, 15, 16, 26, 11, 9, 21, 16, 6, 5, 1),
    (15, 18, 19, 28, 14, 2, 8, 14, 27, 14, 10, 24, 1, 6, 5),
    (14, 17, 20, 15, 27, 16, 9, 28, 15, 15, 23, 11, 7, 3, 4),
    (16, 14, 18, 26, 24, 17, 29, 18, 13, 19, 12, 18, 3, 4, 7),
    (2, 15, 17, 23, 25, 18, 30, 12, 17, 20, 17, 13, 5, 1, 6),
    (23, 26, 11, 12, 10, 10, 4, 2, 29, 1, 14, 20, 10, 13, 9),
    (24, 25, 10, 11, 13, 11, 5, 30, 16, 3, 19, 15, 12, 11, 8),
    (20, 29, 9, 13, 8, 8, 14, 1, 26, 2, 4, 23, 8, 12, 11),
    (19, 30, 8, 9, 12, 9, 15, 25, 3, 16, 24, 5, 13, 9, 10),
    (22, 27, 13, 8, 11, 13, 28, 7, 18, 21, 6, 17, 9, 10, 13),
    (21, 28, 12, 10, 9, 12, 27, 17, 6, 22, 18, 7, 11, 8, 12),
    (5, 6, 24, 27, 4, 1, 10, 4, 28, 4, 8, 19, 2, 18, 15),
    (4, 7, 23, 5, 28, 3, 11, 27, 5, 5, 20, 9, 17, 16, 14),
    (6, 1, 26, 3, 21, 5, 3, 29, 9, 11, 22, 3, 18, 15, 2),
    (1, 5, 7, 20, 30, 6, 25, 13, 7, 23, 7, 12, 15, 2, 18),
    (3, 4, 6, 29, 19, 7, 26, 6, 12, 24, 13, 6, 16, 14, 17),
    (11, 24, 4, 30, 18, 25, 23, 24, 22, 6, 9, 14, 21, 24, 20),
    (10, 23, 5, 17, 29, 26, 24, 21, 23, 7, 15, 8, 23, 22, 19),
    (13, 22, 28, 1, 16, 27, 22, 20, 24, 12, 3, 2, 19, 23, 22),
    (12, 21, 27, 2, 3, 28, 21, 23, 19, 13, 16, 1, 24, 20, 21),
    (8, 20, 15, 7, 26, 29, 19, 22, 20, 17, 5, 10, 20, 21, 24),
    (9, 19, 14, 25, 6, 30, 20, 19, 21, 18, 11, 4, 22, 19, 23),
    (30, 9, 2, 24, 7, 19, 17, 11, 1, 29, 30, 28, 27, 30, 26),
    (29, 8, 16, 6, 23, 20, 18, 3, 10, 30, 27, 29, 29, 28, 25),
    (28, 12, 22, 14, 5, 21, 13, 15, 4, 28, 26, 30, 25, 29, 28),
    (27, 13, 21, 4, 15, 22, 12, 5, 14, 27, 29, 25, 30, 26, 27),
    (26, 10, 3, 18, 20, 23, 6, 16, 8, 25, 28, 26, 26, 27, 30),
    (25, 11, 1, 19, 17, 24, 7, 9, 2, 26, 25, 27, 28, 25, 29),
]

CT = rdchem.ChiralType
SHAPES = {
    CT.CHI_SQUAREPLANAR: ("SP", 4, SWAP_SQUAREPLANAR),
    CT.CHI_TRIGONALBIPYRAMIDAL: ("TB", 5, SWAP_TRIGONALBIPYRAMIDAL),
    CT.CHI_OCTAHEDRAL: ("OH", 6, SWAP_OCTAHEDRAL),
}
MAX = {"SP": (4, 3), "TB": (5, 20), "OH": (6, 30)}


def swap(table: list, n: int, perm: int, x: int, y: int) -> int:
    if x == y:
        return perm
    lo, hi = min(x, y), max(x, y)
    col = sum(n - 1 - k for k in range(lo)) + hi - lo - 1
    return table[perm][col]


def reorder(table: list, n: int, perm: int, src: list, dst: list) -> int:
    """`perm` for the positions in `src` order, re-expressed for `dst`
    (RDKit's `getChiralPermutation`)."""
    cur = list(src)
    for i in range(len(dst) - 1):
        if cur[i] == dst[i]:
            continue
        j = cur.index(dst[i], i + 1)
        perm = swap(table, n, perm, i, j)
        cur[i], cur[j] = cur[j], cur[i]
    return perm


def min_over_ties(table: list, n: int, perm: int, keys: list) -> int:
    seen = {perm}
    todo = [perm]
    while todo:
        p = todo.pop()
        for x, y in itertools.combinations(range(len(keys)), 2):
            if keys[x] == keys[y]:
                q = swap(table, n, p, x, y)
                if q not in seen:
                    seen.add(q)
                    todo.append(q)
    return min(seen)


MAX_AUTOMORPHISMS = 200000


def descriptor(mol: Chem.Mol) -> tuple:
    """Non-tetrahedral marks of `mol`, independent of atom order: the
    smallest, over the automorphisms of the constitution, of the list of
    (rank, shape, permutation number for the neighbours in rank order) of
    the marked centres, ranks being RDKit's canonical ranks without
    chirality (empty places trade places freely). Equal for two molecules
    iff they have the same non-tetrahedral configuration. With more than
    `MAX_AUTOMORPHISMS` automorphisms, a weaker form: equivalent neighbours
    trade places freely, as if every two of them could."""
    marked = [a for a in mol.GetAtoms() if a.GetChiralTag() in SHAPES]
    if not marked:
        return ()
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=True, includeChirality=False))
    plain = Chem.Mol(mol)
    for a in plain.GetAtoms():
        a.SetChiralTag(CT.CHI_UNSPECIFIED)
    params = Chem.SubstructMatchParameters()
    params.useChirality = False
    params.uniquify = False
    params.maxMatches = MAX_AUTOMORPHISMS
    autos = plain.GetSubstructMatches(plain, params)
    weak = len(autos) >= MAX_AUTOMORPHISMS
    if weak:
        ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False, includeChirality=False))
        autos = [tuple(range(mol.GetNumAtoms()))]
    best = None
    for auto in autos:
        # Atom i plays the part of atom auto[i]: it takes that atom's rank.
        rank = [ranks[auto[i]] for i in range(mol.GetNumAtoms())]
        out = []
        for atom in marked:
            name, n, table = SHAPES[atom.GetChiralTag()]
            idx = atom.GetIdx()
            perm = atom.GetUnsignedProp("_chiralPermutation") if atom.HasProp("_chiralPermutation") else 0
            keys = [rank[b.GetOtherAtomIdx(idx)] for b in atom.GetBonds()]
            if perm == 0 or len(keys) > n:
                out.append((rank[idx], name, 0))
                continue
            keys += [-1] * (n - len(keys))
            target = sorted(keys)
            p = reorder(table, n, perm, keys, target)
            out.append((rank[idx], name, min_over_ties(table, n, p, target)))
        key = tuple(sorted(out))
        if best is None or key < best:
            best = key
    return (("weak",) if weak else ()) + best


# Monodentate ligands as written after the centre (a branch or the last
# neighbour), and chelates as two ends that close rings on the centre.
LIGANDS = ["F", "Cl", "Br", "I", "[OH2]", "[NH3]", "C", "C#N", "<-n1ccccc1", "P(C)(C)C", "O", "S"]
CHELATES = ["NCCN", "OC(=O)C(=O)O"]
CENTRES = {
    "SP": ["Pt", "Pd"],
    "TB": ["P", "As"],
    "OH": ["Co", "Fe", "Ru", "Rh", "Ir"],
}
TB_LIGANDS = ["F", "Cl", "Br", "I", "C", "O", "N", "CC", "OC"]


def ligand_sets(shape: str, rng: random.Random, count: int) -> list[tuple[list[str], list[str]]]:
    """Ligand lists (monodentate, chelates) for a centre: all different,
    repeated ligands, and for octahedral centres chelates."""
    n, _ = MAX[shape]
    pool = TB_LIGANDS if shape == "TB" else LIGANDS
    sets: list[tuple[list[str], list[str]]] = []
    for k in range(count):
        size = n if k % 4 else n - 1  # some with an empty place
        if shape == "TB":
            size = n
        kind = k % 3
        if kind == 0:
            ligs = rng.sample(pool, size)
        elif kind == 1:
            a, b = rng.sample(pool, 2)
            split = rng.randint(1, size - 1)
            ligs = [a] * split + [b] * (size - split)
        else:
            a, b, c = rng.sample(pool, 3)
            ligs = [rng.choice((a, b, c)) for _ in range(size)]
        chel: list[str] = []
        if shape != "TB" and size >= 4 and rng.random() < 0.35:
            chel = [rng.choice(CHELATES)]
            ligs = ligs[: size - 2]
        rng.shuffle(ligs)
        sets.append((ligs, chel))
    return sets


def build_smiles(metal: str, shape: str, perm: int, ligs: list[str], chel: list[str], lead: bool) -> str:
    """The centre with its ligands; `lead` writes the first monodentate
    ligand before the centre."""
    mark = f"[{metal}@{shape}{perm}]"
    rest = list(ligs)
    head = ""
    if lead and rest:
        first = rest.pop(0)
        if first.startswith("<-"):
            head = "c1ccc[n](c1)->"
        elif first == "C#N":
            head = "N#C"
        elif first == "P(C)(C)C":
            head = "CP(C)C"
        else:
            head = first
    digits = ""
    tails = []
    ring = 1
    for c in chel:
        # The two donor atoms close rings 8 and 9 (away from pyridine's 1).
        digits += f"%{80 + ring}%{81 + ring}"
        if c == "NCCN":
            tails.append(f"N%{80 + ring}CCN%{81 + ring}")
        else:
            tails.append(f"O%{80 + ring}C(=O)C(=O)O%{81 + ring}")
        ring += 2
    body = mark + digits + "".join(f"({x})" for x in rest[:-1]) + (rest[-1] if rest else "")
    return ".".join([head + body, *tails])


def generate(rng: random.Random, per_perm: int) -> list[str]:
    out = []
    for shape, (_, max_perm) in MAX.items():
        for perm in range(1, max_perm + 1):
            for ligs, chel in ligand_sets(shape, rng, per_perm):
                metal = rng.choice(CENTRES[shape])
                out.append(build_smiles(metal, shape, perm, ligs, chel, rng.random() < 0.5))
    return out


def generate_dimers(rng: random.Random, count: int) -> list[str]:
    """Two centres of one shape joined through ethylenediamine (one N on
    each), with few kinds of ligand: equivalent neighbours on both centres,
    which the canonical search has to settle together."""
    out = []
    for k in range(count):
        shape = ("SP", "OH", "TB")[k % 3]
        n, max_perm = MAX[shape]
        pool = TB_LIGANDS if shape == "TB" else ["F", "Cl", "Br", "[NH3]", "[OH2]"]
        a, b = rng.sample(pool, 2)
        metal = rng.choice(CENTRES[shape])
        sides = []
        for _ in range(2):
            ligs = [rng.choice((a, a, b)) for _ in range(n - 1)]
            mark = f"[{metal}@{shape}{rng.randint(1, max_perm)}]"
            sides.append((mark, ligs))
        (m1, l1), (m2, l2) = sides
        out.append(
            f"{l1[0]}{m1}"
            + "".join(f"({x})" for x in l1[1:])
            + f"NCCN{m2}"
            + "".join(f"({x})" for x in l2[:-1])
            + l2[-1]
        )
    return out


CHELATE_BODIES = ["N{0}CCN{1}", "O{0}C(=O)C(=O)O{1}", "N{0}CC(=O)O{1}", "N{0}CCCN{1}"]


def chelated_centre(
    rng: random.Random, shape: str, n_chel: int, ring: int, other: str | None
) -> tuple[str, list[str], int]:
    """A centre with `n_chel` chelates closing rings from number `ring` on,
    monodentate ligands in the other places and, if given, `other` as the
    last neighbour. Returns the text, the chelate bodies and the next free
    ring number."""
    n, max_perm = MAX[shape]
    metal = rng.choice(CENTRES[shape])
    body = rng.choice(CHELATE_BODIES) if rng.random() < 0.5 else CHELATE_BODIES[0]
    digits, tails = "", []
    for _ in range(n_chel):
        b = body if rng.random() < 0.7 else rng.choice(CHELATE_BODIES)
        digits += f"%{ring}%{ring + 1}"
        tails.append(b.format(f"%{ring}", f"%{ring + 1}"))
        ring += 2
    free = n - 2 * n_chel - (1 if other is not None else 0)
    ligs = [rng.choice(("Cl", "Cl", "F", "[NH3]")) for _ in range(free)]
    text = f"[{metal}@{shape}{rng.randint(1, max_perm)}]{digits}" + "".join(f"({x})" for x in ligs)
    if other is not None:
        text += other
    return text, tails, ring


def generate_chelated(rng: random.Random, count: int) -> list[str]:
    """Octahedral centres with two or three chelates (tris-chelates are
    chiral: the two ends of a chelate are equivalent, but not to the ends
    of another), some of them pairs of centres; and square planar centres
    with one or two chelates."""
    out = []
    for k in range(count):
        kind = k % 4
        shape = "SP" if kind == 3 else "OH"
        n_chel = rng.choice((1, 2)) if shape == "SP" else rng.choice((2, 3))
        if kind == 2:
            second, tails2, ring = chelated_centre(rng, shape, n_chel, 30, None)
            first, tails1, _ = chelated_centre(rng, shape, n_chel, ring, "NCCN" + second)
            out.append(".".join([first, *tails1, *tails2]))
        else:
            text, tails, _ = chelated_centre(rng, shape, n_chel, 30, None)
            out.append(".".join([text, *tails]))
    return out


def run(cmd: list[str], stdin: str) -> subprocess.CompletedProcess[str]:
    proc = subprocess.run(cmd, input=stdin, capture_output=True, text=True, check=False)
    if proc.returncode not in (0, 2):
        sys.exit(f"{' '.join(cmd)} failed ({proc.returncode}):\n{proc.stderr[-2000:]}")
    return proc


def parse_named(stdout: str, n: int) -> list[str | None]:
    out: list[str | None] = [None] * n
    for line in stdout.splitlines():
        smi, _, name = line.rpartition("\t")
        if smi and name.isdigit():
            out[int(name)] = smi
    return out


def random_variants(mol: Chem.Mol, rng: random.Random, count: int) -> list[str]:
    out = []
    for k in range(count):
        order = list(range(mol.GetNumAtoms()))
        rng.shuffle(order)
        shuffled = Chem.RenumberAtoms(mol, order)
        if k % 2:
            out.append(Chem.MolToSmiles(shuffled, canonical=False))
        else:
            out.append(Chem.MolToSmiles(shuffled, doRandom=True, canonical=False))
    return out


class Report:
    def __init__(self, out: Path, part: str) -> None:
        self.out = out
        self.part = part
        self.counts: Counter[str] = Counter()
        self.rows: dict[str, list[str]] = {}

    def fail(self, check: str, row: str) -> None:
        self.counts[check] += 1
        self.rows.setdefault(check, []).append(row)

    def finish(self, n: int, brief: bool) -> None:
        checks = ("rd_fail", "rd_self", "rd_order", "zfail", "self", "rfail", "graph", "stereo")
        print(f"{self.part}: {n} molecules  " + "  ".join(f"{c} {self.counts[c]}" for c in checks))
        self.out.mkdir(parents=True, exist_ok=True)
        for check, rows in self.rows.items():
            (self.out / f"{self.part}.{check}.tsv").write_text("".join(r + "\n" for r in rows))
            if not brief:
                for r in rows[:5]:
                    print(f"  {check}: {r}")


def judge(rep: Report, label: str, ref: Chem.Mol, outputs: list[str | None]) -> None:
    """Compares zchem's outputs for the variants of one molecule with the
    RDKit molecule `ref`."""
    if any(o is None for o in outputs):
        rep.fail("zfail", label)
        return
    if len(set(outputs)) > 1:
        rep.fail("self", f"{label}\t" + "\t".join(sorted(set(outputs))))
    back = Chem.MolFromSmiles(outputs[0])
    if back is None:
        rep.fail("rfail", f"{label}\t{outputs[0]}")
        return
    if Chem.MolToSmiles(back, isomericSmiles=False) != Chem.MolToSmiles(ref, isomericSmiles=False):
        rep.fail("graph", f"{label}\t{outputs[0]}")
        return
    want = descriptor(ref)
    got = descriptor(back)
    if want != got:
        rep.fail("stereo", f"{label}\t{outputs[0]}\t{want}\t{got}")


def part_smiles(args: argparse.Namespace, rng: random.Random) -> None:
    rep = Report(Path(args.out), "smiles")
    inputs = generate(rng, args.per_perm) + generate_dimers(rng, args.dimers) + generate_chelated(rng, args.chelated)
    mols = []
    for smi in inputs:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            rep.fail("rd_fail", smi)
            continue
        mols.append((smi, m))
    lines: list[str] = []
    spans = []
    for smi, m in mols:
        variants = random_variants(m, rng, args.variants)
        want = descriptor(m)
        rd_canon = set()
        for v in variants:
            back = Chem.MolFromSmiles(v)
            if back is None or descriptor(back) != want:
                rep.fail("rd_self", f"{smi}\t{v}")
            elif back is not None:
                rd_canon.add(Chem.MolToSmiles(back))
        if len(rd_canon) > 1:
            rep.fail("rd_order", f"{smi}\t" + "\t".join(sorted(rd_canon)))
        spans.append((len(lines), len(variants)))
        lines.extend(variants)
    proc = run([args.zchem, "canon"], "".join(f"{s}\t{i}\n" for i, s in enumerate(lines)))
    outputs = parse_named(proc.stdout, len(lines))
    for (smi, m), (start, count) in zip(mols, spans, strict=True):
        judge(rep, smi, m, outputs[start : start + count])
    rep.finish(len(inputs), args.brief)


# Ideal directions per geometry; the first entries of the octahedron and
# trigonal bipyramid leave out positions for the shapes with one fewer.
GEOMETRIES = {
    "square planar": [(1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0)],
    "T-shape": [(1, 0, 0), (0, 1, 0), (-1, 0, 0)],
    "trigonal bipyramid": [
        (0, 0, 1),
        (0, 0, -1),
        (1, 0, 0),
        (-0.5, math.sqrt(3) / 2, 0),
        (-0.5, -math.sqrt(3) / 2, 0),
    ],
    "see-saw": [(0, 0, 1), (0, 0, -1), (1, 0, 0), (-0.5, math.sqrt(3) / 2, 0)],
    "octahedron": [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)],
    "square pyramid": [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1)],
}
GEOMETRY_CENTRES = {
    "square planar": ["Pt", "Pd"],
    "T-shape": ["Pt", "I"],
    "trigonal bipyramid": ["P", "As", "Fe"],
    "see-saw": ["S", "Se", "Te"],
    "octahedron": ["Co", "Fe", "Ru", "S"],
    "square pyramid": ["Co", "Ru"],
}
LIGAND_ATOMS = ["F", "Cl", "Br", "I", "O", "N", "S"]


def rotation(rng: random.Random) -> list[list[float]]:
    q = [rng.gauss(0, 1) for _ in range(4)]
    s = math.sqrt(sum(x * x for x in q))
    w, x, y, z = (v / s for v in q)
    return [
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
    ]


def molblock_3d(geometry: str, rng: random.Random) -> str | None:
    dirs = GEOMETRIES[geometry]
    centre = rng.choice(GEOMETRY_CENTRES[geometry])
    kind = rng.randrange(3)
    if kind == 0:
        ligs = [rng.choice(LIGAND_ATOMS) for _ in dirs]
    elif kind == 1:
        a, b = rng.sample(LIGAND_ATOMS, 2)
        ligs = [rng.choice((a, b)) for _ in dirs]
    else:
        ligs = rng.sample(LIGAND_ATOMS * 2, len(dirs))
    rot = rotation(rng)
    atoms = [(centre, (0.0, 0.0, 0.0))]
    for sym, d in zip(ligs, dirs, strict=True):
        v = [c * 2.0 + rng.uniform(-0.08, 0.08) for c in d]
        atoms.append((sym, tuple(sum(rot[i][j] * v[j] for j in range(3)) for i in range(3))))
    order = list(range(len(atoms)))
    rng.shuffle(order)
    mol = Chem.RWMol()
    pos = {}
    for k in order:
        pos[k] = mol.AddAtom(Chem.Atom(atoms[k][0]))
    for k in range(1, len(atoms)):
        mol.AddBond(pos[0], pos[k], Chem.BondType.SINGLE)
    conf = Chem.Conformer(len(atoms))
    conf.Set3D(True)
    for k, (_, p) in enumerate(atoms):
        conf.SetAtomPosition(pos[k], Point3D(*p))
    mol.AddConformer(conf, assignId=True)
    m = mol.GetMol()
    m.UpdatePropertyCache(strict=False)
    return Chem.MolToMolBlock(m, includeStereo=False, kekulize=False)


def part_3d(args: argparse.Namespace, rng: random.Random) -> None:
    rep = Report(Path(args.out), "3d")
    blocks = []
    for geometry in GEOMETRIES:
        for _ in range(args.per_geometry):
            block = molblock_3d(geometry, rng)
            if block is not None:
                blocks.append((geometry, block))
    refs = []
    for geometry, block in blocks:
        m = Chem.MolFromMolBlock(block)
        if m is None:
            rep.fail("rd_fail", geometry)
            refs.append(None)
            continue
        refs.append(m)
    # The record number is the title line, which zchem writes as the name.
    sdf = "".join(f"{i}\n{block.split(chr(10), 1)[1].rstrip()}\n$$$$\n" for i, (_, block) in enumerate(blocks))
    proc = run([args.zchem, "convert", "--in", "sdf", "--out", "smi"], sdf)
    outputs = parse_named(proc.stdout, len(blocks))
    for (geometry, _block), ref, out in zip(blocks, refs, outputs, strict=True):
        if ref is None:
            continue
        label = f"{geometry}\t{Chem.MolToSmiles(ref)}"
        judge(rep, label, ref, [out])
    rep.finish(len(blocks), args.brief)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--parts", default="smiles,3d")
    ap.add_argument("--per-perm", type=int, default=12, help="ligand sets per shape and permutation number")
    ap.add_argument("--dimers", type=int, default=300, help="molecules with two centres")
    ap.add_argument("--chelated", type=int, default=400, help="centres with several chelates")
    ap.add_argument("--per-geometry", type=int, default=300, help="3D centres per geometry")
    ap.add_argument("--variants", type=int, default=4, help="random atom orders per molecule")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", default="work/compare_nontetrahedral")
    ap.add_argument("--brief", action="store_true")
    args = ap.parse_args()
    rng = random.Random(args.seed)
    parts = args.parts.split(",")
    if "smiles" in parts:
        part_smiles(args, rng)
    if "3d" in parts:
        part_3d(args, rng)


if __name__ == "__main__":
    main()
