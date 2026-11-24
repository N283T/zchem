#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential and self-consistency tests of zchem's extended stereo.

Part `allene`: generated allenes and longer cumulenes with an even number
of double bonds, each with both marks. Every molecule is written in several
layouts (which terminal first, substituents before or after their terminal,
hydrogens implicit or as atoms); the `@`/`@@` of each layout is derived here
from the OpenSMILES reading (the four substituents of the terminals in the
order they appear, an implicit hydrogen at the place of its terminal), not
by zchem. Checks:

  rdkit     zchem's canonical SMILES read by RDKit equals RDKit's canonical
            SMILES of the input (RDKit keeps no allene stereo, so this
            checks the graph)
  real      zchem keeps the mark exactly when both terminals have two
            different substituents (and the ring cases listed below)
  layout    every layout of one configuration gives the same canonical
            SMILES, the other configuration a different one (when real)
  shuffle   zchem's canonical SMILES of its own randomized output equals
            the canonical SMILES
  geometry  `zchem embed`: the chiral volume of the four substituents, in
            the order of the input, has the sign RDKit's reading of a
            tetrahedral `@` gives that order; RDKit's InChI of the 3D
            structure has an allene layer exactly for the real ones, and the
            two configurations get different InChIs
  molfile   zchem's 2D Molfile (wedges) and its 3D Molfile read back by
            zchem give the canonical SMILES again

Every failure is printed; the summary line counts them.
"""

from __future__ import annotations

import argparse
import itertools
import random
import re
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")


def run(zchem: str, args: list[str], text: str) -> list[str]:
    p = subprocess.run([zchem, *args], input=text, capture_output=True, text=True)
    return p.stdout.splitlines()


# --- allenes ---------------------------------------------------------------

SUBSTITUENTS = ["C", "F", "Cl", "Br", "O", "N", "CC", "C(=O)O", "c1ccccc1", "OC", "C#N"]


@dataclass
class Allene:
    """Two terminals with two substituents each (None: hydrogen), joined by
    `2 * half` cumulated double bonds."""

    ends: tuple[tuple[str | None, str | None], tuple[str | None, str | None]]
    half: int

    def real(self) -> bool:
        return all(a != b for a, b in self.ends)


def tetra_parity(order: list[int]) -> int:
    """Parity of a permutation given as a list."""
    inv = sum(
        1
        for i in range(len(order))
        for j in range(i + 1, len(order))
        if order[i] > order[j]
    )
    return inv % 2


def layout(
    al: Allene,
    config: int,
    first: int,
    swap: tuple[bool, bool],
    lead: bool,
    explicit_h: bool,
) -> tuple[str, list[int]]:
    """SMILES of `al` with the terminal `first` written first. `config` 0 or
    1 is the configuration relative to the reference order (end0 sub0, end0
    sub1, end1 sub0, end1 sub1): 0 means `@` for that order. `swap` reverses
    the written order of each terminal's substituents; `lead` writes the
    first terminal's first substituent before the terminal. Returns the
    SMILES and, for each reference, its position in the string (atom
    index)."""
    order = [first, 1 - first]
    tokens: list[str] = []
    # reference k -> atom index in the string
    position: dict[int, int] = {}
    atom_count = 0

    def sub_atoms(s: str) -> int:
        return Chem.MolFromSmiles(s).GetNumAtoms() if s else 0

    def put_sub(ref: int, s: str | None, term_index: int) -> None:
        nonlocal atom_count
        if s is None:
            if explicit_h:
                position[ref] = atom_count
                tokens.append("([H])")
                atom_count += 1
            else:
                position[ref] = term_index
            return
        position[ref] = atom_count
        tokens.append(f"({s})")
        atom_count += sub_atoms(s)

    for side, e in enumerate(order):
        subs = list(al.ends[e])
        refs = [2 * e, 2 * e + 1]
        if swap[side]:
            subs.reverse()
            refs.reverse()
        if side == 0:
            # Optionally one substituent before the terminal.
            if lead:
                # One single-atom substituent written before the terminal.
                s0 = subs[0]
                if s0 is None or Chem.MolFromSmiles(s0).GetNumAtoms() != 1:
                    return "", []
                position[refs[0]] = atom_count
                tokens.append(s0)
                atom_count += 1
                term = atom_count
                tokens.append("C")
                atom_count += 1
                put_sub(refs[1], subs[1], term)
            else:
                term = atom_count
                tokens.append("C")
                atom_count += 1
                for r, s in zip(refs, subs):
                    put_sub(r, s, term)
            for k in range(2 * al.half - 1):
                tokens.append("=")
                if k == al.half - 1:
                    center_token = len(tokens)
                    tokens.append("[C@]")
                else:
                    tokens.append("C")
                atom_count += 1
            tokens.append("=")
        else:
            term = atom_count
            tokens.append("C")
            atom_count += 1
            for r, s in zip(refs, subs):
                put_sub(r, s, term)
    # Branch parentheses on the last substituent of the last terminal are
    # fine in SMILES. Mark: `@` iff config matches the appearance parity.
    appearance = [position[k] for k in range(4)]
    odd = tetra_parity(appearance)
    mark = "@" if (config ^ odd) == 0 else "@@"
    tokens[center_token] = f"[C{mark}]"
    smi = "".join(tokens)
    # Drop `()` produced around a hydrogen that is not there.
    return smi, appearance


def allene_cases(rng: random.Random, n: int) -> list[Allene]:
    cases: list[Allene] = []
    pool = SUBSTITUENTS + [None]
    for _ in range(n):
        ends = []
        for _e in range(2):
            a = rng.choice(pool)
            b = rng.choice(SUBSTITUENTS if a is None else pool)
            ends.append((a, b))
        cases.append(Allene(ends=(ends[0], ends[1]), half=rng.choice([1, 1, 1, 2])))
    # Symmetric and degenerate ones.
    cases.append(Allene(ends=(("C", None), ("C", None)), half=1))
    cases.append(Allene(ends=(("C", "C"), ("F", None)), half=1))
    cases.append(Allene(ends=(("F", "Cl"), ("Br", "Br")), half=2))
    return cases


# Ring cases: (SMILES with marks, whether zchem must keep a mark on the
# allene centre (atom index), allene centre index).
RING_CASES = [
    # cyclonona-1,2-diene: chiral.
    ("C1CCCCCC=[C@]=C1", True, 7),
    ("C1CCCCCC=[C@@]=C1", True, 7),
    # cyclohexa-1,2-diene is too small for a twisted chain.
    ("C1CCC=[C@]=C1", False, 4),
    # 3-methylcyclobutylidene: axial only together with the ring centre.
    ("CC=[C@]=C1CC(C)C1", False, 2),
    ("CC=[C@]=C1C[C@H](C)C1", True, 2),
    ("CC=[C@]=C1C[C@@H](C)C1", True, 2),
]


def check_allenes(
    zchem: str, rng: random.Random, n: int, out: list[str], counts: dict[str, int]
) -> None:
    lines = []  # (key, config, layout index, smiles)
    for ci, al in enumerate(allene_cases(rng, n)):
        for config in (0, 1):
            seen = 0
            for first, sw0, sw1, lead, eh in itertools.product(
                (0, 1), (False, True), (False, True), (False, True), (False, True)
            ):
                smi, _ = layout(al, config, first, (sw0, sw1), lead, eh)
                if not smi:
                    continue
                lines.append(((ci, config), seen, smi, al))
                seen += 1
    text = "".join(f"{s}\n" for _, _, s, _ in lines)
    canon = run(zchem, ["canon"], text)
    assert len(canon) == len(lines), (len(canon), len(lines))
    by_key: dict[tuple[int, int], set[str]] = {}
    for (key, _, smi, al), zc in zip(lines, canon):
        counts["allene_inputs"] += 1
        by_key.setdefault(key, set()).add(zc)
        rd_in = Chem.MolFromSmiles(smi)
        rd_out = Chem.MolFromSmiles(zc)
        if (
            rd_in is None
            or rd_out is None
            or Chem.MolToSmiles(rd_in) != Chem.MolToSmiles(rd_out)
        ):
            counts["rdkit"] += 1
            out.append(f"rdkit\t{smi}\t{zc}")
        kept = "@" in zc
        if kept != al.real():
            counts["real"] += 1
            out.append(f"real\t{smi}\t{zc}\texpected {al.real()}")
    for (ci, config), outs in by_key.items():
        if len(outs) != 1:
            counts["layout"] += 1
            out.append(f"layout\tcase {ci} config {config}\t{sorted(outs)}")
    for ci in {k[0] for k in by_key}:
        a, b = by_key.get((ci, 0), set()), by_key.get((ci, 1), set())
        real = lines[[k for k, *_ in lines].index((ci, 0))][3].real()
        if real and a & b:
            counts["layout"] += 1
            out.append(f"layout\tcase {ci}: configurations not distinct {sorted(a)}")

    # Ring cases.
    ring_out = run(zchem, ["canon"], "".join(f"{s}\n" for s, _, _ in RING_CASES))
    for (smi, keep, _), zc in zip(RING_CASES, ring_out):
        counts["allene_inputs"] += 1
        # The mark on the allene centre is the `=[C@` of the output.
        kept = re.search(r"\[C@@?\]", zc) is not None
        if kept != keep:
            counts["real"] += 1
            out.append(f"real\t{smi}\t{zc}\texpected {keep}")

    # Shuffled output read back.
    uniq = sorted({zc for zc in canon} | {zc for zc in ring_out})
    for seed in (1, 2, 3):
        shuffled = run(
            zchem, ["canon", "--shuffle", str(seed)], "".join(f"{s}\n" for s in uniq)
        )
        again = run(zchem, ["canon"], "".join(f"{s}\n" for s in shuffled))
        for a, s, b in zip(uniq, shuffled, again):
            if a != b:
                counts["shuffle"] += 1
                out.append(f"shuffle\t{a}\t{s}\t{b}")

    check_allene_geometry(zchem, lines, out, counts)
    check_allene_molfile(zchem, uniq, out, counts)


def rdkit_tetrahedral_sign() -> float:
    """Sign of det[p1-p0, p2-p0, p3-p0] for the neighbours of `[C@]` in
    written order, from an RDKit embedding."""
    m = Chem.AddHs(Chem.MolFromSmiles("F[C@](Cl)(Br)I"))
    AllChem.EmbedMolecule(m, randomSeed=7)
    conf = m.GetConformer()
    p = [conf.GetAtomPosition(i) for i in (0, 2, 3, 4)]
    return signed_volume(p)


def signed_volume(p) -> float:
    a = [p[1][k] - p[0][k] for k in range(3)]
    b = [p[2][k] - p[0][k] for k in range(3)]
    c = [p[3][k] - p[0][k] for k in range(3)]
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def allene_refs_in_appearance(mol: Chem.Mol, center: int, n_written: int) -> list[int] | None:
    """The four substituents of the terminals of the cumulene through
    `center`, in the order the input SMILES lists them: by atom index, a
    hydrogen added after the `n_written` atoms of the input at the place of
    its terminal."""
    ends = []
    for nb in mol.GetAtomWithIdx(center).GetNeighbors():
        prev, cur = center, nb.GetIdx()
        while True:
            a = mol.GetAtomWithIdx(cur)
            dbl = [b for b in a.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE]
            if a.GetDegree() == 2 and len(dbl) == 2:
                nxt = [x.GetIdx() for x in a.GetNeighbors() if x.GetIdx() != prev][0]
                prev, cur = cur, nxt
                continue
            break
        ends.append((cur, prev))
    keyed = []
    for end, chain in ends:
        for x in mol.GetAtomWithIdx(end).GetNeighbors():
            if x.GetIdx() != chain:
                keyed.append((x.GetIdx() if x.GetIdx() < n_written else end, x.GetIdx()))
    if len(keyed) != 4:
        return None
    return [i for _, i in sorted(keyed)]


def check_allene_geometry(
    zchem: str, lines, out: list[str], counts: dict[str, int]
) -> None:
    sign_ccw = rdkit_tetrahedral_sign()
    # One layout per configuration, with implicit hydrogens: zchem keeps the
    # atoms of the input in their order and adds the hydrogens after them.
    picked = {}
    for key, li, smi, al in lines:
        if "[H]" not in smi and key not in picked:
            picked[key] = (smi, al)
    keys = sorted(picked)
    text = "".join(f"{picked[k][0]} {k[0]}_{k[1]}\n" for k in keys)
    with tempfile.TemporaryDirectory() as tmp:
        sdf = Path(tmp) / "e.sdf"
        p = subprocess.run([zchem, "embed"], input=text, capture_output=True, text=True)
        sdf.write_text(p.stdout)
        mols = {
            m.GetProp("_Name"): m
            for m in Chem.SDMolSupplier(str(sdf), removeHs=False)
            if m is not None
        }
    inchis: dict[tuple[int, int], str] = {}
    for k in keys:
        smi, al = picked[k]
        m = mols.get(f"{k[0]}_{k[1]}")
        counts["geometry_checked"] += 1
        if m is None:
            counts["geometry"] += 1
            out.append(f"geometry\t{smi}\tno conformer")
            continue
        inchi = Chem.MolToInchi(m)
        inchis[k] = inchi
        has_layer = "/t" in inchi
        # InChI has stereo for allenes, not for longer even cumulenes.
        if al.half == 1 and has_layer != al.real():
            counts["geometry"] += 1
            out.append(f"geometry\t{smi}\t{inchi}\tlayer expected {al.real()}")
        if not al.real():
            continue
        # The input SMILES lists atoms in the same order as the embedded
        # molecule (hydrogens of the input are atoms there too).
        raw = Chem.MolFromSmiles(smi, sanitize=False)
        center = [
            a.GetIdx()
            for a in raw.GetAtoms()
            if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
        ][0]
        is_ccw = "[C@]" in smi
        refs = allene_refs_in_appearance(m, center, raw.GetNumAtoms())
        if refs is None:
            counts["geometry"] += 1
            out.append(f"geometry\t{smi}\tno references")
            continue
        conf = m.GetConformer()
        vol = signed_volume([conf.GetAtomPosition(i) for i in refs])
        if (vol * sign_ccw > 0) != is_ccw:
            counts["geometry"] += 1
            out.append(f"geometry\t{smi}\tvolume {vol:.2f} disagrees with the mark")
    for (ci, config), inchi in inchis.items():
        if (
            config == 0
            and (ci, 1) in inchis
            and "/t" in inchi
            and inchis[(ci, 1)] == inchi
        ):
            counts["geometry"] += 1
            out.append(f"geometry\tcase {ci}: both configurations give {inchi}")


def check_allene_molfile(zchem: str, smiles: list[str], out: list[str], counts: dict[str, int]) -> None:
    text = "".join(f"{s} m{i}\n" for i, s in enumerate(smiles))
    with tempfile.TemporaryDirectory() as tmp:
        for kind in ("2d", "3d"):
            sdf = Path(tmp) / f"{kind}.sdf"
            cmd = [zchem, "convert", "--out", "sdf"] if kind == "2d" else [zchem, "embed"]
            p = subprocess.run(cmd, input=text, capture_output=True, text=True)
            sdf.write_text(p.stdout)
            back = {}
            for line in run(zchem, ["convert", "--in", "sdf", str(sdf)], ""):
                smi, _, name = line.partition("\t")
                back[name.strip()] = smi
            for i, s in enumerate(smiles):
                # A 3D structure shows a configuration whether or not the
                # input had one.
                if kind == "3d" and "@" not in s:
                    continue
                counts["molfile_checked"] += 1
                b = back.get(f"m{i}")
                if b is None:
                    counts["molfile"] += 1
                    out.append(f"molfile\t{kind}\t{s}\tno record")
                elif s != b:
                    counts["molfile"] += 1
                    out.append(f"molfile\t{kind}\t{s}\t{b}")


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--allenes", type=int, default=200, help="generated allenes")
    ap.add_argument("--parts", default="allene", help="comma-separated: allene")
    args = ap.parse_args()
    rng = random.Random(args.seed)
    counts: dict[str, int] = {
        k: 0
        for k in (
            "allene_inputs",
            "rdkit",
            "real",
            "layout",
            "shuffle",
            "geometry_checked",
            "geometry",
            "molfile_checked",
            "molfile",
        )
    }
    out: list[str] = []
    parts = args.parts.split(",")
    if "allene" in parts:
        check_allenes(args.zchem, rng, args.allenes, out, counts)
    for line in out:
        print(line)
    print("allene: " + " ".join(f"{k}={v}" for k, v in counts.items()))
    sys.exit(0)


if __name__ == "__main__":
    main()
