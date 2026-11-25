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

Part `atrop`: atropisomers, on RDKit's test files (`--atrop-data`) and on
generated hindered biaryls, N-aryl amides and imides in both
configurations (RDKit embeds them and marks the axis from the dihedral).
Checks:

  molfile   zchem's Mol block of RDKit's Mol block, read by RDKit, has
            the atropisomer of RDKit's reading of the input
  cx        the same for zchem's CXSMILES with coordinates
  noconf    zchem's canonical CXSMILES of RDKit's CXSMILES without
            coordinates (four atom orders), read by RDKit, equals RDKit's
            reading of that text
  shuffle   those canonical CXSMILES are one text per molecule
  real      generated: a mark is kept exactly when both ends have two
            different substituents
  distinct  generated: the two configurations give different output
  embed     `zchem embed` of the marked molecules, read by RDKit from 3D
  cip       `zchem cip` M/P against RDKit's new labeler
  symmetric, groups, rdkit_self, rdkit_noconf: informational (marks zchem
            drops on purpose, atropisomers in stereo groups, RDKit losing
            or changing its own marks)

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
    inv = sum(1 for i in range(len(order)) for j in range(i + 1, len(order)) if order[i] > order[j])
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


def check_allenes(zchem: str, rng: random.Random, n: int, out: list[str], counts: dict[str, int]) -> None:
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
        if rd_in is None or rd_out is None or Chem.MolToSmiles(rd_in) != Chem.MolToSmiles(rd_out):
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
    uniq = sorted(set(canon) | set(ring_out))
    for seed in (1, 2, 3):
        shuffled = run(zchem, ["canon", "--shuffle", str(seed)], "".join(f"{s}\n" for s in uniq))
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
    return a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])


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


def check_allene_geometry(zchem: str, lines, out: list[str], counts: dict[str, int]) -> None:
    sign_ccw = rdkit_tetrahedral_sign()
    # One layout per configuration, with implicit hydrogens: zchem keeps the
    # atoms of the input in their order and adds the hydrogens after them.
    picked = {}
    for key, _li, smi, al in lines:
        if "[H]" not in smi and key not in picked:
            picked[key] = (smi, al)
    keys = sorted(picked)
    text = "".join(f"{picked[k][0]} {k[0]}_{k[1]}\n" for k in keys)
    with tempfile.TemporaryDirectory() as tmp:
        sdf = Path(tmp) / "e.sdf"
        p = subprocess.run([zchem, "embed"], input=text, capture_output=True, text=True)
        sdf.write_text(p.stdout)
        mols = {m.GetProp("_Name"): m for m in Chem.SDMolSupplier(str(sdf), removeHs=False) if m is not None}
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
        center = [a.GetIdx() for a in raw.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED][0]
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
        if config == 0 and (ci, 1) in inchis and "/t" in inchi and inchis[(ci, 1)] == inchi:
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


# --- atropisomers ----------------------------------------------------------

ATROP = (Chem.BondStereo.STEREOATROPCW, Chem.BondStereo.STEREOATROPCCW)


def atrop_key(m: Chem.Mol, drop_symmetric: bool = False) -> tuple[str, tuple]:
    """Canonical SMILES and every atropisomer mark relative to the
    highest-ranked neighbour on each end (RDKit refers its marks to the
    lowest-numbered one), so that the key does not depend on atom order.
    With `drop_symmetric`, marks with two equivalent substituents on one end
    are left out: zchem drops them (RDKit has no symmetry check)."""
    m = Chem.Mol(m)
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
    ranks = list(Chem.CanonicalRankAtoms(m, breakTies=True))
    classes = list(Chem.CanonicalRankAtoms(m, breakTies=False))
    marks = []
    for b in m.GetBonds():
        if b.GetStereo() not in ATROP:
            continue
        if drop_symmetric and any(
            len(ns) == 2 and classes[ns[0]] == classes[ns[1]]
            for ns in (
                [n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() != o]
                for a, o in (
                    (b.GetBeginAtom(), b.GetEndAtomIdx()),
                    (b.GetEndAtom(), b.GetBeginAtomIdx()),
                )
            )
        ):
            continue
        cw = b.GetStereo() == Chem.BondStereo.STEREOATROPCW
        for a, o in (
            (b.GetBeginAtom(), b.GetEndAtomIdx()),
            (b.GetEndAtom(), b.GetBeginAtomIdx()),
        ):
            nbrs = [n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() != o]
            if not nbrs:
                continue
            if min(nbrs) != max(nbrs, key=lambda i: ranks[i]):
                cw = not cw
        pair = tuple(sorted((ranks[b.GetBeginAtomIdx()], ranks[b.GetEndAtomIdx()])))
        marks.append((pair, "cw" if cw else "ccw"))
    return Chem.MolToSmiles(m), tuple(sorted(marks))


def atrop_labels(m: Chem.Mol) -> tuple:
    """RDKit's new-labeler M/P labels, by canonical rank pair."""
    from rdkit.Chem import rdCIPLabeler

    m = Chem.Mol(m)
    ranks = list(Chem.CanonicalRankAtoms(m, breakTies=True))
    try:
        rdCIPLabeler.AssignCIPLabels(m)
    except Exception:
        return ("error",)
    out = []
    for b in m.GetBonds():
        if b.GetStereo() in ATROP and b.HasProp("_CIPCode"):
            pair = tuple(sorted((ranks[b.GetBeginAtomIdx()], ranks[b.GetEndAtomIdx()])))
            out.append((pair, b.GetProp("_CIPCode")))
    return tuple(sorted(out))


def n_marks(key: tuple) -> int:
    return len(key[1])


def no_conf(m: Chem.Mol) -> Chem.Mol:
    c = Chem.Mol(m)
    c.RemoveAllConformers()
    return c


def zchem_lines(zchem: str, args: list[str], text: str) -> list[str]:
    return [line.split("\t")[0] for line in run(zchem, args, text)]


def zchem_blocks(zchem: str, args: list[str], text: str) -> list[str]:
    p = subprocess.run([zchem, *args], input=text, capture_output=True, text=True)
    return [b + "$$$$\n" for b in p.stdout.split("$$$$\n") if b.strip()]


def zchem_cip_bonds(zchem: str, smiles: list[str]) -> list[dict[tuple[int, int], str] | None]:
    """`zchem cip` bond labels (`i-j:X`, atoms numbered as in the input)."""
    out = []
    for line in run(zchem, ["cip"], "".join(f"{s}\n" for s in smiles)):
        labels, _, _ = line.partition("\t")
        d = {}
        for item in labels.split():
            loc, _, lab = item.partition(":")
            if "-" in loc:
                a, b = loc.split("-")
                d[tuple(sorted((int(a), int(b))))] = lab
        out.append(d)
    return out


def check_atrop_roundtrip(
    zchem: str,
    name: str,
    ref: Chem.Mol,
    out: list[str],
    counts: dict[str, int],
    rng: random.Random,
) -> tuple | None:
    """Mol block and CXSMILES written by zchem from `ref`'s Mol block, and
    zchem's reading of RDKit's CXSMILES without coordinates, all read back by
    RDKit. Returns RDKit's key of the reference."""
    groups = any(len(g.GetBonds()) for g in ref.GetStereoGroups())

    def key_of(m: Chem.Mol, drop_symmetric: bool = False) -> tuple[str, tuple]:
        # An OR or AND group may be written with all of its marks
        # inverted; RDKit's canonical choice of the inversion makes the
        # keys comparable.
        if groups:
            m = Chem.Mol(m)
            Chem.CanonicalizeEnhancedStereo(m)
        return atrop_key(m, drop_symmetric=drop_symmetric)

    full = key_of(ref)
    key = key_of(ref, drop_symmetric=True)
    counts["atrop_inputs"] += 1
    counts["atrop_marked"] += n_marks(full) > 0
    counts["atrop_symmetric"] += full != key
    # Enhanced stereo groups with atropisomer bonds (counted; the keys are
    # taken after `key_of` has canonicalized the groups).
    counts["atrop_groups"] += groups

    def same(a, b) -> bool:
        if a is None or b is None:
            return a is b
        return a[1] == b[1] if groups else a == b

    block = Chem.MolToMolBlock(ref)
    # What zchem is given is RDKit's Mol block; RDKit's own reading of it is
    # the reference (it loses a mark now and then, counted as rdkit_self).
    rd_in = Chem.MolFromMolBlock(block)
    rd_in_key = key_of(rd_in, drop_symmetric=True) if rd_in is not None else None
    if not same(rd_in_key, key):
        counts["atrop_rdkit_self"] += 1
        out.append(f"atrop_rdkit_self\t{name}\t{key[1]}\t{rd_in_key[1] if rd_in_key else None}")
    else:
        rd_in_key = key
    for kind, args in (
        ("molfile", ["convert", "--in", "sdf", "--out", "sdf"]),
        ("cx", ["convert", "--in", "sdf", "--cx"]),
    ):
        if kind == "molfile":
            res = zchem_blocks(zchem, args, block + "$$$$\n")
            back = Chem.MolFromMolBlock(res[0]) if res else None
        else:
            res = zchem_lines(zchem, args, block + "$$$$\n")
            back = Chem.MolFromSmiles(res[0]) if res else None
        if back is None:
            counts[f"atrop_{kind}"] += 1
            out.append(f"atrop_{kind}\t{name}\tnot read back")
            continue
        got = key_of(back)
        if not same(got, rd_in_key):
            counts[f"atrop_{kind}"] += 1
            out.append(f"atrop_{kind}\t{name}\t{key[1]}\t{got[1]}\t{res[0][:200] if kind == 'cx' else ''}")
    # CXSMILES without coordinates, RDKit to zchem to RDKit, in several atom
    # orders: zchem's canonical output must be the same for each.
    plain = no_conf(ref)
    seen = set()
    texts = []
    for k in range(4):
        m = plain
        if k:
            order = list(range(m.GetNumAtoms()))
            rng.shuffle(order)
            m = Chem.RenumberAtoms(m, order)
        texts.append(Chem.MolToCXSmiles(m))
    zc = zchem_lines(zchem, ["canon", "--cx"], "".join(f"{t}\n" for t in texts))
    for t, z in zip(texts, zc):
        # RDKit's own writer refers the marks to the molecule's atom
        # numbers rather than to the order it writes, so its text means the
        # input's atropisomer only for some atom orders. zchem must read
        # each text as RDKit reads it, and write it so RDKit reads the same.
        rd_t = Chem.MolFromSmiles(t)
        rd_key = key_of(rd_t, drop_symmetric=True) if rd_t is not None else None
        if not same(rd_key, key):
            counts["atrop_rdkit_noconf"] += 1
        else:
            seen.add(z)
        back = Chem.MolFromSmiles(z)
        got = key_of(back) if back is not None else None
        if not same(got, rd_key):
            counts["atrop_noconf"] += 1
            out.append(f"atrop_noconf\t{name}\t{t}\t{z}\t{rd_key[1] if rd_key else None}\t{got[1] if got else None}")
            break
    if len(seen) > 1 or len(zc) != len(texts):
        counts["atrop_shuffle"] += 1
        out.append(f"atrop_shuffle\t{name}\t{sorted(seen)}")
    # CIP labels: zchem's against RDKit's new labeler, on zchem's canonical
    # CXSMILES (atoms numbered as written there).
    if zc:
        zmol = Chem.MolFromSmiles(zc[0])
        if zmol is not None:
            rd = {}
            from rdkit.Chem import rdCIPLabeler

            try:
                rdCIPLabeler.AssignCIPLabels(zmol)
                for b in zmol.GetBonds():
                    if b.GetStereo() in ATROP and b.HasProp("_CIPCode"):
                        rd[tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())))] = b.GetProp("_CIPCode")
            except Exception:
                rd = None
            zl = zchem_cip_bonds(zchem, [zc[0]])
            zd = {k: v for k, v in (zl[0] if zl else {}).items() if v in ("M", "P", "m", "p")}
            if rd is not None:
                counts["atrop_cip_checked"] += 1
                if zd != rd:
                    counts["atrop_cip"] += 1
                    out.append(f"atrop_cip\t{name}\t{zc[0]}\trdkit {rd}\tzchem {zd}")
    return key


def check_atrop_files(zchem: str, data: Path, rng: random.Random, out: list[str], counts: dict[str, int]) -> list[str]:
    """Returns zchem's canonical CXSMILES (no coordinates) of every file
    molecule that keeps a mark there, for the embedding check."""
    files = sorted(p for p in data.iterdir() if p.suffix in (".sdf", ".mol") and ".expected" not in p.name)
    texts = []
    for path in files:
        supplier = Chem.SDMolSupplier(str(path), removeHs=True)
        for k, ref in enumerate(supplier):
            if ref is None:
                continue
            check_atrop_roundtrip(zchem, f"{path.name}#{k}", ref, out, counts, rng)
            texts.append(Chem.MolToCXSmiles(no_conf(ref)))
    zc = zchem_lines(zchem, ["canon", "--cx"], "".join(f"{t}\n" for t in texts))
    return [z for z in zc if "wU:" in z or "wD:" in z]


# Hindered biaryls and N-aryl amides; atoms 1 and 2 (mapped) form the axis.
# The last field says whether the mark is real (both ends have two
# different substituents).
BIARYLS = [
    ("Cc1cccc(Cl)[c:1]1-[c:2]1c(Br)cccc1I", True),
    ("Cc1cccc(Cl)[c:1]1-[c:2]1c(Br)cccc1F", True),
    ("Cc1cccc(Cl)[c:1]1-[c:2]1c(C)cccc1C", False),
    ("Cc1cccc(C)[c:1]1-[c:2]1c(C)cccc1C", False),
    ("Oc1ccc2ccccc2[c:1]1-[c:2]1c(O)ccc2ccccc12", True),
    ("COc1ccc2ccccc2[c:1]1-[c:2]1c(C)ccc2ccccc12", True),
    ("Cc1cccnc1-[c:1]1c(C)cccc1Cl", True),
    ("Cc1cccn[c:2]1-[c:1]1c(C)cccc1Cl", True),
    ("Cc1ccnn1-[c:1]1c(C)cccc1Cl", True),
    ("Cn1ccc(C)[c:2]1-[c:1]1c(OC)cccc1Br", True),
    ("CC(=O)[N:1](C)[c:2]1c(C)cccc1Cl", True),
    ("CC(=O)[N:1](C(C)C)[c:2]1c(C)cccc1C(C)(C)C", True),
    ("O=C1CCC(=O)[N:1]1[c:2]1c(C)cccc1Br", False),
    ("O=C1CCC(C)(C)C(=O)[N:1]1[c:2]1c(C)cccc1Br", True),
    ("Clc1cccc(Br)[c:1]1-[n:2]1c(C)ccc1C", False),
    ("Clc1cccc(Br)[c:1]1-[n:2]1c(C)ccc1CC", True),
    ("Cc1cccc(F)c1-c1c(Cl)cccc1-c1c(C)cccc1F", True),
]


def marked_conformer(smiles: str, seed: int) -> tuple[Chem.Mol, bool] | None:
    """RDKit's embedding of `smiles` with the mapped bond (or every bond
    between two ortho-substituted aryls) marked from the geometry."""
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(m, randomSeed=seed) != 0:
        return None
    AllChem.MMFFOptimizeMolecule(m)
    m = Chem.RemoveHs(m)
    conf = m.GetConformer()
    mapped = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum() in (1, 2)]
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
    bonds = []
    if len(mapped) == 2:
        bonds = [m.GetBondBetweenAtoms(*mapped)]
    else:
        for b in m.GetBonds():
            if (
                b.GetBondType() == Chem.BondType.SINGLE
                and not b.IsInRing()
                and b.GetBeginAtom().GetIsAromatic()
                and b.GetEndAtom().GetIsAromatic()
            ):
                bonds.append(b)
    from rdkit.Chem import rdMolTransforms

    for b in bonds:
        a0, a1 = b.GetBeginAtom(), b.GetEndAtom()
        r0 = min(n.GetIdx() for n in a0.GetNeighbors() if n.GetIdx() != a1.GetIdx())
        r1 = min(n.GetIdx() for n in a1.GetNeighbors() if n.GetIdx() != a0.GetIdx())
        d = rdMolTransforms.GetDihedralDeg(conf, r0, a0.GetIdx(), a1.GetIdx(), r1)
        if abs(abs(d) - 90) > 80:
            return None
        b.SetStereo(Chem.BondStereo.STEREOATROPCW if d > 0 else Chem.BondStereo.STEREOATROPCCW)
    return m, True


def mirrored(m: Chem.Mol) -> Chem.Mol:
    c = Chem.Mol(m)
    conf = c.GetConformer()
    for i in range(c.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, (p.x, p.y, -p.z))
    for b in c.GetBonds():
        if b.GetStereo() == Chem.BondStereo.STEREOATROPCW:
            b.SetStereo(Chem.BondStereo.STEREOATROPCCW)
        elif b.GetStereo() == Chem.BondStereo.STEREOATROPCCW:
            b.SetStereo(Chem.BondStereo.STEREOATROPCW)
    return c


def check_atrop_generated(zchem: str, rng: random.Random, out: list[str], counts: dict[str, int]) -> list[str]:
    """Returns zchem's canonical CXSMILES without coordinates of the real
    ones, for the embedding check."""
    marked = []
    for ci, (smi, real) in enumerate(BIARYLS):
        made = marked_conformer(smi, 7 + ci)
        if made is None:
            counts["atrop_embed_fail"] += 1
            out.append(f"atrop_gen\t{smi}\tRDKit could not embed")
            continue
        m3, _ = made
        outs = []
        for config, m in enumerate((m3, mirrored(m3))):
            name = f"gen{ci}.{config} {smi}"
            check_atrop_roundtrip(zchem, name + " 3d", m, out, counts, rng)
            m2 = Chem.Mol(m)
            AllChem.Compute2DCoords(m2)
            for b, ob in zip(m2.GetBonds(), m.GetBonds()):
                b.SetStereo(ob.GetStereo())
            check_atrop_roundtrip(zchem, name + " 2d", m2, out, counts, rng)
            z = zchem_lines(zchem, ["canon", "--cx"], Chem.MolToCXSmiles(no_conf(m)) + "\n")
            zc = z[0] if z else ""
            outs.append(zc)
            has_mark = "wU:" in zc or "wD:" in zc
            if has_mark != real:
                counts["atrop_real"] += 1
                out.append(f"atrop_real\t{name}\t{zc}\texpected {real}")
            if real:
                marked.append(zc)
        if real and outs[0] == outs[1]:
            counts["atrop_distinct"] += 1
            out.append(f"atrop_distinct\t{smi}\t{outs[0]}")
    return marked


def check_atrop_embed(
    zchem: str,
    marked: list[str],
    out: list[str],
    counts: dict[str, int],
    prefix: str = "atrop_embed",
) -> None:
    """`zchem embed` of a marked molecule: RDKit reads the atropisomer from
    the 3D structure (wedge markers on the bond) and must find the input's.
    Also counts the molecules zchem finds no conformer for (`_zfail`), the attempts
    of distance geometry (`_attempts`) and the conformers whose UFF
    optimization never kept the stereo (`_unoptimized`)."""
    text = "".join(f"{zc} m{i}\n" for i, zc in enumerate(marked))
    p = subprocess.run([zchem, "embed", "--verbose"], input=text, capture_output=True, text=True)
    blocks = [b + "$$$$\n" for b in p.stdout.split("$$$$\n") if b.strip()]
    for line in p.stderr.splitlines():
        m = re.match(r"line \d+: attempts (\d+) .*optimized (\w+)", line)
        if m:
            counts[f"{prefix}_attempts"] += int(m.group(1))
            counts[f"{prefix}_unoptimized"] += m.group(2) != "true"
    by_name = {}
    for b in blocks:
        by_name[b.splitlines()[0].strip()] = b
    for i, zc in enumerate(marked):
        counts[f"{prefix}_checked"] += 1
        # The marks zchem was given, as RDKit reads them (RDKit's own text
        # may have added a mark on an amide bond, which zchem keeps).
        key = atrop_key(Chem.MolFromSmiles(zc))
        b = by_name.get(f"m{i}")
        if b is None:
            counts[f"{prefix}_zfail"] += 1
            out.append(f"{prefix}_zfail\t{zc}")
            continue
        back = Chem.MolFromMolBlock(b)
        got = atrop_key(back) if back is not None else None
        # Marks only: RDKit's canonical SMILES of a molecule with several
        # atropisomers depends on how it read them.
        if got is None or got[1] != key[1]:
            counts[prefix] += 1
            out.append(f"{prefix}\t{zc}\t{key[1]}\t{got[1] if got else None}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--allenes", type=int, default=200, help="generated allenes")
    ap.add_argument("--parts", default="allene", help="comma-separated: allene, atrop")
    ap.add_argument(
        "--atrop-data",
        type=Path,
        default=Path("work/atrop_data/atropisomers"),
        help="RDKit's Code/GraphMol/FileParsers/test_data/atropisomers (Release_2026_09_2)",
    )
    args = ap.parse_args()
    rng = random.Random(args.seed)
    counts: dict[str, int] = dict.fromkeys(
        (
            "allene_inputs",
            "rdkit",
            "real",
            "layout",
            "shuffle",
            "geometry_checked",
            "geometry",
            "molfile_checked",
            "molfile",
        ),
        0,
    )
    out: list[str] = []
    parts = args.parts.split(",")
    if "allene" in parts:
        check_allenes(args.zchem, rng, args.allenes, out, counts)
    atrop_counts: dict[str, int] = dict.fromkeys(
        (
            "atrop_inputs",
            "atrop_marked",
            "atrop_symmetric",
            "atrop_groups",
            "atrop_molfile",
            "atrop_cx",
            "atrop_noconf",
            "atrop_shuffle",
            "atrop_rdkit_noconf",
            "atrop_cip_checked",
            "atrop_cip",
            "atrop_rdkit_self",
            "atrop_embed_fail",
            "atrop_real",
            "atrop_distinct",
            "atrop_embed_checked",
            "atrop_embed",
            "atrop_embed_zfail",
            "atrop_embed_attempts",
            "atrop_embed_unoptimized",
            "atrop_embed_files_checked",
            "atrop_embed_files",
            "atrop_embed_files_zfail",
            "atrop_embed_files_attempts",
            "atrop_embed_files_unoptimized",
        ),
        0,
    )
    if "atrop" in parts:
        from_files = check_atrop_files(args.zchem, args.atrop_data, rng, out, atrop_counts)
        marked = check_atrop_generated(args.zchem, rng, out, atrop_counts)
        check_atrop_embed(args.zchem, marked, out, atrop_counts)
        check_atrop_embed(args.zchem, from_files, out, atrop_counts, "atrop_embed_files")
    for line in out:
        print(line)
    if "allene" in parts:
        print("allene: " + " ".join(f"{k}={v}" for k, v in counts.items()))
    if "atrop" in parts:
        print("atrop: " + " ".join(f"{k.removeprefix('atrop_')}={v}" for k, v in atrop_counts.items()))
    sys.exit(0)


if __name__ == "__main__":
    main()
