#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit==2026.9.2"]
# ///
"""Differential test of `zchem replace`, `zchem rgd`, `zchem mmpa` and
`zchem resonance` against RDKit.

The input is restricted to ordinary organic molecules: one fragment, only
H, B, C, N, O, F, Si, P, S, Cl, Br, I, at most --max-heavy heavy atoms.
Every molecule is handed to zchem as RDKit's canonical SMILES (read with
`--smiles-dialect rdkit`), so both toolkits see the same molecule. Where
zchem drops the marks on the bridgeheads of an achiral cage ("Cage
bridgeheads" in docs/rdkit-differences.md; `compare_rdkit.cage_inputs`),
both get the molecule without them (`cage inputs`).

Results are compared as canonical SMILES written by RDKit: RDKit reads each
result (sanitized when it can, else without sanitization) and writes it.

Sections (--only picks some):

replace   Murcko scaffolds shared by at least --min-group molecules are the
          cores (zchem's scaffolds, which match RDKit's on organic
          molecules). For each molecule of such a group:
          core        zchem `replace core` is none of RDKit's `ReplaceCore`
                      results over all core matches of the molecule and of
                      --shuffles renumberings (RDKit uses the first match
                      and numbers side chains on one atom in atom order;
                      zchem picks canonically)
          core_nolabel  ... not even with the labels erased
          core_cage   ... but one of them once the marks on the
                      bridgeheads of an achiral cage are removed from it
          sidechains, sidechains_nolabel
                      the same for `replace sidechains` against
                      `ReplaceSidechains` on renumbered copies, and
                      sidechains_cage
          self        zchem's result changes with shuffled SMILES
          A fixed list of SMARTS is also run over the first --limit-subst
          molecules:
          delete      `replace delete` against `DeleteSubstructs`
          subst_all   `replace substructs --all` against
                      `ReplaceSubstructs(replaceAll=True)` on the molecule
                      and renumbered copies
          subst_all_stereo  ... equal without stereo: RDKit inverts a
                      centre next to the replaced atom; *_confirmed counts
                      those where an RDKit reaction agrees with zchem,
                      *_wrong where it does not
          subst, subst_stereo  the same for one product per match
          *_rd_order  RDKit's own result changes with renumbering

rgd       `zchem rgd` against `RGroupDecompose` (default parameters) on the
          same groups, at most --group-size molecules each:
          unmatched   groups where the two disagree on which molecules match
          rows        groups with a row (core or an R group) that differs
          rd_order    ... of which RDKit's own result changes when its
                      molecules are renumbered (its last tie break is the
                      match order)
          core_stereo ... equal without the stereo of the core
          relabel     ... equal once the R labels are renamed
          rgroups     groups where some molecule has a different set of
                      heavy R groups (labels erased): the decomposition
                      itself, not the labelling
          self        zchem's result changes with shuffled SMILES

mmpa      `zchem mmpa` against `rdMMPA.FragmentMol(mol, resultsAsMols=False)`
          (default pattern, maxCuts 3, maxCutBonds 20) on the first
          --limit-mmpa molecules: per molecule, the set of (core, chains)
          pairs, each attachment point named by its side chain (the label
          numbers follow each toolkit's canonical order).
          pairs       molecules whose sets differ
          rd_dedup    ... where zchem only has more: fragmentations RDKit
                      merged because their pieces are the same
          stereo      ... equal without stereo
          self        zchem's set changes with shuffled SMILES

resonance `zchem resonance` against `ResonanceMolSupplier` (default flags)
          on the first --limit-resonance molecules: the set of structures
          as canonical SMILES (aromaticity perceived again).
          compared    molecules compared (RDKit gave fewer than 1000)
          forms       molecules whose sets differ
          only_rd, only_z  ... with structures only RDKit / zchem has
          self        zchem's set changes with shuffled SMILES

Mismatches are written to OUT/STEM.SECTION.tsv.

Usage:
    uv run scripts/compare_rgroups.py FILE.smi [--only replace,rgd,mmpa,resonance]
        [--limit N] [--groups N] [--zchem PATH] [--out DIR]
"""

from __future__ import annotations

import argparse
import functools
import itertools
import random
import re
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMMPA
from rdkit.Chem import rdRGroupDecomposition as RGD

from compare_rdkit import cage_inputs, cage_variants

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
DIALECT = ["--smiles-dialect", "rdkit"]

SUBST_PATTERNS = [
    # (SMARTS, replacement SMILES, the same as a reaction, which keeps the
    # configuration of the neighbour)
    ("[Cl,Br,I]", "*", "[*:1][Cl,Br,I]>>[*:1]*"),
    ("C(=O)[OH]", "C(=O)N", "[*:1][C:2](=[O:3])[OH]>>[*:1][C:2](=[O:3])N"),
    ("[OX2H]", "F", "[*:1][OX2H]>>[*:1]F"),
    ("[NX3;H2]", "C", "[*:1][NX3;H2]>>[*:1]C"),
    ("S(=O)(=O)", "C", None),
    ("O[CH3]", "[Si]", "[*:1]O[CH3]>>[*:1][Si]"),
]


def reaction_products(rxn, mol: Chem.Mol) -> set[str]:
    out = set()
    for prods in rxn.RunReactants((mol,)):
        p = prods[0]
        try:
            Chem.SanitizeMol(p)
        except Exception:
            continue
        out.add(canonical(p))
    return out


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


def organic(mol: Chem.Mol, max_heavy: int) -> bool:
    if mol.GetNumHeavyAtoms() > max_heavy or mol.GetNumHeavyAtoms() == 0:
        return False
    if len(Chem.GetMolFrags(mol)) != 1:
        return False
    return all(a.GetAtomicNum() in ORGANIC for a in mol.GetAtoms())


def canonical(text: str | None) -> str:
    """RDKit's canonical SMILES of a result.

    The text is read without sanitization (hydrogen counts as written), then
    sanitized if that works, and stereo marks that are not stereocentres
    are removed, so that results written with and without such marks
    compare equal.
    """
    if text is None:
        return "NONE"
    if isinstance(text, Chem.Mol):
        # RDKit's own result: its SMILES does not always read back the same
        # (a chiral mark on an atom left with two neighbours).
        mol = Chem.Mol(text)
        if mol.GetNumAtoms() == 0:
            return ""
    else:
        if text == "":
            return ""
        mol = Chem.MolFromSmiles(text, sanitize=False)
        if mol is None:
            return "ERR:" + text
    mol.UpdatePropertyCache(strict=False)
    copy = Chem.Mol(mol)
    try:
        Chem.SanitizeMol(copy)
        mol = copy
    except Exception:
        pass
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return Chem.MolToSmiles(mol)


LABEL_RE = re.compile(r"\[(\d*)\*(?::(\d+))?\]")


def erase_labels(text: str) -> str:
    """The canonical SMILES with dummy labels erased (and stereo that only
    the labels made stereo dropped)."""
    return canonical(LABEL_RE.sub("*", text))


def shuffled(mol: Chem.Mol, rng: random.Random) -> Chem.Mol:
    order = list(range(mol.GetNumAtoms()))
    rng.shuffle(order)
    return Chem.RenumberAtoms(mol, order)


def random_smiles(mol: Chem.Mol, seed: int) -> str:
    rng = random.Random(seed)
    return Chem.MolToSmiles(shuffled(mol, rng), canonical=False)


def run_zchem(zchem: str, args: list[str], lines: list[str], allow_empty: bool = False) -> list[str]:
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        fh.write("".join(f"{s}\tx{i}\n" for i, s in enumerate(lines)))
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
    return out


def per_line(zchem: str, args: list[str], lines: list[str]) -> list[str]:
    """Output of a command that writes one line per input line."""
    out = run_zchem(zchem, args, lines)
    if len(out) != len(lines):
        sys.exit(f"zchem {' '.join(args)}: {len(out)} lines for {len(lines)} inputs")
    res = []
    for i, ln in enumerate(out):
        suffix = f"\tx{i}"
        if not ln.endswith(suffix):
            sys.exit(f"zchem {' '.join(args)}: unexpected line {ln!r}")
        res.append(ln[: -len(suffix)])
    return res


# ---------------------------------------------------------------------------
# groups


def zchem_scaffolds(zchem: str, smiles: list[str]) -> list[str]:
    return per_line(zchem, ["scaffold"], smiles)


def make_groups(args, smiles: list[str]) -> list[tuple[str, list[int]]]:
    scaffolds = zchem_scaffolds(args.zchem, smiles)
    members: dict[str, list[int]] = defaultdict(list)
    for i, s in enumerate(scaffolds):
        if not s:
            continue
        members[canonical(s)].append(i)
    groups = [(core, idx) for core, idx in members.items() if len(idx) >= args.min_group and not core.startswith("ERR")]
    groups.sort(key=lambda g: (-len(g[1]), g[0]))
    rng = random.Random(1)
    rng.shuffle(groups)
    groups = groups[: args.groups]
    groups.sort(key=lambda g: g[0])
    return [(core, idx[: args.group_size]) for core, idx in groups]


# ---------------------------------------------------------------------------
# replace


def renumberings(mol: Chem.Mol, n: int, seed: int) -> list[Chem.Mol]:
    """The molecule and n random renumberings of it."""
    rng = random.Random(seed)
    return [mol] + [shuffled(mol, rng) for _ in range(n)]


def rdkit_replace_core_all(mol: Chem.Mol, core: Chem.Mol, shuffles: int) -> set[str]:
    """ReplaceCore over every core match, on renumbered copies too (the
    labels of side chains on one core atom follow the atom order)."""
    out = set()
    for m in renumberings(mol, shuffles, 11):
        for match in m.GetSubstructMatches(core, uniquify=False, maxMatches=1000):
            res = Chem.ReplaceCore(m, core, match)
            out.add(canonical(res) if res is not None else "")
    return out


def rdkit_sidechains_all(mol: Chem.Mol, core: Chem.Mol, shuffles: int) -> set[str]:
    out = set()
    for m in renumberings(mol, shuffles, 7):
        res = Chem.ReplaceSidechains(m, core)
        out.add(canonical(res) if res is not None else "")
    return out


def cage_forms(texts: set[str]) -> set[str]:
    """RDKit's results without the marks on the bridgeheads of an achiral
    cage, which zchem drops (the cage of a fragment can be achiral where
    that of the molecule was not)."""
    out = set()
    for t in texts:
        mol = Chem.MolFromSmiles(t) if t else None
        if mol is not None:
            out.update(canonical(Chem.MolToSmiles(v)) for v in cage_variants(mol))
    return out


def nolabel(texts: set[str]) -> set[str]:
    return {erase_labels(t) if t else t for t in texts}


def nostereo(text: str) -> str:
    mol = Chem.MolFromSmiles(text, sanitize=False)
    if mol is None:
        return text
    Chem.RemoveStereochemistry(mol)
    return canonical(mol)


def section_replace(args, smiles, mols, groups, report):
    names = [
        "core",
        "core_nolabel",
        "core_cage",
        "sidechains",
        "sidechains_nolabel",
        "sidechains_cage",
        "delete",
        "subst_all",
        "subst_all_stereo",
        "subst_all_stereo_confirmed",
        "subst_all_stereo_wrong",
        "subst_all_rd_order",
        "subst",
        "subst_stereo",
        "subst_rd_order",
        "self",
    ]
    counts = dict.fromkeys(names, 0)
    rows = {k: [] for k in names}
    compared = 0
    for gi, (core_smi, idx) in enumerate(groups):
        core = Chem.MolFromSmiles(core_smi)
        lines = [smiles[i] for i in idx]
        z_core = per_line(args.zchem, ["replace", "core", "--smiles", core_smi], lines)
        z_side = per_line(args.zchem, ["replace", "sidechains", "--smiles", core_smi], lines)
        shuf = [random_smiles(mols[i], 31 + gi) for i in idx]
        z_core_s = per_line(args.zchem, ["replace", "core", "--smiles", core_smi], shuf)
        z_side_s = per_line(args.zchem, ["replace", "sidechains", "--smiles", core_smi], shuf)
        for i, zc, zs, zcs, zss in zip(idx, z_core, z_side, z_core_s, z_side_s):
            compared += 1
            mol = mols[i]
            if canonical(zc) != canonical(zcs) or canonical(zs) != canonical(zss):
                counts["self"] += 1
                rows["self"].append(f"{smiles[i]}\t{core_smi}")
            for name, z, want in (
                ("core", zc, rdkit_replace_core_all(mol, core, args.shuffles)),
                ("sidechains", zs, rdkit_sidechains_all(mol, core, args.shuffles)),
            ):
                got = canonical(z)
                line = f"{smiles[i]}\t{core_smi}\t{got}\t{' '.join(sorted(want))}"
                if got in want:
                    continue
                if got in cage_forms(want):
                    counts[name + "_cage"] += 1
                    rows[name + "_cage"].append(line)
                    continue
                counts[name] += 1
                rows[name].append(line)
                if (erase_labels(got) if got else got) not in nolabel(want):
                    counts[name + "_nolabel"] += 1
                    rows[name + "_nolabel"].append(line)

    subst_smiles = smiles[: args.limit_subst]
    subst_mols = mols[: args.limit_subst]
    for patt_text, repl_text, rxn_text in SUBST_PATTERNS:
        rxn = AllChem.ReactionFromSmarts(rxn_text) if rxn_text else None
        patt = Chem.MolFromSmarts(patt_text)
        repl = Chem.MolFromSmiles(repl_text)
        z_del = per_line(args.zchem, ["replace", "delete", patt_text], subst_smiles)
        z_all = per_line(
            args.zchem,
            ["replace", "substructs", "--all", "--with", repl_text, patt_text],
            subst_smiles,
        )
        z_one = per_line(
            args.zchem,
            ["replace", "substructs", "--with", repl_text, patt_text],
            subst_smiles,
        )
        for s, m, zd, za, zo in zip(subst_smiles, subst_mols, z_del, z_all, z_one):
            if not m.HasSubstructMatch(patt):
                continue
            want = canonical(Chem.DeleteSubstructs(m, patt))
            if canonical(zd) != want:
                counts["delete"] += 1
                rows["delete"].append(f"{s}\t{patt_text}\t{canonical(zd)}\t{want}")
            # RDKit appends the new bond to the neighbour's bond list, which
            # can invert a stereocentre depending on the atom order; zchem
            # keeps the configuration. Compare with RDKit's results on
            # renumbered copies too.
            variants = renumberings(m, args.shuffles, 13)
            wants = [canonical(Chem.ReplaceSubstructs(v, patt, repl, replaceAll=True)[0]) for v in variants]
            got = canonical(za)
            if got != wants[0] and len(set(wants)) > 1:
                counts["subst_all_rd_order"] += 1
                rows["subst_all_rd_order"].append(f"{s}\t{patt_text}\t{got}\t{' '.join(sorted(set(wants)))}")
            if got not in wants:
                same = nostereo(got) in {nostereo(w) for w in wants}
                name = "subst_all_stereo" if same else "subst_all"
                # With one match, an RDKit reaction says which configuration
                # is right.
                if same and rxn is not None and len(m.GetSubstructMatches(patt)) == 1:
                    if got in reaction_products(rxn, m):
                        counts["subst_all_stereo_confirmed"] += 1
                    else:
                        counts["subst_all_stereo_wrong"] += 1
                        rows["subst_all_stereo_wrong"].append(f"{s}\t{patt_text}\t{got}")
                counts[name] += 1
                rows[name].append(f"{s}\t{patt_text}\t{got}\t{' '.join(sorted(set(wants)))}")
            sets = [frozenset(canonical(p) for p in Chem.ReplaceSubstructs(v, patt, repl)) for v in variants]
            got_set = frozenset(canonical(p) for p in zo.split(" ") if p)
            allowed = set().union(*sets)
            if got_set != sets[0] and len(set(sets)) > 1:
                counts["subst_rd_order"] += 1
                rows["subst_rd_order"].append(
                    f"{s}\t{patt_text}\t{' '.join(sorted(got_set))}\t{' '.join(sorted(sets[0]))}"
                )
            if not got_set <= allowed or len(got_set) != len(sets[0]):
                same = {nostereo(g) for g in got_set} == {nostereo(w) for w in sets[0]}
                name = "subst_stereo" if same else "subst"
                counts[name] += 1
                rows[name].append(f"{s}\t{patt_text}\t{' '.join(sorted(got_set))}\t{' '.join(sorted(sets[0]))}")
    report(
        "replace",
        f"{compared} molecules in {len(groups)} groups; substitutions on {len(subst_smiles)}",
        counts,
        rows,
    )


# ---------------------------------------------------------------------------
# rgd


def rdkit_rgd(core: Chem.Mol, group_mols: list[Chem.Mol]) -> tuple[list[dict | None], list[str]]:
    rows, unmatched = RGD.RGroupDecompose([core], group_mols, asSmiles=True)
    out: list[dict | None] = [None] * len(group_mols)
    it = iter(rows)
    um = set(unmatched)
    for i in range(len(group_mols)):
        if i in um:
            continue
        out[i] = next(it)
    labels = sorted({k for r in rows for k in r if k != "Core"}, key=lambda k: int(k[1:]))
    return out, labels


def zchem_rgd(zchem: str, core_smi: str, lines: list[str]) -> tuple[list[dict | None], list[str]]:
    out = run_zchem(zchem, ["rgd", core_smi], lines)
    header = out[0].split("\t")
    labels = header[1:]
    # The last header cell names the input's name column (the marker).
    if labels and labels[-1] == "name":
        labels.pop()
    rows: list[dict | None] = []
    for ln in out[1:]:
        fields = ln.split("\t")
        if not fields[0]:
            rows.append(None)
            continue
        row = {"Core": fields[0]}
        for lab, val in zip(labels, fields[1 : 1 + len(labels)]):
            if val:
                row[lab] = val
        rows.append(row)
    if len(rows) != len(lines):
        sys.exit(f"zchem rgd: {len(rows)} rows for {len(lines)} molecules")
    return rows, labels


def canon_row(row: dict | None) -> dict | None:
    if row is None:
        return None
    return {k: canonical(v) for k, v in row.items()}


def relabel_text(text: str, mapping: dict[int, int]) -> str:
    def sub(m):
        lab = int(m.group(2)) if m.group(2) else None
        if lab is None:
            return m.group(0)
        return f"[*:{mapping.get(lab, 1000 + lab)}]"

    return LABEL_RE.sub(sub, text)


def rows_equal_under(zr: list, rr: list, mapping: dict[int, int]) -> bool:
    for z, r in zip(zr, rr):
        if (z is None) != (r is None):
            return False
        if z is None:
            continue
        mapped = {"Core": canonical(relabel_text(z["Core"], mapping))}
        for k, v in z.items():
            if k == "Core":
                continue
            mapped[f"R{mapping.get(int(k[1:]), 1000)}"] = canonical(relabel_text(v, mapping))
        if mapped != r:
            return False
    return True


def find_relabel(zr: list, rr: list, zl: list[str], rl: list[str]) -> bool:
    if len(zl) != len(rl) or len(zl) > 7:
        return False
    zn = [int(x[1:]) for x in zl]
    rn = [int(x[1:]) for x in rl]
    return any(rows_equal_under(zr, rr, dict(zip(zn, perm))) for perm in itertools.permutations(rn))


def heavy_multiset(row: dict | None) -> list[str] | None:
    if row is None:
        return None
    groups = set()
    for k, v in row.items():
        if k == "Core":
            continue
        e = erase_labels(v)
        if e in ("[H]*", "*[H]"):
            continue
        groups.add(canonical(e))
    return sorted(groups)


def section_rgd(args, smiles, mols, groups, report):
    counts = {
        "unmatched": 0,
        "rows": 0,
        "rd_order": 0,
        "core_stereo": 0,
        "relabel": 0,
        "rgroups": 0,
        "self": 0,
    }
    rows_out = {k: [] for k in counts}
    n_mols = 0
    for gi, (core_smi, idx) in enumerate(groups):
        core = Chem.MolFromSmiles(core_smi)
        group_mols = [mols[i] for i in idx]
        lines = [smiles[i] for i in idx]
        n_mols += len(idx)
        rr, rl = rdkit_rgd(core, group_mols)
        zr, zl = zchem_rgd(args.zchem, core_smi, lines)
        rr = [canon_row(r) for r in rr]
        zr_c = [canon_row(r) for r in zr]
        desc = f"{core_smi}\t{' '.join(lines)}"
        if [r is None for r in rr] != [z is None for z in zr_c]:
            counts["unmatched"] += 1
            rows_out["unmatched"].append(desc)
            continue
        if zr_c != rr:
            counts["rows"] += 1
            detail = " | ".join(f"{s} z={z} r={r}" for s, z, r in zip(lines, zr_c, rr) if z != r)
            rows_out["rows"].append(f"{desc}\t{detail}")
            # Does RDKit change its mind with renumbered molecules?
            rng = random.Random(gi)
            for _ in range(max(args.shuffles, 10)):
                alt, _ = rdkit_rgd(core, [shuffled(m, rng) for m in group_mols])
                if [canon_row(r) for r in alt] != rr:
                    counts["rd_order"] += 1
                    rows_out["rd_order"].append(f"{desc}\t{detail}")
                    break
            if find_relabel(zr_c, rr, zl, rl):
                counts["relabel"] += 1
                rows_out["relabel"].append(desc)

            def flat_core(rows):
                return [None if r is None else {**r, "Core": nostereo(r["Core"])} for r in rows]

            if flat_core(zr_c) == flat_core(rr):
                counts["core_stereo"] += 1
                rows_out["core_stereo"].append(f"{desc}\t{detail}")
            if [heavy_multiset(z) for z in zr_c] != [heavy_multiset(r) for r in rr]:
                counts["rgroups"] += 1
                rows_out["rgroups"].append(f"{desc}\t{detail}")
        # zchem against itself on shuffled SMILES.
        shuffled_lines = [random_smiles(m, 100 + gi) for m in group_mols]
        zs, _ = zchem_rgd(args.zchem, core_smi, shuffled_lines)
        if [canon_row(r) for r in zs] != zr_c:
            counts["self"] += 1
            rows_out["self"].append(f"{desc}\t{' '.join(shuffled_lines)}")
    report("rgd", f"{len(groups)} groups, {n_mols} molecules", counts, rows_out)


# ---------------------------------------------------------------------------
# mmpa


def min_label_form(core: str, chains: str) -> str:
    """The pair without its label numbers: each core attachment point is
    named by the (unlabelled) side chain that goes there."""
    chain_of: dict[int, str] = {}
    texts = []
    for piece in chains.split("."):
        m = LABEL_RE.search(piece)
        text = canonical_cached(LABEL_RE.sub("*", piece))
        texts.append(text)
        if m and m.group(2):
            chain_of[int(m.group(2))] = text
    if not core:
        return ">" + ".".join(sorted(texts))
    names = sorted(set(chain_of.values()))
    rank = {t: i + 1 for i, t in enumerate(names)}

    def sub(m):
        lab = int(m.group(2)) if m.group(2) else 0
        return f"[{rank.get(chain_of.get(lab, ''), 99)}*]"

    return canonical_cached(LABEL_RE.sub(sub, core)) + ">" + ".".join(sorted(texts))


@functools.lru_cache(maxsize=200000)
def canonical_cached(text: str) -> str:
    return canonical(text)


def rdkit_mmpa(mol: Chem.Mol) -> set[str]:
    return {min_label_form(c, s) for c, s in rdMMPA.FragmentMol(mol, resultsAsMols=False)}


def zchem_mmpa(zchem: str, lines: list[str]) -> list[set[str]]:
    out = run_zchem(zchem, ["mmpa"], lines)
    res: list[set[str]] = [set() for _ in lines]
    for ln in out:
        fields = ln.split("\t")
        i = int(fields[-1][1:])
        res[i].add(min_label_form(fields[0], fields[1]))
    return res


def section_mmpa(args, smiles, mols, report):
    lines = smiles[: args.limit_mmpa]
    ms = mols[: args.limit_mmpa]
    counts = {"pairs": 0, "rd_dedup": 0, "stereo": 0, "self": 0}
    rows = {k: [] for k in counts}
    got = zchem_mmpa(args.zchem, lines)
    shuf = zchem_mmpa(args.zchem, [random_smiles(m, 3 + i) for i, m in enumerate(ms)])

    def pieces(key: str) -> str:
        """What RDKit's duplicate check sees: the pieces without labels
        and stereo."""
        core, chains = key.split(">")
        core = LABEL_RE.sub("*", core)
        return (nostereo(core) if core else "") + ">" + nostereo(chains)

    for s, m, g, h in zip(lines, ms, got, shuf):
        want = rdkit_mmpa(m)
        if g != want:
            # RDKit merges results with the same pieces joined differently
            # and keeps the first it finds.
            if not (want - g) and {pieces(k) for k in g - want} <= {pieces(k) for k in want}:
                counts["rd_dedup"] += 1
            elif {nostereo(k.replace(">", ".").strip(".")) for k in g} == {
                nostereo(k.replace(">", ".").strip(".")) for k in want
            }:
                counts["stereo"] += 1
                rows["stereo"].append(f"{s}\tonly_z={' '.join(sorted(g - want))}\tonly_rd={' '.join(sorted(want - g))}")
            counts["pairs"] += 1
            rows["pairs"].append(f"{s}\tonly_z={' '.join(sorted(g - want))}\tonly_rd={' '.join(sorted(want - g))}")
        if g != h:
            counts["self"] += 1
            rows["self"].append(s)
    report("mmpa", f"{len(lines)} molecules", counts, rows)


# ---------------------------------------------------------------------------
# resonance


def rdkit_resonance(mol: Chem.Mol) -> tuple[set[str], int]:
    """RDKit's resonance structures as canonical SMILES (aromaticity
    perceived again) and their number."""
    supp = Chem.ResonanceMolSupplier(mol)
    out = set()
    n = len(supp)
    for i in range(n):
        m = supp[i]
        if m is None:
            continue
        out.add(canonical(m))
    return out, n


def section_resonance(args, smiles, mols, report):
    lines = smiles[: args.limit_resonance]
    ms = mols[: args.limit_resonance]
    counts = {
        "compared": 0,
        "skipped_1000": 0,
        "forms": 0,
        "only_rd": 0,
        "only_z": 0,
        "self": 0,
    }
    rows = {k: [] for k in counts}
    got = per_line(args.zchem, ["resonance"], lines)
    shuf = per_line(args.zchem, ["resonance"], [random_smiles(m, 5 + i) for i, m in enumerate(ms)])
    for s, m, g, h in zip(lines, ms, got, shuf):
        gs = {canonical_cached(x) for x in g.split(" ") if x}
        hs = {canonical_cached(x) for x in h.split(" ") if x}
        if gs != hs:
            counts["self"] += 1
            rows["self"].append(s)
        want, n = rdkit_resonance(m)
        if n >= 1000:
            # RDKit then keeps a selection of the combinations.
            counts["skipped_1000"] += 1
            continue
        counts["compared"] += 1
        if gs != want:
            counts["forms"] += 1
            if want - gs:
                counts["only_rd"] += 1
            if gs - want:
                counts["only_z"] += 1
            rows["forms"].append(
                f"{s}\t{len(gs)}\t{len(want)}\tonly_z={' '.join(sorted(gs - want))}\tonly_rd={' '.join(sorted(want - gs))}"
            )
    report("resonance", f"{len(lines)} molecules", counts, rows)


# ---------------------------------------------------------------------------


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--only", default="replace,rgd,mmpa,resonance")
    ap.add_argument("--limit", type=int, help="read at most N lines of the file")
    ap.add_argument("--max-heavy", type=int, default=50)
    ap.add_argument(
        "--min-group",
        type=int,
        default=3,
        help="molecules sharing a scaffold for it to be a core",
    )
    ap.add_argument("--group-size", type=int, default=12, help="molecules per core")
    ap.add_argument("--groups", type=int, default=300, help="cores (a fixed random sample)")
    ap.add_argument("--limit-subst", type=int, default=3000)
    ap.add_argument("--limit-mmpa", type=int, default=3000)
    ap.add_argument("--limit-resonance", type=int, default=10000)
    ap.add_argument("--shuffles", type=int, default=3)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare"))
    args = ap.parse_args()

    raw = read_smiles(args.file, args.limit)
    smiles: list[str] = []
    mols: list[Chem.Mol] = []
    for s in raw:
        m = Chem.MolFromSmiles(s)
        if m is None or not organic(m, args.max_heavy):
            continue
        # Both toolkits start from the same text: RDKit's canonical SMILES
        # (the file's own SMILES carries bracket atoms such as [N@@] that
        # RDKit drops when it writes them, and that keep their hydrogen
        # count fixed when a neighbour is removed).
        text = Chem.MolToSmiles(m)
        smiles.append(text)
        mols.append(Chem.MolFromSmiles(text))
    # The molecule zchem reads where it drops cage bridgehead marks.
    cages = cage_inputs(args.zchem, smiles, ["--smiles-dialect", "rdkit"])
    for i, variant in cages.items():
        smiles[i] = Chem.MolToSmiles(variant)
        mols[i] = Chem.MolFromSmiles(smiles[i])
    args.out.mkdir(parents=True, exist_ok=True)
    print(f"file       {args.file}")
    print(f"molecules  {len(raw)} read, {len(mols)} organic")
    print(f"cage inputs {len(cages)}  (marks on locked bridgeheads zchem drops; both given the molecule without them)")

    def report(section: str, what: str, counts: dict, rows: dict) -> None:
        print(f"{section}: {what}")
        for name, n in counts.items():
            print(f"  {name:28s}{n:7d}")
            (args.out / f"{args.file.stem}.{section}_{name}.tsv").write_text("".join(r + "\n" for r in rows[name]))

    only = set(args.only.split(","))
    groups = make_groups(args, smiles) if only & {"replace", "rgd"} else []
    if "replace" in only:
        section_replace(args, smiles, mols, groups, report)
    if "rgd" in only:
        section_rgd(args, smiles, mols, groups, report)
    if "mmpa" in only:
        section_mmpa(args, smiles, mols, report)
    if "resonance" in only:
        section_resonance(args, smiles, mols, report)
    print(f"details    {args.out}/{args.file.stem}.*.tsv")


if __name__ == "__main__":
    main()
