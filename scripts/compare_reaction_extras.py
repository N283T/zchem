#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of `zchem rxn` (reaction files, reaction utilities,
reaction fingerprints, library enumeration) against RDKit's
`rdChemReactions`.

The reactions are the collection of `compare_reactions.py` (named
reactions, RDKit's RECAP, BRICS and heterocycle reactions and, with
`--rdkit-src`, the reaction SMARTS of RDKit's tests and its normalization
transforms), plus mapped reaction SMILES made by running the named reactions
on molecules of the input file, plus (with `--rdkit-src`) the RXN files of
RDKit's test data. Only ordinary organic molecules are used: elements H, B,
C, N, O, F, Si, P, S, Cl, Br, I, at most `--max-heavy` heavy atoms.

Two reactions are "equivalent" when they have the same number of reactant,
agent and product templates, each role has the same templates (as labelled
graphs: every atom labelled with RDKit's SMARTS for it, chirality marks left
out, every bond with its SMARTS, directions left out), and RDKit gets the
same products from both on a few reactant tuples from the file (which covers
the chirality marks).

Part io (round trips; RDKit writes, zchem reads and writes back, RDKit
reads, compared with RDKit's own round trip):

    smarts      ReactionToSmarts text -> zchem -> SMARTS -> RDKit
    smiles      ReactionToSmiles text -> zchem (--from smiles) -> SMILES ->
                RDKit (useSmiles); `text` counts outputs identical to
                RDKit's own ReactionToSmiles
    rxn         ReactionToRxnBlock (V2000) -> zchem -> V2000 -> RDKit
    rxn3000     the same with V3000 blocks
    rxn_sep     V2000 with separateAgents
    files       RDKit's test RXN files read by zchem and written as V2000
                and V3000 with agents apart, against RDKit's own round trip
                with the same options; `rd_loss` counts files where RDKit's
                round trip loses something that zchem's keeps (zchem's copy
                reads like the original)

Columns: same, differ (must be 0), z_fail (zchem could not read or write
it: must be 0), rd_fail (RDKit cannot read zchem's output: must be 0).

Part mrv (Marvin reactions, `zchem rxn convert --from|--to mrv`):

    files_smarts  RDKit's MarvinParse test files that hold a reaction (the
                  inputs and RDKit's own expected outputs), read by zchem,
                  written as SMARTS, read by RDKit, against RDKit's reading
                  of the file through its own SMARTS; `sgroup` counts the
                  files with a contracted superatom S-group, which zchem
                  does not read (it must fail cleanly)
    files_smiles  the same through reaction SMILES (compared as RDKit's
                  ReactionToSmiles, the parentheses RDKit writes around
                  agents left out)
    files_mrv     the files read and written by zchem and read by RDKit;
                  `text` counts documents identical to RDKit's
                  ReactionToMrvBlock of its own reading (the others have
                  data S-groups, which zchem does not write)
    rd_smarts_smarts, rd_smiles_smarts, rd_rxn_smarts
                  reactions from reaction SMARTS (those RDKit can write),
                  SMILES and RXN files, written by RDKit as Marvin
                  documents, read by zchem and written as SMARTS
    z_smarts, z_smiles, z_rxn
                  the same reactions written by zchem; `text` counts
                  documents identical to RDKit's, `text_differs` the others
                  (RDKit reads them as the same reaction), `refused`
                  reactions zchem and RDKit both cannot write (a query
                  Marvin has no word for); `z_wrote` and `z_refused` must
                  be 0

differ, z_fail, rd_fail, z_wrote and z_refused must stay at 0 in this part;
see "Marvin reactions" in docs/rdkit-differences.md for the text differences.

Part utils: RemoveUnmappedReactantTemplates, RemoveUnmappedProduct-
Templates, RemoveAgentTemplates, SanitizeRxn (SMARTS collection and test
files), GetReactingAtoms, IsMoleculeReactant/Product, HasReactionSubstruct-
Match and ReduceProductToSideChains against RDKit. `rd_aromatized` and
`dummy_stereo` are deliberate differences (docs/rdkit-differences.md).

Part fp: difference and structural fingerprints with RDKit's defaults and
with other fingerprint types; the output must be identical.

Part enum: EnumerateLibraryFromReaction and the EnumerateLibrary strategies
on building blocks drawn from the file (amide coupling, Suzuki coupling,
reductive amination, esterification); products compared in zchem's
canonical SMILES, building-block choices step by step.

Part run (informational): zchem runs reactions it read from RXN blocks and
reaction SMILES, RDKit runs its own reading of the same text.
"""

import argparse
import re
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402
from rdkit.Chem import rdChemReactions as R  # noqa: E402

import compare_reactions as cr  # noqa: E402

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
TEST_DATA = "Code/GraphMol/ChemReactions/testData"


# ---------------------------------------------------------------------------
# Inputs


def load_organic(path: Path, limit: int, max_heavy: int) -> list[cr.Molecule]:
    out = []
    with path.open() as handle:
        for line in handle:
            fields = line.split()
            if not fields:
                continue
            mol = Chem.MolFromSmiles(fields[0])
            if mol is None or mol.GetNumAtoms() > max_heavy:
                continue
            if any(a.GetAtomicNum() not in ORGANIC for a in mol.GetAtoms()):
                continue
            out.append(cr.Molecule(fields[0], mol, "", ""))
            if limit and len(out) >= limit:
                break
    return out


def rdkit_test_rxn_files(rdkit_src: Path | None) -> list[tuple[str, str]]:
    if rdkit_src is None:
        return []
    tag = "Release_" + "_".join(cr.rdBase.rdkitVersion.split(".")[:3])
    res = subprocess.run(
        ["git", "-C", str(rdkit_src), "show", f"{tag}:{TEST_DATA}"],
        capture_output=True,
        text=True,
        check=False,
    )
    names = [n for n in res.stdout.split() if n.endswith(".rxn")] if res.returncode == 0 else []
    out = []
    for n in names:
        text = cr.read_source(rdkit_src, f"{TEST_DATA}/{n}")
        out.append((n, text))
    return out


def mapped_reaction_smiles(reactions, mols, per_reaction: int, seed: int) -> list[str]:
    """Reaction SMILES with atom maps: reactants as given, products as
    RDKit makes them, every matched atom numbered on both sides."""
    out = []
    for _, sma in reactions:
        rxn = AllChem.ReactionFromSmarts(sma)
        if rxn.Validate()[0] or rxn.GetNumReactantTemplates() == 0:
            continue
        for pick in cr.choose_tuples(rxn, mols, per_reaction, seed)[:per_reaction]:
            reactants = [Chem.Mol(mols[i].mol) for i in pick]
            try:
                sets = rxn.RunReactants(reactants, 1)
            except Exception:
                continue
            if not sets:
                continue
            numbered = []
            for _k, m in enumerate(reactants):
                m = Chem.Mol(m)
                for a in m.GetAtoms():
                    a.SetAtomMapNum(0)
                numbered.append(m)
            products = []
            ok = True
            for p in sets[0]:
                p = Chem.Mol(p)
                try:
                    Chem.SanitizeMol(p)
                except Exception:
                    ok = False
                    break
                for a in p.GetAtoms():
                    a.SetAtomMapNum(0)
                    if a.HasProp("react_atom_idx") and a.HasProp("react_idx"):
                        r = a.GetIntProp("react_idx")
                        idx = a.GetIntProp("react_atom_idx")
                        num = 1 + r * 1000 + idx
                        a.SetAtomMapNum(num)
                        numbered[r].GetAtomWithIdx(idx).SetAtomMapNum(num)
                products.append(p)
            if not ok:
                continue
            text = (
                ".".join(Chem.MolToSmiles(m) for m in numbered) + ">>" + ".".join(Chem.MolToSmiles(p) for p in products)
            )
            out.append(text)
    return out


# ---------------------------------------------------------------------------
# Equivalence


def atom_label(atom) -> str:
    return re.sub(r"@+", "", atom.GetSmarts())


def bond_label(bond) -> str:
    label = bond.GetSmarts().replace("/", "-").replace("\\", "-")
    # The unwritten SMARTS bond and `-,:` match the same bonds.
    return "" if label == "-,:" else label


def template_key(mol) -> tuple:
    """A canonical form of the template as a labelled graph (Weisfeiler-Lehman
    refinement of RDKit's atom and bond SMARTS)."""
    mol = Chem.Mol(mol)
    mol.UpdatePropertyCache(False)
    labels = [atom_label(a) for a in mol.GetAtoms()]
    nbrs = [[] for _ in labels]
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        bl = bond_label(b)
        nbrs[i].append((bl, j))
        nbrs[j].append((bl, i))
    for _ in range(4):
        labels = [
            str(hash((labels[i], tuple(sorted((bl, labels[j]) for bl, j in nbrs[i]))))) for i in range(len(labels))
        ]
    chiral = sum(1 for a in mol.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED)
    return (tuple(sorted(labels)), mol.GetNumBonds(), chiral)


def reaction_key(rxn) -> tuple:
    return tuple(
        tuple(sorted(template_key(t) for t in group))
        for group in (rxn.GetReactants(), rxn.GetAgents(), rxn.GetProducts())
    )


def template_order(ref_group, other_group) -> list[int] | None:
    """For each template of `other`, the index of the template of `ref` it
    stands for (templates matched by their keys, in order)."""
    ref_keys = [template_key(t) for t in ref_group]
    used = [False] * len(ref_keys)
    out = []
    for t in other_group:
        k = template_key(t)
        for i, rk in enumerate(ref_keys):
            if not used[i] and rk == k:
                used[i] = True
                out.append(i)
                break
        else:
            return None
    return out


def run_key(rxn, tuples, reactant_order=None, product_order=None) -> tuple | None:
    """Products RDKit makes from the reactant tuples. With the orders of
    `template_order`, the tuples are given in the reference's template order
    and the products are reported in it."""
    try:
        rxn.Initialize()
        if rxn.Validate()[0]:
            return None
    except Exception:
        return None
    out = []
    for reactants in tuples:
        if reactant_order is not None:
            reactants = [reactants[i] for i in reactant_order]
        try:
            sets = rxn.RunReactants(tuple(reactants), 100)
        except Exception:
            out.append("!error")
            continue
        items = []
        for ps in sets:
            smis = []
            for p in ps:
                p = Chem.Mol(p)
                try:
                    Chem.SanitizeMol(p)
                    smis.append(Chem.MolToSmiles(p))
                except Exception:
                    smis.append("!")
            if product_order is not None:
                ordered = [""] * len(smis)
                for j, i in enumerate(product_order):
                    ordered[i] = smis[j]
                smis = ordered
            items.append(".".join(smis))
        out.append(tuple(sorted(items)))
    return tuple(out)


class Equivalence:
    def __init__(self, mols: list[cr.Molecule], per_reaction: int, seed: int):
        self.mols = mols
        self.per = per_reaction
        self.seed = seed
        self.cache: dict[str, list] = {}

    def tuples_for(self, rxn) -> list:
        key = R.ReactionToSmarts(rxn)
        if key not in self.cache:
            picks = []
            try:
                picks = cr.choose_tuples(rxn, self.mols, self.per, self.seed)[: self.per]
            except Exception:
                pass
            self.cache[key] = [[Chem.Mol(self.mols[i].mol) for i in p] for p in picks]
        return self.cache[key]

    def same(self, ref, other) -> bool:
        if reaction_key(ref) != reaction_key(other):
            return False
        if ref.GetNumReactantTemplates() == 0 or ref.GetNumProductTemplates() == 0:
            return True
        tuples = self.tuples_for(ref)
        if not tuples:
            return True
        r_order = template_order(ref.GetReactants(), other.GetReactants())
        p_order = template_order(ref.GetProducts(), other.GetProducts())
        if r_order is None or p_order is None:
            return False
        return run_key(ref, tuples) == run_key(other, tuples, r_order, p_order)


# ---------------------------------------------------------------------------
# zchem


def zchem_rxn(zchem: str, args: list[str], text: str, tmp: Path) -> subprocess.CompletedProcess:
    path = tmp / "input.txt"
    path.write_text(text)
    return subprocess.run([zchem, "rxn", *args, str(path)], capture_output=True, text=True, check=False)


def split_rdf(text: str) -> dict[int, str]:
    """RXN blocks of an RD file written by zchem, by their LINE field."""
    out = {}
    for rec in text.split("$RFMT\n")[1:]:
        m = re.search(r"\$DTYPE LINE\n\$DATUM (\d+)", rec)
        if not m:
            continue
        block = rec[: rec.find("$DTYPE")] if "$DTYPE" in rec else rec
        out[int(m.group(1))] = block
    return out


def make_rdf(blocks: list[str]) -> str:
    parts = ["$RDFILE 1\n$DATM    \n"]
    for i, b in enumerate(blocks, 1):
        if not b.endswith("\n"):
            b += "\n"
        parts.append(f"$RFMT\n{b}$DTYPE LINE\n$DATUM {i}\n")
    return "".join(parts)


class Tally:
    def __init__(self, name: str):
        self.name = name
        self.c = Counter()
        self.examples: list[str] = []
        self.shown = Counter()

    def add(self, column: str, example: str | None = None):
        self.c[column] += 1
        if example is not None and column not in ("same", "text") and self.shown[column] < 3:
            self.shown[column] += 1
            self.examples.append(f"{column}: {example}")

    def line(self, columns: list[str]) -> str:
        """The given columns, then any other column that has counts."""
        extra = [c for c in self.c if c not in columns]
        return f"{self.name}: " + "  ".join(f"{c}={self.c[c]}" for c in columns + extra)


IO_COLUMNS = ["same", "differ", "z_fail", "rd_fail", "rd_loss"]


def io_text(args, eq: Equivalence, reactions: list[str], use_smiles: bool, tmp: Path) -> Tally:
    tally = Tally("smiles" if use_smiles else "smarts")
    refs = []
    texts = []
    for sma in reactions:
        rxn = R.ReactionFromSmarts(sma, useSmiles=use_smiles) if use_smiles else R.ReactionFromSmarts(sma)
        refs.append(rxn)
        texts.append(R.ReactionToSmiles(rxn) if use_smiles else R.ReactionToSmarts(rxn))
    flag = ["convert", "--from", "smiles", "--to", "smiles"] if use_smiles else ["convert", "--to", "smarts"]
    res = zchem_rxn(args.zchem, flag, "".join(t + "\n" for t in texts), tmp)
    outs = res.stdout.split("\n")
    for i, (_ref, text) in enumerate(zip(refs, texts)):
        out = outs[i] if i < len(outs) else ""
        if not out:
            tally.add("z_fail", text)
            continue
        if use_smiles and out == text:
            tally.add("text")
        try:
            back = R.ReactionFromSmarts(out, useSmiles=use_smiles) if use_smiles else R.ReactionFromSmarts(out)
        except Exception:
            back = None
        if back is None:
            tally.add("rd_fail", f"{text} -> {out}")
            continue
        ref2 = R.ReactionFromSmarts(text, useSmiles=use_smiles) if use_smiles else R.ReactionFromSmarts(text)
        # The same canonical text is the same reaction; otherwise compare
        # templates and products (RDKit's stereo results can depend on
        # the atom order of the templates, which the text changes).
        if (use_smiles and R.ReactionToSmiles(back) == R.ReactionToSmiles(ref2)) or eq.same(ref2, back):
            tally.add("same")
        else:
            tally.add("differ", f"{text} -> {out}")
    return tally


def io_blocks(
    args,
    eq: Equivalence,
    name: str,
    blocks: list[str],
    to: str,
    tmp: Path,
    labels: list[str],
    extra: list[str] | None = None,
    rewrite: dict | None = None,
) -> Tally:
    """zchem reads the blocks and writes them back; RDKit reads zchem's
    output. The reference is RDKit's reading of the block itself, or with
    `rewrite`, of the block RDKit writes back with those options."""
    tally = Tally(name)
    res = zchem_rxn(
        args.zchem,
        ["convert", "--from", "rdf", "--to", to] + (extra or []),
        make_rdf(blocks),
        tmp,
    )
    got = split_rdf(res.stdout)
    for i, block in enumerate(blocks, 1):
        label = labels[i - 1]
        try:
            ref = R.ReactionFromRxnBlock(block)
            if rewrite is not None:
                ref = R.ReactionFromRxnBlock(R.ReactionToRxnBlock(ref, **rewrite))
        except Exception:
            ref = None
        if ref is None:
            continue
        out = got.get(i)
        if out is None:
            tally.add("z_fail", label)
            continue
        try:
            back = R.ReactionFromRxnBlock(out)
        except Exception:
            back = None
        if back is None:
            tally.add("rd_fail", label)
            continue
        if eq.same(ref, back):
            tally.add("same")
            continue
        if rewrite is not None:
            # RDKit's own round trip loses what zchem keeps.
            try:
                direct = R.ReactionFromRxnBlock(block)
            except Exception:
                direct = None
            if direct is not None and eq.same(direct, back):
                tally.add("rd_loss", label)
                continue
        tally.add(
            "differ",
            f"{label}: {R.ReactionToSmarts(ref)} -> {R.ReactionToSmarts(back)}",
        )
    return tally


MRV_DATA = "Code/GraphMol/MarvinParse/test_data"
MRV_HEAD = (
    '<?xml version="1.0" encoding="utf-8"?>\n'
    '<cml xmlns="http://www.chemaxon.com" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" '
    'xsi:schemaLocation="http://www.chemaxon.com http://www.chemaxon.com/marvin/schema/mrvSchema_20_20_0.xsd">'
)


def rdkit_mrv_files(rdkit_src: Path | None) -> list[tuple[str, str]]:
    """The Marvin files of RDKit's tests that hold a reaction."""
    if rdkit_src is None:
        return []
    tag = "Release_" + "_".join(cr.rdBase.rdkitVersion.split(".")[:3])
    res = subprocess.run(
        ["git", "-C", str(rdkit_src), "show", f"{tag}:{MRV_DATA}"],
        capture_output=True,
        text=True,
        check=False,
    )
    names = [n for n in res.stdout.split() if n.endswith(".mrv")] if res.returncode == 0 else []
    out = []
    for n in names:
        text = cr.read_source(rdkit_src, f"{MRV_DATA}/{n}")
        if "<reaction" in text:
            out.append((n, text))
    return out


def mrv_documents(text: str) -> list[str]:
    return re.findall(r"<MDocument>.*?</MDocument>", text, re.S)


def mrv_wrap(blocks: list[str]) -> str:
    """One Marvin file with the MDocument of every block."""
    return MRV_HEAD + "".join(d for b in blocks for d in mrv_documents(b)[:1]) + "</cml>"


def rd_read_mrv(text: str):
    try:
        return R.ReactionFromMrvBlock(text)
    except Exception:
        return None


def rd_write_mrv(rxn) -> str | None:
    try:
        return R.ReactionToMrvBlock(rxn)
    except Exception:
        return None


def unwrap_agents(smi: str) -> str:
    """Reaction SMILES with the parentheses RDKit writes around agents that
    have several fragments taken off (RDKit cannot read them back, and reads
    the agents as one molecule split into fragments)."""
    parts = re.split(r"(?<!-)>", smi)
    if len(parts) != 3:
        return smi
    agents = parts[1]
    out = []
    depth = 0
    wrapped: list[bool] = []
    for i, c in enumerate(agents):
        if c == "(":
            wrapped.append(depth == 0 and (i == 0 or agents[i - 1] == "."))
            depth += 1
            if wrapped[-1]:
                continue
        elif c == ")":
            depth -= 1
            if wrapped.pop():
                continue
        out.append(c)
    return ">".join([parts[0], "".join(out), parts[2]])


def mrv_read_tally(args, eq: Equivalence, name: str, blocks: list[str], labels: list[str], tmp: Path) -> list[Tally]:
    """zchem reads Marvin documents and writes SMARTS and SMILES; RDKit reads
    them back. Documents are given to zchem one at a time. The reference is
    RDKit's own reading, through its own SMARTS or SMILES text where that
    makes plain bonds and atoms the queries the text reads as."""
    smarts = Tally(f"{name}_smarts")
    smiles = Tally(f"{name}_smiles")
    for block, label in zip(blocks, labels):
        ref = rd_read_mrv(block)
        if ref is None:
            continue
        if 'role="SuperatomSgroup"' in block:
            # S-groups (contracted superatoms) are not read.
            res = zchem_rxn(args.zchem, ["convert", "--from", "mrv", "--to", "smarts"], block, tmp)
            smarts.add("sgroup" if res.returncode != 0 else "differ", f"{label}: S-group read")
            smiles.add("sgroup")
            continue
        for tally, to in ((smarts, "smarts"), (smiles, "smiles")):
            res = zchem_rxn(args.zchem, ["convert", "--from", "mrv", "--to", to], block, tmp)
            out = res.stdout.rstrip("\n")
            if res.returncode != 0 or not out:
                tally.add("z_fail", f"{label}: {res.stderr.strip()[:120]}")
                continue
            try:
                back = R.ReactionFromSmarts(out, useSmiles=True) if to == "smiles" else R.ReactionFromSmarts(out)
            except Exception:
                back = None
            if back is None:
                tally.add("rd_fail", f"{label}: {out[:100]}")
            elif to == "smiles":
                want = R.ReactionToSmiles(R.ReactionFromSmarts(unwrap_agents(R.ReactionToSmiles(ref)), useSmiles=True))
                if R.ReactionToSmiles(back) == want:
                    tally.add("same")
                else:
                    tally.add("differ", f"{label}: {want} / {R.ReactionToSmiles(back)}")
            elif eq.same(R.ReactionFromSmarts(unwrap_agents(R.ReactionToSmarts(ref))), back):
                tally.add("same")
            else:
                tally.add("differ", f"{label}: {R.ReactionToSmarts(ref)[:100]} -> {R.ReactionToSmarts(back)[:100]}")
    return [smarts, smiles]


def mrv_write_tally(
    args, eq: Equivalence, name: str, inputs: list[tuple[str, object]], origin: str, tmp: Path
) -> Tally:
    """zchem writes the reactions as one Marvin file (inputs read from SMARTS
    or SMILES lines, or the records of an RD file); every document is
    compared with RDKit's own."""
    tally = Tally(name)
    texts = [t for t, _ in inputs]
    if origin == "rdf":
        res = zchem_rxn(args.zchem, ["convert", "--from", "rdf", "--to", "mrv"], make_rdf(texts), tmp)
    else:
        res = zchem_rxn(
            args.zchem,
            ["convert", "--from", origin, "--to", "mrv"],
            "".join(t + "\n" for t in texts),
            tmp,
        )
    refused = {int(m) for m in re.findall(r"^reaction (\d+): cannot write MRV", res.stderr, re.M)}
    docs = mrv_documents(res.stdout)
    keep = [i for i in range(1, len(texts) + 1) if i not in refused]
    if len(docs) != len(keep):
        tally.add("z_fail", f"{len(docs)} documents for {len(keep)} reactions: {res.stderr.strip()[:200]}")
        return tally
    zdoc = dict(zip(keep, docs))
    for i, (label, rxn) in enumerate(inputs, 1):
        rd_text = rd_write_mrv(rxn)
        if rd_text is None:
            if i in refused:
                tally.add("refused")
            else:
                tally.add("z_wrote", label)
            continue
        if i in refused:
            tally.add("z_refused", label)
            continue
        rd_doc = mrv_documents(rd_text)[0]
        if zdoc[i] == rd_doc:
            tally.add("text")
            tally.add("same")
            continue
        back = rd_read_mrv(MRV_HEAD + zdoc[i] + "</cml>")
        if back is None:
            tally.add("rd_fail", label)
        elif eq.same(rd_read_mrv(rd_text), back):
            tally.add("same")
            k = next((j for j, (x, y) in enumerate(zip(rd_doc, zdoc[i])) if x != y), min(len(rd_doc), len(zdoc[i])))
            tally.add(
                "text_differs",
                f"{label[:80]}\n      rdkit: ...{rd_doc[max(0, k - 60) : k + 80]}\n      zchem: ...{zdoc[i][max(0, k - 60) : k + 80]}",
            )
        else:
            tally.add("differ", label)
    return tally


def part_mrv(args, eq: Equivalence, smarts_list, smiles_list, rxn_blocks, mrv_files, tmp: Path) -> list[Tally]:
    tallies = []
    names = [n for n, _ in mrv_files]
    blocks = [t for _, t in mrv_files]
    if mrv_files:
        tallies += mrv_read_tally(args, eq, "files", blocks, names, tmp)
        # zchem reads and writes the files; the document is compared with
        # RDKit's own reading and writing.
        t = Tally("files_mrv")
        for name, block in mrv_files:
            ref = rd_read_mrv(block)
            if ref is None:
                continue
            if 'role="SuperatomSgroup"' in block:
                t.add("sgroup")
                continue
            res = zchem_rxn(args.zchem, ["convert", "--from", "mrv", "--to", "mrv"], block, tmp)
            docs = mrv_documents(res.stdout)
            if res.returncode != 0 or not docs:
                t.add("z_fail", f"{name}: {res.stderr.strip()[:120]}")
                continue
            rd_text = rd_write_mrv(ref)
            if rd_text is not None and mrv_documents(rd_text)[0] == docs[0]:
                t.add("text")
            back = rd_read_mrv(MRV_HEAD + docs[0] + "</cml>")
            if back is None:
                t.add("rd_fail", name)
            elif eq.same(ref, back):
                t.add("same")
            else:
                t.add("differ", name)
        tallies.append(t)
    groups = [
        ("smarts", smarts_list, "smarts", lambda s: R.ReactionFromSmarts(s)),
        ("smiles", smiles_list, "smiles", lambda s: R.ReactionFromSmarts(s, useSmiles=True)),
        ("rxn", rxn_blocks, "rdf", lambda s: R.ReactionFromRxnBlock(s)),
    ]
    for name, texts, origin, make in groups:
        inputs = []
        for t in texts:
            try:
                r = make(t)
            except Exception:
                r = None
            if r is not None:
                inputs.append((t, r))
        if not inputs:
            continue
        # RDKit writes; zchem reads (the documents RDKit can write).
        written = [(rd_write_mrv(r), t) for t, r in inputs]
        written = [(w, t) for w, t in written if w is not None]
        tallies += mrv_read_tally(args, eq, f"rd_{name}", [w for w, _ in written], [t for _, t in written], tmp)[:1]
        # zchem writes.
        tallies.append(mrv_write_tally(args, eq, f"z_{name}", inputs, origin, tmp))
    return tallies


def part_io(
    args,
    eq: Equivalence,
    smarts_list: list[str],
    smiles_list: list[str],
    files,
    tmp: Path,
) -> list[Tally]:
    tallies = [
        io_text(args, eq, smarts_list, False, tmp),
        io_text(args, eq, smiles_list, True, tmp),
    ]
    rxns = []
    labels = []
    for sma in smarts_list:
        rxns.append(R.ReactionFromSmarts(sma))
        labels.append(sma)
    for smi in smiles_list:
        rxns.append(R.ReactionFromSmarts(smi, useSmiles=True))
        labels.append(smi)
    variants = [
        ("rxn", "rdf", {"separateAgents": False, "forceV3000": False}),
        ("rxn3000", "rdf3000", {"separateAgents": False, "forceV3000": True}),
        ("rxn_sep", "rdf", {"separateAgents": True, "forceV3000": False}),
        ("rxn3000_sep", "rdf3000", {"separateAgents": True, "forceV3000": True}),
    ]
    for name, to, kw in variants:
        extra = ["--separate-agents"] if kw["separateAgents"] else []
        blocks = []
        for r in rxns:
            try:
                blocks.append(R.ReactionToRxnBlock(r, **kw))
            except Exception:
                blocks.append("")
        keep = [(b, lab) for b, lab in zip(blocks, labels) if b]
        tallies.append(
            io_blocks(
                args,
                eq,
                name,
                [b for b, _ in keep],
                to,
                tmp,
                [lab for _, lab in keep],
                extra,
                kw,
            )
        )
    if files:
        blocks = [text for _, text in files]
        names = [n for n, _ in files]
        for to in ("rdf", "rdf3000"):
            rewrite = {"separateAgents": True, "forceV3000": to == "rdf3000"}
            t = io_blocks(
                args,
                eq,
                f"files_{to}",
                blocks,
                to,
                tmp,
                names,
                ["--separate-agents"],
                rewrite,
            )
            tallies.append(t)
    return tallies


# ---------------------------------------------------------------------------
# Utilities


def zchem_lines(args, command: list[str], lines: list[str], tmp: Path) -> list[str]:
    res = zchem_rxn(args.zchem, command, "".join(x + "\n" for x in lines), tmp)
    out = res.stdout.split("\n")
    return [out[i] if i < len(out) else "" for i in range(len(lines))]


def modified(sma: str, op: str):
    rxn = R.ReactionFromSmarts(sma)
    if op == "remove_unmapped":
        rxn.RemoveUnmappedReactantTemplates(0.2, True)
    elif op == "remove_unmapped_products":
        rxn.RemoveUnmappedProductTemplates(0.2, True)
    elif op == "remove_agents":
        rxn.RemoveAgentTemplates()
    elif op == "sanitize":
        R.SanitizeRxn(rxn)
    return rxn


def split_agents(rxn):
    """RDKit splits the agent text of a reaction SMARTS into fragments;
    split the agent templates of `rxn` the same way for comparison."""
    agents = list(rxn.GetAgents())
    if all(len(Chem.GetMolFrags(t)) <= 1 for t in agents):
        return rxn
    # A copy keeps the reaction's flags (implicit properties).
    out = R.ChemicalReaction(rxn)
    out.RemoveAgentTemplates()
    for t in agents:
        for frag in Chem.GetMolFrags(t, asMols=True, sanitizeFrags=False):
            out.AddAgentTemplate(frag)
    return out


def aromatized_by_rdkit(sma: str, sanitized) -> bool:
    """RDKit's SanitizeRxn perceives aromaticity on SMARTS templates as if
    their query atoms had no hydrogens (`[C:1]1[C:2]O1` becomes an aromatic
    ring) and so changes the bonds products get; zchem leaves SMARTS
    templates alone."""
    before = R.ReactionFromSmarts(sma)
    for g1, g2 in (
        (before.GetReactants(), sanitized.GetReactants()),
        (before.GetProducts(), sanitized.GetProducts()),
    ):
        for t1, t2 in zip(g1, g2):
            for b1, b2 in zip(t1.GetBonds(), t2.GetBonds()):
                if b2.GetIsAromatic() and not b1.GetIsAromatic():
                    return True
    return False


def util_ops(args, eq: Equivalence, smarts_list: list[str], files, tmp: Path) -> list[Tally]:
    tallies = []
    ops = [
        ("remove_unmapped", ["--remove-unmapped", "0.2"]),
        ("remove_unmapped_products", ["--remove-unmapped-products", "0.2"]),
        ("remove_agents", ["--remove-agents"]),
        ("sanitize", ["--sanitize"]),
    ]
    for op, flags in ops:
        tally = Tally(op)
        outs = zchem_lines(args, ["convert", "--to", "smarts", *flags], smarts_list, tmp)
        for sma, out in zip(smarts_list, outs):
            try:
                ref = modified(sma, op)
            except Exception:
                tally.add("rd_error")
                continue
            if not out:
                tally.add("z_fail", sma)
                continue
            try:
                back = R.ReactionFromSmarts(out)
            except Exception:
                back = None
            if back is None:
                tally.add("rd_fail", f"{sma} -> {out}")
                continue
            if eq.same(split_agents(ref), back):
                tally.add("same")
            elif op == "sanitize" and aromatized_by_rdkit(sma, ref):
                tally.add("rd_aromatized", sma)
            else:
                tally.add("differ", f"{sma}: {R.ReactionToSmarts(ref)} vs {out}")
        tallies.append(tally)
    if files:
        tally = Tally("sanitize_files")
        blocks = [text for _, text in files]
        res = zchem_rxn(
            args.zchem,
            [
                "convert",
                "--from",
                "rdf",
                "--to",
                "rdf3000",
                "--separate-agents",
                "--sanitize",
            ],
            make_rdf(blocks),
            tmp,
        )
        got = split_rdf(res.stdout)
        for i, (name, block) in enumerate(files, 1):
            try:
                rxn = R.ReactionFromRxnBlock(block)
                R.SanitizeRxn(rxn)
                ref = R.ReactionFromRxnBlock(R.ReactionToRxnBlock(rxn, separateAgents=True, forceV3000=True))
            except Exception:
                tally.add("rd_error", name)
                continue
            if i not in got:
                tally.add("z_fail", name)
                continue
            back = R.ReactionFromRxnBlock(got[i])
            if eq.same(ref, back):
                tally.add("same")
            elif eq.same(rxn, back):
                tally.add("rd_loss", name)
            else:
                tally.add(
                    "differ",
                    f"{name}: {R.ReactionToSmarts(ref)} vs {R.ReactionToSmarts(back)}",
                )
        tallies.append(tally)
    return tallies


def util_reacting(args, smarts_list: list[str], tmp: Path) -> list[Tally]:
    tallies = []
    for mapped_only in (False, True):
        tally = Tally("reacting_atoms" + ("_mapped" if mapped_only else ""))
        flags = ["reacting-atoms"] + (["--mapped-only"] if mapped_only else [])
        outs = zchem_lines(args, flags, smarts_list, tmp)
        for sma, out in zip(smarts_list, outs):
            rxn = R.ReactionFromSmarts(sma)
            try:
                rxn.Initialize()
                ref = rxn.GetReactingAtoms(mappedAtomsOnly=mapped_only)
            except Exception:
                tally.add("rd_error")
                continue
            ref_text = ";".join(",".join(str(a) for a in t) for t in ref)
            if out == ref_text:
                tally.add("same")
            else:
                tally.add("differ", f"{sma}: {ref_text} vs {out}")
        tallies.append(tally)
    return tallies


def util_roles(args, eq: Equivalence, smarts_list: list[str], tmp: Path) -> Tally:
    tally = Tally("roles")
    rng = cr.random.Random(args.seed)
    lines = []
    expected = []
    for sma in smarts_list:
        rxn = R.ReactionFromSmarts(sma)
        try:
            rxn.Initialize()
        except Exception:
            continue
        cands = [m.mol for m in rng.sample(eq.mols, min(5, len(eq.mols)))]
        for tup in eq.tuples_for(rxn)[:2]:
            cands.extend(tup)
            try:
                sets = rxn.RunReactants(tuple(tup), 4)
            except Exception:
                sets = []
            for ps in sets[:2]:
                for p in ps:
                    p = Chem.Mol(p)
                    try:
                        Chem.SanitizeMol(p)
                        cands.append(p)
                    except Exception:
                        pass
        for m in cands:
            # The molecule as both toolkits read its SMILES (hydrogens
            # removed).
            smi = Chem.MolToSmiles(m)
            m = Chem.MolFromSmiles(smi)
            if m is None:
                continue
            try:
                r = rxn.IsMoleculeReactant(m)
                pr = rxn.IsMoleculeProduct(m)
            except Exception:
                continue
            lines.append(f"{sma}\t{smi}")
            expected.append((r, pr))
    outs = zchem_lines(args, ["roles", "--smiles-dialect", "rdkit"], lines, tmp)
    for line, (r, pr), out in zip(lines, expected, outs):
        m = re.match(r"r=([\d,]*) p=([\d,]*)", out)
        if not m:
            tally.add("z_fail", line)
            continue
        zr, zp = bool(m.group(1)), bool(m.group(2))
        if (zr, zp) == (r, pr):
            tally.add("same")
        else:
            tally.add("differ", f"{line}: rdkit r={r} p={pr}, zchem {out}")
    return tally


def util_has_match(args, smarts_list: list[str], tmp: Path) -> Tally:
    tally = Tally("has_match")
    rng = cr.random.Random(args.seed + 1)
    lines = []
    expected = []
    rxns = []
    for sma in smarts_list:
        try:
            rxn = R.ReactionFromSmarts(sma)
            rxn.Initialize()
            rxns.append((sma, rxn))
        except Exception:
            continue
    for sma, rxn in rxns:
        partners = [rxns[rng.randrange(len(rxns))] for _ in range(4)] + [(sma, rxn)]
        for qsma, q in partners:
            try:
                found = R.HasReactionSubstructMatch(rxn, q, includeAgents=False)
            except Exception:
                continue
            lines.append(f"{sma}\t{qsma}")
            expected.append(found)
    outs = zchem_lines(args, ["has-match"], lines, tmp)
    for line, exp, out in zip(lines, expected, outs):
        if out not in ("0", "1"):
            tally.add("z_fail", line)
        elif (out == "1") == exp:
            tally.add("same")
        else:
            tally.add("differ", f"{line}: rdkit {exp}, zchem {out}")
    return tally


def canon_any(smi: str) -> str:
    m = Chem.MolFromSmiles(smi)
    if m is None:
        m = Chem.MolFromSmiles(smi, sanitize=False)
        if m is None:
            return "!" + smi
        return "?" + Chem.MolToSmiles(m)
    return Chem.MolToSmiles(m)


def util_side_chains(args, eq: Equivalence, reactions, tmp: Path) -> Tally:
    tally = Tally("side_chains")
    lines = []
    expected = []
    for _, sma in reactions:
        rxn = R.ReactionFromSmarts(sma)
        try:
            rxn.Initialize()
            if rxn.Validate()[0]:
                continue
        except Exception:
            continue
        for tup in eq.tuples_for(rxn)[:2]:
            try:
                sets = rxn.RunReactants(tuple(tup), 1000)
            except Exception:
                continue
            if len(sets) >= 1000:
                continue
            items = []
            ok = True
            for ps in sets:
                parts = []
                for p in ps:
                    side = R.ReduceProductToSideChains(p, True)
                    try:
                        Chem.SanitizeMol(side)
                        parts.append(canon_any(Chem.MolToSmiles(side)) if side.GetNumAtoms() else "")
                    except Exception:
                        ok = False
                items.append(tuple(parts))
            if not ok:
                continue
            lines.append("\t".join([sma] + [Chem.MolToSmiles(m) for m in tup]))
            expected.append(sorted(items))
    outs = zchem_lines(args, ["side-chains", "--smiles-dialect", "rdkit"], lines, tmp)
    for line, exp, out in zip(lines, expected, outs):
        sets = re.findall(r"\{([^}]*)\}", out)
        got = sorted(tuple(canon_any(x) if x else "" for x in st.split("|")) for st in sets)
        if not sets and exp:
            tally.add("z_fail", line)
        elif got == exp:
            tally.add("same")
        elif sorted(tuple(map(without_dummy_stereo, x)) for x in got) == sorted(
            tuple(map(without_dummy_stereo, x)) for x in exp
        ):
            tally.add("dummy_stereo", line)
        else:
            tally.add("differ", f"{line}: {exp[:3]} vs {got[:3]} -> {out}")
    return tally


def without_dummy_stereo(smi: str) -> str:
    """The side chains with the stereo marks next to attachment points
    removed: RDKit keeps the chiral tag of a centre whose bond to the
    template is replaced by one to a dummy atom at the end of its bond list,
    so the configuration it reports depends on where that bond was."""
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return smi
    for a in m.GetAtoms():
        if any(n.GetAtomicNum() == 0 for n in a.GetNeighbors()):
            a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for b in m.GetBonds():
        if b.GetBondType() == Chem.BondType.DOUBLE:
            ends = (b.GetBeginAtom(), b.GetEndAtom())
            if any(n.GetAtomicNum() == 0 for e in ends for n in e.GetNeighbors()):
                b.SetStereo(Chem.BondStereo.STEREONONE)
                for e in ends:
                    for nb in e.GetBonds():
                        if nb.GetBondType() == Chem.BondType.SINGLE:
                            nb.SetBondDir(Chem.BondDir.NONE)
    return Chem.MolToSmiles(Chem.RemoveHs(m, sanitize=False))


def part_utils(args, eq: Equivalence, reactions, files, tmp: Path) -> list[Tally]:
    smarts_list = [s for _, s in reactions]
    tallies = util_ops(args, eq, smarts_list, files, tmp)
    tallies += util_reacting(args, smarts_list, tmp)
    tallies.append(util_roles(args, eq, smarts_list, tmp))
    tallies.append(util_has_match(args, smarts_list, tmp))
    tallies.append(util_side_chains(args, eq, reactions, tmp))
    return tallies


# ---------------------------------------------------------------------------
# Fingerprints

FP_TYPES = {
    "atompair": "AtomPairFP",
    "torsion": "TopologicalTorsion",
    "morgan": "MorganFP",
    "rdkit": "RDKitFP",
    "pattern": "PatternFP",
}


def rdkit_fp(rxn, structural: bool, fp_type: str | None):
    if fp_type is None:
        fp = (
            R.CreateStructuralFingerprintForReaction(rxn)
            if structural
            else R.CreateDifferenceFingerprintForReaction(rxn)
        )
    else:
        base = (True, 0.2, 1, 1, 4096) if structural else (True, 0.0, 10, 1, 2048)
        params = R.ReactionFingerprintParams(*base, getattr(R.FingerprintType, FP_TYPES[fp_type]))
        fp = (
            R.CreateStructuralFingerprintForReaction(rxn, params)
            if structural
            else R.CreateDifferenceFingerprintForReaction(rxn, params)
        )
    if structural:
        return " ".join(str(b) for b in fp.GetOnBits())
    return " ".join(f"{k}:{v}" for k, v in sorted(fp.GetNonzeroElements().items()))


def part_fp(args, reactions: list[str], smiles_list: list[str], files, tmp: Path) -> list[Tally]:
    variants = [
        ("difference", False, None),
        ("structural", True, None),
        ("difference_torsion", False, "torsion"),
        ("difference_morgan", False, "morgan"),
        ("structural_atompair", True, "atompair"),
        ("structural_torsion", True, "torsion"),
        ("structural_morgan", True, "morgan"),
        ("structural_rdkit", True, "rdkit"),
    ]
    inputs = [("smarts", reactions), ("smiles", smiles_list)]
    tallies = []
    for name, structural, fp_type in variants:
        tally = Tally("fp_" + name)
        flags = ["fp"] + (["--structural"] if structural else []) + (["--fp-type", fp_type] if fp_type else [])
        for kind, texts in inputs:
            outs = zchem_lines(
                args,
                flags + (["--from", "smiles"] if kind == "smiles" else []),
                texts,
                tmp,
            )
            for text, out in zip(texts, outs):
                try:
                    rxn = R.ReactionFromSmarts(text, useSmiles=kind == "smiles")
                    ref = rdkit_fp(rxn, structural, fp_type)
                except Exception:
                    tally.add("rd_error")
                    continue
                if out == ref:
                    tally.add("same")
                else:
                    tally.add("differ", f"{kind} {text}")
        if files:
            blocks = [t for _, t in files]
            res = zchem_rxn(args.zchem, flags + ["--from", "rdf"], make_rdf(blocks), tmp)
            outs = res.stdout.split("\n")
            for i, (fname, block) in enumerate(files):
                try:
                    ref = rdkit_fp(R.ReactionFromRxnBlock(block), structural, fp_type)
                except Exception:
                    tally.add("rd_error")
                    continue
                out = outs[i] if i < len(outs) else ""
                if out == ref:
                    tally.add("same")
                else:
                    tally.add("differ", f"file {fname}")
        tallies.append(tally)
    return tallies


# ---------------------------------------------------------------------------
# Enumeration

ENUM_REACTIONS = [
    ("amide coupling", "[C:1](=[O:2])[OH].[N;!H0;!$(NC=O):3]>>[C:1](=[O:2])[N:3]"),
    ("Suzuki coupling", "[c:1][Cl,Br,I].[c:2][B](O)O>>[c:1]-[c:2]"),
    ("reductive amination", "[CH1:1](=O).[NX3;H2,H1;!$(NC=O):2]>>[CH2:1][N:2]"),
    (
        "esterification",
        "[C:1](=[O:2])[OH].[OH:3][C;!$(C=O):4]>>[C:1](=[O:2])[O:3][C:4]",
    ),
    (
        "sulfonamide",
        "[S:1](=[O:2])(=[O:3])Cl.[N;!H0;!$(NC=O):4]>>[S:1](=[O:2])(=[O:3])[N:4]",
    ),
]


def product_text(ps) -> str:
    out = []
    for p in ps:
        p = Chem.Mol(p)
        try:
            Chem.SanitizeMol(p)
            out.append(Chem.MolToSmiles(p))
        except Exception:
            out.append("!")
    return ".".join(out)


def zchem_products(text: str) -> str:
    return ".".join(x if x == "!" else (canonical_or(x)) for x in text.split(".")) if text else ""


def canonical_or(smi: str) -> str:
    m = Chem.MolFromSmiles(smi)
    return Chem.MolToSmiles(m) if m is not None else "?" + smi


def building_blocks(rxn, mols: list[cr.Molecule], per_list: int, seed: int, extra: int):
    """For each template: `per_list` matching molecules and `extra` that do
    not match (EnumerateLibrary drops those), in a fixed shuffled order."""
    rng = cr.random.Random(seed)
    lists = []
    for templ in rxn.GetReactants():
        order = list(range(len(mols)))
        rng.shuffle(order)
        match, other = [], []
        for i in order:
            m = mols[i].mol
            if m.GetNumAtoms() > 30:
                continue
            if m.HasSubstructMatch(templ):
                if len(match) < per_list:
                    match.append(m)
            elif len(other) < extra:
                other.append(m)
            if len(match) >= per_list and len(other) >= extra:
                break
        lst = match + other
        rng.shuffle(lst)
        lists.append(lst)
    return lists


def write_list(tmp: Path, name: str, lst) -> Path:
    path = tmp / name
    path.write_text("".join(Chem.MolToSmiles(m) + "\n" for m in lst))
    return path


def zchem_enumerate(args, sma: str, paths: list[Path], extra: list[str]) -> list[tuple[int, tuple, str]]:
    res = subprocess.run(
        [
            args.zchem,
            "rxn",
            "enumerate",
            "--smiles-dialect",
            "rdkit",
            "--reaction",
            sma,
            *extra,
            *map(str, paths),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    out = []
    for line in res.stdout.splitlines():
        step, picks, prods = (line.split("\t") + ["", ""])[:3]
        out.append((int(step), tuple(int(x) for x in picks.split(",")), prods))
    return out


class ZCanon:
    """Products compared in zchem's canonical SMILES: RDKit's SMILES read in
    RDKit's dialect (a three-coordinate centre with a ring-closure digit,
    see `--smiles-dialect`), zchem's as written."""

    def __init__(self, args, tmp: Path):
        self.args = args
        self.tmp = tmp

    def run(self, texts: list[str], dialect: bool) -> list[str]:
        todo = [t for t in texts if t and "!" not in t]
        extra = ["--smiles-dialect", "rdkit"] if dialect else []
        out = cr.zchem_canon(self.args.zchem, todo, self.tmp, extra) if todo else []
        table = dict(zip(todo, out))
        return [table.get(t, t) for t in texts]


def part_enum(args, mols: list[cr.Molecule], tmp: Path) -> list[Tally]:
    zc = ZCanon(args, tmp)
    from rdkit.Chem import AllChem as AC

    t_all = Tally("enum_all")
    t_strat = {k: Tally("enum_" + k) for k in ("cartesian", "random", "random_all_bbs")}
    for name, sma in ENUM_REACTIONS:
        rxn = AC.ReactionFromSmarts(sma)
        rxn.Initialize()
        lists = building_blocks(rxn, mols, args.enum_size, args.seed, 3)
        kept = [
            [i for i, m in enumerate(lst) if m.HasSubstructMatch(templ, useChirality=True)]
            for lst, templ in zip(lists, rxn.GetReactants())
        ]
        # RDKit's random strategies crash on an empty list.
        if any(not k for k in kept):
            continue
        paths = [write_list(tmp, f"bb{i}.smi", lst) for i, lst in enumerate(lists)]
        # Every combination (EnumerateLibraryFromReaction).
        rd_items = []
        for prods, reactants in AC.EnumerateLibraryFromReaction(rxn, lists, returnReactants=True):
            picks = tuple(next(i for i, m in enumerate(lst) if m is r) for lst, r in zip(lists, reactants))
            rd_items.append((picks, product_text(prods)))
        expected = Counter(zip([p for p, _ in rd_items], zc.run([t for _, t in rd_items], True)))
        z_items = [(p, t) for _, p, t in zchem_enumerate(args, sma, paths, [])]
        got = Counter(zip([p for p, _ in z_items], zc.run([t for _, t in z_items], False)))
        if got == expected:
            t_all.add("same")
        else:
            missing = list((expected - got).items())[:2]
            extra_ = list((got - expected).items())[:2]
            t_all.add("differ", f"{name}: rdkit only {missing}, zchem only {extra_}")
        # The strategies of EnumerateLibrary.
        for strategy, maker in (
            ("cartesian", R.CartesianProductStrategy),
            ("random", R.RandomSampleStrategy),
            ("random_all_bbs", R.RandomSampleAllBBsStrategy),
        ):
            steps = args.enum_steps
            lib = R.EnumerateLibrary(rxn, lists, maker())
            expected_steps = []
            for _ in range(steps):
                if not lib:
                    break
                sets = lib.next()
                pos = lib.GetPosition()
                picks = tuple(k[p] for k, p in zip(kept, pos))
                expected_steps.append((picks, sorted(zc.run([product_text(ps) for ps in sets], True))))
            flag = strategy.replace("_", "-")
            out = zchem_enumerate(
                args,
                sma,
                paths,
                ["--strategy", flag, "--steps", str(len(expected_steps))],
            )
            got_steps = []
            for step, picks, text in out:
                while len(got_steps) <= step:
                    got_steps.append((picks, []))
                if text:
                    got_steps[step][1].append(text)
            got_steps = [(p, sorted(zc.run(t, False))) for p, t in got_steps]
            tally = t_strat[strategy]
            if [p for p, _ in got_steps] != [p for p, _ in expected_steps]:
                tally.add(
                    "order",
                    f"{name}: rdkit {[p for p, _ in expected_steps][:5]} zchem {[p for p, _ in got_steps][:5]}",
                )
            elif got_steps != expected_steps:
                tally.add("differ", f"{name}")
            else:
                tally.add("same")
    return [t_all, *t_strat.values()]


# ---------------------------------------------------------------------------
# Running reactions read from RXN files and reaction SMILES


def part_run(
    args,
    eq: Equivalence,
    smarts_list: list[str],
    smiles_list: list[str],
    files,
    tmp: Path,
) -> list[Tally]:
    """zchem runs the reactions it read from RXN blocks (written by RDKit
    from the SMARTS collection, and RDKit's test files) and from reaction
    SMILES; RDKit runs the reactions it read from the same text. Product
    sets are compared in zchem's canonical SMILES."""
    zc = ZCanon(args, tmp)
    cases = []
    for sma in smarts_list:
        try:
            r = R.ReactionFromSmarts(sma)
            cases.append(("rxn", R.ReactionToRxnBlock(r), lambda b: R.ReactionFromRxnBlock(b)))
        except Exception:
            pass
    for smi in smiles_list:
        cases.append(("smiles", smi, lambda t: R.ReactionFromSmarts(t, useSmiles=True)))
    for _, text in files:
        cases.append(("file", text, lambda b: R.ReactionFromRxnBlock(b)))
    tallies = {k: Tally("run_" + k) for k in ("rxn", "smiles", "file")}
    # Engine SMARTS for every case.
    blocks = [t for k, t, _ in cases if k != "smiles"]
    res = zchem_rxn(
        args.zchem,
        ["convert", "--from", "rdf", "--to", "engine"],
        make_rdf(blocks),
        tmp,
    )
    engine_blocks = res.stdout.split("\n")
    engine_smiles = zchem_lines(
        args,
        ["convert", "--from", "smiles", "--to", "engine"],
        [t for k, t, _ in cases if k == "smiles"],
        tmp,
    )
    bi = si = 0
    for kind, text, reader in cases:
        if kind == "smiles":
            engine = engine_smiles[si]
            si += 1
        else:
            engine = engine_blocks[bi] if bi < len(engine_blocks) else ""
            bi += 1
        try:
            rxn = reader(text)
            rxn.Initialize()
            if rxn.Validate()[0]:
                continue
        except Exception:
            continue
        tuples = eq.tuples_for(rxn)
        if not tuples or not engine:
            continue
        tally = tallies[kind]
        lines = []
        expected = []
        for tup in tuples:
            try:
                sets = rxn.RunReactants(tuple(tup), 1000)
            except Exception:
                continue
            if len(sets) >= 1000:
                continue
            lines.append(" ".join(Chem.MolToSmiles(m) for m in tup))
            expected.append(sorted(zc.run([product_text(ps) for ps in sets], True)))
        if not lines:
            continue
        path = tmp / "react.smi"
        path.write_text("".join(f"{x}\t{i}\n" for i, x in enumerate(lines)))
        out = subprocess.run(
            [args.zchem, "react", "--smiles-dialect", "rdkit", engine, str(path)],
            capture_output=True,
            text=True,
            check=False,
        )
        got = [[] for _ in lines]
        for line in out.stdout.splitlines():
            prods, _, idx = line.rpartition("\t")
            if idx.strip().isdigit():
                got[int(idx)].append(prods.strip())
        for line, exp, g in zip(lines, expected, got):
            g = sorted(zc.run(g, False))
            exp_ok = [x for x in exp if "!" not in x]
            if any("~" in x for x in exp):
                # A product bond of unspecified order (a query bond of the
                # product template): left out, as in compare_reactions.py.
                tally.add("rd_unspecified")
            elif g == exp:
                tally.add("same")
            elif g == sorted(exp_ok) or (len(exp_ok) < len(exp) and set(exp_ok) <= set(g)):
                tally.add("rd_unsanitizable")
            elif sorted(map(strip_stereo, g)) == sorted(map(strip_stereo, exp)):
                tally.add("stereo", f"{engine} | {line}")
            else:
                tally.add("differ", f"{engine} | {line}: rdkit {exp[:2]} zchem {g[:2]}")
    return list(tallies.values())


def strip_stereo(smi: str) -> str:
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return smi
    Chem.RemoveStereochemistry(m)
    return Chem.MolToSmiles(m)


# ---------------------------------------------------------------------------


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("smiles", type=Path)
    parser.add_argument("--brief", action="store_true", help="only print the counts")
    parser.add_argument("--limit", type=int, default=0, help="read at most N organic molecules")
    parser.add_argument("--max-heavy", type=int, default=40)
    parser.add_argument("--per-reaction", type=int, default=3, help="reactant tuples per reaction")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--rdkit-src", type=Path, default=None)
    parser.add_argument(
        "--parts",
        default="io,utils,fp,enum,run,mrv",
        help="comma-separated: io, utils, fp, enum, run, mrv",
    )
    parser.add_argument("--enum-size", type=int, default=12, help="building blocks per list")
    parser.add_argument(
        "--enum-steps",
        type=int,
        default=60,
        help="steps of each EnumerateLibrary strategy",
    )
    parser.add_argument("--zchem", default="zig-out/bin/zchem")
    args = parser.parse_args()

    mols = load_organic(args.smiles, args.limit, args.max_heavy)
    reactions = []
    for name, sma in cr.collect_reactions(args.rdkit_src):
        try:
            rxn = AllChem.ReactionFromSmarts(sma)
        except Exception:
            continue
        if rxn is None:
            continue
        reactions.append((name, sma))
    eq = Equivalence(mols, args.per_reaction, args.seed)
    named = [(n, s) for n, s in reactions if (n, s) in cr.NAMED_REACTIONS]
    smiles_list = mapped_reaction_smiles(named, mols, 2, args.seed)
    files = rdkit_test_rxn_files(args.rdkit_src)
    print(
        f"{len(mols)} organic molecules, {len(reactions)} reaction SMARTS, {len(smiles_list)} reaction SMILES, {len(files)} RXN files"
    )

    parts = set(args.parts.split(","))
    ok = True
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        if "io" in parts:
            for t in part_io(args, eq, [s for _, s in reactions], smiles_list, files, tmp):
                cols = IO_COLUMNS + (["text"] if t.name == "smiles" else [])
                print(t.line(cols))
                if not args.brief:
                    for e in t.examples:
                        print("   ", e)
                ok = ok and t.c["differ"] == 0 and t.c["z_fail"] == 0 and t.c["rd_fail"] == 0
        if "mrv" in parts:
            mrv_files = rdkit_mrv_files(args.rdkit_src)
            rxn_blocks = [text for _, text in files]
            for t in part_mrv(args, eq, [s for _, s in reactions], smiles_list, rxn_blocks, mrv_files, tmp):
                print(
                    t.line(["same", "differ", "z_fail", "rd_fail", "text", "refused", "z_wrote", "z_refused", "sgroup"])
                )
                if not args.brief:
                    for e in t.examples:
                        print("   ", e)
                ok = ok and all(t.c[c] == 0 for c in ("differ", "z_fail", "rd_fail", "z_wrote", "z_refused"))
        if "fp" in parts:
            for t in part_fp(args, [s for _, s in reactions], smiles_list, files, tmp):
                print(t.line(["same", "differ", "rd_error"]))
                if not args.brief:
                    for e in t.examples:
                        print("   ", e)
                if t.name in ("fp_difference", "fp_structural"):
                    ok = ok and t.c["differ"] == 0
        if "run" in parts:
            for t in part_run(args, eq, [s for _, s in reactions], smiles_list, files, tmp):
                print(t.line(["same", "differ", "stereo"]))
                if not args.brief:
                    for e in t.examples:
                        print("   ", e)
        if "enum" in parts:
            for t in part_enum(args, mols, tmp):
                print(t.line(["same", "differ", "order"]))
                if not args.brief:
                    for e in t.examples:
                        print("   ", e)
                ok = ok and t.c["differ"] == 0 and t.c["order"] == 0
        if "utils" in parts:
            for t in part_utils(args, eq, reactions, files, tmp):
                print(t.line(["same", "differ", "z_fail", "rd_fail", "rd_error", "rd_loss"]))
                if not args.brief:
                    for e in t.examples:
                        print("   ", e)
                ok = ok and t.c["differ"] == 0 and t.c["z_fail"] == 0 and t.c["rd_fail"] == 0
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
