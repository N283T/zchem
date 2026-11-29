#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of zchem's CDXML, Marvin (MRV) and sequence (peptide,
FASTA, HELM, DNA/RNA) readers and writers against RDKit.

Sections (`--only` picks some; the default is all):

  cdxml  every CDXML file of RDKit's test data (Code/GraphMol/test_data/CDXML,
         found under --rdkit-src): zchem's molecules against
         `MolsFromCDXMLFile`: the number of molecules, and the InChI of each,
         in order. Files RDKit cannot read are counted apart (`rd_fail`);
         `fail` is a file RDKit reads and zchem does not; `rd_drops_cip`
         are molecules where RDKit's ChemDraw reader loses CIP labels of
         the drawing. Molecules with query atoms or bonds (element lists,
         `A`/`Q`/`X`/`M`/`MH`, `any`, either-or orders, ring/chain topology)
         are also compared as queries: the SMARTS of `zchem smarts
         --from-mol` against `MolToSmarts` of RDKit's molecule
         (`queries`, `queries_differ`). Then the reactions: `zchem rxn convert --from cdxml`
         (one reaction per scheme step) against each step as drawn, read
         with RDKit's molecules (`rxn_differ`, `rxn_stereo`), and against
         `ReactionsFromCDXMLFile` where RDKit's reaction is the step as
         drawn (`rxn_rd_*`); the others are `rxn_rd_quirk`, and a model of
         RDKit's assembly has to reproduce RDKit's reactions
         (`rxn_rd_model`).
  mrv    RDKit writes `MolToMrvBlock` for the molecules of the input (ordinary
         organic molecules; 2D coordinates, and 3D for a subset); zchem reads
         the block (`read`: InChI against RDKit's reading), writes it back
         and RDKit reads that (`write`: InChI against RDKit's reading of the
         original block); `read_cage` and `write_cage` are the ones whose
         InChI is RDKit's without the marks on the bridgeheads of an
         achiral cage, which zchem drops ("Cage bridgeheads"). RDKit's own Marvin test files are read as well
         (`files`): those with S-groups (`role=` molecules: superatoms,
         multiple, multicenter, SRU, data and the others) give RDKit's atoms
         after `prepSgroupsForRDKit` (`files_sgroup`), those with query
         bonds the SMARTS of RDKit's molecule (`files_query`; `zchem smarts
         --from-mol`). Files RDKit cannot read are `files_rd_fail`, and
         `files_z_accepts` counts those zchem reads anyway. The files with
         S-groups are also written back (`zchem convert --in mrv --out mrv`)
         and read by RDKit, which must find the molecule and the substance
         groups it read from the original (`sgroup_write_same`; else
         `sgroup_write_differ`, `sgroup_write_mol`, `sgroup_write_unreadable`,
         `sgroup_write_fail`). For information: `sgroup_write_identical`,
         zchem's file has the elements and attributes of RDKit's
         `MolToMrvBlock` of its own reading (atom coordinates aside), and
         `sgroup_write_rd_own_unreadable`, RDKit cannot read that block of
         its own.
  seq    peptide sequences (all residues, length 1-30, both flavors), FASTA,
         HELM (cyclic, disulfide bridged, D residues, caps, several chains)
         and short DNA/RNA: zchem's molecule has the InChI of RDKit's
         (`read`), and the writers return the input string (`write`; and
         what RDKit's writer returns, `write_rd`).

Columns count the cases that differ; the target is 0 everywhere, the
explained classes are described in docs/rdkit-differences.md.

Usage:
    uv run scripts/compare_more_formats.py [--only cdxml,mrv,seq]
        [--zchem PATH] [--rdkit-src DIR] [--input FILE.smi] [--sample N]
        [--seed S] [--n-seq N] [--brief]
"""

from __future__ import annotations

import argparse
import random
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdCIPLabeler, rdDepictor

from compare_rdkit import cage_variants

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent


def inchi(mol: Chem.Mol | None) -> str | None:
    if mol is None:
        return None
    try:
        # The stereo of the molecule is what its marks say, not what InChI
        # would read from a drawing.
        mol = Chem.RWMol(mol)
        mol.RemoveAllConformers()
        # InChI has no dummy atoms (CDXML nicknames, R groups, queries):
        # compare them as uranium.
        for a in mol.GetAtoms():
            if a.GetAtomicNum() == 0:
                a.SetAtomicNum(92)
                a.SetNoImplicit(True)
                a.SetIsotope(0)
        return Chem.MolToInchi(mol) or None
    except Exception:  # noqa: BLE001 - InChI can fail on odd inputs
        return None


def strip_stereo(key: str | None) -> str | None:
    if key is None:
        return None
    return "/".join(p for p in key.split("/") if p[:1] not in {"b", "t", "m", "s"})


def inchi_of_smiles(smiles: str) -> str | None:
    return inchi(Chem.MolFromSmiles(smiles))


def has_query_bond(mol: Chem.Mol) -> bool:
    return any(b.HasQuery() for b in mol.GetBonds())


PT = Chem.GetPeriodicTable()


def norm_smarts(text: str) -> str:
    """What the two SMARTS writers do differently without meaning anything
    else: the default bond (single or aromatic) of an `SA` bond is nothing
    for RDKit and `-,:` for zchem; RDKit writes `[Y]` where zchem writes
    `[#39]` for the atoms outside the organic subset; zchem's queries have
    no chirality."""
    text = text.strip().replace("-,:", "")
    text = re.sub(r"\[([A-Z][a-z]?)\]", lambda m: f"[#{PT.GetAtomicNumber(m.group(1))}]", text)
    return re.sub(r"(\[#\d+)@+H?\]", r"\1]", text)


def run(zchem: str, args: list[str], text: str, check: bool = False) -> tuple[int, str, str]:
    p = subprocess.run([zchem, *args], input=text, capture_output=True, text=True)
    return p.returncode, p.stdout, p.stderr


class Report:
    def __init__(self, title: str) -> None:
        self.title = title
        self.counts: Counter[str] = Counter()
        self.examples: dict[str, list[str]] = {}

    def add(self, key: str, example: str = "") -> None:
        self.counts[key] += 1
        if example:
            ex = self.examples.setdefault(key, [])
            if len(ex) < 5:
                ex.append(example)

    def show(self, brief: bool, keys: list[str]) -> None:
        print(f"== {self.title}")
        for k in keys:
            print(f"  {k:<14}{self.counts[k]}")
        for k in self.counts.keys() - set(keys):
            print(f"  {k:<14}{self.counts[k]}")
        if not brief:
            for k, ex in self.examples.items():
                for e in ex:
                    print(f"  [{k}] {e}")


# --------------------------------------------------------------------------
# Sequences

AA = "ACDEFGHIKLMNPQRSTVWY"
# D forms the HELM writer can name (RDKit has none for D-Ile, D-Thr)
HELM_D = [
    "dA",
    "dC",
    "dD",
    "dE",
    "dF",
    "dH",
    "dK",
    "dL",
    "dM",
    "dN",
    "dP",
    "dQ",
    "dR",
    "dS",
    "dV",
    "dW",
    "dY",
]
HELM_D_ALL = HELM_D + ["dI", "dT"]
HELM_EXTRA = ["Nle", "Nva", "Orn", "seC"]


def rd_inchi(mol: Chem.Mol | None) -> str | None:
    return inchi(mol)


def zchem_smiles(zchem: str, fmt: str, flavor: int, lines: list[str]) -> list[str | None]:
    """zchem's SMILES for each record, None where it failed (one run per
    record when the batch loses lines)."""
    args = ["convert", "--in", fmt, "--out", "smi", "--flavor", str(flavor)]
    text = "\n".join(lines) + "\n"
    rc, out, _ = run(zchem, args, text)
    got = out.splitlines()
    if len(got) == len(lines):
        return [g.split("\t")[0] for g in got]
    result: list[str | None] = []
    for line in lines:
        rc, out, _ = run(zchem, args, line + "\n")
        result.append(out.split("\t")[0].strip() if out.strip() else None)
    return result


def zchem_roundtrip(zchem: str, fmt: str, flavor: int, lines: list[str]) -> list[str | None]:
    args = ["convert", "--in", fmt, "--out", fmt, "--flavor", str(flavor)]
    result: list[str | None] = []
    for line in lines:
        rc, out, _ = run(zchem, args, line + "\n")
        result.append(out if rc == 0 else None)
    return result


def check_seq(
    rep: Report,
    zchem: str,
    fmt: str,
    flavor: int,
    texts: list[str],
    expect_write: bool = True,
) -> None:
    """texts: the inputs, one record each (FASTA records contain newlines)."""
    tag = f"{fmt}{flavor}"
    lines = texts if fmt != "fasta" else texts
    if fmt == "fasta":
        # FASTA records go through one process each: they span lines
        smiles: list[str | None] = []
        for t in texts:
            rc, out, _ = run(
                zchem,
                ["convert", "--in", "fasta", "--out", "smi", "--flavor", str(flavor)],
                t,
            )
            smiles.append(out.split("\t")[0].strip() if out.strip() else None)
    else:
        smiles = zchem_smiles(zchem, fmt, flavor, lines)
    for t, s in zip(texts, smiles):
        rd = None
        if fmt == "seq":
            rd = Chem.MolFromSequence(t, flavor=flavor)
        elif fmt == "fasta":
            rd = Chem.MolFromFASTA(t, flavor=flavor)
        else:
            rd = Chem.MolFromHELM(t)
        rd_ink = rd_inchi(rd)
        if rd is None:
            rep.add("rd_fail")
            if s is not None:
                rep.add("z_accepts", f"{tag} {t!r}")
            continue
        if s is None:
            rep.add("fail", f"{tag} {t!r}")
            continue
        if inchi_of_smiles(s) != rd_ink:
            rep.add("read", f"{tag} {t!r}: {s}")
        rep.add("checked")
    if not expect_write:
        return
    back = zchem_roundtrip(zchem, fmt, flavor, texts)
    for t, b in zip(texts, back):
        if fmt == "seq":
            rd = Chem.MolFromSequence(t, flavor=flavor)
            rdw = Chem.MolToSequence(rd) if rd is not None else None
        elif fmt == "fasta":
            rd = Chem.MolFromFASTA(t, flavor=flavor)
            rdw = Chem.MolToFASTA(rd) if rd is not None else None
        else:
            rd = Chem.MolFromHELM(t)
            rdw = Chem.MolToHELM(rd) if rd is not None else None
        if rd is None:
            continue
        got = None if b is None else (b if fmt == "fasta" else b.strip("\n"))
        if rdw == "":
            rdw = None
        if got != rdw:
            rep.add("write_rd", f"{tag} {t!r}: zchem {got!r} rdkit {rdw!r}")
        if got != t.strip("\n") and got != t:
            rep.add("write", f"{tag} {t!r}: zchem {got!r}")


def random_helm(rng: random.Random) -> tuple[str, bool]:
    """A HELM string and whether the writer should reproduce it."""
    kind = rng.random()
    n_chains = 1 if rng.random() < 0.8 else rng.randint(2, 3)
    writable = True
    chains = []
    for c in range(n_chains):
        n = rng.randint(2, 12)
        monos = []
        for _ in range(n):
            r = rng.random()
            if r < 0.12:
                monos.append(f"[{rng.choice(HELM_D)}]")
            elif r < 0.14:
                monos.append(f"[{rng.choice(HELM_EXTRA)}]")
            else:
                monos.append(rng.choice(AA))
        body = ".".join(monos)
        if c == 0 and rng.random() < 0.15:
            body = "[ac]." + body
        if rng.random() < 0.15:
            body = body + ".[am]"
        chains.append(body)
    helm = "|".join(f"PEPTIDE{i + 1}{{{c}}}" for i, c in enumerate(chains))
    conns = []
    if n_chains == 1 and kind < 0.3 and "[am]" not in chains[0] and "[ac]" not in chains[0]:
        # cyclic: bond from the N of the first to the C of the last
        n = chains[0].count(".") + 1
        conns.append(f"PEPTIDE1,PEPTIDE1,1:R1-{n}:R2")
    if kind > 0.6:
        # disulfide bridges between cysteines of the same peptide
        pos = [i + 1 for i, m in enumerate(chains[0].split(".")) if m == "C"]
        if len(pos) >= 2 and "[ac]" not in chains[0]:
            a, b = rng.sample(pos, 2)
            conns.append(f"PEPTIDE1,PEPTIDE1,{a}:R3-{b}:R3")
    return f"{helm}${'|'.join(conns)}$$$", writable


def sequences(args: argparse.Namespace, rep: Report) -> None:
    rng = random.Random(args.seed)
    zchem = args.zchem
    n = args.n_seq
    # flavor 0: upper case residues
    peps = ["".join(rng.choice(AA) for _ in range(rng.randint(1, 30))) for _ in range(n)]
    check_seq(rep, zchem, "seq", 0, peps)
    # flavor 1: lower case D residues ('g' reads as glycine and writes 'G')
    mixed = []
    for _ in range(n):
        s = "".join(rng.choice(AA) for _ in range(rng.randint(1, 30)))
        mixed.append("".join(c.lower() if (rng.random() < 0.3 and c != "G") else c for c in s))
    check_seq(rep, zchem, "seq", 1, mixed)
    # FASTA
    fasta = [f">p{i}\n{p}\n" for i, p in enumerate(peps[: max(1, n // 4)])]
    check_seq(rep, zchem, "fasta", 0, fasta)
    fasta1 = [f">q{i}\n{p}\n" for i, p in enumerate(mixed[: max(1, n // 4)])]
    check_seq(rep, zchem, "fasta", 1, fasta1)
    # HELM
    helms = []
    for _ in range(n):
        h, _ = random_helm(rng)
        helms.append(h)
    check_seq(rep, zchem, "helm", 0, helms)
    # D residues the writer cannot name (D-Ile, D-Thr): reading only
    d_only = [
        "PEPTIDE1{"
        + ".".join(rng.choice(["A", "[dI]", "[dT]", "G", "[Abu]", "[Sar]", "[Glp]"]) for _ in range(rng.randint(2, 6)))
        + "}$$$$"
        for _ in range(max(10, n // 10))
    ]
    check_seq(rep, zchem, "helm", 0, d_only, expect_write=False)
    # nucleic acids: RNA 2-5, DNA 6-9
    for flavor in range(2, 10):
        alpha = "ACGU" if flavor < 6 else "ACGT"
        nas = ["".join(rng.choice(alpha) for _ in range(rng.randint(1, 12))) for _ in range(max(10, n // 10))]
        check_seq(rep, zchem, "seq", flavor, nas)
    # nucleic acids in HELM
    for dna in (False, True):
        nas = []
        for _ in range(max(10, n // 10)):
            k = rng.randint(1, 8)
            sugar = "[dR]" if dna else "R"
            alpha = "ACGT" if dna else "ACGU"
            units = [f"{sugar}({rng.choice(alpha)})" for _ in range(k)]
            body = "P.".join(units) if rng.random() < 0.5 else "P".join(units)
            body = ".".join(units[:1])
            for u in units[1:]:
                body += "P." + u
            if rng.random() < 0.3:
                body = "P." + body
            if rng.random() < 0.3:
                body = body + "P"
            nas.append(f"RNA1{{{body}}}$$$$")
        check_seq(rep, zchem, "helm", 0, nas)


# --------------------------------------------------------------------------
# Marvin


def mrv_input_molecules(path: Path, sample: int, seed: int) -> list[str]:
    allowed = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
    rng = random.Random(seed)
    lines = []
    seen = set()
    with path.open() as fh:
        for line in fh:
            parts = line.split()
            if not parts or parts[0] in seen:
                continue
            seen.add(parts[0])
            lines.append(parts[0])
    rng.shuffle(lines)
    out = []
    for smi in lines:
        mol = Chem.MolFromSmiles(smi)
        if mol is None or mol.GetNumAtoms() < 2 or mol.GetNumAtoms() > 50:
            continue
        if any(a.GetAtomicNum() not in allowed or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
            continue
        if len(Chem.GetMolFrags(mol)) > 1:
            continue
        out.append(smi)
        if len(out) >= sample:
            break
    return out


def split_documents(text: str) -> list[str]:
    docs = []
    for part in text.split("<?xml")[1:]:
        docs.append("<?xml" + part)
    return docs


def mrv_section(args: argparse.Namespace, rep: Report) -> None:
    zchem = args.zchem
    smis = mrv_input_molecules(Path(args.input), args.sample, args.seed)
    blocks: list[tuple[str, str, str]] = []  # (kind, smiles, block)
    for k, smi in enumerate(smis):
        mol = Chem.MolFromSmiles(smi)
        for kind in ("2d", "3d"):
            if kind == "3d":
                if k % 6 != 0:
                    continue
                m3 = Chem.AddHs(mol)
                if AllChem.EmbedMolecule(m3, randomSeed=42) != 0:
                    continue
                m3 = Chem.RemoveHs(m3)
                m = m3
            else:
                m = Chem.Mol(mol)
                rdDepictor.SetPreferCoordGen(False)
                rdDepictor.Compute2DCoords(m)
                Chem.WedgeMolBonds(m, m.GetConformer())
            try:
                blk = Chem.MolToMrvBlock(m)
            except Exception:  # noqa: BLE001
                rep.add("rd_write_fail", smi)
                continue
            blocks.append((kind, smi, blk))
    with tempfile.TemporaryDirectory() as d:
        for kind, smi, blk in blocks:
            path = Path(d) / "m.mrv"
            path.write_text(blk)
            ref = Chem.MolFromMrvBlock(blk)
            ref_ink = inchi(ref)
            rc, out, err = run(zchem, ["convert", "--in", "mrv", "--out", "smi"], blk)
            if rc != 0 or not out.strip():
                rep.add(f"fail_{kind}", f"{smi}: {err.strip()[:100]}")
                continue
            if ref is None:
                rep.add("rd_fail")
                continue
            zsmi = out.split("\t")[0].strip()
            # The marks on the bridgeheads of an achiral cage, which zchem
            # drops ("Cage bridgeheads" in docs/rdkit-differences.md).
            cage_inks = {inchi(v) for v in cage_variants(ref)} if ref_ink is not None else set()
            z_ink = inchi_of_smiles(zsmi)
            if z_ink != ref_ink and z_ink in cage_inks:
                rep.add(f"read_cage_{kind}", f"{smi}: zchem {zsmi}")
            elif z_ink != ref_ink:
                rep.add(f"read_{kind}", f"{smi}: zchem {zsmi}")
            rc, out2, err = run(zchem, ["convert", "--in", "mrv", "--out", "mrv"], blk)
            if rc != 0 or "<MChemicalStruct" not in out2:
                rep.add(f"write_fail_{kind}", f"{smi}: {err.strip()[:100]}")
                continue
            back = Chem.MolFromMrvBlock(out2)
            if back is None:
                rep.add(f"rd_unreadable_{kind}", smi)
                continue
            back_ink = inchi(back)
            if back_ink != ref_ink and back_ink in cage_inks:
                rep.add(f"write_cage_{kind}", f"{smi}")
            elif back_ink != ref_ink:
                rep.add(f"write_{kind}", f"{smi}")
            rep.add(f"checked_{kind}")
    # RDKit's own test files
    mdir = Path(args.rdkit_src) / "Code/GraphMol/MarvinParse/test_data"
    for f in sorted(mdir.glob("*.mrv")):
        text = f.read_text(errors="replace")
        if "<reaction" in text:
            rep.add("files_skipped")
            continue
        try:
            ref = Chem.MolFromMrvFile(str(f))
        except Exception:  # noqa: BLE001
            ref = None
        rc, out, err = run(zchem, ["convert", "--in", "mrv", "--out", "smi"], text)
        if ref is None:
            rep.add("files_rd_fail")
            if rc == 0 and out.strip():
                rep.add("files_z_accepts", f.name)
            continue
        with_sgroups = "role=" in text
        if has_query_bond(ref):
            # Query bonds: the query as RDKit's molecule has it.
            rc, out, err = run(zchem, ["smarts", "--from-mol", str(f)], "")
            if rc != 0:
                rep.add("files_fail", f"{f.name}: {err.strip()[:100]}")
            elif norm_smarts(out) != norm_smarts(Chem.MolToSmarts(ref)):
                rep.add("files_query_differ", f"{f.name}: zchem {out.strip()} rdkit {Chem.MolToSmarts(ref)}")
            else:
                rep.add("files_query")
            continue
        if rc == 0 and ref.GetNumAtoms() == 0:
            rep.add("files_checked")
            continue
        if rc != 0 or not out.strip():
            rep.add("files_fail", f"{f.name}: {err.strip()[:100]}")
            continue
        if inchi_of_smiles(out.split("\t")[0].strip()) != inchi(ref):
            rep.add("files_differ", f.name)
        rep.add("files_checked")
        if with_sgroups:
            rep.add("files_sgroup")
            sgroups_written(zchem, f, ref, rep)


MRV_COORDS = {"x2", "y2", "x3", "y3", "z3"}


def mrv_shape(e: ET.Element) -> tuple:
    """An element of a Marvin document without the atoms' coordinates."""
    tag = e.tag.split("}")[-1]
    attrs = {k: v for k, v in e.attrib.items() if not (tag == "atom" and k in MRV_COORDS) and "schemaLocation" not in k}
    return (tag, tuple(sorted(attrs.items())), tuple(mrv_shape(c) for c in e))


def substance_groups(mol: Chem.Mol) -> list[tuple]:
    """The substance groups of a molecule as RDKit keeps them: type, label
    and the like, and the atoms as sorted elements. Hydrogen atoms are left
    out (RDKit keeps one bonded across a superatom boundary, zchem does
    not), and so are the bonds of a superatom, which are those bonds."""
    out = []
    for g in Chem.GetMolSubstanceGroups(mol):
        props = g.GetPropsAsDict()
        kind = props.get("TYPE", "")
        own = tuple(
            (k, str(list(props[k])) if k == "DATAFIELDS" else str(props[k]))
            for k in ("LABEL", "MULT", "CONNECT", "FIELDNAME", "DATAFIELDS", "UNITS", "QUERYTYPE", "QUERYOP")
            if k in props
        )

        # An R group atom with number 0 is `*` in zchem, which keeps the
        # number as the isotope of a dummy atom (`R0` in RDKit).
        def symbol(i: int) -> str:
            atom = mol.GetAtomWithIdx(i)
            return "*" if atom.GetAtomicNum() == 0 else atom.GetSymbol()

        symbols = sorted(symbol(i) for i in g.GetAtoms())
        parents = sorted(symbol(i) for i in g.GetParentAtoms())
        bonds = len(list(g.GetBonds())) if kind in ("SRU", "COP", "MOD") else 0
        out.append((kind, own, tuple(x for x in symbols if x != "H"), tuple(x for x in parents if x != "H"), bonds))
    return sorted(out)


def sgroups_written(zchem: str, f: Path, ref: Chem.Mol, rep: Report) -> None:
    """`zchem convert --in mrv --out mrv` keeps the S-groups: RDKit reads
    zchem's file and must find the molecule and the substance groups it
    read from the original."""
    rc, out, err = run(zchem, ["convert", "--in", "mrv", "--out", "mrv", str(f)], "")
    if rc != 0:
        rep.add("sgroup_write_fail", f"{f.name}: {err.strip()[:100]}")
        return
    try:
        back = Chem.MolFromMrvBlock(out)
    except Exception:  # noqa: BLE001
        back = None
    try:
        rd_text = Chem.MolToMrvBlock(ref)
    except Exception:  # noqa: BLE001
        rd_text = None
    if back is None:
        rep.add("sgroup_write_unreadable", f.name)
        return
    if inchi(back) != inchi(ref):
        rep.add("sgroup_write_mol", f.name)
    elif substance_groups(back) != substance_groups(ref):
        rep.add("sgroup_write_differ", f"{f.name}: zchem {substance_groups(back)} rdkit {substance_groups(ref)}")
    else:
        rep.add("sgroup_write_same")
    if rd_text is None:
        return
    # RDKit's own writing of what it read, for information.
    try:
        if mrv_shape(ET.fromstring(rd_text)) == mrv_shape(ET.fromstring(out)):
            rep.add("sgroup_write_identical")
    except ET.ParseError:
        pass
    try:
        own = Chem.MolFromMrvBlock(rd_text)
    except Exception:  # noqa: BLE001
        own = None
    if own is None:
        rep.add("sgroup_write_rd_own_unreadable", f.name)


# --------------------------------------------------------------------------
# CDXML


CIP_LETTERS = {"R", "S", "r", "s"}


def cdxml_fragments(path: Path) -> list[ET.Element]:
    """The top-level fragments of a CDXML document, in document order."""
    out: list[ET.Element] = []

    def walk(node: ET.Element) -> None:
        for c in node:
            if c.tag == "fragment":
                out.append(c)
            elif c.tag != "scheme":
                walk(c)

    try:
        root = ET.parse(path).getroot()
    except ET.ParseError:
        return []
    for page in root.findall("page"):
        walk(page)
    return out


def drawn_cip_labels(frag: ET.Element) -> int:
    """Atoms ChemDraw labels R, S, r or s (`AS` with `Geometry="Tetrahedral"`)."""
    return sum(
        1
        for n in frag.iter("n")
        if n.get("Geometry") == "Tetrahedral"
        and n.get("AS") in CIP_LETTERS
        and n.get("NodeType") != "ExternalConnectionPoint"
    )


def cip_label_count(mol: Chem.Mol | None) -> int:
    if mol is None:
        return -1
    mol = Chem.Mol(mol)
    rdCIPLabeler.AssignCIPLabels(mol)
    return sum(1 for a in mol.GetAtoms() if a.HasProp("_CIPCode") and a.GetProp("_CIPCode") in CIP_LETTERS)


# A ChemDraw atom restriction as an attribute of a node (the DTD at the top
# of a file names them without a value).
CDX_RESTRICTION = re.compile(
    r"\b(?:RingBondCount|UnsaturatedBonds|SubstituentsExactly|SubstituentsUpTo|FreeSites|ImplicitHydrogens)"
    r'="(?!Unspecified"|no")'
)


def cdxml_section(args: argparse.Namespace, rep: Report) -> None:
    zchem = args.zchem
    ddir = Path(args.rdkit_src) / "Code/GraphMol/test_data/CDXML"
    files = sorted(ddir.rglob("*.cdxml"))
    for f in files:
        try:
            ref = Chem.MolsFromCDXMLFile(str(f))
        except Exception:  # noqa: BLE001
            ref = None
        if ref is None:
            rep.add("rd_fail", f.name)
            continue
        ref_inchis = [inchi(m) for m in ref]
        rc, out, err = run(
            zchem,
            ["convert", "--in", "cdxml", "--out", "smi"],
            f.read_text(errors="replace"),
        )
        if "not supported" in err:
            rep.add("unsupported", f"{f.name}: {err.strip()[:120]}")
            continue
        if "InvalidXml" in err and not ref_inchis:
            rep.add("checked")
            continue
        if rc not in (0, 2) or "BadFormat" in err or "InvalidXml" in err:
            rep.add("fail", f"{f.name}: {err.strip()[:120]}")
            continue
        zs = [line.split("\t")[0].strip() for line in out.splitlines() if line.strip()]
        if len(zs) != len(ref_inchis):
            rep.add("count", f"{f.name}: zchem {len(zs)} rdkit {len(ref_inchis)}")
            continue
        # As queries. RDKit reads query atoms and bonds always, and
        # ChemDraw's atom restrictions (ring bonds, substituents,
        # unsaturation, implicit hydrogens) only with `parseQueries`, which
        # also makes queries of the atoms next to explicit hydrogen atoms
        # (`mergeQueryHs`). zchem reads the restrictions and removes the
        # hydrogens as in a molecule, so a file with restrictions is
        # compared with RDKit's `parseQueries` reading, any other with the
        # default one.
        qref = list(ref)
        if CDX_RESTRICTION.search(f.read_text(errors="replace")):
            params = Chem.CDXMLParserParams()
            params.parseQueries = True
            try:
                qref = list(Chem.MolsFromCDXMLFile(str(f), params))
                rep.add("queries_restricted")
            except Exception:  # noqa: BLE001
                qref = []
        query_mols = [
            i
            for i, m in enumerate(qref)
            if m.GetNumAtoms() and (any(a.HasQuery() for a in m.GetAtoms()) or has_query_bond(m))
        ]
        if query_mols and len(qref) == len(ref_inchis):
            rc_q, out_q, err_q = run(zchem, ["smarts", "--from-mol", str(f)], "")
            zq = out_q.splitlines()
            if rc_q != 0 or len(zq) != len(qref):
                rep.add("queries_fail", f"{f.name}: {err_q.strip()[:100]} ({len(zq)} lines for {len(qref)} molecules)")
            else:
                for i in query_mols:
                    rd_smarts = Chem.MolToSmarts(qref[i])
                    if norm_smarts(zq[i]) == norm_smarts(rd_smarts):
                        rep.add("queries")
                    elif any(b.HasProp("_MolFileBondEndPts") for b in qref[i].GetBonds()):
                        # A bond to any of several atoms (variable
                        # attachment), which zchem reads as drawn.
                        rep.add("queries_varattach", f"{f.name}: molecule {i}: zchem {zq[i]} rdkit {rd_smarts}")
                    else:
                        rep.add("queries_differ", f"{f.name}: molecule {i}: zchem {zq[i]} rdkit {rd_smarts}")
        bad = [i for i, (z, r) in enumerate(zip(zs, ref_inchis)) if inchi_of_smiles(z) != r]
        if bad:
            # Without the stereo layers: a difference in the graph or the
            # hydrogens, not only in the stereo.
            graph = [i for i in bad if strip_stereo(inchi_of_smiles(zs[i])) != strip_stereo(ref_inchis[i])]
            # Stereo differences where zchem's molecule carries every CIP
            # label of the drawing and RDKit's fewer: RDKit's ChemDraw
            # reader loses the labels of atoms next to a joined nickname
            # once another atom took its tag from the bond ordering (see
            # "CDXML" in docs/rdkit-differences.md).
            # RDKit keeps the id of each molecule's fragment.
            frags = {fr.get("id"): fr for fr in cdxml_fragments(f)}
            dropped = []
            for i in bad:
                frag = frags.get(str(ref[i].GetPropsAsDict().get("CDX_FRAG_ID")))
                if i not in graph and frag is not None:
                    want = drawn_cip_labels(frag)
                    if cip_label_count(Chem.MolFromSmiles(zs[i])) == want > cip_label_count(ref[i]):
                        dropped.append(i)
            stereo = [i for i in bad if i not in graph and i not in dropped]
            if graph:
                rep.add("differ_graph", f"{f.name}: molecules {graph}")
            if stereo:
                rep.add("differ_stereo", f"{f.name}: molecules {stereo}")
            if dropped:
                rep.add("rd_drops_cip", f"{f.name}: molecules {dropped}")
            rep.counts["molecules_total"] += len(zs)
            rep.counts["molecules_differ"] += len(bad)
            rep.counts["molecules_stereo_only"] += len(stereo)
            rep.counts["molecules_rd_drops_cip"] += len(dropped)
            continue
        rep.add("checked")
        rep.counts["molecules_total"] += len(zs)


# Reactions: a reaction is compared as, per role, the sorted list of its
# templates, each the InChI of the template (with and without the stereo
# layers) and its atoms with their map numbers.

ROLES = ("reactants", "agents", "products")


def template_key(smiles_parts: list[str]) -> tuple[str, str, tuple[tuple[str, int], ...]]:
    mols = [Chem.MolFromSmiles(s) for s in smiles_parts]
    if any(m is None for m in mols):
        return ("?", "?", ())
    key = inchi_of_smiles(".".join(smiles_parts)) or "?"
    maps = tuple(sorted((a.GetSymbol(), a.GetAtomMapNum()) for m in mols for a in m.GetAtoms() if a.GetAtomMapNum()))
    return (key, strip_stereo(key) or "?", maps)


Reaction = dict[str, list[tuple[str, str, tuple[tuple[str, int], ...]]]]


def reaction_of(templates: dict[str, list[list[str]]]) -> Reaction:
    # Reaction SMILES writes an agent of several fragments without
    # parentheses, so agents are compared fragment by fragment.
    agents = [[p] for t in templates["agents"] for s in t for p in s.split(".")]
    return {role: sorted(template_key(t) for t in (agents if role == "agents" else templates[role])) for role in ROLES}


def split_top(text: str, sep: str) -> list[str]:
    """Splits at `sep` outside parentheses."""
    parts, depth, start = [], 0, 0
    for i, c in enumerate(text):
        if c == "(":
            depth += 1
        elif c == ")":
            depth -= 1
        elif c == sep and depth == 0:
            parts.append(text[start:i])
            start = i + 1
    parts.append(text[start:])
    return parts


def zchem_reaction(line: str) -> Reaction:
    sections = line.strip().split(">")
    templates: dict[str, list[list[str]]] = {}
    for role, section in zip(ROLES, sections):
        out = []
        for t in split_top(section, ".") if section else []:
            if t.startswith("(") and t.endswith(")"):
                t = t[1:-1]
            out.append(t.split("."))
        templates[role] = out
    return reaction_of(templates)


def rdkit_reaction_templates(rxn) -> Reaction:  # noqa: ANN001 - rdChemReactions.ChemicalReaction
    templates: dict[str, list[list[str]]] = {"reactants": [], "agents": [], "products": []}
    for role, get in (("reactants", rxn.GetReactants), ("agents", rxn.GetAgents), ("products", rxn.GetProducts)):
        for t in get():
            templates[role].append(Chem.MolToSmiles(t).split("."))
    return reaction_of(templates)


def cdxml_steps(path: Path) -> tuple[list[tuple[int, int, dict[str, list[int]]]], dict[int, list[int]]]:
    """The steps of the reaction schemes in document order, and the
    fragments of each group (nested groups included)."""
    steps: list[tuple[int, int, dict[str, list[int]]]] = []
    groups: dict[int, list[int]] = {}

    def ints(text: str | None) -> list[int]:
        return [int(t) for t in (text or "").split()]

    def walk(node: ET.Element, stack: list[int]) -> None:
        for c in node:
            if c.tag == "fragment":
                for g in stack:
                    groups.setdefault(g, []).append(int(c.get("id", "0")))
            elif c.tag == "scheme":
                for s in c.findall("step"):
                    steps.append(
                        (
                            int(c.get("id", "0")),
                            int(s.get("id", "0")),
                            {
                                "reactants": ints(s.get("ReactionStepReactants")),
                                "agents": ints(s.get("ReactionStepObjectsAboveArrow"))
                                + ints(s.get("ReactionStepObjectsBelowArrow")),
                                "agents_below": ints(s.get("ReactionStepObjectsBelowArrow")),
                                "products": ints(s.get("ReactionStepProducts")),
                            },
                        )
                    )
            elif c.tag == "group":
                walk(c, [*stack, int(c.get("id", "0"))])
            else:
                walk(c, stack)

    try:
        root = ET.parse(path).getroot()
    except ET.ParseError:
        return [], {}
    for page in root.findall("page"):
        walk(page, [])
    return steps, groups


def cdxml_reactions(args: argparse.Namespace, rep: Report) -> None:
    """zchem's reactions (one per step) against the steps as drawn, read
    with RDKit's molecules, and RDKit's own `ReactionsFromCDXMLFile`."""
    from rdkit.Chem import rdChemReactions

    ddir = Path(args.rdkit_src) / "Code/GraphMol/test_data/CDXML"
    for f in sorted(ddir.rglob("*.cdxml")):
        steps, groups = cdxml_steps(f)
        if not steps:
            continue
        try:
            rd_rxns = rdChemReactions.ReactionsFromCDXMLFile(str(f))
            # What RDKit's reactions are made from: its molecules, as read
            # for reactions (no sanitization, hydrogens kept).
            rd_mols = Chem.MolsFromCDXMLFile(str(f), sanitize=False, removeHs=False)
        except Exception as e:  # noqa: BLE001
            rep.add("rxn_rd_fail", f"{f.name}: {e}")
            continue
        by_frag = {m.GetIntProp("CDX_FRAG_ID"): m for m in rd_mols if m.HasProp("CDX_FRAG_ID")}

        # The steps as drawn: every object of a step that is a molecule (or a
        # group of them), above and below the arrow.
        drawn: list[tuple[tuple[int, int], Reaction]] = []
        for scheme, step, lists in steps:
            templates: dict[str, list[list[str]]] = {}
            for role in ROLES:
                out = []
                for entry in lists[role]:
                    members = [by_frag[i] for i in groups.get(entry, [entry]) if i in by_frag]
                    if members:
                        out.append([Chem.MolToSmiles(m) for m in members])
                templates[role] = out
            if any(templates[r] for r in ROLES):
                drawn.append(((scheme, step), reaction_of(templates)))

        # RDKit's model: each molecule in the last step that names it, a
        # reactant role first, templates carried over from one reaction to
        # the next, agents only below the arrow. It has to reproduce RDKit's
        # reactions exactly (`rxn_rd_model`), so that `rxn_rd_quirk` below
        # only counts those effects.
        keyed: dict[tuple[int, int], list[Chem.Mol]] = {}
        for m in rd_mols:
            if m.HasProp("CDX_SCHEME_ID") and m.HasProp("CDX_STEP_ID"):
                keyed.setdefault((m.GetIntProp("CDX_SCHEME_ID"), m.GetIntProp("CDX_STEP_ID")), []).append(m)
        acc: dict[str, dict[int, list[str]]] = {r: {} for r in ROLES}
        model: list[tuple[tuple[int, int], Reaction]] = []
        for key in sorted(keyed):
            for m in keyed[key]:
                for role, prop in (
                    ("reactants", "CDX_REAGENT_ID"),
                    ("agents", "CDX_AGENT_ID"),
                    ("products", "CDX_PRODUCT_ID"),
                ):
                    if m.HasProp(prop):
                        acc[role].setdefault(m.GetIntProp(prop), []).append(Chem.MolToSmiles(m))
                        break
            model.append((key, reaction_of({r: [acc[r][i] for i in sorted(acc[r])] for r in ROLES})))
        rd = [rdkit_reaction_templates(r) for r in rd_rxns]
        if len(model) != len(rd):
            rep.add("rxn_rd_model", f"{f.name}: {len(model)} reactions in the model, RDKit {len(rd)}")
        else:
            for k, ((_, m), r) in enumerate(zip(model, rd)):
                if m != r:
                    rep.add("rxn_rd_model", f"{f.name}: reaction {k}")

        rc, out, err = run(
            args.zchem, ["rxn", "convert", "--from", "cdxml", "--to", "smiles", "--no-canonical"], f.read_text()
        )
        if rc not in (0, 2) or "cdxml:" in err:
            rep.add("rxn_fail", f"{f.name}: {err.strip()[:120]}")
            continue
        zs = [zchem_reaction(line) for line in out.splitlines()]
        if len(zs) != len(drawn):
            rep.add("rxn_count", f"{f.name}: zchem {len(zs)} as drawn {len(drawn)}")
            continue

        def compare(z: Reaction, ref: Reaction, maps: bool) -> str:
            for role in ROLES:
                if [t[1] for t in z[role]] != [t[1] for t in ref[role]]:
                    return "differ"
            for role in ROLES:
                if [t[0] for t in z[role]] != [t[0] for t in ref[role]]:
                    return "stereo"
            if maps and any(z[role] != ref[role] for role in ROLES):
                return "maps"
            return "same"

        rd_by_key = {key: r for (key, _), r in zip(model, rd)}
        for (key, d), z in zip(drawn, zs):
            rep.counts["rxn_steps"] += 1
            # Against the step as drawn (maps are RDKit's, the last step's).
            res = compare(z, d, maps=False)
            if res != "same":
                rep.add(f"rxn_{res}", f"{f.name}: step {key[1]}")
            r = rd_by_key.get(key)
            if r is None:
                rep.add("rxn_rd_quirk", f"{f.name}: step {key[1]} (no RDKit reaction)")
            elif compare(r, d, maps=False) != "same":
                rep.add("rxn_rd_quirk", f"{f.name}: step {key[1]}")
            else:
                res = compare(z, r, maps=True)
                if res == "same":
                    rep.add("rxn_rd_same")
                else:
                    rep.add(f"rxn_rd_{res}", f"{f.name}: step {key[1]}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", default="cdxml,mrv,seq")
    ap.add_argument("--zchem", default=str(ROOT / "zig-out/bin/zchem"))
    ap.add_argument("--rdkit-src", default=str(Path.home() / "ghq/github.com/rdkit/rdkit"))
    ap.add_argument("--input", default=str(ROOT / "work/ccd_openeye.smi"))
    ap.add_argument("--sample", type=int, default=3000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--n-seq", type=int, default=300)
    ap.add_argument("--brief", action="store_true")
    args = ap.parse_args()
    only = set(args.only.split(","))
    if "seq" in only:
        rep = Report("sequences")
        sequences(args, rep)
        rep.show(
            args.brief,
            ["checked", "rd_fail", "z_accepts", "fail", "read", "write", "write_rd"],
        )
    if "mrv" in only:
        rep = Report("mrv")
        mrv_section(args, rep)
        rep.show(
            args.brief,
            [
                "checked_2d",
                "checked_3d",
                "fail_2d",
                "fail_3d",
                "read_2d",
                "read_3d",
                "write_fail_2d",
                "write_fail_3d",
                "write_2d",
                "write_3d",
                "read_cage_2d",
                "read_cage_3d",
                "write_cage_2d",
                "write_cage_3d",
                "files_checked",
                "files_sgroup",
                "sgroup_write_same",
                "sgroup_write_differ",
                "sgroup_write_mol",
                "sgroup_write_unreadable",
                "sgroup_write_fail",
                "sgroup_write_identical",
                "sgroup_write_rd_own_unreadable",
                "files_query",
                "files_query_differ",
                "files_fail",
                "files_differ",
                "files_rd_fail",
                "files_z_accepts",
            ],
        )
    if "cdxml" in only:
        rep = Report("cdxml")
        cdxml_section(args, rep)
        rep.show(
            args.brief,
            [
                "checked",
                "rd_fail",
                "unsupported",
                "fail",
                "count",
                "differ_stereo",
                "differ_graph",
                "rd_drops_cip",
                "queries",
                "queries_restricted",
                "queries_differ",
                "queries_varattach",
                "queries_fail",
            ],
        )
        rep = Report("cdxml reactions")
        cdxml_reactions(args, rep)
        rep.show(
            args.brief,
            [
                "rxn_steps",
                "rxn_fail",
                "rxn_count",
                "rxn_differ",
                "rxn_stereo",
                "rxn_rd_model",
                "rxn_rd_quirk",
                "rxn_rd_same",
                "rxn_rd_differ",
                "rxn_rd_stereo",
                "rxn_rd_maps",
            ],
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
