#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of `zchem react` and `zchem standardize --normalize`
against RDKit's `ChemicalReaction` and `rdMolStandardize.Normalizer`.

Reactions. A collection of reaction SMARTS is run by both toolkits on
reactants taken from the SMILES file:

- named reactions written for this test (amide coupling, ester hydrolysis,
  Suzuki coupling, reductive amination, SN2 with inversion, Diels-Alder,
  deprotections, ring closures and openings, ...);
- the reaction collections of RDKit's Python package (RECAP, BRICS,
  heterocycle enumeration);
- with `--rdkit-src`, RDKit's normalization transforms and every string in
  its reaction tests (`testReaction.cpp`, `catch_tests.cpp`,
  `testReactionWrapper.py`) that RDKit reads as reaction SMARTS, taken from
  the release matching the installed package when the checkout has it.

For each reaction, molecules of the file that match a reactant template are
used, picked in a fixed pseudo-random order (`--per-reaction` tuples; for
several reactants the matching molecules are paired up; `--seed` gives
another choice). Reactant tuples for which RDKit raises an exception, stops
at its limit of 1000 product sets, or makes a product with a bond of
unspecified order are left out and counted.

Both results are multisets of product sets. A product set is brought to
RDKit canonical SMILES: RDKit's products sanitized, written, read back and
written again; zchem's output read by RDKit. One line of counts, per
reaction and reactant tuple:

    same           the multisets agree
    differ         they do not: must be 0
    stereo         they agree once stereo is left out: must be 0
    cage           stereo, but zchem's products are RDKit's without the
                   marks on the bridgeheads of an achiral cage, which zchem
                   drops ("Cage bridgeheads" in docs/rdkit-differences.md;
                   `compare_rdkit.cage_variants`)
    rd_rule        the difference is at stereo that RDKit sets by a rule
                   which depends on the order of atoms, and nowhere else:
                   a matched stereocentre that gains or loses a neighbour, a
                   centre created by the template with neighbours the
                   template does not mention, a double bond whose reference
                   atom leaves, a double bond the template writes without
                   directions in a reactant that is not the first (see
                   "Reactions" in docs/rdkit-differences.md). Checked by
                   changing exactly those centres and bonds in RDKit's
                   product and comparing again.
    rd_order       RDKit's own result changes when the atoms of the
                   reactants are renumbered (`--variants` tries)
    rd_template    RDKit's own result changes when the atoms of the
                   templates are written in another order
    rd_unreadable  RDKit's product cannot be sanitized or its SMILES cannot
                   be read back, and zchem made a valid molecule of that
                   product set, or left it out too (counted as same)
    z_fail         zchem could not sanitize a product that RDKit could:
                   must be 0
    dialect        the SMILES zchem wrote is read differently by RDKit (a
                   three-coordinate centre with a ring-closure digit); not a
                   difference in the reaction
    self           zchem's result changes when the reactants are written in
                   another atom order: must be 0
    self_kekule    the same, but only in the Kekule structure given to
                   aromatic bonds on a ring system that has no aromatic form
    parse          reactions only one toolkit accepts: must be 0
    validate       reactions for which the two count different numbers of
                   validation errors or warnings (`zchem react --check`
                   against `rxn.Validate()`): must be 0

Normalizer. `rdMolStandardize.Normalizer().normalize` against
`zchem standardize --normalize` on every molecule of the file, on a list of
charged and odd inputs, and on molecules of the file in which a group was
rewritten into a form the normalizer changes back (nitro groups with a
pentavalent nitrogen, sulfoxides either way, zwitterionic amides, shifted
cations; `--per-denormalization` of each kind). Columns: `same`, `differ`,
`stereo`, `rd_unreadable`, `z_fail`, `dialect` as above, and `choice`: a
transform fits at several places that compete for the same atoms, RDKit
took the product whose RDKit SMILES sorts first and zchem the one whose
zchem SMILES sorts first (same formula and charge, and zchem's result is a
molecule RDKit's normalizer leaves alone). `differ`, `stereo` and `z_fail`
must be 0.

Molecules whose plain round trip already differs between the toolkits are
left out (see compare_rdkit.py).

Details go to `OUT/STEM.reactions.tsv` and `OUT/STEM.normalize.tsv`.

Usage:
    uv run scripts/compare_reactions.py FILE.smi [--rdkit-src DIR] [--brief]
        [--limit N] [--per-reaction K] [--seed N] [--variants N]
        [--per-denormalization N] [--no-reactions] [--no-normalize]
        [--show N] [--zchem PATH] [--out DIR]
"""

from __future__ import annotations

import argparse
import random
import re
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem
from rdkit.Chem.MolStandardize import rdMolStandardize

from compare_rdkit import cage_variants

RDLogger.DisableLog("rdApp.*")

NAMED_REACTIONS = [
    ("amide coupling", "[C:1](=[O:2])[OH].[N;!H0;!$(NC=O):3]>>[C:1](=[O:2])[N:3]"),
    (
        "amide coupling, acid chloride",
        "[C:1](=[O:2])Cl.[NX3;H2,H1;!$(NC=O):3]>>[C:1](=[O:2])[N:3]",
    ),
    (
        "ester hydrolysis",
        "[C:1](=[O:2])[O:3][C;!$(C=O):4]>>[C:1](=[O:2])[OH].[OH:3][C:4]",
    ),
    (
        "esterification",
        "[C:1](=[O:2])[OH].[OH:3][C;!$(C=O):4]>>[C:1](=[O:2])[O:3][C:4]",
    ),
    ("amide hydrolysis", "[C:1](=[O:2])[N:3]>>[C:1](=[O:2])O.[N:3]"),
    ("Suzuki coupling", "[c:1][Cl,Br,I].[c:2][B](O)O>>[c:1]-[c:2]"),
    (
        "Suzuki coupling, aromatic product bond",
        "[c:1][Cl,Br,I].[c:2][B](O)O>>[c:1][c:2]",
    ),
    (
        "reductive amination",
        "[C;!$(C[O,N]):1](=O)[#6:4].[N;H2,H1;!$(NC=O):2]>>[C:1]([#6:4])[N:2]",
    ),
    (
        "reductive amination, aldehyde",
        "[CH1:1](=O).[NX3;H2,H1;!$(NC=O):2]>>[CH2:1][N:2]",
    ),
    (
        "SN2 with inversion",
        "[C@:1]([*:5])([*:6])[Cl,Br,I].[OH:2][C:3]>>[C@@:1]([*:5])([*:6])[O:2][C:3]",
    ),
    ("SN2 with inversion, short", "[C@:1][Br,Cl,I]>>[C@@:1]O"),
    ("SN2 with retention", "[C@:1][Br,Cl,I]>>[C@:1]O"),
    ("SN2, hydroxide", "[C:1][Br,Cl,I]>>[C:1]O"),
    (
        "Mitsunobu inversion",
        "[C@:1]([#6:4])([#6:5])[OH:2].[OH][C:3]=[O:6]>>[C@@:1]([#6:4])([#6:5])[O][C:3]=[O:6]",
    ),
    ("stereo destroyed", "[C@:1][OH:2]>>[C:1]=[O:2]"),
    (
        "stereo created",
        "[C:1](=[O:2])([#6:3])[#6:4]>>[C@:1]([OH:2])([#6:3])([#6:4])C#N",
    ),
    ("stereo untouched at mapped atom", "[C:1][OH:2]>>[C:1][O:2]C(C)=O"),
    (
        "Diels-Alder",
        "[C:1]=[C:2].[C:3]=[C:4][C:5]=[C:6]>>[C:1]1[C:2][C:3][C:4]=[C:5][C:6]1",
    ),
    (
        "Diels-Alder, intramolecular",
        "([C:1]=[C:2].[C:3]=[C:4][C:5]=[C:6])>>[C:1]1[C:2][C:3][C:4]=[C:5][C:6]1",
    ),
    (
        "retro Diels-Alder",
        "[C:1]1[C:2][C:3][C:4]=[C:5][C:6]1>>[C:1]=[C:2].[C:3]=[C:4][C:5]=[C:6]",
    ),
    ("Boc deprotection", "[N:1]C(=O)OC(C)(C)C>>[N:1]"),
    ("Boc protection", "[NX3;H2,H1;!$(NC=O):1]>>[N:1]C(=O)OC(C)(C)C"),
    ("Fmoc deprotection", "[N:1]C(=O)OCC1c2ccccc2-c2ccccc12>>[N:1]"),
    ("benzyl ether cleavage", "[O:1][CH2]c1ccccc1>>[OH:1]"),
    ("TBS deprotection", "[O:1][Si](C)(C)C(C)(C)C>>[O:1]"),
    (
        "acetal deprotection",
        "[C:1]1([O:2][C:3][C:4][O:5]1)>>[C:1]=O.[O:2][C:3][C:4][O:5]",
    ),
    ("methyl ester to acid", "[C:1](=[O:2])O[CH3]>>[C:1](=[O:2])[OH]"),
    ("nitro reduction", "[c:1][N+](=O)[O-]>>[c:1]N"),
    ("nitro to charge separated", "[N:1](=[O:2])=[O:3]>>[N+:1]([O-:2])=[O:3]"),
    ("alcohol oxidation", "[C;H1,H2:1][OH:2]>>[C:1]=[O:2]"),
    ("ketone reduction", "[C:1](=[O:2])([#6:3])[#6:4]>>[C:1]([OH:2])([#6:3])[#6:4]"),
    ("alkene hydrogenation", "[C:1]=[C:2]>>[C:1][C:2]"),
    ("alkene to silene", "[C:1]=[C:2]>>[Si:1]=[C:2]"),
    ("alkene isomerization", "[C:1]/[C:2]=[C:3]/[C:4]>>[C:1]/[C:2]=[C:3]\\[C:4]"),
    ("alkene, stereo made unspecified", "[C:1][C:2]=[C:3][C:4]>>[C:1][C:2]=[C:3][C:4]"),
    ("epoxidation", "[C:1]=[C:2]>>[C:1]1[C:2]O1"),
    ("epoxide opening", "[C:1]1[C:2][O:3]1>>[C:1](O)[C:2][O:3]"),
    ("lactonization", "([C:1](=[O:2])[OH].[OH:3][C:4])>>[C:1](=[O:2])[O:3][C:4]"),
    ("lactone opening", "[C;R:1](=[O:2])[O;R:3][C:4]>>([C:1](=[O:2])O.[O:3][C:4])"),
    ("lactam formation", "([C:1](=[O:2])[OH].[NX3;H2:3])>>[C:1](=[O:2])[N:3]"),
    ("ring opening by bond break", "[C;R:1]-[N;R:2]>>([C:1].[N:2])"),
    ("disulfide formation", "[S;H1:1].[S;H1:2]>>[S:1][S:2]"),
    ("disulfide reduction", "[S:1][S:2]>>[S:1].[S:2]"),
    ("N-methylation", "[N;!H0;!$(NC=O):1]>>[N:1]C"),
    ("O-methylation of phenol", "[c:1][OH:2]>>[c:1][O:2]C"),
    ("deprotonate acid", "[C:1](=[O:2])[OH:3]>>[C:1](=[O:2])[O-:3]"),
    ("protonate amine", "[NX3;H2;!$(NC=O):1]>>[NH3+:1]"),
    ("neutralize ammonium", "[N+;!H0:1]>>[N+0:1]"),
    ("isotope label", "[CH3:1]>>[13CH3:1]"),
    ("deuterate hydroxyl", "[O:1][H]>>[O:1][2H]"),
    ("remove isotope", "[13C:1]>>[0C:1]"),
    ("element change", "[O:1]=[C:2]>>[S:1]=[C:2]"),
    ("element change, aromatic", "[n:1]>>[c:1]"),
    ("element from query", "[C,N:1][OH]>>[*:1]F"),
    ("halogen exchange", "[c:1][Cl,Br:2]>>[c:1]F.[*:2]"),
    ("dummy carries element", "[*:1][Cl:2]>>[*:1][Br:2]"),
    ("any bond kept", "[C:1]~[C:2][OH]>>[C:1]~[C:2]F"),
    ("bond order from template", "[C:1]=[C:2][C:3]=[O:4]>>[C:1][C:2]=[C:3][O:4]"),
    ("aromatic to aliphatic atoms", "[c:1]:[c:2]>>[C:1]-[C:2]"),
    ("pyridine N-oxide", "[n;X2:1]>>[n+:1][O-]"),
    ("aromatic nitration", "[cH:1]>>[c:1][N+](=O)[O-]"),
    ("aromatic halogenation", "[cH:1]>>[c:1]Br"),
    ("click", "[C:1]#[CH:2].[N:3]=[N+:4]=[N-:5]>>[c:1]1[cH:2][n:3][n:4][n:5]1"),
    (
        "click, kekule product",
        "[C:1]#[CH:2].[N:3]=[N+:4]=[N-:5]>>[C:1]1=[CH:2][N:3][N:4]=[N+0:5]1",
    ),
    (
        "Fischer indole, schematic",
        "[cH:1][c:2][NH:3][NH2].[CH2:4][C:5]=O>>[c:1]1[c:2][nH:3][c:5][c:4]1",
    ),
    ("urea formation", "[N;H2:1].[N:2]=C=O>>[N:1]C(=O)[N:2]"),
    ("Wittig", "[C:1]=O.[C:2][Br,Cl,I]>>[C:1]=[C:2]"),
    ("Grignard", "[C:1](=[O:2]).[C:3][Mg][Cl,Br,I]>>[C:1]([OH:2])[C:3]"),
    ("aldol", "[C:1][C:2](=[O:3]).[CH1:4]=[O:5]>>[O:3]=[C:2][C:1][C:4][OH:5]"),
    ("decarboxylation", "[C:1]C(=O)[OH]>>[C:1]"),
    ("dehydration", "[C:1]([OH])[CH:2]>>[C:1]=[C:2]"),
    ("phosphorylation", "[C:1][OH:2]>>[C:1][O:2]P(=O)(O)O"),
    ("sulfonamide", "[N;H2,H1;!$(NC=O):1].[S:2](=O)(=O)Cl>>[N:1][S:2](=O)(=O)"),
    (
        "glycosidic bond hydrolysis",
        "[C:1]([O:2][C:3])[O;R:4]>>[C:1](O)[O:4].[OH:2][C:3]",
    ),
    (
        "peptide bond formation",
        "[N;H2:1][C:2][C:3](=[O:4])[OH].[N;H2:5][C:6][C:7](=[O:8])[OH:9]>>[N:1][C:2][C:3](=[O:4])[N:5][C:6][C:7](=[O:8])[OH:9]",
    ),
    ("copy substituent twice", "[C:1][OH:2]>>[C:1][O:2].[C:1]F"),
    ("duplicate atom in one product", "[C:1][Cl:2]>>[C:1][O][C:1]"),
    ("unmapped product", "[C:1][OH]>>[C:1]Cl.O"),
    ("three components", "[C:1]=O.[N;H2:2].[C-:3]#[N+:4]>>[C:1]([N:2])[C:3]=[N:4]"),
    ("radical kept", "[C:1][OH]>>[C:1]F"),
    ("charge from template", "[N:1][C:2]>>[N+:1]=[C:2]"),
    ("hydrogen count from template", "[C:1]=[O:2]>>[CH2:1][OH:2]"),
    ("explicit hydrogens in product", "[C:1]=[O:2]>>[C:1]([H])[O:2][H]"),
    ("ring bond query", "[C:1]@[C:2]>>[C:1]-[C:2]"),
    (
        "ring closure on a stereocentre",
        "([C@:1]([Cl])[*:2].[OH:3])>>[C@:1]([*:2])[O:3]",
    ),
    ("delete neighbours", "[C:1]([OH])[C:2]>>[C:1].[C:2]"),
    ("dative bond break", "[N:1]->[*:2]>>[N:1].[*:2]"),
]

ODD_INPUTS = [
    "CN(=O)=O",
    "C[N+](=O)[O-]",
    "O=N(=O)c1ccccc1",
    "C[S+]([O-])C",
    "CS(=O)C",
    "C[S+2]([O-])([O-])C",
    "c1ccn(=O)cc1",
    "[O-][n+]1ccccc1",
    "CN=N#N",
    "CN=[N+]=[N-]",
    "C=N#N",
    "C[N+]#N",
    "[O-][P+](C)(C)C",
    "CP(C)(C)=O",
    "[O-][P+]([O-])(C)C",
    "C[C+](N)N",
    "NC(N)=[NH2+]",
    "C[S+](N)N",
    "C[P+](C)(N)N",
    "CC(C)N[NH]C(C)(C)[N+]#N",
    "[O-]C=[NH+]C",
    "[O-]C(C)=[N+](C)C",
    "C[N-]C=[O+]C",
    "[n-]1cccc1C=[NH2+]",
    "[O-]c1cccc[n+]1C",
    "[O-]c1cc[n+](C)cc1",
    "[O-]C=CC=[NH+]C",
    "[O-]/C=C/C=[N+](C)C",
    "NC=[NH2+]",
    "NC(C)=[O+]C",
    "OC=[NH+]C",
    "NC=CC=[NH2+]",
    "c1cc[nH]c1C=[NH2+]",
    "Nc1cc[n+](C)cc1",
    "[Cl-]=O",
    "O=[Cl-](=O)=O",
    "[N-]=[C+]C",
    "C[N-]=[C+]C",
    "CC(=O)[O-].[Na+]",
    "C[N+](C)(C)[O-]",
    "O=[N+]([O-])c1ccc(N(=O)=O)cc1",
    "C[S+]([O-])CC[S+]([O-])C",
    "CS(=O)CCS(C)=O",
    "CS(=O)(=O)C",
    "[O-][S+](=O)(C)C",
    "C[C@H](N)[S+]([O-])C",
    "C[S@+]([O-])CC",
    "C[S@](=O)CC",
    "[O-][N+](=O)C=C[NH+]=C",
    "[NH-]C=[O+]C.[O-]C=[NH+]C",
    "[O-]C(=[NH2+])C(=[NH2+])[O-]",
    "[O-]C(C=[NH+]C)=[NH+]C",
    "[NH3+]CC([O-])=[NH+]C",
    "OP(=O)(O)O",
    "[O-][P+](O)(O)O",
    "[O-][As+](C)(C)[O-]",
    "N(=O)(=O)O",
    "[O-][N+](=O)O",
    "ON(=O)=O",
    "O=[PH](O)O",
    "C=[N+]=[N-]",
    "N#[N+][N-]C",
    "CC1=[O+]C(C)=CC(C)=C1",
    "[NH2+]=C1C=CC(=[NH2+])C=C1",
]

# Reactions that undo what the normalizer does, to make inputs for it out of
# the molecules of the file.
DENORMALIZE = [
    "[N+:1]([O-:2])=[O:3]>>[N+0:1](=[O+0:2])=[O:3]",
    "[#6:1][S;X3:2](=[O:3])[#6:4]>>[*:1][S+:2]([O-:3])[*:4]",
    "[S+;X3:1][O-:2]>>[S+0:1]=[O+0:2]",
    "[#6:4][S:1](=[O:2])(=[O:3])[#6:5]>>[*:4][S+2:1]([O-:2])([O-:3])[*:5]",
    "[n+:1][O-:2]>>[n+0:1]=[O+0:2]",
    "[N:2]=[N+:3]=[N-:4]>>[N:2]=[N+0:3]#[N+0:4]",
    "[O:1]=[P;X4:2][OH:3]>>[O-:1][P+:2][O-:3]",
    "[O:1]=[C:2][N;!H0:3]>>[O-:1][C:2]=[N+:3]",
    "[O:1]=[C:2][N;H0;X3:3]>>[O-:1][C:2]=[N+:3]",
    "[O:1]=[C:2][C:3]=[C:4][N;X3:5]>>[O-:1][C:2]=[C:3][C:4]=[N+:5]",
    "[O:1]=[c:2][n;H1:3]>>[O-:1]-[c:2]:[nH+:3]",
    "[O:1]=[c:2]:[c:3]:[c:4][n;H1:5]>>[O-:1]-[c:2]:[c:3]:[c:4]:[nH+:5]",
    "[N+;!H0:1]=[C:2][N;H0;X3:3]>>[N+0:1][C:2]=[N+:3]",
    "[N;!H0;X3:1][C:2]=[N+;!H0:3]>>[N:1][C+:2][N+0:3]",
    "[N;X3;!H0:1][C:2]=[C:3][C:4]=[O:5]>>[N+:1]=[C:2][C:3]=[C:4][O-:5]",
    "[N;X3:1][C:2]=[O:3]>>[N-:1][C:2]=[O+:3]",
    "[OH:1][C:2]=[N:3]>>[O+:1]=[C:2][N-:3]",
    "[N:1]#[C:2]>>[N-:1]=[C+:2]",
]

SOURCE_FILES = [
    "Code/GraphMol/ChemReactions/testReaction.cpp",
    "Code/GraphMol/ChemReactions/catch_tests.cpp",
    "Code/GraphMol/ChemReactions/Wrap/testReactionWrapper.py",
]
NORMALIZATIONS_FILE = "Code/GraphMol/MolStandardize/TransformCatalog/normalizations.in"

STRING = re.compile(r'"((?:[^"\\\n]|\\.)*)"')


def read_source(rdkit_src: Path, path: str) -> str:
    """The file at the release of the installed RDKit, else the working tree."""
    parts = rdBase.rdkitVersion.split(".")
    tag = "Release_" + "_".join(parts[:3])
    res = subprocess.run(
        ["git", "-C", str(rdkit_src), "show", f"{tag}:{path}"],
        capture_output=True,
        text=True,
        check=False,
    )
    if res.returncode == 0:
        return res.stdout
    return (rdkit_src / path).read_text(errors="replace")


def unescape(text: str) -> str:
    return re.sub(r"\\(.)", lambda m: {"n": "\n", "t": "\t"}.get(m.group(1), m.group(1)), text)


def strings_of(source: str) -> list[str]:
    """String literals, adjacent ones joined as the C++ compiler joins them."""
    out: list[str] = []
    pos = 0
    current: str | None = None
    for m in STRING.finditer(source):
        between = source[pos : m.start()]
        if current is not None and between.strip() == "":
            current += unescape(m.group(1))
        else:
            if current is not None:
                out.append(current)
            current = unescape(m.group(1))
        pos = m.end()
    if current is not None:
        out.append(current)
    return out


def package_reactions() -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    from rdkit.Chem import BRICS, EnumerateHeterocycles, Recap

    for i, sma in enumerate(Recap.reactionDefs):
        out.append((f"Recap {i}", sma))
    for i, group in enumerate(BRICS.reactionDefs):
        for j, (a, b, bond) in enumerate(group):
            # The fragmenting reaction and the one that builds the bond back.
            ea, eb = BRICS.environs["L" + a], BRICS.environs["L" + b]
            g1, g2 = re.sub("[a-z,A-Z]", "", a), re.sub("[a-z,A-Z]", "", b)
            out.append(
                (
                    f"BRICS {i}.{j} cleave",
                    f"[$({ea}):1]{bond};!@[$({eb}):2]>>[{g1}*]-[*:1].[{g2}*]-[*:2]",
                )
            )
            out.append(
                (
                    f"BRICS {i}.{j} build",
                    f"[$({ea}):1]-[{g1}*].[$({eb}):2]-[{g2}*]>>[*:1]{bond}[*:2]",
                )
            )
    for i, rxn in enumerate(EnumerateHeterocycles.GetHeterocycleReactionSmarts()):
        out.append((f"heterocycle {i}", rxn.SMARTS))
    return out


def default_normalizations(rdkit_src: Path | None) -> list[tuple[str, str]]:
    if rdkit_src is None:
        return []
    text = read_source(rdkit_src, NORMALIZATIONS_FILE)
    # Comments may contain quotes.
    text = re.sub(r"//[^\n]*", "", text)
    strings = strings_of(text)
    return [(f"normalize: {name}", sma) for name, sma in zip(strings[0::2], strings[1::2])]


def collect_reactions(rdkit_src: Path | None) -> list[tuple[str, str]]:
    found = list(NAMED_REACTIONS)
    found += default_normalizations(rdkit_src)
    found += package_reactions()
    if rdkit_src is not None:
        for path in SOURCE_FILES:
            name = Path(path).name
            for text in strings_of(read_source(rdkit_src, path)):
                text = text.strip()
                # Reaction SMILES with extensions, RXN blocks and messages are
                # not reaction SMARTS.
                if text.count(">") < 2 or "\n" in text or "|" in text or " " in text.strip():
                    continue
                found.append((name, text))
    seen: set[str] = set()
    out = []
    for name, sma in found:
        if sma in seen:
            continue
        seen.add(sma)
        out.append((name, sma))
    return out


def canonical(smiles: str) -> str | None:
    mol = Chem.MolFromSmiles(smiles)
    return None if mol is None else Chem.MolToSmiles(mol)


def without_stereo(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles
    Chem.RemoveStereochemistry(mol)
    # Written and read again: a hydrogen atom that was only kept as a
    # stereo reference goes.
    return canonical(Chem.MolToSmiles(mol)) or smiles


def cage_explains(rd_left: Counter, z_left: Counter) -> bool:
    """Whether every product set zchem has and RDKit has not is one of
    RDKit's with the marks on the bridgeheads of an achiral cage removed."""
    if sum(rd_left.values()) != sum(z_left.values()):
        return False
    pool = []
    for smi in rd_left.elements():
        mol = Chem.MolFromSmiles(smi)
        forms = {canonical(Chem.MolToSmiles(v)) for v in cage_variants(mol)} if mol is not None else set()
        pool.append(forms)
    for smi in z_left.elements():
        for i, forms in enumerate(pool):
            if smi in forms:
                del pool[i]
                break
        else:
            return False
    return True


def skeleton(smiles: str) -> str:
    """Atoms with their hydrogens and charges, and which are bonded: no bond orders, no stereo."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles
    bare = Chem.RWMol()
    for atom in mol.GetAtoms():
        copy = Chem.Atom(atom.GetAtomicNum())
        copy.SetFormalCharge(atom.GetFormalCharge())
        copy.SetIsotope(atom.GetIsotope())
        copy.SetNumExplicitHs(atom.GetTotalNumHs())
        copy.SetNoImplicit(True)
        bare.AddAtom(copy)
    for bond in mol.GetBonds():
        bare.AddBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), Chem.BondType.SINGLE)
    return Chem.MolToSmiles(bare)


RD_FAIL = "!rdkit"
Z_FAIL = "!zchem"
UNSPECIFIED = "!unspecified"


class ProductSet:
    """One product set of RDKit, sanitized."""

    def __init__(self, rxn, reactants, products):
        self.rxn = rxn
        self.reactants = reactants
        self.products = products
        self.smiles = self._sanitize()
        self._alternatives: frozenset[str] | None = None

    def _sanitize(self) -> str:
        parts = []
        for p in self.products:
            if any(b.GetBondType() in (Chem.BondType.UNSPECIFIED, Chem.BondType.ZERO) for b in p.GetBonds()):
                return UNSPECIFIED
            try:
                Chem.SanitizeMol(p)
                smi = canonical(Chem.MolToSmiles(p))
            except (RuntimeError, ValueError):
                smi = None
            if smi is None:
                return RD_FAIL
            parts.append(smi)
        return canonical(".".join(parts)) or RD_FAIL

    def _open_stereo(self) -> list[tuple[int, str, int, str]]:
        """Stereo RDKit sets by a rule that depends on the order of atoms.

        (product, "atom" or "bond", index, what else is acceptable):

        - "invert" for a matched stereocentre that gains or loses a
          neighbour, and for a centre the template creates with a written
          hydrogen and one neighbour it does not mention;
        - "clear" for a centre the template creates with two or more
          neighbours it does not mention;
        - "clear" for a double bond that the product template writes with
          substituents on both ends and no directions: RDKit makes it
          unspecified only while it adds the first reactant, and keeps the
          configuration of a bond that comes from a later one;
        - "cis" and "trans" for a double bond that lost its configuration
          although both of its atoms come from a reactant double bond that
          had one: RDKit gives up when the bond's reference atom is in the
          product but no longer attached.
        """
        out = []
        unspecified = Chem.ChiralType.CHI_UNSPECIFIED
        for k, (p, templ) in enumerate(zip(self.products, self.rxn.GetProducts())):
            origin = {}
            for atom in p.GetAtoms():
                props = atom.GetPropsAsDict()
                if "react_atom_idx" in props and "react_idx" in props:
                    origin[atom.GetIdx()] = (props["react_idx"], props["react_atom_idx"])
                if atom.GetChiralTag() == unspecified:
                    continue
                if atom.GetIdx() < templ.GetNumAtoms():
                    t_atom = templ.GetAtomWithIdx(atom.GetIdx())
                    if t_atom.GetPropsAsDict().get("molInversionFlag") == 4:
                        carried = atom.GetDegree() - t_atom.GetDegree()
                        if carried >= 2:
                            out.append((k, "atom", atom.GetIdx(), "clear"))
                        elif carried == 1 and t_atom.GetNumExplicitHs() == 1:
                            out.append((k, "atom", atom.GetIdx(), "invert"))
                        continue
                if "old_mapno" in props and atom.GetIdx() in origin:
                    r_idx, r_atom_idx = origin[atom.GetIdx()]
                    r_atom = self.reactants[r_idx].GetAtomWithIdx(r_atom_idx)
                    if r_atom.GetChiralTag() != unspecified and r_atom.GetDegree() != atom.GetDegree():
                        out.append((k, "atom", atom.GetIdx(), "invert"))
            for bond in p.GetBonds():
                if bond.GetBondType() != Chem.BondType.DOUBLE:
                    continue
                a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
                if bond.GetStereo() != Chem.BondStereo.STEREONONE:
                    t_bond = templ.GetBondBetweenAtoms(a, b) if max(a, b) < templ.GetNumAtoms() else None
                    if (
                        t_bond is not None
                        and t_bond.GetBondType() == Chem.BondType.DOUBLE
                        and t_bond.GetBeginAtom().GetDegree() > 1
                        and t_bond.GetEndAtom().GetDegree() > 1
                        and not any(
                            n.GetBondDir() != Chem.BondDir.NONE
                            for end in (t_bond.GetBeginAtom(), t_bond.GetEndAtom())
                            for n in end.GetBonds()
                        )
                    ):
                        out.append((k, "bond", bond.GetIdx(), "clear"))
                    continue
                if a not in origin or b not in origin or origin[a][0] != origin[b][0]:
                    continue
                r_bond = self.reactants[origin[a][0]].GetBondBetweenAtoms(origin[a][1], origin[b][1])
                if r_bond is None or r_bond.GetStereo() in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY):
                    continue
                if bond.GetBeginAtom().GetDegree() > 1 and bond.GetEndAtom().GetDegree() > 1:
                    out.append((k, "bond", bond.GetIdx(), "cis"))
                    out.append((k, "bond", bond.GetIdx(), "trans"))
        return out

    def alternatives(self) -> frozenset[str]:
        """The product set with the open stereo in every acceptable state."""
        if self._alternatives is None:
            found = set()
            items = self._open_stereo()[:8]
            for mask in range(1, 1 << len(items)):
                mols = [Chem.Mol(p) for p in self.products]
                for bit, (k, what, idx, change) in enumerate(items):
                    if not mask >> bit & 1:
                        continue
                    if what == "atom":
                        atom = mols[k].GetAtomWithIdx(idx)
                        if change == "invert":
                            atom.InvertChirality()
                        else:
                            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                    else:
                        bond = mols[k].GetBondWithIdx(idx)
                        if change == "clear":
                            bond.SetStereo(Chem.BondStereo.STEREONONE)
                            for other in mols[k].GetBonds():
                                if other.GetBondType() != Chem.BondType.DOUBLE:
                                    other.SetBondDir(Chem.BondDir.NONE)
                            continue
                        ends = (bond.GetBeginAtom(), bond.GetEndAtom())
                        refs = [
                            next(n.GetIdx() for n in end.GetNeighbors() if n.GetIdx() != other.GetIdx())
                            for end, other in (ends, ends[::-1])
                        ]
                        bond.SetStereoAtoms(*refs)
                        cis = change == "cis"
                        bond.SetStereo(Chem.BondStereo.STEREOCIS if cis else Chem.BondStereo.STEREOTRANS)
                for m in mols:
                    # Without directions the writer perceives the stereo
                    # again and drops what was just set.
                    Chem.SetDoubleBondNeighborDirections(m)
                parts = [canonical(Chem.MolToSmiles(m)) for m in mols]
                if all(parts):
                    smi = canonical(".".join(parts))
                    if smi:
                        found.add(smi)
            self._alternatives = frozenset(found)
        return self._alternatives


def rdkit_run(rxn, reactants) -> list[ProductSet] | None:
    reactants = tuple(reactants)
    try:
        sets = rxn.RunReactants(reactants)
    except (RuntimeError, ValueError):
        return None
    return [ProductSet(rxn, reactants, ps) for ps in sets]


def tally(sets: list[ProductSet] | None) -> Counter | None:
    return None if sets is None else Counter(ps.smiles for ps in sets)


def rewritten(rxn, rng: random.Random):
    """The same reaction with the atoms of every template written in another order."""

    def side(templates) -> str:
        parts = []
        for templ in templates:
            order = list(range(templ.GetNumAtoms()))
            rng.shuffle(order)
            sma = Chem.MolToSmarts(Chem.RenumberAtoms(templ, order))
            parts.append(f"({sma})" if "." in sma else sma)
        return ".".join(parts)

    try:
        return AllChem.ReactionFromSmarts(side(rxn.GetReactants()) + ">>" + side(rxn.GetProducts()))
    except (RuntimeError, ValueError):
        return None


def renumbered(mol, rng: random.Random):
    order = list(range(mol.GetNumAtoms()))
    rng.shuffle(order)
    # Through SMILES, so that the bond lists are those of a molecule that
    # was read that way.
    return Chem.MolFromSmiles(Chem.MolToSmiles(Chem.RenumberAtoms(mol, order), canonical=False))


def rdkit_consistency(rxn, reactants, expected: Counter, variants: int) -> str | None:
    """Whether RDKit's own result changes with the order atoms are written in.

    Returns "rd_order" when renumbering the reactants' atoms changes it,
    "rd_template" when only rewriting the templates does, None when RDKit
    is consistent.
    """
    rng = random.Random(20261123)
    for _ in range(variants):
        mols = [renumbered(m, rng) for m in reactants]
        if any(m is None for m in mols):
            continue
        if tally(rdkit_run(rxn, mols)) != expected:
            return "rd_order"
    for _ in range(variants):
        other = rewritten(rxn, rng)
        if other is None:
            continue
        if tally(rdkit_run(other, [Chem.Mol(m) for m in reactants])) != expected:
            return "rd_template"
    return None


def run_zchem(zchem: str, args: list[str], lines: list[str], tmp: Path) -> subprocess.CompletedProcess:
    path = tmp / "input.smi"
    path.write_text("".join(line + "\n" for line in lines))
    return subprocess.run([zchem, *args, str(path)], capture_output=True, text=True, check=False)


def zchem_canon(zchem: str, smiles: list[str], tmp: Path, extra: list[str] | None = None) -> list[str]:
    res = run_zchem(
        zchem,
        ["canon"] + (extra or []),
        [f"{s}\t{i}" for i, s in enumerate(smiles)],
        tmp,
    )
    out = [""] * len(smiles)
    for line in res.stdout.splitlines():
        smi, _, idx = line.partition("\t")
        if idx.isdigit():
            out[int(idx)] = smi
    return out


def reads_differently(zchem: str, smiles: list[str], tmp: Path) -> list[bool]:
    """Whether RDKit reads a SMILES written by zchem as another molecule than zchem does."""
    rd = [canonical(s) or "" for s in smiles]
    back = zchem_canon(zchem, rd, tmp, ["--smiles-dialect", "rdkit"])
    own = zchem_canon(zchem, smiles, tmp)
    return [b != o for b, o in zip(back, own)]


class Molecule:
    def __init__(self, smiles: str, mol, ours: str, shuffled: str):
        self.smiles = smiles
        self.mol = mol
        # zchem's canonical SMILES, and the same molecule with its atoms
        # written in another order.
        self.ours = ours
        self.shuffled = shuffled


def load_molecules(path: Path, limit: int, zchem: str, tmp: Path) -> tuple[list[Molecule], int]:
    smiles = []
    with path.open() as handle:
        for line in handle:
            fields = line.split()
            if fields:
                smiles.append(fields[0])
            if limit and len(smiles) >= limit:
                break
    ours = zchem_canon(zchem, smiles, tmp)
    shuffled = zchem_canon(zchem, smiles, tmp, ["--shuffle", "17"])
    out = []
    skipped = 0
    for smi, z, sh in zip(smiles, ours, shuffled):
        mol = Chem.MolFromSmiles(smi)
        if mol is None or not z or not sh or canonical(z) != Chem.MolToSmiles(mol):
            skipped += 1
            continue
        out.append(Molecule(smi, mol, z, sh))
    return out, skipped


def choose_tuples(rxn, mols: list[Molecule], per_reaction: int, seed: int) -> list[tuple[int, ...]]:
    templates = list(rxn.GetReactants())
    pools: list[list[int]] = []
    # A different walk through the file for every template, so that the
    # reactants are not always its first molecules.
    rng = random.Random(seed * 1000003 + len(templates) * 1000 + sum(t.GetNumAtoms() for t in templates))
    for templ in templates:
        pool = []
        order = list(range(len(mols)))
        rng.shuffle(order)
        for i in order:
            m = mols[i]
            if m.mol.HasSubstructMatch(templ):
                pool.append(i)
                if len(pool) >= per_reaction:
                    break
        if not pool:
            return []
        pools.append(pool)
    n = per_reaction if len(pools) > 1 else len(pools[0])
    out = []
    seen = set()
    for k in range(n * 3):
        # Walk the pools at different speeds so that the pairs vary.
        pick = tuple(pool[(k * (j + 1) + j) % len(pool)] for j, pool in enumerate(pools))
        if pick in seen:
            continue
        seen.add(pick)
        out.append(pick)
        if len(out) >= n:
            break
    return out


def open_centres_explain(sets: list[ProductSet], rd_left: Counter, z_left: Counter) -> bool:
    """Whether what is left differs only at centres RDKit configures arbitrarily."""
    if sum(rd_left.values()) != sum(z_left.values()):
        return False
    pool: list[ProductSet] = []
    need = Counter(rd_left)
    for ps in sets:
        if need[ps.smiles] > 0:
            need[ps.smiles] -= 1
            pool.append(ps)
    for smi in z_left.elements():
        for i, ps in enumerate(pool):
            if smi in ps.alternatives():
                del pool[i]
                break
        else:
            return False
    return True


def open_centres_or_cage_explain(sets: list[ProductSet], rd_left: Counter, z_left: Counter) -> bool:
    """Whether what is left differs only at RDKit arbitrary centres and/or achiral cage bridgeheads."""
    if sum(rd_left.values()) != sum(z_left.values()):
        return False
    pool: list[ProductSet] = []
    need = Counter(rd_left)
    for ps in sets:
        if need[ps.smiles] > 0:
            need[ps.smiles] -= 1
            pool.append(ps)
    if any(need.values()):
        return False
    unmatched_z: Counter = Counter()
    for smi in z_left.elements():
        for i, ps in enumerate(pool):
            if smi in ps.alternatives():
                del pool[i]
                break
        else:
            unmatched_z[smi] += 1
    if not unmatched_z:
        return True
    rem_rd = Counter(ps.smiles for ps in pool)
    return cage_explains(rem_rd, unmatched_z)


def classify(sets: list[ProductSet], rd: Counter, z: Counter, differently) -> str:
    """The kind of difference between two multisets of product sets."""
    if rd == z:
        return "same"
    rd_left = rd - z
    z_left = z - rd
    # Product sets RDKit could not sanitize: zchem either made a molecule of
    # them or left them out.
    n_rd_fail = rd_left.pop(RD_FAIL, 0)
    n_z_fail = z_left.pop(Z_FAIL, 0)
    if not rd_left and not z_left:
        return "rd_unreadable" if n_rd_fail >= n_z_fail else "z_fail"
    if n_rd_fail and sum(z_left.values()) <= n_rd_fail and not rd_left:
        return "rd_unreadable"
    if n_z_fail and sum(rd_left.values()) == n_z_fail and not z_left:
        return "z_fail"
    if differently(list(z_left)):
        return "dialect"
    if n_rd_fail == n_z_fail and open_centres_explain(sets, rd_left, z_left):
        return "rd_rule"
    flat_rd: Counter = Counter()
    for smi, n in rd_left.items():
        flat_rd[without_stereo(smi)] += n
    flat_z: Counter = Counter()
    for smi, n in z_left.items():
        flat_z[without_stereo(smi)] += n
    if flat_rd == flat_z and n_rd_fail == n_z_fail:
        return "stereo"
    return "differ"


def zchem_react(zchem: str, sma: str, lines: list[str], tmp: Path) -> tuple[list[Counter], str | None]:
    """Product sets per input line, as RDKit canonical SMILES."""
    res = run_zchem(zchem, ["react", sma], [f"{line}\t{i}" for i, line in enumerate(lines)], tmp)
    got = [Counter() for _ in lines]
    for line in res.stdout.splitlines():
        smi, _, idx = line.rpartition("\t")
        got[int(idx)][canonical(smi) or "?" + smi] += 1
    for line in res.stderr.splitlines():
        m = re.match(r"line (\d+): product set", line)
        if m:
            got[int(m.group(1)) - 1][Z_FAIL] += 1
    return got, (res.stderr.strip()[:300] if res.returncode != 0 else None)


def compare_reactions(args, mols: list[Molecule], tmp: Path, out_dir: Path, stem: str) -> bool:
    reactions = collect_reactions(args.rdkit_src)
    counts: Counter = Counter()
    details = []
    n_sets = 0
    n_pairs = 0
    n_used = 0

    def differently(smiles: list[str]) -> bool:
        smiles = [s for s in smiles if not s.startswith("!")]
        return bool(smiles) and any(reads_differently(args.zchem, smiles, tmp))

    for name, sma in reactions:
        try:
            rxn = AllChem.ReactionFromSmarts(sma)
        except (RuntimeError, ValueError):
            rxn = None
        probe = subprocess.run([args.zchem, "react", "--check", sma], capture_output=True, text=True, check=False)
        z_parses = probe.stdout.startswith("reactants=")
        if (rxn is not None) != z_parses:
            counts["parse"] += 1
            verdict = "accepted" if rxn is not None else "rejected"
            details.append(("parse", name, sma, "", probe.stderr.strip(), verdict))
            continue
        if rxn is None:
            counts["both_reject"] += 1
            continue
        counts["reactions"] += 1
        n_warnings, n_errors = rxn.Validate(silent=True)
        theirs = f"errors={n_errors} warnings={n_warnings}"
        if not probe.stdout.strip().endswith(theirs):
            counts["validate"] += 1
            details.append(("validate", name, sma, "", probe.stdout.strip(), theirs))
        if n_errors > 0:
            counts["invalid"] += 1
            continue
        tuples = choose_tuples(rxn, mols, args.per_reaction, args.seed)
        if not tuples:
            counts["no_reactants"] += 1
            continue

        expected = []
        for pick in tuples:
            sets = rdkit_run(rxn, [Chem.Mol(mols[i].mol) for i in pick])
            rd = tally(sets)
            if rd is None:
                counts["rd_error"] += 1
            elif sum(rd.values()) >= 1000:
                counts["too_many"] += 1
            elif rd[UNSPECIFIED]:
                # A bond without an order: nothing to compare.
                counts["unspecified"] += 1
            else:
                expected.append((pick, sets, rd))
        if not expected:
            continue
        n_used += 1

        def lines(which: str, picks=tuple(pick for pick, _, _ in expected)) -> list[str]:
            return [" ".join(getattr(mols[i], which) for i in pick) for pick in picks]

        got, error = zchem_react(args.zchem, sma, lines("smiles"), tmp)
        # Order independence, on SMILES that differ in nothing but the order:
        # an atom written in brackets keeps its hydrogen count when it loses
        # a bond, in both toolkits, and the input file has such brackets
        # where zchem's writer has none.
        first, _ = zchem_react(args.zchem, sma, lines("ours"), tmp)
        second, _ = zchem_react(args.zchem, sma, lines("shuffled"), tmp)
        if error is not None:
            counts["z_error"] += 1
            details.append(("z_error", name, sma, "", error, ""))
            continue
        for (pick, sets, rd), z, z1, z2 in zip(expected, got, first, second):
            reactant_text = " ".join(mols[i].smiles for i in pick)
            if z1 != z2:
                # Aromatic bonds on a ring system that has no aromatic form
                # (the reaction bonded two of its atoms, say) are given one
                # of several Kekule structures, by the order of the atoms.
                same_skeleton = Counter(map(skeleton, z1.elements())) == Counter(map(skeleton, z2.elements()))
                counts["self_kekule" if same_skeleton else "self"] += 1
                both_texts = " ".join(mols[i].ours for i in pick) + " / " + " ".join(mols[i].shuffled for i in pick)
                only_1 = " ".join(sorted((z1 - z2).elements()))
                only_2 = " ".join(sorted((z2 - z1).elements()))
                details.append(("self_kekule" if same_skeleton else "self", name, sma, both_texts, only_1, only_2))
            # A set neither toolkit could sanitize is the same result.
            full = Counter(rd)
            both = min(rd[RD_FAIL], z[Z_FAIL])
            if both:
                rd[RD_FAIL] -= both
                z[Z_FAIL] -= both
                rd, z = +rd, +z
            kind = classify(sets, rd, z, differently)
            if kind in ("stereo", "differ"):
                kind = rdkit_consistency(rxn, [mols[i].mol for i in pick], full, args.variants) or kind
            if kind == "stereo" and (
                cage_explains(rd - z, z - rd) or open_centres_or_cage_explain(sets, rd - z, z - rd)
            ):
                kind = "cage"
            counts[kind] += 1
            n_pairs += 1
            n_sets += sum(rd.values()) + both
            if kind != "same":
                only_z = " ".join(sorted((z - rd).elements()))
                only_rd = " ".join(sorted((rd - z).elements()))
                details.append((kind, name, sma, reactant_text, only_z, only_rd))

    with (out_dir / f"{stem}.reactions.tsv").open("w") as handle:
        handle.write("kind\tsource\treaction\treactants\tonly_zchem\tonly_rdkit\n")
        for row in details:
            handle.write("\t".join(row) + "\n")

    columns = [
        "same",
        "differ",
        "stereo",
        "cage",
        "rd_rule",
        "rd_order",
        "rd_template",
        "rd_unreadable",
        "z_fail",
        "dialect",
        "self",
        "self_kekule",
        "parse",
        "validate",
    ]
    print(
        f"reactions: {counts['reactions']} read by both ({counts['both_reject']} rejected by both, "
        f"{counts['invalid']} invalid, {counts['no_reactants']} without matching molecules), {n_used} run"
    )
    print(
        f"reaction/reactant pairs: {n_pairs}, product sets: {n_sets} (left out: {counts['rd_error']} RDKit errors, "
        f"{counts['too_many']} at the product limit, {counts['unspecified']} with a bond of unspecified order)"
    )
    print(
        "  ".join(f"{c}={counts[c]}" for c in columns) + (f"  z_error={counts['z_error']}" if counts["z_error"] else "")
    )
    if not args.brief:
        explained = ("rd_unreadable", "cage", "rd_rule", "rd_order", "rd_template", "dialect", "self_kekule")
        shown = [row for row in details if row[0] not in explained]
        for row in shown[: args.show]:
            print("  " + " | ".join(row))
    return all(counts[c] == 0 for c in ("differ", "stereo", "z_fail", "self", "parse", "validate", "z_error"))


def stable(normalizer, smiles: str) -> bool:
    """Whether RDKit's normalizer leaves the molecule as it is."""
    mol = Chem.MolFromSmiles(smiles)
    try:
        result = normalizer.normalize(mol)
        Chem.SanitizeMol(result)
    except (RuntimeError, ValueError):
        return False
    return canonical(Chem.MolToSmiles(result)) == Chem.MolToSmiles(mol)


def formula_key(smiles: str) -> tuple:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return (smiles,)
    from rdkit.Chem import rdMolDescriptors

    return (rdMolDescriptors.CalcMolFormula(mol), Chem.GetFormalCharge(mol))


def denormalized(mols: list[Molecule], per_reaction: int) -> list[str]:
    """Molecules of the file with a group rewritten into a form the normalizer changes back."""
    out: list[str] = []
    seen: set[str] = set()
    for sma in DENORMALIZE:
        rxn = AllChem.ReactionFromSmarts(sma)
        template = rxn.GetReactants()[0]
        found = 0
        for m in mols:
            if found >= per_reaction:
                break
            if not m.mol.HasSubstructMatch(template):
                continue
            for products in rxn.RunReactants((m.mol,))[:2]:
                products[0].UpdatePropertyCache(False)
                smi = Chem.MolToSmiles(products[0])
                if smi in seen or Chem.MolFromSmiles(smi) is None:
                    continue
                seen.add(smi)
                out.append(smi)
                found += 1
    return out


def compare_normalizer(args, mols, tmp: Path, out_dir: Path, stem: str) -> bool:
    normalizer = rdMolStandardize.Normalizer()
    inputs = [m.smiles for m in mols]
    odd = [smi for smi in ODD_INPUTS if Chem.MolFromSmiles(smi) is not None]
    odd += denormalized(mols, args.per_denormalization)
    # As everywhere: only molecules the two toolkits read alike.
    ours = zchem_canon(args.zchem, odd, tmp)
    odd = [smi for smi, z in zip(odd, ours) if z and canonical(z) == canonical(smi)]
    inputs += odd
    res = run_zchem(
        args.zchem,
        ["standardize", "--normalize"],
        [f"{s}\t{i}" for i, s in enumerate(inputs)],
        tmp,
    )
    ours = [""] * len(inputs)
    for line in res.stdout.splitlines():
        smi, _, idx = line.partition("\t")
        if idx.isdigit():
            ours[int(idx)] = smi

    counts: Counter = Counter()
    pending = []
    details = []
    for smi, z in zip(inputs, ours):
        mol = Chem.MolFromSmiles(smi)
        before = Chem.MolToSmiles(mol)
        try:
            result = normalizer.normalize(mol)
            Chem.SanitizeMol(result)
            rd = canonical(Chem.MolToSmiles(result))
        except (RuntimeError, ValueError):
            rd = None
        if rd is not None and rd != before:
            counts["changed"] += 1
        zc = canonical(z) if z else None
        if rd is None:
            counts["rd_unreadable"] += 1
            details.append(("rd_unreadable", smi, z, ""))
        elif not z:
            counts["z_fail"] += 1
            details.append(("z_fail", smi, "", rd))
        elif zc == rd:
            counts["same"] += 1
        else:
            pending.append((smi, z, zc or "?" + z, rd))
    if pending:
        differently = reads_differently(args.zchem, [p[1] for p in pending], tmp)
        for (smi, _z, zc, rd), dialect in zip(pending, differently):
            if dialect:
                kind = "dialect"
            elif without_stereo(zc) == without_stereo(rd):
                kind = "stereo"
            elif formula_key(zc) == formula_key(rd) and stable(normalizer, zc):
                kind = "choice"
            else:
                kind = "differ"
            counts[kind] += 1
            details.append((kind, smi, zc, rd))

    with (out_dir / f"{stem}.normalize.tsv").open("w") as handle:
        handle.write("kind\tinput\tzchem\trdkit\n")
        for row in details:
            handle.write("\t".join(row) + "\n")
    columns = [
        "same",
        "differ",
        "stereo",
        "choice",
        "rd_unreadable",
        "z_fail",
        "dialect",
    ]
    print(f"normalizer: {len(inputs)} molecules ({len(odd)} odd inputs), {counts['changed']} changed by RDKit")
    print("  ".join(f"{c}={counts[c]}" for c in columns))
    if not args.brief:
        for row in details[: args.show]:
            print("  " + " | ".join(row))
    return all(counts[c] == 0 for c in ("differ", "stereo", "z_fail"))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("smiles", type=Path)
    parser.add_argument("--brief", action="store_true", help="only print the counts")
    parser.add_argument("--limit", type=int, default=0, help="read at most N molecules")
    parser.add_argument("--per-reaction", type=int, default=40, help="reactant tuples per reaction")
    parser.add_argument("--seed", type=int, default=0, help="another choice of reactants")
    parser.add_argument(
        "--rdkit-src",
        type=Path,
        help="RDKit source tree, for its tests and normalization transforms",
    )
    parser.add_argument("--per-denormalization", type=int, default=150, help="inputs made per denormalizing reaction")
    parser.add_argument("--no-normalize", action="store_true")
    parser.add_argument("--no-reactions", action="store_true")
    parser.add_argument("--show", type=int, default=20, help="differences to print")
    parser.add_argument(
        "--variants",
        type=int,
        default=6,
        help="atom orders tried to see whether RDKit is consistent",
    )
    parser.add_argument("--zchem", default="zig-out/bin/zchem")
    parser.add_argument("--out", type=Path, default=Path("work/reactions"))
    args = parser.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    stem = args.smiles.stem
    ok = True
    with tempfile.TemporaryDirectory() as tmp_name:
        tmp = Path(tmp_name)
        mols, skipped = load_molecules(args.smiles, args.limit, args.zchem, tmp)
        print(f"{len(mols)} molecules ({skipped} skipped: unreadable or different plain round trip)")
        if not args.no_reactions:
            ok = compare_reactions(args, mols, tmp, args.out, stem) and ok
        if not args.no_normalize:
            ok = compare_normalizer(args, mols, tmp, args.out, stem) and ok
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
