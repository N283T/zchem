#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of `zchem standardize` against RDKit's rdMolStandardize.

Every operation is run by both toolkits on every SMILES both accept:

    fragments          --fragments                  Chem.GetMolFrags(asMols=True)
    largest            --largest-fragment           LargestFragmentChooser().choose
    largest_organic    ... --prefer-organic         LargestFragmentChooser(preferOrganic=True)
    uncharge           --uncharge                   Uncharger().uncharge
    uncharge_force     --uncharge --force           Uncharger(force=True)
    uncharge_protons   --uncharge --protonation-only  Uncharger(protonationOnly=True)
    uncharge_input     --uncharge --no-canonical-order  Uncharger(canonicalOrder=False)
    fragment_parent    --parent fragment --skip-standardize  FragmentParent(skipStandardize=True)
    charge_parent      --largest-fragment --uncharge  Uncharger().uncharge(LargestFragmentChooser().choose(m))
    no_stereo          --no-stereo                  Chem.RemoveStereochemistry
    no_isotopes        --no-isotopes                IsotopeParent(skipStandardize=True)
    no_atom_maps       --no-atom-maps               atom.SetAtomMapNum(0)
    metal              --disconnect-metals          MetalDisconnector().Disconnect
    metal_split        ... --split-grignards --split-aromatic-c  MetalDisconnector(splitGrignards, splitAromaticC)
    reionize           --reionize                   Reionizer().reionize
    reionize_input     --reionize --no-canonical-order  Reionizer().reionize
    remove_fragments   --remove-fragments           FragmentRemover().remove
    cleanup            --cleanup                    Cleanup
    fragment_parent_full  --parent fragment         FragmentParent
    charge_parent_skip    --parent charge --skip-standardize  ChargeParent(skipStandardize=True)
    charge_parent_full    --parent charge           ChargeParent
    isotope_parent_full   --parent isotope          IsotopeParent
    stereo_parent_full    --parent stereo           StereoParent

`charge_parent` is the composition of the two steps alone; RDKit's
`ChargeParent` also runs `Cleanup` (normalizes functional groups,
disconnects metals and reionizes), which `charge_parent_skip` and
`charge_parent_full` compare. `--charge-parent-info` counts how often
RDKit's three variants agree with each other (slow).

`reionize_input` takes the first match of each acid and base pattern, as
RDKit does, instead of the one with the lowest canonical rank; it depends on
the atom order by design and is left out of the self check.

Both results are brought to RDKit canonical SMILES: zchem's output read by
RDKit, and RDKit's result sanitized, its stereo cleaned up
(`AssignStereochemistry(cleanIt=True, force=True)`, as RDKit's own parents
do afterwards), written and read back. A difference is put in one of these
columns:

    differ         the results are different molecules: must be explained
    smiles_only    the SMILES differ but the InChI agree
    rd_unreadable  RDKit's result cannot be sanitized or read back (the
                   uncharger made an atom with an impossible valence, or left
                   aromatic flags on a ring that is no longer aromatic), or
                   it is a parent RDKit made from a clean-up result it
                   cannot read back; zchem's result is a valid molecule
    rank           the toolkits made a choice that depends on the order of
                   the atoms, and chose differently: which of several sites
                   keep their charge when not all are neutralized (same
                   skeleton, same net charge, same number of hydrogens), or
                   which of several fragments of equal size and weight is
                   the largest
    z_fail         zchem could not standardize the molecule
    self           zchem's result changes when the input is written in
                   another atom order (must be 0; not checked for
                   uncharge_input and reionize_input, which depend on the
                   order by design). The orders are zchem's canonical SMILES
                   of the input, shuffled, against the same unshuffled.

Molecules whose plain round trip already differs (zchem's canonical SMILES
read by RDKit is not RDKit's canonical SMILES of the input; see
compare_rdkit.py) are left out and counted as `skipped`. For a file of
SMILES written by RDKit, pass `--smiles-dialect rdkit`.

Details go to `OUT/STEM.OPERATION.tsv` as
`KIND<TAB>INPUT<TAB>zchem<TAB>RDKit<TAB>NAME`.

Usage:
    uv run scripts/compare_standardize.py FILE.smi [--limit N] [--shuffles K]
                    [--smiles-dialect D] [--zchem PATH] [--out DIR] [--brief]
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
from collections import Counter
from collections.abc import Callable
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

KINDS = (
    "differ",
    "smiles_only",
    "rd_unreadable",
    "rank",
    "tie",
    "truncated",
    "kekule",
    "mappings",
    "unsanitized",
    "rd_stereo",
    "stereo_only",
    "both_fail",
    "z_fail",
    "self",
)


def read_lines(path: Path, limit: int | None) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    with path.open() as fh:
        for n, line in enumerate(fh):
            parts = line.split()
            if not parts or parts[0].lower() in {"smiles", "smi"}:
                continue
            if len(parts) > 1 and parts[1].startswith("|"):
                # A CXSMILES block belongs to the molecule.
                parts = [f"{parts[0]} {parts[1]}", *parts[2:]]
            out.append((parts[0], parts[1] if len(parts) > 1 else str(n + 1)))
            if limit and len(out) >= limit:
                break
    return out


def run_zchem(zchem: str, command: list[str], smiles: list[str]) -> list[str | None]:
    """Runs a zchem command on a batch; a failed line comes back as None."""
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        # A trailing marker column keeps empty SMILES lines distinguishable.
        fh.write("".join(f"{s}\tx\n" for s in smiles))
        tmp = fh.name
    try:
        proc = subprocess.run([zchem, *command, tmp], capture_output=True, text=True, check=False)
    finally:
        Path(tmp).unlink()
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem {' '.join(command)} failed ({proc.returncode}):\n{proc.stderr[-2000:]}")
    lines = proc.stdout.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if len(lines) != len(smiles):
        sys.exit(f"zchem returned {len(lines)} lines for {len(smiles)} inputs")
    failed: set[int] = set()
    for err in proc.stderr.splitlines():
        if err.startswith("line "):
            failed.add(int(err.split(":")[0][5:]) - 1)
    return [None if i in failed else ln.rsplit("\t", 1)[0] for i, ln in enumerate(lines)]


# With --cx the keys are CXSMILES with the enhanced stereo groups.
CX = False


def key(mol: Chem.Mol) -> str:
    """The string results are compared by: canonical SMILES, with --cx
    followed by the enhanced stereo groups."""
    if not CX:
        return Chem.MolToSmiles(mol)
    return Chem.MolToCXSmiles(mol, Chem.SmilesWriteParams(), Chem.CXSmilesFields.CX_ENHANCEDSTEREO)


def canonical(smiles: str | None) -> tuple[str | None, Chem.Mol | None]:
    """RDKit canonical SMILES of a SMILES string, and the molecule."""
    if smiles is None:
        return None, None
    mol = Chem.MolFromSmiles(smiles)
    return (None, None) if mol is None else (key(mol), mol)


def settle(result: Chem.Mol) -> tuple[str | None, Chem.Mol | None, str]:
    """An RDKit result as a registration would store it: canonical SMILES
    and molecule after a round trip, plus the SMILES as first written.

    The uncharger hands back a molecule it has not sanitized again, and
    writing that as it is can lose information: an atom that kept a chiral
    tag it no longer qualifies for is written without its hydrogen in a
    molecule of several fragments (`[Mo@@-]` neutralized to `[MoH]` comes
    out as `[Mo]`)."""
    written = Chem.MolToSmiles(result)
    clean = Chem.Mol(result)
    try:
        Chem.SanitizeMol(clean)
        Chem.AssignStereochemistry(clean, cleanIt=True, force=True)
    except Exception:  # noqa: BLE001 - an invalid result
        return None, None, written
    if CX:
        clean = prune_stereo_groups(clean)
    settled, mol = canonical(Chem.MolToCXSmiles(clean) if CX else Chem.MolToSmiles(clean))
    return settled, mol, written


def prune_stereo_groups(mol: Chem.Mol) -> Chem.Mol:
    """The molecule without the members of enhanced stereo groups that have
    no chiral tag. RDKit leaves an atom in its group when a step (the
    tautomer canonicalization, for one) removes its configuration; zchem
    takes it out, as RDKit's own readers do."""
    groups = mol.GetStereoGroups()
    unspecified = Chem.ChiralType.CHI_UNSPECIFIED
    if all(a.GetChiralTag() != unspecified for g in groups for a in g.GetAtoms()):
        return mol
    kept = []
    for g in groups:
        ids = [a.GetIdx() for a in g.GetAtoms() if a.GetChiralTag() != unspecified]
        if ids:
            kept.append(Chem.CreateStereoGroup(g.GetGroupType(), mol, ids, [], g.GetReadId()))
    out = Chem.RWMol(mol)
    out.SetStereoGroups(kept)
    return out.GetMol()


def inchi(mol: Chem.Mol | None) -> str | None:
    if mol is None:
        return None
    try:
        return Chem.MolToInchi(mol) or None
    except Exception:  # noqa: BLE001 - InChI can fail on odd inputs
        return None


def skeleton(mol: Chem.Mol) -> tuple[str, int, int]:
    """What does not depend on where the protons sit: the heavy-atom graph,
    the net charge and the number of hydrogens."""
    bare = Chem.RWMol(mol)
    Chem.Kekulize(bare, clearAromaticFlags=True)
    hydrogens = 0
    for a in bare.GetAtoms():
        hydrogens += a.GetTotalNumHs()
        a.SetFormalCharge(0)
        a.SetNumExplicitHs(0)
        a.SetNoImplicit(True)
        a.SetNumRadicalElectrons(0)
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for b in bare.GetBonds():
        # Where the double bonds of a ring went depends on the protons too.
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetStereo(Chem.BondStereo.STEREONONE)
    return (
        Chem.MolToSmiles(bare, isomericSmiles=False),
        Chem.GetFormalCharge(mol),
        hydrogens,
    )


def same_skeleton(a: Chem.Mol, b: Chem.Mol) -> bool:
    try:
        return skeleton(a) == skeleton(b)
    except Exception:  # noqa: BLE001 - kekulization of an odd result
        return False


def without_protons(mol: Chem.Mol) -> str | None:
    """The molecule with every charge and hydrogen taken away but its bonds
    and stereo marks kept, as a string to compare: equal for two molecules
    that differ only in which sites are ionized, also where those sites are
    told apart by stereo alone."""
    bare = Chem.RWMol(mol)
    for a in bare.GetAtoms():
        a.SetFormalCharge(0)
        a.SetNumExplicitHs(0)
        a.SetNoImplicit(True)
        a.SetNumRadicalElectrons(0)
    try:
        bare.UpdatePropertyCache(strict=False)
        return Chem.MolToSmiles(bare)
    except Exception:  # noqa: BLE001
        return None


def same_but_protons(a: Chem.Mol, b: Chem.Mol) -> bool:
    if Chem.GetFormalCharge(a) != Chem.GetFormalCharge(b):
        return False
    if sum(x.GetTotalNumHs() for x in a.GetAtoms()) != sum(x.GetTotalNumHs() for x in b.GetAtoms()):
        return False
    key = without_protons(a)
    if key is not None and key == without_protons(b):
        return True
    # RDKit does not canonicalize the stereo of such a stripped molecule
    # reliably (meso compounds). Neutralizing every site that can be is the
    # other way to make the choice of sites disappear.
    try:
        forced = [settle(UNCHARGERS["force"].uncharge(m))[0] for m in (a, b)]
    except Exception:  # noqa: BLE001
        return False
    return forced[0] is not None and forced[0] == forced[1]


def fragment_size(mol: Chem.Mol) -> tuple[int, int]:
    """The two numbers LargestFragmentChooser compares before the SMILES
    (the weight in tenths)."""
    atoms = sum(1 + a.GetTotalNumHs() for a in mol.GetAtoms())
    weight = sum(
        1000 * a.GetAtomicNum() + 10 * a.GetIsotope() - a.GetFormalCharge() + 10 * a.GetTotalNumHs()
        for a in mol.GetAtoms()
    )
    return atoms, weight


UNCHARGERS = {
    "default": rdMolStandardize.Uncharger(),
    "force": rdMolStandardize.Uncharger(True, True),
    "protons": rdMolStandardize.Uncharger(True, False, True),
    "input": rdMolStandardize.Uncharger(False),
}
CHOOSER = rdMolStandardize.LargestFragmentChooser()
METALS = rdMolStandardize.MetalDisconnector()
_split_options = rdMolStandardize.MetalDisconnectorOptions()
_split_options.splitGrignards = True
_split_options.splitAromaticC = True
METALS_SPLIT = rdMolStandardize.MetalDisconnector(_split_options)
REIONIZER = rdMolStandardize.Reionizer()
REMOVER = rdMolStandardize.FragmentRemover()
TAUTOMERS = rdMolStandardize.TautomerEnumerator()
TAUTOMER_COMPLETED = rdMolStandardize.TautomerEnumeratorStatus.Completed
CHOOSER_ORGANIC = rdMolStandardize.LargestFragmentChooser(preferOrganic=True)


def tied_fragments(source: Chem.Mol, rmol: Chem.Mol) -> list[Chem.Mol]:
    """The fragments of the input that tie with RDKit's choice."""
    size = fragment_size(rmol)
    out = []
    for frag in Chem.GetMolFrags(source, asMols=True):
        _, mol = canonical(Chem.MolToSmiles(frag))
        if mol is not None and fragment_size(mol) == size:
            out.append(mol)
    return out


def rd_no_stereo(mol: Chem.Mol) -> Chem.Mol:
    out = Chem.Mol(mol)
    Chem.RemoveStereochemistry(out)
    return out


def rd_no_atom_maps(mol: Chem.Mol) -> Chem.Mol:
    out = Chem.Mol(mol)
    for a in out.GetAtoms():
        a.SetAtomMapNum(0)
    return out


def rd_charge_parent(mol: Chem.Mol) -> Chem.Mol:
    return UNCHARGERS["default"].uncharge(CHOOSER.choose(mol))


def rd_fragment_parent(mol: Chem.Mol) -> Chem.Mol:
    return rdMolStandardize.FragmentParent(mol, skipStandardize=True)


def rd_isotope_parent(mol: Chem.Mol) -> Chem.Mol:
    return rdMolStandardize.IsotopeParent(mol, skipStandardize=True)


def rd_parent(function: Callable[..., Chem.Mol], skip: bool) -> Callable[[Chem.Mol], Chem.Mol]:
    return lambda mol: function(mol, skipStandardize=skip)


# name, zchem options, RDKit function, the order-dependent choices it makes:
# "f" a largest fragment, "c" charged sites
OPERATIONS: list[tuple[str, list[str], Callable[[Chem.Mol], Chem.Mol], str]] = [
    ("fragments", ["--fragments"], lambda m: m, ""),
    ("largest", ["--largest-fragment"], CHOOSER.choose, "f"),
    (
        "largest_organic",
        ["--largest-fragment", "--prefer-organic"],
        CHOOSER_ORGANIC.choose,
        "f",
    ),
    ("uncharge", ["--uncharge"], UNCHARGERS["default"].uncharge, "c"),
    ("uncharge_force", ["--uncharge", "--force"], UNCHARGERS["force"].uncharge, "c"),
    (
        "uncharge_protons",
        ["--uncharge", "--protonation-only"],
        UNCHARGERS["protons"].uncharge,
        "c",
    ),
    (
        "uncharge_input",
        ["--uncharge", "--no-canonical-order"],
        UNCHARGERS["input"].uncharge,
        "",
    ),
    (
        "fragment_parent",
        ["--parent", "fragment", "--skip-standardize"],
        rd_fragment_parent,
        "f",
    ),
    ("charge_parent", ["--largest-fragment", "--uncharge"], rd_charge_parent, "fc"),
    ("no_stereo", ["--no-stereo"], rd_no_stereo, ""),
    ("no_isotopes", ["--no-isotopes"], rd_isotope_parent, ""),
    ("no_atom_maps", ["--no-atom-maps"], rd_no_atom_maps, ""),
    ("metal", ["--disconnect-metals"], METALS.Disconnect, "c"),
    (
        "metal_split",
        ["--disconnect-metals", "--split-grignards", "--split-aromatic-c"],
        METALS_SPLIT.Disconnect,
        "c",
    ),
    ("reionize", ["--reionize"], REIONIZER.reionize, "c"),
    ("reionize_input", ["--reionize", "--no-canonical-order"], REIONIZER.reionize, "c"),
    ("remove_fragments", ["--remove-fragments"], REMOVER.remove, ""),
    ("cleanup", ["--cleanup"], rdMolStandardize.Cleanup, "c"),
    (
        "fragment_parent_full",
        ["--parent", "fragment"],
        rd_parent(rdMolStandardize.FragmentParent, False),
        "fc",
    ),
    (
        "charge_parent_skip",
        ["--parent", "charge", "--skip-standardize"],
        rd_parent(rdMolStandardize.ChargeParent, True),
        "fc",
    ),
    (
        "charge_parent_full",
        ["--parent", "charge"],
        rd_parent(rdMolStandardize.ChargeParent, False),
        "fc",
    ),
    (
        "isotope_parent_full",
        ["--parent", "isotope"],
        rd_parent(rdMolStandardize.IsotopeParent, False),
        "c",
    ),
    (
        "stereo_parent_full",
        ["--parent", "stereo"],
        rd_parent(rdMolStandardize.StereoParent, False),
        "c",
    ),
    ("tautomer", ["--tautomer"], TAUTOMERS.Canonicalize, "t"),
    (
        "tautomer_parent_skip",
        ["--parent", "tautomer", "--skip-standardize"],
        rd_parent(rdMolStandardize.TautomerParent, True),
        "ct",
    ),
    (
        "tautomer_parent_full",
        ["--parent", "tautomer"],
        rd_parent(rdMolStandardize.TautomerParent, False),
        "ct",
    ),
    (
        "super_parent_skip",
        ["--parent", "super", "--skip-standardize"],
        rd_parent(rdMolStandardize.SuperParent, True),
        "fct",
    ),
    (
        "super_parent_full",
        ["--parent", "super"],
        rd_parent(rdMolStandardize.SuperParent, False),
        "fct",
    ),
    ("tautomers", ["tautomers"], lambda m: m, ""),
]

# Operations that run RDKit's Cleanup, whose normalization keeps a product
# its own sanitization rejected: such a result is counted as unreadable when
# RDKit cannot read back the SMILES it writes for it.
WITH_CLEANUP = {
    "cleanup",
    "fragment_parent_full",
    "charge_parent_skip",
    "charge_parent_full",
    "isotope_parent_full",
    "stereo_parent_full",
    "tautomer_parent_skip",
    "tautomer_parent_full",
    "super_parent_skip",
    "super_parent_full",
}

# Operations whose result depends on the atom order by design.
ORDER_DEPENDENT = {"uncharge_input", "reionize_input"}


def fragment_key(smiles: str) -> str:
    """Canonical SMILES of the fragments of a `--fragments` line, one by one
    (so that reading them together cannot hide a fragment that was cut
    wrongly), sorted. With --cx the line is one CXSMILES (its block numbers
    the atoms of all fragments), read whole and then split."""
    if CX:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return "?"
        return ".".join(sorted(key(f) for f in Chem.GetMolFrags(mol, asMols=True)))
    keys = []
    for part in smiles.split("."):
        key_text, _ = canonical(part)
        keys.append(key_text if key_text is not None else "?")
    return ".".join(sorted(keys))


def rd_tautomers(mol: Chem.Mol) -> tuple[set[str], bool]:
    """RDKit's tautomers of a molecule as canonical SMILES, and whether the
    enumeration completed."""
    res = TAUTOMERS.Enumerate(mol)
    # Read back, as zchem's SMILES are: a hydrogen atom kept for a cis/trans
    # mark the enumeration removed goes then.
    return {plain(Chem.MolToSmiles(t)) for t in res}, res.status == TAUTOMER_COMPLETED


def plain(smiles: str) -> str:
    """RDKit canonical SMILES without CXSMILES extensions."""
    mol = Chem.MolFromSmiles(smiles)
    return "?" if mol is None else Chem.MolToSmiles(mol)


def tautomer_tie(source: Chem.Mol, zmol: Chem.Mol, rmol: Chem.Mol) -> str | None:
    """`truncated` when RDKit's enumeration of the input stopped at a limit;
    `tie` when zchem's result is a tautomer of RDKit's with the same RDKit
    score, so that only the tie-break by canonical SMILES, which differs
    between the toolkits, sets them apart."""
    if not rd_tautomers(source)[1]:
        return "truncated"
    others, done = rd_tautomers(rmol)
    if not done:
        return "truncated"
    # Enumerations are not symmetric: the input's set is the one RDKit chose from.
    others |= rd_tautomers(source)[0]
    flat = {flat_smiles(t) for t in others}
    if flat_smiles(Chem.MolToSmiles(zmol)) in flat and TAUTOMERS.ScoreTautomer(zmol) == TAUTOMERS.ScoreTautomer(rmol):
        # Equal scores: the tie-break by number of stereo marks (counted on
        # cleaned-up stereo in zchem, as left by the transforms in RDKit)
        # and then by canonical SMILES decides.
        return "tie"
    return None


def flat_smiles(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    return "?" if mol is None else Chem.MolToSmiles(mol, isomericSmiles=False)


def cip_labels(mol: Chem.Mol) -> Counter[str]:
    return Counter(label for _, label in Chem.FindMolChiralCenters(mol, useLegacyImplementation=False))


def rd_inverted(source: Chem.Mol, zmol: Chem.Mol, rmol: Chem.Mol) -> bool:
    """The two results are the same tautomer and differ in stereo only, and
    zchem's centres keep the descriptors of the input while RDKit's do not:
    RDKit's canonical tautomer inverts a centre the tautomerism does not
    touch."""
    if Chem.MolToSmiles(zmol, isomericSmiles=False) != Chem.MolToSmiles(rmol, isomericSmiles=False):
        return False
    src = cip_labels(source)
    return cip_labels(zmol) <= src and not cip_labels(rmol) <= src


def classify(choices: str, source: Chem.Mol, zmol: Chem.Mol, rmol: Chem.Mol) -> str:
    """The column for two results whose canonical SMILES differ."""
    if "t" in choices:
        kind = tautomer_tie(source, zmol, rmol)
        if kind is not None:
            return kind
        if rd_inverted(source, zmol, rmol):
            return "rd_stereo"
        if Chem.MolToSmiles(zmol, isomericSmiles=False) == Chem.MolToSmiles(rmol, isomericSmiles=False):
            return "stereo_only"
    if "f" in choices:
        if "c" in choices:
            # The fragments that tie with the one RDKit neutralized.
            candidates = tied_fragments(source, settle(CHOOSER.choose(source))[1])
        else:
            candidates = tied_fragments(source, rmol)
        if "c" in choices:
            # Each tied fragment, neutralized: any of them is a fair parent.
            neutral = []
            for frag in candidates:
                try:
                    neutral.append(settle(UNCHARGERS["default"].uncharge(frag))[1])
                except Exception:  # noqa: BLE001
                    continue
            candidates = [m for m in neutral if m is not None]
            z_key = Chem.MolToSmiles(zmol)
            if any(z_key == Chem.MolToSmiles(m) or same_but_protons(zmol, m) for m in candidates):
                return "rank"
        elif Chem.MolToSmiles(zmol) in {Chem.MolToSmiles(m) for m in candidates}:
            return "rank"
    flat_z = Chem.MolToSmiles(zmol, isomericSmiles=False)
    flat_r = Chem.MolToSmiles(rmol, isomericSmiles=False)
    if "c" in choices and (same_but_protons(zmol, rmol) or (flat_z != flat_r and same_skeleton(zmol, rmol))):
        return "rank"
    z_inchi = inchi(zmol)
    if z_inchi is not None and z_inchi == inchi(rmol):
        return "smiles_only"
    return "differ"


def rd_cleanup_sanitized(mol: Chem.Mol) -> Chem.Mol:
    """RDKit's Cleanup with the molecule sanitized after each step, as zchem
    keeps it."""
    out = METALS.Disconnect(Chem.RemoveHs(mol))
    Chem.SanitizeMol(out)
    rw = Chem.RWMol(out)
    rdMolStandardize.Normalizer().normalizeInPlace(rw)
    Chem.SanitizeMol(rw)
    out = REIONIZER.reionize(rw)
    Chem.SanitizeMol(out)
    Chem.AssignStereochemistry(out, cleanIt=True, force=True)
    return out


def rd_sanitized_parent(name: str, mol: Chem.Mol) -> Chem.Mol:
    """An operation of WITH_CLEANUP composed of RDKit's parts with
    `rd_cleanup_sanitized` as the clean-up."""
    clean = rd_cleanup_sanitized
    full = not name.endswith("_skip")
    if name == "cleanup":
        return clean(mol)
    if name == "fragment_parent_full":
        return CHOOSER.choose(clean(mol))
    if name.startswith("charge_parent"):
        return clean(UNCHARGERS["default"].uncharge(CHOOSER.choose(clean(mol) if full else mol)))
    if name == "isotope_parent_full":
        return rdMolStandardize.IsotopeParent(clean(mol), skipStandardize=True)
    if name == "stereo_parent_full":
        return rdMolStandardize.StereoParent(clean(mol), skipStandardize=True)
    if name.startswith("tautomer_parent"):
        return clean(TAUTOMERS.Canonicalize(clean(mol) if full else mol))
    # The super parent.
    out = rd_sanitized_parent("charge_parent_skip", clean(mol) if full else mol)
    out = rdMolStandardize.IsotopeParent(out, skipStandardize=True)
    out = rdMolStandardize.StereoParent(out, skipStandardize=True)
    return rd_sanitized_parent("tautomer_parent_skip", out)


def kekule_choice(source: Chem.Mol, zs: str, r_key: str, z_line: str, full_line: str) -> bool:
    """The canonical tautomers differ because the enumerations went through
    different Kekule structures: both lie in zchem's enumeration over every
    Kekule structure of the input, and one toolkit never saw the other's."""
    z, r = flat_smiles(zs), flat_smiles(r_key)
    full = {flat_smiles(t) for t in full_line.partition("\t")[0].split()}
    z_set = {flat_smiles(t) for t in z_line.partition("\t")[0].split()}
    r_set = {flat_smiles(t) for t in rd_tautomers(source)[0]}
    return z in full and r in full and (z not in r_set or r not in z_set)


def rd_cleanup_unreadable(mol: Chem.Mol) -> bool:
    """RDKit's Cleanup of the molecule is a structure RDKit cannot read back
    from the SMILES it writes for it. A parent made from that has gone
    through a sanitization that turned the ring RDKit could not kekulize
    into a saturated one, with hydrogens the molecule never had."""
    try:
        written = Chem.MolToSmiles(rdMolStandardize.Cleanup(mol))
    except Exception:  # noqa: BLE001 - RDKit's failure
        return True
    return Chem.MolFromSmiles(written) is None


def settle_differ(
    zchem: str,
    command: list[str],
    name: str,
    choices: str,
    smiles: list[str],
    mols: dict[int, Chem.Mol],
    pending: list[tuple[int, str, str | None, str | None, str, str]],
    record: Callable[[str, int, str | None, str | None], None],
) -> None:
    """Results that differ for no reason `classify` knows (and canonical
    tautomers of which it knows only that their InChI agree, which every
    pair of tautomers does) are checked twice more. `rank`: zchem's result in input order (`--no-canonical-order`) is
    RDKit's, so the difference is a choice RDKit makes in atom order (which
    site, which metal). `unsanitized`: RDKit's own steps give zchem's result
    when the molecule is sanitized between them, as zchem keeps it; RDKit's
    clean-up reionizes the rings of a metallocene in the Kekule form the
    input had, zchem in their aromatic form."""
    if not pending:
        return
    in_order: list[str | None] = [None] * len(pending)
    if "c" in choices:
        in_order = run_zchem(zchem, [*command, "--no-canonical-order"], [smiles[i] for i, *_ in pending])
    z_sets: list[str | None] = [None] * len(pending)
    full_sets: list[str | None] = [None] * len(pending)
    if "t" in choices:
        dialect = command[command.index("--smiles-dialect") :][:2]
        inputs = [smiles[i] for i, *_ in pending]
        z_sets = run_zchem(zchem, ["tautomers", *dialect], inputs)
        full_sets = run_zchem(zchem, ["tautomers", "--all-kekule", *dialect], inputs)
    for (i, zs, z_key, r_key, r_written, kind), again, z_set, full in zip(pending, in_order, z_sets, full_sets):
        if again is not None and canonical(again)[0] == r_key:
            kind = "rank"
        elif z_set is not None and full is not None and kekule_choice(mols[i], zs, r_key or "", z_set, full):
            kind = "kekule"
        elif name in WITH_CLEANUP:
            try:
                alt = settle(rd_sanitized_parent(name, mols[i]))[0]
            except Exception:  # noqa: BLE001 - RDKit's failure
                alt = None
            if alt is not None and alt == z_key:
                kind = "unsanitized"
        record(kind, i, zs, r_written)


def compare_tautomer_sets(
    i: int,
    mol: Chem.Mol,
    zs: str | None,
    stats: Counter[str],
    record: Callable[[str, int, str | None, str | None], None],
) -> None:
    """Compares a `zchem tautomers` line (SMILES separated by spaces, a tab,
    the status) with RDKit's enumeration, as sets of RDKit canonical SMILES."""
    r_set, r_done = rd_tautomers(mol)
    r_written = " ".join(sorted(r_set))
    if zs is None:
        record("z_fail", i, None, r_written)
        return
    z_text, _, z_status = zs.partition("\t")
    z_set = {canonical(t)[0] or "?" + t for t in z_text.split()}
    z_done = z_status == "completed"
    stats["n_set"] += 1
    stats["changed"] += len(r_set) > 1
    same = z_set == r_set
    stats["same_set"] += same
    stats["rd_truncated"] += not r_done
    stats["z_truncated"] += not z_done
    if not (r_done and z_done):
        stats["trunc_same"] += same
    if same:
        return
    if not (r_done and z_done):
        record("truncated", i, z_text, r_written)
        return
    only_z = " ".join(sorted(z_set - r_set))
    only_r = " ".join(sorted(r_set - z_set))
    # Decided once zchem has enumerated over every Kekule structure.
    KEKULE_PENDING.append((i, z_set | r_set, f"{z_text} (only zchem: {only_z})", f"{r_written} (only RDKit: {only_r})"))


# Sets that differ, to be checked against zchem's enumeration over every
# Kekule structure: (index, union of both sets, zchem text, RDKit text).
KEKULE_PENDING: list[tuple[int, set[str], str, str]] = []


def settle_kekule(
    zchem: str, dialect: list[str], smiles: list[str], record: Callable[[str, int, str | None, str | None], None]
) -> None:
    """Sets that differ, checked against two more zchem enumerations.
    `mappings`: with one mapping per set of atoms (`--unique-matches`), as
    RDKit takes them, zchem's set is RDKit's. `kekule`: both sets lie, stereo
    aside, within zchem's enumeration over every Kekule structure
    (`--all-kekule`, with every mapping and with one per set of atoms, and
    with wider limits): the toolkits matched the transforms against
    different Kekule structures, each its own canonical one. `differ`
    otherwise."""
    if not KEKULE_PENDING:
        return
    inputs = [smiles[i] for i, _, _, _ in KEKULE_PENDING]
    unique = run_zchem(zchem, ["tautomers", "--unique-matches", *dialect], inputs)
    wide = ["--all-kekule", "--max-transforms", "20000", "--max-tautomers", "5000"]
    lines = run_zchem(zchem, ["tautomers", *wide, *dialect], inputs)
    lines_one = run_zchem(zchem, ["tautomers", *wide, "--unique-matches", *dialect], inputs)

    def flat_set(line: str | None) -> set[str] | None:
        if line is None:
            return None
        text, _, status = line.partition("\t")
        return {flat_smiles(t) for t in text.split()} if status == "completed" else None

    for (i, union, z_text, r_text), one, line, line_one in zip(KEKULE_PENDING, unique, lines, lines_one):
        r_set = {flat_smiles(t) for t in r_text.partition(" (only")[0].split()}
        one_set, full, full_one = flat_set(one), flat_set(line), flat_set(line_one)
        if full is not None and full_one is not None:
            full |= full_one
        if one_set is not None and one_set == r_set:
            kind = "mappings"
        elif full is not None and {flat_smiles(t) for t in union} <= full:
            kind = "kekule"
        else:
            kind = "differ"
        record(kind, i, z_text, r_text)
    KEKULE_PENDING.clear()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--shuffles", type=int, default=2, help="atom orders tried for the self check")
    ap.add_argument(
        "--smiles-dialect",
        default="opensmiles",
        help="how zchem reads FILE: opensmiles or rdkit",
    )
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare"))
    ap.add_argument("--only", help="comma-separated operations to run")
    ap.add_argument(
        "--charge-parent-info",
        action="store_true",
        help="compare RDKit's ChargeParent variants",
    )
    ap.add_argument("--brief", action="store_true", help="one line per operation")
    ap.add_argument("--cx", action="store_true", help="compare enhanced stereo groups too (CXSMILES)")
    args = ap.parse_args()
    global CX
    CX = args.cx
    cx = ["--cx"] if args.cx else []

    dialect = ["--smiles-dialect", args.smiles_dialect]
    lines = read_lines(args.file, args.limit)
    smiles = [s for s, _ in lines]
    z_canon = run_zchem(args.zchem, ["canon", *dialect, *cx], smiles)

    # The molecules both toolkits read as the same thing.
    kept: list[int] = []
    mols: dict[int, Chem.Mol] = {}
    n_rdkit_rejects = n_zchem_rejects = n_skipped = 0
    for i, (smi, zc) in enumerate(zip(smiles, z_canon)):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            n_rdkit_rejects += 1
            continue
        if zc is None:
            n_zchem_rejects += 1
            continue
        if canonical(zc)[0] != (settle(mol)[0] if CX else key(mol)):
            n_skipped += 1
            continue
        kept.append(i)
        mols[i] = mol
    inputs = [smiles[i] for i in kept]
    # zchem's own SMILES read the same in both dialects. The self check
    # compares the shuffled spellings with the unshuffled canonical one, not
    # with the input: which atoms a SMILES writes in brackets decides which
    # get implicit hydrogens once they lose a bond to a metal.
    canonical_inputs = [z_canon[i] or "" for i in kept]
    shuffled = [
        [s or "" for s in run_zchem(args.zchem, ["canon", *dialect, *cx, "--shuffle", str(seed)], inputs)]
        for seed in range(1, args.shuffles + 1)
    ]

    args.out.mkdir(parents=True, exist_ok=True)
    only = set(args.only.split(",")) if args.only else None
    if not args.brief:
        print(f"file      {args.file}")
        print(f"molecules {len(smiles)}")
        print(f"compared  {len(kept)}  (RDKit rejects {n_rdkit_rejects}, zchem rejects {n_zchem_rejects},")
        print(f"          skipped {n_skipped}: the plain round trip already differs)")
        print(f"{'operation':<21}" + "".join(f"{k:>14}" for k in ("changed", *KINDS)))

    for name, options, rd_function, choices in OPERATIONS:
        if only and name not in only:
            continue
        if name == "tautomers" and args.cx:
            continue
        command = options if name == "tautomers" else ["standardize", *options, *cx]
        z_out = run_zchem(args.zchem, [*command, *dialect], inputs)
        stats: Counter[str] = Counter()
        rows: list[str] = []
        pending: list[tuple[int, str, str | None, str | None, str, str]] = []

        def record(kind: str, i: int, z: str | None, r: str | None) -> None:
            stats[kind] += 1  # noqa: B023 - used within the iteration only
            rows.append(f"{kind}\t{smiles[i]}\t{z}\t{r}\t{lines[i][1]}")  # noqa: B023

        for i, zs in zip(kept, z_out):
            mol = mols[i]
            if name == "fragments":
                r_frags = Chem.GetMolFrags(mol, asMols=True)
                r_written = ".".join(Chem.MolToSmiles(f) for f in r_frags)
                r_key = ".".join(sorted(key(f) for f in r_frags)) if CX else fragment_key(r_written)
                if zs is None:
                    record("z_fail", i, None, r_written)
                elif fragment_key(zs) != r_key:
                    record("differ", i, zs, r_written)
                stats["changed"] += "." in r_written
                continue
            if name == "tautomers":
                compare_tautomer_sets(i, mol, zs, stats, record)
                continue
            try:
                r_key, rmol, r_written = settle(rd_function(mol))
            except Exception as err:  # noqa: BLE001 - reported as RDKit's failure
                r_key, rmol, r_written = None, None, f"({type(err).__name__})"
            if zs is None:
                record("both_fail" if rmol is None and r_written.startswith("(") else "z_fail", i, None, r_written)
                continue
            z_key, zmol = canonical(zs)
            if r_key is not None and r_key != key(mol):
                stats["changed"] += 1
            if z_key is not None and z_key == r_key:
                continue
            if rmol is not None and name in WITH_CLEANUP and Chem.MolFromSmiles(r_written) is None:
                rmol = None
            if rmol is not None and name.endswith("_full") and rd_cleanup_unreadable(mol):
                rmol = None
            if rmol is None:
                record("rd_unreadable", i, zs, r_written)
            elif zmol is None:
                # RDKit cannot read what zchem wrote.
                record("differ", i, zs, r_written)
            else:
                kind = classify(choices, mol, zmol, rmol)
                if kind == "differ" or (kind == "smiles_only" and "t" in choices):
                    pending.append((i, zs, z_key, r_key, r_written, kind))
                else:
                    record(kind, i, zs, r_written)
        settle_differ(args.zchem, [*command, *dialect, *cx], name, choices, smiles, mols, pending, record)

        if name == "tautomers":
            settle_kekule(args.zchem, dialect, smiles, record)

        # Self check: the same operation on other atom orders, results
        # compared as zchem writes them.
        if name not in ORDER_DEPENDENT:

            def ordered(results: list[str | None]) -> list[str | None]:
                if name not in ("fragments", "tautomers"):  # noqa: B023
                    return results
                sep = "." if name == "fragments" else " "  # noqa: B023
                return [None if z is None else sep.join(sorted(z.split(sep))) for z in results]

            bad: set[int] = set()
            reference = ordered(run_zchem(args.zchem, command, canonical_inputs))
            for variant in shuffled:
                again = ordered(run_zchem(args.zchem, command, variant))
                for k, (i, a, b) in enumerate(zip(kept, reference, again)):
                    if a != b and i not in bad:
                        bad.add(i)
                        if name == "tautomers" and not (a or "").endswith("completed"):  # noqa: B023
                            # A truncated enumeration depends on the order of the matches.
                            stats["self_truncated"] += 1
                            continue
                        stats["self"] += 1
                        rows.append(f"self\t{smiles[i]}\t{a}\t{b} from {variant[k]}\t{lines[i][1]}")

        (args.out / f"{args.file.stem}.{name}.tsv").write_text("".join(r + "\n" for r in rows))
        if name == "tautomers":
            print(
                f"tautomers: {stats['n_set']} compared, {stats['same_set']} same set; RDKit stopped at a limit "
                f"for {stats['rd_truncated']}, zchem for {stats['z_truncated']}; of those {stats['trunc_same']} "
                f"same set; {stats['self_truncated']} truncated sets change with the atom order"
            )
        if args.brief:
            counts = " ".join(f"{k}={stats[k]}" for k in ("changed", *KINDS))
            print(f"{args.file.name} {name}: n={len(kept)} {counts}")
        else:
            print(f"{name:<21}" + "".join(f"{stats[k]:>14}" for k in ("changed", *KINDS)))

    if args.charge_parent_info:
        # How far RDKit's own parents are from the composition tested above.
        info: Counter[str] = Counter()
        for i in kept:
            try:
                composed = settle(rd_charge_parent(mols[i]))[0]
            except Exception:  # noqa: BLE001
                continue
            if composed is None:
                continue
            info["n"] += 1
            for label, skip in (("skip", True), ("full", False)):
                try:
                    parent = settle(rdMolStandardize.ChargeParent(mols[i], skipStandardize=skip))[0]
                except Exception:  # noqa: BLE001 - RDKit's own failure
                    parent = None
                info[label] += parent == composed
        print(
            f"RDKit: Uncharger().uncharge(LargestFragmentChooser().choose(m)) gives the molecule of "
            f"ChargeParent(m, skipStandardize=True) for {info['skip']} of {info['n']} molecules "
            f"and that of ChargeParent(m) for {info['full']}."
        )
    if not args.brief:
        print(f"details   {args.out}/{args.file.stem}.*.tsv")


if __name__ == "__main__":
    main()
