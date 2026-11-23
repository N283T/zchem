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
    fragment_parent    --parent fragment            FragmentParent(skipStandardize=True)
    charge_parent      --parent charge              Uncharger().uncharge(LargestFragmentChooser().choose(m))
    no_stereo          --no-stereo                  Chem.RemoveStereochemistry
    no_isotopes        --no-isotopes                IsotopeParent(skipStandardize=True)
    no_atom_maps       --no-atom-maps               atom.SetAtomMapNum(0)

`charge_parent` is compared with that composition and not with
`rdMolStandardize.ChargeParent`, which also normalizes functional groups,
disconnects metals and reionizes. `--charge-parent-info` counts how often
RDKit's three variants agree with each other (slow).

Both results are brought to RDKit canonical SMILES: zchem's output read by
RDKit, and RDKit's result sanitized, its stereo cleaned up
(`AssignStereochemistry(cleanIt=True, force=True)`, as RDKit's own parents
do afterwards), written and read back. A difference is put in one of these
columns:

    differ         the results are different molecules: must be explained
    smiles_only    the SMILES differ but the InChI agree
    rd_unreadable  RDKit's result cannot be sanitized or read back (the
                   uncharger made an atom with an impossible valence, or left
                   aromatic flags on a ring that is no longer aromatic);
                   zchem's result is a valid molecule
    rank           the toolkits made a choice that depends on the order of
                   the atoms, and chose differently: which of several sites
                   keep their charge when not all are neutralized (same
                   skeleton, same net charge, same number of hydrogens), or
                   which of several fragments of equal size and weight is
                   the largest
    z_fail         zchem could not standardize the molecule
    self           zchem's result changes when the input is written in
                   another atom order (must be 0; not checked for
                   uncharge_input, which depends on the order by design)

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

KINDS = ("differ", "smiles_only", "rd_unreadable", "rank", "z_fail", "self")


def read_lines(path: Path, limit: int | None) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    with path.open() as fh:
        for n, line in enumerate(fh):
            parts = line.split()
            if not parts or parts[0].lower() in {"smiles", "smi"}:
                continue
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


def canonical(smiles: str | None) -> tuple[str | None, Chem.Mol | None]:
    """RDKit canonical SMILES of a SMILES string, and the molecule."""
    if smiles is None:
        return None, None
    mol = Chem.MolFromSmiles(smiles)
    return (None, None) if mol is None else (Chem.MolToSmiles(mol), mol)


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
    key, mol = canonical(Chem.MolToSmiles(clean))
    return key, mol, written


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
    ("fragment_parent", ["--parent", "fragment"], rd_fragment_parent, "f"),
    ("charge_parent", ["--parent", "charge"], rd_charge_parent, "fc"),
    ("no_stereo", ["--no-stereo"], rd_no_stereo, ""),
    ("no_isotopes", ["--no-isotopes"], rd_isotope_parent, ""),
    ("no_atom_maps", ["--no-atom-maps"], rd_no_atom_maps, ""),
]


def fragment_key(smiles: str) -> str:
    """Canonical SMILES of the fragments of a `--fragments` line, one by one
    (so that reading them together cannot hide a fragment that was cut
    wrongly), sorted."""
    keys = []
    for part in smiles.split("."):
        key, _ = canonical(part)
        keys.append(key if key is not None else "?")
    return ".".join(sorted(keys))


def classify(choices: str, source: Chem.Mol, zmol: Chem.Mol, rmol: Chem.Mol) -> str:
    """The column for two results whose canonical SMILES differ."""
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
    args = ap.parse_args()

    dialect = ["--smiles-dialect", args.smiles_dialect]
    lines = read_lines(args.file, args.limit)
    smiles = [s for s, _ in lines]
    z_canon = run_zchem(args.zchem, ["canon", *dialect], smiles)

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
        if canonical(zc)[0] != Chem.MolToSmiles(mol):
            n_skipped += 1
            continue
        kept.append(i)
        mols[i] = mol
    inputs = [smiles[i] for i in kept]
    # zchem's own SMILES read the same in both dialects.
    shuffled = [
        [s or "" for s in run_zchem(args.zchem, ["canon", *dialect, "--shuffle", str(seed)], inputs)]
        for seed in range(1, args.shuffles + 1)
    ]

    args.out.mkdir(parents=True, exist_ok=True)
    only = set(args.only.split(",")) if args.only else None
    if not args.brief:
        print(f"file      {args.file}")
        print(f"molecules {len(smiles)}")
        print(f"compared  {len(kept)}  (RDKit rejects {n_rdkit_rejects}, zchem rejects {n_zchem_rejects},")
        print(f"          skipped {n_skipped}: the plain round trip already differs)")
        print(f"{'operation':<17}" + "".join(f"{k:>14}" for k in ("changed", *KINDS)))

    for name, options, rd_function, choices in OPERATIONS:
        if only and name not in only:
            continue
        command = ["standardize", *options]
        z_out = run_zchem(args.zchem, [*command, *dialect], inputs)
        stats: Counter[str] = Counter()
        rows: list[str] = []

        def record(kind: str, i: int, z: str | None, r: str | None) -> None:
            stats[kind] += 1  # noqa: B023 - used within the iteration only
            rows.append(f"{kind}\t{smiles[i]}\t{z}\t{r}\t{lines[i][1]}")  # noqa: B023

        for i, zs in zip(kept, z_out):
            mol = mols[i]
            if name == "fragments":
                r_written = ".".join(Chem.MolToSmiles(f) for f in Chem.GetMolFrags(mol, asMols=True))
                if zs is None:
                    record("z_fail", i, None, r_written)
                elif fragment_key(zs) != fragment_key(r_written):
                    record("differ", i, zs, r_written)
                stats["changed"] += "." in r_written
                continue
            try:
                r_key, rmol, r_written = settle(rd_function(mol))
            except Exception as err:  # noqa: BLE001 - reported as RDKit's failure
                r_key, rmol, r_written = None, None, f"({type(err).__name__})"
            if zs is None:
                record("z_fail", i, None, r_written)
                continue
            z_key, zmol = canonical(zs)
            if r_key is not None and r_key != Chem.MolToSmiles(mol):
                stats["changed"] += 1
            if z_key is not None and z_key == r_key:
                continue
            if rmol is None:
                record("rd_unreadable", i, zs, r_written)
            elif zmol is None:
                # RDKit cannot read what zchem wrote.
                record("differ", i, zs, r_written)
            else:
                record(classify(choices, mol, zmol, rmol), i, zs, r_written)

        # Self check: the same operation on other atom orders, results
        # compared as zchem writes them.
        if name != "uncharge_input":

            def ordered(results: list[str | None]) -> list[str | None]:
                if name != "fragments":  # noqa: B023
                    return results
                return [None if z is None else ".".join(sorted(z.split("."))) for z in results]

            bad: set[int] = set()
            reference = ordered(z_out)
            for variant in shuffled:
                again = ordered(run_zchem(args.zchem, command, variant))
                for k, (i, a, b) in enumerate(zip(kept, reference, again)):
                    if a != b and i not in bad:
                        bad.add(i)
                        stats["self"] += 1
                        rows.append(f"self\t{smiles[i]}\t{a}\t{b} from {variant[k]}\t{lines[i][1]}")

        (args.out / f"{args.file.stem}.{name}.tsv").write_text("".join(r + "\n" for r in rows))
        if args.brief:
            counts = " ".join(f"{k}={stats[k]}" for k in ("changed", *KINDS))
            print(f"{args.file.name} {name}: n={len(kept)} {counts}")
        else:
            print(f"{name:<17}" + "".join(f"{stats[k]:>14}" for k in ("changed", *KINDS)))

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
