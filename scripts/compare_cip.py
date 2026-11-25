#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of `zchem cip` against RDKit's CIP labeler and the CCD.

Oracle 1, RDKit's new labeler (`rdCIPLabeler.AssignCIPLabels`, not the legacy
`_CIPCode` that `MolFromSmiles` assigns). Every stereo unit (an atom with a
chirality mark, a double bond with a cis/trans mark) falls in one category:

- same            both give the same descriptor
- different       both give a descriptor, and they differ
- zchem_unknown   RDKit gives one, zchem reports `?`
- rdkit_unknown   zchem gives one, RDKit sets no `_CIPCode`
- both_unknown    neither gives one
- zchem_only      only zchem has a stereo mark there (the toolkits disagree
                  about what is stereogenic or how the SMILES reads, not
                  about CIP)
- rdkit_only      only RDKit has a stereo mark there
- rdkit_only_cage only RDKit has a stereo mark there, a bridgehead of an
                  achiral cage whose marks zchem drops ("Cage bridgeheads"
                  in docs/rdkit-differences.md; `compare_rdkit.cage_inputs`)

Molecules on which RDKit raises (digraph too large, iteration limit) or does
not return within `--timeout` seconds are counted as `rdkit_error` and left
out of the categories above.

Order independence, zchem against itself: every atom gets an atom-map number
(RDKit rewrites the SMILES for that), `zchem canon --shuffle` writes the
molecule in other atom orders, and `zchem cip` must give the atom or bond
with the same map numbers the same descriptor in each of them.
`order_dependent` counts the molecules where it does not and must stay at 0.
`not_read_back` counts shuffled SMILES that zchem cannot read again, which is
a fault of the SMILES writer or reader and not of the descriptors.
Map numbers keep marks alive that stereo perception would otherwise drop
(two ligands that differ in nothing else), so this sees a few more units,
reported as `?`, than the comparison with RDKit.

Oracle 2, with `--ccd components.cif.gz`: the wwPDB Chemical Component
Dictionary. The SMILES file must carry the component id in its second column,
as `scripts/extract_ccd_smiles.py` writes it. The dictionary holds three
opinions per component, none of them fully reliable:

- atoms: `pdbx_stereo_config` of the atom and bond tables. The SMILES is
  matched onto the component's heavy-atom graph and descriptors are compared
  atom by atom and bond by bond. Among the graph's symmetries the mapping
  that agrees best is used, for each toolkit separately; that is the right
  choice, since any symmetry maps one valid labelling of a molecule onto
  another. E/Z entries on bonds that are not double bonds are ignored.
- counts: the number of R, S, E and Z entries in those tables per component
  against the number of descriptors assigned (r, s, seqCis and seqTrans
  counted with their upper-case relatives).
- names: the descriptors in the systematic names (ACDLabs, OpenEye), again
  as counts, for names that carry as many descriptors as there are stereo
  marks in the SMILES. Names say nothing about which atom is meant, but they
  come from two more CIP implementations.

For molecules where zchem and RDKit differ, the summary says which of them
the atom tables side with.

Mismatches are written to `OUT/STEM.CATEGORY.tsv`.

Usage:
    uv run scripts/compare_cip.py FILE.smi [--ccd components.cif.gz]
                                  [--limit N] [--zchem PATH] [--out DIR]
                                  [--rdkit-budget N] [--timeout SECONDS]
                                  [--jobs N] [--shuffle SEEDS]
"""

from __future__ import annotations

import argparse
import gzip
import multiprocessing
import re
import shlex
import subprocess
import sys
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import rdCIPLabeler

from compare_rdkit import cage_inputs

RDLogger.DisableLog("rdApp.*")

UPPER = {"r": "R", "s": "S", "e": "E", "z": "Z"}
Units = dict[str, str]


def read_smiles(path: Path, limit: int | None) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    with path.open() as fh:
        for line in fh:
            parts = line.split()
            if not parts or parts[0].lower() in {"smiles", "smi"}:
                continue
            out.append((parts[0], parts[1] if len(parts) > 1 else ""))
            if limit and len(out) >= limit:
                break
    return out


def unit_key(text: str) -> str:
    """`3` -> `a3`; `4-2` -> `b2-4`."""
    if "-" in text:
        a, b = sorted(int(x) for x in text.split("-"))
        return f"b{a}-{b}"
    return f"a{int(text)}"


def run_zchem(zchem: Path, smiles: list[str]) -> list[Units | None]:
    """Labels per molecule as {unit: descriptor}; None where zchem failed."""
    proc = subprocess.run(
        [str(zchem), "cip"],
        input="\n".join(smiles) + "\n",
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem cip failed:\n{proc.stderr[:2000]}")
    failed = {int(m.group(1)) for m in re.finditer(r"^line (\d+):", proc.stderr, re.MULTILINE)}
    lines = proc.stdout.split("\n")[: len(smiles)]
    if len(lines) != len(smiles):
        sys.exit(f"zchem cip wrote {len(lines)} lines for {len(smiles)} molecules")
    out: list[Units | None] = []
    for number, line in enumerate(lines, start=1):
        if number in failed:
            out.append(None)
            continue
        labels: Units = {}
        for item in line.split("\t", 1)[0].split():
            unit, label = item.rsplit(":", 1)
            labels[unit_key(unit)] = label
        out.append(labels)
    return out


MAPPED_ATOM = re.compile(r"\[[^\]]*:(\d+)\]")


def run_shuffle(zchem: Path, smiles: list[str], seed: str) -> list[str]:
    """The molecules rewritten in another atom order; "" where zchem failed."""
    proc = subprocess.run(
        [str(zchem), "canon", "--shuffle", seed],
        input="\n".join(smiles) + "\n",
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem canon --shuffle failed:\n{proc.stderr[:2000]}")
    lines = proc.stdout.split("\n")[: len(smiles)]
    if len(lines) != len(smiles):
        sys.exit(f"zchem canon wrote {len(lines)} lines for {len(smiles)} molecules")
    return [line.split("\t", 1)[0].strip() for line in lines]


def by_map_number(smiles: str, labels: Units) -> Units | None:
    """Labels keyed by atom-map numbers instead of atom indices; None when
    the atoms of the SMILES and the indices do not correspond."""
    maps = MAPPED_ATOM.findall(smiles)
    out: Units = {}
    try:
        for key, label in labels.items():
            if key[0] == "a":
                out[f"a{maps[int(key[1:])]}"] = label
            else:
                a, b = sorted(int(maps[int(x)]) for x in key[1:].split("-"))
                out[f"b{a}-{b}"] = label
    except IndexError:
        return None
    return out


def order_dependence(zchem: Path, mapped: list[str | None], seeds: list[str]) -> tuple[int, list[str], list[str]]:
    """Molecules checked, a line for each molecule whose descriptors change
    with the atom order, and a line for each molecule that zchem cannot read
    back from its own shuffled SMILES (a fault of the writer or the reader,
    not of the descriptors)."""
    smiles = [s for s in mapped if s]
    variants = [smiles] + [run_shuffle(zchem, smiles, seed) for seed in seeds]
    labels = [run_zchem(zchem, [s or "?" for s in variant]) for variant in variants]
    checked = 0
    dependent = []
    unreadable = []
    for i, smi in enumerate(smiles):
        reference = labels[0][i]
        if reference is None:
            continue
        reference = by_map_number(smi, reference)
        if reference is None:
            continue
        checked += 1
        for variant, got in zip(variants[1:], labels[1:]):
            units = by_map_number(variant[i], got[i]) if got[i] is not None else None
            if units == reference:
                continue
            if units is None:
                unreadable.append(f"{smi}\t{variant[i]}")
                break
            diff = " ".join(
                f"{k}:{reference.get(k, '-')}/{units.get(k, '-')}"
                for k in sorted(set(reference) | set(units))
                if reference.get(k) != units.get(k)
            )
            dependent.append(f"{smi}\t{variant[i]}\t{diff}")
            break
    return checked, dependent, unreadable


def rdkit_units(mol: Chem.Mol, budget: int) -> tuple[Units, str]:
    """Stereo units as {unit: descriptor or ""} and an error message."""
    error = ""
    try:
        rdCIPLabeler.AssignCIPLabels(mol, maxRecursiveIterations=budget)
    except Exception as exc:  # noqa: BLE001 - every failure is a category
        error = (str(exc).strip().splitlines() or [type(exc).__name__])[0][:60]
    units: Units = {}
    for atom in mol.GetAtoms():
        if atom.GetChiralTag() in (
            Chem.ChiralType.CHI_TETRAHEDRAL_CW,
            Chem.ChiralType.CHI_TETRAHEDRAL_CCW,
        ):
            code = atom.GetProp("_CIPCode") if atom.HasProp("_CIPCode") else ""
            units[f"a{atom.GetIdx()}"] = code
    for bond in mol.GetBonds():
        if bond.GetBondType() != Chem.BondType.DOUBLE:
            continue
        if bond.GetStereo() in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY):
            continue
        a, b = sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
        code = bond.GetProp("_CIPCode") if bond.HasProp("_CIPCode") else ""
        units[f"b{a}-{b}"] = code
    return units, error


def categorize(z: str | None, r: str | None) -> str:
    if z is None:
        return "rdkit_only"
    if r is None:
        return "zchem_only"
    z_known = z != "?"
    r_known = r != ""
    if z_known and r_known:
        return "same" if z == r else "different"
    if r_known:
        return "zchem_unknown"
    if z_known:
        return "rdkit_unknown"
    return "both_unknown"


# ---------------------------------------------------------------------------
# Chemical Component Dictionary


def tokens(line: str) -> list[str]:
    if '"' in line or "'" in line:
        try:
            return shlex.split(line)
        except ValueError:
            return []
    return line.split()


class Component:
    __slots__ = ("atoms", "bonds", "names")

    def __init__(self) -> None:
        # (name, element, stereo config) of every atom, hydrogens included.
        self.atoms: list[tuple[str, str, str]] = []
        # (name 1, name 2, order, stereo config)
        self.bonds: list[tuple[str, str, str, str]] = []
        # program -> systematic name
        self.names: dict[str, str] = {}


def read_ccd(path: Path, wanted: set[str]) -> dict[str, Component]:
    """Stereo descriptors and systematic names of the wanted components."""
    out: dict[str, Component] = {}
    opener = gzip.open if path.suffix == ".gz" else open
    current: Component | None = None
    columns: list[str] = []
    in_header = False
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("data_"):
                comp_id = line[5:].strip()
                current = Component() if comp_id in wanted else None
                if current is not None:
                    out[comp_id] = current
                columns = []
                continue
            if current is None:
                continue
            if line.startswith("loop_"):
                columns = []
                in_header = True
                continue
            if line.startswith("#"):
                columns = []
                continue
            if in_header and line.startswith("_"):
                columns.append(line.strip())
                continue
            in_header = False
            if not columns:
                continue
            category = columns[0].split(".")[0]
            if category not in (
                "_chem_comp_atom",
                "_chem_comp_bond",
                "_pdbx_chem_comp_identifier",
            ):
                continue
            row = tokens(line)
            if len(row) != len(columns):
                continue
            field = {c.split(".")[1]: v for c, v in zip(columns, row)}
            if category == "_chem_comp_atom":
                current.atoms.append(
                    (
                        field["atom_id"],
                        field["type_symbol"],
                        field["pdbx_stereo_config"],
                    )
                )
            elif category == "_chem_comp_bond":
                current.bonds.append(
                    (
                        field["atom_id_1"],
                        field["atom_id_2"],
                        field["value_order"],
                        field["pdbx_stereo_config"],
                    )
                )
            elif field["type"] == "SYSTEMATIC NAME":
                program = field["program"].split()[0]
                if program.upper().startswith("ACD"):
                    program = "ACDLabs"
                current.names[program] = field["identifier"]
    return out


def ccd_skeleton(comp: Component) -> tuple[Chem.Mol, Units] | None:
    """Heavy-atom graph of a component and its descriptors by unit."""
    index: dict[str, int] = {}
    skeleton = Chem.RWMol()
    table = Chem.GetPeriodicTable()
    units: Units = {}
    for name, symbol, config in comp.atoms:
        symbol = symbol.capitalize()
        if symbol in ("H", "D", "T"):
            continue
        try:
            number = table.GetAtomicNumber(symbol)
        except RuntimeError:
            return None
        atom = Chem.Atom(number)
        atom.SetNoImplicit(True)
        index[name] = skeleton.AddAtom(atom)
        if config in ("R", "S"):
            units[f"a{index[name]}"] = config
    for name1, name2, order, config in comp.bonds:
        if name1 not in index or name2 not in index:
            continue
        a, b = sorted((index[name1], index[name2]))
        if skeleton.GetBondBetweenAtoms(a, b) is not None:
            continue
        skeleton.AddBond(a, b, Chem.BondType.SINGLE)
        if config in ("E", "Z") and order.upper().startswith("DOUB"):
            units[f"b{a}-{b}"] = config
    return skeleton.GetMol(), units


def smiles_skeleton(mol: Chem.Mol) -> Chem.Mol:
    skeleton = Chem.RWMol()
    for atom in mol.GetAtoms():
        copy = Chem.Atom(atom.GetAtomicNum())
        copy.SetNoImplicit(True)
        skeleton.AddAtom(copy)
    for bond in mol.GetBonds():
        skeleton.AddBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), Chem.BondType.SINGLE)
    return skeleton.GetMol()


def with_symmetry_classes(skeleton: Chem.Mol) -> Chem.Mol:
    """Tags every atom with its symmetry class, as an isotope, so that a
    substructure search only has the graph's symmetries left to explore."""
    skeleton.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(skeleton)
    ranks = Chem.CanonicalRankAtoms(skeleton, breakTies=False, includeChirality=False)
    for atom, rank in zip(skeleton.GetAtoms(), ranks):
        atom.SetIsotope(rank + 1)
    return skeleton


def mappings(mol: Chem.Mol, skeleton: Chem.Mol, max_matches: int) -> list[tuple[int, ...]]:
    """Ways of laying the SMILES atoms onto the component's atoms."""
    query = smiles_skeleton(mol)
    if query.GetNumAtoms() != skeleton.GetNumAtoms():
        return []
    query = with_symmetry_classes(query)
    target = with_symmetry_classes(Chem.Mol(skeleton))
    return list(target.GetSubstructMatches(query, uniquify=False, maxMatches=max_matches))


def remap(units: Units, mapping: tuple[int, ...]) -> Units:
    """Units keyed by SMILES atom index, re-keyed by component atom index."""
    out: Units = {}
    for key, label in units.items():
        if key[0] == "a":
            out[f"a{mapping[int(key[1:])]}"] = label
        else:
            a, b = sorted(mapping[int(x)] for x in key[1:].split("-"))
            out[f"b{a}-{b}"] = label
    return out


def known(units: Units) -> Units:
    """Drops undetermined units and folds lower-case descriptors."""
    return {k: UPPER.get(v, v) for k, v in units.items() if v not in ("", "?")}


def agreement(mapped: Units, reference: Units) -> int:
    return sum(reference.get(k) == v for k, v in mapped.items())


def best_mapping(units: Units, reference: Units, matches: list[tuple[int, ...]]) -> Units:
    best: Units = {}
    best_score = -1
    for mapping in matches:
        mapped = remap(units, mapping)
        score = agreement(mapped, reference)
        if score > best_score:
            best, best_score = mapped, score
            if score == len(units) == len(reference):
                break
    return best


def count_vector(units: Units) -> tuple[int, int, int, int]:
    c = Counter(units.values())
    return (c["R"], c["S"], c["E"], c["Z"])


DESCRIPTOR = re.compile(r"^(?:\d+[a-z]?'*)?(?:~\{)?([RSEZrs])\}?$")


def name_vector(name: str) -> tuple[int, int, int, int] | None:
    """Counts of R, S, E, Z in the stereo prefixes of a systematic name."""
    found: list[str] = []
    for group in re.findall(r"\(([^()]*)\)", name):
        letters = []
        for item in group.split(","):
            m = DESCRIPTOR.match(item.strip())
            if m is None:
                break
            letters.append(m.group(1))
        else:
            found.extend(letters)
    if not found:
        return None
    c = Counter(UPPER.get(x, x) for x in found)
    return (c["R"], c["S"], c["E"], c["Z"])


WORKER: dict = {}


def init_worker(budget: int, max_matches: int) -> None:
    WORKER["budget"] = budget
    WORKER["max_matches"] = max_matches
    RDLogger.DisableLog("rdApp.*")


def label_task(smiles: str) -> dict | None:
    """RDKit's stereo units for one molecule; None when the SMILES fails."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    units, error = rdkit_units(mol, WORKER["budget"])
    return {"units": units, "error": error}


def map_number_task(smiles: str) -> str | None:
    """The SMILES with an atom-map number on every atom; None when RDKit
    cannot read it or it has hydrogen atoms (which zchem may remove, shifting
    the indices)."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or any(atom.GetAtomicNum() == 1 for atom in mol.GetAtoms()):
        return None
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(atom.GetIdx() + 1)
    try:
        return Chem.MolToSmiles(mol, canonical=False)
    except Exception:  # noqa: BLE001 - not a molecule this check can use
        return None


def mapping_task(smiles: str, z: Units, units: Units, comp: Component) -> dict:
    """Descriptors of both toolkits in the component's atom numbering."""
    built = ccd_skeleton(comp)
    mol = Chem.MolFromSmiles(smiles)
    if built is None or mol is None:
        return {}
    skeleton, reference = built
    result: dict = {"reference": reference}
    matches = mappings(mol, skeleton, WORKER["max_matches"])
    if matches:
        result["zchem_mapped"] = best_mapping(known(z), reference, matches)
        result["rdkit_mapped"] = best_mapping(known(units), reference, matches)
        # Where the SMILES has a mark at all, in component numbering.
        result["zchem_marks"] = set(remap(z, matches[0]))
    return result


def collect(pending: list, timeout: float, on_timeout: dict) -> list:
    """Results of `apply_async` calls in order. A call that does not return
    in time is given up on (its worker stays busy until the pool ends)."""
    out = []
    for job in pending:
        if job is None:
            out.append(None)
            continue
        try:
            out.append(job.get(timeout))
        except multiprocessing.TimeoutError:
            out.append(dict(on_timeout))
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("file", type=Path)
    parser.add_argument("--ccd", type=Path, help="components.cif(.gz) as ground truth")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--zchem", type=Path, default=Path("zig-out/bin/zchem"))
    parser.add_argument("--out", type=Path, default=Path("work/cip"))
    parser.add_argument(
        "--rdkit-budget",
        type=int,
        default=5_000_000,
        help="maxRecursiveIterations for RDKit, 0 for no limit (default 5000000)",
    )
    parser.add_argument("--max-matches", type=int, default=1000)
    parser.add_argument(
        "--timeout",
        type=float,
        default=60,
        help="seconds RDKit gets per molecule before it is given up on (default 60)",
    )
    parser.add_argument("--jobs", type=int, default=multiprocessing.cpu_count())
    parser.add_argument(
        "--shuffle",
        default="1,2",
        help="seeds of the atom orders for the order-independence check, '' to skip it (default 1,2)",
    )
    args = parser.parse_args()
    seeds = [s for s in args.shuffle.split(",") if s]

    records = read_smiles(args.file, args.limit)
    smiles = [s for s, _ in records]
    zchem = run_zchem(args.zchem, smiles)
    components = read_ccd(args.ccd, {name for _, name in records}) if args.ccd else {}
    pool = multiprocessing.Pool(args.jobs, init_worker, (args.rdkit_budget, args.max_matches))
    try:
        with_maps = pool.map(map_number_task, smiles, chunksize=256) if seeds else []
        results = collect(
            [pool.apply_async(label_task, (smi,)) for smi in smiles],
            args.timeout,
            {"units": {}, "error": "timeout"},
        )
        jobs = []
        for (smi, name), z, result in zip(records, zchem, results):
            comp = components.get(name)
            if comp is None or z is None or result is None or result["error"] == "timeout":
                jobs.append(None)
            else:
                jobs.append(pool.apply_async(mapping_task, (smi, z, result["units"], comp)))
        for result, mapped in zip(results, collect(jobs, args.timeout, {"mapping_timeout": True})):
            if result is not None and mapped is not None:
                result.update(mapped)
    finally:
        pool.terminate()

    args.out.mkdir(parents=True, exist_ok=True)
    stem = args.file.stem
    details: dict[str, list[str]] = {}

    def note(category: str, text: str) -> None:
        details.setdefault(category, []).append(text)

    # -- RDKit -------------------------------------------------------------
    units = Counter()
    molecules = Counter()
    skipped = Counter()
    compared = 0
    disagreements: dict[int, dict[str, tuple[str, str]]] = {}
    # Atoms whose marks zchem drops as those of an achiral cage.
    cage_atoms: dict[int, set[str]] = {}
    for i, variant in cage_inputs(str(args.zchem), [smi for smi, _ in records]).items():
        mol = Chem.MolFromSmiles(records[i][0])
        cage_atoms[i] = {
            f"a{a.GetIdx()}"
            for a in mol.GetAtoms()
            if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
            and variant.GetAtomWithIdx(a.GetIdx()).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
        }
    for i, ((smi, name), z, result) in enumerate(zip(records, zchem, results)):
        if z is None or result is None:
            skipped["zchem_fail" if z is None else "rdkit_fail"] += 1
            continue
        r = result["units"]
        if result["error"]:
            skipped["rdkit_error"] += 1
            given_up = sum(v == "?" for v in z.values())
            note(
                "rdkit_error",
                f"{smi}\t{name}\t{result['error']}\tzchem_unknown={given_up}",
            )
            continue
        compared += 1
        seen: set[str] = set()
        for key in sorted(set(z) | set(r)):
            category = categorize(z.get(key), r.get(key))
            if category == "rdkit_only" and key in cage_atoms.get(i, ()):
                category = "rdkit_only_cage"
            units[category] += 1
            if category == "same":
                continue
            seen.add(category)
            note(
                category,
                f"{smi}\t{name}\t{key}\t{z.get(key, '-')}\t{r.get(key, '-') or '?'}",
            )
            if category == "different":
                disagreements.setdefault(i, {})[key] = (z[key], r[key])
        for category in seen:
            molecules[category] += 1

    print(f"molecules: {len(records)}, compared with RDKit: {compared}")
    for reason, n in sorted(skipped.items()):
        print(f"  skipped {reason}: {n}")
    print("stereo units by category (units / molecules):")
    for category in (
        "same",
        "different",
        "zchem_unknown",
        "rdkit_unknown",
        "both_unknown",
        "zchem_only",
        "rdkit_only",
        "rdkit_only_cage",
    ):
        mols = "" if category == "same" else f" / {molecules[category]}"
        print(f"  {category:15s} {units[category]}{mols}")

    # -- atom order --------------------------------------------------------
    if seeds:
        checked, dependent, unreadable = order_dependence(args.zchem, with_maps, seeds)
        print(f"order independence over {len(seeds)} shuffled atom orders (molecules):")
        print(f"  checked         {checked}")
        print(f"  order_dependent {len(dependent)}")
        print(f"  not_read_back   {len(unreadable)}")
        for line in dependent:
            note("order_dependent", line)
        for line in unreadable:
            note("not_read_back", line)

    # -- CCD ---------------------------------------------------------------
    if args.ccd:
        counts = Counter()
        atoms = Counter()
        names = Counter()
        tiebreak = Counter()
        n_ccd = 0
        for i, ((smi, name), z, result) in enumerate(zip(records, zchem, results)):
            if z is None or result is None or "reference" not in result:
                continue
            n_ccd += 1
            reference = result["reference"]
            error = result["error"]
            zk = known(z)
            rk = known(result["units"])

            ref_counts = count_vector(reference)
            z_ok = count_vector(zk) == ref_counts
            counts["zchem"] += z_ok
            counts["rdkit"] += count_vector(rk) == ref_counts and not error
            if not z_ok:
                note(
                    "ccd_counts",
                    f"{smi}\t{name}\tccd={ref_counts}\tzchem={count_vector(zk)}\trdkit={count_vector(rk)}",
                )

            for program, text in components[name].names.items():
                vector = name_vector(text)
                if vector is None or sum(vector) != len(z):
                    continue
                names[f"{program}_names"] += 1
                if vector == count_vector(zk):
                    names[f"{program}_zchem"] += 1
                else:
                    note(
                        f"name_{program}",
                        f"{smi}\t{name}\tname={vector}\tzchem={count_vector(zk)}\t{text}",
                    )
                names[f"{program}_rdkit"] += vector == count_vector(rk) and not error

            if "zchem_mapped" not in result:
                atoms["unmapped_molecules"] += 1
                continue
            zm = result["zchem_mapped"]
            rm = result["rdkit_mapped"]
            for label, mapped in (("zchem", zm), ("rdkit", rm)):
                if label == "rdkit" and error:
                    continue
                for key in set(mapped) | set(reference):
                    got = mapped.get(key)
                    want = reference.get(key)
                    if got == want:
                        kind = "same"
                    elif got is None:
                        kind = "missing"
                        if label == "zchem" and key not in result["zchem_marks"]:
                            kind = "unmarked"
                    elif want is None:
                        kind = "extra"
                    else:
                        kind = "different"
                    atoms[f"{label}_{kind}"] += 1
                    if label == "zchem" and kind != "same":
                        note(
                            f"ccd_{kind}",
                            f"{smi}\t{name}\t{key}\tzchem={got or '-'}\tccd={want or '-'}",
                        )
            # Which toolkit the tables side with where the two differ.
            if i in disagreements:
                z_score = agreement(zm, reference) - sum(k not in reference for k in zm)
                r_score = agreement(rm, reference) - sum(k not in reference for k in rm)
                if z_score > r_score:
                    verdict = "ccd_sides_with_zchem"
                elif r_score > z_score:
                    verdict = "ccd_sides_with_rdkit"
                else:
                    verdict = "ccd_undecided"
                tiebreak[verdict] += 1
                pairs = " ".join(f"{k}:{a}/{b}" for k, (a, b) in sorted(disagreements[i].items()))
                note(verdict, f"{smi}\t{name}\t{pairs}\tzchem={z_score}\trdkit={r_score}")

        print(f"components found in the CCD: {n_ccd}")
        print("CCD atom and bond tables, unit by unit")
        print(f"(molecules that could not be mapped: {atoms['unmapped_molecules']}):")
        print(
            f"  zchem: same {atoms['zchem_same']}, different {atoms['zchem_different']}, "
            f"table only {atoms['zchem_missing']} + {atoms['zchem_unmarked']} unmarked in the SMILES, "
            f"zchem only {atoms['zchem_extra']}"
        )
        print(
            f"  RDKit: same {atoms['rdkit_same']}, different {atoms['rdkit_different']}, "
            f"table only {atoms['rdkit_missing']}, RDKit only {atoms['rdkit_extra']}"
        )
        print("CCD tables, descriptor counts per component equal:")
        print(f"  zchem {counts['zchem']}, RDKit {counts['rdkit']} of {n_ccd}")
        print("systematic names with as many descriptors as the SMILES has marks, counts equal:")
        for program in sorted({k.split("_")[0] for k in names}):
            print(
                f"  {program}: zchem {names[f'{program}_zchem']}, RDKit {names[f'{program}_rdkit']} "
                f"of {names[f'{program}_names']}"
            )
        print("molecules where zchem and RDKit give different descriptors:")
        for verdict in (
            "ccd_sides_with_zchem",
            "ccd_sides_with_rdkit",
            "ccd_undecided",
        ):
            print(f"  {verdict}: {tiebreak[verdict]}")

    for old in args.out.glob(f"{stem}.*.tsv"):
        old.unlink()
    for category, lines in details.items():
        (args.out / f"{stem}.{category}.tsv").write_text("\n".join(lines) + "\n")
    print(f"details in {args.out}/{stem}.*.tsv")


if __name__ == "__main__":
    main()
