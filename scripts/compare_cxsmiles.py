#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of zchem's CXSMILES reader and writer against RDKit.

Every SMILES of the input file is read by RDKit and given random enhanced
stereo groups over a subset of its specified stereocentres (some ABS, some
OR, some AND; some centres stay outside any group). RDKit then writes it as
CXSMILES (all fields RDKit writes) in three kinds:

  none   no coordinates
  2d     a 2D depiction (RDKit adds wedges)
  3d     an embedded 3D geometry of the heavy atoms (subset, `--embed`)

The atoms are renumbered at random before writing, and the CXSMILES is not
canonical, so zchem reads the atoms in an arbitrary order. zchem reads each
line and writes canonical CXSMILES (`zchem canon --cx --smiles-dialect
rdkit`); RDKit reads that back. Checks, per kind:

  zfail    zchem rejects the CXSMILES (the reasons are in the details)
  rfail    RDKit cannot read what zchem wrote
  smiles   RDKit's canonical SMILES (no extensions) of zchem's output
           differs from that of RDKit's own reading of the input, for
           molecules without OR or AND groups (with them, the configuration
           drawn is one of several that mean the same)
  groups   the same with stereo groups: RDKit's canonical CXSMILES with
           enhanced stereo only, after `CanonicalizeStereoGroups`
  rdcx     the same with plain `MolToCXSmiles`, which is not canonical for
           every molecule with groups (informational: an entry here
           without one in `groups` is RDKit's)
  members  the stereo groups differ as sets of atoms (kind and members,
           not numbers), with atoms mapped from zchem's output to RDKit's
           reading of the input
  coords   coordinates differ by more than `--tol` after atom mapping, or
           are missing, or 2D/3D differs
  self     zchem's canonical CXSMILES of its own output written in a
           shuffled atom order (`--shuffle`) differs from its canonical
           CXSMILES: order independence. The coordinates are left out of
           the comparison: atoms only the geometry tells apart (the two
           fluorines of a CF2 group) may list theirs in either order

Details go to `--out` (default work/compare_cxsmiles), one TSV per check.

Usage:
    uv run scripts/compare_cxsmiles.py FILE.smi [--limit N] [--embed N]
                                       [--zchem PATH] [--out DIR] [--brief]
"""

from __future__ import annotations

import argparse
import random
import subprocess
import sys
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

KINDS = ("none", "2d", "3d")
CHECKS = ("zfail", "rfail", "smiles", "groups", "rdcx", "members", "coords", "self")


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


def run(cmd: list[str], stdin: str) -> subprocess.CompletedProcess[str]:
    proc = subprocess.run(cmd, input=stdin, capture_output=True, text=True, check=False)
    if proc.returncode not in (0, 2):
        sys.exit(f"{' '.join(cmd)} failed ({proc.returncode}):\n{proc.stderr[-2000:]}")
    return proc


def zchem_canon(zchem: str, lines: list[str], extra: list[str]) -> tuple[list[str | None], dict[int, str]]:
    """Runs `zchem canon --cx` over CXSMILES lines; returns the output per
    line (None when it failed) and the error message per failed line."""
    text = "".join(f"{s}\t{i}\n" for i, s in enumerate(lines))
    proc = run([zchem, "canon", "--cx", "--smiles-dialect", "rdkit", *extra], text)
    out: list[str | None] = [None] * len(lines)
    for line in proc.stdout.splitlines():
        smi, _, name = line.rpartition("\t")
        if smi:
            out[int(name)] = smi
    errors: dict[int, str] = {}
    for line in proc.stderr.splitlines():
        if line.startswith("line "):
            number, _, message = line[5:].partition(": ")
            errors[int(number) - 1] = message.rpartition(": ")[0]
    return out, errors


ENH = Chem.CXSmilesFields.CX_ENHANCEDSTEREO


def group_canon(mol: Chem.Mol) -> str:
    """Canonical SMILES with enhanced stereo, groups canonicalized by RDKit."""
    try:
        c = Chem.CanonicalizeStereoGroups(Chem.Mol(mol))
    except Exception:  # noqa: BLE001 - fall back to the plain writer
        c = mol
    return Chem.MolToCXSmiles(c, Chem.SmilesWriteParams(), ENH)


def without_coords(cx: str) -> str:
    """The CXSMILES with its coordinate field taken out."""
    start = cx.find(" |(")
    if start < 0:
        return cx
    end = cx.index(")", start)
    rest = cx[end + 1 :].lstrip(",")
    return cx[:start] + (" |" + rest if rest != "|" else "")


def plain_cx(mol: Chem.Mol) -> str:
    return Chem.MolToCXSmiles(mol, Chem.SmilesWriteParams(), ENH)


def assign_groups(mol: Chem.Mol, rng: random.Random) -> Chem.Mol:
    centres = [i for i, label in Chem.FindMolChiralCenters(mol, includeUnassigned=False, useLegacyImplementation=False)]
    rng.shuffle(centres)
    groups: dict[tuple[str, int], list[int]] = {}
    for a in centres:
        r = rng.random()
        if r < 0.25:
            continue
        if r < 0.4:
            key = ("a", 0)
        elif r < 0.7:
            key = ("o", rng.randint(1, 2))
        else:
            key = ("&", rng.randint(1, 3))
        groups.setdefault(key, []).append(a)
    kinds = {
        "a": Chem.StereoGroupType.STEREO_ABSOLUTE,
        "o": Chem.StereoGroupType.STEREO_OR,
        "&": Chem.StereoGroupType.STEREO_AND,
    }
    rw = Chem.RWMol(mol)
    rw.SetStereoGroups([Chem.CreateStereoGroup(kinds[k], rw, atoms) for (k, _), atoms in sorted(groups.items())])
    return rw.GetMol()


def shuffled(mol: Chem.Mol, rng: random.Random) -> Chem.Mol:
    order = list(range(mol.GetNumAtoms()))
    rng.shuffle(order)
    return Chem.RenumberAtoms(mol, order)


def with_coords(mol: Chem.Mol, kind: str, seed: int) -> Chem.Mol | None:
    m = Chem.Mol(mol)
    try:
        if kind == "2d":
            AllChem.Compute2DCoords(m)
            return m
        mh = Chem.AddHs(m)
        if AllChem.EmbedMolecule(mh, randomSeed=seed, maxAttempts=20) != 0:
            return None
        return Chem.RemoveHs(mh)
    except Exception:  # noqa: BLE001
        return None


def write_cx(mol: Chem.Mol) -> str | None:
    p = Chem.SmilesWriteParams()
    p.canonical = False
    try:
        return Chem.MolToCXSmiles(mol, p)
    except Exception:  # noqa: BLE001
        return None


def groups_of(mol: Chem.Mol, mapping: tuple[int, ...] | None = None) -> set[tuple[int, frozenset[int]]]:
    """Stereo groups as (type, atoms), atoms through `mapping` if given.
    Absolute groups are merged, as zchem writes them."""
    out: dict[int, set[int]] = {}
    res: set[tuple[int, frozenset[int]]] = set()
    for g in mol.GetStereoGroups():
        atoms = [mapping[a.GetIdx()] if mapping else a.GetIdx() for a in g.GetAtoms()]
        if g.GetGroupType() == Chem.StereoGroupType.STEREO_ABSOLUTE:
            out.setdefault(0, set()).update(atoms)
        else:
            res.add((int(g.GetGroupType()), frozenset(atoms)))
    for t, atoms in out.items():
        res.add((t, frozenset(atoms)))
    return res


def coord_deviation(a: Chem.Mol, b: Chem.Mol, mapping: tuple[int, ...]) -> float:
    ca = a.GetConformer()
    cb = b.GetConformer()
    worst = 0.0
    for ib, ia in enumerate(mapping):
        pa = ca.GetAtomPosition(ia)
        pb = cb.GetAtomPosition(ib)
        worst = max(worst, abs(pa.x - pb.x), abs(pa.y - pb.y), abs(pa.z - pb.z))
    return worst


def matches(ref: Chem.Mol, other: Chem.Mol) -> tuple[tuple[int, ...], ...]:
    """Mappings of `other`'s atoms onto `ref`'s, as atom index tuples
    indexed by `other`'s atoms."""
    params = Chem.SubstructMatchParameters()
    params.useChirality = False
    params.uniquify = False
    params.maxMatches = 2000
    try:
        return ref.GetSubstructMatches(other, params)
    except Exception:  # noqa: BLE001
        return ()


def compare_kind(
    kind: str,
    items: list[tuple[int, Chem.Mol, str]],
    smiles: list[str],
    args: argparse.Namespace,
    stats: Counter[str],
    failures: dict[str, list[str]],
) -> None:
    """`items` are (molecule index, RDKit's reading of the input, input CXSMILES)."""

    def fail(check: str, row: str) -> None:
        stats[f"{kind}_{check}"] += 1
        failures.setdefault(f"{kind}.{check}", []).append(row)

    lines = [cx for _, _, cx in items]
    z_out, z_err = zchem_canon(args.zchem, lines, [])
    # Order independence: zchem's own output in a shuffled atom order.
    shuffled_in = [z if z is not None else "C" for z in z_out]
    z_shuf, _ = zchem_canon(args.zchem, shuffled_in, ["--shuffle", str(args.seed)])
    z_back, _ = zchem_canon(args.zchem, [z if z is not None else "C" for z in z_shuf], [])

    for k, (i, ref, cx) in enumerate(items):
        stats[f"{kind}_total"] += 1
        z = z_out[k]
        if z is None:
            fail("zfail", f"{smiles[i]}\t{cx}\t{z_err.get(k, '')}")
            continue
        if z_back[k] is None or without_coords(z_back[k]) != without_coords(z):
            fail("self", f"{cx}\t{z}\t{z_shuf[k]}\t{z_back[k]}")
        back = Chem.MolFromSmiles(z)
        if back is None:
            fail("rfail", f"{cx}\t{z}")
            continue
        relative = any(g.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE for g in ref.GetStereoGroups())
        if not relative and Chem.MolToSmiles(back) != Chem.MolToSmiles(ref):
            fail(
                "smiles",
                f"{cx}\t{z}\t{Chem.MolToSmiles(ref)}\t{Chem.MolToSmiles(back)}",
            )
        if group_canon(back) != group_canon(ref):
            fail("groups", f"{cx}\t{z}\t{group_canon(ref)}\t{group_canon(back)}")
        if plain_cx(back) != plain_cx(ref):
            fail("rdcx", f"{cx}\t{z}\t{plain_cx(ref)}\t{plain_cx(back)}")

        maps = matches(ref, back) if back.GetNumAtoms() == ref.GetNumAtoms() else ()
        if not maps:
            fail("members", f"{cx}\t{z}\tno atom mapping")
            continue
        ref_groups = groups_of(ref)
        if kind == "none":
            if back.GetNumConformers():
                fail("coords", f"{cx}\t{z}\tcoordinates out of nowhere")
            if not any(groups_of(back, m) == ref_groups for m in maps):
                fail("members", f"{cx}\t{z}")
            continue
        if not back.GetNumConformers():
            fail("coords", f"{cx}\t{z}\tno coordinates")
            continue
        if back.GetConformer().Is3D() != ref.GetConformer().Is3D():
            fail(
                "coords",
                f"{cx}\t{z}\t3D: {ref.GetConformer().Is3D()} -> {back.GetConformer().Is3D()}",
            )
        best = min(maps, key=lambda m: coord_deviation(ref, back, m))
        dev = coord_deviation(ref, back, best)
        if dev > args.tol:
            fail("coords", f"{cx}\t{z}\tdeviation {dev:.4g}")
        # Among the mappings that keep the coordinates, one must keep the groups.
        close = [m for m in maps if coord_deviation(ref, back, m) <= args.tol] or [best]
        if not any(groups_of(back, m) == ref_groups for m in close):
            fail("members", f"{cx}\t{z}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--limit", type=int)
    ap.add_argument(
        "--embed",
        type=int,
        default=2000,
        help="number of molecules to embed in 3D (0: none)",
    )
    ap.add_argument("--max-atoms", type=int, default=60, help="heavy-atom limit for 3D embedding")
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare_cxsmiles"))
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--tol", type=float, default=2e-3, help="coordinate tolerance in angstroms")
    ap.add_argument("--brief", action="store_true", help="one summary line per kind")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    smiles: list[str] = []
    mols: list[Chem.Mol] = []
    for s in read_smiles(args.file, args.limit):
        m = Chem.MolFromSmiles(s)
        if m is not None and m.GetNumAtoms() > 0:
            smiles.append(s)
            mols.append(m)

    stats: Counter[str] = Counter()
    failures: dict[str, list[str]] = {}
    has_stereo = [any(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in m.GetAtoms()) for m in mols]
    embed_candidates = [i for i, m in enumerate(mols) if has_stereo[i] and m.GetNumHeavyAtoms() <= args.max_atoms]
    step = max(1, len(embed_candidates) // max(args.embed, 1))
    embed = set(embed_candidates[::step][: args.embed]) if args.embed > 0 else set()

    for kind in KINDS:
        items: list[tuple[int, Chem.Mol, str]] = []
        for i, m in enumerate(mols):
            if kind == "3d" and i not in embed:
                continue
            rng = random.Random(args.seed * 1_000_003 + i)
            grouped = assign_groups(m, rng)
            if kind != "none":
                grouped = with_coords(grouped, kind, args.seed)
                if grouped is None:
                    continue
            cx = write_cx(shuffled(grouped, rng))
            if cx is None:
                continue
            ref = Chem.MolFromSmiles(cx)
            if ref is None:
                stats[f"{kind}_rdkit_rejects_own"] += 1
                continue
            items.append((i, ref, cx))
        compare_kind(kind, items, smiles, args, stats, failures)

    for name, rows in failures.items():
        (args.out / f"{args.file.stem}.{name}.tsv").write_text("".join(r + "\n" for r in rows))

    for kind in KINDS:
        if not stats[f"{kind}_total"]:
            continue
        if args.brief:
            print(
                f"{args.file.name} {kind}: n={stats[f'{kind}_total']} "
                + " ".join(f"{c}={stats[f'{kind}_{c}']}" for c in CHECKS)
            )
            continue
        print(f"{kind} CXSMILES        {stats[f'{kind}_total']}")
        for c in CHECKS:
            print(f"  {c:<12}  {stats[f'{kind}_{c}']}")
        if stats[f"{kind}_rdkit_rejects_own"]:
            print(f"  (RDKit rejects its own output: {stats[f'{kind}_rdkit_rejects_own']})")
    if not args.brief:
        print(f"details           {args.out}/{args.file.stem}.*.tsv")


if __name__ == "__main__":
    main()
