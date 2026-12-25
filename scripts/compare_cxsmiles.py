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

  rdkit_loss  RDKit reads its own CXSMILES as a molecule with other stereo
           or groups than the one it wrote: wedges at metals and some
           bridgeheads in 2D, centres the SMILES left open that the 3D
           geometry decides (see docs/rdkit-differences.md). Informational;
           the checks below then accept agreement with either molecule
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
           not numbers), atoms named by their symmetry class in the
           constitution, which needs no atom mapping
  coords   coordinates differ by more than `--tol`, compared within each
           symmetry class (positions sorted), or are missing, or 2D/3D
           differs
  cage     zchem dropped marks on the locked bridgeheads of an achiral
           cage that RDKit keeps (see "Cage bridgeheads" in
           docs/rdkit-differences.md): RDKit's reference becomes
           zchem's output, groups included, once such marks are
           removed (`compare_rdkit.cage_variants`). Counted instead of
           smiles, groups, rdcx and members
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
import zlib
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

from compare_rdkit import cage_variants

RDLogger.DisableLog("rdApp.*")

KINDS = ("none", "2d", "3d")
CHECKS = (
    "rdkit_loss",
    "zfail",
    "rfail",
    "smiles",
    "groups",
    "rdcx",
    "members",
    "cage",
    "coords",
    "self",
)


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


def zchem_canon(
    zchem: str, lines: list[str], extra: list[str], dialect: str = "rdkit"
) -> tuple[list[str | None], dict[int, str]]:
    """Runs `zchem canon --cx` over CXSMILES lines; returns the output per
    line (None when it failed) and the error message per failed line."""
    text = "".join(f"{s}\t{i}\n" for i, s in enumerate(lines))
    proc = run([zchem, "canon", "--cx", "--smiles-dialect", dialect, *extra], text)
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


def classes(mol: Chem.Mol) -> list[int]:
    """Symmetry classes of the constitution: equal for atoms no graph
    property tells apart, and comparable between two readings of the same
    molecule."""
    return list(Chem.CanonicalRankAtoms(mol, breakTies=False, includeChirality=False))


def groups_of(mol: Chem.Mol) -> set[tuple[int, tuple[int, ...]]]:
    """Stereo groups as (type, sorted symmetry classes of the members).
    Absolute groups are merged, as zchem writes them."""
    cls = classes(mol)
    absolute: list[int] = []
    res: set[tuple[int, tuple[int, ...]]] = set()
    for g in mol.GetStereoGroups():
        members = [cls[a.GetIdx()] for a in g.GetAtoms()]
        if g.GetGroupType() == Chem.StereoGroupType.STEREO_ABSOLUTE:
            absolute.extend(members)
        else:
            res.add((int(g.GetGroupType()), tuple(sorted(members))))
    if absolute:
        res.add((0, tuple(sorted(absolute))))
    return res


def only_cage_marks(ref: Chem.Mol, back: Chem.Mol) -> bool:
    """Whether `back` is `ref` without the marks on some locked cage
    bridgeheads, stereo groups included. With 3D coordinates RDKit reads the
    bridgehead marks back from the geometry: then the groups must be those
    of the variant and the marks those of `ref`."""
    want = (Chem.MolToSmiles(back), group_canon(back), groups_of(back))
    for v in cage_variants(ref, cx=True):
        if (Chem.MolToSmiles(v), group_canon(v), groups_of(v)) == want:
            return True
        if back.GetNumConformers() and back.GetConformer().Is3D():
            if groups_of(v) == groups_of(back) and Chem.MolToSmiles(ref) == Chem.MolToSmiles(back):
                return True
    return False


def coord_deviation(a: Chem.Mol, b: Chem.Mol) -> float:
    """Largest coordinate difference after pairing every atom of `a` with
    the nearest unpaired atom of its symmetry class in `b`, so that no atom
    mapping is needed."""
    ca, cb = a.GetConformer(), b.GetConformer()
    by_class: dict[int, tuple[list[tuple[float, float, float]], list[tuple[float, float, float]]]] = {}
    for mol, conf, side in ((a, ca, 0), (b, cb, 1)):
        for atom, c in zip(mol.GetAtoms(), classes(mol), strict=True):
            p = conf.GetAtomPosition(atom.GetIdx())
            by_class.setdefault(c, ([], []))[side].append((p.x, p.y, p.z))
    worst = 0.0
    for xs, ys in by_class.values():
        if len(xs) != len(ys):
            return float("inf")
        free = list(ys)
        for x in xs:
            dist = [max(abs(x[k] - y[k]) for k in range(3)) for y in free]
            j = min(range(len(free)), key=dist.__getitem__)
            worst = max(worst, dist[j])
            free.pop(j)
    return worst


def compare_kind(
    kind: str,
    items: list[tuple[int, Chem.Mol, str, Chem.Mol]],
    smiles: list[str],
    args: argparse.Namespace,
    stats: Counter[str],
    failures: dict[str, list[str]],
) -> None:
    """`items` are (molecule index, RDKit's reading of the input, input
    CXSMILES, the molecule RDKit wrote)."""

    def fail(check: str, row: str) -> None:
        stats[f"{kind}_{check}"] += 1
        failures.setdefault(f"{kind}.{check}", []).append(row)

    lines = [cx for _, _, cx, _ in items]
    z_out, z_err = zchem_canon(args.zchem, lines, [], dialect="rdkit")
    # Order independence: zchem's own output (written in OpenSMILES dialect)
    # in a shuffled atom order.
    shuffled_in = [z if z is not None else "C" for z in z_out]
    z_shuf, _ = zchem_canon(args.zchem, shuffled_in, ["--shuffle", str(args.seed)], dialect="opensmiles")
    z_back, _ = zchem_canon(args.zchem, [z if z is not None else "C" for z in z_shuf], [], dialect="opensmiles")

    for k, (i, read, cx, src) in enumerate(items):
        stats[f"{kind}_total"] += 1
        # Where RDKit's reading of its own drawing lost stereo, the molecule
        # it wrote is the reference. A 3D geometry decides the stereo on
        # reading (in both toolkits), so there RDKit's reading stays the
        # reference.
        ref = read
        if group_canon(read) != group_canon(src):
            fail(
                "rdkit_loss",
                f"{smiles[i]}\t{cx}\t{group_canon(src)}\t{group_canon(read)}",
            )
            if kind != "3d":
                ref = src
        z = z_out[k]
        if z is None:
            fail("zfail", f"{smiles[i]}\t{cx}\t{z_err.get(k, '')}")
            continue
        if z_back[k] is None or without_coords(z_back[k]) != without_coords(z):
            fail("self", f"{smiles[i]}\t{cx}\t{z}\t{z_shuf[k]}\t{z_back[k]}")
        back = Chem.MolFromSmiles(z)
        if back is None:
            fail("rfail", f"{smiles[i]}\t{cx}\t{z}")
            continue
        # With a loss, agreeing with either reading is fine.
        if ref is read and group_canon(back) == group_canon(src):
            ref = src
        elif ref is src and group_canon(back) == group_canon(read):
            ref = read
        relative = any(g.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE for g in ref.GetStereoGroups())
        differs = (
            (not relative and Chem.MolToSmiles(back) != Chem.MolToSmiles(ref))
            or group_canon(back) != group_canon(ref)
            or plain_cx(back) != plain_cx(ref)
            or back.GetNumAtoms() != read.GetNumAtoms()
            or groups_of(back) != groups_of(ref)
        )
        cage = differs and back.GetNumAtoms() == read.GetNumAtoms() and only_cage_marks(ref, back)
        if cage:
            fail("cage", f"{smiles[i]}\t{cx}\t{z}\t{group_canon(ref)}\t{group_canon(back)}")
        if not cage and not relative and Chem.MolToSmiles(back) != Chem.MolToSmiles(ref):
            fail(
                "smiles",
                f"{smiles[i]}\t{cx}\t{z}\t{Chem.MolToSmiles(ref)}\t{Chem.MolToSmiles(back)}",
            )
        if not cage and group_canon(back) != group_canon(ref):
            fail(
                "groups",
                f"{smiles[i]}\t{cx}\t{z}\t{group_canon(ref)}\t{group_canon(back)}",
            )
        if not cage and plain_cx(back) != plain_cx(ref):
            fail("rdcx", f"{smiles[i]}\t{cx}\t{z}\t{plain_cx(ref)}\t{plain_cx(back)}")

        if back.GetNumAtoms() != read.GetNumAtoms():
            fail("members", f"{smiles[i]}\t{cx}\t{z}\tdifferent atom count")
            continue
        if not cage and groups_of(back) != groups_of(ref):
            fail("members", f"{smiles[i]}\t{cx}\t{z}")
        if kind == "none":
            if back.GetNumConformers():
                fail("coords", f"{smiles[i]}\t{cx}\t{z}\tcoordinates out of nowhere")
            continue
        if not back.GetNumConformers():
            fail("coords", f"{smiles[i]}\t{cx}\t{z}\tno coordinates")
            continue
        if back.GetConformer().Is3D() != read.GetConformer().Is3D():
            fail(
                "coords",
                f"{smiles[i]}\t{cx}\t{z}\t3D: {read.GetConformer().Is3D()} -> {back.GetConformer().Is3D()}",
            )
        dev = coord_deviation(read, back)
        if dev > args.tol:
            fail("coords", f"{smiles[i]}\t{cx}\t{z}\tdeviation {dev:.4g}")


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
    for old in args.out.glob(f"{args.file.stem}.*.tsv"):
        old.unlink()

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
        items: list[tuple[int, Chem.Mol, str, Chem.Mol]] = []
        for i, m in enumerate(mols):
            if kind == "3d" and i not in embed:
                continue
            rng = random.Random(args.seed * 1_000_003 + zlib.crc32(smiles[i].encode()))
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
            items.append((i, ref, cx, grouped))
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
