#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of `zchem canon` against RDKit.

For every SMILES in the input file this checks:

1. parse agreement   - zchem and RDKit accept or reject the same input;
2. round trip        - RDKit reads zchem's output as the same molecule as the
                       input, judged twice: by RDKit canonical SMILES and by
                       InChI (which has its own stereo perception);
3. self invariance   - zchem writes the molecule in shuffled atom orders
                       (`--shuffle`) and must canonicalize each back to the
                       same string;
   A mismatch that goes away when RDKit's reading of the input is inverted at
   lone-pair stereocentres is counted as `lonepair` instead: RDKit reads such
   a centre the other way round when it carries one ring-closure digit, and
   zchem never writes that digit (see docs/rdkit-differences.md);
   one that goes away when the marks on locked bridgeheads of small cages
   (adamantanes, tropanes, bicyclo[2.2.1]heptanes ...; see `cage_variants`)
   are removed from the input, ring system by ring system, is counted as
   `cage`: zchem drops such marks when the cage is achiral and the rest of
   the molecule does not tell its two faces apart, RDKit and InChI keep them
   (see "Cage bridgeheads" in docs/rdkit-differences.md);
4. RDKit invariance  - the same with RDKit's randomized SMILES. Informational:
                       RDKit drops stereo marks it does not recognise and its
                       randomized output can invert ring stereo.

Usage:
    uv run scripts/compare_rdkit.py FILE.smi [--limit N] [--random K]
                                    [--zchem PATH] [--out DIR] [--no-isomeric]
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")


def lone_pair_variants(mol: Chem.Mol, limit: int = 6) -> list[Chem.Mol]:
    """The molecule with its lone-pair stereocentres inverted, every subset."""
    centres = [
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
        and a.GetDegree() == 3
        and a.GetTotalNumHs() == 0
        and all(b.GetBondTypeAsDouble() <= 1 for b in a.GetBonds())
    ]
    if not centres or len(centres) > limit:
        return []
    out = []
    for mask in range(1, 1 << len(centres)):
        variant = Chem.Mol(mol)
        for k, idx in enumerate(centres):
            if mask >> k & 1:
                variant.GetAtomWithIdx(idx).InvertChirality()
        out.append(variant)
    return out


def _bicycle_bridgeheads(ring1: tuple[int, ...], ring2: tuple[int, ...]) -> tuple[int, int] | None:
    """The two bridgeheads if the rings (atoms in walk order) form a bicycle
    that locks them (src/cage_locks.zig): rings sharing one path, every ring
    of at most eight atoms, or two fused rings of at most four."""
    shared = set(ring1) & set(ring2)
    n1, n2 = len(ring1), len(ring2)
    k = [i for i, a in enumerate(ring1) if a in shared and ring1[(i - 1) % n1] not in shared]
    if len(k) != 1:
        return None
    s = len(shared) - 1  # bonds of the shared path
    if s < 1 or s >= n1 or s >= n2:
        return None
    lens = sorted((s, n1 - s, n2 - s))
    if lens[0] == 1 and lens[2] > 3:
        return None
    if lens[0] > 1 and lens[1] + lens[2] > 8:
        return None
    return ring1[k[0]], ring1[(k[0] + s) % n1]


def _locks(lens: list[int]) -> bool:
    lens = sorted(lens)
    if lens[0] == 1:
        return lens[2] <= 3
    return lens[1] + lens[2] <= 8


def _ear_bicycles(mol: Chem.Mol, rings: list[tuple[int, ...]]) -> list[tuple[int, int, set[int]]]:
    """Bicycles of a ring and an ear (src/cage_locks.zig, `lockEars`): the
    shortest path of two or more bonds between two atoms of the ring that
    runs outside it. Bridgeheads and the atoms of the bicycle."""
    out = []
    for ring in rings:
        n = len(ring)
        inside = set(ring)
        for i in range(n):
            for j in range(i + 1, n):
                a = j - i
                max_ear = max((e for e in range(2, 9) if _locks([a, n - a, e])), default=0)
                if max_ear < 2:
                    continue
                x, y = ring[i], ring[j]
                prev = {x: None}
                frontier = [x]
                found = None
                for _ in range(max_ear):
                    nxt = []
                    for cur in frontier:
                        for b in mol.GetAtomWithIdx(cur).GetBonds():
                            if b.GetBondType() in (Chem.BondType.ZERO, Chem.BondType.DATIVE):
                                continue
                            nb = b.GetOtherAtomIdx(cur)
                            if nb == y and cur != x:
                                found = cur
                                break
                            if nb in inside or nb in prev:
                                continue
                            prev[nb] = cur
                            nxt.append(nb)
                        if found is not None:
                            break
                    if found is not None or not nxt:
                        break
                    frontier = nxt
                if found is None:
                    continue
                path = set()
                cur = found
                while cur != x:
                    path.add(cur)
                    cur = prev[cur]
                out.append((x, y, inside | path))
    return out


def cage_variants(mol: Chem.Mol, limit: int = 4, cx: bool = False, keep_order: bool = False) -> list[Chem.Mol]:
    """The molecule without the marks on locked bridgeheads, for every subset
    of the ring systems that have such marks. With `cx`, the variants keep
    the stereo groups (written and read as CXSMILES); with `keep_order`, the
    atoms keep their order (some of RDKit's results depend on it)."""
    rings = [r for r in mol.GetRingInfo().AtomRings() if len(r) <= 8]
    marked = {a.GetIdx() for a in mol.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED}
    systems: list[dict[str, set[int]]] = []
    bicycles = []
    for i, r1 in enumerate(rings):
        for r2 in rings[i + 1 :]:
            ends = _bicycle_bridgeheads(r1, r2)
            if ends is not None:
                bicycles.append((ends, set(r1) | set(r2)))
    if any(a.GetIdx() in marked for a in mol.GetAtoms() if sum(b.IsInRing() for b in a.GetBonds()) >= 3):
        bicycles += [((x, y), atoms) for x, y, atoms in _ear_bicycles(mol, rings)]
    for ends, ring_atoms in bicycles:
        atoms = {a for a in ends if a in marked}
        if not atoms:
            continue
        merged = [x for x in systems if x["ring"] & ring_atoms]
        entry = {"ring": ring_atoms, "marks": atoms}
        for x in merged:
            entry["ring"] |= x["ring"]
            entry["marks"] |= x["marks"]
            systems.remove(x)
        systems.append(entry)
    if not systems or len(systems) > limit:
        return []
    out = []
    for mask in range(1, 1 << len(systems)):
        variant = Chem.RWMol(mol)
        for k, system in enumerate(systems):
            if mask >> k & 1:
                for idx in system["marks"]:
                    variant.GetAtomWithIdx(idx).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        # Stale ring stereo flags (`_ringStereoAtoms`) would make the writer
        # put a mark back on an unmarked cage atom.
        variant.ClearComputedProps()
        # Only the groups: written wedges or coordinates would bring the
        # marks back on reading.
        params = Chem.SmilesWriteParams()
        params.canonical = not keep_order
        text = (
            Chem.MolToCXSmiles(variant, params, Chem.CXSmilesFields.CX_ENHANCEDSTEREO)
            if cx
            else Chem.MolToSmiles(variant, params)
        )
        again = Chem.MolFromSmiles(text)
        if again is not None and keep_order:
            # Atom k of `again` is atom written[k] of the input.
            written = json.loads(variant.GetProp("_smilesAtomOutputOrder"))
            back = [0] * len(written)
            for k, idx in enumerate(written):
                back[idx] = k
            again = Chem.RenumberAtoms(again, back)
        if again is not None:
            out.append(again)
    return out


def _cage_matches(zchem: str, smiles: list[str], extra: list[str] | None) -> dict[int, Chem.Mol]:
    """index -> the `cage_variants` molecule (atoms in the input's order)
    whose canonical SMILES is that of zchem's reading of the input."""
    z_out = run_zchem(zchem, smiles, extra or [])
    out: dict[int, Chem.Mol] = {}
    for i, (smi, zc) in enumerate(zip(smiles, z_out)):
        if not zc or "@" not in smi:
            continue
        mol = Chem.MolFromSmiles(smi)
        back = Chem.MolFromSmiles(zc)
        if mol is None or back is None:
            continue
        got = Chem.MolToSmiles(back)
        if Chem.MolToSmiles(mol) == got:
            continue
        for variant in cage_variants(mol, keep_order=True):
            if Chem.MolToSmiles(variant) == got:
                out[i] = variant
                break
    return out


_ATOM_TOKEN = re.compile(r"\[[^\]]*\]|Br|Cl|[BCNOPSFIbcnops*]")
_BARE = re.compile(r"\[(Br|Cl|[BCNOPSFIbcnops])H?\d?\]")


def cage_input_texts(zchem: str, smiles: list[str], extra: list[str] | None = None) -> dict[int, str]:
    """The inputs zchem reads without the marks on the bridgeheads of an
    achiral cage: index -> the input SMILES with those marks removed, every
    atom in its place (RDKit's chiral fingerprints and stereocentre counts
    depend on the atom order, and a renumbered molecule keeps stale stereo
    flags). A comparison gives RDKit this text to tell the class ("Cage
    bridgeheads" in docs/rdkit-differences.md) from a real difference."""
    out: dict[int, str] = {}
    for i, variant in _cage_matches(zchem, smiles, extra).items():
        mol = Chem.MolFromSmiles(smiles[i])
        cleared = {
            a.GetIdx()
            for a in mol.GetAtoms()
            if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
            and variant.GetAtomWithIdx(a.GetIdx()).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
        }
        target = Chem.MolToSmiles(variant)
        # Without brackets where that reads as the same molecule: a bracket
        # atom keeps its hydrogens explicit, and some of RDKit's writers then
        # write it in brackets again (the MAP4 reference's shingles).
        for bare in (True, False):
            parts: list[str] = []
            last = 0
            for k, m in enumerate(_ATOM_TOKEN.finditer(smiles[i])):
                if k in cleared:
                    token = m.group().replace("@", "")
                    if bare and (plain := _BARE.fullmatch(token)):
                        token = plain.group(1)
                    parts.append(smiles[i][last : m.start()] + token)
                    last = m.end()
            text = "".join(parts) + smiles[i][last:]
            again = Chem.MolFromSmiles(text)
            if again is not None and Chem.MolToSmiles(again) == target:
                out[i] = text
                break
    return out


def cage_inputs(zchem: str, smiles: list[str], extra: list[str] | None = None) -> dict[int, Chem.Mol]:
    """`cage_input_texts` read by RDKit."""
    return {i: Chem.MolFromSmiles(t) for i, t in cage_input_texts(zchem, smiles, extra).items()}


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


def run_zchem(zchem: str, smiles: list[str], extra: list[str]) -> list[str]:
    """Runs `zchem canon` on a batch; a failed line comes back as ''."""
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        # A trailing marker column keeps empty SMILES lines distinguishable.
        fh.write("".join(f"{s}\tx\n" for s in smiles))
        tmp = fh.name
    try:
        proc = subprocess.run([zchem, "canon", *extra, tmp], capture_output=True, text=True, check=False)
    finally:
        Path(tmp).unlink()
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem failed ({proc.returncode}):\n{proc.stderr[-2000:]}")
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


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--random", type=int, default=3, help="randomized SMILES per molecule")
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare"))
    ap.add_argument("--no-isomeric", action="store_true")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--brief", action="store_true", help="one summary line")
    args = ap.parse_args()

    iso = not args.no_isomeric
    extra = [] if iso else ["--no-isomeric"]
    smiles = read_smiles(args.file, args.limit)
    z_out = run_zchem(args.zchem, smiles, extra)

    stats: Counter[str] = Counter()
    kinds = (
        "zchem_rejects",
        "zchem_accepts",
        "roundtrip",
        "inchi",
        "lonepair",
        "cage",
        "self_invariance",
        "rdkit_invariance",
    )
    failures: dict[str, list[str]] = {k: [] for k in kinds}
    random_inputs: list[str] = []
    random_owner: list[int] = []
    parsed: list[int] = []

    def inchi(m: Chem.Mol | None) -> str | None:
        if m is None:
            return None
        try:
            return Chem.MolToInchi(m) or None
        except Exception:  # noqa: BLE001 - InChI can fail on odd inputs
            return None

    Chem.rdBase.SeedRandomNumberGenerator(args.seed)
    for i, (smi, zc) in enumerate(zip(smiles, z_out)):
        mol = Chem.MolFromSmiles(smi)
        stats["total"] += 1
        if mol is None:
            stats["rdkit_rejects"] += 1
            if zc is not None:
                stats["zchem_accepts"] += 1
                failures["zchem_accepts"].append(f"{smi}\t{zc}")
            continue
        if zc is None:
            stats["zchem_rejects"] += 1
            failures["zchem_rejects"].append(smi)
            continue
        stats["both_parse"] += 1
        parsed.append(i)
        ref = Chem.MolToSmiles(mol, isomericSmiles=iso)
        back = Chem.MolFromSmiles(zc)
        got = Chem.MolToSmiles(back, isomericSmiles=iso) if back is not None else None
        ref_inchi = inchi(mol) if iso else None
        got_inchi = inchi(back) if iso else None
        rt_bad = got != ref
        inchi_bad = ref_inchi is not None and ref_inchi != got_inchi
        if iso and (rt_bad or inchi_bad):
            for variant in lone_pair_variants(mol):
                if Chem.MolToSmiles(variant) == got and (ref_inchi is None or inchi(variant) == got_inchi):
                    stats["lonepair"] += 1
                    failures["lonepair"].append(f"{smi}\t{zc}\t{ref}\t{got}")
                    rt_bad = inchi_bad = False
                    break
        if iso and (rt_bad or inchi_bad):
            for variant in cage_variants(mol):
                if Chem.MolToSmiles(variant) == got and (ref_inchi is None or inchi(variant) == got_inchi):
                    stats["cage"] += 1
                    failures["cage"].append(f"{smi}\t{zc}\t{ref}\t{got}")
                    rt_bad = inchi_bad = False
                    break
        if rt_bad:
            stats["roundtrip_fail"] += 1
            failures["roundtrip"].append(f"{smi}\t{zc}\t{ref}\t{got}")
        if inchi_bad:
            stats["inchi_fail"] += 1
            failures["inchi"].append(f"{smi}\t{zc}\t{ref_inchi}\t{got_inchi}")
        for _ in range(args.random):
            random_inputs.append(Chem.MolToSmiles(mol, doRandom=True, isomericSmiles=iso))
            random_owner.append(i)

    # Self invariance: shuffle with zchem, canonicalize again.
    bad_self: set[int] = set()
    good = [smiles[i] for i in parsed]
    for seed in range(1, args.random + 1):
        shuffled = run_zchem(args.zchem, good, [*extra, "--shuffle", str(seed)])
        again = run_zchem(args.zchem, [s or "" for s in shuffled], extra)
        for i, sh, ag in zip(parsed, shuffled, again):
            if i not in bad_self and ag != z_out[i]:
                bad_self.add(i)
                failures["self_invariance"].append(f"{smiles[i]}\t{z_out[i]}\t{sh}\t{ag}")
    stats["self_fail"] = len(bad_self)

    if random_inputs:
        r_out = run_zchem(args.zchem, random_inputs, extra)
        bad: set[int] = set()
        for rs, owner, rz in zip(random_inputs, random_owner, r_out):
            if owner not in bad and rz != z_out[owner]:
                bad.add(owner)
                failures["rdkit_invariance"].append(f"{smiles[owner]}\t{z_out[owner]}\t{rs}\t{rz}")
        stats["rdkit_inv_fail"] = len(bad)

    args.out.mkdir(parents=True, exist_ok=True)
    for name, rows in failures.items():
        (args.out / f"{args.file.stem}.{name}.tsv").write_text("".join(r + "\n" for r in rows))

    if args.brief:
        print(
            f"{args.file.name}: n={stats['total']} both={stats['both_parse']} "
            f"zrej={stats['zchem_rejects']} zacc={stats['zchem_accepts']} "
            f"rt={stats['roundtrip_fail']} inchi={stats['inchi_fail']} lonepair={stats['lonepair']} cage={stats['cage']} "
            f"self={stats['self_fail']} rdinv={stats['rdkit_inv_fail']}"
        )
        return
    n = stats["both_parse"] or 1
    print(f"file                  {args.file}")
    print(f"molecules             {stats['total']}")
    print(f"rdkit rejects         {stats['rdkit_rejects']}")
    print(f"zchem rejects         {stats['zchem_rejects']}  (RDKit accepts)")
    print(f"zchem accepts         {stats['zchem_accepts']}  (RDKit rejects)")
    print(f"both parse            {stats['both_parse']}")
    print(f"round trip fail       {stats['roundtrip_fail']}  ({100 * stats['roundtrip_fail'] / n:.3f}%)")
    print(f"InChI round trip fail {stats['inchi_fail']}  ({100 * stats['inchi_fail'] / n:.3f}%)")
    print(f"lone-pair readings    {stats['lonepair']}  (RDKit reads the input differently)")
    print(f"cage bridgeheads      {stats['cage']}  (marks zchem drops, RDKit and InChI keep)")
    print(f"self invariance fail  {stats['self_fail']}  ({100 * stats['self_fail'] / n:.3f}%)")
    print(f"RDKit invariance fail {stats['rdkit_inv_fail']}  ({100 * stats['rdkit_inv_fail'] / n:.3f}%)")
    print(f"details               {args.out}/{args.file.stem}.*.tsv")


if __name__ == "__main__":
    main()
