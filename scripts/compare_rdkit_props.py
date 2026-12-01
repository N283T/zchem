#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of `zchem graph atoms` (`rdkit_props.zig`) against RDKit.

For every molecule of a SMILES file, the values RDKit's getters report on
the molecule `MolFromSmiles` builds are compared with zchem's reading of the
same SMILES (atoms in the same order, bonds matched by their atoms):

  atoms  GetAtomicNum, GetTotalDegree, GetFormalCharge, int(GetChiralTag())
         (zchem's tag relative to RDKit's bond order), GetTotalNumHs,
         int(GetHybridization()), GetIsAromatic, GetMass (1e-6)
  bonds  int(GetBondType()), GetIsConjugated, IsInRing, int(GetStereo())

(the values chemprop's featurizers use). With --rdkit-marks zchem reports
the tetrahedral marks RDKit keeps (`ParseOptions.rdkit_chiral_tags`,
`zchem graph atoms --rdkit-marks`) instead of its own; every class below
should then be empty. zchem reads with
`--smiles-dialect rdkit`, which is how it reproduces RDKit's reading of
lone-pair centres with a ring-closure digit; the default dialect's chiral
tags are counted on the side (`chiral_tag_opensmiles`).

Counts are per value (mismatching values, molecules), split into molecules
of non-metals only (`organic`) and molecules with a metal or semimetal
outside the organic set (`metal`). Mismatching chiral tags are classed:

  cage       RDKit given the input without the marks on the bridgeheads of
             an achiral cage, which zchem drops, has zchem's tags
             ("Cage bridgeheads" in docs/rdkit-differences.md)
  redundant  zchem has no tag on atoms where RDKit has one, and RDKit's own
             canonical SMILES does not change when some of those marks are
             inverted: marks that say nothing, which zchem drops (the
             spiro[3.3]heptanes of "Lone-pair stereocentres with a
             ring-closure digit" and the cyclic peroxides of "Ring stereo
             is canonicalized exactly")
  dative_n   zchem keeps the mark of a nitrogen made four-coordinate by a
             dative bond to a metal, which RDKit drops ("Values of RDKit's
             atom and bond getters")
  other      everything else (printed, and written with the other
             mismatches to work/compare/rdkit_props.VALUE.tsv)

Molecules with mismatching bond values are classed:

  dative     the bond types differ only by which bonds to metals are
             dative ("Dative bonds to metals are assigned until the valence
             fits"); ring flags, conjugation and stereo of such a molecule
             follow (dative bonds close no ring)
  no_inchi   only stereo labels differ, on double bonds RDKit's own InChI
             gives no configuration (Kekule bonds of a conjugated
             macrocycle around a metal)
  other      everything else

`structure` counts molecules where the two toolkits do not have the same
atoms and bonds (a hydrogen one of them keeps as an atom), `zfail` and
`rdfail` molecules one toolkit rejects.

    zig build -Doptimize=ReleaseSafe
Stress modes (--stress, on --sample molecules of the file, --variants
SMILES each, --seed):

  marks  random `@`/`@@` on a random half of the atoms (every atom with at
         least two neighbours may get one: non-stereocentres, ring atoms,
         cage bridgeheads, three-coordinate S, P and N), written by RDKit
         in its own atom order without its clean-up
  order  RDKit's randomized SMILES (`doRandom`) of the molecule as read

    uv run scripts/compare_rdkit_props.py work/ccd_openeye.smi
    uv run scripts/compare_rdkit_props.py work/ccd_openeye.smi --rdkit-marks --stress marks
"""

import argparse
import multiprocessing
import os
import random
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase

from compare_rdkit import cage_input_texts

RDLogger.DisableLog("rdApp.*")

NON_METALS = {0, 1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 33, 34, 35, 36, 52, 53, 54, 85, 86}
ATOM_VALUES = [
    "atomic_num",
    "total_degree",
    "formal_charge",
    "chiral_tag",
    "total_hs",
    "hybridization",
    "aromatic",
    "mass",
]
BOND_VALUES = ["bond_type", "conjugated", "in_ring", "stereo"]


def rdkit_values(smi: str):
    """(atoms, bonds by atom pair) as `zchem graph atoms` writes them, or None."""
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    atoms = [
        (
            a.GetAtomicNum(),
            a.GetTotalDegree(),
            a.GetFormalCharge(),
            int(a.GetChiralTag()),
            a.GetTotalNumHs(),
            int(a.GetHybridization()),
            int(a.GetIsAromatic()),
            a.GetMass(),
        )
        for a in m.GetAtoms()
    ]
    bonds = {}
    for b in m.GetBonds():
        i, j = sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
        bonds[i, j] = (int(b.GetBondType()), int(b.GetIsConjugated()), int(b.IsInRing()), int(b.GetStereo()))
    return atoms, bonds


def _rdkit_chunk(smiles: list[str]):
    return [rdkit_values(s) for s in smiles]


def rdkit_all(smiles: list[str], jobs: int):
    size = max(1, len(smiles) // (jobs * 8) + 1)
    chunks = [smiles[k : k + size] for k in range(0, len(smiles), size)]
    with multiprocessing.Pool(jobs) as pool:
        out = []
        for part in pool.map(_rdkit_chunk, chunks):
            out.extend(part)
    return out


def zchem_all(zchem: str, smiles: list[str], dialect: str, rdkit_marks: bool = False):
    text = "".join(f"{s} {i}\n" for i, s in enumerate(smiles))
    p = subprocess.run(
        [zchem, "graph", "atoms", "--smiles-dialect", dialect] + (["--rdkit-marks"] if rdkit_marks else []),
        input=text,
        capture_output=True,
        text=True,
    )
    if p.returncode not in (0, 2):
        sys.exit(f"zchem graph atoms failed: {p.stderr[:500]}")
    out: list = [None] * len(smiles)
    for line in p.stdout.splitlines():
        f = line.split("\t")
        atoms = []
        for item in f[1].split(";") if f[1] else []:
            v = item.split(",")
            atoms.append(tuple(int(x) for x in v[:7]) + (float(v[7]),))
        bonds = {}
        for item in f[2].split(";") if len(f) > 2 and f[2] else []:
            pair, *v = item.split(",")
            i, j = (int(x) for x in pair.split("-"))
            bonds[i, j] = tuple(int(x) for x in v)
        out[int(f[0])] = (atoms, bonds)
    return out


def chiral_tags(values) -> list[int]:
    return [a[3] for a in values[0]]


def rdkit_redundant(smi: str, rd_tags: list[int], z_tags: list[int]) -> bool:
    """Whether zchem only drops marks of which RDKit's own canonical SMILES
    ignores some (inverting a nonempty subset of them changes nothing)."""
    dropped = [k for k, (r, z) in enumerate(zip(rd_tags, z_tags)) if r != z]
    if not dropped or any(z_tags[k] != 0 or rd_tags[k] not in (1, 2) for k in dropped):
        return False
    if len(dropped) > 6:
        return False
    m = Chem.MolFromSmiles(smi)
    ref = Chem.MolToSmiles(m)
    for mask in range(1, 1 << len(dropped)):
        v = Chem.Mol(m)
        for b, k in enumerate(dropped):
            if mask >> b & 1:
                v.GetAtomWithIdx(k).InvertChirality()
        if Chem.MolToSmiles(v) == ref:
            return True
    return False


def dative_n(r, z) -> bool:
    """Whether every mismatching tag is a nitrogen with a dative bond, marked
    by zchem only."""
    dative_atoms = {a for pair, v in r[1].items() if v[0] == 17 for a in pair}
    bad = [k for k, (ra, za) in enumerate(zip(r[0], z[0])) if ra[3] != za[3]]
    return all(r[0][k][0] == 7 and r[0][k][3] == 0 and k in dative_atoms for k in bad)


def bond_class(smi: str, r, z) -> str:
    bad = {name: [] for name in BOND_VALUES}
    for pair, rv in r[1].items():
        for name, x, y in zip(BOND_VALUES, rv, z[1][pair]):
            if x != y:
                bad[name].append((x, y))
    if bad["bond_type"]:
        return "dative" if all(sorted(t) == [1, 17] for t in bad["bond_type"]) else "other"
    if bad["stereo"] and not bad["in_ring"] and not bad["conjugated"]:
        m = Chem.MolFromSmiles(smi)
        inchi = Chem.MolToInchi(m) if m is not None else ""
        if inchi and "/b" not in inchi:
            return "no_inchi"
    return "other"


def stress_variants(smi: str, mode: str, count: int, rng: random.Random) -> list[str]:
    """SMILES of the molecule with random marks, or in random atom orders."""
    m = Chem.MolFromSmiles(smi)
    if m is None or m.GetNumAtoms() < 2:
        return []
    out = []
    for _ in range(count):
        if mode == "order":
            out.append(Chem.MolToSmiles(m, canonical=False, doRandom=True))
            continue
        v = Chem.RWMol(m)
        for a in v.GetAtoms():
            if a.GetDegree() >= 2 and not a.GetIsAromatic() or a.GetDegree() >= 3:
                if rng.random() < 0.5:
                    a.SetChiralTag(
                        rng.choice([Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW])
                    )
        out.append(Chem.MolToSmiles(v, canonical=False))
    return out


def read_smiles(path: Path, limit: int | None) -> list[str]:
    out = []
    with path.open() as f:
        for line in f:
            parts = line.split()
            if parts:
                out.append(parts[0])
            if limit and len(out) >= limit:
                break
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("smiles", type=Path)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--examples", type=int, default=8, help="mismatches printed per value and class")
    ap.add_argument("--out", type=Path, default=Path("work/compare"))
    ap.add_argument("--rdkit-marks", action="store_true", help="zchem reports the marks RDKit keeps")
    ap.add_argument("--stress", choices=["marks", "order"])
    ap.add_argument("--sample", type=int, default=5000, help="molecules of the file for --stress")
    ap.add_argument("--variants", type=int, default=3)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    smiles = read_smiles(args.smiles, args.limit)
    if args.stress:
        rng = random.Random(args.seed)
        if args.sample and len(smiles) > args.sample:
            smiles = rng.sample(smiles, args.sample)
        smiles = [v for s in smiles for v in stress_variants(s, args.stress, args.variants, rng)]
    rd = rdkit_all(smiles, args.jobs)
    zc = zchem_all(args.zchem, smiles, "rdkit", args.rdkit_marks)
    zc_open = zchem_all(args.zchem, smiles, "opensmiles", args.rdkit_marks)

    stats = Counter()
    # (value, kind) -> mismatching values / molecules
    n_values: Counter = Counter()
    n_mols: Counter = Counter()
    rows: dict[str, list[str]] = defaultdict(list)
    chiral_suspects: dict[int, str] = {}  # index -> kind
    bond_suspects: dict[int, str] = {}
    for i, (smi, r, z, zo) in enumerate(zip(smiles, rd, zc, zc_open)):
        if r is None and z is None:
            stats["both_fail"] += 1
            continue
        if r is None:
            stats["rdfail"] += 1
            rows["rdfail"].append(smi)
            continue
        if z is None:
            stats["zfail"] += 1
            rows["zfail"].append(smi)
            continue
        kind = "organic" if all(a[0] in NON_METALS for a in r[0]) else "metal"
        stats[kind] += 1
        if len(r[0]) != len(z[0]) or set(r[1]) != set(z[1]) or any(ra[0] != za[0] for ra, za in zip(r[0], z[0])):
            stats[f"structure_{kind}"] += 1
            rows["structure"].append(f"{smi}\t{kind}")
            continue
        stats[f"atoms_{kind}"] += len(r[0])
        stats[f"bonds_{kind}"] += len(r[1])
        bad = set()
        for k, (ra, za) in enumerate(zip(r[0], z[0])):
            for name, rv, zv in zip(ATOM_VALUES, ra, za):
                same = abs(rv - zv) <= 1e-6 if name == "mass" else rv == zv
                if not same:
                    n_values[name, kind] += 1
                    bad.add(name)
                    rows[name].append(f"{smi}\t{kind}\tatom {k}\trdkit {rv}\tzchem {zv}")
        for pair, rv in r[1].items():
            for name, x, y in zip(BOND_VALUES, rv, z[1][pair]):
                if x != y:
                    n_values[name, kind] += 1
                    bad.add(name)
                    rows[name].append(f"{smi}\t{kind}\tbond {pair[0]}-{pair[1]}\trdkit {x}\tzchem {y}")
        if chiral_tags(r) != chiral_tags(zo):
            n_mols["chiral_tag_opensmiles", kind] += 1
        for name in bad:
            n_mols[name, kind] += 1
        if "chiral_tag" in bad:
            chiral_suspects[i] = kind
        if bad & set(BOND_VALUES):
            bond_suspects[i] = kind

    # Chiral tags: the cage bridgehead class.
    idx = sorted(chiral_suspects)
    cage = {}
    if idx:
        texts = cage_input_texts(args.zchem, [smiles[i] for i in idx], ["--smiles-dialect", "rdkit"])
        for k, text in texts.items():
            r = rdkit_values(text)
            if r is not None and chiral_tags(r) == chiral_tags(zc[idx[k]]):
                cage[idx[k]] = text
    chiral_class: Counter = Counter()
    for i, kind in chiral_suspects.items():
        if i in cage:
            cls = "cage"
        elif rdkit_redundant(smiles[i], chiral_tags(rd[i]), chiral_tags(zc[i])):
            cls = "redundant"
        elif dative_n(rd[i], zc[i]):
            cls = "dative_n"
        else:
            cls = "other"
        chiral_class[cls, kind] += 1
        if cls == "other":
            rows["chiral_tag_other"].append(f"{smiles[i]}\t{kind}")

    bond_classes: Counter = Counter()
    for i, kind in bond_suspects.items():
        cls = bond_class(smiles[i], rd[i], zc[i])
        bond_classes[cls, kind] += 1
        if cls == "other":
            rows["bond_other"].append(f"{smiles[i]}\t{kind}")

    other_smiles = {x.split("\t")[0] for x in rows["chiral_tag_other"] + rows["bond_other"]}
    args.out.mkdir(parents=True, exist_ok=True)
    for name, lines in rows.items():
        (args.out / f"rdkit_props.{name}.tsv").write_text("".join(x + "\n" for x in lines))

    mode = f"stress {args.stress}, " if args.stress else ""
    marks = "RDKit's marks" if args.rdkit_marks else "zchem's marks"
    print(f"rdkit {rdBase.rdkitVersion}, {mode}{len(smiles)} SMILES from {args.smiles}, {marks}")
    print(
        f"molecules: organic {stats['organic']} ({stats['atoms_organic']} atoms, {stats['bonds_organic']} bonds), "
        f"metal {stats['metal']} ({stats['atoms_metal']} atoms, {stats['bonds_metal']} bonds)"
    )
    print(
        f"zfail {stats['zfail']}  rdfail {stats['rdfail']}  both_fail {stats['both_fail']}  "
        f"structure organic {stats['structure_organic']} metal {stats['structure_metal']}"
    )
    print(f"{'value':24s} {'organic values':>15s} {'mols':>6s} {'metal values':>13s} {'mols':>6s}")
    for name in ATOM_VALUES + BOND_VALUES + ["chiral_tag_opensmiles"]:
        print(
            f"{name:24s} {n_values[name, 'organic']:15d} {n_mols[name, 'organic']:6d} "
            f"{n_values[name, 'metal']:13d} {n_mols[name, 'metal']:6d}"
        )
    print(
        "chiral_tag molecules: "
        + ", ".join(
            f"{cls} organic {chiral_class[cls, 'organic']} metal {chiral_class[cls, 'metal']}"
            for cls in ("cage", "redundant", "dative_n", "other")
        )
    )
    print(
        "bond value molecules: "
        + ", ".join(
            f"{cls} organic {bond_classes[cls, 'organic']} metal {bond_classes[cls, 'metal']}"
            for cls in ("dative", "no_inchi", "other")
        )
    )
    for name in ATOM_VALUES + BOND_VALUES + ["chiral_tag_other", "bond_other", "structure", "zfail"]:
        lines = rows.get(name, [])
        if name in ATOM_VALUES + BOND_VALUES:
            lines = [x for x in lines if x.split("\t")[0] in other_smiles]
        for line in lines[: args.examples]:
            print(f"  {name}: {line}")


if __name__ == "__main__":
    main()
