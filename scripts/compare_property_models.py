#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit", "numpy"]
# ///
"""Differential test of the property models (`zchem npscore`, `esol`,
`complexity`, `efficiency`) against RDKit and the reference implementations.

For molecules both toolkits read (organic elements only, no metals):

- np: `zchem npscore` against `npscorer.scoreMolWConfidence` of RDKit's
  `Contrib/NP_Score` (score and confidence, tolerance 1e-6);
- esol: `zchem esol` against Delaney's formula computed from RDKit's
  `MolLogP`, `MolWt`, `NumRotatableBonds` and the aromatic atom proportion
  (a difference can only come from those descriptors), and the general
  solubility equation, and the ligand efficiency metrics (`zchem
  efficiency`) from RDKit's heavy atom count, MolWt, TPSA and MolLogP;
- flat: the Fsp3, aromatic ring and SPS columns of `zchem complexity`
  against RDKit's `FractionCSP3`, `NumAromaticRings` and `SPS`;
- bottcher: `zchem complexity` against the Boskovic group's
  `GetBottcherComplexity` (README.org of boskovicgroup/bottchercomplexity,
  with `ChiralDescriptors.determineAtomSubstituents` of RDKit's contrib
  directory), on single-fragment molecules of at most 40 heavy atoms. The
  reference reads `_CIPRank`, which RDKit sets only when a molecule has a
  possible stereo element (legacy stereo perception); where it is missing the
  canonical symmetry classes of RDKit stand in for it. A difference is
  classified by the smallest set of changes to the reference that removes it
  (d: neighbour classes instead of element lists; b: Kekule bond orders;
  s: possible instead of assigned stereocentres; rank: canonical symmetry
  classes instead of `_CIPRank`); `other` is not explained by those;
- order: every column of the commands above on randomly renumbered
  molecules (random SMILES) against the canonical SMILES, tolerance 1e-9,
  and the reference's own value on renumbered molecules.

Usage:
    uv run scripts/compare_property_models.py FILE.smi [--n 5000]
        [--bottcher 3000] [--shuffle 1000] [--seed 1] [--zchem PATH]
        [--out DIR]
"""

from __future__ import annotations

import argparse
import math
import os
import random
import subprocess
import sys
import types
from collections import Counter
from itertools import combinations
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors, RDConfig

RDLogger.DisableLog("rdApp.*")
Chem.SetUseLegacyStereoPerception(True)  # the reference reads _CIPCode and _CIPRank
sys.path.append(os.path.join(RDConfig.RDContribDir, "NP_Score"))
sys.path.append(os.path.join(RDConfig.RDContribDir, "ChiralPairs"))
sys.modules.setdefault("seaborn", types.ModuleType("seaborn"))
import npscorer  # noqa: E402
import ChiralDescriptors  # noqa: E402

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
ROOT = Path(__file__).resolve().parent.parent
LE_FACTOR = 1.987204e-3 * 300.0 * math.log(10)


def run(zchem: str, args: list[str], lines: list[str]) -> list[list[str]]:
    """Runs zchem on tab-separated lines; returns the columns of each output
    line after the header."""
    out = subprocess.run(
        [zchem, *args, "-"],
        input="\n".join(lines) + "\n",
        capture_output=True,
        text=True,
    )
    rows = [r.split("\t") for r in out.stdout.split("\n")[1:-1]]
    assert len(rows) == len(lines), (args, len(rows), len(lines), out.stderr[:300])
    return rows


def num(x: str) -> float:
    return float(x) if x != "" else math.nan


def close(a: float, b: float, tol: float) -> bool:
    if math.isnan(a) and math.isnan(b):
        return True
    return (
        abs(a - b) <= tol * max(1.0, abs(b))
        if not (math.isnan(a) or math.isnan(b))
        else False
    )


def load(path: Path, limit: int, seed: int, max_heavy: int, single: bool = False):
    mols = []
    for line in path.read_text().splitlines():
        smi = line.split()[0]
        mols.append(smi)
    random.Random(seed).shuffle(mols)
    out = []
    for smi in mols:
        m = Chem.MolFromSmiles(smi)
        if m is None or m.GetNumAtoms() > max_heavy or m.GetNumAtoms() == 0:
            continue
        if any(a.GetAtomicNum() not in ORGANIC for a in m.GetAtoms()):
            continue
        if single and len(Chem.GetMolFrags(m)) != 1:
            continue
        out.append((smi, m))
        if len(out) >= limit:
            break
    return out


# ---------------------------------------------------------------------------
# The reference Boettcher complexity (README.org of the repository), with
# switches for the places where zchem deliberately differs.

VAL = {
    1: ["H", "Li", "Na", "K", "Rb", "Cs", "Fr"],
    2: ["Be", "Mg", "Ca", "Sr", "Ba", "Ra"],
    3: ["B", "Al", "Ga", "In", "Tl", "Nh"],
    4: ["C", "Si", "Ge", "Sn", "Pb", "Fl"],
    5: ["N", "P", "As", "Sb", "Bi", "Mc"],
    6: ["O", "S", "Se", "Te", "Po", "Lv"],
    7: ["F", "Cl", "Br", "I", "At", "Ts"],
    8: ["He", "Ne", "Ar", "Kr", "Xe", "Rn", "Og"],
}


def valence(sym: str) -> int:
    for k, v in VAL.items():
        if sym in v:
            return k
    return 0


def bond_ref(atom) -> int:
    kinds = [str(b.GetBondType()) for b in atom.GetBonds()]
    b = sum({"SINGLE": 1, "DOUBLE": 2, "TRIPLE": 3}.get(k, 0) for k in kinds)
    if "AROMATIC" in kinds:
        if atom.GetSymbol() == "C":
            b += 3
        elif atom.GetSymbol() in ("N", "S"):
            b += 2
    return b


def bond_kek(kmol, idx: int) -> int:
    return sum(
        int(b.GetBondTypeAsDouble()) for b in kmol.GetAtomWithIdx(idx).GetBonds()
    )


def reference(mol, d="ref", b="ref", s="cip", rank="cip") -> float | None:
    """GetBottcherComplexity of the README; `None` when log(0) raises."""
    m = Chem.Mol(mol)
    Chem.AssignStereochemistry(
        m, cleanIt=True, force=True, flagPossibleStereoCenters=True
    )
    if rank == "cip" and all(a.HasProp("_CIPRank") for a in m.GetAtoms()):
        ranks = [a.GetProp("_CIPRank") for a in m.GetAtoms()]
    else:
        ranks = [
            str(r)
            for r in Chem.CanonicalRankAtoms(m, breakTies=False, includeChirality=False)
        ]
    dm = Chem.GetDistanceMatrix(m)
    kmol = Chem.Mol(m)
    Chem.Kekulize(kmol, clearAromaticFlags=True)
    if s == "pot":
        pot = {
            i
            for i, _ in Chem.FindMolChiralCenters(
                m, includeUnassigned=True, useLegacyImplementation=False
            )
        }
    cnt = Counter(ranks)
    seen = set()
    total = 0.0
    for atom in m.GetAtoms():
        r = ranks[atom.GetIdx()]
        if r in seen:
            continue
        seen.add(r)
        n = cnt[r]
        weight = 1.0 if n == 1 else n / 2
        if d == "ref":
            subs = ChiralDescriptors.determineAtomSubstituents(atom.GetIdx(), m, dm)[0]
            labels = [[] for _ in range(max(8, len(subs)))]
            for item, key in enumerate(subs):
                for a in subs[key]:
                    labels[item].append(m.GetAtomWithIdx(a).GetSymbol())
            dd = len(set(tuple(tuple(x) for x in labels if x)))
        else:
            dd = len({ranks[x.GetIdx()] for x in atom.GetNeighbors()})
        nb = {x.GetSymbol() for x in atom.GetNeighbors()}
        e = len(nb) if atom.GetSymbol() in nb else len(nb) + 1
        if s == "cip":
            ss = 2 if atom.HasProp("_CIPCode") else 1
        else:
            ss = 2 if atom.GetIdx() in pot else 1
        V = valence(atom.GetSymbol())
        bb = bond_ref(atom) if b == "ref" else bond_kek(kmol, atom.GetIdx())
        if V * bb <= 0:
            return None
        total += weight * dd * e * ss * math.log(V * bb, 2)
    return total


def classify(mol, zval: float, ref_val: float) -> str:
    keys = ["d", "b", "s", "rank"]
    for k in range(1, 5):
        for combo in combinations(keys, k):
            kw = {
                "d": "cls" if "d" in combo else "ref",
                "b": "kek" if "b" in combo else "ref",
                "s": "pot" if "s" in combo else "cip",
                "rank": "canon" if "rank" in combo else "cip",
            }
            v = reference(mol, **kw)
            if v is not None and abs(v - zval) < 1e-4:
                return "+".join(combo)
    return "other"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("file", type=Path)
    ap.add_argument("--n", type=int, default=5000)
    ap.add_argument("--bottcher", type=int, default=3000)
    ap.add_argument("--shuffle", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--zchem", default=str(ROOT / "zig-out/bin/zchem"))
    ap.add_argument("--out", type=Path, default=ROOT / "work/property_models")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(a.seed)
    z = a.zchem

    mols = load(a.file, a.n, a.seed, 70)
    print(f"{len(mols)} molecules (organic elements, at most 70 heavy atoms)")
    smis = [s for s, _ in mols]

    # ---- NP score
    fscore = npscorer.readNPModel(
        os.path.join(RDConfig.RDContribDir, "NP_Score", "publicnp.model.gz")
    )
    rows = run(z, ["npscore"], smis)
    bad = 0
    maxdiff = 0.0
    for (smi, m), r in zip(mols, rows):
        ref = npscorer.scoreMolWConfidence(m, fscore)
        ds, dc = abs(num(r[1]) - ref.nplikeness), abs(num(r[2]) - ref.confidence)
        maxdiff = max(maxdiff, ds, dc)
        if not (ds <= 1e-6 and dc <= 1e-6):
            bad += 1
            if bad <= 5:
                print("  np differ:", smi, r[1:3], ref)
    print(f"np: {bad} differ of {len(rows)} (max |diff| {maxdiff:.2e})")

    # ---- ESOL, GSE, efficiency, flatness
    lines = []
    mps, acts = [], []
    for i, s in enumerate(smis):
        mp, act = round(rng.uniform(-50, 300), 2), round(rng.uniform(4, 10), 4)
        mps.append(mp)
        acts.append(act)
        lines.append(f"{s}\t{act:.4f}\t{mp:.2f}")
    rows = run(z, ["esol", "--mp-column", "3"], lines)
    erows = run(z, ["efficiency", "--pic50-column", "2"], lines)
    crows = run(z, ["complexity"], smis)
    counts = Counter()
    for (smi, m), r, e, c, mp, act in zip(mols, rows, erows, crows, mps, acts):
        logp, mw = Descriptors.MolLogP(m), Descriptors.MolWt(m)
        rb = rdMolDescriptors.CalcNumRotatableBonds(m)
        heavy = m.GetNumHeavyAtoms()
        ap_ = sum(a.GetIsAromatic() for a in m.GetAtoms()) / heavy
        esol = 0.16 - 0.63 * logp - 0.0062 * mw + 0.066 * rb - 0.74 * ap_
        gse = 0.5 - 0.01 * max(mp - 25, 0) - logp
        tpsa = rdMolDescriptors.CalcTPSA(m)
        checks = {
            "esol": (num(r[1]), esol),
            "gse": (num(r[2]), gse),
            "le": (num(e[6]), LE_FACTOR * act / heavy),
            "lle": (num(e[7]), act - logp),
            "bei": (num(e[8]), act / (mw / 1000)),
            "sei": (num(e[9]), act / (tpsa / 100) if tpsa > 0 else math.nan),
            "fsp3": (num(c[4]), rdMolDescriptors.CalcFractionCSP3(m)),
            "arom_rings": (num(c[5]), rdMolDescriptors.CalcNumAromaticRings(m)),
            "arom_prop": (num(c[6]), ap_),
            "sps": (num(c[3]), Descriptors.SPS(m)),
        }
        for k, (zv, rv) in checks.items():
            if not close(zv, rv, 2e-6):
                counts[k] += 1
                if counts[k] <= 3:
                    print(f"  {k} differ: {smi} zchem {zv} rdkit {rv}")
    for k in [
        "esol",
        "gse",
        "le",
        "lle",
        "bei",
        "sei",
        "fsp3",
        "arom_rings",
        "arom_prop",
        "sps",
    ]:
        print(f"{k}: {counts[k]} differ of {len(mols)}")

    # ---- Boettcher against the reference
    bm = load(a.file, a.bottcher, a.seed + 1, 40, single=True)
    brows = run(z, ["complexity"], [s for s, _ in bm])
    cause = Counter()
    ref_none = 0
    same = 0
    diffs = []
    for (smi, m), r in zip(bm, brows):
        zv = num(r[2])
        try:
            rv = reference(m)
        except Exception as ex:  # the reference itself fails
            rv = None
            cause["reference raises"] += 1
            continue
        if rv is None or math.isnan(zv):
            ref_none += 1
            if (rv is None) != math.isnan(zv):
                # The reference counts no bonds for an aromatic atom other
                # than C, N and S (furan O, isoxazole O): log(0) raises.
                cause["reference undefined (aromatic O, Se, P, ...)"] += 1
            continue
        if abs(rv - zv) < 1e-4:
            same += 1
            continue
        if any(x.GetAtomicNum() == 1 for x in m.GetAtoms()):
            # RDKit keeps [H] on a stereo double bond as an atom, which the
            # reference counts as a neighbour; zchem has no hydrogen atoms.
            why = "explicit hydrogen atom"
        else:
            why = classify(m, zv, rv)
        cause[why] += 1
        if why == "other":
            print("  other:", smi, zv, rv)
        diffs.append((smi, zv, rv, why))
    (a.out / "bottcher_diff.tsv").write_text(
        "\n".join(f"{s}\t{zv:.4f}\t{rv:.4f}\t{w}" for s, zv, rv, w in diffs) + "\n"
    )
    print(
        f"bottcher: {len(bm)} molecules, {same} equal, {len(diffs)} differ, {ref_none} undefined in both"
    )
    for k, v in cause.most_common():
        print(f"    {k}: {v}")

    # ---- order independence
    sub = mols[: a.shuffle]
    shuffled = []
    for smi, m in sub:
        shuffled.append(Chem.MolToSmiles(m, doRandom=True, canonical=False))
    base = [smi for smi, _ in sub]
    cols = {
        "npscore": (["npscore"], 1, 3),
        "esol": (["esol"], 1, 2),
        "complexity": (["complexity"], 1, 8),
    }
    for name, (args, lo, hi) in cols.items():
        r1, r2 = run(z, args, base), run(z, args, shuffled)
        n = sum(
            1
            for x, y in zip(r1, r2)
            if not all(close(num(p), num(q), 1e-9) for p, q in zip(x[lo:hi], y[lo:hi]))
        )
        print(f"order {name}: {n} differ of {len(sub)}")
    # the reference on renumbered molecules
    odd = 0
    tested = 0
    for smi, m in sub[:300]:
        if len(Chem.GetMolFrags(m)) != 1 or m.GetNumAtoms() > 40:
            continue
        perm = list(range(m.GetNumAtoms()))
        rng.shuffle(perm)
        m2 = Chem.RenumberAtoms(m, perm)
        v1, v2 = reference(m), reference(m2)
        if v1 is None or v2 is None:
            continue
        tested += 1
        odd += abs(v1 - v2) > 1e-6
    print(
        f"order reference Boettcher: {odd} of {tested} change when atoms are renumbered"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
