#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit", "molmass", "IsoSpecPy", "numpy"]
# ///
"""Differential test of the formula and mass spectrometry commands.

    zig build -Doptimize=ReleaseSafe
    uv run scripts/compare_ms.py [SMILES_FILE] [--masses N] [--patterns N] [--search N]

Sections (all by default):

masses    `zchem formula --smiles` against RDKit for ordinary organic molecules
          of SMILES_FILE (no metals): Hill formula, monoisotopic mass
          (`CalcExactMolWt`, 1e-6) and average mass (`CalcMolWt`).
patterns  `zchem isotopes` against IsoSpecPy for random formulas. First with
          IsoSpec fed zchem's own isotope table (the algorithm: m/z within
          1e-5, relative intensities within 1e-4, same pruning; observed
          agreement is the 8 printed digits), then with IsoSpec's and molmass's
          own tables (the data: informational), then the centroided pattern
          (`--bin-width 0.5`) against nominal-mass sums.
adducts   `zchem adducts` against m/z computed by hand here (atoms from
          RDKit's periodic table, CODATA electron mass) and against molmass.
search    `zchem formula-search`: the true formula is among the results at
          5 ppm for random formulas (also through an adduct and a measured
          error), and on small masses the result set equals a brute-force
          enumeration in Python.

Exit status is 1 when a check fails.
"""

import argparse
import itertools
import math
import random
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
from IsoSpecPy import IsoThreshold
from molmass import Formula as MMFormula
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parent.parent
ELECTRON = 0.00054857990946  # CODATA 2018, u

ORGANIC = {"H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Br", "I", "Se"}
failures: list[str] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    print(f"  {'ok  ' if ok else 'FAIL'} {name} {detail}")
    if not ok:
        failures.append(name)


def zchem(args: list[str], zbin: str, stdin: str | None = None) -> str:
    r = subprocess.run([zbin, *args], input=stdin, capture_output=True, text=True)
    if r.returncode not in (0, 2):
        raise RuntimeError(f"zchem {' '.join(args)}: {r.stderr.strip()}")
    return r.stdout


# ---------------------------------------------------------------------------
# zchem's isotope table, read from src/element_data.zig.


def read_tables():
    text = (ROOT / "src" / "element_data.zig").read_text()
    symbols, common = {}, {}
    for m in re.finditer(
        r'\.symbol = "(\S+?)".*?\.common_isotope_mass = ([\d.e+-]+).*?// (\d+)$',
        text,
        re.M,
    ):
        z = int(m.group(3))
        symbols[z] = m.group(1)
        common[m.group(1)] = float(m.group(2))
    iso = {}
    start = text.index("pub const isotopes")
    for m in re.finditer(r"^    &\.\{(.*)\}, // (\d+) (\S+)$", text[start:], re.M):
        rows = re.findall(
            r"\.mass_number = (\d+), \.mass = ([\d.e+-]+), \.abundance = ([\d.e+-]+)",
            m.group(1),
        )
        iso[m.group(3)] = [
            (int(a), float(ms), float(ab)) for a, ms, ab in rows if float(ab) > 0
        ]
    return symbols, common, iso


SYMBOLS, COMMON, ISOTOPES = read_tables()


def parse_formula(text: str) -> tuple[dict[str, int], int]:
    """Counts by element (isotope labels dropped) and charge of a simple Hill
    formula as `zchem` and RDKit write them."""
    m = re.fullmatch(r"(.*?)(?:([+-])(\d*))?", text)
    body, sign, digits = m.group(1), m.group(2), m.group(3)
    charge = 0
    if sign:
        charge = (1 if sign == "+" else -1) * (int(digits) if digits else 1)
    counts: dict[str, int] = {}
    for sym, n in re.findall(r"(?:\[\d+)?([A-Z][a-z]?)\]?(\d*)", body):
        counts[sym] = counts.get(sym, 0) + (int(n) if n else 1)
    return counts, charge


def isotope_arrays(counts: dict[str, int]):
    elems = [e for e in counts if counts[e] > 0]
    atom_counts = [counts[e] for e in elems]
    masses = [[m for _, m, _ in ISOTOPES[e]] for e in elems]
    probs = [[a / 100 for _, _, a in ISOTOPES[e]] for e in elems]
    return atom_counts, masses, probs


# ---------------------------------------------------------------------------


def section_masses(args) -> None:
    print("masses: zchem formula --smiles against RDKit")
    smiles = []
    for line in Path(args.smiles).read_text().splitlines():
        f = line.split()
        if f:
            smiles.append(f[0])
    rows = []
    for smi in smiles:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        if any(a.GetSymbol() not in ORGANIC for a in mol.GetAtoms()):
            continue
        rows.append((smi, mol))
        if args.masses and len(rows) >= args.masses:
            break
    out = zchem(
        ["formula", "--smiles"], args.zchem, "\n".join(s for s, _ in rows) + "\n"
    )
    lines = out.splitlines()[1:]
    got = {}
    for line in lines:
        f = line.split("\t")
        got[f[0]] = f
    n = bad_formula = bad_string = bad_mono = bad_avg = 0
    max_mono = max_avg = 0.0
    samples = []
    for smi, mol in rows:
        f = got.get(smi)
        if f is None:
            check(f"read {smi}", False)
            continue
        n += 1
        rd_formula = rdMolDescriptors.CalcMolFormula(mol)
        zc, zq = parse_formula(f[1])
        rc, rq = parse_formula(rd_formula)
        if (zc, zq) != (rc, rq):
            bad_formula += 1
            samples.append(("formula", smi, f[1], rd_formula))
        has_iso = any(a.GetIsotope() for a in mol.GetAtoms())
        if f[1] != rd_formula and not has_iso and zc.get("C"):
            bad_string += 1
            samples.append(("string", smi, f[1], rd_formula))
        d = abs(float(f[2]) - rdMolDescriptors.CalcExactMolWt(mol))
        max_mono = max(max_mono, d)
        if d > 1e-6:
            bad_mono += 1
            samples.append(("mono", smi, f[2], rdMolDescriptors.CalcExactMolWt(mol)))
        d = abs(float(f[3]) - Descriptors.MolWt(mol))
        max_avg = max(max_avg, d)
        if d > 1e-6:
            bad_avg += 1
            samples.append(("avg", smi, f[3], Descriptors.MolWt(mol)))
    print(f"  {n} molecules compared")
    check("formula (counts and charge)", bad_formula == 0, f"{bad_formula} differ")
    check(
        "formula (Hill string, carbon present)", bad_string == 0, f"{bad_string} differ"
    )
    check(
        "monoisotopic mass 1e-6",
        bad_mono == 0,
        f"{bad_mono} differ, max {max_mono:.2e}",
    )
    check("average mass 1e-6", bad_avg == 0, f"{bad_avg} differ, max {max_avg:.2e}")
    for s in samples[:8]:
        print("   ", *s)


# ---------------------------------------------------------------------------


def random_formula(rng: random.Random) -> str:
    pools = [
        ("C", 1, 40, 1.0),
        ("H", 1, 80, 1.0),
        ("N", 0, 8, 0.6),
        ("O", 0, 12, 0.8),
        ("S", 0, 3, 0.25),
        ("P", 0, 2, 0.1),
        ("Cl", 0, 4, 0.12),
        ("Br", 0, 2, 0.06),
        ("F", 0, 6, 0.1),
        ("I", 0, 1, 0.04),
        ("Si", 0, 2, 0.04),
        ("Se", 0, 1, 0.02),
        ("Fe", 0, 1, 0.02),
        ("Sn", 0, 1, 0.01),
        ("B", 0, 2, 0.02),
    ]
    parts = []
    for sym, lo, hi, p in pools:
        if sym in ("C", "H") or rng.random() < p:
            n = rng.randint(max(lo, 1), hi)
            parts.append(sym + (str(n) if n > 1 else ""))
    f = "".join(parts)
    r = rng.random()
    if r < 0.08:
        f += "+"
    elif r < 0.12:
        f += "-"
    elif r < 0.15:
        f += "+2"
    return f


def zchem_pattern(zbin: str, formula: str, extra: list[str]) -> np.ndarray:
    out = zchem(["isotopes", "--formula", formula, *extra], zbin)
    rows = [tuple(map(float, l.split("\t"))) for l in out.splitlines()[1:]]
    return np.array(rows).reshape(-1, 2)


def merged(masses: np.ndarray, probs: np.ndarray, tol: float = 1e-8):
    order = np.argsort(masses)
    m, p = masses[order], probs[order]
    out_m, out_p = [], []
    for mi, pi in zip(m, p):
        if out_m and mi - out_m[-1] < tol:
            tot = out_p[-1] + pi
            out_m[-1] = (out_m[-1] * out_p[-1] + mi * pi) / tot
            out_p[-1] = tot
        else:
            out_m.append(mi)
            out_p.append(pi)
    return np.array(out_m), np.array(out_p)


def compare_peaks(zc: np.ndarray, ref_m: np.ndarray, ref_p: np.ndarray, floor: float):
    """(max |dm/z|, max |d intensity| on the base-peak scale, peaks missing
    on either side above `floor` times the base peak)."""
    ref_i = ref_p / ref_p.max()
    zm, zi = zc[:, 0], zc[:, 1]
    max_dm = max_di = 0.0
    unmatched = 0
    used = np.zeros(len(zm), bool)
    for m, i in zip(ref_m, ref_i):
        k = int(np.argmin(np.abs(zm - m))) if len(zm) else -1
        if k < 0 or abs(zm[k] - m) > 1e-5:
            if i > floor:
                unmatched += 1
            continue
        used[k] = True
        max_dm = max(max_dm, abs(zm[k] - m))
        max_di = max(max_di, abs(zi[k] - i))
    unmatched += int(np.sum((~used) & (zi > floor)))
    return max_dm, max_di, unmatched


def data_differences() -> None:
    """Isotope masses and abundances of zchem's table against molmass's."""
    from molmass import ELEMENTS

    worst: dict[str, tuple[float, str]] = {}
    for sym, rows in ISOTOPES.items():
        if sym not in ELEMENTS:
            continue
        el = ELEMENTS[sym]
        for a, mass, ab in rows:
            iso = el.isotopes.get(a)
            if iso is None:
                continue
            for key, d in (
                ("mass", abs(mass - iso.mass)),
                ("abundance", abs(ab / 100 - iso.abundance)),
            ):
                if d > worst.get(key, (0, ""))[0]:
                    worst[key] = (d, f"{a}{sym}")
    odd = [
        sym
        for sym, rows in ISOTOPES.items()
        if rows and abs(COMMON[sym] - max(rows, key=lambda r: r[2])[1]) > 1e-9
    ]
    check(
        "common isotope is the most abundant one (every element with abundances)",
        not odd,
        str(odd),
    )
    print(
        f"  data: against molmass's table, largest isotope mass difference {worst['mass'][0]:.2e} ({worst['mass'][1]}), "
        f"largest abundance difference {worst['abundance'][0]:.2e} ({worst['abundance'][1]})"
    )


def section_patterns(args) -> None:
    print("patterns: zchem isotopes against IsoSpecPy and molmass")
    data_differences()
    rng = random.Random(args.seed)
    formulas = [random_formula(rng) for _ in range(args.patterns)]
    thr = 1e-9
    own = dict(dm=0.0, di=0.0, missing=0)
    cent = dict(dm=0.0, di=0.0, missing=0)
    mm = dict(dm=0.0, di=0.0, n=0)
    peaks_total = 0
    for f in formulas:
        counts, charge = parse_formula(f)
        zc = zchem_pattern(args.zchem, f, ["--min-probability", str(thr)])
        peaks_total += len(zc)
        a, ms, ps = isotope_arrays(counts)
        iso = IsoThreshold(
            thr, absolute=True, atomCounts=a, isotopeMasses=ms, isotopeProbabilities=ps
        )
        masses = np.array(iso.np_masses())
        probs = np.array(iso.np_probs())
        if charge:
            masses = (masses - charge * ELECTRON) / abs(charge)
        rm, rp = merged(masses, probs)
        dm, di, miss = compare_peaks(zc, rm, rp, 20 * thr / rp.max())
        own["dm"], own["di"], own["missing"] = (
            max(own["dm"], dm),
            max(own["di"], di),
            own["missing"] + miss,
        )
        text = "".join(f"{e}{n}" for e, n in counts.items())
        # Centroids at 0.5 against sums of IsoSpec's peaks.
        zb = zchem_pattern(
            args.zchem,
            f,
            [
                "--min-probability",
                str(thr),
                "--bin-width",
                "0.5",
                "--normalize",
                "probability",
            ],
        )

        def aggregate(pm, pp):
            sums = np.zeros(len(zb))
            mean = np.zeros(len(zb))
            for m, p in zip(pm, pp):
                k = int(np.argmin(np.abs(zb[:, 0] - m)))
                sums[k] += p
                mean[k] += m * p
            ok_k = sums > 0
            mean[ok_k] /= sums[ok_k]
            base = sums.max()
            return (
                float(np.max(np.abs(mean[ok_k] - zb[ok_k, 0]))),
                float(np.max(np.abs(sums - zb[:, 1]) / base)),
            )

        dm, di = aggregate(rm, rp)
        cent["dm"], cent["di"] = max(cent["dm"], dm), max(cent["di"], di)
        # molmass: nominal-mass spectrum (its own element data).
        if mm["n"] < 400 and not charge:
            mm["n"] += 1
            zn = zchem_pattern(args.zchem, f, ["--bin-width", "0.5"])
            for v in MMFormula(text).spectrum().values():
                if v.intensity < 0.1:  # percent
                    continue
                k = int(np.argmin(np.abs(zn[:, 0] - v.mz)))
                mm["dm"] = max(mm["dm"], abs(zn[k, 0] - v.mz))
                mm["di"] = max(mm["di"], abs(zn[k, 1] - v.intensity / 100.0))
    print(f"  {len(formulas)} formulas, {peaks_total} peaks (pruning {thr:g})")
    check(
        "fine structure vs IsoSpec, same table: m/z 1e-5",
        own["dm"] <= 1e-5,
        f"max {own['dm']:.2e}",
    )
    check(
        "fine structure vs IsoSpec, same table: intensity 1e-4",
        own["di"] <= 1e-4,
        f"max {own['di']:.2e}",
    )
    check(
        "fine structure vs IsoSpec, same table: no peak missing",
        own["missing"] == 0,
        f"{own['missing']} unmatched",
    )
    check(
        "centroids (0.5) vs sums of IsoSpec peaks: m/z 1e-5",
        cent["dm"] <= 1e-5,
        f"max {cent['dm']:.2e}",
    )
    check(
        "centroids (0.5) vs sums of IsoSpec peaks: intensity 1e-4",
        cent["di"] <= 1e-4,
        f"max {cent['di']:.2e}",
    )
    if mm["n"]:
        print(
            f"  info: molmass nominal spectrum ({mm['n']} formulas): max dm/z {mm['dm']:.2e}, max d intensity {mm['di']:.2e}"
        )


# ---------------------------------------------------------------------------

ADDUCTS = {  # name: (molecules, added atoms, removed atoms, charge)
    "[M+H]+": (1, {"H": 1}, {}, 1),
    "[M+Na]+": (1, {"Na": 1}, {}, 1),
    "[M+NH4]+": (1, {"N": 1, "H": 4}, {}, 1),
    "[M+K]+": (1, {"K": 1}, {}, 1),
    "[M+H-H2O]+": (1, {"H": 1}, {"H": 2, "O": 1}, 1),
    "[M+ACN+H]+": (1, {"C": 2, "H": 4, "N": 1}, {}, 1),
    "[M+2H]2+": (1, {"H": 2}, {}, 2),
    "[M+H+Na]2+": (1, {"H": 1, "Na": 1}, {}, 2),
    "[2M+H]+": (2, {"H": 1}, {}, 1),
    "[2M+Na]+": (2, {"Na": 1}, {}, 1),
    "[2M+NH4]+": (2, {"N": 1, "H": 4}, {}, 1),
    "[M+MeOH+H]+": (1, {"C": 1, "H": 5, "O": 1}, {}, 1),
    "[M+2Na-H]+": (1, {"Na": 2}, {"H": 1}, 1),
    "[M-H]-": (1, {}, {"H": 1}, -1),
    "[M+Cl]-": (1, {"Cl": 1}, {}, -1),
    "[M+HCOO]-": (1, {"C": 1, "H": 1, "O": 2}, {}, -1),
    "[M+CH3COO]-": (1, {"C": 2, "H": 3, "O": 2}, {}, -1),
    "[M-H2O-H]-": (1, {}, {"H": 3, "O": 1}, -1),
    "[M-2H]2-": (1, {}, {"H": 2}, -2),
    "[M+Br]-": (1, {"Br": 1}, {}, -1),
    "[2M-H]-": (2, {}, {"H": 1}, -1),
    "[M+TFA-H]-": (1, {"C": 2, "F": 3, "O": 2}, {}, -1),
    "[M+Na-2H]-": (1, {"Na": 1}, {"H": 2}, -1),
}
SMILES_FOR_ADDUCTS = [
    "OCC1OC(O)C(O)C(O)C1O",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "CC(=O)Oc1ccccc1C(=O)O",
    "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
    "NCCc1c[nH]c2ccc(O)cc12",
    "OC(=O)C(Cl)(Cl)Cl",
    "CCCCCCCCCCCCCCCC(=O)O",
    "c1ccc2c(c1)ccc1ccccc12",
    "OC(=O)CC(O)(CC(O)=O)C(O)=O",
    "CN1CCC[C@H]1c1cccnc1",
]


def section_adducts(args) -> None:
    print("adducts: zchem adducts against hand computation and molmass")
    pt = Chem.GetPeriodicTable()
    mass = {
        s: pt.GetMostCommonIsotopeMass(s)
        for s in ["H", "C", "N", "O", "F", "Na", "K", "Cl", "Br"]
    }
    n = bad_hand = bad_mm = 0
    worst_hand = worst_mm = 0.0
    for smi in SMILES_FOR_ADDUCTS:
        mol = Chem.MolFromSmiles(smi)
        m_neutral = rdMolDescriptors.CalcExactMolWt(mol)
        for mode in ("pos", "neg"):
            out = zchem(["adducts", "--smiles", smi, "--mode", mode], args.zchem)
            for line in out.splitlines()[1:]:
                _, name, ion_formula, charge, mz = line.split("\t")
                nmer, add, sub, z = ADDUCTS[name]
                total = (
                    nmer * m_neutral
                    + sum(mass[e] * c for e, c in add.items())
                    - sum(mass[e] * c for e, c in sub.items())
                )
                hand = (total - z * ELECTRON) / abs(z)
                n += 1
                d = abs(float(mz) - hand)
                worst_hand = max(worst_hand, d)
                if d > 1e-6 or int(charge) != z:
                    bad_hand += 1
                    print("   hand", smi, name, mz, hand)
                counts, q = parse_formula(ion_formula)
                text = "".join(f"{e}{c}" for e, c in counts.items())
                mmf = MMFormula(
                    f"[{text}]{abs(q)}{'+' if q > 0 else '-'}" if q else text
                )
                d = abs(float(mz) - mmf.monoisotopic_mass / abs(q))
                worst_mm = max(worst_mm, d)
                if d > 1e-5:
                    bad_mm += 1
                    print("   molmass", smi, name, mz, mmf.monoisotopic_mass / abs(q))
    print(f"  {n} ions")
    check(
        "m/z vs hand computation 1e-6",
        bad_hand == 0,
        f"{bad_hand} differ, max {worst_hand:.2e}",
    )
    check("m/z vs molmass 1e-5", bad_mm == 0, f"{bad_mm} differ, max {worst_mm:.2e}")


# ---------------------------------------------------------------------------


def hill_text(counts: dict[str, int]) -> str:
    def key(e):
        return (
            (0, "") if e == "C" else (1, "") if e == "H" and "C" in counts else (2, e)
        )

    return "".join(
        f"{e}{n if n > 1 else ''}"
        for e, n in sorted(counts.items(), key=lambda kv: key(kv[0]))
        if n
    )


def formula_mass(counts: dict[str, int]) -> float:
    return sum(COMMON[e] * n for e, n in counts.items())


def section_search(args) -> None:
    print("search: zchem formula-search")
    rng = random.Random(args.seed + 1)
    ranges = "C0-60H0-120N0-12O0-25P0-4S0-4"
    found = total_results = 0
    max_time_counts = []
    n_adduct = found_adduct = 0
    adduct_names = [
        "[M+H]+",
        "[M+Na]+",
        "[M-H]-",
        "[M+NH4]+",
        "[2M+H]+",
        "[M+2H]2+",
        "[M+HCOO]-",
    ]
    for k in range(args.search):
        while True:
            counts = {
                "C": rng.randint(1, 35),
                "H": rng.randint(1, 70),
                "N": rng.randint(0, 6),
                "O": rng.randint(0, 10),
                "P": rng.choice([0, 0, 0, 1]),
                "S": rng.choice([0, 0, 1, 2]),
            }
            counts = {e: n for e, n in counts.items() if n}
            if formula_mass(counts) < 700:
                break
        true = hill_text(counts)
        m = formula_mass(counts)
        use_adduct = k % 4 == 3
        err = rng.uniform(-4.5, 4.5) * 1e-6
        if use_adduct:
            name = rng.choice(adduct_names)
            mz = None
            for line in zchem(
                [
                    "adducts",
                    "--formula",
                    true,
                    "--mode",
                    "neg" if name.endswith("-") else "pos",
                ],
                args.zchem,
            ).splitlines()[1:]:
                f = line.split("\t")
                if f[1] == name:
                    mz = float(f[4])
                    zc_ = abs(int(f[3]))
            if mz is None:
                raise RuntimeError(f"zchem adducts lists no {name} for {true}")
            # the error is relative to the neutral mass the search works on
            observed = mz + err * m / zc_
            out = zchem(
                [
                    "formula-search",
                    "--mass",
                    repr(observed),
                    "--ppm",
                    "5",
                    "--adduct",
                    name,
                    "--elements",
                    ranges,
                    "--limit",
                    "1000000",
                ],
                args.zchem,
            )
            n_adduct += 1
        else:
            observed = m * (1 + err)
            out = zchem(
                [
                    "formula-search",
                    "--mass",
                    repr(observed),
                    "--ppm",
                    "5",
                    "--elements",
                    ranges,
                    "--limit",
                    "1000000",
                ],
                args.zchem,
            )
        rows = [l.split("\t") for l in out.splitlines()[1:]]
        names = {r[0] for r in rows}
        total_results += len(rows)
        if true in names:
            found += 1
            found_adduct += use_adduct
        else:
            print("   missing", true, "target", observed, name if use_adduct else "")
        errs = [abs(float(r[2])) for r in rows]
        if errs != sorted(errs):
            check("sorted by |ppm|", False)
    check(
        "true formula in the 5 ppm result set",
        found == args.search,
        f"{found}/{args.search} ({n_adduct} through an adduct, {found_adduct} found); {total_results / args.search:.0f} formulas per search",
    )

    # Brute force on small masses.
    elems = ["C", "H", "N", "O", "S"]
    maxes = [15, 30, 5, 6, 2]
    small_ranges = "C0-15H0-30N0-5O0-6S0-2"
    masses = [COMMON[e] for e in elems]
    bad = 0
    sizes = []
    for _ in range(args.brute):
        target = rng.uniform(60, 260)
        ppm = rng.choice([5.0, 20.0, 50.0, 100.0])
        tol = target * ppm * 1e-6
        expected = set()
        for c in itertools.product(*[range(n + 1) for n in maxes]):
            m = sum(a * b for a, b in zip(c, masses))
            if abs(m - target) <= tol:
                expected.add(hill_text({e: n for e, n in zip(elems, c) if n}))
        out = zchem(
            [
                "formula-search",
                "--mass",
                repr(target),
                "--ppm",
                repr(ppm),
                "--elements",
                small_ranges,
                "--limit",
                "1000000",
            ],
            args.zchem,
        )
        got = {l.split("\t")[0] for l in out.splitlines()[1:]}
        sizes.append(len(got))
        if got != expected:
            bad += 1
            print("   brute-force mismatch", target, ppm, sorted(got ^ expected)[:5])
    check(
        "result set equals brute force",
        bad == 0,
        f"{bad}/{args.brute} differ (mean {sum(sizes) / len(sizes):.1f} formulas)",
    )


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("smiles", nargs="?", default=str(ROOT / "work" / "ccd_openeye.smi"))
    ap.add_argument("--zchem", default=str(ROOT / "zig-out" / "bin" / "zchem"))
    ap.add_argument(
        "--masses",
        type=int,
        default=0,
        help="molecules for the mass section (0: all organic ones)",
    )
    ap.add_argument("--patterns", type=int, default=2000)
    ap.add_argument("--adducts", action="store_true")
    ap.add_argument("--search", type=int, default=500)
    ap.add_argument("--brute", type=int, default=60)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--only", choices=["masses", "patterns", "adducts", "search"])
    args = ap.parse_args()
    for name, fn in [
        ("masses", section_masses),
        ("patterns", section_patterns),
        ("adducts", section_adducts),
        ("search", section_search),
    ]:
        if args.only in (None, name):
            fn(args)
    print("FAILED: " + ", ".join(failures) if failures else "all checks passed")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
