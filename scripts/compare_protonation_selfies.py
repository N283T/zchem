# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "rdkit",
#     "dimorphite_dl==2.1.0",
#     "selfies==2.2.0",
#     "deepsmiles==1.0.1",
# ]
# ///
"""Differential test of `zchem protonate`, `zchem selfies` and
`zchem deepsmiles` against Dimorphite-DL, the selfies package and the
deepsmiles package.

Usage:
    uv run scripts/compare_protonation_selfies.py work/ccd_openeye.smi
    uv run scripts/compare_protonation_selfies.py FILE --parts selfies,deepsmiles

The input is restricted to ordinary organic molecules (H, B, C, N, O, F, Si,
P, S, Cl, Br, I; at most --max-heavy heavy atoms) that RDKit reads; both
sides get RDKit's canonical SMILES (zchem with --smiles-dialect rdkit),
without the marks on the bridgeheads of an achiral cage where zchem drops
them ("Cage bridgeheads" in docs/rdkit-differences.md; `cage inputs`).

protonation  For each pH window (6.4-8.4, 2-4, 10-12) the set of zchem's
             variants, as RDKit canonical SMILES, against Dimorphite's with
             the same parameters (max_variants 10000, nothing truncated), on
             --protonation-sample molecules. `differ` counts molecules whose
             sets are not equal; `only_zchem` and `only_dimorphite` count
             the variants on one side only; each class of differences is
             listed with examples. `order` runs zchem on random atom orders
             of each molecule and counts those whose variant set changes
             (must be 0).
selfies      (a) `zchem selfies` -> selfies.decoder: the molecule must come
             back (RDKit canonical isomeric SMILES, or failing that the
             same InChI); (b) selfies.encoder -> `zchem selfies --decode`;
             (c) zchem's SELFIES against selfies.encoder of the canonical
             Kekule SMILES zchem encodes (must be identical) and of zchem's
             aromatic canonical SMILES (kekulized by the package itself);
             (d) --random random strings over the semantically robust
             alphabet (with stereo, charge and isotope symbols added):
             `zchem selfies --decode --raw` must write the package's SMILES
             for every one, and `zchem selfies --decode` must read all.
deepsmiles   DeepSMILES of zchem's canonical SMILES against the package's
             Converter(rings=True, branches=True) (must be identical), and
             decoding: zchem's decoded text equal to the package's, and the
             decoded molecule equal to the input.
"""

import argparse
import collections
import multiprocessing
import os
import random
import subprocess
import sys
import tempfile

from rdkit import Chem, RDLogger

from compare_rdkit import cage_inputs

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
WINDOWS = [(6.4, 8.4), (2.0, 4.0), (10.0, 12.0)]


def canon(smiles):
    mol = Chem.MolFromSmiles(smiles)
    return None if mol is None else Chem.MolToSmiles(mol)


def inchi(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        return Chem.MolToInchi(mol)
    except Exception:
        return None


def read_input(path, max_heavy):
    out = []
    with open(path) as f:
        for line in f:
            parts = line.split()
            if not parts:
                continue
            mol = Chem.MolFromSmiles(parts[0])
            if mol is None:
                continue
            if mol.GetNumHeavyAtoms() > max_heavy or mol.GetNumHeavyAtoms() == 0:
                continue
            if any(a.GetAtomicNum() not in ORGANIC for a in mol.GetAtoms()):
                continue
            name = parts[1] if len(parts) > 1 else str(len(out))
            out.append((Chem.MolToSmiles(mol), name))
    return out


def run_zchem(zchem, args, lines):
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as f:
        f.write("".join(f"{s}\t{i}\n" for i, s in enumerate(lines)))
        path = f.name
    try:
        p = subprocess.run([zchem, *args, path], capture_output=True, text=True)
    finally:
        os.unlink(path)
    if p.returncode not in (0, 2):
        sys.exit(f"zchem {' '.join(args)} failed: {p.stderr[:2000]}")
    result = collections.defaultdict(list)
    for line in p.stdout.splitlines():
        text, _, idx = line.rpartition("\t")
        result[int(idx)].append(text)
    return result


# ---------------------------------------------------------------------------
# Protonation


def _dimorphite(job):
    smiles, lo, hi = job
    from loguru import logger

    logger.remove()
    from dimorphite_dl import protonate_smiles

    try:
        return protonate_smiles(smiles, ph_min=lo, ph_max=hi, precision=1.0, max_variants=10000)
    except Exception as e:  # pragma: no cover - reported as a class
        return ["ERROR " + type(e).__name__]


def canon_set(strings):
    out = set()
    for s in strings:
        c = canon(s)
        out.add(c if c is not None else "UNREADABLE " + s)
    return out


def without_stereo_hydrogens(smiles):
    """RDKit canonical SMILES once hydrogen atoms that only carry a cis/trans
    mark are gone and marks without a geometry left are dropped. RDKit keeps
    `[H]/N=C` as an atom when Dimorphite protonates it to `[H]/[NH+]=C`,
    where the nitrogen has two hydrogens and the mark no meaning."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return "UNREADABLE " + smiles
    params = Chem.RemoveHsParameters()
    params.removeDefiningBondStereo = True
    mol = Chem.RemoveHs(mol, params)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return Chem.MolToSmiles(mol)


def classify(smiles, z, d):
    """A short label for how the two variant sets differ."""
    if any(s.startswith("ERROR") for s in d):
        return "dimorphite_error"
    if len(z) == 0:
        return "zchem_empty"
    if any(s.startswith("UNREADABLE") for s in d):
        return "dimorphite_unreadable"
    if {without_stereo_hydrogens(s) for s in z} == {without_stereo_hydrogens(s) for s in d}:
        return "rdkit_stereo_hydrogen"
    if len(z) == len(d):
        return "same_count"
    return "zchem_more" if len(z) > len(d) else "dimorphite_more"


def compare_protonation(args, mols):
    rng = random.Random(args.seed)
    sample = (
        mols
        if args.protonation_sample <= 0 or args.protonation_sample >= len(mols)
        else rng.sample(mols, args.protonation_sample)
    )
    smiles = [s for s, _ in sample]
    print(f"protonation: {len(sample)} molecules")
    with multiprocessing.Pool(args.jobs) as pool:
        for lo, hi in WINDOWS:
            zout = run_zchem(
                args.zchem,
                [
                    "protonate",
                    "--smiles-dialect",
                    "rdkit",
                    "--min-ph",
                    str(lo),
                    "--max-ph",
                    str(hi),
                    "--max-variants",
                    "10000",
                ],
                smiles,
            )
            dout = pool.map(_dimorphite, [(s, lo, hi) for s in smiles], chunksize=20)
            classes = collections.Counter()
            examples = collections.defaultdict(list)
            n_differ = only_z = only_d = 0
            n_variants_z = n_variants_d = 0
            for i, s in enumerate(smiles):
                z = canon_set(zout.get(i, []))
                d = canon_set(dout[i])
                n_variants_z += len(z)
                n_variants_d += len(d)
                if z == d:
                    continue
                n_differ += 1
                only_z += len(z - d)
                only_d += len(d - z)
                c = classify(s, z, d)
                classes[c] += 1
                if len(examples[c]) < args.examples:
                    examples[c].append((s, sorted(z - d), sorted(d - z)))
            print(
                f"  pH {lo}-{hi}: variants zchem={n_variants_z} dimorphite={n_variants_d} differ={n_differ} only_zchem={only_z} only_dimorphite={only_d}"
            )
            for c, n in classes.most_common():
                print(f"    {c}: {n}")
                for s, a, b in examples[c]:
                    print(f"      {s}\n        zchem only: {' '.join(a)}\n        dimorphite only: {' '.join(b)}")

    # Order independence: random atom orders read by zchem.
    lo, hi = WINDOWS[0]
    base = run_zchem(
        args.zchem,
        [
            "protonate",
            "--smiles-dialect",
            "rdkit",
            "--min-ph",
            str(lo),
            "--max-ph",
            str(hi),
            "--max-variants",
            "10000",
        ],
        smiles,
    )
    changed = 0
    bad = []
    for k in range(args.shuffles):
        shuffled = []
        for s in smiles:
            m = Chem.MolFromSmiles(s)
            r = random.Random(args.seed * 1000 + k)
            order = list(range(m.GetNumAtoms()))
            r.shuffle(order)
            m = Chem.RenumberAtoms(m, order)
            shuffled.append(Chem.MolToSmiles(m, canonical=False))
        out = run_zchem(
            args.zchem,
            [
                "protonate",
                "--smiles-dialect",
                "rdkit",
                "--min-ph",
                str(lo),
                "--max-ph",
                str(hi),
                "--max-variants",
                "10000",
            ],
            shuffled,
        )
        for i in range(len(smiles)):
            if sorted(out.get(i, [])) != sorted(base.get(i, [])):
                changed += 1
                if len(bad) < args.examples:
                    bad.append((smiles[i], shuffled[i]))
    print(f"  order: {changed} of {len(smiles) * args.shuffles} shuffled inputs changed zchem's variants")
    for s, t in bad:
        print(f"    {s}  vs  {t}")


# ---------------------------------------------------------------------------
# SELFIES


def _sf_decode(text):
    import selfies as sf

    try:
        return sf.decoder(text)
    except Exception as e:
        return "ERROR " + type(e).__name__


def _sf_encode(smiles):
    import selfies as sf

    try:
        return sf.encoder(smiles)
    except Exception as e:
        return "ERROR " + type(e).__name__


def same_molecule(a, b):
    ca, cb = canon(a), canon(b)
    if ca is not None and ca == cb:
        return True
    ia, ib = inchi(a), inchi(b)
    return ia is not None and ia == ib


def random_strings(n, seed):
    import selfies as sf

    alphabet = sorted(sf.get_semantic_robust_alphabet())
    alphabet += [
        "[/C]",
        "[\\C]",
        "[=N+1]",
        "[O-1]",
        "[C@@H1]",
        "[C@H1]",
        "[13C]",
        "[NH1+1]",
        "[-/Ring1]",
        "[\\/Ring2]",
        # Not [Si] or other elements without a constraint of their own:
        # the default for those is 8 bonds, more than any valence model
        # allows, so neither RDKit nor zchem can read all of what they give.
        "[Br]",
        "[nop]",
        "[#Ring1]",
        "[=Ring3]",
        "[Cl]",
        "[I]",
        "[B-1]",
        "[2H]",
        "[CH2-1]",
    ]
    rng = random.Random(seed)
    out = []
    for _ in range(n):
        k = rng.randint(1, 40)
        parts = [rng.choice(alphabet) for _ in range(k)]
        if rng.random() < 0.05:
            parts.insert(rng.randint(0, k), ".")
        out.append("".join(parts))
    return out


def compare_selfies(args, mols, pool):
    smiles = [s for s, _ in mols]
    print(f"selfies: {len(smiles)} molecules")
    zsf = run_zchem(args.zchem, ["selfies", "--smiles-dialect", "rdkit"], smiles)
    ztext = [zsf.get(i, [""])[0] for i in range(len(smiles))]

    # (a) zchem encodes, the package decodes.
    decoded = pool.map(_sf_decode, ztext, chunksize=200)
    fail_a = []
    for s, t, d in zip(smiles, ztext, decoded):
        if not t or d.startswith("ERROR") or not same_molecule(s, d):
            fail_a.append((s, t, d))
    print(
        f"  (a) zchem encode -> selfies.decoder: {len(smiles) - len(fail_a)} of {len(smiles)} come back; failed {len(fail_a)}"
    )
    for e in fail_a[: args.examples]:
        print("     ", *e)

    # (b) the package encodes, zchem decodes.
    encoded = pool.map(_sf_encode, smiles, chunksize=200)
    ok_idx = [i for i, e in enumerate(encoded) if not e.startswith("ERROR")]
    # The package's SELFIES keep RDKit's neighbour order at lone-pair
    # stereocentres, so the decoded SMILES is read in RDKit's dialect.
    zdec = run_zchem(
        args.zchem,
        ["selfies", "--decode", "--smiles-dialect", "rdkit"],
        [encoded[i] for i in ok_idx],
    )
    fail_b = []
    for k, i in enumerate(ok_idx):
        got = zdec.get(k, [""])[0]
        if not got or not same_molecule(smiles[i], got):
            fail_b.append((smiles[i], encoded[i], got))
    print(
        f"  (b) selfies.encoder -> zchem decode: {len(ok_idx) - len(fail_b)} of {len(ok_idx)} come back (package refused {len(smiles) - len(ok_idx)}); failed {len(fail_b)}"
    )
    for e in fail_b[: args.examples]:
        print("     ", *e)

    # (c) identical tokens for the same atom order.
    zkek = run_zchem(args.zchem, ["canon", "--smiles-dialect", "rdkit", "--kekule"], smiles)
    kek = [zkek.get(i, [""])[0] for i in range(len(smiles))]
    pkg_kek = pool.map(_sf_encode, kek, chunksize=200)
    zarom = run_zchem(args.zchem, ["canon", "--smiles-dialect", "rdkit"], smiles)
    arom = [zarom.get(i, [""])[0] for i in range(len(smiles))]
    pkg_arom = pool.map(_sf_encode, arom, chunksize=200)
    diff_kek = [(k, z, p) for k, z, p in zip(kek, ztext, pkg_kek) if z != p]
    diff_arom = sum(1 for z, p in zip(ztext, pkg_arom) if z != p)
    print(
        f"  (c) tokens equal to selfies.encoder(zchem Kekule SMILES): {len(smiles) - len(diff_kek)} of {len(smiles)}; differ {len(diff_kek)}"
    )
    for e in diff_kek[: args.examples]:
        print("     ", *e)
    print(
        f"      selfies.encoder(zchem aromatic SMILES) differs from zchem for {diff_arom} (the package's own kekulization picks other double bonds)"
    )

    # (d) random strings.
    strings = random_strings(args.random, args.seed)
    pkg = pool.map(_sf_decode, strings, chunksize=500)
    zraw = run_zchem(args.zchem, ["selfies", "--decode", "--raw"], strings)
    zmol = run_zchem(args.zchem, ["selfies", "--decode"], strings)
    text_diff = []
    unreadable = []
    rd_unreadable = 0
    for i, s in enumerate(strings):
        got = zraw.get(i, [None])[0]
        if got != pkg[i]:
            text_diff.append((s, got, pkg[i]))
        m = zmol.get(i, [""])[0]
        if pkg[i] and not m:
            unreadable.append((s, pkg[i]))
        if pkg[i] and Chem.MolFromSmiles(pkg[i]) is None:
            rd_unreadable += 1
    print(
        f"  (d) {len(strings)} random strings: zchem SMILES text differs from the package's for {len(text_diff)}; zchem cannot read {len(unreadable)}; RDKit cannot read the package's SMILES for {rd_unreadable}"
    )
    for e in text_diff[: args.examples]:
        print("     ", *e)
    for e in unreadable[: args.examples]:
        print("     ", *e)


# ---------------------------------------------------------------------------
# DeepSMILES


def compare_deepsmiles(args, mols):
    import deepsmiles

    conv = deepsmiles.Converter(rings=True, branches=True)
    smiles = [s for s, _ in mols]
    print(f"deepsmiles: {len(smiles)} molecules")
    zcan = run_zchem(args.zchem, ["canon", "--smiles-dialect", "rdkit"], smiles)
    zs = [zcan.get(i, [""])[0] for i in range(len(smiles))]
    zenc = run_zchem(args.zchem, ["deepsmiles", "--smiles-dialect", "rdkit"], smiles)
    ztext = [zenc.get(i, [""])[0] for i in range(len(smiles))]
    pkg = [conv.encode(s) for s in zs]

    def pkg_decode(t):
        try:
            return conv.decode(t)
        except Exception:
            return None

    # zchem refuses rings that open in a branch closed before them
    # (RingOutsidePath); the package writes a ring size anyway.
    refused = [i for i, z in enumerate(ztext) if not z]
    refused_pkg_wrong = sum(1 for i in refused if (d := pkg_decode(pkg[i])) is None or not same_molecule(zs[i], d))
    kept = [i for i in range(len(smiles)) if ztext[i]]
    diff = [(zs[i], ztext[i], pkg[i]) for i in kept if ztext[i] != pkg[i]]
    print(
        f"  encode: identical to the package for {len(kept) - len(diff)} of {len(kept)}; differ {len(diff)}; "
        f"zchem refuses {len(refused)} (ring outside the path; the package's string decodes to another molecule or not at all for {refused_pkg_wrong})"
    )
    for e in diff[: args.examples]:
        print("     ", *e)
    for i in refused[: args.examples]:
        print("      refused:", zs[i], pkg[i], pkg_decode(pkg[i]))
    zdec = run_zchem(args.zchem, ["deepsmiles", "--decode", "--raw"], [ztext[i] for i in kept])
    dec = [zdec.get(k, [""])[0] for k in range(len(kept))]
    pkg_dec = [pkg_decode(pkg[i]) for i in kept]
    text_diff = sum(1 for a, b in zip(dec, pkg_dec) if a != b)
    same_text = sum(1 for k, i in enumerate(kept) if dec[k] == zs[i])
    mol_diff = [(zs[i], dec[k]) for k, i in enumerate(kept) if not same_molecule(zs[i], dec[k])]
    print(
        f"  decode: text differs from the package's for {text_diff}; decode(encode(s)) == s as text for {same_text} of {len(kept)}, as a molecule for {len(kept) - len(mol_diff)}"
    )
    for e in mol_diff[: args.examples]:
        print("     ", *e)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("smiles")
    parser.add_argument(
        "--zchem",
        default=os.path.join(os.path.dirname(__file__), "..", "zig-out", "bin", "zchem"),
    )
    parser.add_argument("--parts", default="protonation,selfies,deepsmiles")
    parser.add_argument("--max-heavy", type=int, default=60)
    parser.add_argument("--protonation-sample", type=int, default=10000)
    parser.add_argument("--shuffles", type=int, default=2)
    parser.add_argument("--random", type=int, default=100000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--examples", type=int, default=5)
    parser.add_argument("--jobs", type=int, default=os.cpu_count())
    args = parser.parse_args()

    mols = read_input(args.smiles, args.max_heavy)
    print(f"{len(mols)} organic molecules with at most {args.max_heavy} heavy atoms")
    # Where zchem drops the marks on the bridgeheads of an achiral cage
    # ("Cage bridgeheads" in docs/rdkit-differences.md), both sides get the
    # molecule without them.
    cages = cage_inputs(args.zchem, [s for s, _ in mols], ["--smiles-dialect", "rdkit"])
    for i, variant in cages.items():
        mols[i] = (Chem.MolToSmiles(variant), mols[i][1])
    print(f"{len(cages)} cage inputs, given to both sides without their bridgehead marks")
    parts = set(args.parts.split(","))
    if "protonation" in parts:
        compare_protonation(args, mols)
    if "selfies" in parts:
        with multiprocessing.Pool(args.jobs) as pool:
            compare_selfies(args, mols, pool)
    if "deepsmiles" in parts:
        compare_deepsmiles(args, mols)


if __name__ == "__main__":
    main()
