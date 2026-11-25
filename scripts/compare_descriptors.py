#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Differential test of `zchem desc`, `zchem fp` and `zchem sim` against RDKit.

For every SMILES both toolkits accept, this compares

- each column of `zchem desc` with the corresponding RDKit descriptor
  (floats within the precision zchem prints);
- the folded Morgan bit vector (`zchem fp --format bits` and `--format hex`)
  with `GetMorganGenerator(radius, fpSize).GetFingerprint`;
- the unfolded count fingerprint (`zchem fp --format counts`) with
  `GetSparseCountFingerprint`;
- the other fingerprints (`zchem fp --type pattern|rdkit|maccs`) with
  `Chem.PatternFingerprint`, `Chem.RDKFingerprint` (bits, and the unfolded
  counts of `GetRDKitFPGenerator`) and `MACCSkeys.GenMACCSKeys`;
- `zchem sim` (Tanimoto and Dice, bits and counts) against the first
  molecule of the file with RDKit's similarity functions.

It prints the number of molecules that differ per item and writes them to
`OUT/STEM.ITEM.tsv` as `SMILES<TAB>zchem<TAB>RDKit`. A molecule whose marks
on the bridgeheads of an achiral cage zchem drops ("Cage bridgeheads" in
docs/rdkit-differences.md; `compare_rdkit.cage_inputs`) is given to RDKit
again without those marks; a difference that goes away then is counted in
the `cage` column (`OUT/STEM.ITEM.cage.tsv`) instead.

Usage:
    uv run scripts/compare_descriptors.py FILE.smi [--limit N] [--radius R]
                                          [--size N] [--zchem PATH] [--out DIR]
"""

from __future__ import annotations

import argparse
import collections
import math
import subprocess
import sys
import tempfile
from pathlib import Path

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import (
    Crippen,
    Descriptors,
    MACCSkeys,
    rdFingerprintGenerator,
    rdMolDescriptors,
)

from compare_rdkit import cage_inputs

RDLogger.DisableLog("rdApp.*")

# Largest difference that rounding to the printed number of decimals allows.
FLOAT_TOLERANCE = {
    "mol_weight": 1.1e-3,
    "exact_mass": 1.1e-6,
    "fraction_csp3": 1.1e-4,
    "tpsa": 1.1e-2,
    "crippen_logp": 1.1e-4,
    "crippen_mr": 1.1e-4,
    "heavy_atom_mol_weight": 1.1e-3,
}
# The other float columns are printed with four decimals.
for _name in [
    "balaban_j",
    "bertz_ct",
    "chi0",
    "chi1",
    "chi0v",
    "chi1v",
    "chi2v",
    "chi3v",
    "chi4v",
    "chi0n",
    "chi1n",
    "chi2n",
    "chi3n",
    "chi4n",
    "kappa1",
    "kappa2",
    "kappa3",
    "hall_kier_alpha",
    "qed",
    "labute_asa",
]:
    FLOAT_TOLERANCE[_name] = 1.1e-4
for _family, _count in (("peoe_vsa", 14), ("smr_vsa", 10), ("slogp_vsa", 12)):
    for _i in range(1, _count + 1):
        FLOAT_TOLERANCE[f"{_family}{_i}"] = 1.1e-4
# Relative slack on top of the printed precision, for values of many digits.
RELATIVE_TOLERANCE = 1e-9


def sssr_count(mol: Chem.Mol) -> int:
    # RDKit's default ring set is the symmetrized SSSR, which has extra rings
    # for cage compounds; a copy keeps the molecule's own ring info intact.
    return len(Chem.GetSSSR(Chem.Mol(mol)))


def specified_centers(mol: Chem.Mol) -> int:
    return sum(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in mol.GetAtoms())


RDKIT_DESCRIPTORS = {
    "formula": rdMolDescriptors.CalcMolFormula,
    "mol_weight": Descriptors.MolWt,
    "exact_mass": rdMolDescriptors.CalcExactMolWt,
    "formal_charge": Chem.GetFormalCharge,
    "heavy_atoms": lambda m: m.GetNumHeavyAtoms(),
    "heteroatoms": rdMolDescriptors.CalcNumHeteroatoms,
    "rings": sssr_count,
    "aromatic_rings": rdMolDescriptors.CalcNumAromaticRings,
    "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds,
    "h_bond_donors": rdMolDescriptors.CalcNumHBD,
    "h_bond_acceptors": rdMolDescriptors.CalcNumHBA,
    "lipinski_donors": rdMolDescriptors.CalcNumLipinskiHBD,
    "lipinski_acceptors": rdMolDescriptors.CalcNumLipinskiHBA,
    "fraction_csp3": rdMolDescriptors.CalcFractionCSP3,
    "stereocenters": rdMolDescriptors.CalcNumAtomStereoCenters,
    "unspecified_stereocenters": rdMolDescriptors.CalcNumUnspecifiedAtomStereoCenters,
    "tpsa": rdMolDescriptors.CalcTPSA,
    "crippen_logp": Crippen.MolLogP,
    "crippen_mr": Crippen.MolMR,
    "amide_bonds": rdMolDescriptors.CalcNumAmideBonds,
    "spiro_atoms": rdMolDescriptors.CalcNumSpiroAtoms,
    "bridgehead_atoms": rdMolDescriptors.CalcNumBridgeheadAtoms,
    "saturated_rings": rdMolDescriptors.CalcNumSaturatedRings,
    "aliphatic_rings": rdMolDescriptors.CalcNumAliphaticRings,
    "aromatic_heterocycles": rdMolDescriptors.CalcNumAromaticHeterocycles,
    "aromatic_carbocycles": rdMolDescriptors.CalcNumAromaticCarbocycles,
    "saturated_heterocycles": rdMolDescriptors.CalcNumSaturatedHeterocycles,
    "saturated_carbocycles": rdMolDescriptors.CalcNumSaturatedCarbocycles,
    "aliphatic_heterocycles": rdMolDescriptors.CalcNumAliphaticHeterocycles,
    "aliphatic_carbocycles": rdMolDescriptors.CalcNumAliphaticCarbocycles,
    "heterocycles": rdMolDescriptors.CalcNumHeterocycles,
    "valence_electrons": Descriptors.NumValenceElectrons,
    "radical_electrons": Descriptors.NumRadicalElectrons,
    "heavy_atom_mol_weight": Descriptors.HeavyAtomMolWt,
    "balaban_j": Descriptors.BalabanJ,
    "bertz_ct": Descriptors.BertzCT,
    "chi0": Descriptors.Chi0,
    "chi1": Descriptors.Chi1,
    "chi0v": Descriptors.Chi0v,
    "chi1v": Descriptors.Chi1v,
    "chi2v": Descriptors.Chi2v,
    "chi3v": Descriptors.Chi3v,
    "chi4v": Descriptors.Chi4v,
    "chi0n": Descriptors.Chi0n,
    "chi1n": Descriptors.Chi1n,
    "chi2n": Descriptors.Chi2n,
    "chi3n": Descriptors.Chi3n,
    "chi4n": Descriptors.Chi4n,
    "kappa1": Descriptors.Kappa1,
    "kappa2": Descriptors.Kappa2,
    "kappa3": Descriptors.Kappa3,
    "hall_kier_alpha": Descriptors.HallKierAlpha,
    "qed": Descriptors.qed,
    "labute_asa": Descriptors.LabuteASA,
}
for _family, _count in (("peoe_vsa", 14), ("smr_vsa", 10), ("slogp_vsa", 12)):
    _rd_name = {"peoe_vsa": "PEOE_VSA", "smr_vsa": "SMR_VSA", "slogp_vsa": "SlogP_VSA"}[_family]
    for _i in range(1, _count + 1):
        RDKIT_DESCRIPTORS[f"{_family}{_i}"] = getattr(Descriptors, f"{_rd_name}{_i}")

# Derived comparisons that are not columns of `zchem desc`:
# name -> (value from the zchem row, value from the RDKit molecule).
DERIVED = {
    # Chirality marks that survive each toolkit's own stereo perception.
    "specified_stereocenters": (
        lambda row: int(row["stereocenters"]) - int(row["unspecified_stereocenters"]),
        specified_centers,
    ),
    # Informational: SSSR size against RDKit's symmetrized ring count.
    "rings_vs_symmetrized": (
        lambda row: int(row["rings"]),
        rdMolDescriptors.CalcNumRings,
    ),
}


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


def run_zchem(zchem: str, args: list[str], smiles: list[str]) -> tuple[list[str], set[int]]:
    """Runs a zchem command on a batch. Returns the output lines, without the
    marker column, and the indices of the lines zchem could not parse."""
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as fh:
        # A trailing marker column keeps empty output distinguishable.
        fh.write("".join(f"{s}\tx\n" for s in smiles))
        tmp = fh.name
    try:
        proc = subprocess.run([zchem, *args, tmp], capture_output=True, text=True, check=False)
    finally:
        Path(tmp).unlink()
    if proc.returncode not in (0, 2):
        sys.exit(f"zchem {' '.join(args)} failed ({proc.returncode}):\n{proc.stderr[-2000:]}")
    lines = proc.stdout.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    failed = {int(e.split(":")[0][5:]) - 1 for e in proc.stderr.splitlines() if e.startswith("line ")}
    # The header line of `desc` ends in a `name` cell, not the marker.
    return [ln.removesuffix("\tx") for ln in lines], failed


def same(name: str, zchem_value: str, rdkit_value: object) -> bool:
    if name in FLOAT_TOLERANCE:
        got, want = float(zchem_value), float(rdkit_value)
        if math.isnan(got) or math.isnan(want):
            return math.isnan(got) and math.isnan(want)
        if math.isinf(want):
            return got == want
        return abs(got - want) <= max(FLOAT_TOLERANCE[name], RELATIVE_TOLERANCE * abs(want))
    if isinstance(rdkit_value, str):
        return zchem_value == rdkit_value
    return int(zchem_value) == int(rdkit_value)


def on_bits(fp: DataStructs.ExplicitBitVect) -> str:
    return ",".join(str(b) for b in fp.GetOnBits())


def sparse_counts(fp) -> str:
    return ",".join(f"{k}:{v}" for k, v in sorted(fp.GetNonzeroElements().items()))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--radius", type=int, default=2)
    ap.add_argument("--size", type=int, default=2048)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare"))
    args = ap.parse_args()

    smiles = read_smiles(args.file, args.limit)
    mols = [Chem.MolFromSmiles(s) for s in smiles]
    fp_args = ["--radius", str(args.radius), "--size", str(args.size)]

    desc_lines, failed = run_zchem(args.zchem, ["desc"], smiles)
    header, desc_lines = desc_lines[0].split("\t"), desc_lines[1:]
    # The last header cell names the input's name column (the marker).
    if header[-1] == "name":
        header.pop()
    outputs = {"desc": desc_lines}
    for fmt in ("bits", "hex", "counts"):
        outputs[fmt], _ = run_zchem(args.zchem, ["fp", *fp_args, "--format", fmt], smiles)
    for name, lines in outputs.items():
        if len(lines) != len(smiles):
            sys.exit(f"zchem {name} returned {len(lines)} lines for {len(smiles)} inputs")

    both = [i for i, m in enumerate(mols) if m is not None and i not in failed]
    mismatches: dict[str, list[str]] = {name: [] for name in [*header[1:], *DERIVED]}
    cage: dict[str, list[str]] = collections.defaultdict(list)
    rdkit_errors: dict[str, int] = {}
    cage_mols = cage_inputs(args.zchem, smiles)

    def record(name: str, i: int, row: str, agrees_with) -> None:
        """A mismatch, or a cage difference when RDKit's value for the input
        without the dropped marks agrees (`agrees_with(mol)`)."""
        if i in cage_mols:
            try:
                if agrees_with(cage_mols[i]):
                    cage[name].append(row)
                    return
            except Exception:  # noqa: BLE001 - RDKit raises many kinds
                pass
        mismatches[name].append(row)

    for i in both:
        row = dict(zip(header, desc_lines[i].split("\t")))
        for name in header[1:]:
            try:
                expected = RDKIT_DESCRIPTORS[name](mols[i])
            except Exception:
                # RDKit itself cannot compute the descriptor for this molecule.
                rdkit_errors[name] = rdkit_errors.get(name, 0) + 1
                continue
            if not same(name, row[name], expected):
                record(
                    name,
                    i,
                    f"{smiles[i]}\t{row[name]}\t{expected}",
                    lambda m, name=name, row=row: same(name, row[name], RDKIT_DESCRIPTORS[name](m)),
                )
        for name, (from_row, from_mol) in DERIVED.items():
            got, expected = from_row(row), from_mol(mols[i])
            if got != expected:
                record(name, i, f"{smiles[i]}\t{got}\t{expected}", lambda m, got=got, f=from_mol: f(m) == got)

    generator = rdFingerprintGenerator.GetMorganGenerator(radius=args.radius, fpSize=args.size)
    fp_names = ("fp_bits", "fp_hex", "fp_counts")
    mismatches.update({name: [] for name in fp_names})
    bit_fps: dict[int, DataStructs.ExplicitBitVect] = {}
    count_fps = {}
    for i in both:
        bits = generator.GetFingerprint(mols[i])
        counts = generator.GetSparseCountFingerprint(mols[i])
        bit_fps[i], count_fps[i] = bits, counts
        expected = ",".join(str(b) for b in bits.GetOnBits())
        if outputs["bits"][i] != expected:
            record(
                "fp_bits",
                i,
                f"{smiles[i]}\t{outputs['bits'][i]}\t{expected}",
                lambda m, i=i: outputs["bits"][i] == ",".join(str(b) for b in generator.GetFingerprint(m).GetOnBits()),
            )
        expected = DataStructs.BitVectToFPSText(bits)
        if outputs["hex"][i] != expected:
            record(
                "fp_hex",
                i,
                f"{smiles[i]}\t{outputs['hex'][i]}\t{expected}",
                lambda m, i=i: outputs["hex"][i] == DataStructs.BitVectToFPSText(generator.GetFingerprint(m)),
            )
        expected = ",".join(f"{k}:{v}" for k, v in sorted(counts.GetNonzeroElements().items()))
        if outputs["counts"][i] != expected:
            record(
                "fp_counts",
                i,
                f"{smiles[i]}\t{outputs['counts'][i]}\t{expected}",
                lambda m, i=i: outputs["counts"][i] == sparse_counts(generator.GetSparseCountFingerprint(m)),
            )

    # The other fingerprint types, with RDKit's default parameters apart from
    # the size.
    rdkit_generator = rdFingerprintGenerator.GetRDKitFPGenerator(fpSize=args.size)
    feature_generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=args.radius,
        fpSize=args.size,
        atomInvariantsGenerator=rdFingerprintGenerator.GetMorganFeatureAtomInvGen(),
    )
    chiral_generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=args.radius, fpSize=args.size, includeChirality=True
    )
    atompair_generator = rdFingerprintGenerator.GetAtomPairGenerator(fpSize=args.size)
    chiral_atompair_generator = rdFingerprintGenerator.GetAtomPairGenerator(includeChirality=True)
    torsion_generator = rdFingerprintGenerator.GetTopologicalTorsionGenerator(fpSize=args.size)
    chiral_torsion_generator = rdFingerprintGenerator.GetTopologicalTorsionGenerator(includeChirality=True)
    size_args = ["--size", str(args.size)]
    other_fps = {
        "fp_pattern": (
            ["--type", "pattern", *size_args, "--format", "bits"],
            lambda m: on_bits(Chem.PatternFingerprint(m, fpSize=args.size)),
        ),
        "fp_rdkit": (
            ["--type", "rdkit", *size_args, "--format", "bits"],
            lambda m: on_bits(Chem.RDKFingerprint(m, fpSize=args.size)),
        ),
        "fp_rdkit_counts": (
            ["--type", "rdkit", "--format", "counts"],
            lambda m: ",".join(
                f"{k}:{v}" for k, v in sorted(rdkit_generator.GetSparseCountFingerprint(m).GetNonzeroElements().items())
            ),
        ),
        "fp_maccs": (
            ["--type", "maccs", "--format", "bits"],
            lambda m: on_bits(MACCSkeys.GenMACCSKeys(m)),
        ),
        "fp_feature": (
            ["--features", *fp_args, "--format", "bits"],
            lambda m: on_bits(feature_generator.GetFingerprint(m)),
        ),
        "fp_feature_counts": (
            ["--features", "--radius", str(args.radius), "--format", "counts"],
            lambda m: sparse_counts(feature_generator.GetSparseCountFingerprint(m)),
        ),
        "fp_chiral": (
            ["--chirality", *fp_args, "--format", "bits"],
            lambda m: on_bits(chiral_generator.GetFingerprint(m)),
        ),
        "fp_chiral_counts": (
            ["--chirality", "--radius", str(args.radius), "--format", "counts"],
            lambda m: sparse_counts(chiral_generator.GetSparseCountFingerprint(m)),
        ),
        "fp_atompair": (
            ["--type", "atompair", *size_args, "--format", "bits"],
            lambda m: on_bits(atompair_generator.GetFingerprint(m)),
        ),
        "fp_atompair_counts": (
            ["--type", "atompair", "--format", "counts"],
            lambda m: sparse_counts(atompair_generator.GetSparseCountFingerprint(m)),
        ),
        "fp_atompair_chiral": (
            ["--type", "atompair", "--chirality", "--format", "counts"],
            lambda m: sparse_counts(chiral_atompair_generator.GetSparseCountFingerprint(m)),
        ),
        "fp_torsion": (
            ["--type", "torsion", *size_args, "--format", "bits"],
            lambda m: on_bits(torsion_generator.GetFingerprint(m)),
        ),
        "fp_torsion_counts": (
            ["--type", "torsion", "--format", "counts"],
            lambda m: sparse_counts(torsion_generator.GetSparseCountFingerprint(m)),
        ),
        "fp_torsion_chiral": (
            ["--type", "torsion", "--chirality", "--format", "counts"],
            lambda m: sparse_counts(chiral_torsion_generator.GetSparseCountFingerprint(m)),
        ),
    }
    for name, (zchem_args, from_mol) in other_fps.items():
        mismatches[name] = []
        lines, _ = run_zchem(args.zchem, ["fp", *zchem_args], smiles)
        if len(lines) != len(smiles):
            sys.exit(f"zchem {name} returned {len(lines)} lines for {len(smiles)} inputs")
        for i in both:
            expected = from_mol(mols[i])
            if lines[i] != expected:
                record(name, i, f"{smiles[i]}\t{lines[i]}\t{expected}", lambda m, z=lines[i], f=from_mol: f(m) == z)

    # Similarity to the first molecule, as RDKit computes it from its own
    # fingerprints; a fingerprint mismatch therefore shows up here too.
    if both:
        q = both[0]
        variants = {
            "sim_tanimoto": ([], bit_fps, DataStructs.TanimotoSimilarity),
            "sim_dice": (["--dice"], bit_fps, DataStructs.DiceSimilarity),
            "sim_tanimoto_counts": (
                ["--counts"],
                count_fps,
                DataStructs.TanimotoSimilarity,
            ),
            "sim_dice_counts": (
                ["--counts", "--dice"],
                count_fps,
                DataStructs.DiceSimilarity,
            ),
        }
        for name, (extra, fps, measure) in variants.items():
            mismatches[name] = []
            lines, _ = run_zchem(args.zchem, ["sim", *fp_args, *extra, smiles[q]], smiles)
            for i in both:
                got = lines[i].split("\t", 1)[0]
                expected = measure(fps[q], fps[i])
                if abs(float(got) - expected) > 5.1e-5:
                    mismatches[name].append(f"{smiles[i]}\t{got}\t{expected:.6f}")

    args.out.mkdir(parents=True, exist_ok=True)
    print(f"file       {args.file}")
    print(f"molecules  {len(smiles)}")
    print(f"compared   {len(both)}  (parsed by both; radius {args.radius}, {args.size} bits)")
    print(f"cage       {len(cage_mols)}  (inputs zchem reads without marks on locked bridgeheads)")
    print(f"mismatches {'':19s}{'differ':>7s}{'cage':>6s}")
    for name, rows in mismatches.items():
        (args.out / f"{args.file.stem}.{name}.tsv").write_text("".join(r + "\n" for r in rows))
        (args.out / f"{args.file.stem}.{name}.cage.tsv").write_text("".join(r + "\n" for r in cage[name]))
        print(f"  {name:28s}{len(rows):7d}{len(cage[name]):6d}")
    for name, count in rdkit_errors.items():
        print(f"  (RDKit raised for {count} molecules in {name}; not compared)")
    print(f"details    {args.out}/{args.file.stem}.*.tsv")


if __name__ == "__main__":
    main()
