#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit", "numpy"]
# ///
"""Test of zchem's UFF and 3D coordinate generation against RDKit.

The molecules are a random sample of the input file (`--sample`, up to
`--max-heavy` heavy atoms) plus harder ones picked from the rest of the
file (`--hard` of each kind: macrocycles, bridged ring systems, many
stereocentres, several cis/trans double bonds).

UFF energy. RDKit embeds each molecule (ETKDGv3) and writes a Mol block;
`zchem uff` computes the UFF energy at those coordinates:

  uff_fail      zchem reports no energy for the block
  uff_diff      zchem's energy differs from RDKit's by more than `--uff-tol`
                (kcal/mol, relative above 1000). RDKit's energy is that of
                the molecule as read from SMILES, at the coordinates of the
                block
    ..untyped   of those, molecules with an atom RDKit has no UFF type for
  rdkit_reread  molecules for which RDKit itself gets another energy when it
                reads its own block back (it then takes every non-planar
                four-coordinate atom for sp3); informational

Embedding. `zchem embed` gets the SMILES, read the way RDKit reads them
(`--smiles-dialect rdkit`; the dialects differ on lone-pair centres with a
ring-closure digit), so that both toolkits embed the same molecule:

  rdkit_embedded, zchem_embedded   molecules with a conformer
  only_rdkit, only_zchem           embedded by one of the two
  unoptimized   zchem conformers that did not go through UFF
  seconds       time for the whole set, zchem including the UFF step and
                RDKit as EmbedMolecule plus UFFOptimizeMolecule

Stereo. Each zchem conformer is read back from its Mol block. A conformer
has a configuration at every centre, so centres and double bonds the input
leaves open are not compared:

  stereo_rdkit  RDKit reads the block (stereo from 3D) to a molecule whose
                canonical SMILES and InChI both differ from the input's
  stereo_zchem  zchem reads the block to another canonical SMILES than it
                gets from the input, although the input has as many stereo
                marks as the block shows (or more)
  zchem_open    blocks not compared that way: the input has fewer marks,
                that is, centres or double bonds it leaves open
  zchem_nitrogen
                blocks that are the input except for marks on
                three-coordinate nitrogen, which zchem enforces when it
                embeds but, like RDKit, does not read from 3D coordinates
  graph         of all those, the ones that differ without stereo too

Geometry. UFF energies are RDKit's, of zchem's conformer and of RDKit's own
optimized conformer; `de` is the difference per heavy atom (kcal/mol).
Molecules with an atom UFF has no type for are left out (`geometry_untyped`):
zchem does not optimize them, and their UFF energy leaves out everything
around that atom.

  de_quantiles  5, 25, 50, 75, 95 and 99 % of de (positive: zchem is higher)
  de_above_1    conformers more than 1 kcal/mol per heavy atom above RDKit's
  de_below_1    the same in the other direction
  relax_gain    median and 99 % of what RDKit's optimizer still gains on a
                zchem conformer, per heavy atom: how converged it is
  bond_dev      molecules with a bond more than 0.1 A from its UFF rest
                length (zchem / RDKit), and the mean absolute deviation
  angle_dev     molecules with an angle more than 20 degrees from its UFF
                value (zchem / RDKit), and the mean absolute deviation
  contact       molecules whose closest pair of atoms three or more bonds
                apart is nearer than 1.5 A (zchem / RDKit)

Determinism: `zchem embed` runs twice on the first `--determinism`
molecules; `nondeterministic` is 1 when the outputs differ.

Rows behind each count are written to `--out`, one TSV file per check, with
`zchem.sdf` and `rdkit.sdf` holding the conformers (the record title is the
molecule's number in `sample.smi`).

Usage:
    uv run scripts/compare_embed.py FILE.smi [--sample N] [--hard N]
                                    [--zchem PATH] [--out DIR] [--brief]
"""

from __future__ import annotations

import argparse
import random
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem import rdForceFieldHelpers as ffh


def hard_kind(mol: Chem.Mol) -> str | None:
    """Which kind of difficult molecule this is, if any."""
    ri = mol.GetRingInfo()
    if any(len(r) >= 12 for r in ri.AtomRings()):
        return "macrocycle"
    if Chem.rdMolDescriptors.CalcNumBridgeheadAtoms(mol) >= 2 and ri.NumRings() >= 3:
        return "bridged"
    centres = sum(1 for a in mol.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED)
    if centres >= 8:
        return "stereocentres"
    double = sum(1 for b in mol.GetBonds() if b.GetStereo() != Chem.BondStereo.STEREONONE)
    if double >= 3:
        return "cistrans"
    return None


def choose(path: Path, sample: int, hard: int, max_heavy: int, seed: int) -> list[tuple[str, str, str]]:
    """(SMILES, name, kind) of the molecules to test."""
    lines = [ln.split() for ln in path.read_text().splitlines() if ln.strip()]
    random.Random(seed).shuffle(lines)
    chosen: list[tuple[str, str, str]] = []
    counts = {
        "sample": 0,
        "macrocycle": 0,
        "bridged": 0,
        "stereocentres": 0,
        "cistrans": 0,
    }
    for f in lines:
        if counts["sample"] >= sample and all(v >= hard for k, v in counts.items() if k != "sample"):
            break
        mol = Chem.MolFromSmiles(f[0])
        if mol is None:
            continue
        heavy = mol.GetNumHeavyAtoms()
        if heavy < 2:
            continue
        name = f[1] if len(f) > 1 else ""
        if counts["sample"] < sample:
            if heavy <= max_heavy:
                counts["sample"] += 1
                chosen.append((f[0], name, "sample"))
            continue
        kind = hard_kind(mol)
        if kind is None or counts[kind] >= hard or heavy > 120:
            continue
        counts[kind] += 1
        chosen.append((f[0], name, kind))
    return chosen


def read_sdf(text: str) -> dict[int, str]:
    """Mol blocks of an SD file by record title (a number)."""
    blocks: dict[int, str] = {}
    for record in text.split("$$$$\n"):
        if not record.strip():
            continue
        title = record.split("\n", 1)[0].strip()
        if title.isdigit():
            blocks[int(title)] = record
    return blocks


def uff_energy(mol: Chem.Mol) -> float | None:
    try:
        ff = AllChem.UFFGetMoleculeForceField(mol)
        return None if ff is None else ff.CalcEnergy()
    except Exception:  # noqa: BLE001 - RDKit raises several kinds
        return None


def with_positions(template: Chem.Mol, block: str) -> Chem.Mol | None:
    """`template` (hydrogens added) with the coordinates of a block that has
    the same atoms in the same order, or None when it does not."""
    other = Chem.MolFromMolBlock(block, removeHs=False, sanitize=False)
    if other is None or other.GetNumAtoms() != template.GetNumAtoms():
        return None
    if any(a.GetAtomicNum() != b.GetAtomicNum() for a, b in zip(template.GetAtoms(), other.GetAtoms())):
        return None
    mol = Chem.Mol(template)
    mol.RemoveAllConformers()
    conf = Chem.Conformer(other.GetConformer())
    mol.AddConformer(conf, assignId=True)
    return mol


def masked_smiles(reference: Chem.Mol, block: str) -> tuple[str | None, str | None]:
    """Canonical SMILES and InChI of a block, read with stereo from 3D and
    with the centres and double bonds `reference` leaves open cleared."""
    mol = Chem.MolFromMolBlock(block)
    if mol is None:
        return None, None
    if mol.GetNumAtoms() != reference.GetNumAtoms():
        # A hydrogen RDKit keeps because the geometry makes its double bond
        # a stereo bond (an imine the input leaves open).
        params = Chem.RemoveHsParameters()
        params.removeDefiningBondStereo = True
        mol = Chem.RemoveHs(mol, params)
    if mol.GetNumAtoms() == reference.GetNumAtoms():
        for a, b in zip(reference.GetAtoms(), mol.GetAtoms()):
            if a.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
                b.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        for a in reference.GetBonds():
            if a.GetStereo() == Chem.BondStereo.STEREONONE:
                b = mol.GetBondBetweenAtoms(a.GetBeginAtomIdx(), a.GetEndAtomIdx())
                if b is not None:
                    b.SetStereo(Chem.BondStereo.STEREONONE)
    mol = Chem.Mol(mol)
    mol.ClearComputedProps()
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return Chem.MolToSmiles(mol), Chem.MolToInchi(mol)


def stereo_marks(smiles: str) -> tuple[int, int]:
    """Stereocentres and bond direction marks written in a SMILES."""
    return len(re.findall(r"@+", smiles)), smiles.count("/") + smiles.count("\\")


def geometry(mol: Chem.Mol) -> tuple[float, float, float, float, float]:
    """Largest and mean bond deviation from the UFF rest length, largest and
    mean angle deviation from the UFF angle (degrees), closest contact of
    atoms three or more bonds apart."""
    pos = mol.GetConformer().GetPositions()
    bond_dev = []
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        p = ffh.GetUFFBondStretchParams(mol, i, j)
        if p is not None:
            bond_dev.append(abs(float(np.linalg.norm(pos[i] - pos[j])) - p[1]))
    angle_dev = []
    ri = mol.GetRingInfo()
    for a in mol.GetAtoms():
        j = a.GetIdx()
        # Small rings and coordination spheres have their own angles.
        if ri.IsAtomInRingOfSize(j, 3) or ri.IsAtomInRingOfSize(j, 4) or a.GetDegree() > 4:
            continue
        nbrs = [n.GetIdx() for n in a.GetNeighbors()]
        for x in range(len(nbrs)):
            for y in range(x + 1, len(nbrs)):
                p = ffh.GetUFFAngleBendParams(mol, nbrs[x], j, nbrs[y])
                if p is None:
                    continue
                v1 = pos[nbrs[x]] - pos[j]
                v2 = pos[nbrs[y]] - pos[j]
                cos = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))
                angle_dev.append(abs(float(np.degrees(np.arccos(max(-1.0, min(1.0, cos))))) - p[1]))
    topo = Chem.GetDistanceMatrix(mol)
    dist = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=2)
    far = topo >= 3
    contact = float(dist[far].min()) if far.any() else 99.0
    return (
        max(bond_dev, default=0.0),
        float(np.mean(bond_dev)) if bond_dev else 0.0,
        max(angle_dev, default=0.0),
        float(np.mean(angle_dev)) if angle_dev else 0.0,
        contact,
    )


def run(cmd: list[str], stdin: str | None = None, timeout: int = 7200) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, input=stdin, capture_output=True, text=True, timeout=timeout)


def write_rows(path: Path, header: str, rows: list[str]) -> None:
    path.write_text(header + "\n" + "".join(r + "\n" for r in rows))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("smiles", type=Path)
    parser.add_argument("--sample", type=int, default=3000)
    parser.add_argument(
        "--hard",
        type=int,
        default=100,
        help="hard molecules of each kind (default 100)",
    )
    parser.add_argument("--max-heavy", type=int, default=60)
    parser.add_argument("--seed", type=int, default=20261123, help="seed of the sample")
    parser.add_argument("--embed-seed", type=int, default=42)
    parser.add_argument(
        "--smiles-dialect",
        default="rdkit",
        help="how zchem reads the input (default rdkit, so that both toolkits embed the same molecule)",
    )
    parser.add_argument("--uff-tol", type=float, default=1e-3)
    parser.add_argument("--determinism", type=int, default=300)
    parser.add_argument("--zchem", type=Path, default=Path("zig-out/bin/zchem"))
    parser.add_argument("--out", type=Path, default=Path("work/embed"))
    parser.add_argument("--brief", action="store_true", help="print the counts only")
    args = parser.parse_args()

    RDLogger.DisableLog("rdApp.*")
    args.out.mkdir(parents=True, exist_ok=True)
    zchem = str(args.zchem)

    chosen = choose(args.smiles, args.sample, args.hard, args.max_heavy, args.seed)
    (args.out / "sample.smi").write_text("".join(f"{s}\t{i}\t{n}\t{k}\n" for i, (s, n, k) in enumerate(chosen)))
    smiles_input = "".join(f"{s}\t{i}\n" for i, (s, _, _) in enumerate(chosen))
    counts: dict[str, object] = {"molecules": len(chosen)}

    # RDKit: embed, energy at the coordinates of the block, optimize.
    inputs: list[Chem.Mol] = []
    templates: list[Chem.Mol] = []
    rdkit_blocks: dict[int, str] = {}
    rdkit_energy: dict[int, float] = {}
    rdkit_reread: list[str] = []
    rdkit_optimized: dict[int, Chem.Mol] = {}
    rdkit_seconds = 0.0
    untyped: set[int] = set()
    for i, (smi, _, _) in enumerate(chosen):
        mol = Chem.MolFromSmiles(smi)
        inputs.append(mol)
        mh = Chem.AddHs(mol)
        templates.append(Chem.Mol(mh))
        if not ffh.UFFHasAllMoleculeParams(mh):
            untyped.add(i)
        start = time.perf_counter()
        params = AllChem.ETKDGv3()
        params.randomSeed = args.embed_seed
        ok = AllChem.EmbedMolecule(mh, params) == 0
        rdkit_seconds += time.perf_counter() - start
        if not ok:
            continue
        mh.SetProp("_Name", str(i))
        block = Chem.MolToMolBlock(mh)
        back = Chem.MolFromMolBlock(block, removeHs=False)
        if back is None:
            continue
        rdkit_blocks[i] = block
        mh.GetConformer().SetPositions(back.GetConformer().GetPositions())
        energy = uff_energy(mh)
        if energy is not None:
            rdkit_energy[i] = energy
            again = uff_energy(back)
            if again is None or abs(again - energy) > args.uff_tol * max(1.0, abs(energy) / 1000.0):
                rdkit_reread.append(f"{i}\t{energy:.4f}\t{'' if again is None else f'{again:.4f}'}\t{smi}")
        start = time.perf_counter()
        try:
            AllChem.UFFOptimizeMolecule(mh, maxIters=1000)
            rdkit_optimized[i] = mh
        except Exception:  # noqa: BLE001
            pass
        rdkit_seconds += time.perf_counter() - start
    (args.out / "rdkit.sdf").write_text("".join(b + "$$$$\n" for b in rdkit_blocks.values()))

    # UFF parity.
    res = run([zchem, "uff", str(args.out / "rdkit.sdf")])
    rows = res.stdout.splitlines()[1:]
    uff_fail: list[str] = []
    uff_diff: list[str] = []
    diff_untyped = 0
    if len(rows) != len(rdkit_blocks):
        print(
            f"zchem uff wrote {len(rows)} rows for {len(rdkit_blocks)} records\n{res.stderr[-2000:]}",
            file=sys.stderr,
        )
        return 1
    for i, row in zip(rdkit_blocks, rows):
        f = row.split("\t")
        if i not in rdkit_energy:
            continue
        if not f[0]:
            uff_fail.append(f"{i}\t{chosen[i][0]}")
            continue
        ref = rdkit_energy[i]
        got = float(f[0])
        if abs(got - ref) > args.uff_tol * max(1.0, abs(ref) / 1000.0):
            uff_diff.append(f"{i}\t{ref:.4f}\t{got:.4f}\t{chosen[i][0]}\t{f[6]}")
            diff_untyped += i in untyped
    write_rows(args.out / "uff_fail.tsv", "number\tsmiles", uff_fail)
    write_rows(args.out / "uff_diff.tsv", "number\trdkit\tzchem\tsmiles\tzchem_types", uff_diff)
    write_rows(
        args.out / "rdkit_reread.tsv",
        "number\tfrom_smiles\tfrom_block\tsmiles",
        rdkit_reread,
    )
    counts["uff_compared"] = len(rdkit_energy)
    counts["uff_fail"] = len(uff_fail)
    counts["uff_diff"] = len(uff_diff)
    counts["  ..untyped"] = diff_untyped
    counts["rdkit_reread"] = len(rdkit_reread)

    # Embedding.
    (args.out / "input.smi").write_text(smiles_input)
    start = time.perf_counter()
    dialect = ["--smiles-dialect", args.smiles_dialect]
    res = run([zchem, "embed", *dialect, "--seed", str(args.embed_seed), str(args.out / "input.smi")])
    zchem_seconds = time.perf_counter() - start
    (args.out / "zchem.sdf").write_text(res.stdout)
    (args.out / "zchem.log").write_text(res.stderr)
    zchem_blocks = read_sdf(res.stdout)
    unoptimized = sum(1 for ln in res.stderr.splitlines() if "not optimized" in ln)
    only_rdkit = [i for i in rdkit_blocks if i not in zchem_blocks]
    only_zchem = [i for i in zchem_blocks if i not in rdkit_blocks]
    write_rows(
        args.out / "only_rdkit.tsv",
        "number\tkind\tsmiles",
        [f"{i}\t{chosen[i][2]}\t{chosen[i][0]}" for i in only_rdkit],
    )
    write_rows(
        args.out / "only_zchem.tsv",
        "number\tkind\tsmiles",
        [f"{i}\t{chosen[i][2]}\t{chosen[i][0]}" for i in only_zchem],
    )
    counts["rdkit_embedded"] = len(rdkit_blocks)
    counts["zchem_embedded"] = len(zchem_blocks)
    counts["only_rdkit"] = len(only_rdkit)
    counts["only_zchem"] = len(only_zchem)
    counts["unoptimized"] = unoptimized
    counts["rdkit_seconds"] = f"{rdkit_seconds:.1f}"
    counts["zchem_seconds"] = f"{zchem_seconds:.1f}"

    # Stereo.
    canon = run([zchem, "canon", *dialect], smiles_input).stdout.splitlines()
    back = run([zchem, "convert", "--in", "sdf", "--out", "smi"], res.stdout).stdout.splitlines()
    zchem_canon = {int(f[1]): f[0] for f in (ln.split("\t") for ln in canon) if len(f) > 1 and f[0]}
    zchem_back = {int(f[1]): f[0] for f in (ln.split("\t") for ln in back) if len(f) > 1 and f[1].isdigit()}
    stereo_rdkit: list[str] = []
    stereo_zchem: list[str] = []
    zchem_open = 0
    zchem_nitrogen = 0
    nitrogen: list[tuple[int, str, str]] = []
    graph = 0
    for i, block in zchem_blocks.items():
        ref = inputs[i]
        want = Chem.MolToSmiles(ref)
        got, got_inchi = masked_smiles(ref, block)
        if got != want and got_inchi != Chem.MolToInchi(ref):
            flat = got is None or Chem.MolToSmiles(Chem.MolFromSmiles(got), isomericSmiles=False) != Chem.MolToSmiles(
                ref, isomericSmiles=False
            )
            graph += flat
            stereo_rdkit.append(f"{i}\t{chosen[i][2]}\t{want}\t{got}")
        if i not in zchem_canon:
            continue
        z_want = zchem_canon[i]
        z_got = zchem_back.get(i, "")
        if z_got == z_want:
            continue
        want_marks = stereo_marks(z_want)
        got_marks = stereo_marks(z_got)
        if z_got and want_marks[0] <= got_marks[0] and want_marks[1] <= got_marks[1] and want_marks != got_marks:
            zchem_open += 1
            continue
        if "[N@" in z_want:
            nitrogen.append((i, z_want, z_got))
            continue
        stereo_zchem.append(f"{i}\t{chosen[i][2]}\t{z_want}\t{z_got}")
    # Three-coordinate nitrogen centres are not read from 3D coordinates:
    # compare without them.
    if nitrogen:
        stripped = "".join(re.sub(r"\[N@+", "[N", want) + f"\t{i}\n" for i, want, _ in nitrogen)
        again = run([zchem, "canon"], stripped).stdout.splitlines()
        recanon = {int(f[1]): f[0] for f in (ln.split("\t") for ln in again) if len(f) > 1}
        for i, want, got in nitrogen:
            if recanon.get(i) == got:
                zchem_nitrogen += 1
            else:
                stereo_zchem.append(f"{i}\t{chosen[i][2]}\t{want}\t{got}")
    write_rows(args.out / "stereo_rdkit.tsv", "number\tkind\tinput\tfrom_block", stereo_rdkit)
    write_rows(args.out / "stereo_zchem.tsv", "number\tkind\tinput\tfrom_block", stereo_zchem)
    counts["stereo_rdkit"] = len(stereo_rdkit)
    counts["stereo_zchem"] = len(stereo_zchem)
    counts["zchem_open"] = zchem_open
    counts["zchem_nitrogen"] = zchem_nitrogen
    counts["  ..graph"] = graph

    # Geometry.
    de: list[float] = []
    gain: list[float] = []
    quality: list[str] = []
    bad = {"zb": 0, "rb": 0, "za": 0, "ra": 0, "zc": 0, "rc": 0}
    mean = {"zb": [], "rb": [], "za": [], "ra": []}
    geometry_untyped = 0
    for i, block in zchem_blocks.items():
        if i not in rdkit_optimized:
            continue
        if i in untyped:
            geometry_untyped += 1
            continue
        zmol = with_positions(templates[i], block)
        if zmol is None:
            continue
        ez = uff_energy(zmol)
        er = uff_energy(rdkit_optimized[i])
        if ez is None or er is None:
            continue
        heavy = inputs[i].GetNumHeavyAtoms()
        zg = geometry(zmol)
        rg = geometry(rdkit_optimized[i])
        relaxed = Chem.Mol(zmol)
        try:
            AllChem.UFFOptimizeMolecule(relaxed, maxIters=1000)
            e_relaxed = uff_energy(relaxed)
        except Exception:  # noqa: BLE001
            e_relaxed = None
        d = (ez - er) / heavy
        de.append(d)
        g = (ez - e_relaxed) / heavy if e_relaxed is not None else 0.0
        gain.append(g)
        bad["zb"] += zg[0] > 0.1
        bad["rb"] += rg[0] > 0.1
        bad["za"] += zg[2] > 20.0
        bad["ra"] += rg[2] > 20.0
        bad["zc"] += zg[4] < 1.5
        bad["rc"] += rg[4] < 1.5
        mean["zb"].append(zg[1])
        mean["rb"].append(rg[1])
        mean["za"].append(zg[3])
        mean["ra"].append(rg[3])
        quality.append(
            f"{i}\t{chosen[i][2]}\t{heavy}\t{ez:.3f}\t{er:.3f}\t{d:.4f}\t{g:.4f}\t"
            f"{zg[0]:.3f}\t{rg[0]:.3f}\t{zg[2]:.1f}\t{rg[2]:.1f}\t{zg[4]:.2f}\t{rg[4]:.2f}\t{chosen[i][0]}"
        )
    write_rows(
        args.out / "geometry.tsv",
        "number\tkind\theavy\te_zchem\te_rdkit\tde_per_heavy\trelax_gain\tz_bond\tr_bond\tz_angle\tr_angle\tz_contact\tr_contact\tsmiles",
        quality,
    )
    counts["geometry_compared"] = len(de)
    counts["geometry_untyped"] = geometry_untyped
    if de:
        q = np.percentile(de, [5, 25, 50, 75, 95, 99])
        counts["de_quantiles"] = " ".join(f"{v:.3f}" for v in q)
        counts["de_above_1"] = int(sum(v > 1.0 for v in de))
        counts["de_below_1"] = int(sum(v < -1.0 for v in de))
        counts["relax_gain"] = f"{np.median(gain):.4f} {np.percentile(gain, 99):.4f}"
        counts["bond_dev"] = f"{bad['zb']} / {bad['rb']}  mean {np.mean(mean['zb']):.4f} / {np.mean(mean['rb']):.4f}"
        counts["angle_dev"] = f"{bad['za']} / {bad['ra']}  mean {np.mean(mean['za']):.2f} / {np.mean(mean['ra']):.2f}"
        counts["contact"] = f"{bad['zc']} / {bad['rc']}"

    # Determinism.
    head = "".join(f"{s}\t{i}\n" for i, (s, _, _) in enumerate(chosen[: args.determinism]))
    first = run([zchem, "embed", *dialect, "--seed", str(args.embed_seed)], head).stdout
    second = run([zchem, "embed", *dialect, "--seed", str(args.embed_seed)], head).stdout
    counts["nondeterministic"] = int(first != second or not first)

    for key, value in counts.items():
        print(f"{key:18s} {value}")
    if not args.brief:
        for name in ("uff_diff", "only_rdkit", "stereo_rdkit", "stereo_zchem"):
            lines = (args.out / f"{name}.tsv").read_text().splitlines()[1:6]
            if lines:
                print(f"\n{name} (first {len(lines)}):")
                for ln in lines:
                    print("  " + ln[:200])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
