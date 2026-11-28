#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit"]
# ///
"""Test of zchem's USR, shape comparison, molecule transforms and scaffold
networks against RDKit.

The molecules are a random sample of the input file restricted to ordinary
organic molecules: elements H, B, C, N, O, F, Si, P, S, Cl, Br and I, one
fragment, at most `--max-heavy` heavy atoms.

3D checks. RDKit embeds two conformers of every molecule (ETKDGv3, fixed
seed, hydrogens as atoms) and writes them to `a.sdf` and `b.sdf`; `c.sdf`
holds conformer a of the next molecule, for pairs of different molecules.
RDKit computes its values on the molecules read back from those files, so
both toolkits see the same rounded coordinates. A value differs when it is
off by more than `--tol` absolute and relative.

  usr, usrcat         `GetUSR` and `GetUSRCAT` of conformer a (`zchem usr`)
  usr_score           `GetUSRScore` of a against b, for USR and USRCAT
                      (`zchem usrscore`)
  tanimoto_conf       `ShapeTanimotoDist(a, b)`, two conformers of one
                      molecule, as placed (`zchem shape`)
  tanimoto_mols       the same for conformer a against the next molecule's
  tversky, protrude   `ShapeTverskyIndex` (alpha 0.7, beta 0.3) and
                      `ShapeProtrudeDist` of a against b
  shape_options       Tanimoto, Tversky and protrusion with another grid:
                      spacing 0.4, four bits, vdwScale 1.0, stepSize 0.3,
                      maxLayers 2, hydrogens included, no reordering
  canonicalize        `CanonicalizeConformer` (hydrogens ignored, and with
                      `--with-hs`) against `zchem orient`: coordinates within
                      `--tol` (the SD files carry four decimals)
  set_length, set_angle, set_dihedral
                      `SetBondLength`, `SetAngleDeg`, `SetDihedralDeg` on a
                      random chain of the first `--setters` molecules against
                      `zchem setgeom`

Scaffold networks. For `--network-sets` sets of five molecules of the sample
and a rotation of parameter sets (the defaults, the BRICS parameters,
generic bond scaffolds, no pruning, attachments only, all fragments kept)
`CreateScaffoldNetwork` and `zchem network` are compared on the node SMILES
(re-canonicalized by RDKit), their counts and molCounts, and the edges
(begin SMILES, end SMILES, type). RDKit 2026.09.2's `MurckoDecompose` raises
("bad any cast"), which breaks every network that prunes; when that
happens the RDKit side runs in a child process with RDKit 2025.9.1, as
`compare_scaffold.py` does.
`network_cage` counts the sets whose nodes differ only by the marks on the
bridgeheads of an achiral cage, which RDKit keeps and zchem drops ("Cage
bridgeheads" in docs/rdkit-differences.md); they are not compared further.

Rows behind each count are written to `--out`, one TSV file per check.

Usage:
    uv run scripts/compare_shape.py FILE.smi [--sample N] [--zchem PATH]
                                    [--out DIR] [--sections LIST] [--brief]
"""

from __future__ import annotations

import argparse
import json
import math
import random
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, rdMolDescriptors, rdMolTransforms, rdShapeHelpers

from compare_rdkit import cage_variants

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
FALLBACK_RDKIT = "rdkit==2025.9.1"

BITS = {
    1: DataStructs.DiscreteValueType.ONEBITVALUE,
    2: DataStructs.DiscreteValueType.TWOBITVALUE,
    4: DataStructs.DiscreteValueType.FOURBITVALUE,
    8: DataStructs.DiscreteValueType.EIGHTBITVALUE,
    16: DataStructs.DiscreteValueType.SIXTEENBITVALUE,
}

# (name, parameters) of the scaffold network checks. Keys are
# ScaffoldNetworkParams attributes, plus "brics" for getBRICSNetworkParams().
NETWORK_PARAMS = [
    ("default", {}),
    ("brics", {"brics": True}),
    ("generic_bonds", {"includeGenericBondScaffolds": True}),
    ("no_prune", {"pruneBeforeFragmenting": False}),
    ("with_attachments_only", {"includeScaffoldsWithoutAttachments": False}),
    ("without_attachments_only", {"includeScaffoldsWithAttachments": False}),
    ("all_fragments", {"keepOnlyFirstFragment": False}),
    ("no_flatten", {"flattenChirality": False, "flattenIsotopes": False}),
]

# zchem command-line options for the parameter sets above.
NETWORK_FLAGS = {
    "brics": ["--brics"],
    "includeGenericBondScaffolds": ["--generic-bonds"],
    "pruneBeforeFragmenting": ["--no-prune"],
    "includeScaffoldsWithoutAttachments": ["--no-without-attachments"],
    "includeScaffoldsWithAttachments": ["--no-with-attachments"],
    "keepOnlyFirstFragment": ["--all-fragments"],
    "flattenChirality": ["--keep-chirality"],
    "flattenIsotopes": ["--keep-isotopes"],
}


def choose(path: Path, sample: int, max_heavy: int, seed: int) -> list[str]:
    lines = [ln.split() for ln in path.read_text().splitlines() if ln.strip()]
    random.Random(seed).shuffle(lines)
    chosen: list[str] = []
    for f in lines:
        if len(chosen) >= sample:
            break
        if "." in f[0]:
            continue
        mol = Chem.MolFromSmiles(f[0])
        if mol is None:
            continue
        heavy = mol.GetNumHeavyAtoms()
        if heavy < 4 or heavy > max_heavy:
            continue
        if any(a.GetAtomicNum() not in ORGANIC for a in mol.GetAtoms()):
            continue
        if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
            continue
        chosen.append(f[0])
    return chosen


def single(mol: Chem.Mol, cid: int) -> Chem.Mol:
    out = Chem.Mol(mol)
    conf = Chem.Conformer(mol.GetConformer(cid))
    out.RemoveAllConformers()
    out.AddConformer(conf, assignId=True)
    return out


def close(a: float, b: float, tol: float) -> bool:
    return abs(a - b) <= tol or abs(a - b) <= tol * max(abs(a), abs(b))


def run_zchem(zchem: str, args: list[str], stdin: str | None = None) -> str:
    res = subprocess.run([zchem, *args], check=False, capture_output=True, text=True, input=stdin)
    if res.returncode not in (0, 2):
        sys.exit(f"zchem {' '.join(args)} failed: {res.stderr}")
    return res.stdout


def table(text: str) -> list[list[str]]:
    return [ln.split("\t") for ln in text.splitlines()]


def records(text: str) -> list[str]:
    return [r for r in text.split("$$$$\n") if r.strip()]


class Report:
    def __init__(self) -> None:
        self.counts: dict[str, int] = {}
        self.rows: dict[str, list[str]] = {}

    def touch(self, name: str) -> None:
        self.counts.setdefault(name, 0)

    def add(self, name: str, row: str) -> None:
        self.counts[name] = self.counts.get(name, 0) + 1
        self.rows.setdefault(name, []).append(row)


# ---------------------------------------------------------------------------
# 3D


def make_conformers(smiles: list[str], out: Path):
    """Writes a.sdf, b.sdf and c.sdf; returns the ids of the molecules that
    embedded and the blocks."""
    blocks_a: list[str] = []
    blocks_b: list[str] = []
    ids: list[int] = []
    for i, smi in enumerate(smiles):
        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        params = AllChem.ETKDGv3()
        params.randomSeed = 2000 + i
        cids = list(AllChem.EmbedMultipleConfs(mol, 2, params))
        if len(cids) < 2:
            continue
        mol.SetProp("_Name", str(i))
        blocks_a.append(Chem.MolToMolBlock(single(mol, cids[0])))
        blocks_b.append(Chem.MolToMolBlock(single(mol, cids[1])))
        ids.append(i)
    blocks_c = blocks_a[1:] + blocks_a[:1]
    for name, blocks in (("a", blocks_a), ("b", blocks_b), ("c", blocks_c)):
        (out / f"{name}.sdf").write_text("".join(b + "$$$$\n" for b in blocks))
    return ids, blocks_a, blocks_b, blocks_c


def read(block: str) -> Chem.Mol:
    return Chem.MolFromMolBlock(block, removeHs=False)


def compare_columns(
    rep: Report,
    name: str,
    ids: list[int],
    smiles: list[str],
    rd_rows: list[list[float]],
    z_rows: list[list[str]],
    tol: float,
    skew: bool = False,
    quirk=None,
) -> None:
    """Compares row by row. With `skew`, entries 2 mod 3 are USR skewness
    values (the cube root of a third moment over the cube of the standard
    deviation): when the standard deviation before it is below 0.01 the
    value is rounding noise amplified (RDKit is built with fused
    multiply-add), and the difference is counted apart."""
    rep.touch(name)
    rep.touch(name + "_ill_conditioned")
    rep.touch(name + "_hypervalent_s")
    for j, i in enumerate(ids):
        z = z_rows[j] if j < len(z_rows) else []
        rd = rd_rows[j]
        bad = []
        for k, rv in enumerate(rd):
            cell = z[k] if k < len(z) else ""
            if cell == "" or not close(float(cell), rv, tol):
                if skew and k % 3 == 2 and abs(rd[k - 1]) < 0.01 and cell != "":
                    rep.counts[name + "_ill_conditioned"] += 1
                    continue
                bad.append(f"{k}:{rv:.6f}>{cell}")
        if bad and quirk is not None and quirk(smiles[i]):
            rep.counts[name + "_hypervalent_s"] += 1
        elif bad:
            rep.add(name, f"{i}\t{smiles[i]}\t{' '.join(bad[:6])}")


def hypervalent_s(smi: str) -> bool:
    """A sulfur with four single-bonded neighbours and a lone pair. RDKit
    sets hybridization while sanitizing a Mol block, when the chiral tag
    the 3D geometry gave the atom is still there, and calls such a sulfur
    SP3 (so `S^3` matches); zchem reads it from the cleaned-up molecule,
    where it is SP3D."""
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    return any(a.GetAtomicNum() == 16 and a.GetDegree() == 4 and a.GetTotalValence() == 4 for a in m.GetAtoms())


def shape_checks(rep, zchem, out, ids, smiles, blocks, tol):
    block_a, block_b, block_c = blocks
    ma = [read(b) for b in block_a]
    mb = [read(b) for b in block_b]
    mc = [read(b) for b in block_c]
    paths = {k: str(out / f"{k}.sdf") for k in "abc"}

    # USR and USRCAT.
    rd_usr = [list(rdMolDescriptors.GetUSR(m)) for m in ma]
    rd_cat = [list(rdMolDescriptors.GetUSRCAT(m)) for m in ma]
    z_usr = table(run_zchem(zchem, ["usr", paths["a"]]))
    z_cat = table(run_zchem(zchem, ["usr", "--cat", paths["a"]]))
    compare_columns(rep, "usr", ids, smiles, rd_usr, z_usr, tol, skew=True)
    compare_columns(rep, "usrcat", ids, smiles, rd_cat, z_cat, tol, skew=True, quirk=hypervalent_s)

    # USR scores of a against b.
    for kind, flag in (("usr", []), ("usrcat", ["--cat"])):
        tab_a = out / f"{kind}_a.tsv"
        tab_b = out / f"{kind}_b.tsv"
        tab_a.write_text(run_zchem(zchem, ["usr", *flag, paths["a"]]))
        tab_b.write_text(run_zchem(zchem, ["usr", *flag, paths["b"]]))
        fn = rdMolDescriptors.GetUSR if kind == "usr" else rdMolDescriptors.GetUSRCAT
        rd = [[rdMolDescriptors.GetUSRScore(fn(x), fn(y))] for x, y in zip(ma, mb)]
        z = table(run_zchem(zchem, ["usrscore", str(tab_a), str(tab_b)]))
        compare_columns(rep, f"{kind}_score", ids, smiles, rd, z, tol, quirk=hypervalent_s)

    # Shape distances.
    def z_shape(first, second, extra):
        return table(run_zchem(zchem, ["shape", *extra, paths[first], paths[second]]))

    rd_tc = [[rdShapeHelpers.ShapeTanimotoDist(x, y)] for x, y in zip(ma, mb)]
    compare_columns(rep, "tanimoto_conf", ids, smiles, rd_tc, z_shape("a", "b", []), tol)
    rd_tm = [[rdShapeHelpers.ShapeTanimotoDist(x, y)] for x, y in zip(ma, mc)]
    compare_columns(rep, "tanimoto_mols", ids, smiles, rd_tm, z_shape("a", "c", []), tol)
    rd_tv = [[rdShapeHelpers.ShapeTverskyIndex(x, y, 0.7, 0.3)] for x, y in zip(ma, mb)]
    z_tv = z_shape("a", "b", ["--metric", "tversky", "--alpha", "0.7", "--beta", "0.3"])
    compare_columns(rep, "tversky", ids, smiles, rd_tv, z_tv, tol)
    rd_pr = [[rdShapeHelpers.ShapeProtrudeDist(x, y)] for x, y in zip(ma, mc)]
    z_pr = z_shape("a", "c", ["--metric", "protrude"])
    compare_columns(rep, "protrude", ids, smiles, rd_pr, z_pr, tol)

    kw = {
        "gridSpacing": 0.4,
        "bitsPerPoint": BITS[4],
        "vdwScale": 1.0,
        "stepSize": 0.3,
        "maxLayers": 2,
        "ignoreHs": False,
    }
    zopt = [
        "--spacing", "0.4", "--bits", "4", "--vdw-scale", "1.0", "--step", "0.3",
        "--max-layers", "2", "--with-hs",
    ]  # fmt: skip
    rd = [[rdShapeHelpers.ShapeTanimotoDist(x, y, **kw)] for x, y in zip(ma, mb)]
    compare_columns(rep, "shape_options_tanimoto", ids, smiles, rd, z_shape("a", "b", zopt), tol)
    rd = [[rdShapeHelpers.ShapeTverskyIndex(x, y, 0.5, 0.5, **kw)] for x, y in zip(ma, mc)]
    z = z_shape("a", "c", [*zopt, "--metric", "tversky", "--alpha", "0.5", "--beta", "0.5"])
    compare_columns(rep, "shape_options_tversky", ids, smiles, rd, z, tol)
    rd = [[rdShapeHelpers.ShapeProtrudeDist(x, y, allowReordering=False, **kw)] for x, y in zip(ma, mc)]
    z = z_shape("a", "c", [*zopt, "--metric", "protrude", "--no-reorder"])
    compare_columns(rep, "shape_options_protrude", ids, smiles, rd, z, tol)


def coord_dev(zblock: str | None, rmol: Chem.Mol) -> float | None:
    """Largest coordinate difference, None when the layouts differ."""
    if zblock is None:
        return None
    zm = Chem.MolFromMolBlock(zblock, removeHs=False, sanitize=False)
    if zm is None or zm.GetNumAtoms() != rmol.GetNumAtoms():
        return None
    zc = zm.GetConformer()
    rc = rmol.GetConformer()
    return max(
        max(abs(zc.GetAtomPosition(k)[d] - rc.GetAtomPosition(k)[d]) for d in range(3))
        for k in range(rmol.GetNumAtoms())
    )


def transform_checks(rep, zchem, out, ids, smiles, blocks_a, tol, n_setters, seed):
    rng = random.Random(seed)
    # CanonicalizeConformer, hydrogens ignored and counted.
    for name, flag, ignore in (
        ("canonicalize", [], True),
        ("canonicalize_hs", ["--with-hs"], False),
    ):
        rep.touch(name)
        z = records(run_zchem(zchem, ["orient", *flag, str(out / "a.sdf")]))
        worst = 0.0
        for j, i in enumerate(ids):
            m = read(blocks_a[j])
            rdMolTransforms.CanonicalizeConformer(m.GetConformer(), ignoreHs=ignore)
            dev = coord_dev(z[j] if j < len(z) else None, m)
            if dev is None or dev > max(tol, 1.5e-4):
                rep.add(name, f"{i}\t{smiles[i]}\t{dev}")
            else:
                worst = max(worst, dev)
        rep.counts[name + "_max_dev"] = worst  # informational

    # Setters on single-record files.
    order = list(range(len(ids)))
    rng.shuffle(order)
    for name in ("set_length", "set_angle", "set_dihedral"):
        rep.touch(name)
    done = {"set_length": 0, "set_angle": 0, "set_dihedral": 0}
    for j in order:
        if all(v >= n_setters for v in done.values()):
            break
        i = ids[j]
        m = read(blocks_a[j])
        ring = m.GetRingInfo()
        bonds = [
            b
            for b in m.GetBonds()
            if not ring.NumBondRings(b.GetIdx()) and b.GetBeginAtom().GetDegree() > 1 and b.GetEndAtom().GetDegree() > 1
        ]
        if not bonds:
            continue
        b = rng.choice(bonds)
        a1, a2 = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if rng.random() < 0.5:
            a1, a2 = a2, a1
        n1 = rng.choice([n.GetIdx() for n in m.GetAtomWithIdx(a1).GetNeighbors() if n.GetIdx() != a2])
        n2 = rng.choice([n.GetIdx() for n in m.GetAtomWithIdx(a2).GetNeighbors() if n.GetIdx() != a1])
        single_path = out / "one.sdf"
        single_path.write_text(blocks_a[j] + "$$$$\n")
        cases = {
            "set_length": (
                ["--length", str(a1), str(a2), "1.7"],
                lambda c, a1=a1, a2=a2: rdMolTransforms.SetBondLength(c, a1, a2, 1.7),
            ),
            "set_angle": (
                ["--angle", str(n1), str(a1), str(a2), "117.5"],
                lambda c, n1=n1, a1=a1, a2=a2: rdMolTransforms.SetAngleDeg(c, n1, a1, a2, 117.5),
            ),
            "set_dihedral": (
                ["--dihedral", str(n1), str(a1), str(a2), str(n2), "-73.0"],
                lambda c, n1=n1, a1=a1, a2=a2, n2=n2: rdMolTransforms.SetDihedralDeg(c, n1, a1, a2, n2, -73.0),
            ),
        }
        for name, (zargs, setter) in cases.items():
            if done[name] >= n_setters:
                continue
            done[name] += 1
            rm = read(blocks_a[j])
            try:
                setter(rm.GetConformer())
            except ValueError:
                continue
            z = records(run_zchem(zchem, ["setgeom", *zargs, str(single_path)]))
            dev = coord_dev(z[0] if z else None, rm)
            if dev is None or dev > max(tol, 1.5e-4):
                rep.add(name, f"{i}\t{smiles[i]}\t{' '.join(zargs)}\t{dev}")
    for name in done:
        rep.counts[name + "_checked"] = done[name]


# ---------------------------------------------------------------------------
# Scaffold networks


def rd_network(smiles: list[str], params: dict) -> dict:
    """RDKit's scaffold network of the molecules, as plain data; error text
    when RDKit raises."""
    from rdkit.Chem.Scaffolds import rdScaffoldNetwork as sn

    if params.get("brics"):
        p = sn.BRICSScaffoldParams()
    else:
        p = sn.ScaffoldNetworkParams()
    for k, v in params.items():
        if k != "brics":
            setattr(p, k, v)
    mols = [Chem.MolFromSmiles(s) for s in smiles]
    try:
        net = sn.CreateScaffoldNetwork(mols, p)
    except Exception as e:  # noqa: BLE001
        return {"error": str(e)}
    return {
        "nodes": list(net.nodes),
        "counts": list(net.counts),
        "molCounts": list(net.molCounts),
        "edges": [(e.beginIdx, e.endIdx, str(e.type).split(".")[-1]) for e in net.edges],
    }


def network_helper(inp: Path, out: Path) -> None:
    jobs = json.loads(inp.read_text())
    out.write_text(json.dumps([rd_network(j["smiles"], j["params"]) for j in jobs]))


def rd_networks(jobs: list[dict]) -> list[dict]:
    probe = rd_network(["c1ccccc1C"], {})
    if "error" not in probe:
        return [rd_network(j["smiles"], j["params"]) for j in jobs]
    print(
        f"note: scaffold networks fail in this RDKit; using {FALLBACK_RDKIT}",
        file=sys.stderr,
    )
    with tempfile.TemporaryDirectory() as tmp:
        inp, out = Path(tmp) / "in.json", Path(tmp) / "out.json"
        inp.write_text(json.dumps(jobs))
        subprocess.run(
            ["uv", "run", "--no-project", "--with", FALLBACK_RDKIT, "python",
             __file__, "--network-helper", str(inp), str(out)],
            check=True,
        )  # fmt: skip
        return json.loads(out.read_text())


def canon(smi: str) -> str:
    mol = Chem.MolFromSmiles(smi)
    return "ERR:" + smi if mol is None else Chem.MolToSmiles(mol)


def parse_zchem_network(text: str):
    nodes, edges = [], []
    for ln in text.splitlines():
        f = ln.split("\t")
        if f[0] == "node":
            nodes.append((f[2], int(f[3]), int(f[4])))
        elif f[0] == "edge":
            edges.append((int(f[1]), int(f[2]), f[3]))
    return nodes, edges


def network_checks(rep, zchem, out, smiles, n_sets, seed):
    rng = random.Random(seed)
    jobs = []
    for s in range(n_sets):
        name, params = NETWORK_PARAMS[s % len(NETWORK_PARAMS)]
        jobs.append({"smiles": rng.sample(smiles, 5), "params": params, "kind": name})
    rd = rd_networks(jobs)
    for name in (
        "network_nodes",
        "network_counts",
        "network_molcounts",
        "network_edges",
        "network_failed",
        "network_rdkit_error",
        "network_rdkit_two_spellings",
        "network_cage",
    ):
        rep.touch(name)
    totals = {"nodes": 0, "edges": 0}
    for n, (job, ref) in enumerate(zip(jobs, rd)):
        label = f"{n}\t{job['kind']}\t{' '.join(job['smiles'])}"
        if "error" in ref:
            rep.add("network_rdkit_error", f"{label}\t{ref['error']}")
            continue
        # Every entry of NETWORK_PARAMS is a value other than the default.
        flags = [f for k in job["params"] for f in NETWORK_FLAGS[k]]
        text = run_zchem(
            zchem,
            ["network", "--smiles-dialect", "rdkit", *flags],
            stdin="".join(f"{s}\n" for s in job["smiles"]),
        )
        z_nodes, z_edges = parse_zchem_network(text)
        if not z_nodes:
            rep.add("network_failed", label)
            continue
        r_nodes = [canon(s) for s in ref["nodes"]]
        z_names = [canon(s) for s, _, _ in z_nodes]
        totals["nodes"] += len(r_nodes)
        totals["edges"] += len(ref["edges"])
        if sorted(r_nodes) != sorted(z_names):
            only_r = sorted(set(r_nodes) - set(z_names))
            only_z = sorted(set(z_names) - set(r_nodes))
            if not only_r and not only_z:
                # The same molecules, but RDKit holds one of them under two
                # spellings (its canonical SMILES of an all-dummy molecule
                # with single bonds can depend on how it was made).
                rep.counts["network_rdkit_two_spellings"] += 1
                continue
            # RDKit's nodes without the marks on the bridgeheads of an
            # achiral cage, which zchem drops ("Cage bridgeheads" in
            # docs/rdkit-differences.md).
            forms = {
                r: {canon(Chem.MolToSmiles(v)) for v in cage_variants(Chem.MolFromSmiles(r))}
                for r in only_r
                if Chem.MolFromSmiles(r) is not None
            }
            if all(forms.get(r, set()) & set(z_names) for r in only_r) and set(only_z) <= set().union(*forms.values()):
                rep.add("network_cage", f"{label}\trdkit_only={only_r[:3]}\tzchem_only={only_z[:3]}")
                continue
            rep.add(
                "network_nodes",
                f"{label}\trdkit_only={only_r[:3]}\tzchem_only={only_z[:3]}",
            )
            continue
        rc = sorted(zip(r_nodes, ref["counts"]))
        zc = sorted((z_names[k], z_nodes[k][1]) for k in range(len(z_nodes)))
        if rc != zc:
            rep.add(
                "network_counts",
                f"{label}\t{[x for x in rc if x not in zc][:3]}\t{[x for x in zc if x not in rc][:3]}",
            )
        mol_counts = ref["molCounts"] + [0] * (len(r_nodes) - len(ref["molCounts"]))
        rm = sorted(zip(r_nodes, mol_counts))
        zm = sorted((z_names[k], z_nodes[k][2]) for k in range(len(z_nodes)))
        if rm != zm:
            rep.add(
                "network_molcounts",
                f"{label}\t{[x for x in rm if x not in zm][:3]}\t{[x for x in zm if x not in rm][:3]}",
            )
        re_ = sorted((r_nodes[b], r_nodes[e], t) for b, e, t in ref["edges"])
        ze = sorted((z_names[b], z_names[e], t) for b, e, t in z_edges)
        if re_ != ze:
            rep.add(
                "network_edges",
                f"{label}\t{[x for x in re_ if x not in ze][:2]}\t{[x for x in ze if x not in re_][:2]}",
            )
    rep.counts["network_sets"] = n_sets
    rep.counts["network_nodes_total"] = totals["nodes"]
    rep.counts["network_edges_total"] = totals["edges"]


# ---------------------------------------------------------------------------


def main() -> None:
    if len(sys.argv) == 4 and sys.argv[1] == "--network-helper":
        network_helper(Path(sys.argv[2]), Path(sys.argv[3]))
        return
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("smiles", type=Path)
    ap.add_argument("--sample", type=int, default=1500)
    ap.add_argument("--max-heavy", type=int, default=40)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--tol", type=float, default=1e-4)
    ap.add_argument("--setters", type=int, default=300)
    ap.add_argument("--network-sets", type=int, default=400)
    ap.add_argument("--sections", default="shape,transforms,network")
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--out", type=Path, default=Path("work/compare_shape"))
    ap.add_argument("--brief", action="store_true")
    args = ap.parse_args()
    RDLogger.DisableLog("rdApp.*")
    args.out.mkdir(parents=True, exist_ok=True)
    sections = set(args.sections.split(","))

    smiles = choose(args.smiles, args.sample, args.max_heavy, args.seed)
    rep = Report()
    t0 = time.time()
    ids: list[int] = []
    blocks_a: list[str] = []
    if sections & {"shape", "transforms"}:
        ids, blocks_a, blocks_b, blocks_c = make_conformers(smiles, args.out)
        print(f"molecules {len(smiles)}  embedded {len(ids)}  ({time.time() - t0:.0f} s)")
    if "shape" in sections:
        shape_checks(
            rep,
            args.zchem,
            args.out,
            ids,
            smiles,
            (blocks_a, blocks_b, blocks_c),
            args.tol,
        )
    if "transforms" in sections:
        transform_checks(
            rep,
            args.zchem,
            args.out,
            ids,
            smiles,
            blocks_a,
            args.tol,
            args.setters,
            args.seed,
        )
    if "network" in sections:
        network_checks(rep, args.zchem, args.out, smiles, args.network_sets, args.seed)

    for name, lines in rep.rows.items():
        (args.out / f"{name}.tsv").write_text("\n".join(lines) + "\n")
    for name, value in rep.counts.items():
        print(f"{name} {value:.6f}" if isinstance(value, float) else f"{name} {value}")
    if not args.brief:
        for name, lines in rep.rows.items():
            print(f"\n{name}:")
            for ln in lines[:8]:
                print("  " + ln)
    _ = math  # silence linters


if __name__ == "__main__":
    main()
