#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["rdkit==2026.9.2", "numpy"]
# ///
"""Differential test of `zchem rxn extract` and `zchem rxn retro` against
rdchiral (github.com/connorcoley/rdchiral, read from a checkout given with
`--rdchiral`).

Test reactions (atom-mapped reaction SMILES, cached in
`OUT/reactions.smi`):

    retro    rdchiral's own templates (the cases of its test suite and its
             example extractions) run backwards with `rdchiralRun` on the
             products of rdchiral's USPTO-50k test file: the outcome, with
             the map numbers rdchiral gives, is the reactant side, leaving
             groups unmapped, as in USPTO
    forward  the named reactions of `compare_reactions.py` run with RDKit on
             the same molecules, matched atoms mapped on both sides
    variant  some of both written again: components shuffled, atoms in
             random order (RDKit's random SMILES), map numbers permuted

Part extract: `zchem rxn extract --details` against rdchiral's
`extract_from_reaction` on every reaction. `same` counts identical
templates (text, intra_only, dimer_only and the necessary reagent),
`differ` different template text, `flags` the same text with different
flags, `z_none` and `rd_none` a template from one side only, `both_none`
no template from either (with the same reason, as far as rdchiral says
one). Differences go to `OUT/extract_diff.tsv`.

Part retro: `zchem rxn retro` against `rdchiralRun` (default options:
enantiomers combined, map numbers removed). The pairs are rdchiral's test
cases (`test_rdchiral_cases.json`, also checked against their expected
outcomes) and every extracted template applied to the product of its own
reaction and to a few other molecules of the file. `same` counts identical
outcome sets (compared as RDKit canonical SMILES), `differ` the others;
details in `OUT/retro_diff.tsv`.

Part canon (no oracle): `zchem rxn canon` on every reaction and on
`--canon-variants` rewritten copies of it (molecules shuffled, atoms in
random order, map numbers permuted) must give one text per reaction, with
and without `--no-maps` (`order_dependent`, `order_dependent_nomaps`). With
`--no-maps` each side must hold RDKit's molecules (`rdkit_differ`).
`zchem rxn balance` is compared with atom and charge totals RDKit counts
(`balance_differ`).
"""

import argparse
import contextlib
import io
import json
import os
import random
import subprocess
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np  # noqa: E402
from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}


def import_rdchiral(path: Path):
    sys.path.insert(0, str(path))
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        from rdchiral import main as rd_main  # noqa: PLC0415
        from rdchiral import template_extractor as rd_extract  # noqa: PLC0415
        from rdchiral.initialization import rdchiralReactants, rdchiralReaction  # noqa: PLC0415
    return rd_main, rd_extract, rdchiralReaction, rdchiralReactants


# ---------------------------------------------------------------------------
# Test reactions


def load_products(path: Path, limit: int, max_heavy: int) -> list[str]:
    out = []
    with path.open() as handle:
        for line in handle:
            smi = line.strip()
            if not smi:
                continue
            mol = Chem.MolFromSmiles(smi)
            if mol is None or mol.GetNumAtoms() > max_heavy:
                continue
            if any(a.GetAtomicNum() not in ORGANIC for a in mol.GetAtoms()):
                continue
            out.append(smi)
            if limit and len(out) >= limit:
                break
    return out


def rdchiral_templates(root: Path) -> list[str]:
    out = []
    cases = json.loads((root / "test" / "test_rdchiral_cases.json").read_text())
    out.extend(c["smarts"] for c in cases)
    good = json.loads((root / "templates" / "example_template_extractions_good.json").read_text())
    out.extend(t["reaction_smarts"] for t in good)
    seen = set()
    unique = []
    for t in out:
        if t not in seen:
            seen.add(t)
            unique.append(t)
    return unique


def strip_maps_from(smiles: str, minimum: int) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    for a in mol.GetAtoms():
        if a.GetAtomMapNum() >= minimum:
            a.SetAtomMapNum(0)
    return Chem.MolToSmiles(mol)


def retro_reactions(rd, templates: list[str], products: list[str], per_template: int, seed: int) -> list[str]:
    rd_main, _, rdchiralReaction, rdchiralReactants = rd
    rng = random.Random(seed)
    out = []
    for sma in templates:
        try:
            rxn = rdchiralReaction(sma)
        except Exception:
            continue
        order = list(range(len(products)))
        rng.shuffle(order)
        found = 0
        for i in order[:20000]:
            try:
                reactants = rdchiralReactants(products[i])
                with contextlib.redirect_stdout(io.StringIO()):
                    outcomes, mapped = rd_main.rdchiralRun(rxn, reactants, return_mapped=True)
            except Exception:
                continue
            if not outcomes:
                continue
            product = Chem.MolToSmiles(reactants.reactants)
            for smi in sorted(mapped):
                left = strip_maps_from(mapped[smi][0], 900)
                if left:
                    out.append(f"{left}>>{product}")
            found += 1
            if found >= per_template:
                break
    return out


def forward_reactions(products: list[str], per_reaction: int, seed: int) -> list[str]:
    import compare_reactions as cr  # noqa: PLC0415

    class M:
        def __init__(self, smi):
            self.smiles = smi
            self.mol = Chem.MolFromSmiles(smi)

    mols = [M(s) for s in products]
    out = []
    for _, sma in cr.NAMED_REACTIONS:
        rxn = AllChem.ReactionFromSmarts(sma)
        if rxn.Validate()[1] or rxn.GetNumReactantTemplates() == 0:
            continue
        for pick in cr.choose_tuples(rxn, mols, per_reaction, seed)[:per_reaction]:
            reactants = [Chem.Mol(mols[i].mol) for i in pick]
            try:
                sets = rxn.RunReactants(reactants, 1)
            except Exception:
                continue
            if not sets:
                continue
            numbered = [Chem.Mol(m) for m in reactants]
            for m in numbered:
                for a in m.GetAtoms():
                    a.SetAtomMapNum(0)
            prods = []
            ok = True
            for p in sets[0]:
                p = Chem.Mol(p)
                try:
                    Chem.SanitizeMol(p)
                except Exception:
                    ok = False
                    break
                for a in p.GetAtoms():
                    a.SetAtomMapNum(0)
                    if a.HasProp("react_atom_idx") and a.HasProp("react_idx"):
                        num = 1 + a.GetIntProp("react_idx") * 1000 + a.GetIntProp("react_atom_idx")
                        a.SetAtomMapNum(num)
                        numbered[a.GetIntProp("react_idx")].GetAtomWithIdx(
                            a.GetIntProp("react_atom_idx")
                        ).SetAtomMapNum(num)
                prods.append(p)
            if not ok:
                continue
            left = ".".join(Chem.MolToSmiles(m) for m in numbered)
            right = ".".join(Chem.MolToSmiles(p) for p in prods)
            out.append(f"{left}>>{right}")
    return out


def variant(rxn: str, rng: random.Random) -> str | None:
    left, right = rxn.split(">>")
    maps = sorted({int(x) for x in __import__("re").findall(r":(\d+)\]", rxn)})
    new = list(range(1, len(maps) + 1))
    rng.shuffle(new)
    renumber = dict(zip(maps, new))

    def side(text: str) -> str | None:
        parts = []
        for piece in text.split("."):
            mol = Chem.MolFromSmiles(piece)
            if mol is None:
                return None
            for a in mol.GetAtoms():
                if a.GetAtomMapNum():
                    a.SetAtomMapNum(renumber[a.GetAtomMapNum()])
            parts.append(Chem.MolToSmiles(mol, doRandom=True))
        rng.shuffle(parts)
        return ".".join(parts)

    a, b = side(left), side(right)
    if a is None or b is None:
        return None
    return f"{a}>>{b}"


def build_reactions(args, rd) -> list[str]:
    cache = args.out / "reactions.smi"
    if cache.exists() and not args.regenerate:
        return [line.rstrip("\n") for line in cache.open() if line.strip()]
    products = load_products(args.rdchiral / "rdchiral" / "test" / "test_smiles_from_50k_uspto.txt", args.molecules, 60)
    print(f"{len(products)} molecules", file=sys.stderr)
    retro = retro_reactions(rd, rdchiral_templates(args.rdchiral), products, args.per_template, args.seed)
    print(f"{len(retro)} retro reactions", file=sys.stderr)
    forward = forward_reactions(products, args.per_reaction, args.seed)
    print(f"{len(forward)} forward reactions", file=sys.stderr)
    base = list(dict.fromkeys(retro + forward))
    rng = random.Random(args.seed)
    variants = []
    for rxn in base:
        for _ in range(args.variants):
            v = variant(rxn, rng)
            if v:
                variants.append(v)
    out = base + variants
    args.out.mkdir(parents=True, exist_ok=True)
    cache.write_text("".join(r + "\n" for r in out))
    return out


# ---------------------------------------------------------------------------
# Extraction


def rdchiral_extract(rd, rxn: str) -> dict:
    _, rd_extract, _, _ = rd
    left, right = rxn.split(">>")
    np.random.seed(0)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            res = rd_extract.extract_from_reaction({"_id": 0, "reactants": left, "products": right})
    except Exception as e:
        return {"error": type(e).__name__}
    return res or {}


def zchem_lines(args, command: list[str], lines: list[str]) -> list[str]:
    path = args.out / "zchem_input.txt"
    path.write_text("".join(line + "\n" for line in lines))
    res = subprocess.run([args.zchem, *command, str(path)], capture_output=True, text=True, check=False)
    out = res.stdout.split("\n")
    if len(out) < len(lines):
        sys.exit(f"zchem {' '.join(command)} failed: {res.stderr[-2000:]}")
    return out[: len(lines)]


def part_extract(args, rd, reactions: list[str]) -> list[tuple[str, dict]]:
    z_out = zchem_lines(args, ["rxn", "extract", "--details"], reactions)
    tally = Counter()
    diffs = []
    templates = []
    for rxn, zline in zip(reactions, z_out):
        fields = zline.split("\t")
        z_tmpl = fields[0]
        rd_res = rdchiral_extract(rd, rxn)
        rd_tmpl = rd_res.get("reaction_smarts", "")
        if rd_tmpl:
            templates.append((rxn, rd_res))
        if rd_tmpl and z_tmpl:
            if rd_tmpl != z_tmpl:
                tally["differ"] += 1
                diffs.append(("differ", rxn, rd_tmpl, z_tmpl))
                continue
            z_flags = (fields[1] == "1", fields[2] == "1", fields[3])
            rd_flags = (rd_res["intra_only"], rd_res["dimer_only"], rd_res["necessary_reagent"])
            if z_flags != rd_flags:
                tally["flags"] += 1
                diffs.append(("flags", rxn, str(rd_flags), str(z_flags)))
            else:
                tally["same"] += 1
        elif rd_tmpl:
            tally["z_none"] += 1
            diffs.append(("z_none", rxn, rd_tmpl, fields[4] if len(fields) > 4 else ""))
        elif z_tmpl:
            tally["rd_none"] += 1
            diffs.append(("rd_none", rxn, str(rd_res), z_tmpl))
        else:
            tally["both_none"] += 1
    total = len(reactions)
    cols = ["same", "differ", "flags", "z_none", "rd_none", "both_none"]
    print(f"extract  reactions {total}  " + "  ".join(f"{c} {tally[c]}" for c in cols))
    with (args.out / "extract_diff.tsv").open("w") as handle:
        for d in diffs:
            handle.write("\t".join(d) + "\n")
    return templates


# ---------------------------------------------------------------------------
# Retro application


def rd_canonical_set(smiles_list) -> tuple[str, ...]:
    out = []
    for s in smiles_list:
        mol = Chem.MolFromSmiles(s)
        out.append(Chem.MolToSmiles(mol) if mol is not None else "!" + s)
    return tuple(sorted(out))


def rdchiral_run(rd, template: str, smiles: str):
    rd_main, _, rdchiralReaction, rdchiralReactants = rd
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            return rd_main.rdchiralRun(rdchiralReaction(template), rdchiralReactants(smiles))
    except Exception as e:
        return "!" + type(e).__name__


def part_retro(args, rd, templates: list[tuple[str, dict]], products: list[str]):
    pairs = []
    cases = json.loads((args.rdchiral / "test" / "test_rdchiral_cases.json").read_text())
    for c in cases:
        pairs.append(("case", c["smarts"], c["smiles"], c["expected"]))
    rng = random.Random(args.seed)
    seen = set()
    for rxn, res in templates:
        tmpl = res["reaction_smarts"]
        if tmpl in seen:
            continue
        seen.add(tmpl)
        product = rxn.split(">>")[1]
        mol = Chem.MolFromSmiles(product)
        if mol is not None:
            for a in mol.GetAtoms():
                a.SetAtomMapNum(0)
            pairs.append(("own", tmpl, Chem.MolToSmiles(mol), None))
        for smi in rng.sample(products, min(args.retro_others, len(products))):
            pairs.append(("other", tmpl, smi, None))
    z_out = zchem_lines(args, ["rxn", "retro"], [f"{t}\t{s}" for _, t, s, _ in pairs])
    tally = Counter()
    diffs = []
    for (kind, tmpl, smi, expected), zline in zip(pairs, z_out):
        rd_res = rdchiral_run(rd, tmpl, smi)
        z_list = [x for x in zline.split("\t") if x] if zline else []
        if isinstance(rd_res, str):
            tally[f"{kind}_rd_fail"] += 1
            continue
        rd_set = rd_canonical_set(rd_res)
        z_set = rd_canonical_set(z_list)
        if kind == "case":
            exp = rd_canonical_set(expected)
            if rd_set != exp:
                tally["case_rdchiral_wrong"] += 1
            if z_set == exp:
                tally["case_expected"] += 1
            else:
                tally["case_unexpected"] += 1
                diffs.append(("case_unexpected", tmpl, smi, ".".join(exp), " ".join(z_set)))
        if rd_set == z_set:
            tally[f"{kind}_same"] += 1
            if rd_set:
                tally[f"{kind}_nonempty"] += 1
        else:
            tally[f"{kind}_differ"] += 1
            diffs.append((f"{kind}_differ", tmpl, smi, " ".join(rd_set), " ".join(z_set)))
    print(f"retro  pairs {len(pairs)}  " + "  ".join(f"{k} {v}" for k, v in sorted(tally.items())))
    with (args.out / "retro_diff.tsv").open("w") as handle:
        for d in diffs:
            handle.write("\t".join(d) + "\n")


def rdkit_balance(rxn: str) -> str:
    left, right = rxn.split(">>")
    delta: Counter = Counter()
    charge = 0
    for text, sign in ((left, -1), (right, 1)):
        for piece in text.split("."):
            mol = Chem.MolFromSmiles(piece)
            if mol is None:
                return "!"
            for a in mol.GetAtoms():
                delta[a.GetSymbol()] += sign
                delta["H"] += sign * a.GetTotalNumHs()
                charge += sign * a.GetFormalCharge()
    keys = [k for k, v in delta.items() if v]
    keys.sort(key=lambda k: (0 if k == "C" else 1 if k == "H" else 2, k))
    parts = [f"{k}{'+' if delta[k] > 0 else ''}{delta[k]}" for k in keys]
    if charge:
        parts.append(f"charge{'+' if charge > 0 else ''}{charge}")
    return " ".join(parts) if parts else "ok"


def unmapped_set(text: str) -> list[str]:
    out = []
    for piece in text.split("."):
        if not piece:
            continue
        mol = Chem.MolFromSmiles(piece)
        if mol is None:
            return ["!"]
        for a in mol.GetAtoms():
            a.SetAtomMapNum(0)
        out.append(Chem.MolToSmiles(mol))
    return sorted(out)


def part_canon(args, reactions: list[str]):
    rng = random.Random(args.seed + 7)
    base = [r for r in reactions if r.count(">") == 2][: args.canon_limit or None]
    lines = []
    groups = []
    for rxn in base:
        group = [rxn]
        for _ in range(args.canon_variants):
            v = variant(rxn, rng)
            if v:
                group.append(v)
        groups.append((len(lines), len(group)))
        lines.extend(group)
    tally = Counter()
    diffs = []
    for flag, name in (([], "order_dependent"), (["--no-maps"], "order_dependent_nomaps")):
        out = zchem_lines(args, ["rxn", "canon", *flag], lines)
        for start, n in groups:
            texts = set(out[start : start + n])
            if "" in texts:
                tally["z_fail"] += 1
                continue
            if len(texts) != 1:
                tally[name] += 1
                diffs.append((name, *lines[start : start + n], *out[start : start + n]))
            if flag:
                z_left, _, z_right = out[start].split(">")
                r_left, r_right = lines[start].split(">>")
                if unmapped_set(z_left) != unmapped_set(r_left) or unmapped_set(z_right) != unmapped_set(r_right):
                    tally["rdkit_differ"] += 1
                    diffs.append(("rdkit_differ", lines[start], out[start]))
    out = zchem_lines(args, ["rxn", "balance"], base)
    for rxn, z in zip(base, out):
        if z.split("\t")[0] != rdkit_balance(rxn):
            tally["balance_differ"] += 1
            diffs.append(("balance_differ", rxn, z, rdkit_balance(rxn)))
    with (args.out / "canon_diff.tsv").open("w") as handle:
        for d in diffs:
            handle.write("\t".join(d) + "\n")
    cols = ["order_dependent", "order_dependent_nomaps", "rdkit_differ", "balance_differ", "z_fail"]
    print(f"canon  reactions {len(base)}  " + "  ".join(f"{c} {tally[c]}" for c in cols))


def main():
    here = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rdchiral", type=Path, default=Path.home() / "ghq/github.com/connorcoley/rdchiral")
    ap.add_argument("--zchem", default=str(here / "zig-out" / "bin" / "zchem"))
    ap.add_argument("--out", type=Path, default=here / "work" / "rdchiral")
    ap.add_argument("--parts", default="extract,retro,canon")
    ap.add_argument("--molecules", type=int, default=20000, help="molecules read from the USPTO file")
    ap.add_argument("--per-template", type=int, default=40, help="products per rdchiral template")
    ap.add_argument("--per-reaction", type=int, default=40, help="reactant tuples per named reaction")
    ap.add_argument("--variants", type=int, default=1, help="rewritten copies of each reaction")
    ap.add_argument("--retro-others", type=int, default=3, help="other molecules per extracted template")
    ap.add_argument("--canon-variants", type=int, default=3, help="rewritten copies per reaction (part canon)")
    ap.add_argument("--canon-limit", type=int, default=5000, help="reactions for part canon (0: all)")
    ap.add_argument("--regenerate", action="store_true", help="rebuild the cached reactions")
    ap.add_argument("--limit", type=int, default=0, help="use only the first N reactions")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("PYTHONHASHSEED", "0")

    rd = import_rdchiral(args.rdchiral)
    reactions = build_reactions(args, rd)
    if args.limit:
        reactions = reactions[: args.limit]
    parts = set(args.parts.split(","))
    templates = []
    if "extract" in parts or "retro" in parts:
        templates = part_extract(args, rd, reactions)
    if "retro" in parts:
        products = load_products(args.rdchiral / "rdchiral" / "test" / "test_smiles_from_50k_uspto.txt", 2000, 60)
        part_retro(args, rd, templates, products)
    if "canon" in parts:
        part_canon(args, reactions)


if __name__ == "__main__":
    main()
