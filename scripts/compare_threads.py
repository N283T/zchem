#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# ///
"""Order and output independence of `--threads`.

Runs every line command that takes `--threads` on a SMILES file, once on
one thread (the sequential loop) and once per thread count given, and
compares standard output, standard error and the exit status byte for
byte. Lines that fail to parse, a blank line and a CRLF line ending are
added to the input, so that the error paths are compared too. Commands
that read something else get inputs made from the same sample: an
activity column (efficiency), pairs of molecules (rascal, fraggle),
SELFIES, conformers from `zchem embed` (rings on SD files) and standard
input (formula, adducts). With
--baseline, a second binary (for instance one built from the main branch)
is run without --threads and compared the same way.

Usage:
    zig build -Doptimize=ReleaseSafe
    uv run scripts/compare_threads.py work/ccd_openeye.smi --lines 4000
    uv run scripts/compare_threads.py work/ccd_openeye.smi --lines 800 --slow
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

COMMANDS = [
    ["canon"],
    ["canon", "--cx"],
    ["canon", "--shuffle", "3", "--atom-order"],
    ["desc"],
    ["desc", "--rdkit"],
    ["cip"],
    ["fp"],
    ["fp", "--type", "pattern"],
    ["fp", "--type", "maccs"],
    ["fp", "--type", "rdkit", "--format", "bits"],
    ["fp", "--type", "atompair", "--format", "counts"],
    ["fp", "--type", "torsion", "--chirality"],
    ["fp", "--features", "--radius", "3"],
    ["fp", "--type", "erg"],
    ["fp", "--type", "mhfp"],
    ["fp", "--type", "gobbi"],
    ["fp", "--type", "layered"],
    ["sim", "c1ccccc1O"],
    ["standardize", "--uncharge", "--largest-fragment"],
    ["standardize", "--normalize", "--reionize", "--disconnect-metals"],
    ["standardize", "--fragments", "--cleanup", "--cx"],
    ["standardize", "--parent", "charge", "--remove-fragments"],
    ["scaffold"],
    ["scaffold", "--generic"],
    ["molhash", "--header"],
    ["filter"],
    ["features"],
    ["rules"],
    ["sascore"],
    ["sim", "--type", "maccs", "c1ccccc1O"],
    ["sim", "--type", "atompair", "--counts", "c1ccccc1O"],
    ["tautomers"],
    ["reghash"],
    ["reghash", "--layers"],
    ["brics"],
    ["brics", "--break"],
    ["recap"],
    ["stereoisomers"],
    ["replace", "core", "c1ccccc1"],
    ["replace", "substructs", "--with", "N", "[OX2H]"],
    ["resonance"],
    ["mmpa"],
    ["abbreviate"],
    ["abbreviate", "--label"],
    ["match", "c1ccccc1"],
    ["match", "-v", "[#7]"],
    ["match", "--count", "--smiles", "C(=O)O"],
    ["match", "--count", "--tautomer", "Oc1ccccn1"],
    ["protonate"],
    ["protonate", "--sites"],
    ["selfies"],
    ["deepsmiles"],
    ["npscore"],
    ["esol"],
    ["complexity"],
    ["rules", "--all"],
    ["embed", "--exp-torsions"],
    ["scaffold-tree"],
    ["scaffold-tree", "--tree"],
    ["scaffold-tree", "--rule7"],
    ["rings"],
    ["ifg"],
    ["ifg", "--table"],
    ["depict"],
    ["depict", "--molfile", "--straighten"],
    ["depict", "--align-to", "c1ccccc1", "--legend", "--highlight", "[#7]"],
    ["depict", "--weights", "crippen", "--stereo"],
    ["depict", "--grid", "4"],
    ["convert", "--out", "sdf"],
    ["convert", "--cx", "--no-canonical"],
    ["convert", "--out", "selfies"],
    ["convert", "--out", "mol2"],
    ["convert", "--out", "fasta"],
]
# Commands that read another input than the SMILES file (see `inputs` in
# main): (command, input kind).
OTHER_INPUTS = [
    (["efficiency", "--pic50-column", "2"], "activity"),
    (["efficiency", "--pic50-column", "2", "--header"], "activity_header"),
    (["convert", "--in", "selfies", "--out", "sdf"], "selfies"),
    (["selfies", "--decode"], "selfies"),
    (["rings"], "sdf3d"),
    (["rings", "--pucker"], "sdf3d"),
    (["fraggle"], "pairs"),
    (["rascal", "--time-limit", "0", "--max-steps", "100000"], "pairs"),
    (
        [
            "rascal",
            "--all-best",
            "--threshold",
            "0.5",
            "--time-limit",
            "0",
            "--max-steps",
            "100000",
        ],
        "pairs",
    ),
    (["rascal-cluster", "--time-limit", "0", "--max-steps", "100000"], "cluster"),
    (["rascal-cluster", "--butina", "--time-limit", "0", "--max-steps", "100000"], "cluster"),
    (["formula", "--smiles", "--composition"], "stdin"),
    (["adducts", "--smiles", "--mode", "neg"], "stdin"),
]
SLOW = [["mordred"], ["standardize", "--tautomer"], ["embed"]]


def run(cmd: list[str], stdin: bytes | None = None) -> tuple[int, bytes, bytes]:
    p = subprocess.run(cmd, input=stdin, capture_output=True)
    return p.returncode, p.stdout, p.stderr


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", type=Path)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--baseline", help="another zchem binary to compare without --threads")
    ap.add_argument("--threads", default="2,5,0", help="thread counts to compare with one thread")
    ap.add_argument(
        "--lines",
        type=int,
        default=4000,
        help="lines taken from the file (evenly spaced)",
    )
    ap.add_argument(
        "--slow",
        action="store_true",
        help="also mordred, standardize --tautomer and embed (with and without --core)",
    )
    ap.add_argument("--inchi", action="store_true", help="also inchi (zchem built with -Dinchi)")
    args = ap.parse_args()

    lines = args.file.read_text().splitlines()
    step = max(1, len(lines) // args.lines)
    sample = lines[::step][: args.lines]
    extra = ["C1CC", "not_a_smiles foo", "C[N+](C)(C)(C)(C)C bad valence", ""]
    text = "\n".join(sample[: len(sample) // 2] + extra + sample[len(sample) // 2 :]) + "\nc1ccccc1\r\n"
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as f:
        f.write(text)
        path = f.name
    threads = [t for t in args.threads.split(",") if t]
    stem = Path(path).with_suffix("")
    # A query Mol block for match --query-mol, and SELFIES to decode.
    query = stem.with_suffix(".mol")
    query.write_bytes(
        subprocess.run(
            [args.zchem, "convert", "--out", "sdf"],
            input=b"c1ccccc1N\n",
            capture_output=True,
            check=True,
        ).stdout
    )
    inputs: dict[str, Path] = {"smiles": Path(path), "query": query}
    inputs["selfies"] = stem.with_suffix(".selfies")
    inputs["selfies"].write_bytes(run([args.zchem, "selfies", path])[1])
    # A tab-separated activity column for efficiency: values, a blank cell
    # and a value that is not a number.
    rows = []
    for i, line in enumerate(sample):
        fields = line.split(None, 1)
        smiles = fields[0] if fields else ""
        activity = "x" if i % 97 == 5 else "" if i % 89 == 3 else f"{4 + i % 60 / 10:.1f}"
        rows.append(f"{smiles}\t{activity}\t{fields[1] if len(fields) > 1 else ''}")
    rows[len(rows) // 2 : len(rows) // 2] = ["C1CC\t7.0\tbad", ""]
    inputs["activity"] = stem.with_suffix(".act.tsv")
    inputs["activity"].write_text("\n".join(rows) + "\n")
    inputs["activity_header"] = stem.with_suffix(".acth.tsv")
    inputs["activity_header"].write_text("smiles\tpic50\tname\n" + "\n".join(rows) + "\n")
    # Pairs of consecutive molecules for rascal and fraggle, with a line
    # that has one SMILES and one that does not parse.
    first = [line.split()[0] for line in sample if line.split()]
    pairs = [f"{a} {b}" for a, b in zip(first[0::2], first[1::2])]
    pairs[len(pairs) // 2 : len(pairs) // 2] = ["CCO", "C1CC CCO", ""]
    inputs["pairs"] = stem.with_suffix(".pairs")
    inputs["pairs"].write_text("\n".join(pairs) + "\n")
    # A small set for rascal-cluster (every pair is searched), with a line
    # that does not parse.
    inputs["cluster"] = stem.with_suffix(".cluster.smi")
    inputs["cluster"].write_text("\n".join([*first[:30], "C1CC", *first[30:60]]) + "\n")
    # 3D records for rings (and --pucker): conformers of the first
    # molecules, and a record that cannot be read.
    sdf = run([args.zchem, "embed", "--threads", "0", "-"], "\n".join(sample[:300]).encode())[1]
    inputs["sdf3d"] = stem.with_suffix(".sdf")
    records = sdf.split(b"$$$$\n")
    broken = b"broken\n\n\nnot a counts line\n$$$$\n"
    inputs["sdf3d"].write_bytes(b"$$$$\n".join(records[:100]) + b"$$$$\n" + broken + b"$$$$\n".join(records[100:]))
    # A core for embed --core.
    core = stem.with_suffix(".core.sdf")
    core.write_bytes(run([args.zchem, "embed", "-"], b"c1ccccc1C(=O)N\n")[1])
    slow = SLOW + [["embed", "--core", str(core)]]
    extra_commands = [
        ["match", "--query-mol", str(query)],
        ["match", "--query-mol", str(query), "--matches"],
    ]
    if args.inchi:
        extra_commands += [
            ["inchi", "--key", "--aux", "--warnings"],
            ["convert", "--out", "inchi"],
        ]
    jobs = [(cmd, "smiles") for cmd in COMMANDS + extra_commands] + OTHER_INPUTS
    if args.slow:
        jobs += [(cmd, "smiles") for cmd in slow]
    failures = 0
    for cmd, kind in jobs:
        if kind == "stdin":
            # formula and adducts read standard input ("-").
            source, stdin = "-", Path(path).read_bytes()
        else:
            source, stdin = str(inputs[kind]), None
        name = " ".join(cmd) + ("" if kind == "smiles" else f" [{kind}]")
        ref = run([args.zchem, *cmd, "--threads", "1", source], stdin)
        bad = []
        for t in threads:
            if run([args.zchem, *cmd, "--threads", t, source], stdin) != ref:
                bad.append(f"--threads {t}")
        if args.baseline and run([args.baseline, *cmd, source], stdin) != ref:
            bad.append("baseline")
        status = "ok" if not bad else "DIFFERS: " + ", ".join(bad)
        lines, messages = ref[1].count(b"\n"), ref[2].count(b"\n")
        print(f"{name:<55} {lines:>6} lines {messages:>4} messages  status {ref[0]}  {status}")
        failures += len(bad)
    for p in [*inputs.values(), core]:
        p.unlink()
    print("all identical" if failures == 0 else f"{failures} differences")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
