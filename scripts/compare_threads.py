#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# ///
"""Order and output independence of `--threads`.

Runs every line command that takes `--threads` on a SMILES file, once on
one thread (the sequential loop) and once per thread count given, and
compares standard output, standard error and the exit status byte for
byte. Lines that fail to parse, a blank line and a CRLF line ending are
added to the input, so that the error paths are compared too. With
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
]
SLOW = [["mordred"], ["standardize", "--tautomer"]]


def run(cmd: list[str]) -> tuple[int, bytes, bytes]:
    p = subprocess.run(cmd, capture_output=True)
    return p.returncode, p.stdout, p.stderr


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("file", type=Path)
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument(
        "--baseline", help="another zchem binary to compare without --threads"
    )
    ap.add_argument(
        "--threads", default="2,5,0", help="thread counts to compare with one thread"
    )
    ap.add_argument(
        "--lines",
        type=int,
        default=4000,
        help="lines taken from the file (evenly spaced)",
    )
    ap.add_argument(
        "--slow", action="store_true", help="also mordred and standardize --tautomer"
    )
    ap.add_argument(
        "--inchi", action="store_true", help="also inchi (zchem built with -Dinchi)"
    )
    args = ap.parse_args()

    lines = args.file.read_text().splitlines()
    step = max(1, len(lines) // args.lines)
    sample = lines[::step][: args.lines]
    extra = ["C1CC", "not_a_smiles foo", "C[N+](C)(C)(C)(C)C bad valence", ""]
    text = (
        "\n".join(sample[: len(sample) // 2] + extra + sample[len(sample) // 2 :])
        + "\nc1ccccc1\r\n"
    )
    with tempfile.NamedTemporaryFile("w", suffix=".smi", delete=False) as f:
        f.write(text)
        path = f.name
    threads = [t for t in args.threads.split(",") if t]
    # A query Mol block for match --query-mol, and SELFIES to decode.
    query = Path(path).with_suffix(".mol")
    query.write_bytes(
        subprocess.run(
            [args.zchem, "convert", "--out", "sdf"],
            input=b"c1ccccc1N\n",
            capture_output=True,
            check=True,
        ).stdout
    )
    encoded = Path(path).with_suffix(".selfies")
    encoded.write_bytes(run([args.zchem, "selfies", path])[1])
    extra_commands = [
        ["match", "--query-mol", str(query)],
        ["match", "--query-mol", str(query), "--matches"],
    ]
    if args.inchi:
        extra_commands += [["inchi", "--key", "--aux", "--warnings"]]
    decode = [["selfies", "--decode"]]
    failures = 0
    for cmd in COMMANDS + extra_commands + decode + (SLOW if args.slow else []):
        input_path = encoded if cmd in decode else path
        name = " ".join(cmd)
        ref = run([args.zchem, *cmd, "--threads", "1", input_path])
        bad = []
        for t in threads:
            if run([args.zchem, *cmd, "--threads", t, input_path]) != ref:
                bad.append(f"--threads {t}")
        if args.baseline and run([args.baseline, *cmd, input_path]) != ref:
            bad.append("baseline")
        status = "ok" if not bad else "DIFFERS: " + ", ".join(bad)
        print(
            f"{name:<55} {ref[1].count(b'\n'):>6} lines {ref[2].count(b'\n'):>4} messages  status {ref[0]}  {status}"
        )
        failures += len(bad)
    for p in (Path(path), query, encoded):
        p.unlink()
    print("all identical" if failures == 0 else f"{failures} differences")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
