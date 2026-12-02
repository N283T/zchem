"""Checks of the command line tool's behaviour around its input and output.

Runs `zchem` (from `--bin DIR`, default `zig-out/bin`) in a temporary
directory on small generated inputs and checks exit statuses, messages and
files: an output file that is an input file, unreadable inputs, closed
standard output and broken pipes, option values out of range, CXSMILES
blocks and line numbers in the commands with their own line loop, help
texts. `zig build test-cli` runs it on the debug build.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

FAILURES: list[str] = []


def run(zchem: Path, args: list[str], stdin: str | None = None, **kwargs):
    return subprocess.run(
        [str(zchem), *args],
        input=stdin,
        capture_output=True,
        text=True,
        timeout=300,
        **kwargs,
    )


def check(name: str, ok: bool, detail: str = "") -> None:
    if not ok:
        FAILURES.append(f"{name}: {detail}")
    print(f"{'ok  ' if ok else 'FAIL'} {name}" + ("" if ok else f": {detail}"))


def expect(name: str, result, code: int, stderr_has: str | None = None) -> None:
    detail = f"exit {result.returncode}, stderr {result.stderr.strip()[:300]!r}"
    ok = result.returncode == code and "panic" not in result.stderr
    if stderr_has is not None:
        ok = ok and stderr_has in result.stderr
    check(name, ok, detail)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin", default="zig-out/bin", help="directory of the zchem binary")
    args = parser.parse_args()
    zchem = Path(args.bin).resolve() / "zchem"
    with tempfile.TemporaryDirectory() as tmp:
        os.chdir(tmp)
        checks(zchem)
    if FAILURES:
        print(f"\n{len(FAILURES)} checks failed", file=sys.stderr)
        return 1
    print("\nall checks passed")
    return 0


def checks(zchem: Path) -> None:
    smiles = "CCO ethanol\nc1ccccc1O phenol\nCC(=O)O acid\n"
    Path("in.smi").write_text(smiles)
    embedded = run(zchem, ["embed", "in.smi"])
    check("embed writes an SD file", embedded.returncode == 0, embedded.stderr)
    Path("in.sdf").write_text(embedded.stdout)
    sdf = embedded.stdout

    # An output file that is an input file is refused, and the input kept.
    os.symlink("in.smi", "link.smi")
    for command in (
        ["depict", "in.smi", "-o", "in.smi"],
        ["depict", "in.smi", "-o", "./in.smi"],
        ["depict", "link.smi", "-o", "in.smi"],
        ["convert", "in.smi", "-o", "in.smi"],
        ["featurize", "--spec", "mqn", "in.smi", "-o", "in.smi"],
        ["dataset", "dedupe", "in.smi", "-o", "in.smi"],
    ):
        result = run(zchem, command)
        expect(" ".join(command), result, 1, "is an input file")
        check(" ".join(command) + " keeps the input", Path("in.smi").read_bytes() == smiles.encode())
        Path("in.smi").write_text(smiles)
    for command in (
        ["addhs", "in.sdf", "-o", "in.sdf"],
        ["conformers", "boltzmann", "in.sdf", "-o", "in.sdf"],
    ):
        result = run(zchem, command)
        expect(" ".join(command), result, 1, "is an input file")
        check(" ".join(command) + " keeps the input", Path("in.sdf").read_bytes() == sdf.encode())
        Path("in.sdf").write_text(sdf)
    # featurize: the sidecars it names itself and --names are outputs too.
    spec = ["featurize", "--spec", "morgan:size=16"]
    os.mkdir("feat")
    for name in ("in.rows.tsv", "in.json", "in.valid.npy", "in.valid.bin"):
        Path("feat", name).write_text(smiles)
        fmt = "bin" if name.endswith(".bin") else "npy"
        command = [*spec, "--format", fmt, "-o", "feat/in.out", f"feat/{name}"]
        expect(" ".join(command), run(zchem, command), 1, "is an input file")
        check(" ".join(command) + " keeps the input", Path("feat", name).read_text() == smiles)
        check(" ".join(command) + " writes nothing", os.listdir("feat") == [name], str(os.listdir("feat")))
        os.remove(Path("feat", name))
    os.symlink("../in.smi", "feat/soft.json")
    os.link("in.smi", "feat/hard.rows.tsv")
    for output in ("feat/soft.npy", "feat/hard.npy"):
        command = [*spec, "-o", output, "in.smi"]
        expect(" ".join(command), run(zchem, command), 1, "is an input file")
        check(" ".join(command) + " keeps the input", Path("in.smi").read_text() == smiles)
        check(" ".join(command) + " writes nothing", not Path(output).exists())
    os.remove("feat/soft.json")
    os.remove("feat/hard.rows.tsv")
    for command, message in (
        ([*spec, "-o", "feat/m.tsv", "--names", "in.smi", "in.smi"], "is an input file"),
        ([*spec, "-o", "feat/m.tsv", "--names", "link.smi", "in.smi"], "is an input file"),
        ([*spec, "-o", "feat/m.npy", "--names", "feat/m.npy", "in.smi"], "two outputs would be written"),
        ([*spec, "-o", "feat/m.npy", "--names", "feat/./m.json", "in.smi"], "are the same file"),
        ([*spec, "-o", "feat/m.npy", "--names", "feat/m.rows.tsv", "in.smi"], "two outputs would be written"),
        ([*spec, "-o", "feat/m.json", "--format", "npy", "in.smi"], "two outputs would be written"),
    ):
        expect(" ".join(command), run(zchem, command), 1, message)
        check(" ".join(command) + " keeps the input", Path("in.smi").read_text() == smiles)
        check(" ".join(command) + " writes nothing", os.listdir("feat") == [], str(os.listdir("feat")))

    # Its metadata names the matrix as written, in JSON strings; a name
    # with tabs is one field of the row table.
    tabbed = "CCO\ta\tb\n\nCC |$x\ty$| c d\n"
    for output, fmt in (("feat/out.data", "npy"), ('feat/q"x\\y.npy', "npy"), ("feat/raw.bin", "bin")):
        command = [*spec, "--format", fmt, "-o", output]
        result = run(zchem, command, stdin=tabbed)
        expect(" ".join(command), result, 2, "1 of 3 rows failed")
        stem = output.rsplit(".", 1)[0]
        try:
            meta = json.loads(Path(stem + ".json").read_text())
        except ValueError as err:
            meta = {"error": str(err)}
        names = [meta.get(key) for key in ("file", "rows_file", "valid_file")]
        base = os.path.basename(stem)
        check(
            " ".join(command) + " metadata",
            names == [os.path.basename(output), base + ".rows.tsv", f"{base}.valid.{fmt}"]
            and all(Path("feat", str(n)).is_file() for n in names)
            and meta.get("shape") == [3, 16],
            str(meta)[:300],
        )
        rows = Path(stem + ".rows.tsv").read_text().splitlines()
        check(
            " ".join(command) + " row table",
            rows == ["row\tname\tstatus\tsmiles", "0\ta b\tok\tCCO", "1\t2\tempty\t", "2\tc d\tok\tCC |$x y$|"],
            repr(rows),
        )

    result = run(zchem, ["depict", "in.smi", "-o", "out.svg"])
    expect("depict -o another file", result, 0)

    # A missing input of the conformer commands (a double free once).
    for command in (
        ["conformers", "cluster", "nope.sdf"],
        ["conformers", "boltzmann", "nope.sdf"],
        ["torsion-scan", "--atoms", "0,1,2,3", "nope.sdf"],
        ["rotor-search", "nope.smi"],
    ):
        expect(
            " ".join(command),
            run(zchem, command),
            1,
            "cannot open 'nope.sdf'" if "rotor" not in command[0] else "cannot open 'nope.smi'",
        )

    # A directory as input.
    os.mkdir("adir")
    for command in (["canon", "adir"], ["convert", "adir"], ["dataset", "stats", "adir"], ["ifg", "adir"]):
        expect(" ".join(command) + " (directory)", run(zchem, command), 1, "'adir'")

    # Output written before an error is kept (desc3d writes its header,
    # then cannot read a directory as standard input).
    fd = os.open("adir", os.O_RDONLY)
    try:
        result = subprocess.run([str(zchem), "desc3d"], stdin=fd, capture_output=True, text=True, timeout=60)
    finally:
        os.close(fd)
    check(
        "desc3d keeps its header when reading fails",
        result.returncode == 1 and result.stdout.startswith("PMI1\t") and "ReadFailed" in result.stderr,
        f"exit {result.returncode}, stdout {result.stdout[:80]!r}, stderr {result.stderr[:200]!r}",
    )

    # Closed standard output: no output, and not exit status 0.
    result = subprocess.run(
        f"echo CCO | '{zchem}' canon >&-",
        shell=True,
        capture_output=True,
        text=True,
        timeout=60,
    )
    expect("canon with standard output closed", result, 1, "cannot write standard output")
    # A pipe whose reader has gone: quiet, status 141.
    Path("big.smi").write_text("CCO x\n" * 200_000)
    proc = subprocess.Popen(
        [str(zchem), "canon", "big.smi"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    assert proc.stdout is not None and proc.stderr is not None
    proc.stdout.readline()
    proc.stdout.close()
    err = proc.stderr.read().decode()
    code = proc.wait(timeout=300)
    check("canon into a closed pipe", code == 141 and err == "", f"exit {code}, stderr {err!r}")

    # Option values that do not fit.
    pair = "c1ccccc1CC c1ccccc1CO\n"
    for value in ("inf", "1e308", "nan", "-1"):
        result = run(zchem, ["rascal", "--time-limit", value], stdin=pair)
        expect(f"rascal --time-limit {value}", result, 1, "--time-limit")
    result = run(zchem, ["rascal-cluster", "--time-limit", "1e308", "in.smi"])
    expect("rascal-cluster --time-limit 1e308", result, 1, "--time-limit")
    # Infinity is out of range; 1e30 and 0.5 are finite but no bond count.
    for bound, message in (
        ("0-1:1e30-2", "(a whole number)"),
        ("0-1:0-inf", "--bounds2d bound '0-1:0-inf': needs 0 <= LOW <= HIGH"),
        ("0-1:0.5-2", "(a whole number)"),
    ):
        result = run(zchem, ["pharm3d", "match", "--features", "Donor,Acceptor", "--bounds2d", bound, "in.sdf"])
        expect(f"pharm3d match --bounds2d {bound}", result, 1, message)
        check(f"pharm3d match --bounds2d {bound} names the option", "--bounds2d" in result.stderr, result.stderr)
    result = run(zchem, ["pharm3d", "match", "--features", "Donor,Acceptor", "--bounds", "0-1:0-inf", "in.sdf"])
    expect("pharm3d match --bounds 0-1:0-inf", result, 1, "--bounds bound '0-1:0-inf'")

    # Count simulation needs 5 bits, unfolded counts take any size.
    for kind in ("atompair", "torsion"):
        result = run(zchem, ["fp", "--type", kind, "--size", "4"], stdin="CCCO\n")
        expect(f"fp --type {kind} --size 4", result, 1, "at least 5")
        result = run(zchem, ["fp", "--type", kind, "--size", "4", "--format", "counts"], stdin="CCCO\n")
        check(
            f"fp --type {kind} --size 4 --format counts", result.returncode == 0 and ":" in result.stdout, result.stderr
        )

    # Structural reaction fingerprints: every part must be large enough.
    Path("r.smi").write_text("CC(=O)O.OCC>[H+]>CC(=O)OCC\n")
    for options in (["--size", "20"], ["--size", "4095", "--no-agents"], ["--size", "9", "--no-agents"]):
        for fp_type in ("atompair", "torsion"):
            command = ["rxn", "fp", "--structural", "--fp-type", fp_type, *options, "r.smi"]
            result = run(zchem, command)
            if options[1] == "4095":
                check(" ".join(command), result.returncode == 0 and result.stdout.strip() != "", result.stderr)
            else:
                expect(" ".join(command), result, 1, "the smallest --size above")

    # The commands with their own line loop read CXSMILES blocks.
    line = "c1ccccc1C[C@H](O)CC |o1:7| nm\n"
    for command in (["rings"], ["ifg"], ["scaffold-tree"], ["aromaticity", "--model", "mdl"], ["graph", "rings"]):
        result = run(zchem, command, stdin=line)
        rows = [r for r in result.stdout.splitlines() if "\tnm" in r or r.startswith("nm\t")]
        check(
            " ".join(command) + " reads the CXSMILES block",
            result.returncode == 0 and rows != [] and "|o1:7|" not in result.stdout,
            result.stdout[:300],
        )
    # Their messages give the line number.
    for command in (["ifg"], ["rings"], ["scaffold-tree"], ["aromaticity", "--model", "mdl"]):
        result = run(zchem, command, stdin="CCO\n\n\nCC((\n")
        expect(" ".join(command) + " names line 4", result, 2, "line 4: ")

    # usrscore: a final line break is not a line.
    table = run(zchem, ["usr", "in.sdf"]).stdout
    Path("usr_b.tsv").write_text(table)
    Path("usr_a.tsv").write_text(table.splitlines(keepends=True)[0])
    result = run(zchem, ["usrscore", "usr_a.tsv", "usr_b.tsv"])
    expect("usrscore with a shorter first file", result, 2, "'usr_b.tsv' has more lines")
    check("usrscore says nothing of empty lines", "empty in" not in result.stderr, result.stderr)

    # Help and arguments.
    for sub in ("convert", "roles", "fp"):
        result = run(zchem, ["rxn", sub, "--help"])
        check(f"rxn {sub} --help", result.returncode == 0 and "Usage" in result.stdout, result.stderr)
    check("fp --help lists --shingles", "--shingles" in run(zchem, ["fp", "--help"]).stdout)
    check("usr --help lists --classes", "--classes" in run(zchem, ["usr", "--help"]).stdout)
    for command in ("usr", "rms", "orient", "addhs"):
        result = run(zchem, [command, "--help"])
        check(f"{command} --help has no --smiles-dialect", "--smiles-dialect" not in result.stdout)
    check("canon --help has --smiles-dialect", "--smiles-dialect" in run(zchem, ["canon", "--help"]).stdout)
    expect("rules FILE --all", run(zchem, ["rules", "in.smi", "--all"]), 0)
    expect("sim with too many arguments", run(zchem, ["sim", "a", "b", "c", "d"]), 1, "too many arguments")
    expect(
        "sdf fields with two inputs", run(zchem, ["sdf", "fields", "in.sdf", "in.sdf"]), 1, "more than one input file"
    )
    result = run(zchem, ["dataset", "dedupe", "in.smi"])
    expect("dataset dedupe summary", result, 0, "zchem dataset dedupe:")


if __name__ == "__main__":
    sys.exit(main())
