"""Checks of the command line tool's behaviour around its input and output.

Runs `zchem` (from `--bin DIR`, default `zig-out/bin`) in a temporary
directory on small generated inputs and checks exit statuses, messages and
files: an output file that is an input file or another output file,
unreadable inputs, impossible dates and NaN ranges, closed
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
    for command in (
        ["sublib", "build", "in.smi", "-o", "in.smi"],
        ["sublib", "build", "link.smi", "-o", "in.smi"],
    ):
        result = run(zchem, command)
        expect(" ".join(command), result, 1, "is an input file")
        check(" ".join(command) + " keeps the input", Path("in.smi").read_bytes() == smiles.encode())
        Path("in.smi").write_text(smiles)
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

    # index build: the index, and the files written while it is built, may
    # not be the SMILES file.
    os.link("in.smi", "hard.smi")
    os.mkdir("sub")
    for command in (
        ["index", "build", "--size", "64", "-o", "in.smi", "in.smi"],
        ["index", "build", "--size", "64", "-o", "sub/../in.smi", "in.smi"],
        ["index", "build", "--size", "64", "-o", "link.smi", "in.smi"],
        ["index", "build", "--size", "64", "-o", "in.smi", "link.smi"],
        ["index", "build", "--size", "64", "-o", "hard.smi", "in.smi"],
    ):
        result = run(zchem, command)
        expect(" ".join(command), result, 1, "is an input file")
        check(
            " ".join(command) + " keeps the input",
            Path("in.smi").read_bytes() == smiles.encode() and Path("hard.smi").read_bytes() == smiles.encode(),
        )
    for suffix in (".part", ".fp.tmp", ".str.tmp"):
        Path("x.zfp" + suffix).write_text(smiles)
        command = ["index", "build", "--size", "64", "-o", "x.zfp", "x.zfp" + suffix]
        result = run(zchem, command)
        expect(" ".join(command), result, 1, "would destroy the input")
        check(
            " ".join(command) + " keeps the input",
            Path("x.zfp" + suffix).read_bytes() == smiles.encode() and not Path("x.zfp").exists(),
        )
        os.remove("x.zfp" + suffix)
    result = run(zchem, ["index", "build", "--size", "64", "-o", "in.zfp", "in.smi"])
    expect("index build -o another file", result, 0, "3 entries")
    check("index build leaves the input", Path("in.smi").read_bytes() == smiles.encode())
    os.remove("hard.smi")

    # split: no file it writes may be the input or another file it writes.
    def split_files() -> dict[str, bytes]:
        return {str(f): f.read_bytes() for f in sorted(Path(".").glob("res*")) if not f.is_symlink()}

    os.symlink("res.test.smi", "res_link.smi")
    os.symlink("sub", "subdir")
    random_split = ["split", "--method", "random", "--frac", "0.5,0.5"]
    scaffold = ["split", "--method", "scaffold", "--frac", "0.5,0.5"]
    for existing in (False, True):
        for command, message in (
            ([*random_split, "--assign", "res.test.smi", "-o", "res", "in.smi"], "the --assign file 'res.test.smi'"),
            ([*random_split, "--assign", "./res.train.smi", "-o", "res", "in.smi"], "are the same file"),
            ([*random_split, "--assign", "sub/../res.test.smi", "-o", "res", "in.smi"], "are the same file"),
            ([*random_split, "--assign", "res_link.smi", "-o", "res", "in.smi"], "are the same file"),
            ([*random_split, "--assign", "subdir/res.test.smi", "-o", "sub/res", "in.smi"], "are the same file"),
            ([*random_split, "--folds", "3", "--assign", "res.fold2.smi", "-o", "res", "in.smi"], "are the same file"),
            ([*scaffold, "--groups", "res.train.smi", "-o", "res", "in.smi"], "the --groups file 'res.train.smi'"),
            ([*scaffold, "--groups", "res.tsv", "--assign", "./res.tsv", "in.smi"], "are the same file"),
            ([*random_split, "--assign", "in.smi", "in.smi"], "is an input file"),
            ([*random_split, "--assign", "link.smi", "in.smi"], "is an input file"),
            ([*scaffold, "--groups", "in.smi", "--assign", "res.tsv", "in.smi"], "is an input file"),
        ):
            before = split_files()
            result = run(zchem, command)
            name = " ".join(command) + (" (files exist)" if existing else "")
            expect(name, result, 1, message)
            check(name + " writes nothing", split_files() == before, f"{sorted(split_files())}")
            check(name + " keeps the input", Path("in.smi").read_bytes() == smiles.encode())
        if not existing:
            for name in ("res.train.smi", "res.test.smi", "res.fold2.smi", "res.tsv", "sub/res.test.smi"):
                Path(name).write_text("kept\n")
    for name in ("res.train.smi", "res.test.smi", "res.fold2.smi", "res.tsv", "sub/res.test.smi", "res_link.smi"):
        os.remove(name)
    # The same prefix under two names where case does not count: found
    # when the second file is about to be created.
    Path("CaseProbe").write_text("")
    if Path("caseprobe").exists():
        command = [*random_split, "--assign", "RES.TEST.SMI", "-o", "res", "in.smi"]
        result = run(zchem, command)
        expect(" ".join(command), result, 1, "are the same file")
        check(
            " ".join(command) + " keeps the test set",
            Path("res.test.smi").read_text() in ("", *smiles.splitlines(keepends=True))
            and "\ttrain" not in Path("res.test.smi").read_text(),
            Path("res.test.smi").read_text(),
        )
    # Destinations that differ are written, standard output and a device
    # twice included.
    command = [*scaffold, "--groups", "res.groups", "--assign", "res.assign", "-o", "res", "in.smi"]
    result = run(zchem, command)
    expect(" ".join(command), result, 0, "3 molecules")
    table = Path("res.assign").read_text().splitlines()
    members = {
        "train": Path("res.train.smi").read_text().splitlines(),
        "test": Path("res.test.smi").read_text().splitlines(),
    }
    check(
        "split files agree with the assignment table",
        all(row.rsplit("\t", 1)[0] in members[row.rsplit("\t", 1)[1]] for row in table)
        and len(table) == 3 == len(members["train"]) + len(members["test"])
        and len(Path("res.groups").read_text().splitlines()) == 3,
        f"{table} {members}",
    )
    expect(
        "split --groups /dev/null --assign /dev/null",
        run(zchem, [*scaffold, "--groups", "/dev/null", "--assign", "/dev/null", "in.smi"]),
        0,
    )
    result = run(zchem, [*scaffold, "--groups", "-", "--assign", "-", "in.smi"])
    check("split --groups - --assign -", result.returncode == 0 and len(result.stdout.splitlines()) == 6, result.stderr)

    # split --method time: a number or a day of the calendar on every line.
    time_split = ["split", "--method", "time", "--column", "3", "--frac", "0.5,0.5"]
    for field, line in (
        ("2024-99-01", 3),
        ("2023-02-29", 3),
        ("2024-04-31", 3),
        ("2024-01-01x", 3),
        ("2024-01-01-05", 3),
        ("2024-01-01T25:00", 3),
        ("nan", 3),
    ):
        rows = f"CCO\ta\t2025-01-01\n\nCCC\tb\t{field}\n"
        Path("dates.smi").write_text(rows)
        for output in (["--assign", "-"], ["--assign", "dates.tsv"], ["-o", "dates"]):
            result = run(zchem, [*time_split, *output, "dates.smi"])
            name = f"split --method time with {field} ({' '.join(output)})"
            expect(name, result, 1, f"line {line}: column 3 holds '{field}'")
            check(
                name + " writes nothing",
                result.stdout == "" and [str(f) for f in Path(".").glob("dates*")] == ["dates.smi"],
                result.stdout,
            )
    result = run(zchem, [*time_split, "--assign", "-"], stdin="CCO a 5\nCCC b 2024-01-01\nCCN c 7\n")
    expect("split --method time with numbers and dates", result, 1, "numbers (line 1: '5') and dates (line 2")
    result = run(
        zchem,
        [*time_split, "--assign", "-"],
        stdin="CCO\ta\t2024-02-29\nCCC\tb\t2023\nCCN\tc\t2024-02-28T23:59\nCCCC\td\t2024/03\n",
    )
    check(
        "split --method time orders dates",
        result.returncode == 0
        and [row.rsplit("\t", 1)[1] for row in result.stdout.splitlines()] == ["test", "train", "train", "test"],
        result.stdout + result.stderr,
    )

    # dataset filter: NaN is no bound of a range, alone or in an interval.
    for value in ("nan", "NaN", "nan:10", "1:nan", "nan:", ":nan", "3:1", "x", ""):
        for name in ("heavy", "MolWt"):
            result = run(zchem, ["dataset", "filter", "--desc", f"{name}={value}"], stdin="CCO\n")
            expect(f"dataset filter --desc {name}={value}", result, 1, f"invalid range '{value}'")
            check(f"dataset filter --desc {name}={value} writes nothing", result.stdout == "", result.stdout)
    for value, kept in (("3", 1), ("4", 0), ("2:3", 1), (":2", 0), ("3:", 1), ("inf", 0)):
        result = run(zchem, ["dataset", "filter", "--desc", f"heavy={value}"], stdin="CCO\n")
        check(
            f"dataset filter --desc heavy={value}",
            result.returncode == 0 and len(result.stdout.splitlines()) == kept,
            result.stdout + result.stderr,
        )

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
    Path("big.tsv").write_text("smiles\tname\n" + "c1ccccc1O\tm\n" * 5_000)
    for command in (
        ["canon", "big.smi"],
        ["graph", "distances", "big.smi"],
        ["aromaticity", "--model", "mdl", "big.smi"],
        ["sdf", "from-table", "--smiles-column", "smiles", "big.tsv"],
        ["featurize", "--spec", "maccs", "--format", "csv", "big.smi"],
    ):
        proc = subprocess.Popen(
            [str(zchem), *command],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        assert proc.stdout is not None and proc.stderr is not None
        proc.stdout.readline()
        proc.stdout.close()
        err = proc.stderr.read().decode()
        code = proc.wait(timeout=300)
        check(
            f"{' '.join(command)} into a closed pipe", code == 141 and err == "", f"exit {code}, stderr {err[:200]!r}"
        )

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
    # A feature map file that does not parse is a message, not a crash.
    Path("bad.fm").write_text("ScoreMode=All\nBeginParams\n  family=Donor radius=x\n")
    for arguments in (["score", "--map", "bad.fm", "in.sdf"], ["write", "--map", "bad.fm"]):
        result = run(zchem, ["featmap", *arguments])
        expect(f"featmap {arguments[0]} --map with a malformed file", result, 1, "bad.fm:3:")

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
    # jazzy: three records in, three lines out; a record without hydrogen
    # atoms is reported and written empty.
    result = run(zchem, ["jazzy", "in.sdf"])
    expect("jazzy on an embedded file", result, 0)
    check("jazzy writes a line per record", len(result.stdout.splitlines()) == 4, result.stdout[:300])
    flat = run(zchem, ["convert", "--out", "sdf", "in.smi"])
    result = run(zchem, ["jazzy"], stdin=flat.stdout)
    expect("jazzy without hydrogen atoms", result, 2, "hydrogens are not atoms")
    check("jazzy keeps the failed record's line", result.stdout.count("\n") == 4, result.stdout[:300])
    expect("jazzy with an unknown option", run(zchem, ["jazzy", "--smiles"]), 1, "unknown option")
    for command in ("usr", "rms", "orient", "addhs"):
        result = run(zchem, [command, "--help"])
        check(f"{command} --help has no --smiles-dialect", "--smiles-dialect" not in result.stdout)
    check("canon --help has --smiles-dialect", "--smiles-dialect" in run(zchem, ["canon", "--help"]).stdout)
    expect("rules FILE --all", run(zchem, ["rules", "in.smi", "--all"]), 0)
    expect("sim with too many arguments", run(zchem, ["sim", "a", "b", "c", "d"]), 1, "too many arguments")
    expect(
        "sdf fields with two inputs", run(zchem, ["sdf", "fields", "in.sdf", "in.sdf"]), 1, "more than one input file"
    )
    # sdf to-table: the row of a record that cannot be read has the header's
    # columns, with the fields named and with the fields found in the file.
    Path("table.tsv").write_text("smiles\tname\tID\tNOTE\nCCO\tethanol\t$$$$100\tplain\n")
    made = run(zchem, ["sdf", "from-table", "--smiles-column", "smiles", "--name-column", "name", "table.tsv"])
    Path("bad.sdf").write_text("bad\n$$$$\n" + made.stdout)
    for options in (["--fields", "ID,NOTE"], [], ["--fields", "ID,NOTE", "--no-header"]):
        result = run(zchem, ["sdf", "to-table", *options, "bad.sdf"])
        rows = result.stdout.splitlines()
        name = " ".join(["sdf to-table", *options])
        expect(name + " reports the bad record", result, 2, "record 1 (line 1)")
        check(
            name + " writes four cells in every row",
            len(rows) == (2 if "--no-header" in options else 3) and all(row.count("\t") == 3 for row in rows),
            result.stdout,
        )
        # A value that begins with $$$$ is not the end of its record.
        check(name + " keeps the value $$$$100", rows[-1:] == ["CCO\tethanol\t$$$$100\tplain"], result.stdout)
    result = run(zchem, ["sdf", "fields", "bad.sdf"])
    check("sdf fields counts two records", result.stdout == "ID\t1\nNOTE\t1\nrecords\t2\n", result.stdout)
    result = run(zchem, ["dataset", "dedupe", "in.smi"])
    expect("dataset dedupe summary", result, 0, "zchem dataset dedupe:")

    # fp: a generator option the fingerprint type does not read is refused.
    for options, message in (
        (["--type", "atompair", "--no-ring-membership"], "generator options of atompair"),
        (["--type", "torsion", "--no-bond-types"], "generator options of torsion"),
        (["--type", "atompair", "--redundant"], "generator options of atompair"),
        (["--ignore-atoms-field"], "--ignore-atoms-field does not apply to morgan"),
    ):
        expect(" ".join(["fp", *options]), run(zchem, ["fp", *options], stdin="CCO 0\n"), 1, message)

    # A last record that cannot be read (no $$$$ after it) is a failure of
    # the commands that pair the records of two files.
    Path("tail_bad.sdf").write_text(sdf + "bad\n")
    for command in (
        ["align", "--o3a", "--table", "tail_bad.sdf", "tail_bad.sdf"],
        ["rms", "tail_bad.sdf", "tail_bad.sdf"],
    ):
        expect(" ".join(command), run(zchem, command), 2, "record 4: InvalidMolfile")

    # inchi (a build with -Dinchi): a molecule the library refuses is a
    # failed line.
    if "without InChI" not in run(zchem, ["inchi"], stdin="C\n").stderr:
        result = run(zchem, ["inchi", "--key"], stdin="CCO a\n\nC b\n")
        expect("inchi with an empty molecule", result, 2, "line 2: EmptyMolecule")
        check("inchi keeps a line for it", len(result.stdout.splitlines()) == 3, result.stdout)

    # pick: a molecule is not picked twice.
    expect("pick --first 1,1", run(zchem, ["pick", "--n", "2", "--first", "1,1", "in.smi"]), 1, "line 1 given twice")

    # dataset dedupe --policy aggregate writes the mean into the column it
    # read, also after a name with a blank or an empty field.
    for text, row in (
        ("CCO\tethyl alcohol\t1.0\nOCC\tethanol\t3.0\n", "CCO\tethyl alcohol\t2"),
        ("CCO\t\t1.0\nOCC\tx\t3.0\n", "CCO\t\t2"),
    ):
        result = run(zchem, ["dataset", "dedupe", "--policy", "aggregate", "--column", "3"], stdin=text)
        check(
            f"dataset dedupe --policy aggregate on {text!r}", result.stdout == row + "\n", result.stdout + result.stderr
        )

    # conformers cluster: -o and --matrix may not be one file.
    for matrix in ("same.out", "./same.out"):
        command = ["conformers", "cluster", "in.sdf", "-o", "same.out", "--matrix", matrix]
        expect(" ".join(command), run(zchem, command), 1, "the same file")
        check(" ".join(command) + " writes nothing", not Path("same.out").exists())

    # An adduct option that cannot be read is a usage error.
    for command in (
        ["isotopes", "--adduct", "[M+Q]+", "C6H6"],
        ["formula-search", "--adduct", "bogus", "--mass", "78.04"],
    ):
        expect(" ".join(command), run(zchem, command), 1, "invalid adduct")

    # formula-search --pattern: peaks with a positive finite m/z and a
    # finite intensity that is not negative.
    for pattern in ("nan:1", "78.05:inf", "78.05:100,79.05:-5", "-78:100"):
        command = ["formula-search", "--mass", "78.04695", "--pattern", pattern]
        expect(" ".join(command), run(zchem, command), 1, "invalid --pattern")

    # A missing input: the message, and nothing on standard output (no
    # header).
    for command in (
        ["rings", "missing.smi"],
        ["rings", "--pucker", "missing.sdf"],
        ["npscore", "missing.smi"],
        ["esol", "missing.smi"],
        ["complexity", "missing.smi"],
        ["rules", "--all", "missing.smi"],
    ):
        result = run(zchem, command)
        expect(" ".join(command), result, 1, "missing")
        check(" ".join(command) + " writes no header", result.stdout == "", result.stdout)

    # index search: a missing queries file, no header either.
    expect("index build for search", run(zchem, ["index", "build", "-o", "search.zfp", "in.smi"]), 0)
    result = run(zchem, ["index", "search", "search.zfp", "--queries", "missing.smi"])
    expect("index search --queries missing.smi", result, 1, "missing")
    check("index search --queries missing.smi writes no header", result.stdout == "", result.stdout)

    # featmap: a reference record left out is a failure too.
    for command in (
        ["featmap", "write", "--ref", "tail_bad.sdf"],
        ["featmap", "score", "--ref", "tail_bad.sdf", "in.sdf"],
    ):
        expect(" ".join(command), run(zchem, command), 2, "reference records skipped")

    # rxn convert: the fraction options name themselves and refuse NaN.
    for option in ("--remove-unmapped", "--remove-unmapped-products"):
        for value in ("x", "nan"):
            command = ["rxn", "convert", option, value]
            expect(" ".join(command), run(zchem, command, stdin="CC>>CO\n"), 1, option + " needs a fraction")

    # featurize --skip-header: rows count from the first line after the
    # header (failures, rows file, validity mask).
    Path("fh.smi").write_text("smiles name\nCCO a\nXX b\nCC c\n")
    result = run(zchem, ["featurize", "--spec", "maccs", "--skip-header", "-o", "fh.npy", "fh.smi"])
    expect("featurize --skip-header with a bad row", result, 2, "first: line 3")
    rows = [line.split("\t")[:3] for line in Path("fh.rows.tsv").read_text().splitlines()[1:]]
    check(
        "featurize --skip-header rows",
        rows == [["0", "a", "ok"], ["1", "b", "InvalidSmiles"], ["2", "c", "ok"]],
        repr(rows),
    )
    check("featurize --skip-header failures", '"failures": [1]' in Path("fh.json").read_text())
    check("featurize --skip-header mask", list(Path("fh.valid.npy").read_bytes()[-3:]) == [1, 0, 1])

    # embed --core: the reference may not be the -o file.
    for core in ("in.sdf", "./in.sdf"):
        command = ["embed", "--core", core, "-o", "in.sdf", "in.smi"]
        expect(" ".join(command), run(zchem, command), 1, "is an input file")
        check(" ".join(command) + " keeps the reference", Path("in.sdf").read_bytes() == sdf.encode())

    # depict --reaction: a branch at the end of a component is kept.
    for reaction in ("CC(C)>>CC(C)O", "(CC(C).O)>>CC(C)O", "(CO)>>C=O"):
        expect(f"depict --reaction {reaction}", run(zchem, ["depict", "--reaction", reaction]), 0)

    # match --query-mol: a line that cannot be read gives status 2, as
    # plain match.
    Path("q.mol").write_text(
        "\n  zchem\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n"
        "    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n"
    )
    for command in (["match", "--query-mol", "q.mol"], ["match", "[#8]"]):
        result = run(zchem, command, stdin="C1CC bad\nCCO ok\n")
        expect(" ".join(command) + " with a bad line", result, 2, "line 1")
        check(" ".join(command) + " output", result.stdout == "CCO ok\n", result.stdout)

    # depict --molfile: a molecule a Molfile cannot hold is a failed line.
    for threads in ("1", "2"):
        command = ["depict", "--molfile", "--threads", threads]
        result = run(zchem, command, stdin="C$C x\nCC y\n")
        expect(" ".join(command) + " with a quadruple bond", result, 2, "line 1: bond order")
        check(" ".join(command) + " writes the other", result.stdout.count("$$$$") == 1, result.stdout)

    # fp --type e3fp --size: a power of two up to 2^32.
    for size in ("0", "3", str(2**33)):
        command = ["fp", "--type", "e3fp", "--size", size, "in.sdf"]
        expect(" ".join(command), run(zchem, command), 1, "power of two")

    expect("sasa --points 0", run(zchem, ["sasa", "--points", "0", "in.sdf"]), 1, "--points")

    # deepsmiles --decode reads the decoded SMILES in the dialect given.
    raw = run(zchem, ["deepsmiles", "--raw"], stdin="C[S@+]1CCCC1C\n").stdout
    for dialect in ("opensmiles", "rdkit"):
        decoded = run(zchem, ["deepsmiles", "--decode", "--smiles-dialect", dialect], stdin=raw).stdout
        expected = run(zchem, ["canon", "--smiles-dialect", dialect], stdin="C[S@+]1CCCC1C\n").stdout
        check(f"deepsmiles --decode --smiles-dialect {dialect}", decoded == expected, decoded + expected)

    expect(
        "embed --distance 0,1,inf,inf", run(zchem, ["embed", "--distance", "0,1,inf,inf"], stdin="CCO\n"), 1, "distance"
    )
    expect("embed --distance 0,1,1,inf", run(zchem, ["embed", "--distance", "0,1,1,inf"], stdin="CCO\n"), 0)

    for command in (
        ["match", "in.smi", "in.smi", "--query-mol", "q.mol"],
        ["match", "--query-mol", "q.mol", "in.smi", "in.smi"],
    ):
        expect(" ".join(command), run(zchem, command), 1, "too many arguments")

    # Float options refuse values that are not finite numbers.
    for command in (
        ["rascal-cluster", "--cutoff", "nan"],
        ["rascal", "--threshold", "nan", "CCO"],
        ["fraggle", "--tversky-threshold", "inf", "CCO"],
        ["featmap", "merge", "--tol", "nan"],
    ):
        expect(" ".join(command), run(zchem, command, stdin="CCO\n"), 1, "invalid value")

    # Options a command does not use are refused with a usage error (issue 214).
    for command, message in (
        # smarts --from-mol / --smarts
        (["smarts", "--from-mol", "q.mol", "--smarts"], "cannot be combined"),
        (["smarts", "--from-mol", "q.mol", "--adjust", "default"], "cannot be combined"),
        (["smarts", "--from-mol", "q.mol", "--smiles-dialect", "rdkit"], "does not apply"),
        (["smarts", "--from-mol", "q.mol", "in.smi"], "no positional input file"),
        (["smarts", "--from-mol", "q.mol", "--bogus"], "unknown option"),
        (["smarts", "--smarts", "--smiles-dialect", "rdkit"], "does not apply"),
        # mordred --3d / --names
        (["mordred", "--3d", "--threads", "2", "in.sdf"], "--threads does not apply"),
        (["mordred", "--3d", "--smiles-dialect", "rdkit", "in.sdf"], "--smiles-dialect does not apply"),
        (["mordred", "--3d", "--lenient", "in.sdf"], "--lenient does not apply"),
        (["mordred", "--names", "--threads", "2"], "--threads does not apply"),
        (["mordred", "--names", "in.smi"], "takes no input file"),
        # brics-build, molzip, enumerate
        (["brics-build", "--label", "isotope"], "unknown option"),
        (["brics-build", "--max", "10"], "unknown option"),
        (["molzip", "--max-depth", "2"], "unknown option"),
        (["molzip", "--partial"], "unknown option"),
        (["molzip", "--max", "10"], "unknown option"),
        (["enumerate", "--label", "isotope"], "unknown option"),
        (["enumerate", "--limit", "5"], "unknown option"),
        (["enumerate", "--no-uniquify"], "unknown option"),
        # desc3d-vec, sasa, dclv
        (["dclv", "--points", "50", "in.sdf"], "unknown option"),
        (["dclv", "--per-atom", "in.sdf"], "unknown option"),
        (["dclv", "--threshold", "0.01", "in.sdf"], "unknown option"),
        (["desc3d-vec", "--type", "rdf", "--probe", "1.4", "in.sdf"], "unknown option"),
        (["desc3d-vec", "--type", "rdf", "--points", "50", "in.sdf"], "unknown option"),
        (["desc3d-vec", "--type", "rdf", "--per-atom", "in.sdf"], "unknown option"),
        (["desc3d-vec", "--type", "rdf", "--threshold", "0.01", "in.sdf"], "applies to --type whim only"),
        (["desc3d-vec", "--type", "whim", "--precision", "3", "in.sdf"], "applies to --type getaway only"),
        (["desc3d-vec", "--type", "rdf", "--add-hs", "in.sdf"], "applies to --type autocorr2d only"),
        (["sasa", "--threshold", "0.01", "in.sdf"], "unknown option"),
        (["sasa", "--add-hs", "in.sdf"], "unknown option"),
        # 3D fp types
        (["fp", "--type", "gobbi3d", "--size", "1024", "in.sdf"], "applies to e3fp"),
        (["fp", "--type", "atompair3d", "--level", "3", "in.sdf"], "applies to e3fp"),
        (["fp", "--type", "e3fp", "--bins", "0-2,2-5", "in.sdf"], "applies to gobbi3d and pharm3d"),
        (["fp", "--type", "pharm3d", "--no-triangle-prune", "in.sdf"], "applies to gobbi3d"),
        (["fp", "--type", "e3fp", "--charges", "mmff94", "in.sdf"], "applies to electroshape"),
        (["fp", "--type", "electroshape", "--format", "counts", "in.sdf"], "--format does not apply"),
        (["fp", "--type", "electroshape", "--conformers", "each", "in.sdf"], "--conformers does not apply"),
        # rxn subcommands
        (["rxn", "roles", "--to", "smiles"], "unknown option"),
        (["rxn", "roles", "--from", "rxn"], "unknown option"),
        (["rxn", "convert", "--mapped-only"], "unknown option"),
        (["rxn", "convert", "--structural"], "unknown option"),
        (["rxn", "convert", "--drop-unmapped"], "--drop-unmapped needs"),
        (["rxn", "convert", "--to", "smiles", "--separate-agents"], "--separate-agents applies to"),
        (["rxn", "convert", "--to", "rxn", "--no-canonical"], "--no-canonical applies to"),
        (["rxn", "fp", "--bit-ratio", "0.2"], "--bit-ratio applies to --structural"),
        (["rxn", "fp", "--structural", "--weights", "1,1"], "--weights applies to difference"),
        (["rxn", "balance", "--no-maps"], "unknown option"),
        (["rxn", "balance", "--no-agents"], "unknown option"),
        (
            ["rxn", "enumerate", "--reaction", "[C:1]>>[C:1]", "--strategy", "cartesian", "--seed", "7"],
            "--seed applies",
        ),
        (["rxn", "convert", "r.smi", "r.smi"], "more than one input file"),
        # dataset subcommands
        (["dataset", "dedupe", "--column", "2", "in.smi"], "applies to --policy aggregate"),
        (["dataset", "dedupe", "--agg", "median", "in.smi"], "applies to --policy aggregate"),
        (["dataset", "dedupe", "--tol", "0.5", "in.smi"], "applies to --policy aggregate"),
        (["dataset", "dedupe", "--rel", "in.smi"], "applies to --policy aggregate"),
        (["dataset", "dedupe", "--policy", "aggregate", "--column", "2", "--rel", "in.smi"], "--rel needs --tol"),
        (["dataset", "dedupe", "--policy", "aggregate", "--column", "2", "--tol", "-1", "in.smi"], "--tol needs"),
        (["dataset", "filter", "--catalog-match", "in.smi"], "--catalog-match needs --catalog"),
        (["dataset", "sort", "--by", "MolWt", "--column", "0", "in.smi"], "--column must be at least 1"),
        (["dataset", "sample", "--n", "2", "--radius", "3", "in.smi"], "apply to --method diverse"),
        (["dataset", "sample", "--n", "2", "--size", "512", "in.smi"], "apply to --method diverse"),
        # featmap subcommands
        (["featmap", "score", "--ref", "in.sdf", "--metric", "distance", "in.sdf"], "unknown option"),
        (["featmap", "write", "--ref", "in.sdf", "--tol", "1.0"], "unknown option"),
        (["featmap", "merge", "--ref", "in.sdf", "--metric", "distance"], "unknown option"),
        (
            ["featmap", "merge", "--map", "bad.fm", "--map2", "bad.fm", "--metric", "distance", "--method", "average"],
            "--method does not apply",
        ),
        (["featmap", "score", "--map", "bad.fm", "--mode", "best", "in.sdf"], "applies to --ref only"),
        (["featmap", "write", "--map", "bad.fm", "--radius", "2.0"], "applies to --ref only"),
        (["featmap", "write", "--map", "bad.fm", "--family", "Donor"], "applies to --ref only"),
    ):
        expect(" ".join(command), run(zchem, command, stdin="CCO\n"), 1, message)


if __name__ == "__main__":
    sys.exit(main())
