#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# ///
"""Unit tests and cross-platform determinism on Linux, from a macOS host.

Cross-compiles the unit tests (`zig build test-bin`) and the command line
tool for `ARCH-linux-musl`, runs the tests in a minimal container (Docker,
`alpine` by default) and compares the output of a set of commands on a
sample of a SMILES file between the host build and the Linux build, byte for
byte: standard output, standard error and exit status. Every architecture
the Docker daemon can run is checked; on an arm64 Mac `x86_64` runs under
emulation, several times slower (`--x86-sample` keeps that part small).

The commands (`COMMANDS`) include `zchem embed`, which is deterministic by
design (`src/forcefield/detmath.zig`), and descriptors that go through
`src/libm.zig`. With `--inchi PATH` the tests and the tools are built with
the IUPAC InChI library (which links the C library) and `zchem inchi` is
compared too.

Under emulation (x86_64 on an arm64 Mac, qemu-user) the test build without
the C library hangs in a thread-pool test (in every run so far; they pass
natively on aarch64 and, linked with libc, under emulation; a Debug build
even crashes in Zig's TLS set-up there), so such a hang is reported but does
not fail the check. A run is killed after `--test-timeout` seconds.

Differences in a tab-separated table are summarized per column. A source
line using `@exp`, `@log`, `@sin`, `@cos` and friends or `std.math.pow`,
`log2`, `log10` outside `src/libm.zig` and `src/forcefield/detmath.zig` is
reported first: those give platform-dependent bits.

Usage:
    uv run scripts/check_linux.py work/ccd_openeye.smi
    uv run scripts/check_linux.py work/ccd_openeye.smi --inchi ~/ghq/github.com/IUPAC-InChI/InChI
    uv run scripts/check_linux.py work/ccd_openeye.smi --arch aarch64 --skip-tests

Build products and outputs go to work/linux/. Exit status 1 when a test
fails, an output differs or a stray builtin is found.
"""

from __future__ import annotations

import argparse
import os
import platform
import re
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# Each entry: (name, arguments). The input file is appended.
COMMANDS = [
    ("canon", ["canon"]),
    ("canon_cx", ["canon", "--cx"]),
    ("desc", ["desc"]),
    ("desc_rdkit", ["desc", "--rdkit"]),
    ("mordred", ["mordred"]),
    ("fp", ["fp"]),
    ("fp_rdkit", ["fp", "--type", "rdkit"]),
    ("fp_mhfp", ["fp", "--type", "mhfp"]),
    ("sascore", ["sascore"]),
    ("embed", ["embed"]),
    ("embed_etkdg", ["embed", "--torsions", "etkdg_v3"]),
]
SLOW = {"embed", "embed_etkdg"}

PLATFORMS = {"aarch64": "linux/arm64", "x86_64": "linux/amd64"}

BUILTIN = re.compile(r"@(exp|exp2|log|log2|log10|sin|cos|tan)\(|\bmath\.(pow|log2|log10)\(")
BUILTIN_ALLOWED = {"src/libm.zig", "src/forcefield/detmath.zig"}


def run(cmd: list[str], **kw) -> subprocess.CompletedProcess:
    print("+", " ".join(str(c) for c in cmd), file=sys.stderr, flush=True)
    return subprocess.run(cmd, **kw)


def stray_builtins() -> list[str]:
    found = []
    for path in sorted((ROOT / "src").rglob("*.zig")):
        rel = path.relative_to(ROOT).as_posix()
        if rel in BUILTIN_ALLOWED:
            continue
        for n, line in enumerate(path.read_text().splitlines(), 1):
            code = line.split("//", 1)[0]
            if BUILTIN.search(code):
                found.append(f"{rel}:{n}: {line.strip()}")
    return found


def docker_can_run(arch: str, image: str) -> bool:
    r = subprocess.run(
        ["docker", "run", "--rm", "--platform", PLATFORMS[arch], image, "uname", "-m"],
        capture_output=True,
        text=True,
    )
    return r.returncode == 0 and r.stdout.strip() == arch


def zig_build(prefix: Path, steps: list[str], optimize: str, target: str | None, inchi: str | None) -> None:
    cmd = ["zig", "build", *steps, f"-Doptimize={optimize}", "-p", str(prefix)]
    if target:
        cmd.append(f"-Dtarget={target}")
    if inchi:
        cmd.append(f"-Dinchi={inchi}")
    r = run(cmd, cwd=ROOT)
    if r.returncode != 0:
        sys.exit(f"build failed: {' '.join(cmd)}")


def run_tests(arch: str, bindir: Path, image: str, label: str, timeout: int) -> int | None:
    # The container's own `timeout` cannot be trusted under emulation, so the
    # container is named and killed from here.
    name = f"zchem-check-{arch}-{os.getpid()}"
    log = bindir.parent / "tests.log"
    cmd = ["docker", "run", "--rm", "--name", name, "--platform", PLATFORMS[arch], "-v", f"{bindir}:/z:ro"]
    cmd += ["-w", "/tmp", image, "/z/zchem-test"]
    print("+", " ".join(cmd), file=sys.stderr, flush=True)
    with open(log, "w") as f:
        proc = subprocess.Popen(cmd, stdout=f, stderr=subprocess.STDOUT)
        try:
            status: int | None = proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            subprocess.run(["docker", "kill", name], capture_output=True)
            proc.wait()
            status = None
    out = log.read_text(errors="replace")
    summary = next((l for l in reversed(out.splitlines()) if "passed;" in l), "no summary line")
    bad = [l for l in out.splitlines() if "...FAIL" in l or "panic" in l]
    print(f"tests {label}: {summary} (exit {status})")
    if status is None:
        last = out.splitlines()[-1] if out else ""
        print(f"    hung: killed after {timeout} s; last test started: {last[:150]}")
    for l in bad[:20]:
        print("   ", l)
    print(f"    full output: {log}")
    return status


def sample_file(src: Path, n: int, dest: Path) -> int:
    lines = src.read_text().splitlines(keepends=True)
    step = max(1, len(lines) // n) if n else 1
    picked = lines[step - 1 :: step][:n] if n else lines
    dest.write_text("".join(picked))
    return len(picked)


def host_outputs(zchem: Path, sample: Path, outdir: Path, commands, threads: int) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    for name, args in commands:
        with open(outdir / f"{name}.out", "wb") as o, open(outdir / f"{name}.err", "wb") as e:
            r = run([str(zchem), *args, "--threads", str(threads), str(sample)], stdout=o, stderr=e)
        (outdir / f"{name}.status").write_text(f"{r.returncode}\n")


def container_outputs(
    arch: str, image: str, bindir: Path, sample: Path, outdir: Path, commands, threads: int, emulated: bool = False
) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    # Under emulation about one start in a hundred of a static Zig binary
    # dies of a signal before it does anything (`zchem --help` too, on every
    # revision tried), so a run killed by a signal there is repeated.
    attempts = 4 if emulated else 1
    lines = ["set -u"]
    for name, args in commands:
        quoted = " ".join(f"'{a}'" for a in args)
        lines.append(
            f"n=0; while :; do n=$((n+1));"
            f" /z/zchem {quoted} --threads {threads} /data/{sample.name} > /out/{name}.out 2> /out/{name}.err;"
            f" s=$?; if [ $s -lt 128 ] || [ $n -ge {attempts} ]; then break; fi;"
            f" echo '{name}: killed by a signal (status '$s'), run again' >&2; done;"
            f" echo $s > /out/{name}.status"
        )
    (outdir / "run.sh").write_text("\n".join(lines) + "\n")
    r = run(
        [
            "docker",
            "run",
            "--rm",
            "--platform",
            PLATFORMS[arch],
            "-v",
            f"{bindir}:/z:ro",
            "-v",
            f"{sample.parent}:/data:ro",
            "-v",
            f"{outdir}:/out",
            image,
            "sh",
            "/out/run.sh",
        ]
    )
    if r.returncode != 0:
        sys.exit(f"container run failed for {arch}")


def describe_difference(name: str, a: bytes, b: bytes, limit: int = 5) -> list[str]:
    la = a.decode(errors="replace").splitlines()
    lb = b.decode(errors="replace").splitlines()
    notes = []
    if len(la) != len(lb):
        notes.append(f"{len(la)} lines on the host, {len(lb)} on Linux")
    differing = [i for i in range(min(len(la), len(lb))) if la[i] != lb[i]]
    notes.append(f"{len(differing)} differing lines")
    header = la[0].split("\t") if la and "\t" in la[0] else None
    if header and lb and la[0] == lb[0]:
        per_column: Counter[str] = Counter()
        example: dict[str, str] = {}
        for i in differing:
            ca, cb = la[i].split("\t"), lb[i].split("\t")
            for k, (x, y) in enumerate(zip(ca, cb)):
                if x != y:
                    col = header[k] if k < len(header) else f"#{k}"
                    per_column[col] += 1
                    example.setdefault(col, f"line {i + 1}: {x} / {y}")
        for col, count in per_column.most_common(limit * 4):
            notes.append(f"  {col}: {count} ({example[col]})")
    else:
        for i in differing[:limit]:
            notes.append(f"  line {i + 1}: {la[i][:100]!r} / {lb[i][:100]!r}")
    return notes


def compare(host: Path, linux: Path, commands) -> int:
    failures = 0
    for name, _ in commands:
        diffs = []
        for ext in ("out", "err", "status"):
            a = (host / f"{name}.{ext}").read_bytes()
            b = (linux / f"{name}.{ext}").read_bytes()
            if a != b:
                diffs.append((ext, a, b))
        size = (host / f"{name}.out").stat().st_size
        if not diffs:
            print(f"  {name:14s} identical ({size} bytes)")
            continue
        failures += 1
        print(f"  {name:14s} DIFFERENT in {', '.join(d[0] for d in diffs)}")
        for ext, a, b in diffs:
            for note in describe_difference(name, a, b):
                print(f"      {ext}: {note}")
    return failures


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("smiles", type=Path, help="SMILES file to sample")
    ap.add_argument("--sample", type=int, default=1000, help="molecules for the comparisons (default 1000)")
    ap.add_argument(
        "--x86-sample", type=int, default=300, help="molecules for x86_64 under emulation (default 300; 0: --sample)"
    )
    ap.add_argument("--arch", default="aarch64,x86_64", help="architectures to try (default aarch64,x86_64)")
    ap.add_argument("--image", default="alpine:3.20", help="container image (default alpine:3.20)")
    ap.add_argument("--inchi", help="IUPAC InChI source tree: build with -Dinchi and also compare zchem inchi")
    ap.add_argument("--skip-tests", action="store_true", help="only the determinism comparisons")
    ap.add_argument("--skip-compare", action="store_true", help="only the unit tests")
    ap.add_argument("--skip-build", action="store_true", help="reuse the binaries under work/linux")
    ap.add_argument("--threads", type=int, default=0, help="--threads for every command (default 0: all cores)")
    ap.add_argument(
        "--test-timeout", type=int, default=900, help="seconds before a unit test run is killed (default 900)"
    )
    ap.add_argument("--fast", action="store_true", help="leave out the embed commands")
    args = ap.parse_args()
    sys.stdout.reconfigure(line_buffering=True)

    if shutil.which("docker") is None:
        sys.exit("docker is not on PATH")
    work = ROOT / "work" / "linux"
    work.mkdir(parents=True, exist_ok=True)
    inchi = str(Path(args.inchi).expanduser().resolve()) if args.inchi else None
    suffix = "-inchi" if inchi else ""
    failed = False

    stray = stray_builtins()
    if stray:
        failed = True
        print(f"transcendental builtins outside src/libm.zig ({len(stray)}):")
        for s in stray:
            print("   ", s)
    else:
        print("no transcendental builtins outside src/libm.zig and src/forcefield/detmath.zig")

    archs = []
    for arch in args.arch.split(","):
        if arch not in PLATFORMS:
            sys.exit(f"unknown architecture {arch}")
        if docker_can_run(arch, args.image):
            archs.append(arch)
        else:
            print(f"{arch}: Docker cannot run {PLATFORMS[arch]} containers here, skipped")
    if not archs:
        sys.exit("no architecture to test")

    commands = [c for c in COMMANDS if not (args.fast and c[0] in SLOW)]
    if inchi:
        commands.append(("inchi", ["inchi"]))

    host_prefix = work / f"host{suffix}"
    if not args.skip_build:
        if not args.skip_compare:
            zig_build(host_prefix, ["install"], "ReleaseFast", None, inchi)
        for arch in archs:
            target = f"{arch}-linux-musl"
            steps = []
            if not args.skip_compare:
                zig_build(work / f"{arch}{suffix}", ["install"], "ReleaseFast", target, inchi)
            if not args.skip_tests:
                steps.append("test-bin")
                # Tests in ReleaseSafe: the safety checks stay, the run is fast.
                zig_build(work / f"{arch}{suffix}-test", steps, "ReleaseSafe", target, inchi)
                if inchi:
                    zig_build(work / f"{arch}-test", steps, "ReleaseSafe", target, None)

    if not args.skip_tests:
        for arch in archs:
            emulated = arch != {"arm64": "aarch64", "amd64": "x86_64"}.get(platform.machine(), platform.machine())
            variants = [(work / f"{arch}{suffix}-test", f"{arch}{' with InChI' if inchi else ''}", bool(inchi))]
            if inchi:
                variants.append((work / f"{arch}-test", arch, False))
            for prefix, label, libc in variants:
                status = run_tests(arch, prefix / "bin", args.image, label, args.test_timeout)
                if status is None and emulated and not libc:
                    # Known: under qemu-user, x86_64 builds without the C
                    # library (Zig's own threads and TLS set-up) hang in the
                    # thread-pool tests, and Debug builds crash
                    # in TLS initialization; with InChI (libc) they pass.
                    print("    (a hang under emulation without libc: informational, see the script)")
                elif status != 0:
                    failed = True

    if not args.skip_compare:
        print(f"host: {platform.system()} {platform.machine()}")
        host_done: set[int] = set()
        for arch in archs:
            n = args.sample
            if arch == "x86_64" and platform.machine() in ("arm64", "aarch64") and args.x86_sample:
                n = min(n, args.x86_sample)
            sample = work / f"sample{n}.smi"
            count = sample_file(args.smiles, n, sample)
            host_out = work / f"out-host{suffix}-{n}"
            if n not in host_done:
                host_outputs(host_prefix / "bin" / "zchem", sample, host_out, commands, args.threads)
                host_done.add(n)
            linux_out = work / f"out-{arch}{suffix}-{n}"
            emulated = arch != {"arm64": "aarch64", "amd64": "x86_64"}.get(platform.machine(), platform.machine())
            container_outputs(
                arch, args.image, work / f"{arch}{suffix}" / "bin", sample, linux_out, commands, args.threads, emulated
            )
            print(f"{arch}: {count} molecules, host against Linux")
            if compare(host_out, linux_out, commands):
                failed = True

    print("check failed" if failed else "check passed")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
