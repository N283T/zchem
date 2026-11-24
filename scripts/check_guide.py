#!/usr/bin/env python3
"""Check the user guide in docs/guide: every example is run or compared.

Two kinds of example are checked, plus links:

1. Console blocks.  A fenced block whose info string starts with `console`
   holds commands and their expected output:

       ```console
       $ echo 'OC(=O)[C@H](C)N alanine' | zchem canon
       C[C@H](N)C(=O)O alanine
       ```

   Each line that starts with "$ " is a command, run with `sh -c`; a command
   ending in a backslash continues on the next line.  What follows a command
   up to the next one is the expected output (standard output and standard
   error together) and must match exactly.  A last line `...` allows the
   real output to go on; the lines before it must still match.  All commands
   of one Markdown file run in order in one temporary directory that starts
   as a copy of docs/guide/examples/ (without its zig/ directory), with
   `zchem` taken from --bin on PATH.  A block that needs the InChI library
   says so in its info string (```console inchi) and is skipped when this
   zchem build has none; likewise `lib` (needs `zig build lib`, for the C
   and Python examples) and `wasm` (needs `zig build wasm`; zchem.js and
   zchem.wasm are copied into the temporary directory).  The environment
   has ZCHEM_ROOT (this checkout), PYTHONPATH with python/ and
   ZCHEM_LIBRARY set.

2. Excerpts.  A comment `<!-- zig: examples/zig/NAME.zig#REGION -->` (or
   `<!-- file: PATH#REGION -->` for other languages) followed by a fenced
   block.  The block must equal the lines between
   `// region: REGION` and `// endregion` in that file (the common
   indentation removed).  The files themselves are compiled and run by
   `zig build test-guide`; this script checks that all.zig imports each of
   them and that each is used by a page.

3. Relative links between the Markdown pages point at files that exist.

Use --update to rewrite the expected output and the excerpts in place from
the real output and the source files (then read the diff). A block whose
expected output is only `...` is filled with the whole output.
"""

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
GUIDE = ROOT / "docs" / "guide"
EXAMPLES = GUIDE / "examples"
ZIG_DIR = EXAMPLES / "zig"

FENCE = re.compile(r"^(\s*)```(\S*)\s*(.*)$")
ZIG_REF = re.compile(r"^<!-- (?:zig|file): (\S+?)#(\S+) -->\s*$")
LINK = re.compile(r"\]\(([^)\s]+)\)")


class Block:
    def __init__(self, kind, start, end, info, lines):
        self.kind = kind  # "console" or "zig"
        self.start = start  # index of the line after the opening fence
        self.end = end  # index of the closing fence line
        self.info = info
        self.lines = lines
        self.ref = None  # for zig: (path, region)


def parse_blocks(text_lines):
    """Return the fenced blocks of kind console and zig (with a reference)."""
    blocks = []
    i = 0
    n = len(text_lines)
    while i < n:
        m = FENCE.match(text_lines[i])
        if not m:
            i += 1
            continue
        lang, info = m.group(2), m.group(3)
        j = i + 1
        while j < n and not text_lines[j].strip().startswith("```"):
            j += 1
        body = text_lines[i + 1 : j]
        if lang == "console":
            blocks.append(Block("console", i + 1, j, info.split(), body))
        elif i > 0:
            ref = ZIG_REF.match(text_lines[i - 1])
            if ref:
                b = Block("zig", i + 1, j, [], body)
                b.ref = (ref.group(1), ref.group(2))
                blocks.append(b)
        i = j + 1
    return blocks


def split_commands(body):
    """Split a console block into [(command, expected_lines)]."""
    items = []
    cur = None
    k = 0
    while k < len(body):
        line = body[k]
        if line.startswith("$ "):
            cmd = line[2:]
            while cmd.endswith("\\") and k + 1 < len(body):
                k += 1
                cmd = cmd[:-1] + "\n" + body[k]
            cur = [cmd, []]
            items.append(cur)
        elif cur is not None:
            cur[1].append(line)
        else:
            raise ValueError("console block must start with a '$ ' line")
        k += 1
    return items


def region_lines(path, region):
    src = (GUIDE / path).read_text().split("\n")
    out = []
    inside = False
    found = False
    for line in src:
        s = line.strip()
        if s in (f"// region: {region}", f"# region: {region}"):
            inside, found = True, True
            continue
        if inside and s in ("// endregion", "# endregion"):
            inside = False
            continue
        if inside:
            out.append(line)
    if not found:
        raise KeyError(f"{path}: no region '{region}'")
    indents = [len(x) - len(x.lstrip()) for x in out if x.strip()]
    cut = min(indents) if indents else 0
    return [x[cut:].rstrip() for x in out]


def inchi_available(env):
    p = subprocess.run(
        "echo C | zchem inchi", shell=True, env=env, capture_output=True, text=True
    )
    return p.returncode == 0


def capabilities(env):
    """What this build offers: inchi, lib (libzchem), wasm (zchem.wasm)."""
    caps = set()
    if inchi_available(env):
        caps.add("inchi")
    libs = sorted((ROOT / "zig-out" / "lib").glob("libzchem.*")) if (ROOT / "zig-out" / "lib").exists() else []
    shared = [x for x in libs if x.suffix in (".dylib", ".so", ".dll")]
    if shared:
        caps.add("lib")
        env["ZCHEM_LIBRARY"] = str(shared[0])
    env["ZCHEM_ROOT"] = str(ROOT)
    env["PYTHONPATH"] = str(ROOT / "python") + os.pathsep + env.get("PYTHONPATH", "")
    if (ROOT / "zig-out" / "wasm" / "zchem.wasm").exists():
        caps.add("wasm")
    return caps


def run_command(cmd, cwd, env):
    p = subprocess.run(
        cmd,
        shell=True,
        cwd=cwd,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=300,
    )
    out = p.stdout.rstrip("\n")
    return out.split("\n") if out else []


def compare(expected, actual):
    exp = list(expected)
    while exp and exp[-1] == "":
        exp.pop()
    if exp and exp[-1] == "...":
        head = exp[:-1]
        return actual[: len(head)] == head and len(actual) >= len(head)
    return exp == actual


def check_file(md, args, env, caps, stats):
    lines = md.read_text().split("\n")
    blocks = parse_blocks(lines)
    errors = []
    replacements = []  # (start, end, new_lines)
    work = Path(tempfile.mkdtemp(prefix="guide-"))
    try:
        for f in EXAMPLES.iterdir():
            if f.name == "zig":
                continue
            if f.is_dir():
                shutil.copytree(f, work / f.name)
            else:
                shutil.copy(f, work / f.name)
        if "wasm" in caps:
            for name in ("zchem.js", "zchem.wasm"):
                src = ROOT / "web" / name
                if not src.exists():
                    src = ROOT / "zig-out" / "wasm" / name
                shutil.copy(src, work / name)
        # Example projects name this checkout as `../zchem`.
        for zon in work.rglob("build.zig.zon"):
            zon.write_text(zon.read_text().replace('"../zchem"', f'"{ROOT}"'))
        for b in blocks:
            where = f"{md.relative_to(ROOT)}:{b.start}"
            if b.kind == "zig":
                path, region = b.ref
                stats["zig_refs"].add(path)
                try:
                    want = region_lines(path, region)
                except (KeyError, FileNotFoundError) as e:
                    errors.append(f"{where}: {e}")
                    continue
                have = [x.rstrip() for x in b.lines]
                stats["excerpts"] += 1
                if have != want:
                    if args.update:
                        replacements.append((b.start, b.end, want))
                    else:
                        errors.append(f"{where}: excerpt differs from {path}#{region}")
                continue
            if any(tag in ("inchi", "lib", "wasm") and tag not in caps for tag in b.info):
                stats["skipped"] += sum(1 for x in b.lines if x.startswith("$ "))
                continue
            try:
                items = split_commands(b.lines)
            except ValueError as e:
                errors.append(f"{where}: {e}")
                continue
            new_body = []
            for cmd, expected in items:
                actual = run_command(cmd, work, env)
                stats["commands"] += 1
                ok = compare(expected, actual)
                shown = cmd.replace("\n", "\\\n")
                new_body.append("$ " + shown)
                if args.update:
                    e = list(expected)
                    while e and e[-1] == "":
                        e.pop()
                    if e == ["..."]:
                        # A bare "..." asks for the real output.
                        new_body.extend(actual)
                    elif e and e[-1] == "...":
                        keep = len(e) - 1
                        new_body.extend(actual[:keep])
                        new_body.append("...")
                    else:
                        new_body.extend(actual)
                else:
                    new_body.extend(expected)
                if not ok and not args.update:
                    errors.append(
                        f"{where}: output differs for: $ {cmd}\n"
                        + "  expected:\n"
                        + "\n".join("    " + x for x in expected[:12])
                        + "\n  actual:\n"
                        + "\n".join("    " + x for x in actual[:12])
                    )
            if args.update and new_body != b.lines:
                replacements.append((b.start, b.end, new_body))
    finally:
        shutil.rmtree(work, ignore_errors=True)
    if args.update and replacements:
        for start, end, new in sorted(replacements, reverse=True):
            lines[start:end] = new
        md.write_text("\n".join(lines))
    return errors


def check_links(md):
    errors = []
    in_fence = False
    for no, line in enumerate(md.read_text().split("\n"), 1):
        if line.strip().startswith("```"):
            in_fence = not in_fence
        if in_fence:
            continue
        for target in LINK.findall(line):
            if re.match(r"^[a-z]+:", target) or target.startswith("#"):
                continue
            path = target.split("#")[0]
            if path and not (md.parent / path).exists():
                errors.append(f"{md.relative_to(ROOT)}:{no}: broken link {target}")
    return errors


def write_all_zig():
    """Regenerate all.zig: one import per example file, sorted."""
    names = sorted(f.name for f in ZIG_DIR.glob("*.zig") if f.name != "all.zig")
    body = "//! Every example of the guide, so that `zig build test-guide` runs them.\n//! Written by `scripts/check_guide.py --update`.\n\ntest {\n"
    body += "".join(f'    _ = @import("{n}");\n' for n in names)
    body += "}\n"
    (ZIG_DIR / "all.zig").write_text(body)


def check_zig_files(stats):
    errors = []
    all_zig = ZIG_DIR / "all.zig"
    imported = (
        set(re.findall(r'@import\("([^"]+\.zig)"\)', all_zig.read_text()))
        if all_zig.exists()
        else set()
    )
    for f in sorted(ZIG_DIR.glob("*.zig")):
        if f.name == "all.zig":
            continue
        if "test " not in f.read_text():
            errors.append(f"{f.relative_to(ROOT)}: no test block")
        if f.name not in imported:
            errors.append(f"{f.relative_to(ROOT)}: not imported by all.zig")
        if f"examples/zig/{f.name}" not in stats["zig_refs"]:
            errors.append(f"{f.relative_to(ROOT)}: not used by any page")
        stats["zig_files"] += 1
    for name in imported:
        if not (ZIG_DIR / name).exists():
            errors.append(f"all.zig imports missing {name}")
    return errors


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument(
        "--bin",
        default=str(ROOT / "zig-out" / "bin"),
        help="directory with the zchem binary",
    )
    ap.add_argument(
        "--update",
        action="store_true",
        help="rewrite expected output and excerpts in place",
    )
    ap.add_argument(
        "files", nargs="*", help="Markdown files (default: every page of docs/guide)"
    )
    args = ap.parse_args()

    env = dict(os.environ)
    env["PATH"] = str(Path(args.bin).resolve()) + os.pathsep + env.get("PATH", "")
    env["LC_ALL"] = "C"
    if not (Path(args.bin) / "zchem").exists():
        print(f"no zchem binary in {args.bin}; run `zig build` first", file=sys.stderr)
        return 2
    caps = capabilities(env)
    if args.update:
        write_all_zig()

    pages = [Path(f).resolve() for f in args.files] or sorted(GUIDE.glob("*.md"))
    stats = {
        "commands": 0,
        "excerpts": 0,
        "skipped": 0,
        "zig_files": 0,
        "zig_refs": set(),
    }
    errors = []
    for md in pages:
        errors += check_file(md, args, env, caps, stats)
        errors += check_links(md)
    if not args.files:
        errors += check_zig_files(stats)

    print(
        f"{len(pages)} pages, {stats['commands']} commands run, "
        f"{stats['excerpts']} Zig excerpts, {stats['zig_files']} Zig example files, "
        f"{stats['skipped']} commands skipped (needs InChI, libzchem or wasm build)"
    )
    for e in errors:
        print("FAIL " + e, file=sys.stderr)
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
