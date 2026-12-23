#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
"""Builds the Python wheels of zchem, one per platform, by cross-compiling.

    uv run scripts/build_wheels.py [--out dist] [--only TAG_SUBSTRING]

For each target, `zig build lib` cross-compiles the shared library (Zig
ships the C library headers of every target, so one machine builds them
all), and a wheel is written that holds the `python/zchem` package with
that library next to it. The package loads the library from its own
directory first, so an installed wheel needs nothing else.

The wheels are tagged `py3-none-<platform>`: the bindings use ctypes, not
the CPython ABI, so one wheel per platform serves every Python 3.
"""

from __future__ import annotations

import argparse
import base64
import hashlib
import subprocess
import sys
import tomllib
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# Zig target, platform tag, library file relative to the install prefix.
TARGETS = [
    ("x86_64-linux-gnu.2.17", "manylinux_2_17_x86_64.manylinux2014_x86_64", "lib/libzchem.so"),
    ("aarch64-linux-gnu.2.17", "manylinux_2_17_aarch64.manylinux2014_aarch64", "lib/libzchem.so"),
    ("x86_64-macos.11.0", "macosx_11_0_x86_64", "lib/libzchem.dylib"),
    ("aarch64-macos.11.0", "macosx_11_0_arm64", "lib/libzchem.dylib"),
    ("x86_64-windows-gnu", "win_amd64", "bin/zchem.dll"),
]


def record_line(name: str, data: bytes) -> str:
    digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()
    return f"{name},sha256={digest},{len(data)}"


def metadata(project: dict) -> str:
    lines = [
        "Metadata-Version: 2.4",
        f"Name: {project['name']}",
        f"Version: {project['version']}",
        f"Summary: {project['description']}",
        f"Requires-Python: {project['requires-python']}",
        f"License-Expression: {project['license']}",
        # PEP 639: every file under .dist-info/licenses/ is named here.
        "License-File: LICENSE",
        "License-File: THIRD_PARTY_NOTICES.md",
    ]
    for author in project.get("authors", ()):
        if name := author.get("name"):
            lines.append(f"Author: {name}")
    if keywords := project.get("keywords"):
        lines.append(f"Keywords: {','.join(keywords)}")
    for classifier in project.get("classifiers", ()):
        lines.append(f"Classifier: {classifier}")
    for label, url in project.get("urls", {}).items():
        lines.append(f"Project-URL: {label}, {url}")
    lines.extend(
        [
            "Description-Content-Type: text/markdown",
            "",
            (ROOT / "python" / "README.md").read_text(),
        ]
    )
    return "\n".join(lines)


def build_library(target: str, prefix: Path) -> None:
    subprocess.run(
        ["zig", "build", "lib", "-Doptimize=ReleaseSafe", f"-Dtarget={target}", "-p", str(prefix)],
        cwd=ROOT,
        check=True,
    )


def write_wheel(out: Path, project: dict, platform: str, library: Path) -> Path:
    name, version = project["name"], project["version"]
    dist_info = f"{name}-{version}.dist-info"
    files: list[tuple[str, bytes]] = []
    for source in sorted((ROOT / "python" / "zchem").glob("*.py")):
        files.append((f"zchem/{source.name}", source.read_bytes()))
    files.append((f"zchem/{library.name}", library.read_bytes()))
    files.append((f"{dist_info}/METADATA", metadata(project).encode()))
    wheel_text = (
        f"Wheel-Version: 1.0\nGenerator: zchem build_wheels\nRoot-Is-Purelib: false\nTag: py3-none-{platform}\n"
    )
    files.append((f"{dist_info}/WHEEL", wheel_text.encode()))
    files.append((f"{dist_info}/licenses/LICENSE", (ROOT / "LICENSE").read_bytes()))
    files.append((f"{dist_info}/licenses/THIRD_PARTY_NOTICES.md", (ROOT / "THIRD_PARTY_NOTICES.md").read_bytes()))
    record = "\n".join([record_line(n, d) for n, d in files] + [f"{dist_info}/RECORD,,", ""])
    files.append((f"{dist_info}/RECORD", record.encode()))

    path = out / f"{name}-{version}-py3-none-{platform}.whl"
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as archive:
        for filename, data in files:
            info = zipfile.ZipInfo(filename, date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            # Libraries are loaded, not run, but some tools expect the bit.
            info.external_attr = (0o755 if filename.endswith((".so", ".dylib", ".dll")) else 0o644) << 16
            archive.writestr(info, data)
    return path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=Path, default=ROOT / "dist", help="directory for the wheels (default: dist)")
    parser.add_argument("--only", default="", help="build only targets whose platform tag contains this text")
    args = parser.parse_args()

    project = tomllib.loads((ROOT / "python" / "pyproject.toml").read_text())["project"]
    args.out.mkdir(parents=True, exist_ok=True)
    built = 0
    for target, platform, library in TARGETS:
        if args.only not in platform:
            continue
        prefix = ROOT / "zig-out" / "wheels" / target
        build_library(target, prefix)
        wheel = write_wheel(args.out, project, platform, prefix / library)
        print(f"{wheel.relative_to(ROOT) if wheel.is_relative_to(ROOT) else wheel}  {wheel.stat().st_size // 1024} kB")
        built += 1
    if built == 0:
        print(f"no target matches {args.only!r}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
