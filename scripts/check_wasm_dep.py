#!/usr/bin/env python3
"""Verify that zchem builds as an external dependency for wasm32-freestanding
and check the stripped WebAssembly binary sizes of three small programs:

1. parseSmiles
2. parseSmiles + compute2DCoords
3. parseSmiles + embed.embed (default options)

The script creates a fresh Zig package in a temporary directory outside the
repository, fetches this checkout with `zig fetch --save=zchem`, compiles all
three entrypoints for `wasm32-freestanding` with `.strip = true` in both
ReleaseFast and ReleaseSmall, prints the resulting sizes, and fails if any
binary exceeds its regression budget.
"""

import argparse
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# Stripped wasm32-freestanding regression ceilings (bytes).
# Reference sizes at 570c9ce (see issue #222):
#   parseSmiles:                   491 KB (ReleaseFast), 296 KB (ReleaseSmall)
#   parseSmiles + compute2DCoords: 777 KB (ReleaseFast), 424 KB (ReleaseSmall)
#   parseSmiles + embed.embed:     932 KB (ReleaseFast), 636 KB (ReleaseSmall)
# Budgets leave ~30% headroom for legitimate chemistry growth while catching
# accidental dependencies (e.g. pulling descriptor tables into parseSmiles).
BUDGETS = {
    ("parse", "ReleaseFast"): 680 * 1024,
    ("parse", "ReleaseSmall"): 420 * 1024,
    ("depict", "ReleaseFast"): 1050 * 1024,
    ("depict", "ReleaseSmall"): 600 * 1024,
    ("embed", "ReleaseFast"): 1280 * 1024,
    ("embed", "ReleaseSmall"): 880 * 1024,
}

PROGRAMS = {
    "parse": """\
const std = @import("std");
const zchem = @import("zchem");

export fn run(ptr: [*]const u8, len: usize) i32 {
    const allocator = std.heap.wasm_allocator;
    var mol = zchem.parseSmiles(allocator, ptr[0..len], .{}) catch return -1;
    defer mol.deinit();
    return @intCast(mol.numAtoms());
}
""",
    "depict": """\
const std = @import("std");
const zchem = @import("zchem");

export fn run(ptr: [*]const u8, len: usize) i32 {
    const allocator = std.heap.wasm_allocator;
    var mol = zchem.parseSmiles(allocator, ptr[0..len], .{}) catch return -1;
    defer mol.deinit();
    _ = zchem.compute2DCoords(allocator, &mol, .{}) catch return -2;
    return @intCast(mol.numAtoms());
}
""",
    "embed": """\
const std = @import("std");
const zchem = @import("zchem");

export fn run(ptr: [*]const u8, len: usize) i32 {
    const allocator = std.heap.wasm_allocator;
    var mol = zchem.parseSmiles(allocator, ptr[0..len], .{}) catch return -1;
    defer mol.deinit();
    var conf = zchem.embed.embed(allocator, &mol, .{}) catch return -2;
    defer conf.deinit();
    return @intCast(conf.numAtoms());
}
""",
}

BUILD_ZIG = """\
const std = @import("std");

pub fn build(b: *std.Build) void {
    const optimize = b.standardOptimizeOption(.{});
    const target = b.resolveTargetQuery(.{
        .cpu_arch = .wasm32,
        .os_tag = .freestanding,
    });
    const zchem = b.dependency("zchem", .{ .target = target, .optimize = optimize });
    const zchem_mod = zchem.module("zchem");

    const names = [_][]const u8{ "parse", "depict", "embed" };
    inline for (names) |name| {
        const exe = b.addExecutable(.{
            .name = name,
            .root_module = b.createModule(.{
                .root_source_file = b.path("src/" ++ name ++ ".zig"),
                .target = target,
                .optimize = optimize,
                .single_threaded = true,
                .strip = true,
                .imports = &.{.{ .name = "zchem", .module = zchem_mod }},
            }),
        });
        exe.entry = .disabled;
        exe.rdynamic = true;
        b.installArtifact(exe);
    }
}
"""

BUILD_ZIG_ZON = """\
.{
    .name = .zchem_wasm_dep_check,
    .version = "0.0.0",
    .fingerprint = 0x6cc7496171a8fe7c,
    .minimum_zig_version = "0.17.1",
    .dependencies = .{},
    .paths = .{ "build.zig", "build.zig.zon", "src" },
}
"""


def run(cmd, cwd):
    p = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if p.returncode != 0:
        print(f"command failed ({p.returncode}): {' '.join(cmd)}", file=sys.stderr)
        print(p.stdout, file=sys.stderr)
        sys.exit(p.returncode)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--report-only",
        action="store_true",
        help="print sizes without failing on budget overruns",
    )
    args = ap.parse_args()

    work = Path(tempfile.mkdtemp(prefix="zchem-wasm-dep-"))
    try:
        (work / "src").mkdir()
        (work / "build.zig").write_text(BUILD_ZIG)
        (work / "build.zig.zon").write_text(BUILD_ZIG_ZON)
        for name, src in PROGRAMS.items():
            (work / "src" / f"{name}.zig").write_text(src)

        run(["zig", "fetch", "--save=zchem", str(ROOT)], cwd=work)

        sizes = {}
        for mode in ("ReleaseFast", "ReleaseSmall"):
            out_dir = work / f"out-{mode}"
            run(
                ["zig", "build", f"-Doptimize={mode}", "--prefix", str(out_dir)],
                cwd=work,
            )
            for name in ("parse", "depict", "embed"):
                wasm = out_dir / "bin" / f"{name}.wasm"
                if not wasm.exists():
                    print(f"missing output: {wasm}", file=sys.stderr)
                    return 1
                sizes[(name, mode)] = wasm.stat().st_size

        labels = {
            "parse": "parseSmiles",
            "depict": "parseSmiles + compute2DCoords",
            "embed": "parseSmiles + embed.embed",
        }
        print(f"{'Program':<32} {'ReleaseFast':>16} {'ReleaseSmall':>16}")
        print("-" * 66)
        failed = []
        for name in ("parse", "depict", "embed"):
            fast = sizes[(name, "ReleaseFast")]
            small = sizes[(name, "ReleaseSmall")]
            fast_cap = BUDGETS[(name, "ReleaseFast")]
            small_cap = BUDGETS[(name, "ReleaseSmall")]
            print(
                f"{labels[name]:<32} {fast / 1024:7.1f} KB ({fast_cap // 1024:4d}) {small / 1024:7.1f} KB ({small_cap // 1024:4d})"
            )
            if fast > fast_cap:
                failed.append(f"{labels[name]} ReleaseFast: {fast} B > budget {fast_cap} B")
            if small > small_cap:
                failed.append(f"{labels[name]} ReleaseSmall: {small} B > budget {small_cap} B")

        if failed and not args.report_only:
            for msg in failed:
                print("FAIL " + msg, file=sys.stderr)
            return 1
        return 0
    finally:
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
