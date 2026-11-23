#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
"""Worst-case scaling of `zchem canon` on pathological SMILES families.

Each family is a generator of one-molecule inputs of growing size: long
chains, many fragments, fused ring grids, cages, dendrimers, long polyenes
and peptides with stereo, and so on. Every input is run through `zchem canon`
in its own process; wall time and peak resident memory are reported together
with the scaling exponent between consecutive sizes (log t2/t1 over
log n2/n1, where n is the atom count), so super-linear behaviour is visible
at a glance.

Runs are bounded: a process that exceeds the time or memory limit is killed
and the larger sizes of that family are skipped.

With `--shuffle SEEDS` every input is also written in shuffled atom orders
(`zchem canon --shuffle`) and canonicalized again; the result must be the
same string each time.

Usage:
    zig build -Doptimize=ReleaseFast
    uv run scripts/stress.py [--zchem PATH] [--families a,b,...] [--scale K]
                             [--max-seconds S] [--max-rss-gb G] [--max-atoms N]
                             [--shuffle 1,2,3] [--emit DIR] [--markdown]
"""

from __future__ import annotations

import argparse
import math
import os
import subprocess
import sys
import tempfile
import threading
import time
from collections.abc import Callable
from pathlib import Path

# ---------------------------------------------------------------------------
# Graph -> SMILES


def graph_smiles(
    symbols: list[str],
    edges: list[tuple[int, int]],
    bond: str = "",
    pendants: dict[int, str] | None = None,
) -> str:
    """Writes a connected graph as SMILES by an iterative depth-first walk.

    `pendants` maps an atom to a branch written right after it, such as "(=O)".
    """
    n = len(symbols)
    adj: list[list[int]] = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)

    # First pass: spanning tree and back edges (descendant -> ancestor).
    order = [-1] * n
    parent = [-1] * n
    children: list[list[int]] = [[] for _ in range(n)]
    opens: list[list[int]] = [[] for _ in range(n)]  # closures opened at the ancestor
    closes: list[list[int]] = [[] for _ in range(n)]  # and closed at the descendant
    counter = 0
    order[0] = counter
    stack = [(0, 0)]
    while stack:
        v, k = stack[-1]
        if k == len(adj[v]):
            stack.pop()
            continue
        stack[-1] = (v, k + 1)
        u = adj[v][k]
        if u == parent[v]:
            continue
        if order[u] == -1:
            counter += 1
            order[u] = counter
            parent[u] = v
            children[v].append(u)
            stack.append((u, 0))
        elif order[u] < order[v]:
            opens[u].append(v)
            closes[v].append(u)
    if counter != n - 1:
        raise ValueError("graph is not connected")

    # Second pass: text, reusing ring closure numbers.
    out: list[str] = []
    free: list[int] = []
    next_digit = 1
    digit: dict[tuple[int, int], int] = {}

    def fmt(d: int) -> str:
        return str(d) if d < 10 else f"%{d}" if d < 100 else f"%({d})"

    def atom(v: int) -> None:
        nonlocal next_digit
        out.append(symbols[v])
        released = []
        for u in closes[v]:
            d = digit.pop((u, v))
            out.append(bond + fmt(d))
            released.append(d)
        for u in opens[v]:
            if free:
                d = min(free)
                free.remove(d)
            else:
                d = next_digit
                next_digit += 1
            digit[(v, u)] = d
            out.append(fmt(d))
        free.extend(released)
        if pendants and v in pendants:
            out.append(pendants[v])

    atom(0)
    work: list[tuple[int, int]] = [(0, 0)]
    while work:
        v, k = work[-1]
        kids = children[v]
        if k == len(kids):
            work.pop()
            if len(work) > 0:
                pv, pk = work[-1]
                if pk < len(children[pv]):
                    out.append(")")
            continue
        work[-1] = (v, k + 1)
        if k < len(kids) - 1:
            out.append("(")
        out.append(bond)
        atom(kids[k])
        work.append((kids[k], 0))
    return "".join(out)


def prune(
    count: int, edges: list[tuple[int, int]]
) -> tuple[int, list[tuple[int, int]]]:
    """Removes atoms with fewer than two neighbours until none is left."""
    adj: list[set[int]] = [set() for _ in range(count)]
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    alive = [True] * count
    work = [v for v in range(count) if len(adj[v]) < 2]
    while work:
        v = work.pop()
        if not alive[v]:
            continue
        alive[v] = False
        for u in adj[v]:
            adj[u].discard(v)
            if alive[u] and len(adj[u]) < 2:
                work.append(u)
    renum = {v: i for i, v in enumerate(v for v in range(count) if alive[v])}
    return len(renum), [(renum[a], renum[b]) for a, b in edges if alive[a] and alive[b]]


def brick_wall(
    width: int, height: int, wrap: bool
) -> tuple[int, list[tuple[int, int]]]:
    """Hexagonal lattice drawn as a brick wall; `wrap` rolls it into a tube."""
    idx = lambda i, j: j * width + i  # noqa: E731
    edges = []
    for j in range(height):
        for i in range(width):
            if i + 1 < width:
                edges.append((idx(i, j), idx(i + 1, j)))
            elif wrap and width > 2:
                edges.append((idx(i, j), idx(0, j)))
            if j + 1 < height and (i + j) % 2 == 0:
                edges.append((idx(i, j), idx(i, j + 1)))
    return prune(width * height, edges)


def diamond(size: int) -> tuple[int, list[tuple[int, int]]]:
    """Fragment of the diamond lattice inside a cube, dangling atoms pruned."""
    sites = {}
    for x in range(size):
        for y in range(size):
            for z in range(size):
                if x % 2 == y % 2 == z % 2 and (x + y + z) % 4 in (0, 1):
                    sites[(x, y, z)] = len(sites)
    edges = set()
    for (x, y, z), a in sites.items():
        for dx in (-1, 1):
            for dy in (-1, 1):
                for dz in (-1, 1):
                    b = sites.get((x + dx, y + dy, z + dz))
                    if b is not None:
                        edges.add((min(a, b), max(a, b)))
    # Keep the largest connected component.
    adj: dict[int, set[int]] = {a: set() for a in sites.values()}
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    seen: set[int] = set()
    best: list[int] = []
    for s in adj:
        if s in seen:
            continue
        comp = [s]
        seen.add(s)
        for v in comp:
            for u in adj[v]:
                if u not in seen:
                    seen.add(u)
                    comp.append(u)
        if len(comp) > len(best):
            best = comp
    renum = {a: i for i, a in enumerate(sorted(best))}
    kept = [(renum[a], renum[b]) for a, b in sorted(edges) if a in renum and b in renum]
    return prune(len(renum), kept)


# ---------------------------------------------------------------------------
# Families: name -> (description, sizes, generator)


def chain(n: int) -> str:
    return "C" * n


def fragments(n: int) -> str:
    return ".".join(["C"] * n)


def mixed_fragments(n: int) -> str:
    return ".".join(["CCO", "c1ccccc1", "CC(=O)O", "O"] * (n // 4))


def ring_fragments(n: int) -> str:
    return ".".join(["C12C3C1C23"] * n)


def macrocycle(n: int) -> str:
    return "C1" + "C" * (n - 2) + "C1"


def ring_chain(n: int) -> str:
    return "C1CC1" * n


def polyacene(n: int) -> str:
    count, edges = brick_wall(2 * n + 2, 2, wrap=False)
    return graph_smiles(["c"] * count, edges)


def flake(n: int) -> str:
    count, edges = brick_wall(2 * n + 2, n + 1, wrap=False)
    return graph_smiles(["c"] * count, edges)


def flake_ketone(n: int) -> str:
    # Two neighbouring corner atoms become carbonyls: their ring can never be
    # aromatic, so the search for aromatic ring combinations has to run out.
    count, edges = brick_wall(2 * n + 2, n + 1, wrap=False)
    symbols = ["c"] * count
    symbols[0] = symbols[1] = "C"
    return graph_smiles(symbols, edges, pendants={0: "(=O)", 1: "(=O)"})


def flake_fluorenone(n: int) -> str:
    # A cyclopentadienone fused to a corner: four electrons, and every
    # benzene ring added brings four more, so no combination is aromatic and
    # the search for one has to run its full course.
    count, edges = brick_wall(2 * n + 2, n + 1, wrap=False)
    symbols = ["c"] * count + ["c", "C", "c"]
    edges += [(1, count), (count, count + 1), (count + 1, count + 2), (count + 2, 0)]
    return graph_smiles(symbols, edges, pendants={count + 1: "(=O)"})


def flake_saturated(n: int) -> str:
    count, edges = brick_wall(2 * n + 2, n + 1, wrap=False)
    return graph_smiles(["C"] * count, edges)


def nanotube(n: int) -> str:
    count, edges = brick_wall(12, n, wrap=True)
    return graph_smiles(["c"] * count, edges)


def nanotube_saturated(n: int) -> str:
    count, edges = brick_wall(12, n, wrap=True)
    return graph_smiles(["C"] * count, edges)


C60 = (
    "c12c3c4c5c1c1c6c7c2c2c8c3c3c9c4c4c%10c5c5c1c1c6c6c%11c7c2c2c7c8c3c3c8c9c4c4c9c%10"
    "c5c5c1c1c6c6c%11c2c2c7c3c3c8c4c4c9c5c1c1c6c2c3c41"
)


def fullerenes(n: int) -> str:
    return ".".join([C60] * n)


def diamondoid(n: int) -> str:
    count, edges = diamond(n)
    return graph_smiles(["C"] * count, edges)


def ladder(n: int) -> str:
    idx = lambda i, j: j * n + i  # noqa: E731
    edges = [(idx(i, j), idx(i + 1, j)) for j in range(2) for i in range(n - 1)]
    edges += [(idx(i, 0), idx(i, 1)) for i in range(n)]
    return graph_smiles(["C"] * (2 * n), edges)


def prism(n: int) -> str:
    idx = lambda i, j: j * n + i  # noqa: E731
    edges = [(idx(i, j), idx((i + 1) % n, j)) for j in range(2) for i in range(n)]
    edges += [(idx(i, 0), idx(i, 1)) for i in range(n)]
    return graph_smiles(["C"] * (2 * n), edges)


def dendrimer(depth: int) -> str:
    text = "C"
    for _ in range(depth):
        text = f"C({text})({text}){text}"
    return text


def star(n: int) -> str:
    arm = "C" * n
    return f"C({arm})({arm})({arm}){arm}"


def comb(n: int) -> str:
    return "C" + "C(C)" * n + "C"


def nested(n: int) -> str:
    return "C(" * n + "C" + ")C" * n


def stereo_chain(n: int) -> str:
    return "C" + "[C@H](F)[C@@H](Cl)" * n + "C"


def polyene(n: int) -> str:
    return "C" + "/C=C" * n + "/C"


def polyene_ring_ends(n: int) -> str:
    return "c1ccccc1" + "/C=C" * n + "/c1ccccc1"


def peptide(n: int) -> str:
    residues = [
        "N[C@@H](C)C(=O)",
        "N[C@@H](Cc1ccccc1)C(=O)",
        "N[C@@H](CO)C(=O)",
        "N[C@@H](CCCCN)C(=O)",
        "N1CCC[C@H]1C(=O)",
        "N[C@@H]([C@@H](C)CC)C(=O)",
    ]
    return "".join(residues[i % len(residues)] for i in range(n)) + "O"


def polyalanine(n: int) -> str:
    return "N[C@@H](C)C(=O)" * n + "O"


def stereo_fragments(n: int) -> str:
    return ".".join(["C[C@H]1CC[C@@H](C)CC1"] * n)


def stereo_ring(n: int) -> str:
    return "O[C@H]1" + "[C@H](O)" * (n - 2) + "[C@H]1O"


def cycloparaphenylene(n: int) -> str:
    return "c1-9ccc(cc1)" + "-c1ccc(cc1)" * (n - 2) + "-c1ccc-9cc1"


def spiro(n: int) -> str:
    return "C1CC1" + "".join(f"{1 + i % 2}CC{1 + i % 2}" for i in range(1, n))


Family = tuple[str, list[int], Callable[[int], str]]

FAMILIES: dict[str, Family] = {
    "chain": ("unbranched alkane", [1000, 2000, 5000, 10000, 20000, 50000], chain),
    "fragments": ("n methanes", [1000, 2000, 5000, 10000, 20000, 50000], fragments),
    "mixed_fragments": (
        "ethanol, benzene, acetic acid, water",
        [1000, 4000, 16000],
        mixed_fragments,
    ),
    "ring_fragments": ("n tetrahedranes", [500, 2000, 8000], ring_fragments),
    "star": ("four equal chains on one atom", [500, 2000, 8000], star),
    "comb": ("methyl on every chain atom", [1000, 4000, 16000], comb),
    "nested": ("deeply nested branches", [1000, 10000, 100000], nested),
    "dendrimer": ("ternary tree of given depth", [5, 6, 7, 8, 9], dendrimer),
    "macrocycle": ("one large ring", [1000, 4000, 16000], macrocycle),
    "ring_chain": ("chain of cyclopropanes", [500, 2000, 8000], ring_chain),
    "spiro": ("spiro-fused cyclopropanes", [500, 2000, 8000], spiro),
    "ladder": ("ladderane (fused four-rings)", [250, 1000, 4000], ladder),
    "prism": ("n-gonal prism", [50, 200, 800, 3200], prism),
    "polyacene": ("linearly fused benzenes", [50, 200, 800, 3200], polyacene),
    "flake": ("aromatic graphene flake, n x n rings", [6, 12, 24, 48], flake),
    "flake_ketone": (
        "aromatic flake with an o-quinone corner, n x n rings",
        [4, 6, 8, 12, 16, 24, 48],
        flake_ketone,
    ),
    "flake_fluorenone": (
        "aromatic flake with a fused cyclopentadienone, n x n rings",
        [3, 4, 5, 6, 8, 12, 16, 24, 48],
        flake_fluorenone,
    ),
    "flake_saturated": ("saturated graphene flake", [6, 12, 24, 48], flake_saturated),
    "nanotube": ("aromatic nanotube, n rows of 12", [10, 40, 160, 640], nanotube),
    "nanotube_saturated": (
        "saturated nanotube",
        [10, 40, 160, 640],
        nanotube_saturated,
    ),
    "fullerenes": ("n C60 molecules", [1, 4, 16, 64], fullerenes),
    "diamondoid": (
        "diamond lattice in a cube of edge n",
        [6, 10, 14, 18, 24],
        diamondoid,
    ),
    "cycloparaphenylene": (
        "macrocycle of n benzene rings",
        [8, 32, 128, 512],
        cycloparaphenylene,
    ),
    "polyene": ("all-trans polyene", [250, 1000, 4000, 16000], polyene),
    "polyene_ring_ends": (
        "all-trans polyene between phenyls",
        [250, 1000, 4000],
        polyene_ring_ends,
    ),
    "polyalanine": ("poly-L-alanine", [100, 400, 1600, 6400], polyalanine),
    "peptide": ("peptide of six residue types", [100, 400, 1600, 6400], peptide),
    "stereo_chain": (
        "chain of 2n alternating stereocentres",
        [250, 1000, 4000, 16000],
        stereo_chain,
    ),
    "stereo_fragments": (
        "n cis-1,4-dimethylcyclohexanes",
        [4, 16, 64, 256, 1024],
        stereo_fragments,
    ),
    "stereo_ring": (
        "ring of n CH(OH) stereocentres",
        [6, 12, 24, 48, 96, 384],
        stereo_ring,
    ),
}

# Atoms as a function of the size parameter where that is not linear, so
# that an input can be refused before it is generated.
ESTIMATES: dict[str, Callable[[int], float]] = {
    "dendrimer": lambda n: 3.0 ** (n + 1) / 2,
    "diamondoid": lambda n: n**3 / 8,
    "flake": lambda n: 2 * (n + 1) ** 2,
    "flake_ketone": lambda n: 2 * (n + 1) ** 2,
    "flake_fluorenone": lambda n: 2 * (n + 1) ** 2,
    "flake_saturated": lambda n: 2 * (n + 1) ** 2,
}


def scaled(name: str, base: int, scale: float) -> int:
    """The size parameter for `--scale`: atoms, not the parameter, are scaled."""
    if name == "dendrimer":
        return max(1, base + round(math.log(scale, 3)))
    if name == "diamondoid":
        return max(1, round(base * scale ** (1 / 3)))
    if name.startswith("flake"):
        return max(1, round(base * scale**0.5))
    return max(1, round(base * scale))


# ---------------------------------------------------------------------------
# Bounded runs


class Result:
    def __init__(self) -> None:
        self.seconds = 0.0
        self.rss_mb = 0.0
        self.status = "ok"
        self.stdout = b""
        self.stderr = b""


def run_bounded(cmd: list[str], max_seconds: float, max_rss_gb: float) -> Result:
    """Runs `cmd`, killing it when it runs too long or grows too large."""
    res = Result()
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        start = time.perf_counter()
        proc = subprocess.Popen(cmd, stdout=out, stderr=err)
        killed: list[str] = []
        done = threading.Event()

        def watchdog() -> None:
            while not done.wait(0.05):
                if time.perf_counter() - start > max_seconds:
                    killed.append("timeout")
                else:
                    ps = subprocess.run(
                        ["ps", "-o", "rss=", "-p", str(proc.pid)],
                        capture_output=True,
                        text=True,
                    )
                    rss = ps.stdout.strip()
                    if rss.isdigit() and int(rss) / 1024 / 1024 > max_rss_gb:
                        killed.append("memory")
                if killed:
                    proc.kill()
                    return

        thread = threading.Thread(target=watchdog, daemon=True)
        thread.start()
        _, status, usage = os.wait4(proc.pid, 0)
        res.seconds = time.perf_counter() - start
        done.set()
        thread.join()
        proc.returncode = status
        # ru_maxrss is in bytes on macOS and kilobytes on Linux.
        res.rss_mb = usage.ru_maxrss / (
            1024 * 1024 if sys.platform == "darwin" else 1024
        )
        out.seek(0)
        err.seek(0)
        res.stdout = out.read()
        res.stderr = err.read()
        if killed:
            res.status = killed[0]
        elif os.WIFSIGNALED(status):
            res.status = f"signal {os.WTERMSIG(status)}"
        elif os.WEXITSTATUS(status) != 0:
            first = res.stderr.decode(errors="replace").strip().splitlines()
            res.status = "error: " + (
                first[0][:60] if first else f"exit {os.WEXITSTATUS(status)}"
            )
    return res


def count_atoms(smiles: str) -> int:
    """Heavy atoms in generated SMILES (which only use C, N, O and c)."""
    return sum(smiles.count(ch) for ch in "CNOFc") - smiles.count("Cl")


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--zchem", default="zig-out/bin/zchem")
    ap.add_argument("--families", help="comma-separated subset (default: all)")
    ap.add_argument(
        "--scale", type=float, default=1.0, help="multiply every size by this factor"
    )
    ap.add_argument("--max-seconds", type=float, default=60.0)
    ap.add_argument("--max-rss-gb", type=float, default=4.0)
    ap.add_argument(
        "--max-atoms",
        type=float,
        default=2e6,
        help="skip inputs expected to be larger than this",
    )
    ap.add_argument(
        "--shuffle",
        default="",
        help="comma-separated seeds for the order-independence check",
    )
    ap.add_argument("--emit", type=Path, help="only write the inputs to this directory")
    ap.add_argument("--markdown", action="store_true", help="print Markdown tables")
    ap.add_argument("--list", action="store_true", help="list the families and exit")
    args = ap.parse_args()

    if args.list:
        for name, (desc, sizes, _) in FAMILIES.items():
            print(f"{name:20s} {desc}  {sizes}")
        return

    names = args.families.split(",") if args.families else list(FAMILIES)
    for name in names:
        if name not in FAMILIES:
            sys.exit(f"unknown family '{name}'; see --list")
    seeds = [s for s in args.shuffle.split(",") if s]
    failures = 0

    with tempfile.TemporaryDirectory() as tmp_name:
        tmp = args.emit or Path(tmp_name)
        tmp.mkdir(parents=True, exist_ok=True)
        if args.markdown:
            print(
                "| family | n | atoms | time (s) | exponent | peak RSS (MB) | status |"
            )
            print("|---|---:|---:|---:|---:|---:|---|")
        else:
            print(
                f"{'family':20s} {'n':>7s} {'atoms':>8s} {'time s':>9s} {'exp':>5s} {'RSS MB':>9s}  status"
            )
        # The first run of a binary pays for loading it; keep that out of the table.
        warm = tmp / "warmup.smi"
        warm.write_text("C\n")
        run_bounded([args.zchem, "canon", str(warm)], args.max_seconds, args.max_rss_gb)
        for name in names:
            _, sizes, gen = FAMILIES[name]
            prev: tuple[int, float] | None = None
            for base in sizes:
                n = scaled(name, base, args.scale)
                estimate = ESTIMATES.get(name)
                expected = estimate(n) if estimate else n * count_atoms(gen(16)) / 16
                if expected > args.max_atoms:
                    print(f"{name:20s} {n:7d}  skipped: more than --max-atoms")
                    break
                smiles = gen(n)
                atoms = count_atoms(smiles)
                path = tmp / f"{name}_{n}.smi"
                path.write_text(smiles + "\n")
                if args.emit:
                    continue
                res = run_bounded(
                    [args.zchem, "canon", str(path)], args.max_seconds, args.max_rss_gb
                )
                exponent = ""
                if (
                    res.status == "ok"
                    and prev
                    and res.seconds > 0.02
                    and prev[1] > 0.02
                ):
                    exponent = f"{math.log(res.seconds / prev[1]) / math.log(atoms / prev[0]):.2f}"
                status = res.status
                if status == "ok" and seeds:
                    canonical = res.stdout
                    for seed in seeds:
                        shuffled = run_bounded(
                            [args.zchem, "canon", "--shuffle", seed, str(path)],
                            args.max_seconds,
                            args.max_rss_gb,
                        )
                        again_path = tmp / f"{name}_{n}_shuffled.smi"
                        again_path.write_bytes(shuffled.stdout)
                        again = run_bounded(
                            [args.zchem, "canon", str(again_path)],
                            args.max_seconds,
                            args.max_rss_gb,
                        )
                        if shuffled.status != "ok" or again.status != "ok":
                            status = (
                                f"shuffle {seed}: {shuffled.status} / {again.status}"
                            )
                            break
                        if again.stdout != canonical:
                            status = f"ORDER-DEPENDENT (seed {seed})"
                            break
                    else:
                        status = f"ok, {len(seeds)} shuffles agree"
                if not status.startswith("ok"):
                    failures += 1
                if args.markdown:
                    print(
                        f"| {name} | {n} | {atoms} | {res.seconds:.3f} | {exponent} | {res.rss_mb:.0f} | {status} |"
                    )
                else:
                    print(
                        f"{name:20s} {n:7d} {atoms:8d} {res.seconds:9.3f} {exponent:>5s} {res.rss_mb:9.0f}  {status}",
                        flush=True,
                    )
                if res.status in ("timeout", "memory"):
                    break
                prev = (atoms, res.seconds) if res.status == "ok" else None
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
