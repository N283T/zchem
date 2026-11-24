#!/usr/bin/env python3
"""Converts RDKit's natural-product-likeness model to the compact file zchem embeds.

Usage: gen_np_scores.py RDKIT_SRC [OUT]

Reads `Contrib/NP_Score/publicnp.model.gz` under RDKIT_SRC (or under the
`rdkit.Contrib` directory of the wheel): a pickled dict from the unfolded
32-bit Morgan radius-2 environment identifier to its score (P. Ertl, S.
Roggo and A. Schuffenhauer, J. Chem. Inf. Model. 48 (2008) 68; model of
RDKit's `Contrib/NP_Score`, Novartis, BSD-3-Clause) and writes OUT (default
`src/np_scores.bin`, checked in; do not edit it by hand).

Layout, little-endian:

    u32  magic "NPS1"
    u32  number of distinct scores S
    u32  number of identifiers N
    u32  length in bytes of the delta stream D
    f64  x S      the distinct scores, exactly as in the pickle
    u8   x D      identifiers in increasing order as LEB128 differences
                  (the first one against 0)
    u16  x N      index into the score table, in the same order

Pickle is read with the standard library only: the file is trusted RDKit
data and this script is the only place that reads it.
"""

import gzip
import pickle
import struct
import sys
from pathlib import Path


def leb128(n: int) -> bytes:
    out = bytearray()
    while True:
        byte = n & 0x7F
        n >>= 7
        if n:
            out.append(byte | 0x80)
        else:
            out.append(byte)
            return bytes(out)


def main() -> int:
    if len(sys.argv) not in (2, 3):
        print(__doc__, file=sys.stderr)
        return 1
    root = Path(sys.argv[1]).expanduser()
    src = root / "Contrib/NP_Score/publicnp.model.gz"
    if not src.exists():
        src = root / "NP_Score/publicnp.model.gz"
    out = (
        Path(sys.argv[2])
        if len(sys.argv) == 3
        else Path(__file__).resolve().parent.parent / "src/np_scores.bin"
    )
    with gzip.open(src) as fh:
        data = pickle.load(fh)  # noqa: S301 (trusted RDKit data)

    scores: dict[float, int] = {}
    entries: list[tuple[int, int]] = []
    for ident, score in data.items():
        assert 0 <= ident < 2**32
        entries.append((ident, scores.setdefault(float(score), len(scores))))
    entries.sort()
    assert len(scores) < 2**16

    deltas = bytearray()
    previous = 0
    for ident, _ in entries:
        deltas += leb128(ident - previous)
        previous = ident

    blob = bytearray()
    blob += b"NPS1"
    blob += struct.pack("<III", len(scores), len(entries), len(deltas))
    for score in scores:
        blob += struct.pack("<d", score)
    blob += deltas
    blob += struct.pack(f"<{len(entries)}H", *(e[1] for e in entries))
    out.write_bytes(blob)
    print(f"{len(scores)} scores, {len(entries)} fragments, {len(blob)} bytes -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
