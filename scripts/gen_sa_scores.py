#!/usr/bin/env python3
"""Converts RDKit's SA score fragment table to the compact file zchem embeds.

Usage: gen_sa_scores.py RDKIT_SRC [OUT]

Reads `Contrib/SA_Score/fpscores.pkl.gz` under RDKIT_SRC (a pickled list of
`[score, id, id, ...]`: the score of each Morgan radius-2 environment, by its
unfolded 32-bit identifier; Ertl and Schuffenhauer, J. Cheminf. 1 (2009) 8)
and writes OUT (default `src/sa_scores.bin`, checked in; do not edit it by
hand).

Layout, little-endian:

    u32  magic "SAS1"
    u32  number of distinct scores S
    u32  number of identifiers N
    u32  length in bytes of the delta stream D
    i16  x S      scores times 10000 (every score has four decimals)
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
    src = Path(sys.argv[1]).expanduser() / "Contrib/SA_Score/fpscores.pkl.gz"
    out = (
        Path(sys.argv[2])
        if len(sys.argv) == 3
        else Path(__file__).resolve().parent.parent / "src/sa_scores.bin"
    )
    with gzip.open(src) as fh:
        data = pickle.load(fh)  # noqa: S301 (trusted RDKit data)

    scores: dict[int, int] = {}
    entries: list[tuple[int, int]] = []
    for row in data:
        scaled = round(row[0] * 10000)
        assert abs(scaled / 10000 - row[0]) < 1e-9, row[0]
        index = scores.setdefault(scaled, len(scores))
        for ident in row[1:]:
            assert 0 <= ident < 2**32
            entries.append((ident, index))
    entries.sort()
    ids = [e[0] for e in entries]
    assert len(set(ids)) == len(ids), "an identifier occurs twice"
    assert len(scores) < 2**16

    deltas = bytearray()
    previous = 0
    for ident in ids:
        deltas += leb128(ident - previous)
        previous = ident

    blob = bytearray()
    blob += b"SAS1"
    blob += struct.pack("<III", len(scores), len(entries), len(deltas))
    for scaled in scores:
        blob += struct.pack("<h", scaled)
    blob += deltas
    blob += struct.pack(f"<{len(entries)}H", *(e[1] for e in entries))
    out.write_bytes(blob)
    print(f"{len(scores)} scores, {len(entries)} fragments, {len(blob)} bytes -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
