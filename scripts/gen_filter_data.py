#!/usr/bin/env python3
"""Converts RDKit's FilterCatalog data (C++ tables) to tab-separated files.

Usage: gen_filter_data.py RDKIT_SRC OUT_DIR

Reads the `*.in` tables and the ZINC and BRENK tables inside `Filters.cpp`
under RDKIT_SRC/Code/GraphMol/FilterCatalog and writes one `NAME.tsv` per
catalog (`name TAB max TAB smarts`, `max` is the largest number of matches
that does not trigger the entry, 0 for none) to OUT_DIR. The output is
checked in as `src/filter_data/`; do not edit it by hand.
"""

import re
import sys
from pathlib import Path

CATALOGS = {
    "pains_a": ("pains_a.in", "PAINS_A"),
    "pains_b": ("pains_b.in", "PAINS_B"),
    "pains_c": ("pains_c.in", "PAINS_C"),
    "nih": ("nih.in", "NIH"),
    "brenk": (None, "BRENK"),
    "zinc": (None, "ZINC"),
    "chembl_glaxo": ("chembl_glaxo.in", "CHEMBL_Glaxo"),
    "chembl_dundee": ("chembl_dundee.in", "CHEMBL_Dundee"),
    "chembl_bms": ("chembl_bms.in", "CHEMBL_BMS"),
    "chembl_surechembl": ("chembl_surechembl.in", "CHEMBL_SureChEMBL"),
    "chembl_mlsmr": ("chembl_mlsmr.in", "CHEMBL_MLSMR"),
    "chembl_inpharmatica": ("chembl_inpharmatica.in", "CHEMBL_Inpharmatica"),
    "chembl_lint": ("chembl_lint.in", "CHEMBL_LINT"),
}

TOKEN = re.compile(
    r'\s*(?:(?P<str>"(?:[^"\\]|\\.)*")|(?P<num>\d+)|(?P<punct>[{},])|//[^\n]*)'
)


def unescape(s: str) -> str:
    return re.sub(
        r"\\(.)", lambda m: {"n": "\n", "t": "\t"}.get(m.group(1), m.group(1)), s[1:-1]
    )


def parse_table(text: str):
    """Rows of `{name, smarts, max, comment}` with adjacent literals joined."""
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    pos = 0
    items = []
    while pos < len(text):
        m = TOKEN.match(text, pos)
        if not m:
            if text[pos:].strip() == "":
                break
            pos += 1  # declaration header, closing brace, semicolon
            continue
        pos = m.end()
        if m.group("str") is not None:
            items.append(("s", unescape(m.group("str"))))
        elif m.group("num") is not None:
            items.append(("n", int(m.group("num"))))
        elif m.group("punct") is not None:
            items.append(("p", m.group("punct")))
    rows, i = [], 0
    while i < len(items):
        if items[i] == ("p", "{"):
            i += 1
            fields, cur = [], None
            while items[i] != ("p", "}"):
                kind, val = items[i]
                if kind == "s":
                    cur = (cur or "") + val
                elif kind == "n":
                    fields.append(val)
                    cur = None
                elif val == ",":
                    if cur is not None:
                        fields.append(cur)
                        cur = None
                i += 1
            if cur is not None:
                fields.append(cur)
            rows.append(fields)
        i += 1
    return [r for r in rows if len(r) == 4 and isinstance(r[0], str)]


def main():
    src = Path(sys.argv[1]).expanduser() / "Code/GraphMol/FilterCatalog"
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    cpp = (src / "Filters.cpp").read_text(encoding="latin-1")
    for key, (infile, var) in CATALOGS.items():
        if infile:
            text = (src / infile).read_text(encoding="latin-1")
        else:
            m = re.search(r"const FilterData_t %s\[\] = \{(.*?)\};\s*const unsigned" % var, cpp, re.S)
            text = m.group(1)
        rows = parse_table(
            re.sub(r"^const FilterData_t \w+\[\] = \{", "", text.strip())
        )
        with open(out / f"{key}.tsv", "w") as f:
            for name, smarts, mx, _comment in rows:
                assert "\t" not in name + smarts and "\n" not in name + smarts, (
                    name,
                    smarts,
                )
                f.write(f"{name}\t{mx}\t{smarts}\n")
        print(key, len(rows))


main()
