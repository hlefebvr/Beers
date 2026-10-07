#!/usr/bin/env python3
"""
CTest helper: every knob a preset sets (app/presets.cpp) must be a documented,
live knob, i.e. have a row of its own in highs/bilevel/docs/solver_options.md.

Knob changes update that file in the same commit (doc policy), so a knob that
was renamed or deleted loses its row and this test fails -- instead of the
preset silently exporting a name nothing reads and measuring the defaults.

Exit 0 on success, 1 if any name is undocumented or no knob was found.
"""

import argparse
import re
import sys


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--presets", required=True, help="app/presets.cpp")
    p.add_argument("--options-doc", required=True,
                   help="highs/bilevel/docs/solver_options.md")
    args = p.parse_args()

    src = open(args.presets).read()
    names = re.findall(r'\{\s*"((?:HBS|HIGHS|PADM)_[A-Z0-9_]+)"\s*,\s*"[^"]*"\s*\}',
                       src)
    if not names:
        print("FAIL: no knob entries found in", args.presets)
        return 1

    doc = open(args.options_doc).read()
    missing = [n for n in names
               if not re.search(r"^\|\s*`" + re.escape(n) + r"`", doc, re.M)]
    for n in missing:
        print("FAIL: preset knob", n, "has no row in", args.options_doc)
    if missing:
        return 1
    print("OK:", len(names), "preset knob(s) documented")
    return 0


if __name__ == "__main__":
    sys.exit(main())
