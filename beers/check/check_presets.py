#!/usr/bin/env python3
"""
CTest helper: every option a preset sets (app/presets.cpp) must be a
documented feature control: it needs a row in the feature-control table of
highs/bilevel/docs/solver_options.md (which ctest
hbs_unit_feature_controls_docs checks against the registered options), and
the literature preset's value must be the table's `literature` column -- in
both directions, so a control the column marks for the preset but the
preset does not set fails too.

Option changes update that file in the same commit (doc policy), so a name
that was renamed or deleted loses its row and this test fails.

Exit 0 on success, 1 on any mismatch or if no entry was found.
"""

import argparse
import re
import sys


def feature_table(doc):
    """{option: literature column} of the "## Feature controls" table."""
    rows = {}
    section = False
    for line in doc.splitlines():
        if line.startswith("## "):
            section = line.strip() == "## Feature controls"
        m = re.match(r"^\|\s*`([a-z0-9_]+)`\s*\|([^|]*)\|([^|]*)\|([^|]*)\|",
                     line)
        if section and m:
            rows[m.group(1)] = m.group(4).strip()
    return rows


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--presets", required=True, help="app/presets.cpp")
    p.add_argument("--options-doc", required=True,
                   help="highs/bilevel/docs/solver_options.md")
    args = p.parse_args()

    # Comments may quote the entry format; only code counts.
    src = re.sub(r"//[^\n]*", "", open(args.presets).read())
    options = re.findall(r'\{\s*"([a-z][a-z0-9_]*)"\s*,\s*"([^"]*)"\s*\}', src)
    if not options:
        print("FAIL: no preset option settings found in", args.presets)
        return 1
    stray = re.findall(r'\{\s*"((?:HBS|HIGHS|PADM)_[A-Z0-9_]+)"', src)
    if stray:
        print("FAIL: environment knobs in a preset:", ", ".join(stray))
        return 1

    table = feature_table(open(args.options_doc).read())
    if not table:
        print("FAIL: no feature-control table in", args.options_doc)
        return 1
    failed = False
    preset = dict(options)
    for name, value in options:
        if name not in table:
            print("FAIL: preset option", name, "has no row in the feature-"
                  "control table of", args.options_doc)
            failed = True
        elif table[name] != value:
            print("FAIL: the preset sets", name + "=" + value,
                  "but its literature column says", repr(table[name]))
            failed = True
    for name, lit in table.items():
        if lit not in ("-", "–", "") and name not in preset:
            print("FAIL: the literature column sets", name + "=" + lit,
                  "but the preset does not")
            failed = True
    if failed:
        return 1
    print("OK:", len(options), "preset option(s) documented")
    return 0


if __name__ == "__main__":
    sys.exit(main())
