#!/usr/bin/env python3
"""
CTest helper: every name a preset sets (app/presets.cpp) must be documented
and live.

  * an environment knob ({"HBS_...", "value"}) needs a row of its own in
    highs/bilevel/docs/solver_options.md;
  * a solver option ({"bilevel_...", "value"}) needs a row in that file's
    feature-control table (which ctest hbs_unit_feature_controls_docs checks
    against the registered options), and the literature preset's value must
    be the table's `literature` column -- in both directions, so a control
    the column marks for the preset but the preset does not set fails too.

Knob and option changes update that file in the same commit (doc policy), so
a name that was renamed or deleted loses its row and this test fails --
instead of the preset silently setting a name nothing reads and measuring
the defaults.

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

    src = open(args.presets).read()
    knobs = re.findall(
        r'\{\s*"((?:HBS|HIGHS|PADM)_[A-Z0-9_]+)"\s*,\s*"[^"]*"\s*\}', src)
    options = re.findall(r'\{\s*"([a-z][a-z0-9_]*)"\s*,\s*"([^"]*)"\s*\}', src)
    if not knobs and not options:
        print("FAIL: no preset entries found in", args.presets)
        return 1

    doc = open(args.options_doc).read()
    failed = False
    for n in knobs:
        if not re.search(r"^\|\s*`" + re.escape(n) + r"`", doc, re.M):
            print("FAIL: preset knob", n, "has no row in", args.options_doc)
            failed = True

    table = feature_table(doc)
    if not table:
        print("FAIL: no feature-control table in", args.options_doc)
        return 1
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
    print("OK:", len(knobs), "preset knob(s) and", len(options),
          "preset option(s) documented")
    return 0


if __name__ == "__main__":
    sys.exit(main())
