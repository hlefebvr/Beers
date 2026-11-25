#!/usr/bin/env python3
"""
CTest helper: outside highs/simplex/, the Highs object reaches its simplex
only through the simplex interface (BeersSimplexSolver,
beers/docs/simplex_interface.md). The built-in simplex instance
`ekk_instance_` may be named only at the places listed in ALLOWED below:
the member of Highs that the built-in wraps, the built-in itself
(highs/lp_data/HighsSimplex.{h,cpp}), and the field of HighsLpSolverObject
with the object's constructions of that solver object, because
solveLpSimplex (highs/simplex/HApp.h) reads the instance from it.

Line comments are ignored. Exit 0 when every use is an allowed one and each
allowed place is found; 1 otherwise.
"""

import argparse
import os
import re
import sys

# file -> number of code lines naming ekk_instance_ (exact)
ALLOWED = {
    "highs/Highs.h": 1,                    # the member
    "highs/lp_data/Highs.cpp": 3,          # built-in construction; callSolveLp
                                           # and alien setBasis solver objects
    "highs/lp_data/HighsInterface.cpp": 2,  # getBasicVariables, ranging
                                            # solver objects
    "highs/lp_data/HighsLpSolverObject.h": 2,  # the field and its binding
    "highs/lp_data/HighsSimplex.h": 2,
    "highs/lp_data/HighsSimplex.cpp": None,  # the built-in: any number
}
DIRS = ("highs", "beers", "app", "check", "examples", "extern", "highspy")
EXT = (".h", ".hpp", ".cpp", ".cc", ".c")
WORD = re.compile(r"\bekk_instance_\b")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    root = ap.parse_args().root
    found = {}
    for d in DIRS:
        top = os.path.join(root, d)
        for base, dirs, files in os.walk(top):
            rel_base = os.path.relpath(base, root).replace(os.sep, "/")
            if rel_base == "highs/simplex" or rel_base.startswith("highs/simplex/"):
                dirs[:] = []
                continue
            for f in files:
                if not f.endswith(EXT):
                    continue
                rel = rel_base + "/" + f
                with open(os.path.join(base, f), errors="replace") as fh:
                    for n, line in enumerate(fh, 1):
                        code = line.split("//", 1)[0]
                        if WORD.search(code):
                            found.setdefault(rel, []).append((n, line.rstrip()))
    bad = False
    for rel, hits in sorted(found.items()):
        if rel not in ALLOWED:
            bad = True
            for n, line in hits:
                print(f"{rel}:{n}: ekk_instance_ outside the simplex interface: {line.strip()}")
        elif ALLOWED[rel] is not None and len(hits) != ALLOWED[rel]:
            bad = True
            print(f"{rel}: {len(hits)} lines name ekk_instance_, {ALLOWED[rel]} allowed:")
            for n, line in hits:
                print(f"  {n}: {line.strip()}")
    for rel in ALLOWED:
        if rel not in found:
            bad = True
            print(f"{rel}: expected use of ekk_instance_ not found (stale list?)")
    print("simplex access check: " + ("FAILED" if bad else
          f"ok ({sum(len(h) for h in found.values())} lines in {len(found)} files)"))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
