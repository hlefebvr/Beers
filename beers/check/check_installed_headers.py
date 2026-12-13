#!/usr/bin/env python3
"""
CTest helper: the installed headers are self-contained.

Every #include of an installed header that names a header of this source
tree must resolve inside the install tree, the way a compiler resolves it
for a consumer of the installed package: a quoted include first next to
the including header, then, like an angle-bracket include, in the
package's include directories (<prefix>/include and <prefix>/include/highs,
the INSTALL_INTERFACE of beers::beers).  An include that names no file of
this source tree (a system or standard header) is not checked.

The source of an installed header is found by its path below
<prefix>/include: beers/... comes from beers/, highs/... from
third_party/highs/highs/, beers/forked/ or third_party/highs/extern/.
Includes are resolved against the source tree with the same rule and the
include directories of the library build (cmake/sources.cmake).

Exit 0 when every such include resolves, 1 otherwise (the list of the
unresolved includes is printed).
"""

import argparse
import os
import re
import sys

INCLUDE = re.compile(r'^\s*#\s*include\s*([<"])([^>"]+)[>"]', re.M)

# Include directories of the library build, relative to the source root
# (cmake/sources.cmake, include_dirs, and cmake/cpp-highs.cmake).
SOURCE_DIRS = [
    "third_party/highs/extern",
    "",
    "third_party/highs/highs",
    "beers/forked",
    "third_party/highs/highs/io",
    "third_party/highs/highs/ipm",
    "third_party/highs/highs/ipm/ipx",
    "third_party/highs/highs/ipm/basiclu",
    "third_party/highs/highs/lp_data",
    "beers/forked/lp_data",
    "third_party/highs/highs/mip",
    "beers/forked/mip",
    "third_party/highs/highs/model",
    "third_party/highs/highs/parallel",
    "third_party/highs/highs/presolve",
    "beers/forked/presolve",
    "third_party/highs/highs/simplex",
    "third_party/highs/highs/util",
]

# Install-tree roots of an installed header path below <prefix>/include.
SOURCE_ROOTS = {
    "beers": ["beers"],
    "highs": ["third_party/highs/highs", "beers/forked",
              "third_party/highs/extern"],
}


def source_of(root, rel):
    head, _, rest = rel.partition("/")
    for base in SOURCE_ROOTS.get(head, []):
        p = os.path.join(root, base, rest) if head == "highs" else \
            os.path.join(root, rel)
        if os.path.isfile(p):
            return p
    return None


def resolve(name, quoted, own_dir, dirs):
    cands = ([own_dir] if quoted else []) + dirs
    for d in cands:
        p = os.path.normpath(os.path.join(d, name))
        if os.path.isfile(p):
            return p
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prefix", required=True, help="install prefix")
    ap.add_argument("--source", required=True, help="source root")
    ap.add_argument("--build", required=True,
                    help="build directory (generated headers)")
    args = ap.parse_args()
    root = os.path.abspath(args.source)
    inc = os.path.join(os.path.abspath(args.prefix), "include")
    install_dirs = [inc, os.path.join(inc, "highs")]
    source_dirs = [os.path.join(root, d) for d in SOURCE_DIRS] + \
        [os.path.abspath(args.build)]
    if not os.path.isdir(inc):
        print("no include directory under %s" % args.prefix)
        return 1
    missing = []
    checked = 0
    for dirpath, _, files in os.walk(inc):
        for f in sorted(files):
            if not f.endswith((".h", ".hpp")):
                continue
            path = os.path.join(dirpath, f)
            rel = os.path.relpath(path, inc)
            src = source_of(root, rel)
            src_dir = os.path.dirname(src) if src else None
            with open(path, encoding="utf-8", errors="replace") as fh:
                text = fh.read()
            for m in INCLUDE.finditer(text):
                quoted = m.group(1) == '"'
                name = m.group(2)
                checked += 1
                if resolve(name, quoted, dirpath, install_dirs):
                    continue
                if src_dir is None:
                    continue
                hit = resolve(name, quoted, src_dir, source_dirs)
                if hit and hit.startswith(root + os.sep):
                    missing.append("%s: %s (%s)" % (
                        rel, name, os.path.relpath(hit, root)))
    print("installed headers: %d includes checked" % checked)
    for m in missing:
        print("unresolved in the install tree: " + m)
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
