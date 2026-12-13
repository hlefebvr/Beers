#!/usr/bin/env python3
"""Split of the source tree into the vendored HiGHS block and the Beers tree.

  third_party/highs/   upstream HiGHS 1.15.1 (tag v1.15.1, 04024d701) in
                       upstream's own layout: files that are verbatim or
                       carry a recorded patch, files from v1.16.0, upstream's
                       unit tests and instances, and the few files written
                       for Beers that live with them (generic utilities
                       beside upstream's own).
  beers/forked/        upstream files Beers owns, with their HiGHS class
                       names, and the simplex interface and the cut helpers
                       beside them.

Everything else Beers owns lives in beers/.  The split is one library: both
blocks compile into libbeers together with beers/.

Where a file goes follows from the tables below (FORKED_FILES, NEW_FORKED,
BUILD_FILES, BEERS_IN_VENDOR, TOP_FILES, COPIES); every other file of
upstream's directories highs/, check/, extern/ and examples/ is vendored.
FORKED_FILES is an explicit list: the upstream files with the largest Beers
changes, chosen in the split plan of 2026-12-07 that the owner approved.
They are the Highs object with its options and model type, the MIP solver
and its data, search, domain, LP relaxation, node queue, worker, separation
and debug solution, presolve and the postsolve stack: 28 files that hold
about 32,000 of the 37,000 lines changed against v1.15.1.  Upstream files
with smaller changes stay vendored with their patch recorded.

The generated manifest beers/tools/split-manifest.tsv lists every file of
the split with its source path in upstream's layout, its destination, the
move that carries it there and its class:

  V  verbatim: identical to the file of the same path in v1.15.1
  P  patched: differs from v1.15.1; the patch is recorded
  A  from v1.16.0: no v1.15.1 file, identical to the v1.16.0 file
  W  written for Beers, kept in the vendored block: a generic utility
     beside upstream's own
  F  forked: an upstream file Beers owns, under beers/forked/
  N  written for Beers, kept beside the forked files (the simplex interface
     of the Highs object, the cut helpers)
  B  a Beers build file

Two moves carry the tree from upstream's layout to the split layout:

  vendored   git mv of the V, P and A files and of the W files already in
             upstream's directories to third_party/highs/, a copy of
             upstream's LICENSE.txt and AUTHORS beside them;
  beers      git mv of the F and N files to beers/forked/ and of the B
             files to beers/.

A move rewrites build files (CMake lists, include roots, the CI workflow,
test scripts) and, with --docs, Markdown paths; it changes no C or C++
source apart from the include lines that name the N files leaving
beers/mip/ (INCLUDE_EDITS).

Commands
  manifest [--check]        write the manifest (needs the v1.15.1 and
                            v1.16.0 tags)
  records  [--check]        write third_party/highs/VENDORED.md and one
                            patch per P file under third_party/highs/patches/
  move --step S [--docs] [--check]
                            carry out move S (vendored or beers); with
                            --docs only the Markdown path rewrite
  names [--check]           apply beers/tools/rename-map.tsv to the Beers
                            tree: git mv of the renamed files and the token
                            rewrite of every tracked text file outside
                            third_party/highs/ (read_rename_map says how)
  check [--upstream DIR] [--require-base]
                            what the tests and CI run: the manifest covers
                            the tree (tracked and untracked files), each move
                            is complete or absent, no vendored file includes
                            a beers/ header outside INCLUDE_ALLOWLIST, every
                            recorded patch turns the v1.15.1 file into the
                            vendored file and no patch is left over

The v1.15.1 files come from --upstream DIR (an unpacked HiGHS 1.15.1 tree,
such as the one the pristine LP reference build fetches) or from the git tag.
Without either, check skips the patch records, or exits 77 (skipped) with
--require-base.  --check prints what would change and exits 1 without
writing anything.  All commands are idempotent.  Python 3.8 or newer, no
third-party modules.
"""

import argparse
import difflib
import hashlib
import os
import posixpath
import re
import shutil
import subprocess
import sys

BASE_TAG = "v1.15.1"
BASE_COMMIT = "04024d701f79feb8e2f18bc3df0dffc04ef05088"
PORT_TAG = "v1.16.0"

VENDOR = "third_party/highs"
FORKED = "beers/forked"
SELF = "beers/tools/standalone_split.py"
MANIFEST = "beers/tools/split-manifest.tsv"
VENDORED_MD = VENDOR + "/VENDORED.md"
PORTS_MD = VENDOR + "/PORTS.md"
PATCH_DIR = VENDOR + "/patches"

STEPS = ("vendored", "beers")

# Directories of upstream's layout whose files form the split.
UPSTREAM_DIRS = ("highs/", "check/", "extern/", "examples/")

# Upstream files at the top level: source path -> path inside the vendored
# block.  README_HiGHS.md is upstream's README.md.
TOP_FILES = {
    "README_HiGHS.md": "README.md",
    "THIRD_PARTY_NOTICES.md": "THIRD_PARTY_NOTICES.md",
    "Version.txt": "Version.txt",
}
# Path in v1.15.1 when it differs from the source path.
UPSTREAM_NAME = {"README_HiGHS.md": "README.md"}

# Copied, not moved: the licence and the authors list stay at the top level
# as well, where they name the Beers authors; the copies in the vendored
# block keep upstream's text.
COPIES = {
    "AUTHORS": VENDOR + "/AUTHORS",
    "LICENSE.txt": VENDOR + "/LICENSE.txt",
}

# Upstream files Beers owns (see the module documentation for how they were
# chosen).  They move to beers/forked/ with the path below highs/ kept, so
# every include of them resolves unchanged.
FORKED_FILES = (
    "highs/Highs.h",
    "highs/lp_data/Highs.cpp",
    "highs/lp_data/HighsInterface.cpp",
    "highs/lp_data/HighsLp.h",
    "highs/lp_data/HighsOptions.cpp",
    "highs/lp_data/HighsOptions.h",
    "highs/mip/HighsDebugSol.cpp",
    "highs/mip/HighsDebugSol.h",
    "highs/mip/HighsDomain.cpp",
    "highs/mip/HighsDomain.h",
    "highs/mip/HighsLpRelaxation.cpp",
    "highs/mip/HighsLpRelaxation.h",
    "highs/mip/HighsMipSolver.cpp",
    "highs/mip/HighsMipSolver.h",
    "highs/mip/HighsMipSolverData.cpp",
    "highs/mip/HighsMipSolverData.h",
    "highs/mip/HighsMipWorker.cpp",
    "highs/mip/HighsMipWorker.h",
    "highs/mip/HighsNodeQueue.cpp",
    "highs/mip/HighsNodeQueue.h",
    "highs/mip/HighsSearch.cpp",
    "highs/mip/HighsSearch.h",
    "highs/mip/HighsSeparation.cpp",
    "highs/mip/HighsSeparation.h",
    "highs/presolve/HPresolve.cpp",
    "highs/presolve/HPresolve.h",
    "highs/presolve/HighsPostsolveStack.cpp",
    "highs/presolve/HighsPostsolveStack.h",
)

# Files written for Beers that sit beside the forked files: the simplex
# interface of the Highs object and its adapter of the built-in simplex (in
# upstream's layout, the path below highs/ kept) and the cut helpers that
# vendored, forked and Beers files include (in beers/mip/, the path below
# beers/ kept).  They move with the forked files.
NEW_FORKED = (
    "beers/mip/HighsCutSafety.cpp",
    "beers/mip/HighsCutSafety.h",
    "beers/mip/HighsCutSense.h",
    "highs/lp_data/BeersSimplexSolver.cpp",
    "highs/lp_data/BeersSimplexSolver.h",
    "highs/lp_data/HighsSimplex.cpp",
    "highs/lp_data/HighsSimplex.h",
)

# Beers build files that leave upstream's layout with the beers move.
BUILD_FILES = {
    "highs/CMakeLists.txt": "beers/CMakeLists.txt",
    "app/CMakeLists.txt": "beers/app/CMakeLists.txt",
}

# Files written for Beers that live in the vendored block, because they are
# generic utilities beside upstream's own: source path -> (destination,
# why).  A source under beers/ joins the block with the beers move, one in
# upstream's directories with the vendored move.
BEERS_IN_VENDOR = {
    "highs/util/HighsCondVarWait.h": (
        VENDOR + "/highs/util/HighsCondVarWait.h",
        "a generic utility beside upstream's parallel code (a "
        "condition-variable wait ThreadSanitizer can follow); included by "
        "forked and Beers files"),
}
# The include lines that follow them (the only source edits of a move).
INCLUDE_EDITS = {
    "beers": [
        ('#include "beers/mip/HighsCutSafety.h"',
         '#include "mip/HighsCutSafety.h"'),
        ('#include "beers/mip/HighsCutSense.h"',
         '#include "mip/HighsCutSense.h"'),
    ],
}

# Includes of beers/ headers a vendored file may have, literal or reached
# through a relative path: (source path, header, the move after which the
# line is gone).  None = no end yet.
INCLUDE_ALLOWLIST = (
    # The switch that runs the upstream suite against the Beers LP engine.
    ("check/TestMain.cpp", "beers/core/feature_controls.h", None),
    # The cut helpers, until they join the forked files.
    ("highs/mip/HighsCutGeneration.cpp", "beers/mip/HighsCutSafety.h",
     "beers"),
    ("highs/mip/HighsCutPool.h", "beers/mip/HighsCutSense.h", "beers"),
)

# Build edits a move needs beyond the path rewrite: (path after the move,
# old text, new text, number of occurrences).
BUILD_EDITS = {
    "vendored": [
        ("CMakeLists.txt", "set_version(VERSION ${CMAKE_CURRENT_SOURCE_DIR})",
         "set_version(VERSION ${CMAKE_CURRENT_SOURCE_DIR}/" + VENDOR + ")", 1),
        ("CMakeLists.txt", "add_subdirectory(check)",
         "add_subdirectory(" + VENDOR + "/check check)", 2),
        ("CMakeLists.txt", "add_subdirectory(examples)",
         "add_subdirectory(" + VENDOR + "/examples examples)", 1),
        ("CMakeLists.txt",
         "      README.md\n      " + VENDOR + "/README.md\n",
         "      README.md\n", 1),
        ("CMakeLists.txt",
         "      DESTINATION ${CMAKE_INSTALL_DOCDIR})\nendif()\n",
         "      DESTINATION ${CMAKE_INSTALL_DOCDIR})\n"
         "  install(FILES " + VENDOR + "/README.md\n"
         "      DESTINATION ${CMAKE_INSTALL_DOCDIR} RENAME README_HiGHS.md)\n"
         "endif()\n", 1),
        ("highs/CMakeLists.txt",
         '      string(REPLACE ../' + VENDOR + '/extern/ "" dir ${dir})\n',
         '      string(REGEX REPLACE "^\\\\.\\\\./(' + VENDOR + '/highs|'
         + VENDOR + '/extern|' + FORKED + ')(/|$)" "" dir ${dir})\n', 2),
        (VENDOR + "/check/CMakeLists.txt",
         "configure_file(${PROJECT_SOURCE_DIR}/" + VENDOR
         + "/check/HCheckConfig.h.in ${HIGHS_BINARY_DIR}/HCheckConfig.h)",
         "beers_configure_check_config()", 2),
        (VENDOR + "/check/CMakeLists.txt",
         "include(CTest)\n",
         "include(CTest)\n"
         "\n"
         "# HIGHS_DIR in HCheckConfig.h is the root of the vendored HiGHS tree,\n"
         "# where the upstream tests find check/instances.  HCheckConfig.h.in\n"
         "# spells it @CMAKE_SOURCE_DIR@, so the variable is set for this call.\n"
         "function(beers_configure_check_config)\n"
         "  set(CMAKE_SOURCE_DIR \"${PROJECT_SOURCE_DIR}/" + VENDOR + "\")\n"
         "  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/HCheckConfig.h.in\n"
         "    ${HIGHS_BINARY_DIR}/HCheckConfig.h)\n"
         "endfunction()\n", 1),
        ("cmake/cpp-highs.cmake",
         "  $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}>\n",
         "  $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}>\n"
         "  # lp_data, mip and presolve are split between the vendored block and\n"
         "  # the forked files, whose headers include each other by bare name.\n"
         + "".join("  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/%s/%s>\n" % (top, d)
                   for top in (VENDOR + "/highs", "highs")
                   for d in ("lp_data", "mip", "presolve")), 1),
        (VENDOR + "/check/CMakeLists.txt",
         "  add_executable(unit_tests ${TEST_SOURCES})\n",
         "  add_executable(unit_tests ${TEST_SOURCES})\n"
         "  # The Beers cases include upstream test helpers as check/<file>.\n"
         "  target_include_directories(unit_tests PRIVATE\n"
         "    ${PROJECT_SOURCE_DIR}/" + VENDOR + ")\n", 1),
        ("beers/check/check_simplex_access.py",
         'DIRS = ("highs", "beers", "app", "check", "examples", "extern")',
         'DIRS = ("highs", "beers", "app", "' + VENDOR + '")', 1),
    ],
    "beers": [
        ("cmake/cpp-highs.cmake", "add_subdirectory(highs)",
         "add_subdirectory(beers highs)", 1),
        ("CMakeLists.txt", "add_subdirectory(highs)",
         "add_subdirectory(beers highs)", 1),
        ("CMakeLists.txt", "add_subdirectory(app)",
         "add_subdirectory(beers/app app)", 2),
        ("beers/check/check_simplex_access.py",
         'DIRS = ("highs", "beers", "app", "' + VENDOR + '")',
         'DIRS = ("beers", "' + VENDOR + '")', 1),
    ],
}

# Text edits of the --docs pass beyond the path rewrite: (path, old text,
# new text, number of occurrences).
DOC_EDITS = {
    "vendored": [
        ("README.md",
         "Every file the fork adds is under `beers/`, apart from the "
         "repository's meta files and one\n"
         "test fixture, `" + VENDOR + "/check/instances/"
         "general20-20-20-20-20-2.kkt.mps`, next to the upstream test\n"
         "that reads it. The other files under `highs/`, `app/`, `" + VENDOR
         + "/check/` and `cmake/` are HiGHS's own;\n"
         "about eighty of them carry the fork's patches, because "
         "complementarity has to be understood\n"
         "by the MIP layer itself ([`UPSTREAM_DIFF.md`](UPSTREAM_DIFF.md)).\n",
         "Every file the fork adds is under `beers/`, apart from the "
         "repository's meta files and the few\n"
         "files written for Beers that live in the vendored block, "
         "listed in\n"
         "[`" + VENDORED_MD + "`](" + VENDORED_MD + "). Upstream HiGHS "
         "lives in\n"
         "`" + VENDOR + "/`, in upstream's own layout: verbatim files, files "
         "with a recorded patch, and\n"
         "upstream's tests and instances. The upstream files the fork "
         "changed most are under `highs/`,\n"
         "because complementarity has to be understood by the MIP layer "
         "itself; `app/` and `cmake/` hold the build.\n", 1),
        ("README.md", "| everything else | Upstream HiGHS |",
         "| `" + VENDOR + "/` | Upstream HiGHS 1.15.1, verbatim or with the "
         "patches recorded in `VENDORED.md` |", 1),
    ],
    "beers": [
        ("README.md",
         "upstream's tests and instances. The upstream files the fork "
         "changed most are under `" + FORKED + "/`,\n"
         "because complementarity has to be understood by the MIP layer "
         "itself; `app/` and `cmake/` hold the build.\n",
         "upstream's tests and instances. The upstream files the fork "
         "changed most are Beers code under\n"
         "`" + FORKED + "/`, with their HiGHS names, because complementarity "
         "has to be understood by the MIP\n"
         "layer itself; `VENDORED.md` also says which of the fork's changes "
         "are bilevel-specific.\n"
         "The build is the top-level `CMakeLists.txt` with `cmake/`, "
         "`beers/CMakeLists.txt` (the library)\n"
         "and `beers/app/CMakeLists.txt`.\n", 1),
        ("README.md", "| `" + FORKED + "/mip/` | Patched HiGHS MIP files:",
         "| `" + FORKED + "/mip/` | HiGHS MIP files Beers owns:", 1),
    ],
}

# Files the path rewrite of a move reads.  Markdown only with --docs.
BUILD_NAMES = {"CMakeLists.txt"}
BUILD_SUFFIXES = (".cmake", ".yml", ".yaml", ".py", ".sh")
REWRITE_SKIP = {
    SELF, MANIFEST,
    # Records of past changes and of upstream's own paths.
    "CHANGELOG.md", VENDORED_MD, PORTS_MD,
}
CXX_SUFFIXES = (".h", ".hh", ".hpp", ".c", ".cc", ".cpp")

# The library's CMake file: paths in it and in cmake/sources.cmake are
# relative to its directory.
LIB_CMAKE = "highs/CMakeLists.txt"
SOURCES_CMAKE = "cmake/sources.cmake"


class SplitError(Exception):
    pass


def run_git(root, *args, check=True, binary=False):
    p = subprocess.run(["git", "-C", root] + list(args), stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE)
    if check and p.returncode != 0:
        raise SplitError("git %s: %s" % (" ".join(args),
                                         p.stderr.decode(errors="replace").strip()))
    return p.stdout if binary else p.stdout.decode()


def blob_id(data):
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


def read_bytes(root, path):
    with open(os.path.join(root, path), "rb") as f:
        return f.read()


def write_bytes(root, path, data):
    full = os.path.join(root, path)
    os.makedirs(os.path.dirname(full), exist_ok=True)
    with open(full, "wb") as f:
        f.write(data)


# ---------------------------------------------------------------- rules

def rule(src):
    """(destination, move, class without content) of a source path, or None."""
    if src in FORKED_FILES:
        return FORKED + src[len("highs"):], "beers", "F"
    if src in NEW_FORKED:
        top = "beers" if src.startswith("beers/") else "highs"
        return FORKED + src[len(top):], "beers", "N"
    if src in BUILD_FILES:
        return BUILD_FILES[src], "beers", "B"
    if src in BEERS_IN_VENDOR:
        move = "beers" if src.startswith("beers/") else "vendored"
        return BEERS_IN_VENDOR[src][0], move, "W"
    if src in TOP_FILES:
        return VENDOR + "/" + TOP_FILES[src], "vendored", None
    if src in COPIES:
        return COPIES[src], "vendored", None
    if src.startswith(UPSTREAM_DIRS):
        return VENDOR + "/" + src, "vendored", None
    return None


def explicit_sources():
    out = {}
    for src in list(FORKED_FILES) + list(NEW_FORKED) + list(BUILD_FILES) \
            + list(BEERS_IN_VENDOR) + list(TOP_FILES):
        out[rule(src)[0]] = src
    return out


def source_of(path):
    """Source path of a file in either layout, or None outside the split."""
    if rule(path) is not None:
        return path
    exp = explicit_sources()
    if path in exp:
        return exp[path]
    if path in COPIES.values() or path in (VENDORED_MD, PORTS_MD) \
            or path.startswith(PATCH_DIR + "/"):
        return None
    if path.startswith(VENDOR + "/"):
        rest = path[len(VENDOR) + 1:]
        if rest.startswith(UPSTREAM_DIRS):
            return rest
        raise SplitError("%s: no rule maps it into the vendored block" % path)
    if path.startswith(FORKED + "/"):
        return "highs" + path[len(FORKED):]
    return None


class Row:
    __slots__ = ("source", "destination", "move", "klass", "upstream", "op")

    def __init__(self, source, destination, move, klass, upstream, op):
        self.source, self.destination, self.move = source, destination, move
        self.klass, self.upstream, self.op = klass, upstream, op

    def line(self):
        return "\t".join((self.source, self.destination, self.move,
                          self.klass, self.upstream, self.op))


MANIFEST_HEADER = (
    "# Generated by beers/tools/standalone_split.py manifest; do not edit.\n"
    "# class: V verbatim v1.15.1, P patched (record in third_party/highs/"
    "patches), A from v1.16.0,\n"
    "#        W written for Beers and kept in the vendored block (a generic "
    "utility),\n"
    "#        F upstream file Beers owns (beers/forked), N written for Beers "
    "beside the forked files, B build file\n"
    "# source\tdestination\tmove\tclass\tupstream\top\n")


def read_manifest(root):
    rows = []
    path = os.path.join(root, MANIFEST)
    if not os.path.exists(path):
        raise SplitError("%s is missing; run the manifest command" % MANIFEST)
    with open(path) as f:
        for ln in f:
            if ln.startswith("#") or not ln.strip():
                continue
            rows.append(Row(*ln.rstrip("\n").split("\t")))
    return rows


def tracked(root):
    return run_git(root, "ls-files", "-z").split("\0")[:-1]


WALK_DIRS = (VENDOR, FORKED) + tuple(d.rstrip("/") for d in UPSTREAM_DIRS)


def present_files(root):
    """Tracked files and every file under the split's directories, tracked
    or not."""
    out = set(tracked(root))
    for top in WALK_DIRS:
        for d, _, files in os.walk(os.path.join(root, top)):
            rel = os.path.relpath(d, root).replace(os.sep, "/")
            for f in files:
                out.add(rel + "/" + f)
    return out


def sources_in_tree(root):
    srcs = set()
    for p in present_files(root):
        s = source_of(p)
        if s is not None:
            srcs.add(s)
    for s in COPIES:
        srcs.add(s)
    return srcs


def current_path(root, row):
    """Where the row's file is now; raises when it is in both or neither."""
    at_src = os.path.isfile(os.path.join(root, row.source))
    at_dst = os.path.isfile(os.path.join(root, row.destination))
    if row.op == "cp":
        return row.destination if at_dst else row.source
    if at_src and at_dst:
        raise SplitError("%s exists at both %s and %s" %
                         (row.source, row.source, row.destination))
    if not at_src and not at_dst:
        raise SplitError("%s is at neither %s nor %s" %
                         (row.source, row.source, row.destination))
    return row.destination if at_dst else row.source


def applied_steps(root, rows):
    """The moves the tree has had; raises on a half-done move."""
    done = []
    for step in STEPS:
        state = set()
        for r in rows:
            if r.move == step:
                state.add(current_path(root, r) == r.destination)
        if len(state) > 1:
            bad = [r.source for r in rows if r.move == step
                   and current_path(root, r) == r.source][:5]
            raise SplitError("move %s is half done (still at the source: %s)"
                             % (step, ", ".join(bad)))
        if state == {True}:
            done.append(step)
    if done and done != list(STEPS[:len(done)]):
        raise SplitError("moves applied out of order: %s" % done)
    return done


# ---------------------------------------------------------------- base

class Base:
    """The v1.15.1 files, from an unpacked tree or from the git tag."""

    def __init__(self, root, upstream=None):
        self.root, self.upstream = root, upstream
        self.ids = None
        if upstream is not None and not os.path.isfile(
                os.path.join(upstream, "highs", "Highs.h")):
            raise SplitError("--upstream %s is not an unpacked HiGHS v1.15.1 "
                             "tree (no highs/Highs.h there)" % upstream)
        if upstream is None:
            out = run_git(root, "ls-tree", "-r", BASE_TAG, check=False)
            if not out:
                raise SplitError("no v1.15.1 files: the tag %s is missing and "
                                 "no --upstream tree was given" % BASE_TAG)
            self.ids = {}
            for ln in out.splitlines():
                meta, path = ln.split("\t", 1)
                self.ids[path] = meta.split()[2]

    def has(self, path):
        if self.upstream is not None:
            return os.path.isfile(os.path.join(self.upstream, path))
        return path in self.ids

    def read(self, path):
        if self.upstream is not None:
            return read_bytes(self.upstream, path)
        return run_git(self.root, "cat-file", "blob", self.ids[path],
                       binary=True)

    def same(self, path, data):
        if self.upstream is not None:
            return self.read(path) == data
        return self.ids[path] == blob_id(data)


def tag_blob(root, tag, path):
    out = run_git(root, "ls-tree", tag, "--", path, check=False)
    if not out:
        return None
    return out.split()[2]


# ---------------------------------------------------------------- manifest

def build_manifest(root):
    base = Base(root)
    rows = []
    for src in sorted(sources_in_tree(root)):
        dst, move, klass = rule(src)
        cur = dst if os.path.isfile(os.path.join(root, dst)) else src
        if not os.path.isfile(os.path.join(root, cur)):
            raise SplitError("%s: file not found" % src)
        upstream = UPSTREAM_NAME.get(src, src)
        if not base.has(upstream):
            upstream = "-"
        if klass is None:
            if upstream == "-":
                blob = tag_blob(root, PORT_TAG, src)
                if blob is None or blob != blob_id(read_bytes(root, cur)):
                    raise SplitError(
                        "%s has no v1.15.1 file and is not the v1.16.0 file; "
                        "give it a rule (BEERS_IN_VENDOR, NEW_FORKED, ...)"
                        % src)
                klass = "A"
            elif base.same(upstream, read_bytes(root, cur)):
                klass = "V"
            else:
                klass = "P"
        op = "cp" if src in COPIES else "mv"
        rows.append(Row(src, dst, move, klass, upstream, op))
    return rows


def cmd_manifest(root, args):
    rows = build_manifest(root)
    text = MANIFEST_HEADER + "".join(r.line() + "\n" for r in rows)
    path = os.path.join(root, MANIFEST)
    old = open(path).read() if os.path.exists(path) else None
    counts = {}
    for r in rows:
        counts[r.klass] = counts.get(r.klass, 0) + 1
    print("manifest: %d files (%s)" % (len(rows), ", ".join(
        "%s %d" % kv for kv in sorted(counts.items()))))
    if old == text:
        print("manifest: up to date")
        return 0
    if args.check:
        print("manifest: %s would change" % MANIFEST)
        show_diff(old or "", text, MANIFEST)
        return 1
    write_bytes(root, MANIFEST, text.encode())
    print("manifest: wrote %s" % MANIFEST)
    return 0


def show_diff(old, new, name, limit=40):
    lines = list(difflib.unified_diff(old.splitlines(), new.splitlines(),
                                      name, name, lineterm=""))
    for ln in lines[:limit]:
        print("  " + ln)
    if len(lines) > limit:
        print("  ... %d more lines" % (len(lines) - limit))


# ---------------------------------------------------------------- patches

def make_patch(upstream, old, new):
    """Unified diff of two byte strings, text kept byte for byte (latin-1)."""
    a = old.decode("latin-1").splitlines(True)
    b = new.decode("latin-1").splitlines(True)
    out = []
    for ln in difflib.unified_diff(a, b, "a/" + upstream, "b/" + upstream, n=3):
        if ln.startswith(("---", "+++")):
            ln = ln.rstrip("\n") + "\n"
        if not ln.endswith("\n"):
            ln += "\n\\ No newline at end of file\n"
        out.append(ln)
    return "".join(out).encode("latin-1")


HUNK = re.compile(r"^@@ -(\d+)(?:,(\d+))? \+(\d+)(?:,(\d+))? @@")


def apply_patch(old, patch):
    """Apply a unified diff made by make_patch; None when it does not fit."""
    a = old.decode("latin-1").splitlines(True)
    lines = patch.decode("latin-1").splitlines(True)
    out, pos, i = [], 0, 0
    while i < len(lines) and not lines[i].startswith("@@"):
        i += 1
    while i < len(lines):
        m = HUNK.match(lines[i])
        if not m:
            return None
        start = int(m.group(1)) - (0 if m.group(2) == "0" else 1)
        if start < pos:
            return None
        out.extend(a[pos:start])
        pos = start
        i += 1
        while i < len(lines) and not lines[i].startswith("@@"):
            ln = lines[i]
            tag, body = ln[:1], ln[1:]
            noeol = i + 1 < len(lines) and \
                lines[i + 1].startswith("\\ No newline")
            if noeol:
                body = body.rstrip("\n")
            if tag in (" ", "-"):
                if pos >= len(a) or a[pos] != body:
                    return None
                pos += 1
                if tag == " ":
                    out.append(body)
            elif tag == "+":
                out.append(body)
            else:
                return None
            i += 2 if noeol else 1
    out.extend(a[pos:])
    return "".join(out).encode("latin-1")


def patch_counts(patch):
    add = rem = 0
    for ln in patch.decode("latin-1").splitlines():
        if ln.startswith("+") and not ln.startswith("+++"):
            add += 1
        elif ln.startswith("-") and not ln.startswith("---"):
            rem += 1
    return add, rem


# ---------------------------------------------------------------- records

VENDORED_HEAD = """# Beers and upstream HiGHS

Beers is a solver for **linear bilevel optimization** derived from
[HiGHS](https://github.com/ERGO-Code/HiGHS): the KKT reformulation's
complementarity conditions are enforced by native branch-and-bound rather than
by big-M binaries.  It is a hard fork of HiGHS 1.15.1; upstream releases are
not merged, single upstream fixes are ported.  HiGHS's presolve, MIP framework
and IPX interior point solver run underneath Beers, with the changes this file
points to.  Beers LP (`beers/lp/`), Beers' own dual simplex, solves every
simplex LP by default; the built-in HiGHS simplex is the alternative
`bilevel_simplex_solver=highs`, which the literature preset selects.  The
repository has no PDLP, no QP solver and no `highs` executable, and
`Highs::run` refuses a model with a quadratic objective.

This file is the one record of the fork's relation to upstream: its base, where
upstream's files live, which of the fork's changes are bilevel-specific, and
every patched upstream file.

| | |
|---|---|
| **Base** | HiGHS v1.15.1, `04024d701` (ERGO-Code/HiGHS, merge of PR #3127) |
| **Last upstream sync** | `608932cfb`; every commit after it is fork work |
| **Ports** | single fixes ported from later releases, recorded in [`PORTS.md`](PORTS.md) |
| **Forked files** | the upstream files Beers changed most live in [`beers/forked/`](../../beers/forked) and are Beers code, not patches |

```bash
git diff 04024d701 HEAD      # the fork, exactly: the base is an ancestor of HEAD
git log  04024d701..HEAD     # the fork's commits, none of them upstream's
```

That diff is the authoritative answer to "what changed".  This file does not
restate it in prose; for the vendored block it keeps one diff per patched file
(below).

## Where the files live

Almost every file the fork adds lives under `beers/` or `website/`.  The others
are the repository's meta files at the top level (`README.md`, `AGENTS.md`,
`CLAUDE.md`, `CHANGELOG.md`, `RELEASING.md`, `CONTRIBUTING.md` and the like),
`.agents/`, `.claude/`, `.github/workflows/ci.yml`, and the few files written
for Beers that live in this directory, listed under "Files written for Beers".

This directory holds upstream HiGHS in upstream's own layout: `highs/` (the
solver sources), `check/` (upstream's unit tests and test instances), `extern/`
(pdqsort, zstr, Catch), `examples/`, and upstream's `README.md`, `AUTHORS`,
`LICENSE.txt`, `THIRD_PARTY_NOTICES.md` and `Version.txt`.  It compiles into
the one library together with `beers/`.

The upstream files the fork changed most are Beers code under `beers/forked/`,
with their HiGHS names, next to the simplex interface of the solver object
(`beers/forked/lp_data/HighsSimplex.{h,cpp}` and `BeersSimplexSolver.{h,cpp}`)
and the cut helpers that vendored, forked and Beers files include
(`beers/forked/mip/HighsCutSafety.{h,cpp}` and `HighsCutSense.h`).

| Where the explanations live | |
|---|---|
| What Beers is, and how to build and run it | [`README.md`](../../README.md); upstream's README is [`README.md`](README.md) in this directory |
| The flow through the solver, step by step | [`beers/docs/solver_flow.md`](../../beers/docs/solver_flow.md) |
| Module map, conventions, and the documentation index | [`beers/README.md`](../../beers/README.md) |
| The in-tree LP solver against pristine 1.15.1 | [`beers/docs/untuned_lp_side.md`](../../beers/docs/untuned_lp_side.md) |
| Other changes below the MIP layer, which affect *every* model | [`beers/docs/lp_groundwork.md`](../../beers/docs/lp_groundwork.md) |
| How bilevel structure reaches the solver | `beers/forked/lp_data/HighsLp.h`: `BilevelAnnotations` |

## What is bilevel-specific, and what is not

Useful for reviewers, and for deciding what could go upstream.

**Bilevel-gated**, inert unless `HighsLp::bilevel_` is non-empty: everything
the `beers/` tree implements apart from Beers LP, the complementarity cut
separators, lambda-cleanup, complementarity propagation and branching, the
complementarity presolve routines, and the pair remapping.  They do not act on
a model without complementarity pairs.

The *compilation* is not separate: the bodies under `beers/` link into
`libbeers`, so they are built into every program that links it.  A change there
can break the build of every such program, upstream's unit tests included.

**Generally applicable, active on every model:**

| Change | Notes |
|---|---|
| Beers LP (`beers/lp/`, `beers/lp_iface/`) | The simplex solver of every `Highs` object under the default `bilevel_simplex_solver=beers-lp`; upstream's unit tests select the built-in simplex (`check/TestMain.cpp`) |
| Free-format MPS reader speedups | Pure win, no behaviour change |
| `-fno-semantic-interposition` (`beers/CMakeLists.txt`) | Bit-identical results, about 2 % of total time on the 434-instance set |
| LP solver: work counters, three correctness fixes, the NLA debug-level gate | Listed in `untuned_lp_side.md`; checked against pristine 1.15.1 by the LP agreement tests |
| `HighsCutPool` deferred retraction | Fixes a real cut-lifetime bug |
| `HighsCutSense` | Fixes a class of silent wrong-answer bugs |
| `HighsDebugSol` / `HighsImplications` hardening | Catches unsound global facts |
| Postsolve column-transform tracking | Generic mechanism, bilevel-motivated |
| Presolve dependent-equations search: work limit (`HPresolve.cpp`, `HFactor`) | Behaviour change on every model: the search's factorization stops after 3.2e9 matrix entries visited (a few seconds) where upstream stops after `max(1, min(0.01 x time limit, 1000))` s of wall clock, 1000 s without a time limit; a time limit inside the search stops presolve.  Rows removed are identical on the 19 `check/instances` models that run the search |

### No CI comparison with upstream on MIP models

The LP solver differs from pristine 1.15.1 only as `untuned_lp_side.md` lists,
and the LP agreement tests `beers_untuned_lp_agreement_{run,optimizelp}`
compare it with pristine 1.15.1 on a sequence of LP solves.  The MIP-layer
changes in the table above are argued result-preserving in-source; no CI check
compares the fork's MIP solver with upstream on non-bilevel models.  A
regression job against upstream on a MIPLIB subset would turn that argument
into a check.

## The vendored block

Every file here is verbatim v1.15.1, carries a patch recorded below, is a file
of v1.16.0, or is one of the few files written for Beers that live here because
they are generic utilities (listed below); the Beers-written headers vendored
files include live in `beers/forked/`.  [`patches/`](patches) holds one
unified diff per patched file, against the v1.15.1 file of the same upstream
path.  The manifest [`beers/tools/split-manifest.tsv`](../../beers/tools/split-manifest.tsv)
lists every file with its class.

Regenerate this file and the patches after changing a vendored file:

```bash
python3 beers/tools/standalone_split.py manifest         # needs the v1.15.1 and v1.16.0 tags
python3 beers/tools/standalone_split.py records          # needs the v1.15.1 tag
python3 beers/tools/standalone_split.py check            # what ctest and CI run
```

The check fails when a vendored file no longer matches its recorded patch,
when a patch file has no patched file, and when a file under `third_party/highs/`
or `beers/forked/`, tracked or not, is missing from the manifest.  `records`
keeps the "why" column; a new row starts with the kind of change it can tell
from the tags and is given its reason by hand.

`records` writes this whole file.  The text above the include exceptions is
`VENDORED_HEAD` in `beers/tools/standalone_split.py`: edit it there, then run
`records`.

## Merging develop into the ports branch

Develop has upstream's layout's paths (`highs/...`, `check/...`); the ports
branch has the split layout.  After each develop-to-ports merge:

1. Resolve the conflicts on the moved files: git follows the exact renames,
   so a develop change to `highs/mip/X.cpp` lands in
   `third_party/highs/highs/mip/X.cpp` or `beers/forked/mip/X.cpp`.
2. Place every file develop adds under `highs/`, `check/`, `extern/` or
   `examples/` by hand: `git mv` it to the place its rule gives
   (`third_party/highs/...`, or `beers/forked/...` for a new forked file), add
   it to `cmake/sources.cmake` with that path, and add a rule in
   `beers/tools/standalone_split.py` when it is written for Beers.
3. Run `manifest`, then `records`; give each new patched file its reason and
   update the reason of every row whose patch changed.
4. Run `check`, build, and run the tests.

## Includes of Beers headers

A vendored file includes vendored headers and the forked headers of
`beers/forked/`, never another `beers/` header, literally or through a relative
path.  The exceptions, kept by the check:

"""

VENDORED_TABLE_HEAD = """
## Patched files

| file | + | - | why |
|---|---:|---:|---|
"""


def vendored_rows(rows):
    return [r for r in rows if r.destination.startswith(VENDOR + "/")]


def allowlist_lines(done):
    out = []
    for src, header, until in INCLUDE_ALLOWLIST:
        if until is not None and until in done:
            continue
        out.append("- `%s` includes `%s`" % (src, header))
    return out


def parse_whys(text):
    whys = {}
    for ln in text.splitlines():
        m = re.match(r"^\| `([^`]+)` \| \d+ \| \d+ \| (.*) \|$", ln)
        if m:
            whys[m.group(1)] = m.group(2)
    return whys


def default_why(root, row, data, add):
    if os.path.basename(row.upstream) == "CMakeLists.txt":
        return "Beers build of the vendored tests"
    blob = tag_blob(root, PORT_TAG, row.upstream)
    if blob is not None and blob == blob_id(data):
        return "equal to v1.16.0 (port)"
    if add == 0:
        return "deletions only"
    return ""


def render_records(root, rows, base, old_md):
    done = applied_steps(root, rows)
    whys = parse_whys(old_md)
    patches = {}
    table = []
    added = []
    for r in vendored_rows(rows):
        cur = current_path(root, r)
        data = read_bytes(root, cur)
        if r.klass in ("A", "W"):
            added.append(r)
            continue
        if r.klass == "V":
            if not base.same(r.upstream, data):
                raise SplitError("%s is class V but differs from v1.15.1; "
                                 "run the manifest command" % cur)
            continue
        if r.klass != "P":
            raise SplitError("%s: class %s in the vendored block" %
                             (r.source, r.klass))
        old = base.read(r.upstream)
        ppath = PATCH_DIR + "/" + r.upstream + ".diff"
        full = os.path.join(root, ppath)
        patch = None
        if os.path.exists(full):
            stored = read_bytes(root, ppath)
            if apply_patch(old, stored) == data:
                patch = stored
        if patch is None:
            patch = make_patch(r.upstream, old, data)
            if apply_patch(old, patch) != data:
                raise SplitError("%s: the generated patch does not apply"
                                 % r.upstream)
        patches[ppath] = patch
        add, rem = patch_counts(patch)
        why = whys.get(r.upstream)
        if why is None:
            why = default_why(root, r, data, add) if base.upstream is None \
                else ""
        table.append("| `%s` | %d | %d | %s |" % (r.upstream, add, rem, why))
    md = VENDORED_HEAD
    md += "\n".join(allowlist_lines(done)) + "\n"
    md += VENDORED_TABLE_HEAD + "\n".join(table) + "\n"
    md += ("\n## Files written for Beers\n\n"
           "Beers files that live in this block, because they are generic "
           "utilities.\n\n")
    md += "\n".join(sorted(
        "- `%s`: %s" % (r.destination[len(VENDOR) + 1:],
                        BEERS_IN_VENDOR[r.source][1])
        for r in added if r.klass == "W")) + "\n"
    md += ("\n## Files from v1.16.0\n\n"
           "Files with no v1.15.1 counterpart, identical to v1.16.0 "
           "(ported test instances).\n\n")
    md += "\n".join(sorted(
        "- `%s`" % r.destination[len(VENDOR) + 1:]
        for r in added if r.klass == "A")) + "\n"
    removed = removed_upstream(base, rows) if base.upstream is None else None
    if removed is None:
        m = re.search(r"\n## Upstream files not in the tree\n.*", old_md,
                      re.S)
        md += m.group(0) if m else ""
    else:
        md += ("\n## Upstream files not in the tree\n\n"
               "Files of v1.15.1 under `highs/`, `check/`, `extern/` and "
               "`examples/` that the fork removed, per directory.\n\n"
               "| directory | files |\n|---|---:|\n")
        md += "".join("| `%s` | %d |\n" % kv for kv in removed)
    return md.encode(), patches


def removed_upstream(base, rows):
    have = {r.upstream for r in rows}
    counts = {}
    for path in base.ids:
        if not path.startswith(UPSTREAM_DIRS) or path in have:
            continue
        parts = path.split("/")
        d = "/".join(parts[:2]) if len(parts) > 2 else parts[0]
        if parts[0] in ("highs", "check") and len(parts) > 3:
            d = "/".join(parts[:3]) if parts[1] in ("ipm", "io", "pdlp",
                                                   "interfaces") else d
        counts[d + "/"] = counts.get(d + "/", 0) + 1
    return sorted(counts.items())


def cmd_records(root, args, written=None):
    rows = read_manifest(root)
    base = Base(root, args.upstream)
    md_path = os.path.join(root, VENDORED_MD)
    old_md = open(md_path).read() if os.path.exists(md_path) else ""
    md, patches = render_records(root, rows, base, old_md)
    changes = []
    if old_md.encode() != md:
        changes.append(VENDORED_MD)
    existing = set()
    pdir = os.path.join(root, PATCH_DIR)
    if os.path.isdir(pdir):
        for d, _, files in os.walk(pdir):
            for f in files:
                existing.add(posixpath.relpath(
                    posixpath.join(d.replace(os.sep, "/"), f),
                    root.replace(os.sep, "/")))
    stale = sorted(existing - set(patches))
    for p, data in sorted(patches.items()):
        full = os.path.join(root, p)
        if not os.path.exists(full) or read_bytes(root, p) != data:
            changes.append(p)
    changes += ["%s (stale)" % p for p in stale]
    print("records: %d patched files" % len(patches))
    if not changes:
        print("records: up to date")
        return 0
    for c in changes[:30]:
        print("  would write " + c if args.check else "  writing " + c)
    if args.check:
        return 1
    write_bytes(root, VENDORED_MD, md)
    for p, data in patches.items():
        write_bytes(root, p, data)
    for p in stale:
        os.remove(os.path.join(root, p))
    if written is not None:
        written += [VENDORED_MD] + sorted(patches) + stale
    return 0


# ---------------------------------------------------------------- check

INCLUDE_RE = re.compile(r'^\s*#\s*include\s*([<"])([^">]+)[">]', re.M)
# Include roots of the library in either layout, in search order.
INCLUDE_ROOTS = ("", VENDOR + "/extern", "extern", VENDOR + "/highs",
                 "highs", VENDOR, FORKED)


def resolve_include(root, cur, quote, inc):
    """Repository path an include reaches, or None (a system header)."""
    bases = ([posixpath.dirname(cur)] if quote == '"' else []) + \
        list(INCLUDE_ROOTS)
    for b in bases:
        p = posixpath.normpath(posixpath.join(b, inc))
        if not p.startswith("../") and os.path.isfile(os.path.join(root, p)):
            return p
    return None


def include_findings(root, rows, done):
    allowed = {(s, h) for s, h, until in INCLUDE_ALLOWLIST
               if until is None or until not in done}
    seen, bad = set(), []
    for r in vendored_rows(rows):
        cur = current_path(root, r)
        # Files that join the vendored block with a later move are Beers
        # files until then.
        if not cur.endswith(CXX_SUFFIXES) or cur.startswith("beers/"):
            continue
        text = read_bytes(root, cur).decode("latin-1")
        for m in INCLUDE_RE.finditer(text):
            inc = m.group(2)
            hit = resolve_include(root, cur, m.group(1), inc)
            if inc.startswith("beers/") and not inc.startswith(FORKED + "/"):
                target = inc
            elif hit is not None and hit.startswith("beers/") and \
                    not hit.startswith(FORKED + "/"):
                target = hit
            else:
                continue
            if (r.source, target) in allowed:
                seen.add((r.source, target))
            else:
                bad.append("%s includes %s (%s)" % (cur, inc, target))
    unused = ["%s -> %s" % x for x in sorted(allowed - seen)]
    return bad, unused


def cmd_check(root, args):
    failures = []
    rows = read_manifest(root)
    srcs = sources_in_tree(root)
    listed = {r.source for r in rows}
    for s in sorted(srcs - listed):
        failures.append("not in the manifest: %s" % s)
    for s in sorted(listed - srcs):
        failures.append("in the manifest but not in the tree: %s" % s)
    for r in rows:
        want = rule(r.source)
        if want is None or want[0] != r.destination or want[1] != r.move:
            failures.append("manifest row disagrees with the rules: %s"
                            % r.source)
    done = []
    try:
        done = applied_steps(root, [r for r in rows if r.source in srcs])
    except SplitError as e:
        failures.append(str(e))
    print("check: %d files in the manifest; moves applied: %s"
          % (len(rows), ", ".join(done) or "none"))
    bad, unused = include_findings(root, [r for r in rows if r.source in srcs],
                                   done)
    failures += ["vendored file with a beers/ include: " + b for b in bad]
    failures += ["include allowlist entry not used: " + u for u in unused]
    base = None
    try:
        base = Base(root, args.upstream)
    except SplitError as e:
        if args.upstream is not None:
            raise
        if args.require_base:
            for f in failures:
                print("FAIL: " + f)
            print("check: skipped, the patch records need the v1.15.1 files "
                  "(%s)" % e)
            return 1 if failures else 77
        print("check: patch records not checked (%s)" % e)
    patched = {PATCH_DIR + "/" + r.upstream + ".diff" for r in rows
               if r.klass == "P" and r.source in srcs}
    for p in sorted(present_files(root)):
        if p.startswith(PATCH_DIR + "/") and p not in patched:
            failures.append("patch record without a patched file: %s" % p)
    if base is not None:
        n = 0
        for r in vendored_rows(rows):
            if r.source not in srcs:
                continue
            cur = current_path(root, r)
            data = read_bytes(root, cur)
            if r.klass == "V":
                if not base.same(r.upstream, data):
                    failures.append("%s differs from v1.15.1 but is listed "
                                    "as verbatim" % cur)
            elif r.klass == "P":
                ppath = PATCH_DIR + "/" + r.upstream + ".diff"
                if not os.path.exists(os.path.join(root, ppath)):
                    failures.append("no patch record %s" % ppath)
                    continue
                patch = read_bytes(root, ppath)
                if apply_patch(base.read(r.upstream), patch) != data:
                    failures.append("%s does not match its patch record %s"
                                    % (cur, ppath))
                n += 1
            elif r.klass in ("A", "W") and base.has(r.source):
                failures.append("%s is listed as class %s but exists in "
                                "v1.15.1" % (cur, r.klass))
        md = os.path.join(root, VENDORED_MD)
        rec = parse_whys(open(md).read()) if os.path.exists(md) else {}
        want = {r.upstream for r in vendored_rows(rows)
                if r.klass == "P" and r.source in srcs}
        if set(rec) != want:
            failures.append("%s does not list exactly the patched files "
                            "(missing %s; extra %s)" % (
                                VENDORED_MD, sorted(want - set(rec))[:5],
                                sorted(set(rec) - want)[:5]))
        print("check: %d patch records verified" % n)
    for f in failures:
        print("FAIL: " + f)
    if failures:
        print("check: %d failures; see %s for how to regenerate the records"
              % (len(failures), VENDORED_MD))
        return 1
    print("check: ok")
    return 0


# ---------------------------------------------------------------- move

class Layout:
    """The file sets before and after one move."""

    def __init__(self, root, rows, step):
        self.step = step
        self.map = {}
        pre = set()
        dests = {}
        for r in rows:
            if r.op == "mv":
                dests[r.destination] = r
        for p in tracked(root):
            r = dests.get(p)
            if r is not None and r.move == step:
                pre.add(r.source)
            else:
                pre.add(p)
        for r in rows:
            if r.op == "mv" and r.move == step:
                self.map[r.source] = r.destination
        self.pre = pre
        self.post = {self.map.get(p, p) for p in pre}
        self.pre_dirs = set()
        for p in pre:
            d = posixpath.dirname(p)
            while d:
                self.pre_dirs.add(d)
                d = posixpath.dirname(d)

    def file(self, p):
        return self.map.get(p, p)

    def roots(self, d):
        """Directories that take the place of d (paths below d kept)."""
        out = set()
        prefix = d + "/"
        for p in self.pre:
            # A build file is no reason to keep a directory as a root.
            if not p.startswith(prefix) or p in BUILD_FILES:
                continue
            rel = p[len(prefix):]
            new = self.file(p)
            if new.endswith("/" + rel):
                out.add(new[:-len(rel) - 1])
            else:
                out.add(None)
        return out


_TOP = r"(?:Version\.txt|README_HiGHS\.md|THIRD_PARTY_NOTICES\.md)(?![\w-]|\.\w)"
_DIRS = r"(?:highs|check|extern|examples|app|beers/mip)"
_REST = r"(?:/[\w.+-]+)*/?(?:\{[\w.,+-]+\})?"
# A path from the top of the tree: after ${PROJECT_SOURCE_DIR}/ a bare
# directory name counts, elsewhere the name needs a slash after it.
ROOT_TOKEN = re.compile(
    r"(?:(?<=\$\{PROJECT_SOURCE_DIR\}/)|(?<=\$\{CMAKE_SOURCE_DIR\}/))"
    r"(?P<path>" + _DIRS + _REST + r"(?![\w+-]|\.\w)|" + _TOP + ")"
    r"|(?<![\w./${}@-])(?P<path2>" + _DIRS
    + r"/(?:[\w.+-]+(?:/[\w.+-]+)*/?)?(?:\{[\w.,+-]+\})?(?![\w+-]|\.\w)|"
    + _TOP + ")")
REL_TOKEN = re.compile(r"(?<![\w./${}@\\-])(?P<path>(?:\.\./)+[\w.+/-]*)")
SOURCE_ENTRY = re.compile(r"^(?P<ind>\s+)(?P<path>[\w.+-]+(?:/[\w.+-]+)*"
                          r"\.(?:cpp|cc|c|h|hh|hpp))(?P<tail>\)?)\s*$")
BRACE = re.compile(r"^(?P<pre>.*)\{(?P<alts>[\w.,+-]+)\}$")


def map_root_token(lay, tok):
    """New text for a root-relative path token; None = leave; [] = ambiguous."""
    trail = ""
    while tok and tok[-1] in ".":
        trail = tok[-1] + trail
        tok = tok[:-1]
    m = BRACE.match(tok)
    if m:
        pre = m.group("pre")
        alts = m.group("alts").split(",")
        full = [pre + a for a in alts]
        if not all(f in lay.pre for f in full):
            return None
        news = [lay.file(f) for f in full]
        if news == full:
            return None
        heads = {n[:len(n) - len(a)] for n, a in zip(news, alts)
                 if n.endswith(a)}
        if len(heads) != 1 or any(not n.endswith(a) for n, a in zip(news, alts)):
            return []
        return heads.pop() + "{" + m.group("alts") + "}" + trail
    slash = tok.endswith("/")
    p = tok.rstrip("/")
    if not slash and p in lay.pre:
        new = lay.file(p)
        return None if new == p else new + trail
    if p in lay.pre_dirs:
        roots = lay.roots(p)
        if roots == {p}:
            return None
        if len(roots) != 1 or None in roots:
            return []
        return roots.pop() + ("/" if slash else "") + trail
    return None


def rel_resolve(base, tok):
    return posixpath.normpath(posixpath.join(base, tok))


def map_path(lay, p):
    """New repository path for a file or directory path; None = unchanged."""
    if p in lay.pre:
        new = lay.file(p)
        return None if new == p else new
    if p in lay.pre_dirs:
        roots = lay.roots(p)
        if roots == {p}:
            return None
        if len(roots) != 1 or None in roots:
            return []
        return roots.pop()
    return None


def lib_dir(rows, lay, after):
    p = lay.file(LIB_CMAKE) if after else LIB_CMAKE
    for r in rows:
        if r.source == LIB_CMAKE:
            if not after and STEPS.index(lay.step) > STEPS.index(r.move):
                p = r.destination
            elif after and STEPS.index(lay.step) >= STEPS.index(r.move):
                p = r.destination
    return posixpath.dirname(p)


def rewrite_text(lay, rows, path_pre, path_post, text, notes, docs):
    """Path rewrite of one build, script or Markdown file."""
    is_cmake = path_pre.endswith((".cmake", "CMakeLists.txt"))
    rel_base_pre = rel_base_post = None
    if is_cmake:
        rel_base_pre = posixpath.dirname(path_pre)
        rel_base_post = posixpath.dirname(path_post)
        if path_pre in (SOURCES_CMAKE, LIB_CMAKE) or path_post == \
                lay.file(LIB_CMAKE) and path_pre == LIB_CMAKE:
            rel_base_pre = lib_dir(rows, lay, False)
            rel_base_post = lib_dir(rows, lay, True)
    out_lines = []
    for line in text.splitlines(True):
        # A list line that names one directory the move splits: one line per
        # new directory.
        m = re.match(r"^(\s*(?:\$<BUILD_INTERFACE:)?\$\{PROJECT_SOURCE_DIR\}/)"
                     r"([\w./-]+?)(>?\)?\s*)$", line)
        if is_cmake and m and m.group(2) in lay.pre_dirs:
            roots = lay.roots(m.group(2))
            others = [r for r in roots if r != m.group(2)]
            if len(roots) > 1 and None not in roots and not all(
                    "${PROJECT_SOURCE_DIR}/" + r + (m.group(3).strip() or "\n")
                    in text for r in others):
                order = sorted(roots, key=lambda r: (not r.startswith(VENDOR),
                                                     r.startswith("highs"), r))
                tail = m.group(3)
                lines = [m.group(1) + r + tail.rstrip(")\n").rstrip() + "\n"
                         for r in order]
                if tail.strip().endswith(")"):
                    lines[-1] = m.group(1) + order[-1] + tail
                out_lines.extend(lines)
                continue

        def root_sub(mm):
            tok = mm.group("path") or mm.group("path2")
            new = map_root_token(lay, tok)
            if new is None:
                return mm.group(0)
            if new == []:
                notes.append("%s: left %s (split between directories)"
                             % (path_post, tok))
                return mm.group(0)
            return new
        line = ROOT_TOKEN.sub(root_sub, line)
        if is_cmake:
            def rel_sub(mm):
                tok = mm.group("path")
                slash = tok.endswith("/")
                p = rel_resolve(rel_base_pre, tok.rstrip("/"))
                new = map_path(lay, p)
                if new is None:
                    new = p
                if new == []:
                    notes.append("%s: left %s (split between directories)"
                                 % (path_post, tok))
                    return tok
                if rel_resolve(rel_base_post, tok.rstrip("/")) == new:
                    return tok
                if path_pre == SOURCES_CMAKE or rel_base_pre == \
                        lib_dir(rows, lay, False):
                    txt = "../" + new
                else:
                    txt = posixpath.relpath(new, rel_base_post)
                return txt + ("/" if slash else "")
            line = REL_TOKEN.sub(rel_sub, line)
            if path_pre == SOURCES_CMAKE or (rel_base_pre == lib_dir(
                    rows, lay, False) and path_pre == LIB_CMAKE):
                se = SOURCE_ENTRY.match(line)
                if se:
                    p = rel_resolve(rel_base_pre, se.group("path"))
                    if p in lay.pre:
                        new = lay.file(p)
                        if rel_resolve(rel_base_post, se.group("path")) != new:
                            line = se.group("ind") + "../" + new + \
                                se.group("tail") + "\n"
        out_lines.append(line)
    return "".join(out_lines)


def rewrite_candidates(lay, docs):
    out = []
    for p in sorted(lay.pre):
        post = lay.file(p)
        if p in REWRITE_SKIP or post in REWRITE_SKIP:
            continue
        if post.startswith(PATCH_DIR + "/"):
            continue
        name = posixpath.basename(post)
        if docs:
            if not post.endswith(".md"):
                continue
            # Upstream's own documents keep upstream's paths.
            if post.startswith(VENDOR + "/") or p in TOP_FILES:
                continue
        else:
            if not (name in BUILD_NAMES or post.endswith(BUILD_SUFFIXES)):
                continue
        out.append((p, post))
    return out


def cmd_move(root, args):
    step = args.step
    rows = read_manifest(root)
    done = applied_steps(root, rows)
    idx = STEPS.index(step)
    for s in STEPS[:idx]:
        if s not in done:
            raise SplitError("move %s needs move %s first" % (step, s))
    if args.docs and step not in done:
        raise SplitError("--docs follows the move; run move --step %s first"
                         % step)
    if not args.docs and step in done:
        print("move %s: already applied" % step)
        return 0
    lay = Layout(root, rows, step)
    changes = []
    notes = []
    moves = []
    copies = []
    if not args.docs:
        for r in rows:
            if r.move != step:
                continue
            cur = current_path(root, r)
            if r.op == "cp":
                if not os.path.exists(os.path.join(root, r.destination)):
                    copies.append(r)
            elif cur == r.source:
                moves.append(r)
        changes += ["git mv %s %s" % (r.source, r.destination) for r in moves]
        changes += ["copy %s %s" % (r.source, r.destination) for r in copies]
    edits = {}

    def current(post):
        if post in edits:
            return edits[post]
        pre = [p for p in lay.pre if lay.file(p) == post]
        src = post if os.path.exists(os.path.join(root, post)) else pre[0]
        return read_bytes(root, src).decode("latin-1")

    for pre, post in rewrite_candidates(lay, args.docs):
        old = current(post)
        new = rewrite_text(lay, rows, pre, post, old, notes, args.docs)
        if new != old:
            edits[post] = new
    for post, old_s, new_s, count in (DOC_EDITS if args.docs
                                      else BUILD_EDITS).get(step, []):
        text = current(post)
        n = text.count(old_s)
        if n == count:
            edits[post] = text.replace(old_s, new_s)
        elif n == 0 and text.count(new_s) >= 1:
            pass
        else:
            raise SplitError("%s: expected %d occurrence(s) of %r, found %d"
                             % (post, count, old_s[:60], n))
    if not args.docs:
        for p in sorted(lay.pre):
            post = lay.file(p)
            if not post.endswith(CXX_SUFFIXES):
                continue
            if not post.startswith(("beers/", VENDOR + "/")) \
                    and not p.startswith(UPSTREAM_DIRS):
                continue
            text = current(post)
            new = text
            for old_s, new_s in INCLUDE_EDITS.get(step, []):
                new = new.replace(old_s, new_s)
            if new != text:
                edits[post] = new
    # Edits that end where they began are not changes.
    real = {}
    for post, text in edits.items():
        pre = [p for p in lay.pre if lay.file(p) == post]
        src = post if os.path.exists(os.path.join(root, post)) else pre[0]
        if read_bytes(root, src).decode("latin-1") != text:
            real[post] = text
    changes += ["edit %s" % p for p in sorted(real)]
    for n in sorted(set(notes)):
        print("note: " + n)
    if not changes:
        print("move %s%s: nothing to do" % (step, " --docs" if args.docs else ""))
        return 0
    for c in changes if len(changes) < 60 else changes[:20] + [
            "... %d more" % (len(changes) - 20)]:
        print(("would " if args.check else "") + c)
    if args.check:
        return 1
    for r in moves:
        os.makedirs(os.path.dirname(os.path.join(root, r.destination)),
                    exist_ok=True)
        run_git(root, "mv", r.source, r.destination)
    for r in moves:
        d = os.path.dirname(r.source)
        while d and os.path.isdir(os.path.join(root, d)) and \
                not os.listdir(os.path.join(root, d)):
            os.rmdir(os.path.join(root, d))
            d = os.path.dirname(d)
    for r in copies:
        os.makedirs(os.path.dirname(os.path.join(root, r.destination)),
                    exist_ok=True)
        shutil.copyfile(os.path.join(root, r.source),
                        os.path.join(root, r.destination))
        run_git(root, "add", r.destination)
    for post, text in sorted(real.items()):
        write_bytes(root, post, text.encode("latin-1"))
        run_git(root, "add", post)
    if not args.docs:
        # The move edits vendored build files; their records follow.
        rec = argparse.Namespace(check=False, upstream=None)
        written = []
        cmd_records(root, rec, written)
        for p in written:
            run_git(root, "add", "--all", "--", p)
    print("move %s%s: %d moves, %d copies, %d edits" % (
        step, " --docs" if args.docs else "", len(moves), len(copies),
        len(real)))
    return 0


# ---------------------------------------------------------------- main

# ---------------------------------------------------------------- names

RENAME_MAP = "beers/tools/rename-map.tsv"
# Never rewritten by the names command: the vendored block keeps upstream's
# names, the changelog records what was, the map names the old names on
# purpose, and the manifest's source column records where a file came from.
NAMES_SKIP_PREFIX = (VENDOR + "/",)
NAMES_SKIP = {"CHANGELOG.md", RENAME_MAP, MANIFEST}
NAMES_CODE_EXT = (".c", ".cc", ".cpp", ".h", ".hh", ".hpp", ".py")
NAMES_TEXT_EXT = NAMES_CODE_EXT + (
    ".md", ".txt", ".cmake", ".sh", ".yml", ".yaml", ".in", ".html", ".tsv",
    ".json", ".cfg", ".toml")
NAMES_TEXT_NAMES = {"CMakeLists.txt", ".gitignore"}


def read_rename_map(root):
    """Rows (kind, old, new, flags) of beers/tools/rename-map.tsv.

    kind file:  old and new are paths in one directory; the file moves
                (git mv) and every mention of its base name follows,
                inside strings too (include lines are strings).
    kind token: an identifier; replaced on word boundaries.  In C, C++ and
                Python files only outside string and character literals,
                unless flags holds "strings".  A row with a "scope=DIR/"
                flag applies only below DIR/, one with "outside=DIR/" only
                outside it.
    Rows apply in file order; file rows run before token rows.
    """
    path = os.path.join(root, RENAME_MAP)
    rows = []
    with open(path, encoding="utf-8") as f:
        for n, line in enumerate(f, 1):
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 3 or cols[0] not in ("file", "token"):
                raise SplitError("%s:%d: bad row" % (RENAME_MAP, n))
            flags = set(cols[3].split(",")) if len(cols) > 3 and cols[3] else set()
            rows.append((cols[0], cols[1], cols[2], flags))
    for kind, old, new, _ in rows:
        if kind == "file":
            if posixpath.dirname(old) != posixpath.dirname(new):
                raise SplitError("file row leaves its directory: %s" % old)
            for p in (old, new):
                if p.startswith(NAMES_SKIP_PREFIX):
                    raise SplitError("file row inside %s: %s" % (VENDOR, p))
        elif not re.match(r"^[A-Za-z_][A-Za-z0-9_]*$", old):
            raise SplitError("token row is not an identifier: %s" % old)
    return rows


def names_targets(root):
    out = []
    for p in tracked(root):
        if p in NAMES_SKIP or p.startswith(NAMES_SKIP_PREFIX):
            continue
        if posixpath.basename(p) in NAMES_TEXT_NAMES or p.endswith(NAMES_TEXT_EXT):
            out.append(p)
    return out


def literal_spans(text, python):
    """Spans (start, end) of string and character literals."""
    spans = []
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if python and c == "#":
            j = text.find("\n", i)
            i = n if j < 0 else j
            continue
        if not python and text.startswith("//", i):
            j = text.find("\n", i)
            i = n if j < 0 else j
            continue
        if not python and text.startswith("/*", i):
            j = text.find("*/", i + 2)
            i = n if j < 0 else j + 2
            continue
        if not python and c == "R" and text.startswith('R"', i) and (
                i == 0 or not (text[i - 1].isalnum() or text[i - 1] == "_")):
            m = re.match(r'R"([^(\s]{0,16})\(', text[i:])
            if m:
                close = ")" + m.group(1) + '"'
                j = text.find(close, i + m.end())
                j = n if j < 0 else j + len(close)
                spans.append((i, j))
                i = j
                continue
        if c in "\"'":
            if not python and c == "'" and i > 0 and text[i - 1].isalnum():
                i += 1  # digit separator
                continue
            q = c
            if python and text.startswith(q * 3, i):
                q = q * 3
            j = i + len(q)
            while j < n:
                if text[j] == "\\":
                    j += 2
                    continue
                if text.startswith(q, j):
                    j += len(q)
                    break
                if len(q) == 1 and text[j] == "\n":
                    break
                j += 1
            spans.append((i, j))
            i = j
            continue
        i += 1
    return spans


def replace_outside(text, pattern, repl, spans):
    out = []
    last = 0
    k = 0
    for m in pattern.finditer(text):
        s = m.start()
        while k < len(spans) and spans[k][1] <= s:
            k += 1
        if k < len(spans) and spans[k][0] <= s < spans[k][1]:
            continue
        out.append(text[last:s])
        out.append(repl)
        last = m.end()
    out.append(text[last:])
    return "".join(out)


def in_scope(path, flags):
    for f in flags:
        if f.startswith("scope=") and not path.startswith(f[6:]):
            return False
        if f.startswith("outside=") and path.startswith(f[8:]):
            return False
    return True


def rename_text(path, text, rows):
    code = path.endswith(NAMES_CODE_EXT)
    python = path.endswith(".py")
    for kind, old, new, flags in rows:
        if not in_scope(path, flags):
            continue
        if kind == "file":
            a, b = posixpath.basename(old), posixpath.basename(new)
            pat = re.compile(r"(?<![A-Za-z0-9_.])" + re.escape(a) +
                             r"(?![A-Za-z0-9_])")
            text = replace_outside(text, pat, b, [])
            continue
        # A token followed by a source suffix (or a brace list of them) is
        # a file name: file rows rename files.
        pat = re.compile(r"(?<![A-Za-z0-9_])" + re.escape(old) +
                         r"(?![A-Za-z0-9_])(?!\.(?:h|hh|hpp|c|cc|cpp)\b|\.\{)")
        if not pat.search(text):
            continue
        spans = []
        if code and "strings" not in flags:
            spans = literal_spans(text, python)
        text = replace_outside(text, pat, new, spans)
    return text


def cmd_names(root, args):
    rows = read_rename_map(root)
    files = [r for r in rows if r[0] == "file"]
    have = set(tracked(root))
    moves = []
    for _, old, new, _ in files:
        if old in have and new in have:
            raise SplitError("both %s and %s exist" % (old, new))
        if old in have:
            moves.append((old, new))
        elif new not in have:
            raise SplitError("neither %s nor %s exists" % (old, new))
    targets = names_targets(root)
    changed = []
    for p in targets:
        data = read_bytes(root, p)
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError:
            continue
        post = p
        for old, new in moves:
            if p == old:
                post = new
        new_text = rename_text(post, text, rows)
        if new_text != text:
            changed.append((p, new_text))
    for old, new in moves:
        print("move %s -> %s" % (old, new))
    for p, _ in changed:
        print("rewrite %s" % p)
    if args.check:
        return 1 if (moves or changed) else 0
    for old, new in moves:
        run_git(root, "mv", old, new)
    for p, new_text in changed:
        for old, new in moves:
            if p == old:
                p = new
        write_bytes(root, p, new_text.encode("utf-8"))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=("manifest", "records", "move", "names",
                                        "check"))
    ap.add_argument("--root", help="work tree (default: the one holding this "
                    "script)")
    ap.add_argument("--check", action="store_true",
                    help="write nothing; exit 1 when something would change")
    ap.add_argument("--step", choices=STEPS, help="the move to carry out")
    ap.add_argument("--docs", action="store_true",
                    help="move: only the Markdown path rewrite")
    ap.add_argument("--upstream", help="unpacked HiGHS v1.15.1 tree used "
                    "instead of the git tag")
    ap.add_argument("--require-base", action="store_true",
                    help="check: exit 77 (skipped) when no v1.15.1 files are "
                    "available instead of leaving the patch records out")
    args = ap.parse_args(argv)
    root = args.root or os.path.dirname(os.path.dirname(os.path.dirname(
        os.path.abspath(__file__))))
    if args.command == "move" and not args.step:
        ap.error("move needs --step")
    try:
        run_git(root, "rev-parse", "--git-dir")
    except (SplitError, OSError):
        print("not a git work tree: %s" % root)
        return 77
    try:
        if args.command == "manifest":
            return cmd_manifest(root, args)
        if args.command == "records":
            return cmd_records(root, args)
        if args.command == "move":
            return cmd_move(root, args)
        if args.command == "names":
            return cmd_names(root, args)
        return cmd_check(root, args)
    except SplitError as e:
        print("error: %s" % e)
        return 2


if __name__ == "__main__":
    sys.exit(main())
