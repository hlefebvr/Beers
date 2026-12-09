#!/usr/bin/env python3
"""
CTest helper: outside third_party/highs/highs/simplex/, the Highs object reaches its simplex
only through the simplex interface (BeersSimplexSolver,
beers/docs/simplex_interface.md). The built-in simplex instance
`ekk_instance_` may be named only in these constructs:

  - beers/forked/Highs.h: the member declaration `HEkk ekk_instance_;`
  - beers/forked/lp_data/Highs.cpp: the built-in's construction
    `new HighsSimplex(ekk_instance_)`, and that of its failing placeholder
    for an unregistered engine, `new BeersSimplexUnregistered(ekk_instance_)`
    (a subclass of the built-in in HighsSimplex.{h,cpp})
  - beers/forked/lp_data/HighsSimplex.{h,cpp}: the built-in itself (any use)
  - third_party/highs/highs/lp_data/HighsLpSolverObject.h: the field `HEkk& ekk_instance_;`
    and its binding `ekk_instance_(ekk_instance)`
  - the object's constructions `HighsLpSolverObject name(..., ekk_instance_,
    ...)` with ekk_instance_ as a whole argument: two in Highs.cpp, one in
    HighsInterface.cpp (solveLpSimplex in third_party/highs/highs/simplex/HApp.h reads the
    instance from that field).

Comments and string or character literals are ignored. Any other occurrence
fails, and so does a missing allowed construct. --self-test first checks
that the check fails on mutated copies of the real sources.

Exit 0 on success, 1 otherwise.
"""

import argparse
import os
import re
import sys

DIRS = ("beers", "third_party/highs")
EXT = (".h", ".hh", ".hpp", ".cpp", ".cc", ".cxx", ".c")
NAME = "ekk_instance_"
BUILTIN = {"beers/forked/lp_data/HighsSimplex.h", "beers/forked/lp_data/HighsSimplex.cpp"}
# (file, construct) -> exact count
EXPECTED = {
    ("beers/forked/Highs.h", "member"): 1,
    ("beers/forked/lp_data/Highs.cpp", "construction"): 2,
    ("third_party/highs/highs/lp_data/HighsLpSolverObject.h", "field"): 1,
    ("third_party/highs/highs/lp_data/HighsLpSolverObject.h", "binding"): 1,
    ("beers/forked/lp_data/Highs.cpp", "solver-object"): 2,
    ("beers/forked/lp_data/HighsInterface.cpp", "solver-object"): 1,
}


def strip(text):
    """text with comments and string / character literals blanked (newlines
    kept, so offsets and line numbers stay)."""
    out = []
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if text.startswith("//", i):
            j = text.find("\n", i)
            j = n if j < 0 else j
            out.append(" " * (j - i))
            i = j
        elif text.startswith("/*", i):
            j = text.find("*/", i + 2)
            j = n if j < 0 else j + 2
            out.append("".join(ch if ch == "\n" else " " for ch in text[i:j]))
            i = j
        elif c == 'R' and text.startswith('R"', i) and (i == 0 or not (text[i - 1].isalnum() or text[i - 1] == "_")):
            m = re.match(r'R"([^(\s]*)\(', text[i:])
            if not m:
                out.append(c); i += 1; continue
            end = ")" + m.group(1) + '"'
            j = text.find(end, i + m.end())
            j = n if j < 0 else j + len(end)
            out.append("".join(ch if ch == "\n" else " " for ch in text[i:j]))
            i = j
        elif c in "\"'":
            j = i + 1
            while j < n and text[j] != c and text[j] != "\n":
                j += 2 if text[j] == "\\" else 1
            j = min(j + 1, n)
            out.append(" " * (j - i))
            i = j
        else:
            out.append(c)
            i += 1
    return "".join(out)


def solver_object_args(code):
    """Offsets of NAME used as a whole top-level argument of a
    `HighsLpSolverObject <var>(...)` construction."""
    found = set()
    for m in re.finditer(r"\bHighsLpSolverObject\s+\w+\s*\(", code):
        depth, j, start = 1, m.end(), m.end()
        args = []
        while j < len(code) and depth:
            ch = code[j]
            if ch in "([{":
                depth += 1
            elif ch in ")]}":
                depth -= 1
            if (ch == "," and depth == 1) or depth == 0:
                args.append((start, j))
                start = j + 1
            j += 1
        for a, b in args:
            if code[a:b].strip() == NAME:
                found.add(a + code[a:b].index(NAME))
    return found


def classify(rel, code, offset):
    line_start = code.rfind("\n", 0, offset) + 1
    line_end = code.find("\n", offset)
    line = code[line_start:line_end if line_end >= 0 else len(code)]
    if rel == "beers/forked/Highs.h" and re.fullmatch(r"\s*HEkk\s+ekk_instance_\s*;\s*", line):
        return "member"
    if rel == "beers/forked/lp_data/Highs.cpp" and re.search(r"\bnew\s+(HighsSimplex|BeersSimplexUnregistered)\s*\(\s*ekk_instance_\s*\)", line):
        return "construction"
    if rel == "third_party/highs/highs/lp_data/HighsLpSolverObject.h":
        if re.fullmatch(r"\s*HEkk\s*&\s*ekk_instance_\s*;\s*", line):
            return "field"
        if re.fullmatch(r"\s*ekk_instance_\s*\(\s*ekk_instance\s*\)\s*,?\s*", line):
            return "binding"
    return None


def check(files):
    """files: {relative path: text}. Returns a list of error lines."""
    errors, counts = [], {}
    for rel, text in sorted(files.items()):
        if rel in BUILTIN:
            continue
        code = strip(text)
        args = solver_object_args(code)
        for m in re.finditer(r"\b" + NAME + r"\b", code):
            kind = "solver-object" if m.start() in args else classify(rel, code, m.start())
            if kind and (rel, kind) in EXPECTED:
                counts[(rel, kind)] = counts.get((rel, kind), 0) + 1
                continue
            ln = code.count("\n", 0, m.start()) + 1
            errors.append(f"{rel}:{ln}: {NAME} outside the simplex interface: "
                          f"{text.splitlines()[ln - 1].strip()}")
    for key, want in sorted(EXPECTED.items()):
        got = counts.get(key, 0)
        if got != want:
            errors.append(f"{key[0]}: {got} allowed {key[1]} uses of {NAME}, expected {want}")
    for rel in sorted(BUILTIN):
        if rel not in files:
            errors.append(f"{rel}: the built-in is missing")
    return errors


def load(root):
    files = {}
    for d in DIRS:
        for base, dirs, names in os.walk(os.path.join(root, d)):
            rel_base = os.path.relpath(base, root).replace(os.sep, "/")
            if rel_base == "third_party/highs/highs/simplex" or rel_base.startswith("third_party/highs/highs/simplex/"):
                dirs[:] = []
                continue
            for f in names:
                if f.endswith(EXT):
                    with open(os.path.join(base, f), errors="replace") as fh:
                        files[rel_base + "/" + f] = fh.read()
    return files


def self_test(files):
    """Each mutation of the real sources must make the check fail."""
    cpp = "beers/forked/lp_data/Highs.cpp"
    text = files[cpp]
    m = re.search(r"(\bHighsLpSolverObject\s+\w+\s*\([^;]*?)\bekk_instance_\s*,", text)
    removed = text[:m.start(1)] + m.group(1) + text[m.end():] if m else None
    mutations = {
        "an allowed construction replaced by a direct use":
            {cpp: (removed or text) + "\nvoid f() { ekk_instance_.clear(); }\n"},
        "a direct use after a string literal holding //":
            {cpp: text + '\nconst char* s = "//"; void g() { ekk_instance_.clear(); }\n'},
        "a direct use in a .hh file":
            {"highs/lp_data/Extra.hh": "inline void h(HEkk& ekk_instance_) {}\n"},
        "a missing member declaration":
            {"beers/forked/Highs.h": files["beers/forked/Highs.h"].replace("HEkk ekk_instance_;", "HEkk ekk_;")},
    }
    ok = m is not None
    if not ok:
        print("self-test: no solver-object construction found to remove")
    for what, change in mutations.items():
        mutated = dict(files)
        mutated.update(change)
        if not check(mutated):
            ok = False
            print(f"self-test: the check passed with {what}")
    print("self-test: " + ("ok (%d mutations fail)" % len(mutations) if ok else "FAILED"))
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    files = load(a.root)
    ok = self_test(files) if a.self_test else True
    errors = check(files)
    for e in errors:
        print(e)
    print("simplex access check: " + ("FAILED" if errors else "ok"))
    return 0 if ok and not errors else 1


if __name__ == "__main__":
    sys.exit(main())
