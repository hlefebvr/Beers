#!/usr/bin/env python3
"""Rename a pre-Beers tree of this fork to the Beers layout.

What it is for: the bilevel solver of this HiGHS fork is called Beers.  This
script turns a tree in the old layout (fork code inside highs/, binary
highs-bilevel, namespace highs::bilevel, HBS_ environment knobs) into the
Beers layout (fork code under beers/, binary beers, namespace beers, BEERS_
knobs).  The default branch went through it once; every open branch that was
based on the old layout runs it too, commits the result and then merges the
renamed default branch, so the merge conflicts only where the branch really
differs.  Delete this script once the open branches have been migrated.
Bazel/Meson handling below is for those old branches; the current tree uses CMake only.

It works from rules, not from a file list:
  * a file is fork-added when it does not exist in the upstream tag v1.15.1;
  * fork-added files move under beers/ by directory rules (MOVE RULES below);
    a fork-added file no rule covers is an error;
  * text files are rewritten by token rules (paths, includes, namespaces,
    environment prefix, test and target names, CMake/meson/bazel lists,
    relative Markdown links).
Lines between "rename-to-beers: off" and "rename-to-beers: on", and lines that
carry "rename-to-beers: keep", are never rewritten.

Usage (from anywhere inside the work tree, or with --repo):
  rename-to-beers.py            moves (git mv) + rewrites, stages the result
  rename-to-beers.py --phase moves      only the moves
  rename-to-beers.py --phase content    only the rewrites
  rename-to-beers.py --check    print what would change, write nothing;
                                exit 1 when something would change
Idempotent: a second run changes nothing and exits 0.  Nothing is written
when any check fails (exit 2).  The tree must contain the feature-control
registry (beers/core/feature_controls.cpp, or its old path), because the
retired environment names are read from it; merge the options branch first.
"""

import argparse
import os
import posixpath
import re
import subprocess
import sys
from collections import defaultdict

UPSTREAM_TAG = "v1.15.1"
UPSTREAM_SHA = "04024d701f79feb8e2f18bc3df0dffc04ef05088"
SELF = "beers/tools/rename-to-beers.py"

META_FILES = {"AGENTS.md", "CLAUDE.md", "README_HiGHS.md", "UPSTREAM_DIFF.md"}
META_DIRS = (".agents/", ".claude/", ".github/")

TEXT_EXT = {".cpp", ".cc", ".c", ".h", ".hh", ".hpp", ".md", ".py", ".sh",
            ".txt", ".cmake", ".yml", ".yaml", ".html", ".bazel", ".build",
            ".toml", ".in", ".json", ".cfg"}
TEXT_NAMES = {"CMakeLists.txt", "BUILD.bazel", "meson.build", "WORKSPACE",
              "MODULE.bazel", ".gitignore"}
CXX_EXT = {".cpp", ".cc", ".c", ".h", ".hh", ".hpp"}

# Build files whose bare paths are relative to highs/.
HIGHS_RELATIVE_BUILD = {"cmake/sources.cmake", "highs/meson.build",
                        "highs/CMakeLists.txt"}


class RenameError(Exception):
    pass


def git(repo, *args, check=True):
    r = subprocess.run(["git", "-C", repo] + list(args), stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE)
    if check and r.returncode != 0:
        raise RenameError("git %s failed: %s" % (" ".join(args),
                                                 r.stderr.decode().strip()))
    return r.stdout.decode("utf-8", "surrogateescape")


def ext_of(path):
    return os.path.splitext(path)[1]


def is_text(path):
    return posixpath.basename(path) in TEXT_NAMES or ext_of(path) in TEXT_EXT


def is_cmake(path):
    return posixpath.basename(path) == "CMakeLists.txt" or path.endswith(".cmake")


def ancestors(path):
    out = []
    d = posixpath.dirname(path)
    while d:
        out.append(d)
        d = posixpath.dirname(d)
    return out


def norm(path):
    p = posixpath.normpath(path)
    return "" if p == "." else p


# --------------------------------------------------------------------------
# Upstream knowledge
# --------------------------------------------------------------------------
class Upstream:
    def __init__(self, repo):
        sha = git(repo, "rev-parse", "-q", "--verify", UPSTREAM_TAG + "^{commit}",
                  check=False).strip()
        if sha != UPSTREAM_SHA:
            raise RenameError(
                "tag %s must exist and point at %s (found %r); fetch it with "
                "'git fetch https://github.com/ERGO-Code/HiGHS.git tag %s'"
                % (UPSTREAM_TAG, UPSTREAM_SHA, sha, UPSTREAM_TAG))
        self.blobs = {}
        for line in git(repo, "ls-tree", "-r", UPSTREAM_TAG).splitlines():
            meta, path = line.split("\t", 1)
            self.blobs[path] = meta.split()[2]
        self.files = set(self.blobs)
        self.dirs = set()
        for f in self.files:
            self.dirs.update(ancestors(f))
        out = git(repo, "grep", "-ohE", r"\bHIGHS_[A-Z0-9_]+", UPSTREAM_TAG,
                  check=False)
        self.highs_tokens = {t.split(":", 1)[-1] for t in out.split()}
        # include directories of libhighs at the tag (highs-relative roots)
        src = git(repo, "show", UPSTREAM_TAG + ":cmake/sources.cmake")
        self.include_roots = ["highs"] + sorted(set(
            re.findall(r"\$\{PROJECT_SOURCE_DIR\}/(highs/[^>\s]*)>", src)))

    def has(self, path):
        return path in self.files or path in self.dirs


# --------------------------------------------------------------------------
# MOVE RULES
# --------------------------------------------------------------------------
def beers_basename(name):
    return "Beers" + name[3:] if name.startswith("Hbs") else name


def forward(path, up, strict=False):
    """Old path -> new path.  strict: raise on a fork-added path no rule covers."""
    def unknown():
        if strict:
            raise RenameError("fork-added path without a move rule: " + path)
        return path

    if path == SELF or path.startswith("beers/") or path == "beers":
        return path
    if up.has(path):
        return path
    if path in META_FILES or path.startswith(META_DIRS):
        return path
    parts = path.split("/")
    if parts[0] == "highs":
        if len(parts) == 1:
            return unknown()
        if parts[1] == "bilevel":
            return "/".join(["beers"] + parts[2:])
        if parts[1] == "lp_iface":
            if len(parts) > 2 and parts[2] == "pin":
                return "/".join(["beers", "lp"] + parts[3:])
            return "/".join(["beers", "lp_iface"] + parts[2:])
        if len(parts) >= 3 and up.has("highs/" + parts[1]):
            return "/".join(["beers"] + parts[1:-1] + [beers_basename(parts[-1])])
        return unknown()
    if parts[0] == "check":
        if len(parts) >= 2 and parts[1] == "bilevel":
            return "/".join(["beers", "check"] + parts[2:])
        if len(parts) >= 2 and parts[1] == "instances":
            # Fixtures of patched upstream tests stay beside upstream's own.
            return path
        if len(parts) == 2:
            return "beers/check/" + parts[1]
        return unknown()
    if parts[0] == "app" and len(parts) == 2:
        if parts[1] == "RunHighsBilevel.cpp":
            return "beers/app/RunBeers.cpp"
        return "beers/app/" + parts[1]
    if parts[0] == "examples" and len(parts) == 2:
        return "beers/examples/" + parts[1]
    if parts[0] == "cmake" and len(parts) >= 2:
        return "beers/" + path
    return unknown()


def origins(new, up, tree):
    """Candidate old locations of a file that is now at `new`."""
    if not new.startswith("beers/") or new == SELF:
        return [new]
    r = new[len("beers/"):]
    cands = ["highs/bilevel/" + r, "highs/" + r]
    d, b = posixpath.split(r)
    if b.startswith("Beers"):
        cands.append(posixpath.join("highs", d, "Hbs" + b[5:]))
    if r.startswith("lp/"):
        cands.append("highs/lp_iface/pin/" + r[3:])
    if r.startswith("check/"):
        cands += ["check/bilevel/" + r[6:], "check/" + r[6:]]
    if r == "app/RunBeers.cpp":
        cands.append("app/RunHighsBilevel.cpp")
    for top in ("app/", "examples/", "cmake/"):
        if r.startswith(top):
            cands.append(r)
    out = []
    for c in cands:
        if c not in out and c not in tree.files and forward(c, up) == new:
            out.append(c)
    return out or [new]


# --------------------------------------------------------------------------
# Virtual tree
# --------------------------------------------------------------------------
class Tree:
    def __init__(self, files):
        self.files = set(files)
        self.dirs = set()
        for f in self.files:
            self.dirs.update(ancestors(f))

    def exists(self, p):
        return p in self.files or p in self.dirs


# --------------------------------------------------------------------------
# Rewriter
# --------------------------------------------------------------------------
PATHCH = r"A-Za-z0-9_.+\-/"
# Left boundary of a name; a CMake -D prefix ("-DHBS_PAD") counts as one.
LB = r"(?:(?<=-D)|(?<![A-Za-z0-9]))"
LB_ = r"(?:(?<=-D)|(?<![A-Za-z0-9_]))"
KEEP_LINE = "rename-to-beers: keep"
OFF = "rename-to-beers: off"
ON = "rename-to-beers: on"


def protected_lines(lines):
    out = []
    off = False
    for ln in lines:
        if OFF in ln:
            off = True
        prot = off or KEEP_LINE in ln
        if ON in ln:
            off = False
        out.append(prot)
    return out


def match_brace(text, i):
    """Index of the '}' matching the '{' at text[i] (C++ comments, string and
    character literals skipped), or None."""
    depth = 0
    n = len(text)
    while i < n:
        ch = text[i]
        if text.startswith("//", i):
            j = text.find("\n", i)
            i = n if j < 0 else j
            continue
        if text.startswith("/*", i):
            j = text.find("*/", i + 2)
            i = n if j < 0 else j + 2
            continue
        if ch in "\"'":
            if ch == "'" and i > 0 and (text[i - 1].isalnum()):
                i += 1          # digit separator 1'000
                continue
            j = i + 1
            while j < n and text[j] != ch:
                j += 2 if text[j] == "\\" else 1
            i = j + 1
            continue
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0:
                return i
        i += 1
    return None


def split_comment(ln):
    """Split a CMake/meson line at its '#' comment (outside quotes)."""
    quote = None
    for i, ch in enumerate(ln):
        if quote:
            if ch == quote:
                quote = None
        elif ch in "\"'":
            quote = ch
        elif ch == "#" and (i == 0 or ln[i - 1] in " \t"):
            return ln[:i], ln[i:]
    return ln, ""


class Rewriter:
    def __init__(self, up, tree, env_names, retired=frozenset()):
        self.retired = retired
        self.up = up
        self.tree = tree
        self.env_names = env_names
        self.warnings = []
        # moved(old) -> new, for paths whose old form no longer exists
        pairs = {}
        for n in tree.files:
            for o in origins(n, up, tree):
                if o != n:
                    pairs[o] = n
                    # fork-added ancestor directories that moved as a whole
                    for a in ancestors(o):
                        if up.has(a) or tree.exists(a):
                            break
                        na = forward(a, up)
                        if na != a and tree.exists(na):
                            pairs.setdefault(a, na)
        # file stems ("highs/mip/HighsLambdaCleanup.{h,cpp}") whose files all moved
        stems = {}
        for o, n in list(pairs.items()):
            so, eo = posixpath.splitext(o)
            sn, en = posixpath.splitext(n)
            if eo and eo == en and posixpath.basename(so):
                stems.setdefault(so, set()).add(sn)
        for so, sns in stems.items():
            if len(sns) == 1 and so not in pairs and not any(
                    f.startswith(so + ".") for f in tree.files):
                pairs[so] = sns.pop()
        for o, n in (("highs/bilevel", "beers"), ("check/bilevel", "beers/check"),
                     ("highs/lp_iface", "beers/lp_iface"),
                     ("highs/lp_iface/pin", "beers/lp")):
            if not tree.exists(o):
                pairs[o] = n
        self.pairs = pairs
        olds = sorted(pairs, key=len, reverse=True)
        self.root_re = re.compile(
            r"(?:(?<=\}/)|(?<![" + PATHCH + r"]))(" +
            "|".join(re.escape(o) for o in olds) + r")(?![A-Za-z0-9_\-])")
        if env_names:
            self.env_re = re.compile(
                r"(?<![A-Za-z0-9_])(" +
                "|".join(re.escape(e) for e in sorted(env_names, key=len,
                                                      reverse=True)) +
                r")(?![A-Za-z0-9_])")
        else:
            self.env_re = None

    # -- path helpers -----------------------------------------------------
    def moved_target(self, old):
        old = norm(old)
        if not old or old.startswith(".."):
            return None
        new = forward(old, self.up)
        if new != old and self.tree.exists(new) and not self.tree.exists(old):
            return new
        return None

    def resolve(self, old_bases, new_base, tok):
        """Target (current tree) a relative reference meant, or None."""
        targets = set()
        for b in old_bases:
            t = norm(posixpath.join(b, tok))
            m = self.moved_target(t)
            if m:
                targets.add(m)
        t_new = norm(posixpath.join(new_base, tok))
        if not t_new.startswith("..") and self.tree.exists(t_new) and t_new:
            targets.add(t_new)
        for b in old_bases:
            t = norm(posixpath.join(b, tok))
            if b != new_base and t and not t.startswith("..") \
                    and self.tree.exists(t):
                targets.add(t)
        if len(targets) > 1:
            raise RenameError("ambiguous reference %r from %s: %s"
                              % (tok, new_base, sorted(targets)))
        return targets.pop() if targets else None

    # -- token rules (apply to any text segment) ---------------------------
    def tokens(self, s, md):
        n = {}

        def sub(name, pat, rep, s, flags=0):
            s2, k = re.subn(pat, rep, s, flags=flags)
            if k:
                n[name] = n.get(name, 0) + k
            return s2

        s = sub("namespace", r"highs::bilevel\b", "beers", s)
        s = sub("names", r"\bHiGHSBilevelSolver\b", "Solver", s)
        s = sub("names", r"\bHighsBilevel(LongOpt|ExitCode)\b", r"Beers\1", s)
        s = sub("names", LB_ + r"HIGHS_BILEVEL_(?=[A-Z0-9])", "BEERS_", s)
        retired = self.retired
        # HBS_<name>: a retired name (feature-control registry) keeps its
        # spelling, so the run still names its replacement option.
        s = sub("env", LB + r"HBS(_[A-Za-z0-9_]*)",
                lambda m: m.group(0) if m.group(0) in retired
                else "BEERS" + m.group(1), s)
        s = sub("env", r"(?<![A-Za-z0-9_])HBS(?![A-Za-z0-9_])",
                "Beers" if md else "BEERS", s)
        if self.env_re:
            s = sub("env", self.env_re, lambda m: "BEERS_" + m.group(1)[6:], s)
        s = sub("tests", LB + r"hbs(?=[_\-A-Z])", "beers", s)
        s = sub("tests", r"(?<![A-Za-z0-9_\-])hbs(?![A-Za-z0-9_\-])", "beers", s)
        s = sub("names", r"(?<![A-Za-z0-9])Hbs(?=[A-Z])", "Beers", s)
        s = sub("binary", r"(?<![A-Za-z0-9_\-])highs-bilevel-bin(?![A-Za-z0-9_\-])",
                "beers", s)
        s = sub("binary",
                r"(?<![A-Za-z0-9_\-])(?<!thkleinert/)highs-bilevel(?![A-Za-z0-9_\-/])",
                "beers", s)
        s = sub("binary", LB_ + r"BUILD_BILEVEL\b", "BUILD_BEERS", s)
        s = sub("names", r"(?<![A-Za-z0-9_/])RunHighsBilevel(?=\.cpp)", "RunBeers", s)
        s = sub("paths", self.root_re, lambda m: self.pairs[m.group(1)], s)
        s = sub("paths",
                r"(?<![" + PATHCH + r"])bilevel/(core|data|padm|docs|README\.md)"
                r"(?![A-Za-z0-9_\-])", r"beers/\1", s)
        return s, n

    # -- per-file rules ----------------------------------------------------
    def rewrite(self, path, text):
        counts = defaultdict(int)
        lines = text.split("\n")
        prot = protected_lines(lines)
        olds = origins(path, self.up, self.tree)
        old_dirs = sorted({posixpath.dirname(o) for o in olds})
        new_dir = posixpath.dirname(path)
        md = path.endswith(".md")
        cxx = ext_of(path) in CXX_EXT

        if cxx:
            lines = self.cxx_namespaces(path, lines, prot, counts)
            prot = protected_lines(lines)
        if path in HIGHS_RELATIVE_BUILD or path == "BUILD.bazel":
            lines = self.literal_build(path, lines, counts)
            prot = protected_lines(lines)

        out = []
        for ln, p in zip(lines, prot):
            if p:
                out.append(ln)
                continue
            masks = []

            def mask(s):
                masks.append(s)
                return "\x00%d\x00" % (len(masks) - 1)

            if cxx:
                ln = self.cxx_include(path, ln, old_dirs, new_dir, counts, mask)
            if md:
                ln = self.md_links(path, ln, old_dirs, new_dir, counts, mask)
            if path in HIGHS_RELATIVE_BUILD or is_cmake(path):
                # Paths relative to a directory are rewritten in code only;
                # comments get the root-relative token rules below.
                code, comment = split_comment(ln)
                if path in HIGHS_RELATIVE_BUILD:
                    code = self.highs_relative(code, counts, mask)
                else:
                    code = self.cmake_paths(path, code, old_dirs, new_dir,
                                            counts, mask)
                ln = code + comment
            ln, n = self.tokens(ln, md)
            for k, v in n.items():
                counts[k] += v
            ln = re.sub("\x00(\\d+)\x00", lambda m: masks[int(m.group(1))], ln)
            out.append(ln)
        return "\n".join(out), dict(counts)

    def cxx_namespaces(self, path, lines, prot, counts):
        text = "\n".join(lines)
        opens = len(re.findall(r"namespace\s+highs\s*\{\s*namespace\s+bilevel\s*\{",
                               text))
        if opens:
            new = []
            closers = 0
            for ln, p in zip(lines, prot):
                if not p:
                    ln, k = re.subn(
                        r"namespace\s+highs\s*\{\s*namespace\s+bilevel\s*\{",
                        "namespace beers {", ln)
                    m = re.match(r"^(\s*)((?:\}\s*){2,})(//\s*namespace\s+highs::bilevel\b.*)$",
                                 ln)
                    if m:
                        braces = m.group(2).rstrip()
                        ln = m.group(1) + braces[:-1].rstrip() + "  " + m.group(3)
                        closers += 1
                new.append(ln)
            if closers != opens:
                raise RenameError("%s: %d C++11 'namespace highs { namespace bilevel {'"
                                  " openers but %d matching closers" %
                                  (path, opens, closers))
            counts["namespace"] += opens
            lines = new
        # LP engine namespace (only exists on the engine branch):
        # namespace pinlp { ... }  ->  namespace beers { namespace lp { ... }}
        text = "\n".join(lines)
        prot_text = "\n".join("1" * len(l) if p else "0" * len(l)
                              for l, p in zip(lines, prot))
        opener = re.compile(r"\bnamespace\s+pinlp\s*\{")
        out = []
        pos = 0
        closes = []
        for m in opener.finditer(text):
            if prot_text[m.start()] == "1":
                continue
            close = match_brace(text, m.end() - 1)
            if close is None:
                raise RenameError("%s: no closing brace for 'namespace pinlp {' "
                                  "at offset %d" % (path, m.start()))
            closes.append((m.start(), m.end(), close))
        if closes:
            edits = []
            for a, b, c in closes:
                edits.append((a, b, "namespace beers { namespace lp {"))
                edits.append((c, c + 1, "}}"))
            edits.sort()
            for a, b, rep in edits:
                out.append(text[pos:a])
                out.append(rep)
                pos = b
            out.append(text[pos:])
            text = "".join(out)
            counts["namespace"] += len(closes)
        lines = text.split("\n")
        prot = protected_lines(lines)
        new = []
        for ln, p in zip(lines, prot):
            if not p:
                ln2 = re.sub(r"//\s*namespace\s+pinlp\b", "// namespace beers::lp", ln)
                ln2 = re.sub(r"\bnamespace\s+pinlp\s*;", "namespace beers::lp;", ln2)
                ln2 = re.sub(r"(?<![A-Za-z0-9_:])pinlp::", "beers::lp::", ln2)
                ln2 = re.sub(r"(=\s*)pinlp\s*;", r"\1beers::lp;", ln2)
                if ln2 != ln:
                    counts["namespace"] += 1
                ln = ln2
            new.append(ln)
        return "\n".join(new).split("\n")

    def cxx_include(self, path, ln, old_dirs, new_dir, counts, mask):
        m = re.match(r'^(\s*#\s*include\s*)([<"])([^>"]+)([>"])(.*)$', ln)
        if not m:
            return ln
        inc = m.group(3)
        if self.tree.exists(norm(posixpath.join(new_dir, inc))):
            return m.group(1) + m.group(2) + mask(inc) + m.group(4) + m.group(5)
        targets = set()
        roots = list(self.up.include_roots) + ["", "app", "check"] + old_dirs
        for r in roots:
            t = self.moved_target(posixpath.join(r, inc))
            if t:
                targets.add(t)
        for d in old_dirs:
            if d != new_dir:
                t = norm(posixpath.join(d, inc))
                if self.tree.files.__contains__(t):
                    targets.add(t)
        if len(targets) > 1:
            raise RenameError("%s: include %r is ambiguous: %s"
                              % (path, inc, sorted(targets)))
        if targets:
            t = targets.pop()
            counts["includes"] += 1
            inc = t
        return m.group(1) + m.group(2) + mask(inc) + m.group(4) + m.group(5)

    def md_links(self, path, ln, old_dirs, new_dir, counts, mask):
        def fix(target):
            if re.match(r"^(?:[a-z]+:|/|@|\x00)", target) or "://" in target:
                return target
            base, sep, frag = target.partition("#")
            # heading anchors follow the renamed headings
            frag = self.tokens(frag, True)[0]
            if not base:
                return base + sep + frag
            trail = base.endswith("/")
            t = self.resolve(old_dirs, new_dir, base.rstrip("/"))
            if t is None:
                self.warnings.append("%s: link target %r does not resolve"
                                     % (path, target))
                return target
            rel = posixpath.relpath(t, new_dir or ".")
            if trail:
                rel += "/"
            if rel != base:
                counts["links"] += 1
            return rel + sep + frag

        def inline(m):
            return m.group(1) + mask(fix(m.group(2))) + m.group(3)

        def labelled(m):
            label, target = m.group(1), m.group(2)
            fixed = fix(target)
            bare = label.strip("`")
            if bare == target and fixed != target:
                # a label that spells the old target follows it
                label = label.replace(target, fixed)
            return "[" + mask(label) + "](" + mask(fixed) + m.group(3)

        ln = re.sub(r"\[(`?[^\]`]+`?)\]\(([^)\s]+)((?:\s+\"[^\"]*\")?\))", labelled, ln)
        ln = re.sub(r"(\]\()([^)\s\x00]+)((?:\s+\"[^\"]*\")?\))", inline, ln)
        ln = re.sub(r"^(\s*\[[^\]]+\]:\s*)(\S+)()", inline, ln)
        return ln

    def highs_relative(self, ln, counts, mask):
        def fix(m):
            tok = m.group(1)
            if "/" not in tok:
                return tok
            t = self.moved_target("highs/" + tok)
            if not t:
                return tok
            counts["build-lists"] += 1
            return mask(posixpath.relpath(t, "highs"))

        return re.sub(r"(?<![" + PATHCH + r"$}\\])([A-Za-z0-9_][" + PATHCH + r"]*)",
                      fix, ln)

    def cmake_paths(self, path, ln, old_dirs, new_dir, counts, mask):
        def express(t, current):
            if new_dir and (t == new_dir or t.startswith(new_dir + "/")):
                return current + posixpath.relpath(t, new_dir)
            return "${PROJECT_SOURCE_DIR}/" + t

        # include(<module>) of a moved cmake/<module>.cmake
        def inc(m):
            t = self.moved_target("cmake/%s.cmake" % m.group(1))
            if not t:
                return m.group(0)
            counts["build-lists"] += 1
            return "include(" + mask("${PROJECT_SOURCE_DIR}/" + t) + ")"

        ln = re.sub(r"\binclude\(([A-Za-z0-9_\-]+)\)", inc, ln)

        def subdir(m):
            tok = m.group(1)
            t = self.resolve(old_dirs, new_dir, tok)
            if not t or t == norm(posixpath.join(new_dir, tok)):
                return m.group(0)
            counts["build-lists"] += 1
            if t.startswith(new_dir + "/"):
                return "add_subdirectory(" + mask(posixpath.relpath(t, new_dir)) + ")"
            return ("add_subdirectory(" + mask("${PROJECT_SOURCE_DIR}/" + t) + " " +
                    mask("${CMAKE_BINARY_DIR}/" + t) + ")")

        ln = re.sub(r"\badd_subdirectory\(\s*([A-Za-z0-9_.\-/]+)\s*\)", subdir, ln)

        def cur(m):
            tok = m.group(1)
            t = self.resolve(old_dirs, new_dir, tok)
            if not t or t == norm(posixpath.join(new_dir, tok)):
                return m.group(0)
            counts["build-lists"] += 1
            return mask(express(t, "${CMAKE_CURRENT_SOURCE_DIR}/"))

        ln = re.sub(r"\$\{CMAKE_CURRENT_SOURCE_DIR\}/([A-Za-z0-9_][" + PATHCH + r"]*)",
                    cur, ln)

        def bare(m):
            tok = m.group(1)
            if "/" not in tok and not re.search(r"\.[A-Za-z][A-Za-z0-9]*$", tok):
                return tok
            t = self.resolve(old_dirs, new_dir, tok)
            if not t or t == norm(posixpath.join(new_dir, tok)):
                return tok
            counts["build-lists"] += 1
            return mask(posixpath.relpath(t, new_dir or "."))

        return re.sub(r"(?<![" + PATHCH + r"$}\\\x00])([A-Za-z0-9_][" + PATHCH + r"]*)",
                      bare, ln)

    def literal_build(self, path, lines, counts):
        text = "\n".join(lines)
        orig = text
        if path == "cmake/sources.cmake":
            if "$<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}>" not in text:
                anchor = "set(include_dirs\n  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/extern>\n"
                if anchor not in text:
                    raise RenameError("cmake/sources.cmake: include_dirs anchor not found")
                text = text.replace(anchor, anchor +
                                    "  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}>\n", 1)
        if path == "highs/CMakeLists.txt":
            text = text.replace('MATCHES "^bilevel/"',
                                'MATCHES "^\\\\.\\\\./beers/(core|data|padm)/"')
        if path == "highs/meson.build":
            if "include_directories('..')" not in text:
                anchor = "_incdirs += include_directories('.')\n"
                if anchor not in text:
                    raise RenameError("highs/meson.build: include anchor not found")
                text = text.replace(anchor, anchor +
                                    "_incdirs += include_directories('..')\n", 1)
        if path == "BUILD.bazel":
            m = re.search(r'^( *)"highs/bilevel/\*\*/\*\.cpp",\n', text, re.M)
            if m:
                ind = m.group(1)
                repl = "".join('%s"beers/%s/*.cpp",\n' % (ind, d)
                               for d in ("core", "data", "padm", "mip", "util"))
                text = text[:m.start()] + repl + text[m.end():]
            if '        ".",\n        "extern",' not in text:
                anchor = 'includes = [\n        "extern",'
                if anchor not in text:
                    raise RenameError("BUILD.bazel: includes anchor not found")
                text = text.replace(anchor,
                                    'includes = [\n        ".",\n        "extern",', 1)
        if text != orig:
            counts["build-lists"] += 1
        return text.split("\n")


# --------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------
RESIDUE = [r"highs/bilevel", r"check/bilevel", r"highs::bilevel",
           LB + r"HBS_", LB + r"hbs[_\-]",
           LB_ + r"BUILD_BILEVEL\b", r"highs-bilevel-bin",
           r"\bHiGHSBilevelSolver\b", LB_ + r"HIGHS_BILEVEL_[A-Z0-9]",
           r"(?<![A-Za-z0-9_\-])(?<!thkleinert/)highs-bilevel(?![A-Za-z0-9_\-/])"]


REGISTRY = ("highs/bilevel/core/feature_controls.cpp",
            "beers/core/feature_controls.cpp")
NO_REGISTRY = ("no feature-control registry (%s) in the tree: merge the "
               "options branch first (the change that turns the feature "
               "switches into bilevel_* solver options and adds that file).  "
               "Without it the retired HBS_/HIGHS_COMPL_ names, which keep "
               "their old spelling, would be renamed." % " or ".join(REGISTRY))


def derive_retired_names(files, reader):
    """Retired environment names, read from the feature-control registry:
    the kRemovedEnvironment array and the `replaces` argument of every
    on_off(...) / mask(...) entry.  They keep their old spelling everywhere
    (code, docs, tests), so a user who still exports one is told what
    replaced it.  main() refuses a tree without the registry."""
    reg = [f for f in REGISTRY if f in files]
    if len(reg) > 1:
        raise RenameError("two feature-control registries: %s" % reg)
    if not reg:
        raise RenameError(NO_REGISTRY)
    text = reader(reg[0])
    names = set()
    m = re.search(r"kRemovedEnvironment\[\]\s*=\s*\{(.*?)\};", text, re.S)
    if not m:
        raise RenameError(reg[0] + ": kRemovedEnvironment not found")
    names.update(re.findall(r'"([A-Z][A-Z0-9_]*)"', m.group(1)))
    calls = 0
    for m in re.finditer(r"\b(on_off|mask)\(", text):
        args = call_arguments(text, m.end() - 1)
        if args is None or len(args) < 4:
            continue
        idx = 3 if m.group(1) == "on_off" else 4
        if idx >= len(args):
            continue
        lits = re.findall(r'"((?:[^"\\]|\\.)*)"', args[idx])
        if not lits or re.sub(r'"(?:[^"\\]|\\.)*"|\s', "", args[idx]):
            continue   # not a string-literal argument (the helper definitions)
        calls += 1
        for tok in "".join(lits).split():
            if re.match(r"^(HBS|HIGHS|PADM)_[A-Z0-9_]+$", tok):
                names.add(tok)
    if calls == 0:
        raise RenameError(reg[0] + ": no on_off/mask registry entries found")
    return frozenset(names)


def call_arguments(text, i):
    """Top-level comma-separated arguments of the call whose '(' is at i."""
    depth = 0
    args, cur = [], []
    j = i
    while j < len(text):
        ch = text[j]
        if ch == '"':
            k = j + 1
            while k < len(text) and text[k] != '"':
                k += 2 if text[k] == "\\" else 1
            cur.append(text[j:k + 1])
            j = k + 1
            continue
        if ch in "([{":
            depth += 1
            if depth > 1:
                cur.append(ch)
        elif ch in ")]}":
            depth -= 1
            if depth == 0:
                args.append("".join(cur).strip())
                return args
            cur.append(ch)
        elif ch == "," and depth == 1:
            args.append("".join(cur).strip())
            cur = []
        else:
            cur.append(ch)
        j += 1
    return None


def derive_env_names(repo, up, files, reader):
    """Fork-owned HIGHS_* names the code reads (not upstream, not macros)."""
    found = set()
    macros = set()
    for f in files:
        if f == SELF or not is_text(f) or f.endswith(".md"):
            continue
        lines = reader(f).split("\n")
        for ln, p in zip(lines, protected_lines(lines)):
            if p:
                continue
            for m in re.finditer(r"#\s*(?:define|ifndef|ifdef|undef)\s+(HIGHS_[A-Z0-9_]+)", ln):
                macros.add(m.group(1))
            found.update(re.findall(r"(?<![A-Za-z0-9_])HIGHS_[A-Z0-9_]+", ln))
    return sorted(n for n in found if n not in up.highs_tokens and n not in macros
                  and n != "HIGHS_")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--repo", default=".")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--phase", choices=("all", "moves", "content"), default="all")
    a = ap.parse_args()
    repo = git(a.repo, "rev-parse", "--show-toplevel").strip()

    try:
        up = Upstream(repo)
        status = git(repo, "status", "--porcelain", "--untracked-files=no")
        unstaged = [l for l in status.splitlines() if len(l) > 1 and l[1] != " "]
        if unstaged and not a.check:
            raise RenameError("unstaged changes to tracked files; commit or stage "
                              "them first:\n  " + "\n  ".join(unstaged[:20]))
        listing = git(repo, "ls-files", "-s").splitlines()
        modes = {}
        index_blob = {}
        for line in listing:
            meta, path = line.split("\t", 1)
            mode, blob = meta.split()[:2]
            modes[path] = mode
            index_blob[path] = blob
        files = sorted(modes)
        if not any(f in modes for f in REGISTRY):
            raise RenameError(NO_REGISTRY)

        # Moves -------------------------------------------------------------
        moves = []
        if a.phase in ("all", "moves"):
            for f in files:
                n = forward(f, up, strict=True)
                if n != f:
                    moves.append((f, n))
        targets = {}
        for o, n in moves:
            if n in targets:
                raise RenameError("two files move to %s: %s, %s" % (n, targets[n], o))
            if n in modes:
                raise RenameError("move target %s exists already" % n)
            targets[n] = o
        # The checks above see the index only; an untracked or ignored file
        # at a target, or a file where a target directory goes, would make
        # git mv fail after the earlier moves are done.
        blocked = []
        for n in sorted(targets):
            if os.path.lexists(os.path.join(repo, n)):
                blocked.append(n)
            d = posixpath.dirname(n)
            while d:
                full = os.path.join(repo, d)
                if os.path.lexists(full) and (os.path.islink(full)
                                              or not os.path.isdir(full)):
                    blocked.append(d)
                d = posixpath.dirname(d)
        if blocked:
            raise RenameError("move targets exist in the working tree (untracked "
                              "or ignored); remove them first:\n  " +
                              "\n  ".join(sorted(set(blocked))[:20]))
        located = {}   # new path -> where to read it now
        for f in files:
            located[f] = f
        for o, n in moves:
            del located[o]
            located[n] = o
        tree = Tree(located)

        def reader(p):
            with open(os.path.join(repo, located.get(p, p)), "rb") as fh:
                return fh.read().decode("utf-8", "surrogateescape")

        # Content -----------------------------------------------------------
        edits = {}
        rw = None
        if a.phase in ("all", "content"):
            retired = derive_retired_names(sorted(located), reader)
            env_names = [e for e in derive_env_names(repo, up, sorted(located), reader)
                         if e not in retired]
            rw = Rewriter(up, tree, env_names, retired)
            for p in sorted(located):
                if p == SELF or not is_text(p) or modes[located[p]] == "120000":
                    continue
                text = reader(p)
                new, counts = rw.rewrite(p, text)
                if new != text:
                    src = located[p]
                    if src in up.blobs and up.blobs[src] == index_blob[src]:
                        raise RenameError("%s is identical to upstream; a rule "
                                          "would patch it" % src)
                    edits[p] = (new, counts)
            residue = []
            for p in sorted(located):
                if p == SELF or not is_text(p) or modes[located[p]] == "120000":
                    continue
                text = edits[p][0] if p in edits else reader(p)
                lines = text.split("\n")
                for i, (ln, prot) in enumerate(zip(lines, protected_lines(lines))):
                    if prot:
                        continue
                    probe = re.sub(r"(?<![A-Za-z0-9_])[A-Z][A-Z0-9_]*",
                                   lambda m: "" if m.group(0) in rw.retired
                                   else m.group(0), ln)
                    for pat in RESIDUE + ([rw.env_re.pattern] if rw.env_re else []):
                        if re.search(pat, probe):
                            residue.append("%s:%d: %s" % (p, i + 1, ln.strip()[:160]))
                            break
            if residue:
                raise RenameError("old names would remain (add a rule, or mark the "
                                  "line 'rename-to-beers: keep'):\n  " +
                                  "\n  ".join(residue))

        # Report ------------------------------------------------------------
        for o, n in moves:
            print("move     %s -> %s" % (o, n))
        if rw:
            print("env      retired names kept (feature-control registry): %d"
                  % len(rw.retired))
            print("env      fork-owned HIGHS_ names renamed: " +
                  (", ".join(rw.env_names) if rw.env_names else "none"))
            for p in sorted(edits):
                c = edits[p][1]
                print("rewrite  %s  (%s)" % (p, ", ".join(
                    "%s %d" % kv for kv in sorted(c.items())) or "literal"))
            for w in rw.warnings:
                print("warning  " + w)
        changes = len(moves) + len(edits)
        print("summary  %d moves, %d rewritten files" % (len(moves), len(edits)))
        if a.check:
            return 1 if changes else 0

        # Apply -------------------------------------------------------------
        for o, n in moves:
            os.makedirs(os.path.join(repo, posixpath.dirname(n)), exist_ok=True)
            git(repo, "mv", o, n)
        for p, (new, _) in edits.items():
            with open(os.path.join(repo, p), "wb") as fh:
                fh.write(new.encode("utf-8", "surrogateescape"))
        if edits:
            paths = sorted(edits)
            for i in range(0, len(paths), 200):
                git(repo, "add", "--", *paths[i:i + 200])
        return 0
    except RenameError as e:
        print("error: %s" % e, file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
