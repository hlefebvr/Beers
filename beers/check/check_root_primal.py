#!/usr/bin/env python3
"""
CTest helper for the root primal stack (docs/heuristics.md).

Runs beers on one instance (the stack is configured by the caller's
environment, e.g. ctest's ENVIRONMENT property) and asserts:
  * every --expect-tag appears at the start of some log line (the mechanism
    actually ran; needs BEERS_ROOT_PRIMAL_LOG=1 or -V for the cost lines),
  * every --expect-line (a regular expression) matches some log line, e.g.
    the starred row of the Heuristics table that names the engine whose
    point was injected,
  * with --root-opt: the incumbent on the FIRST branch-and-bound row (the
    tree view's root row, or HiGHS's node-0 row under -V) equals that value (the stack holds the optimum at the root),
  * with --repeat N: N runs produce the same deterministic fingerprint --
    the heuristic cost lines without their wall-time fields, the B&B rows
    without the time column, node / LP-iteration counts and the primal
    bound.  The stack is budgeted by deterministic effort, so any
    difference is a determinism bug (uninitialised state, hash order,
    a wall-clock stop that fired).

Exit 0 on success, 1 on any failed assertion.
"""

import argparse
import re
import subprocess
import sys

WALL_KEYS = ("time", "secs")

# a row of the tree view table: [src] Time Nodes Open Incumbent ...
TREE_VIEW_ROW = re.compile(r"^\s*(?:[A-Z]\s+)?\d+s\s+[\d,]+\s+[\d,]+\s+(\S+)\s")


def fingerprint(log):
    out = []
    for ln in log.splitlines():
        if re.match(r"^\[(dvs|clns|root-)", ln):
            kv = re.findall(r"(\w+)=(\S+)", ln)
            kv = [(k, v) for k, v in kv
                  if not (k.startswith("t_") or k in WALL_KEYS)]
            out.append(ln.split()[0] + " " + " ".join(f"{k}={v}" for k, v in kv))
        elif re.match(r"^\s*[A-Z]?\s+\d+\s+\d+\s+\d+\s+[\d.]+%", ln):
            out.append(" ".join(ln.split()[:-1]))
        elif TREE_VIEW_ROW.match(ln):
            # the tree view's row without its Time column
            toks = ln.split()
            out.append(" ".join(t for t in toks if not re.match(r"^\d+s$", t)))
        elif re.match(r"^\s+(Nodes|LP iterations|Primal bound|Status)\s", ln):
            out.append(" ".join(ln.split()))
    return out


def root_incumbent(log):
    # log-visuals layout (piped logs): the Branch-and-bound block's tree view
    # "[src] Time Nodes Open Incumbent Bound [Follower] Gap"; its first row is
    # the root, the state the tree started from.
    for ln in log.splitlines():
        m = TREE_VIEW_ROW.match(ln)
        if m:
            try:
                return float(m.group(1))
            except ValueError:
                return None
    # HiGHS's own tree table (-V): the node-0 row's BestSol
    for ln in log.splitlines():
        m = re.match(r"^\s*[A-Z]?\s+0\s+\d+\s+\d+\s+[\d.]+%\s+(\S+)\s+(\S+)", ln)
        if m:
            try:
                return float(m.group(2))
            except ValueError:
                return None
    return None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--kkt-solver", required=True)
    p.add_argument("--instance", required=True)
    p.add_argument("--time-limit", type=int, default=30)
    p.add_argument("--expect-tag", action="append", default=[])
    p.add_argument("--expect-line", action="append", default=[],
                   help="regular expression some log line must match")
    p.add_argument("--root-opt", type=float, default=None)
    p.add_argument("--repeat", type=int, default=1)
    p.add_argument("--expect-exit", type=int, default=0,
                   help="required exit status (2 = infeasible)")
    p.add_argument("--solver-arg", action="append", default=[],
                   help="extra solver argument (repeatable)")
    a = p.parse_args()

    cmd = [a.kkt_solver, "-i", a.instance, "-r", "lp-lp", "-j", "1",
           "-t", str(a.time_limit)] + a.solver_arg
    logs = []
    for _ in range(max(1, a.repeat)):
        r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           universal_newlines=True)
        if r.returncode != a.expect_exit:
            print(r.stdout)
            print(f"FAIL: exit code {r.returncode}, expected {a.expect_exit}")
            return 1
        logs.append(r.stdout)
    log = logs[0]
    ok = True
    for tag in a.expect_tag:
        if not any(ln.startswith(tag) for ln in log.splitlines()):
            print(f"FAIL: no line starting with {tag!r}")
            ok = False
    for pat in a.expect_line:
        if not any(re.search(pat, ln) for ln in log.splitlines()):
            print(f"FAIL: no line matching {pat!r}")
            ok = False
    if a.root_opt is not None:
        ri = root_incumbent(log)
        tol = 1e-6 * max(1.0, abs(a.root_opt))
        if ri is None or abs(ri - a.root_opt) > tol:
            print(f"FAIL: root incumbent {ri} != {a.root_opt}")
            ok = False
    f0 = fingerprint(log)
    for i, other in enumerate(logs[1:], 2):
        fi = fingerprint(other)
        if fi != f0:
            print(f"FAIL: run {i} differs from run 1:")
            for x, y in zip(f0, fi):
                if x != y:
                    print(f"  1: {x}\n  {i}: {y}")
                    break
            if len(f0) != len(fi):
                print(f"  fingerprint lengths {len(f0)} vs {len(fi)}")
            ok = False
    if not ok:
        print(log)
        return 1
    print(f"OK: {len(f0)} fingerprint lines, root incumbent {root_incumbent(log)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
