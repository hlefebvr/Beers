#!/usr/bin/env python3
"""Ordinary MIPs with each simplex solver.

Runs the plain `highs` binary on five MIPs of check/instances (threads 1,
gap 0) three times: with the default options (the tree node LPs go to the
engine through the integer-tree route, the heuristics' dive LPs through the
dive route, the root LP's first solve through the cold route, the stock
rounding heuristics' LPs through the heuristic-LP route), with
bilevel_node_lp_cold_solves off and with bilevel_simplex_solver=highs.  All
arms must end Optimal with the reference objective.  With
bilevel_simplex_solver=highs the run must also agree in node count and LP
iterations with the stored ones, which the in-tree (untuned) LP side
produced, on x86-64 Linux (elsewhere other compilers and FMA contraction
move pivot paths, so only the objective is compared).  The two beers-lp
arms take their own trees: with beers-lp every simplex solve goes to the
engine, the routes' and the solver objects' own, so even without the cold
route the pivot paths are the engine's.
"""
import argparse
import os
import platform
import re
import subprocess
import sys
import tempfile

# instance: (objective, nodes, LP iterations) of the in-tree (untuned) LP side;
# bell5, dcmulti and rgn changed when stored conflicts began to propagate
# through their watched literals (upstream HiGHS #3571); bell5 and dcmulti
# changed again when tiny proof, cut and aggregator terms began to be kept
# on big domains (upstream HiGHS #3223, #3507); dcmulti changed again with
# the cut and domain validity fixes (upstream HiGHS #3177, #3179, #3220,
# #3267, #3320, #3540, #3241); bell5, dcmulti and egout changed again when
# feasibility jump began to minimise the objective (upstream HiGHS #3310);
# bell5 and p0548 changed again with the presolve fixes (implied row-dual
# bounds dropped with the dual side they came from, upstream HiGHS #3332;
# integer worst-case bounds rounded with a scaled tolerance, #3411); bell5,
# dcmulti and rgn with the double-double right-hand side of the cuts built
# on a transformed row (issue #233).
REFERENCE = {
    "bell5": (8966406.49152, 937, 4153),
    "dcmulti": (188182.0, 5, 7993),
    "egout": (568.1007, 1, 38),
    "p0548": (8691.0, 1, 341),
    "rgn": (82.19999924, 1, 2090),
}


def run(highs, mps, options):
    env = dict(os.environ)
    for k in list(env):
        if k.startswith("BEERS_"):
            del env[k]
    proc = subprocess.run([highs, mps, "--options_file", options], env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          universal_newlines=True, timeout=600)
    out = proc.stdout

    def last(rx):
        m = re.findall(rx, out, re.M)
        return m[-1].strip() if m else None

    return (last(r"^\s*Status\s+(.+)$"), last(r"^\s*Primal bound\s+(\S+)"),
            last(r"^\s*Nodes\s+(\d+)"), last(r"^\s*LP iterations\s+(\d+)"))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--highs", required=True)
    p.add_argument("--instances", required=True)
    a = p.parse_args()
    exact = platform.machine() in ("x86_64", "AMD64") and sys.platform.startswith("linux")
    common = "threads = 1\nmip_rel_gap = 0\ntime_limit = 300\n"
    files = {}
    for arm, extra in (("default", ""),
                       ("cold route off", "bilevel_node_lp_cold_solves = false\n"),
                       ("highs simplex", "bilevel_simplex_solver = highs\n")):
        with tempfile.NamedTemporaryFile("w", suffix=".opt", delete=False) as f:
            f.write(common + extra)
            files[arm] = f.name
    failures = 0
    try:
        for name, (obj, nodes, iters) in REFERENCE.items():
            mps = os.path.join(a.instances, name + ".mps")
            runs = {arm: run(a.highs, mps, path) for arm, path in files.items()}
            ok = True
            for r in runs.values():
                ok = ok and r[0] == "Optimal" and r[1] is not None
                ok = ok and abs(float(r[1]) - obj) <= 1e-6 * max(1.0, abs(obj))
            if exact:
                off = runs["highs simplex"]
                ok = ok and off[2] == str(nodes) and off[3] == str(iters)
            print(f"{name}: default {runs['default']}, cold route off "
                  f"{runs['cold route off']}, highs simplex {runs['highs simplex']}, "
                  f"reference {(obj, nodes, iters)}"
                  f"{'' if exact else ' (objective only)'}: "
                  f"{'ok' if ok else 'FAIL'}")
            failures += not ok
    finally:
        for path in files.values():
            os.unlink(path)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
