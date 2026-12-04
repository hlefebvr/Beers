#!/usr/bin/env python3
"""
CTest helper: which tree a -j 2 run gets.

  * a model with complementarity pairs and integer columns
    (miblp_20_20_50_0110_15_5 under -r mip-lp) gets the asynchronous tree,
    a second worker processes nodes, and the optimum is the -j 1 optimum.
    Its tree (about 4 s and 100,000 nodes at -j 1) reached a second worker
    in 30 of 30 runs at -j 2 on a loaded machine; the 0.2 s tree of
    hp1.dat-100 stays on one worker at some seeds (issue #258), so it does
    not serve here.  Until 2026-11-27 such a
    model kept the serial tree by default, because the asynchronous tree
    had no tree restarts (issue #82, parallel_tree_search.md);
  * so does a pure-pair model (OR10x100-0.50_10.dat-50 under -r lp-lp);
  * --serial-tree keeps the serial tree.

usage: check_parallel_tree_rule.py <beers> <instance-root>
"""
import os
import re
import subprocess
import sys
from pathlib import Path

solver, root = sys.argv[1], Path(sys.argv[2])
ENV = {k: v for k, v in os.environ.items() if not k.startswith("BEERS_")}
# The mixed model runs the internal mip-lp relaxation (solver_options.md).
ENV["BEERS_ALLOW_MIP_LP"] = "1"
REPORT = ("Status", "Primal bound", "Dual bound", "Nodes", "LP iterations")


def run(instance, mode, threads, *args):
    p = subprocess.run([solver, "-i", str(root / instance), "-r", mode,
                        "-j", str(threads), "-t", "120", "-V", *args],
                       env=ENV, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=300)
    assert p.returncode == 0, p.stdout
    report = p.stdout.rsplit("Solving report", 1)[-1]
    values = []
    for name in REPORT:
        m = re.search(r"^  " + re.escape(name) + r" +(.*)$", report, re.M)
        assert m, (name, p.stdout)
        values.append(m.group(1))
    assert values[0] == "Optimal", p.stdout
    return p.stdout, tuple(values)


def second_worker_busy(out):
    """Busy seconds of worker 1 in the asynchronous tree's profile line."""
    m = re.search(r"^\[worker-profile\] .* w1=([0-9.e+-]+)s", out, re.M)
    assert m, out
    return float(m.group(1))


def asynchronous(out):
    assert re.search(r"^\[parallel\] threads=2 +tree-search=on \(async\)$",
                     out, re.M), out
    assert re.search(r"^  Tree search +parallel$", out, re.M), out
    # one worker per thread, the number the [async-tree] line states too
    assert re.search(r"^  Tree search +parallel, asynchronous, 2 workers$",
                     out, re.M), out
    assert re.search(r"^\[async-tree\] workers=2 ", out, re.M), out
    assert second_worker_busy(out) > 0, out


def same_optimum(reference, actual):
    assert abs(float(actual[1]) - float(reference[1])) <= 1e-6 * max(
        1.0, abs(float(reference[1]))), (reference, actual)


# Pairs and integer columns: the asynchronous tree and the -j 1 optimum.
mixed = "benchmark-pure-integer/miblp_20_20_50_0110_15_5"
_, reference = run(mixed, "mip-lp", 1)
out, actual = run(mixed, "mip-lp", 2)
asynchronous(out)
same_optimum(reference, actual)
print("pairs and integer columns, -j 2: asynchronous tree, the -j 1 optimum",
      actual)

# --serial-tree keeps one worker on the same model.
out, actual = run(mixed, "mip-lp", 2, "--serial-tree")
assert re.search(r"^\[parallel\] threads=2 +tree-search=off$", out, re.M), out
assert re.search(r"^  Tree search +serial$", out, re.M), out
assert "[worker-profile]" not in out, out
same_optimum(reference, actual)
print("pairs and integer columns, -j 2 --serial-tree: serial tree")

# A pure-pair model gets the asynchronous tree too.
pure = "benchmark-interdiction/OR10x100-0.50_10.dat-50"
_, reference = run(pure, "lp-lp", 1)
out, actual = run(pure, "lp-lp", 2)
asynchronous(out)
same_optimum(reference, actual)
print("pure-pair model, -j 2: asynchronous tree, same optimum as -j 1")
