#!/usr/bin/env python3
"""
CTest helper: which tree a -j 2 run gets.

  * a model with complementarity pairs and integer columns (hp1.dat-100
    under -r mip-lp) keeps the serial tree by default and finds the -j 1
    optimum.  Node counts are not compared: the parallel root phases still
    run at -j 2 and can change the trajectory (determinism.md);
  * the same model with --parallel-tree gets the asynchronous tree, and a
    second worker processes nodes;
  * a pure-pair model (OR10x100-0.50_10.dat-50 under -r lp-lp) gets the
    asynchronous tree by default, a second worker processes nodes, and the
    optimum is the -j 1 optimum.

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
    assert re.search(r"^  Tree search +parallel, asynchronous, [0-9]+ workers$",
                     out, re.M), out
    assert second_worker_busy(out) > 0, out


# Pairs and integer columns: the serial tree and the -j 1 optimum.
mixed = "benchmark-interdiction/hp1.dat-100"
_, reference = run(mixed, "mip-lp", 1)
out, actual = run(mixed, "mip-lp", 2)
assert re.search(r"^\[parallel\] threads=2 +tree-search=off \(serial: pairs "
                 r"and integer columns; the parallel tree has no restarts yet\)$",
                 out, re.M), out
assert re.search(r"^  Tree search +serial: pairs and integer columns$",
                 out, re.M), out
assert "[worker-profile]" not in out, out
assert actual[1] == reference[1], (reference, actual)
print("pairs and integer columns, -j 2: serial tree, the -j 1 optimum", actual)

# An explicit request keeps the parallel tree on the same model.
out, actual = run(mixed, "mip-lp", 2, "--parallel-tree")
assert re.search(r"^  Tree search +parallel \(requested\)$", out, re.M), out
asynchronous(out)
assert actual[1] == reference[1], (reference, actual)
print("pairs and integer columns, -j 2 --parallel-tree: asynchronous tree")

# A pure-pair model keeps the asynchronous tree by default.
pure = "benchmark-interdiction/OR10x100-0.50_10.dat-50"
_, reference = run(pure, "lp-lp", 1)
out, actual = run(pure, "lp-lp", 2)
asynchronous(out)
assert abs(float(actual[1]) - float(reference[1])) <= 1e-6 * max(
    1.0, abs(float(reference[1]))), (reference, actual)
print("pure-pair model, -j 2: asynchronous tree, same optimum as -j 1")
