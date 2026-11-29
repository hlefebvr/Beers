#!/usr/bin/env python3
"""
CTest helper: which tree a -j 2 run gets.

  * a model with complementarity pairs and integer columns (hp1.dat-100
    under -r mip-lp) gets the asynchronous tree, a second worker processes
    nodes, and the optimum is the -j 1 optimum.  Until 2026-11-27 such a
    model kept the serial tree by default, because the asynchronous tree
    had no tree restarts (issue #82, parallel_tree_search.md);
  * so does a pure-pair model (OR10x100-0.50_10.dat-50 under -r lp-lp);
  * --serial-tree keeps the serial tree.

Whether worker 1 takes a node depends on the scheduler: HiGHS hands a
spawned worker task to the other thread only if the push finds it on the
sleeper stack, so under CPU oversubscription the task can stay queued until
the final taskWait and the tree runs on worker 0 alone (issue #189,
parallel_tree_search.md, "Termination").  Such a run is correct (Optimal, the
-j 1 optimum, w1=0s).  The fan-out check therefore asks for worker 1's busy
time in at least one of FANOUT_ATTEMPTS -j 2 runs; every run must still be
the asynchronous tree at the -j 1 optimum.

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
FANOUT_ATTEMPTS = 5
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
    """The asynchronous tree ran; returns worker 1's busy seconds."""
    assert re.search(r"^\[parallel\] threads=2 +tree-search=on \(async\)$",
                     out, re.M), out
    assert re.search(r"^  Tree search +parallel$", out, re.M), out
    assert re.search(r"^  Tree search +parallel, asynchronous, [0-9]+ workers$",
                     out, re.M), out
    return second_worker_busy(out)


def same_optimum(reference, actual):
    assert abs(float(actual[1]) - float(reference[1])) <= 1e-6 * max(
        1.0, abs(float(reference[1]))), (reference, actual)


def fans_out(instance, mode, reference):
    """-j 2 runs until worker 1 processed nodes (at most FANOUT_ATTEMPTS);
    each one the asynchronous tree at the -j 1 optimum."""
    outs = []
    for _ in range(FANOUT_ATTEMPTS):
        out, actual = run(instance, mode, 2)
        busy = asynchronous(out)
        same_optimum(reference, actual)
        if busy > 0:
            return actual
        outs.append(out)
        print("worker 1 took no node (attempt %d of %d), rerunning"
              % (len(outs), FANOUT_ATTEMPTS))
    assert False, ("worker 1 took no node in %d runs" % FANOUT_ATTEMPTS,
                   outs[-1])


# Pairs and integer columns: the asynchronous tree and the -j 1 optimum.
mixed = "benchmark-interdiction/hp1.dat-100"
_, reference = run(mixed, "mip-lp", 1)
actual = fans_out(mixed, "mip-lp", reference)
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
actual = fans_out(pure, "lp-lp", reference)
print("pure-pair model, -j 2: asynchronous tree, same optimum as -j 1")
