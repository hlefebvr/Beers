#!/usr/bin/env python3
"""
CTest helper: the asynchronous tree's worker queues count in the tree
memory accounting (issue #188).

At -j 2 the open nodes of a pair model live in the workers' live and
public queues, not in the main queue.  The solving report's "Open nodes"
line and the tree memory limit (bilevel_max_tree_memory) must see them:

  * at a node limit the report shows the frontier the queues hold, not 0;
  * a low bilevel_max_tree_memory stops the run with "Memory limit reached",
    and the estimate in the warning holds more than the LP solver state
    (before, the queues added nothing, so the two were equal), with the
    frontier in the report.  The -j 1 run stops the same way (control).

usage: check_async_tree_memory.py <beers> <instance-root>
"""
import os
import re
import subprocess
import sys
from pathlib import Path

solver, root = sys.argv[1], Path(sys.argv[2])
ENV = {k: v for k, v in os.environ.items() if not k.startswith("BEERS_")}
# The model runs the internal mip-lp relaxation (solver_options.md).
ENV["BEERS_ALLOW_MIP_LP"] = "1"
INSTANCE = root / "benchmark-interdiction/OR10x500-0.50_6.dat-0"
OPEN = re.compile(r"^  Open nodes +([0-9]+) \(([0-9]+) stored changes.*; "
                  r"([0-9.]+) MB, peak ([0-9.]+) MB\)$", re.M)
WARN = re.compile(r"Open-node storage estimate ([0-9.e+]+) MB \(of it LP "
                  r"solver state ([0-9.e+]+) MB\) reached bilevel_max_tree_memory")


def run(threads, *options):
    args = [solver, "-i", str(INSTANCE), "-r", "mip-lp", "-j", str(threads),
            "-t", "120", "-V",
            # the pair tree is under test, not the exact strong-duality
            # formulation
            "-o", "bilevel_sd_exact_row=off"]
    for o in options:
        args += ["-o", o]
    p = subprocess.run(args, env=ENV, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=300)
    out = p.stdout
    report = out.rsplit("Solving report", 1)[-1]
    status = re.search(r"^  Status +(.*)$", report, re.M)
    assert status, out
    m = OPEN.search(report)
    assert m, out
    return p.returncode, status.group(1), out, (int(m.group(1)),
                                                int(m.group(2)),
                                                float(m.group(3)))


def asynchronous(out):
    assert re.search(r"^  Tree search +parallel, asynchronous, [0-9]+ workers$",
                     out, re.M), out


# Node limit: the frontier the worker queues hold at the stop.
code, status, out, (nodes, changes, mb) = run(2, "mip_max_nodes=5000")
asynchronous(out)
assert code == 8 and status == "Solution limit reached", (code, status, out)
assert nodes > 0 and changes > 0, ("no frontier in the report", out)
print("node limit, -j 2: open nodes", nodes, "stored changes", changes,
      "MB", mb)

# Memory limit, with the -j 1 control first.
LIMIT = "bilevel_max_tree_memory=60"
for threads in (1, 2):
    code, status, out, (nodes, changes, mb) = run(threads, LIMIT)
    if threads > 1:
        asynchronous(out)
    assert code == 7 and status == "Memory limit reached", (code, status, out)
    w = WARN.search(out)
    assert w, out
    estimate, lp_state = float(w.group(1)), float(w.group(2))
    assert estimate > lp_state, ("the open-node queues add nothing to the "
                                 "estimate", estimate, lp_state, out)
    assert nodes > 0 and changes > 0, ("no frontier in the report", out)
    print("memory limit, -j", threads, ": estimate", estimate, "MB, LP state",
          lp_state, "MB, open nodes", nodes, "MB", mb)
