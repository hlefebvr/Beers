#!/usr/bin/env python3
"""
CTest helper: the heuristic hook's node call point keeps firing once the
parallel tree has more than one worker (issue #102).

With more than one worker every dive runs under the parallel lock, where the
hook cannot run; the workers defer their cadence points and the main thread
replays them at the next sync (parallel_tree_search.md, "The node-heuristic
hook").  Before the fix the hook saw only the node points of the serial
pre-phase.  BEERS_PADM_DEBUG prints one `[padm-node-debug] node query` line
per node call of the hook, -V the `[node-hook]` counts of the deferral.
BEERS_TEST_PADM_NODE_FREQ=1 publishes every evaluated open node and
BEERS_NODE_HEUR_START=0 drops the warm-up, so the short runs below make
calls at all.

  async    OR10x100-0.50_10.dat-50 under -r lp-lp (pure pairs): the
           asynchronous tree at -j 2, a second worker processes nodes, the
           pauses replay deferred points, the -j 1 optimum;
  barrier  mod010-0.500000 under -r lp-lp at -j 2 with
           mip_search_simulate_concurrency (the barrier loop on a pair model,
           its rounds run one after the other, so the run is repeatable)
           under a node limit: more than one worker, the round tops replay
           deferred points.

Each mode has a -j 1 control: node calls, and nothing deferred.

usage: check_node_hook_parallel.py <async|barrier> <beers> <instance-root>
"""
import os
import re
import subprocess
import sys
from pathlib import Path

mode, solver, root = sys.argv[1], sys.argv[2], Path(sys.argv[3])
ENV = {k: v for k, v in os.environ.items() if not k.startswith("BEERS_")}
ENV.update(BEERS_PADM_DEBUG="1", BEERS_NODE_HEUR_START="0",
           BEERS_TEST_PADM_NODE_FREQ="1")
CALL_RE = re.compile(r"^\[padm-node-debug\] node query", re.M)
HOOK_RE = re.compile(r"^\[node-hook\] deferred node points: buffered=(\d+) "
                     r"replayed=(\d+) dropped=(\d+) unreplayed=(\d+)$", re.M)


def run(instance, threads, *args, codes=(0,)):
    p = subprocess.run([solver, "-i", str(root / instance), "-r", "lp-lp",
                        "-j", str(threads), "-t", "120", "-V", *args],
                       env=ENV, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=300)
    assert p.returncode in codes, p.stdout
    report = p.stdout.rsplit("Solving report", 1)[-1]
    m = re.search(r"^  Primal bound +(\S+)$", report, re.M)
    assert m, p.stdout
    return p.stdout, float(m.group(1))


def calls(out):
    return len(CALL_RE.findall(out))


def control(out):
    """-j 1: the hook gets node calls, nothing is deferred."""
    assert calls(out) > 0, out
    assert not HOOK_RE.search(out), out


def deferred(out, tree):
    """-j 2: the named tree with a busy second worker, replayed points."""
    m = re.search(r"^  Tree search +parallel, " + tree + r", ([0-9]+) workers$",
                  out, re.M)
    assert m and int(m.group(1)) > 1, out
    w1 = re.search(r"^\[worker-profile\] .* w1=([0-9.e+-]+)s", out, re.M)
    assert w1 and float(w1.group(1)) > 0, out
    h = HOOK_RE.search(out)
    assert h, ("no deferred node points", out)
    buffered, replayed, dropped, left = map(int, h.groups())
    assert replayed > 0, out
    assert buffered >= replayed, out
    # every replayed point is one node call of the hook; the calls of the
    # serial phase before the workers existed come on top
    assert calls(out) >= replayed, (calls(out), replayed)
    return replayed


if mode == "async":
    inst = "benchmark-interdiction/OR10x100-0.50_10.dat-50"
    out1, ref = run(inst, 1)
    control(out1)
    out2, obj = run(inst, 2)
    replayed = deferred(out2, "asynchronous")
    # Before the fix: 59 of ~1000 (the serial phase).  The pauses come with
    # the incumbents the workers find, so the points deferred after the last
    # one are never replayed (~330 here).
    assert calls(out2) >= 0.25 * calls(out1), (calls(out1), calls(out2))
    # within the default relative gap tolerance (1e-4)
    assert abs(obj - ref) <= 1e-4 * max(1.0, abs(ref)), (ref, obj)
    print(f"async: -j 1 {calls(out1)} node calls; -j 2 {calls(out2)} node "
          f"calls, {replayed} replayed at pauses; objective {obj} = {ref}")
elif mode == "barrier":
    inst = "benchmark-pure-integer/mod010-0.500000"
    args = ("--highs-option", "mip_search_simulate_concurrency=true",
            "--highs-option", "mip_max_nodes=600")
    # 4: the node limit
    out1, _ = run(inst, 1, *args, codes=(0, 4))
    control(out1)
    out2, _ = run(inst, 2, *args, codes=(0, 4))
    replayed = deferred(out2, "barrier loop")
    # Before the fix: 185 of 474 (the calls before the ramp armed).
    assert calls(out2) >= 0.6 * calls(out1), (calls(out1), calls(out2))
    print(f"barrier: -j 1 {calls(out1)} node calls; -j 2 {calls(out2)} node "
          f"calls, {replayed} replayed at round tops")
else:
    sys.exit(f"unknown mode {mode}")
