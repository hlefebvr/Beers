#!/usr/bin/env python3
"""
CTest helper: the heuristic hook's node call point keeps firing once the
parallel tree has more than one worker (issue #102).

With more than one worker every dive runs under the parallel lock, where the
hook cannot run; the workers defer their cadence points (the newest 16 are
kept) and the main thread replays them at the next sync
(parallel_tree_search.md, "The node-heuristic hook").  Before the fix the
hook saw only the node points of the serial phase before the workers
existed.  BEERS_PADM_DEBUG prints one `[padm-node-debug] node query` line
per node call of the hook, -V the `[node-hook]` counts of the deferral.
BEERS_TEST_PADM_NODE_FREQ=1 publishes every evaluated open node and
BEERS_NODE_HEUR_START=0 drops the warm-up.  Both modes run -r lp-lp.

  async    -j 2: the asynchronous tree, under a node limit.  Its pauses
           come with a buffered worker solution or the 5 s WALL heartbeat
           (a constant, no knob).  BEERS_TICKS_PER_SEC=1e6 starves the
           root's tick budgets: the root takes about a second and leaves a
           weak incumbent (6628.8 against 6616.9 at the default rate), so
           the workers improve it in the tree: first between nodes 229
           and 355 (102 runs), well after the ramp at node 25 and far below
           the 2000-node limit, then again at nodes 508-1948 (idle: 229 and
           1863 or 1944).  Each such solution pauses the loop with a full
           queue, and one such pause is what the test needs.  Those pauses
           depend on nodes, not on wall time: 1000-node runs with a 4.5 s
           tree paused without a heartbeat.  A slow or busy machine only
           stretches the tree's wall time and adds heartbeat pauses (more
           replays, still at most 16 per sync; observed 48 replayed idle,
           32-64 busy).  The -t limit is a hang guard only.  Before, a 20 s
           wall limit ended the run: on a busy machine the root used it up
           and the tree got less than one heartbeat (issue #116).
  The mode uses mod010-0.500000 (a pure-pair model).
  barrier  -j 2: the barrier loop, which runs a model whose presolved KKT
           model has no complementarity pairs, under a node limit:
           synth_barrier_mkp under -r mip-lp, a leader of 70 binaries in
           five correlated knapsack rows over a follower without rows,
           which the bilevel presolve resolves; the root heuristics are
           off (root PADM would solve the leader problem at the root).  Under -r mip-lp a leader with
           integer columns gets the node heuristics since issue #104, so
           the hook is installed.  The loop ramps its workers at once.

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
           BEERS_TEST_PADM_NODE_FREQ="1", BEERS_ALLOW_MIP_LP="1")
INSTANCE = {"async": ("benchmark-pure-integer/mod010-0.500000", "lp-lp"),
            "barrier": ("synthetic/synth_barrier_mkp", "mip-lp")}
CAP = 16  # beers::mip::UserSolutionState::kMaxDeferredNodeQueries
CALL_RE = re.compile(r"^\[padm-node-debug\] node query", re.M)
HOOK_RE = re.compile(r"^\[node-hook\] deferred node points: buffered=(\d+) "
                     r"evicted=(\d+) replayed=(\d+) discarded=(\d+) "
                     r"unreplayed=(\d+) syncs=(\d+) max-per-sync=(\d+)$", re.M)
FIELDS = ("buffered", "evicted", "replayed", "discarded", "unreplayed",
          "syncs", "max_per_sync")


def run(threads, *args, env=None, codes=(0, 3, 8)):
    # 3: the time limit, 8: the node limit
    instance, relax = INSTANCE[mode]
    p = subprocess.run([solver, "-i", str(root / instance), "-r", relax,
                        "-j", str(threads), "-V", *args],
                       env=dict(ENV, **(env or {})), text=True,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       timeout=300)
    assert p.returncode in codes, p.stdout
    return p.stdout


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
    d = dict(zip(FIELDS, map(int, h.groups())))
    # one sync replays at most the queue, newest points only
    assert 0 < d["max_per_sync"] <= CAP, d
    assert d["replayed"] <= CAP * d["syncs"], d
    assert d["buffered"] == (d["evicted"] + d["replayed"] + d["discarded"]
                             + d["unreplayed"]), d
    # every replayed point is one node call of the hook; the serial phase's
    # calls come on top
    assert calls(out) >= d["replayed"], (calls(out), d)
    return d


if mode == "async":
    env = {"BEERS_TICKS_PER_SEC": "1e6"}
    out1 = run(1, "-t", "120", "-o", "mip_max_nodes=200", env=env)
    control(out1)
    out2 = run(2, "-t", "240", "-o", "mip_max_nodes=2000", env=env)
    d = deferred(out2, "asynchronous")
    pauses = re.search(r"^\[async-tree\] .* pauses=(\d+)", out2, re.M)
    assert pauses and int(pauses.group(1)) >= 1, out2
    # A pause after the ramp replays a full queue (observed: 32-64 replayed
    # over 3-5 syncs, 24 serial calls; before the fix the -j 2 run made only
    # the serial phase's calls and printed no [node-hook] line).
    assert d["replayed"] >= CAP, d
    print(f"async: -j 1 {calls(out1)} node calls; -j 2 {calls(out2)} node "
          f"calls, {pauses.group(1)} pauses, {d}")
elif mode == "barrier":
    env = {"BEERS_TICKS_PER_SEC": "1e6"}
    # without the root heuristics: root PADM's MIP first block is the whole
    # leader problem here and would close the tree at the root; node PADM
    # (the hook) stays on
    off = ("-o", "bilevel_root_heuristics=off")
    out1 = run(1, "-t", "120", "-o", "mip_max_nodes=600", *off, env=env)
    control(out1)
    out2 = run(2, "-t", "120", "-o", "mip_max_nodes=2000", *off, env=env)
    d = deferred(out2, "barrier loop")
    assert d["syncs"] >= 3, d
    assert d["replayed"] >= 2 * CAP, d
    print(f"barrier: -j 1 {calls(out1)} node calls; -j 2 {calls(out2)} node "
          f"calls, {d}")
else:
    sys.exit(f"unknown mode {mode}")
