#!/usr/bin/env python3
"""
CTest helper: the free-memory floor (bilevel_min_free_memory) and the
guessed-cutoff sub-MIP call in the asynchronous tree.  Worker 0 runs the
pauses and calls the sub-MIP inline; the other workers keep plunging during
a call and test the floor at each pass of their loop, and their stop ends
the call through the tree's stop flag (issue #288).

The floor stops the solve only while the process holds at least 1 GB, so
the run sets the floor above any machine's memory (it holds from the start)
and loads a helper with LD_PRELOAD (the third argument), which raises the
resident set to 1.2 GB.  The fourth argument says when, and what the run
tests:

  entry        A call that starts with the tree's stop set ends at once,
               without an LP iteration.  The helper (floor_hold.cpp)
               raises the resident set in the calling thread at the call's
               start line and holds the thread until another worker has read
               the floor, latched it and set the tree's stop flag
               (floor_hold.cpp says how it sees that).
               The sub-MIP then starts with the stop set and ends before it
               counts an LP iteration (its presolve poll, its entry check
               and the limit check before its root each end it there, and
               with all three switched off it still counts none), so the
               call reports 0 LP iterations, whatever the machine's speed.  The hold lands after the caller's own check of the
               flag before it builds the sub-MIP (runGuessedCutoffSubMip),
               so that check is not what this case exercises.  The
               polls inside a sub-MIP that is already working are the delay
               case's subject.  The other workers test the floor only while
               they run their loops, and a restart of the tree starts it
               again on one worker until 32 nodes are open; the tree's
               restarts are decided at its pauses, which come every 5 s of
               wall time, so under load one can come just before the call.
               The run switches restarts off (mip_allow_restart=false, which
               gates the stock, the incumbent-triggered and the
               guessed-cutoff restarts), and the script checks that no
               restart of the tree came before the call.  One race is left:
               a worker task the scheduler did not hand over stays queued
               until worker 0 wakes it at the top of its loop, and a call
               that comes before that finds the other scheduler threads
               asleep, so no worker reads the floor and the hold ends at
               its 120 s limit.
  delay <s>    A floor that trips while the call's sub-MIP works ends the
               call promptly: its complementarity root probe polls the
               tree's stop flag (issue #325).  A thread of the helper
               (rss_ballast.cpp) raises the resident set once this script
               has read the call's start line (a trigger file), and the call must end within <s>
               seconds of the moment the ballast was in place.  On mod010
               the stop comes while the sub-MIP is in its root probe, which
               takes about 1.8 s of the call: the delay is 0.1 to 0.3 s on
               an idle machine and stayed under 0.9 s with the solver's four
               threads and two busy loops on two processors, against 1.6 to
               1.7 s for a probe that runs to its end.  This case races a
               floor reading (one per 0.25 s of solve time) against the
               call's work and bounds a wall-clock delay; its ctest entry
               carries the beers_timing label and runs alone.  Holding the
               call inside its sub-MIP instead (at the root probe's entry)
               kept the other threads from their loops in about one run in
               fifteen, with the calling thread holding no mutex.

In both cases:

  * the run stops with "Memory limit reached" and the floor warning;
  * the call ends through the tree's stop flag: it reports fewer sub-MIP LP
    iterations than its limit (allowance minus setup), and neither a better
    point nor a refuted guess (on mod010-0.500000 at seed 9 the first call
    runs to its limit, about 4 000 to 5 000 iterations, and finds nothing);
  * no further call starts.

The solver must not reach 1 GB on its own before the call.  Its resident
set grows with the nodes (the workers' LP start caches), past 1 GB
somewhere between 5 000 and 10 500 nodes, so the call has to start well
before that.  A call needs an incumbent, and on this instance only the tree
finds one: once the tree runs on four workers the node of the first
incumbent depends on their interleaving (at seed 0, from 1 200 to past
10 500 nodes, the later ones under load or after pair restarts).  So the run
uses seed 9, whose tree finds its first incumbent at node 72 while it still
runs serially (the tree goes parallel once 32 nodes are open, at node 104):
that incumbent does not depend on the workers, and the call then starts at
worker 0's first plunge after 50 000 LP iterations, near node 750, with
about 330 MB resident.  The script checks that the first incumbent comes
before the tree goes parallel.  The ctest entry reserves four processors,
so on a smaller machine it runs alone.

usage: check_floor_during_submip.py <beers> <instance-root> <helper.so>
                                    entry | delay <max-stop-delay-seconds>
       (the helper is floor_hold for entry, rss_ballast for delay)
"""
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

solver, root, ballast, mode = (sys.argv[1], Path(sys.argv[2]), sys.argv[3],
                               sys.argv[4])
assert mode in ("entry", "delay"), mode
max_delay = float(sys.argv[5]) if mode == "delay" else None
INSTANCE = root / "benchmark-pure-integer/mod010-0.500000"
START = re.compile(r"^\[guessed-cutoff\] start at work ([0-9]+) node "
                   r"([0-9]+): allowance ([0-9]+) setup ([0-9]+) ")
END = re.compile(r"^\[guessed-cutoff\] at work ([0-9]+) node ([0-9]+): "
                 r"allowance ([0-9]+) setup ([0-9]+) sub-MIP LP iterations "
                 r"([0-9]+) guess \S+ lb \S+ ub_before (\S+) ub_after (\S+) "
                 r"time ([0-9.]+)( infeasible)?$")
FLOOR = re.compile(r"Available memory [0-9]+ MB is below the floor of "
                   r"[0-9]+ MB \(this process holds ([0-9]+) MB\): stopping")
TREE_RESTART = re.compile(r"^(Restarting search from the root node|"
                          r"\[pair-restart\] #[0-9]+ at node [1-9])")

with tempfile.TemporaryDirectory() as tmp:
    env = {k: v for k, v in os.environ.items() if not k.startswith("BEERS_")}
    env["BEERS_ALLOW_MIP_LP"] = "1"
    env["LD_PRELOAD"] = ":".join(
        p for p in (env.get("LD_PRELOAD", ""), ballast) if p)
    args = [solver, "-i", str(INSTANCE), "-r", "mip-lp", "-j", "4",
            "-t", "300", "-V", "--seed", "9",
            "-o", "bilevel_min_free_memory=1e12"]
    report_path = os.path.join(tmp, "report")
    trigger = os.path.join(tmp, "trigger")
    done = os.path.join(tmp, "done")
    if mode == "entry":
        env["FLOOR_HOLD_REPORT"] = report_path
        args += ["-o", "mip_allow_restart=false"]
    else:
        env["RSS_BALLAST_TRIGGER"] = trigger
        env["RSS_BALLAST_DONE"] = done
    p = subprocess.Popen(args, env=env, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT)
    lines = []
    start = None
    t_trigger = None
    for line in p.stdout:
        lines.append(line.rstrip("\n"))
        m = START.match(line)
        if start is None and m:
            if mode == "delay":
                Path(trigger).touch()
            t_trigger = time.monotonic()
            start = m
    code = p.wait(timeout=60)
    t_end = time.monotonic()
    ballast_report = Path(report_path).read_text().splitlines() \
        if os.path.exists(report_path) else []
    # When the ballast was in place (absent if the process already held the
    # target before the trigger: then the floor could trip at once).
    t_done = float(Path(done).read_text()) if os.path.exists(done) else None

out = "\n".join(lines)
# The first incumbent (a row of the node table with a source letter) comes
# while the tree is serial: the node it is found at stays below the node at
# which the first asynchronous tree went parallel.
first_inc = re.search(r"^ [A-Za-z] +([0-9]+) ", out, re.M)
armed = re.search(r"^\[async-tree\] .* armed-at-node=(-?[0-9]+) ", out, re.M)
assert first_inc and armed and \
    0 <= int(first_inc.group(1)) < int(armed.group(1)), (
        "the first incumbent did not come before the tree went parallel",
        first_inc and first_inc.group(1), armed and armed.group(1), out)
assert start, ("no guessed-cutoff call started", out)
report = out.rsplit("Solving report", 1)[-1]
assert re.search(r"^  Tree search +parallel, asynchronous, 4 workers$",
                 out, re.M), out
status = re.search(r"^  Status +(.*)$", report, re.M)
assert status and code == 7 and status.group(1) == "Memory limit reached", (
    code, status and status.group(1), out)
floor = FLOOR.search(out)
assert floor and int(floor.group(1)) >= 1024, ("no floor warning", out)

if mode == "entry":
    # The call ran while the four workers did: no restart of the tree came
    # before it (a restart starts the tree again on one worker).
    before = lines[:next(i for i, l in enumerate(lines) if START.match(l))]
    restart = next((l for l in before if TREE_RESTART.match(l)), None)
    assert restart is None, ("the tree restarted before the call", restart,
                             out)
    # The floor tripped while the ballast held the call.
    assert ballast_report and ballast_report[0].startswith("placed call"), (
        "the ballast was not placed at the call's start", ballast_report, out)
    assert len(ballast_report) > 1 and ballast_report[1] == "latched", (
        "no worker latched the floor while the call was held",
        ballast_report, out)
    # The reading the ballast waited for could trip the floor: after the
    # raise the process held at least the floor's 1 GB gate.
    rss = re.search(r"rss_after_mb ([0-9]+)", ballast_report[0])
    assert rss and int(rss.group(1)) >= 1024, (
        "the ballast left the resident set below the floor's 1024 MB gate",
        ballast_report)

# The trigger call's end line carries the same work as its start line.
first = next(i for i, l in enumerate(lines) if START.match(l) is not None
             and START.match(l).group(1) == start.group(1))
end = next((m for m in map(END.match, lines[first + 1:])
            if m and m.group(1) == start.group(1)), None)
assert end, ("the call logged no end", out)
allowance, setup = int(end.group(3)), int(end.group(4))
iters = int(end.group(5))
assert not end.group(9), ("the call refuted its guess before the stop: "
                          "inconclusive", out)
assert float(end.group(7)) == float(end.group(6)), (
    "the call found a better point before the stop: inconclusive", out)
assert iters < allowance - setup, (
    "the call ran to its LP iteration limit: the floor did not stop it",
    iters, allowance - setup, ballast_report, out)
assert not any(START.match(l) for l in lines[first + 1:]), (
    "a call started after the floor tripped", out)
if mode == "entry":
    # The sub-MIP that starts with the stop set ends before it counts an LP
    # iteration (the call's tally adds the sub-MIP's LP iterations).  Its
    # presolve poll, its entry check and the limit check before its root
    # each end it there, and with all three switched off it still counts
    # none, so this does not tell which check ended it.
    assert iters == 0, (
        "the call spent LP iterations although it started with the stop set",
        iters, ballast_report, out)
    print("call at work", start.group(1), "node", start.group(2),
          "stopped after", iters, "of", allowance - setup,
          "sub-MIP LP iterations in", end.group(8),
          "s (node %s at its end);" % end.group(2),
          "ballast:", "; ".join(ballast_report))
else:
    # The call ends its logged duration after its start line, which the
    # script read at t_trigger (the line is flushed, so at most a pipe's
    # latency late).
    t_call_end = t_trigger + float(end.group(8))
    t_floor = max(t_trigger, t_done) if t_done is not None else t_trigger
    delay = t_call_end - t_floor
    print("call at work", start.group(1), "node", start.group(2),
          "stopped after", iters, "of", allowance - setup,
          "sub-MIP LP iterations in", end.group(8),
          "s (node %s at its end); the ballast was in place %.2f s after "
          "the trigger, the call ended %.3f s after that; the run ended "
          "%.2f s after the trigger" % (
              end.group(2),
              (t_done - t_trigger) if t_done is not None else float("nan"),
              delay, t_end - t_trigger))
    assert delay <= max_delay, (
        "the call ended %.3f s after the floor could trip, more than %.3f s"
        % (delay, max_delay), out)
