#!/usr/bin/env python3
"""
CTest helper: in the asynchronous tree the workers' test of the free-memory
floor (mip_min_free_memory) ends a running guessed-cutoff sub-MIP call
(issue #288).

Worker 0 runs the pauses and calls the guessed-cutoff sub-MIP inline; the
other workers keep plunging during a call and test the floor at each pass
of their loop.  The floor stops the solve only while the process holds at
least 1 GB, so the run sets the floor above any machine's memory (it holds
from the start) and loads rss_ballast with LD_PRELOAD, which raises the
solver's resident set to 1.2 GB when a trigger file appears.  The script
creates that file when -V logs the start of the first call, so the floor
trips while the call runs:

  * the run stops with "Memory limit reached" and the floor warning;
  * the call ends through the tree's stop flag: it reports fewer sub-MIP LP
    iterations than its limit (allowance minus setup), and neither a better
    point nor a refuted guess (on mod010-0.500000 the first call runs to its
    limit, about 18 000 iterations in 5 s at four threads, and finds
    nothing);
  * no further call starts.

The trigger is a log line, not a time, so the outcome depends on machine
speed only through two margins.  The stop has to reach the call within its
run, which takes the ballast's page faults, at most 0.25 s to the next floor
reading and the call's next limit check (measured: under 0.5 s of a 5 s
call).  And the solver must not reach 1 GB on its own before the call: it
holds about 450 MB at the call's start (node 3 200) and grows past 1 GB
only during the call, both counted in nodes, not seconds.  The ctest entry
reserves four processors, so on a smaller machine it runs alone.

With a fourth argument, a bound in seconds, the script also bounds the stop
delay: the time from the moment the ballast has raised the resident set
(rss_ballast writes it to RSS_BALLAST_DONE) to the end of the call, which
the call's start line and its logged duration give.  The floor stops the
solve at the next reading (at most 0.25 s of solve time later) by a worker
at the top of its loop; the call then has to see the stop.  On mod010 the
stop comes while the sub-MIP is in its complementarity root probe, which
takes about 1.8 s of the call and polls the tree's stop flag (issue #325):
the delay is about 0.1 s, against 1.6 to 1.7 s for a probe that runs to its
end.

usage: check_floor_during_submip.py <beers> <instance-root> <rss_ballast.so>
                                    [max-stop-delay-seconds]
"""
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

solver, root, ballast = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
max_delay = float(sys.argv[4]) if len(sys.argv) > 4 else None
INSTANCE = root / "benchmark-pure-integer/mod010-0.500000"
START = re.compile(r"^\[guessed-cutoff\] start at work ([0-9]+) node "
                   r"([0-9]+): allowance ([0-9]+) setup ([0-9]+) ")
END = re.compile(r"^\[guessed-cutoff\] at work ([0-9]+) node ([0-9]+): "
                 r"allowance ([0-9]+) setup ([0-9]+) sub-MIP LP iterations "
                 r"([0-9]+) guess \S+ lb \S+ ub_before (\S+) ub_after (\S+) "
                 r"time ([0-9.]+)( infeasible)?$")
FLOOR = re.compile(r"Available memory [0-9]+ MB is below the floor of "
                   r"[0-9]+ MB \(this process holds ([0-9]+) MB\): stopping")

with tempfile.TemporaryDirectory() as tmp:
    trigger = os.path.join(tmp, "trigger")
    done = os.path.join(tmp, "done")
    env = {k: v for k, v in os.environ.items() if not k.startswith("BEERS_")}
    env["BEERS_ALLOW_MIP_LP"] = "1"
    env["RSS_BALLAST_TRIGGER"] = trigger
    env["RSS_BALLAST_DONE"] = done
    env["LD_PRELOAD"] = ":".join(
        p for p in (env.get("LD_PRELOAD", ""), ballast) if p)
    args = [solver, "-i", str(INSTANCE), "-r", "mip-lp", "-j", "4",
            "-t", "300", "-V",
            "--highs-option", "mip_min_free_memory=1e12"]
    p = subprocess.Popen(args, env=env, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT)
    lines = []
    start = None
    t_trigger = None
    for line in p.stdout:
        lines.append(line.rstrip("\n"))
        m = START.match(line)
        if start is None and m:
            Path(trigger).touch()
            t_trigger = time.monotonic()
            start = m
    code = p.wait(timeout=60)
    t_end = time.monotonic()
    # When the ballast was in place (absent if the process already held the
    # target before the trigger: then the floor could trip at once).
    t_done = None
    if os.path.exists(done):
        t_done = float(Path(done).read_text())

out = "\n".join(lines)
assert start, ("no guessed-cutoff call started", out)
report = out.rsplit("Solving report", 1)[-1]
assert re.search(r"^  Tree search +parallel, asynchronous, 4 workers$",
                 out, re.M), out
status = re.search(r"^  Status +(.*)$", report, re.M)
assert status and code == 7 and status.group(1) == "Memory limit reached", (
    code, status and status.group(1), out)
floor = FLOOR.search(out)
assert floor and int(floor.group(1)) >= 1024, ("no floor warning", out)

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
    iters, allowance - setup, out)
assert not any(START.match(l) for l in lines[first + 1:]), (
    "a call started after the floor tripped", out)
# The call ends its logged duration after its start line, which the script
# read at t_trigger (the line is flushed, so at most a pipe's latency late).
t_call_end = t_trigger + float(end.group(8))
t_floor = max(t_trigger, t_done) if t_done is not None else t_trigger
delay = t_call_end - t_floor
print("call at work", start.group(1), "node", start.group(2), "stopped after",
      iters, "of", allowance - setup, "sub-MIP LP iterations in",
      end.group(8), "s (node %s at its end); the ballast was in place %.2f s "
      "after the trigger, the call ended %.3f s after that; the run ended "
      "%.2f s after the trigger" % (
          end.group(2),
          (t_done - t_trigger) if t_done is not None else float("nan"),
          delay, t_end - t_trigger))
if max_delay is not None:
    assert delay <= max_delay, (
        "the call ended %.3f s after the floor could trip, more than %.3f s"
        % (delay, max_delay), out)
