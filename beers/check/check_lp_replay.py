#!/usr/bin/env python3
"""LP request dumps (BEERS_LP_DUMP) and their replay (beers-lp-replay).

1. A malformed BEERS_LP_DUMP value is a usage error (exit 1, before the
   instance load).
2. The dump is print-only: a run with dumps of the root LP, tree node LPs,
   cleanup LPs and face LPs agrees with a run without it on status, bounds,
   nodes, LP iterations and synthetic ticks; every selected dump is written
   and carries the in-solver outcome.
3. Round trip: every dump reloads bit-exactly (rewritten bytes equal, the
   native solver holds exactly the dumped model).
4. The Beers LP replay reproduces the in-solver engine answer (status,
   objective, iterations) on every dump whose in-solver engine started from
   the dumped basis on a fresh engine (the node route's first tree solve and
   the cleanup lane's cold first solves); at least one of each is required.
5. The root LP from slack on all four arms (native, native-presolve,
   beers-lp, presolve-beers-lp) agrees on the objective (1e-6 relative).
6. stop:before ends the process at the selected request: the dump is
   written without an outcome.

usage: check_lp_replay.py <beers> <beers-lp-replay> <instance-root> <work-dir>
"""
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

solver, replay, root, work = sys.argv[1:5]
INSTANCE = "benchmark-mixed-integer/bmilplib_110_10"
FIELDS = ("Status", "Primal bound", "Dual bound", "Nodes", "LP iterations",
          "Synthetic ticks")
base_env = {k: v for k, v in os.environ.items() if k != "BEERS_LP_DUMP"}
work = Path(work)
shutil.rmtree(work, ignore_errors=True)
work.mkdir(parents=True)


def run(extra, check=True):
    args = [solver, "-i", str(Path(root) / INSTANCE), "-t", "60", "-j", "1",
            "-V"]
    proc = subprocess.run(args, env=dict(base_env, **extra), text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          timeout=300)
    if check and proc.returncode:
        raise AssertionError(f"failed ({proc.returncode}): {extra}\n{proc.stdout}")
    return proc


def outcome(text):
    out = {}
    for name in FIELDS:
        found = re.findall(rf"^\s*{name}\s+(\S.*?)\s*$", text, re.M)
        assert found, f"no {name} line"
        out[name] = found[-1]
    return out


def replay_run(args):
    proc = subprocess.run([replay] + args, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=600)
    return proc.returncode, proc.stdout


# 1. Malformed values.
for bad in ("", str(work), f"{work},tree", f"{work},tree:0",
            f"{work},tree:5-2", f"{work},nodes:1", f"{work}/missing,root:1",
            f"{work},tree:%0", f"{work},tree:all,stop:after"):
    proc = run({"BEERS_LP_DUMP": bad}, check=False)
    assert proc.returncode == 1 and "BEERS_LP_DUMP" in proc.stdout, \
        f"value {bad!r}: exit {proc.returncode}\n{proc.stdout}"
print("malformed values: usage errors")

# 2. Print-only, dumps written.
dumps = work / "dumps"
dumps.mkdir()
spec = f"{dumps},root:1,tree:1-20,cleanup:1-80,face:1-20"
plain = outcome(run({}).stdout)
dumped = run({"BEERS_LP_DUMP": spec})
assert outcome(dumped.stdout) == plain, (outcome(dumped.stdout), plain)
files = sorted(dumps.glob("*.blpd"))
classes = {f.name.split("-")[0] for f in files}
for need in ("root", "tree", "cleanup"):
    assert need in classes, f"no {need} dump: {[f.name for f in files]}"
written = len(re.findall(r"^BEERS_LP_DUMP: wrote ", dumped.stdout, re.M))
assert written == len(files), (written, len(files))
print(f"print-only: {plain}; {len(files)} dumps ({sorted(classes)})")

# 3. Round trip, and every dump complete with an outcome.
code, text = replay_run([str(f) for f in files] + ["--roundtrip", "--arms", "native"])
assert code == 0, text
ok = re.findall(r"^LPREPLAY_ROUNDTRIP .* ok=1$", text, re.M)
assert len(ok) == len(files), text
assert not re.search(r"^LPREPLAY_DUMP .*(outcome=no|complete=0)", text, re.M), text
print(f"round trip: {len(ok)} of {len(files)} bit-exact")

# 4. In-solver engine answers reproduced.
code, text = replay_run([str(f) for f in files] +
                        ["--arms", "beers-lp", "--expect-captured"])
assert code == 0, text
node = re.findall(r"^LPREPLAY_CAPTURED .*comparable=1 route=node .* ok=1$", text, re.M)
lane = re.findall(r"^LPREPLAY_CAPTURED .*comparable=1 route=lane .* ok=1$", text, re.M)
lane_iters = [int(m) for m in re.findall(
    r"^LPREPLAY_CAPTURED .*route=lane .*iterations=(\d+)/", text, re.M)]
assert node and lane and max(lane_iters) > 0, text
print(f"in-solver answers reproduced: {len(node)} node, {len(lane)} lane "
      f"(up to {max(lane_iters)} iterations)")

# 5. Root LP from slack, all four arms agree.
code, text = replay_run([str(dumps / "root-1.blpd"), "--start", "slack", "--agree"])
assert code == 0, text
arms = re.findall(r"^LPREPLAY .* arm=(\S+) status=Optimal", text, re.M)
assert sorted(arms) == sorted(["native", "native-presolve", "beers-lp",
                               "presolve-beers-lp"]), text
assert re.search(r"^LPREPLAY_AGREE .*definitive=4 of=4 .* ok=1$", text, re.M), text
print("root LP: four arms Optimal, objectives agree")

# 6. stop:before.
stop = work / "stop"
stop.mkdir()
proc = run({"BEERS_LP_DUMP": f"{stop},root:1,stop:before"}, check=False)
assert proc.returncode == 0 and "stopping the process before" in proc.stdout, proc.stdout
assert "Primal bound" not in proc.stdout, proc.stdout
code, text = replay_run([str(stop / "root-1.blpd"), "--arms", "native"])
assert code == 0 and re.search(r"^LPREPLAY_DUMP .*outcome=no .*complete=0", text, re.M), text
print("stop:before: dump written, process stopped before the solve")
