#!/usr/bin/env python3
"""Face-canonical LP lane: print-only statistics and the start rule.

1. BEERS_FACE_CANON_STATS is print-only: a face run
   (mip_complementarity_branching_point=face) with and without it must
   agree on status, bounds, nodes, LP iterations, synthetic ticks and the
   lambda-probe fingerprint.
2. The start rule (a face solve after a jump, or after a dive that moved
   the face, starts from the node's basis with primal simplex) must fire
   (node_starts > 0), on the pinlp cleanup lane as the engine's cold
   primal start (PIN_CLEANUP primal_starts > 0, unless the environment
   turns the lane off) and with the native face LP (BEERS_PIN_FACE_LP=0),
   and reach the reference optimum.

usage: check_face_lane.py <beers> <instance-root> <reference_optima>
"""
import os
import re
import subprocess
import sys
from pathlib import Path

solver, root, refs = sys.argv[1:4]
INSTANCE = "benchmark-interdiction/general20-20-10-20-20-4"
base_env = {k: v for k, v in os.environ.items()
            if not k.startswith("HBS_FACE_CANON") and
            not k.startswith("BEERS_PIN_FACE")}
base_env.update({"BEERS_LAMBDA_PROBE_STATS": "1",
                 "BEERS_PIN_NODE_LP_REPORT": "1"})
FIELDS = ("Status", "Primal bound", "Dual bound", "Nodes", "LP iterations",
          "Synthetic ticks")


def run(extra):
    args = [solver, "-i", str(Path(root) / INSTANCE), "-t", "60", "-j", "1",
            "-r", "lp-lp", "--highs-option",
            "mip_complementarity_branching_point=face"]
    proc = subprocess.run(args, env=dict(base_env, **extra), text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          timeout=300)
    if proc.returncode:
        raise AssertionError(f"failed ({proc.returncode}): {extra}\n{proc.stdout}")
    return proc.stdout


def outcome(text):
    out = {}
    for name in FIELDS:
        found = re.findall(rf"^\s*{name}\s+(\S.*?)\s*$", text, re.M)
        assert found, (name, text)
        out[name] = found[-1]
    fp = re.findall(r"fingerprint (\w+)", text)
    assert fp, text
    out["fingerprint"] = fp[-1]
    return out


def lane_counter(text, name):
    found = re.findall(rf"^\[face-canon-lane\] .*?\b{name} (\d+)", text, re.M)
    assert found, (name, text)
    return int(found[-1])


reference = None
for line in Path(refs).read_text().splitlines():
    parts = line.split()
    if len(parts) == 2 and parts[0] == Path(INSTANCE).name:
        reference = float(parts[1])
assert reference is not None

plain = run({})
stats = run({"BEERS_FACE_CANON_STATS": "1"})
assert outcome(plain) == outcome(stats), (outcome(plain), outcome(stats))

for arm, extra in (("lane", {}), ("native", {"BEERS_PIN_FACE_LP": "0"})):
    text = stats if arm == "lane" else run({"BEERS_FACE_CANON_STATS": "1",
                                            **extra})
    got = outcome(text)
    assert got["Status"] == "Optimal", (arm, got)
    primal = float(got["Primal bound"])
    assert abs(primal - reference) <= 1e-5 * max(1.0, abs(reference)), (
        arm, primal, reference)
    assert lane_counter(text, "node_starts") > 0, (arm, text)
    lane_on = all(os.environ.get(k, "1") != "0"
                  for k in ("BEERS_PIN_NODE_LP", "BEERS_PIN_CLEANUP"))
    if arm == "lane" and lane_on:
        starts = re.findall(r"primal_starts=(\d+)", text)
        assert starts and max(int(s) for s in starts) > 0, text
    print(f"{arm}: node_starts {lane_counter(text, 'node_starts')} {got}")
print(f"identity: {outcome(plain)}")
