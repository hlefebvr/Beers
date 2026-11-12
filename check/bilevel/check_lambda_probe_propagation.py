#!/usr/bin/env python3
"""Prove the probe-propagation speedups fire and keep solves bit-identical.

HBS_PROP_ROW_SKIP (range pre-test in propagateRowUpper/Lower),
HBS_PROP_ROW_SKIP_REL (its relative-improvement clause),
HBS_PROP_ROW_INF_SKIP (the pre-test of a one-infinity side's infinite
entry), HBS_PROP_ROW_BOTH
(both sides of a row in one scan), HBS_PROP_FUSED_CAPACITY (capacity
threshold computed in the propagation scan) and HBS_LAMBDA_PROBE_DUAL_FIRST
(activity-free candidate pre-filter of the lambda-side probe) only skip work
whose result is known.  Full solves
with all gates on (default), each gate off, all off and the two shadows must
agree on status, bounds, nodes, LP iterations, synthetic ticks and every
HBS_LAMBDA_PROBE_STATS decision counter including the probe fingerprint.  The
shadows must report checks and no mismatch, the pre-test must skip entries
(more of them with the relative clause),
the pre-filter must rule out pairs, and the probe must have pinned on the
first instance.  A plain MIP solved with the `highs` binary checks the shared
propagation path outside the bilevel layer.

usage: check_lambda_probe_propagation.py <highs-bilevel> <highs> \
           <instance-root> <plain-mip.mps>
"""
import os
import re
import subprocess
import sys
from pathlib import Path

solver, highs, root, plain_mip = sys.argv[1:5]
GATES = ("HBS_PROP_ROW_SKIP", "HBS_PROP_ROW_SKIP_REL", "HBS_PROP_ROW_INF_SKIP",
         "HBS_PROP_ROW_BOTH",
         "HBS_PROP_FUSED_CAPACITY", "HBS_LAMBDA_PROBE_DUAL_FIRST")
base_env = {k: v for k, v in os.environ.items()
            if not k.startswith("HBS_PROP_") and not k.startswith("HBS_LAMBDA_PROBE")}
base_env["HBS_LAMBDA_PROBE_STATS"] = "1"

ARMS = {
    "on": {},
    "all-off": {g: "0" for g in GATES},
    "row-skip-shadow": {"HBS_PROP_ROW_SKIP_SHADOW": "1"},
    "row-skip-shadow-norel": {"HBS_PROP_ROW_SKIP_SHADOW": "1",
                              "HBS_PROP_ROW_SKIP_REL": "0"},
    "fused-capacity-shadow": {"HBS_PROP_FUSED_CAPACITY_SHADOW": "1"},
}
for g in GATES:
    ARMS[g.lower() + "-off"] = {g: "0"}


def run(args, extra):
    proc = subprocess.run(args, env=dict(base_env, **extra), text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          timeout=300)
    if proc.returncode:
        raise AssertionError(f"command failed ({proc.returncode}): "
                             f"{' '.join(args)}\n{proc.stdout}")
    return proc.stdout


def outcome(text, fields):
    out = {}
    for name in fields:
        found = re.findall(rf"^\s*{name}\s+(\S.*?)\s*$", text, re.M)
        assert found, (name, text)
        out[name] = found[-1]
    stats = re.findall(r"^\[lambda-probe-stats\] (.*)$", text, re.M)
    if stats:
        # the wall time and the pre-filter count are the only fields that may
        # differ between arms
        out["probe"] = re.sub(r" time \S+| prefiltered \d+", "", stats[-1])
    return out


def opt_counter(text, tag, name):
    found = re.search(rf"\[{tag}\] .*?\b{name} (\d+)", text)
    return int(found.group(1)) if found else 0


def counter(text, tag, name):
    found = re.search(rf"\[{tag}\] .*?\b{name} (\d+)", text)
    assert found, (tag, name, text)
    return int(found.group(1))


BILEVEL_FIELDS = ("Status", "Primal bound", "Dual bound", "Nodes",
                  "LP iterations", "Synthetic ticks")
cases = [
    ("benchmark-interdiction/general20-20-10-20-20-4", "lp-lp", True),
    ("benchmark-mixed-integer/bmilplib_110_10", "lp-lp", False),
    ("benchmark-pure-integer/T1-6-2", "mip-lp", False),
]
for rel, mode, needs_pins in cases:
    instance = str(Path(root) / rel)
    args = [solver, "-i", instance, "-t", "60", "-j", "1", "-r", mode]
    texts = {arm: run(args, env) for arm, env in ARMS.items()}
    ref = outcome(texts["on"], BILEVEL_FIELDS)
    for arm, text in texts.items():
        got = outcome(text, BILEVEL_FIELDS)
        assert got == ref, (rel, arm, got, ref)
    shadow = texts["row-skip-shadow"]
    assert counter(shadow, "prop-row-skip-shadow", "tests") > 0, shadow
    assert counter(shadow, "prop-row-skip-shadow", "would-skip") > 0, shadow
    assert counter(shadow, "prop-row-skip-shadow", "mismatches") == 0, shadow
    # the one-infinity pre-test prints only once it has run
    assert opt_counter(shadow, "prop-row-inf-skip-shadow", "mismatches") == 0, shadow
    if needs_pins:
        assert counter(shadow, "prop-row-inf-skip-shadow", "would-skip") > 0, shadow
    norel = texts["row-skip-shadow-norel"]
    assert counter(norel, "prop-row-skip-shadow", "mismatches") == 0, norel
    if needs_pins:
        assert (counter(shadow, "prop-row-skip-shadow", "would-skip") >
                counter(norel, "prop-row-skip-shadow", "would-skip")), (
                    shadow, norel)
    shadow = texts["fused-capacity-shadow"]
    assert counter(shadow, "prop-fused-capacity-shadow", "checks") > 0, shadow
    assert counter(shadow, "prop-fused-capacity-shadow", "mismatches") == 0, shadow
    if needs_pins:
        on = texts["on"]
        assert counter(on, "lambda-probe-stats", "pins") > 0, on
        assert counter(on, "lambda-probe-stats", "prefiltered") > 0, on
        off = texts["hbs_lambda_probe_dual_first-off"]
        assert counter(off, "lambda-probe-stats", "prefiltered") == 0, off
    print(f"{Path(rel).name} ({mode}): {ref}")

PLAIN_FIELDS = ("Status", "Primal bound", "Dual bound", "Nodes",
                "LP iterations", "Synthetic ticks")
plain = {arm: run([highs, plain_mip], env)
         for arm, env in (("on", {}), ("all-off", {g: "0" for g in GATES}),
                          ("row-skip-shadow", ARMS["row-skip-shadow"]),
                          ("fused-capacity-shadow",
                           ARMS["fused-capacity-shadow"]))}
ref = outcome(plain["on"], PLAIN_FIELDS)
for arm, text in plain.items():
    assert outcome(text, PLAIN_FIELDS) == ref, (arm, outcome(text, PLAIN_FIELDS), ref)
assert counter(plain["row-skip-shadow"], "prop-row-skip-shadow", "would-skip") > 0
assert counter(plain["row-skip-shadow"], "prop-row-skip-shadow", "mismatches") == 0
assert opt_counter(plain["row-skip-shadow"], "prop-row-inf-skip-shadow", "mismatches") == 0
assert counter(plain["fused-capacity-shadow"], "prop-fused-capacity-shadow", "checks") > 0
assert counter(plain["fused-capacity-shadow"], "prop-fused-capacity-shadow", "mismatches") == 0
print(f"{Path(plain_mip).name} (plain MIP): {ref}")
