#!/usr/bin/env python3
"""Check the row-wise position update in a captured and replayed solve.

A completed native solve and the same solve with a node-LP capture must agree
on status, bounds, node count, LP iterations and synthetic ticks. The small
registered fixture exercises counting updates; larger fixtures may build and
use position maps. The replay requires a successful exit and zero mismatches.
Direct large LP unit cases compare every positioned update with a test-local
scanning oracle, including a corrupted-map negative control. Use
--require-positioned only for a fixture known to build and use maps inside the
captured/replayed resident LP stream.
"""
import argparse
import os
import re
import subprocess
import tempfile
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("solver")
parser.add_argument("replay")
parser.add_argument("instance")
parser.add_argument("--require-positioned", action="store_true")
options = parser.parse_args()
solver, replay, instance = options.solver, options.replay, options.instance
# The trace contains native simplex arithmetic, so all identity controls must
# use that same engine even when the surrounding suite enables warm-node LPs.
base_env = {k: v for k, v in os.environ.items()
            if not k.startswith("HBS_EKK_") and k not in (
                "HBS_NODE_LP_TRACE", "HBS_PIN_NODE_LP", "HBS_PIN_NODE_LP_REPORT")}
base_env["HBS_PIN_NODE_LP"] = "0"  # the engine is on by default; the trace is native


def run(args, env, allow_fail=False):
    proc = subprocess.run(args, env=env, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=300)
    if proc.returncode and not allow_fail:
        raise AssertionError(f"command failed ({proc.returncode}): {' '.join(args)}\n{proc.stdout}")
    return proc.stdout


def outcome(text):
    fields = {}
    for name in ("Status", "Primal bound", "Dual bound", "Nodes",
                 "LP iterations", "Synthetic ticks"):
        found = re.findall(rf"^\s*{name}\s+(\S.*?)\s*$", text, re.M)
        assert found, (name, text)
        fields[name] = found[-1]
    return fields


def total(report, name, captured=False):
    prefix = "captured_" if captured else ""
    return sum(int(v) for v in re.findall(
        rf"^{prefix}(?:tree_warm|tree_anchor|tree_restore|resident_auxiliary): .*?\b{name}=(\d+)",
        report, re.M))


def digest(report):
    found = re.search(r"outcome_digest=(\w+)", report)
    assert found, report
    return found.group(1)


def require_no_mismatches(report):
    found = re.search(r"^epochs=.*\bmismatches=(\d+)\b", report, re.M)
    assert found, report
    assert int(found.group(1)) == 0, report


args = [solver, "-i", instance, "-t", "60", "-j", "1", "-r", "lp-lp"]
on = run(args, base_env)
assert outcome(on)["Status"] == "Optimal", outcome(on)

with tempfile.TemporaryDirectory(prefix="hbs-ar-position-") as tmp:
    trace = Path(tmp) / "nodes.trace"
    captured = run(args, dict(base_env, HBS_NODE_LP_TRACE=str(trace)))
    assert outcome(captured) == outcome(on), (outcome(captured), outcome(on))
    assert trace.exists(), "trace gate never fired"
    replay_on = run([replay, "--no-time-limit", str(trace)], base_env)
    require_no_mismatches(replay_on)
    # A small fixture can stay in the counting phase throughout. The direct
    # large LP unit case separately proves positioned builds and updates fire.
    for captured_counters in (True, False):
        assert (total(replay_on, "ar_position_updates", captured_counters) +
                total(replay_on, "ar_scan_entries", captured_counters)) > 0, replay_on
        if options.require_positioned:
            assert total(replay_on, "ar_position_builds", captured_counters) > 0, replay_on
            assert total(replay_on, "ar_position_updates", captured_counters) > 0, replay_on
    assert total(replay_on, "ar_position_fallbacks") == 0, replay_on
print(f"{Path(instance).name}: {outcome(on)}; replay "
      f"{total(replay_on, 'ar_position_builds')} map builds, "
      f"{total(replay_on, 'ar_position_updates')} positioned updates, "
      f"{total(replay_on, 'ar_scan_entries')} counted entries; "
      f"zero replay mismatches; digest {digest(replay_on)}")
