#!/usr/bin/env python3
"""Prove HBS_EKK_AR_POSITION_UPDATE fires and keeps the solve bit-identical.

Full solves with the gate on (default), off and shadowed must agree on status,
bounds, node count, LP iterations and synthetic ticks: the gate changes how
the row-wise partition update finds an entry, never the resulting layout. The
shadow compares every positioned or counting update with the scanning update
and must report checks, at least one map build (the positioned kernel ran
under the production build policy) and no layout mismatch. A trace captured
with the gate on records counting or positioned updates and no fallback; replaying it with the gate off is
refused without --allow-ar-position-change and, when allowed, reproduces the
outcome digest.
"""
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

solver, replay, instance = sys.argv[1:4]
base_env = {k: v for k, v in os.environ.items()
            if not k.startswith("HBS_EKK_") and k != "HBS_NODE_LP_TRACE"}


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


def total(report, name):
    return sum(int(v) for v in re.findall(
        rf"^(?:tree_warm|tree_anchor|tree_restore|resident_auxiliary): .*?\b{name}=(\d+)",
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
off = run(args, dict(base_env, HBS_EKK_AR_POSITION_UPDATE="0"))
shadow = run(args, dict(base_env, HBS_EKK_AR_POSITION_UPDATE_SHADOW="1"))
assert outcome(on) == outcome(off) == outcome(shadow), (outcome(on), outcome(off), outcome(shadow))
assert outcome(on)["Status"] == "Optimal", outcome(on)
summary = re.search(r"\[HBS_EKK_AR_POSITION_UPDATE_SHADOW\] (\d+) map builds, (\d+) "
                    r"refusals, (\d+) fallback pivots, (\d+) checks, (\d+) layout mismatches",
                    shadow)
assert summary, shadow
builds, refusals, fallbacks, checks, layout_mismatches = map(int, summary.groups())
assert builds > 0 and checks > 0 and layout_mismatches == 0, summary.group(0)

with tempfile.TemporaryDirectory(prefix="hbs-ar-position-") as tmp:
    trace = Path(tmp) / "nodes.trace"
    run(args, dict(base_env, HBS_NODE_LP_TRACE=str(trace)))
    assert trace.exists(), "trace gate never fired"
    replay_on = run([replay, "--no-time-limit", str(trace)], base_env)
    require_no_mismatches(replay_on)
    assert "captured_ar_position_environment=unset" in replay_on, replay_on
    assert (total(replay_on, "ar_position_updates") +
            total(replay_on, "ar_scan_entries")) > 0, replay_on
    assert total(replay_on, "ar_position_fallbacks") == 0, replay_on
    off_env = dict(base_env, HBS_EKK_AR_POSITION_UPDATE="0")
    refused = run([replay, "--no-time-limit", str(trace)], off_env, allow_fail=True)
    assert "row-wise position-update environment differs" in refused, refused
    replay_off = run([replay, "--no-time-limit", "--allow-ar-position-change", str(trace)],
                     off_env)
    require_no_mismatches(replay_off)
    assert total(replay_off, "ar_position_updates") == 0, replay_off
    assert total(replay_off, "ar_scan_entries") == 0, replay_off
    assert digest(replay_off) == digest(replay_on), (replay_on, replay_off)
print(f"{Path(instance).name}: {outcome(on)}; shadow {checks} checks, "
      f"{layout_mismatches} mismatches; replay digest {digest(replay_on)}")
