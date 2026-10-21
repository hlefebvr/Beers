#!/usr/bin/env python3
"""Prove the warm re-solve persistence reuses fire and stay exact.

For each instance a node-LP trace is captured once and replayed without time
limits (deterministic):

* the solve-error cache, primal reuse and row-wise repartition fire;
* HBS_EKK_PERSIST_CHECK recomputes every reused value and reports checks and
  no failures (bitwise equality), while HBS_EKK_PERSIST_CHECK_CORRUPT makes
  the same checks fail (the instrument is live);
* the check arms keep the replay's outcome digest and its status/objective
  agreement with the capture.

A full solve must reproduce the reference optimum.
"""
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

from check_kkt_bounds import load_reference_optimum

solver, replay = sys.argv[1:3]
instances = sys.argv[3:]
base_env = {k: v for k, v in os.environ.items()
            if not k.startswith("HBS_EKK_") and k != "HBS_NODE_LP_TRACE"}


def run(args, env, allow_fail=False):
    proc = subprocess.run(args, env=env, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=200)
    if proc.returncode and not allow_fail:
        raise AssertionError(f"command failed ({proc.returncode}): {' '.join(args)}\n{proc.stdout}")
    return proc.stdout


def digest(report):
    found = re.search(r"outcome_digest=(\w+)", report)
    assert found, report
    return found.group(1)


def mismatches(report):
    found = re.search(r" mismatches=(\d+)", report)
    assert found, report
    return int(found.group(1))


def counter(report, name):
    return sum(int(v) for v in re.findall(rf"^(?:tree_warm|tree_anchor|tree_restore|resident_auxiliary)_ekk: .*?\b{name}=(\d+)", report, re.M))


def check_summary(report):
    found = re.search(r"\[HBS_EKK_PERSIST_CHECK\] (\d+) checks, (\d+) failures", report)
    assert found, report
    return int(found.group(1)), int(found.group(2))


def outcome(text):
    status = re.findall(r"^\s*Status\s+(\S.*?)\s*$", text, re.M)
    obj = re.findall(r"^\s*Primal bound\s+(\S+)\s*$", text, re.M)
    assert status and obj, text
    return status[-1], float(obj[-1])


with tempfile.TemporaryDirectory(prefix="hbs-ekk-persist-") as tmp:
    for index, instance in enumerate(instances):
        trace = Path(tmp) / f"nodes{index}.trace"
        run([solver, "-i", instance, "-t", "60", "-j", "1", "-r", "lp-lp"],
            dict(base_env, HBS_NODE_LP_TRACE=str(trace)))
        assert trace.exists(), "trace gate never fired"
        replay_args = [replay, "--no-time-limit", str(trace)]
        every = run(replay_args, base_env, allow_fail=True)
        for name in ("solve_error_cache_hits", "primal_reuse_hits", "ar_repartitions"):
            assert counter(every, name) > 0, (instance, name, every)

        checked = run(replay_args, dict(base_env, HBS_EKK_PERSIST_CHECK="1"),
                      allow_fail=True)
        checks, failures = check_summary(checked)
        assert checks > 0 and failures == 0, (instance, checks, failures, checked)
        corrupt = run(replay_args, dict(base_env, HBS_EKK_PERSIST_CHECK="1",
                                        HBS_EKK_PERSIST_CHECK_CORRUPT="1"),
                      allow_fail=True)
        corrupt_checks, corrupt_failures = check_summary(corrupt)
        assert corrupt_failures == corrupt_checks == checks, (instance, corrupt)

        assert digest(checked) == digest(every), (instance, checked, every)
        assert digest(corrupt) == digest(checked), (instance, corrupt, checked)
        assert mismatches(checked) == mismatches(corrupt) == mismatches(every), instance
        print(f"{Path(instance).name}: digest {digest(every)}, {checks} checks, "
              f"{mismatches(every)} replay mismatches in every arm")

    first = instances[0]
    args = [solver, "-i", first, "-t", "60", "-j", "1", "-r", "lp-lp"]
    solve = outcome(run(args, base_env))
    reference = load_reference_optimum(first)
    assert solve[0] == "Optimal", solve
    assert reference is not None and math.isclose(solve[1], reference,
                                                  rel_tol=1e-6, abs_tol=1e-6)
    print(f"full solve {solve} matches the reference optimum")
