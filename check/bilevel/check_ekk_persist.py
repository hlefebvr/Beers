#!/usr/bin/env python3
"""Prove the HBS_EKK_* warm re-solve persistence gates fire and stay exact.

For each instance a node-LP trace is captured once and replayed without time
limits (deterministic):

* the gates that must not change pivots (solve-error cache, primal reuse,
  row-wise repartition) reproduce the control's outcome digest and fire;
* every gate together with HBS_EKK_PERSIST_CHECK reports checks and no
  failures, while HBS_EKK_PERSIST_CHECK_CORRUPT makes the same checks fail
  (the instrument is live);
* every gate together keeps the replay's status/objective agreement with the
  capture, and the rounding-changing gates fire somewhere in the set.

A full solve with every gate must reproduce the control's optimum.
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
            if not k.startswith("HBS_EKK_") and k not in
            ("HBS_NODE_LP_TRACE", "HBS_FREEZE_GUARD_TREE")}
EXACT = {"HBS_EKK_SOLVE_ERROR_CACHE": "1", "HBS_EKK_PRIMAL_REUSE": "1",
         "HBS_EKK_AR_REPARTITION": "1"}
# The exact bundle is on by default; the control turns it off explicitly.
OFF = {k: "0" for k in EXACT}
ALL = dict(EXACT, HBS_EKK_PRIMAL_DELTA="1", HBS_EKK_DUAL_PERTURBED_REUSE="1",
           HBS_FREEZE_GUARD_TREE="1")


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


fired = {"primal_delta_hits": 0, "perturbed_dual_reuse_hits": 0,
         "perturbed_dual_delta_hits": 0}
with tempfile.TemporaryDirectory(prefix="hbs-ekk-persist-") as tmp:
    for index, instance in enumerate(instances):
        trace = Path(tmp) / f"nodes{index}.trace"
        run([solver, "-i", instance, "-t", "60", "-j", "1", "-r", "lp-lp"],
            dict(base_env, HBS_NODE_LP_TRACE=str(trace)))
        assert trace.exists(), "trace gate never fired"
        replay_args = [replay, "--no-time-limit", "--allow-persistence-change", str(trace)]
        control = run(replay_args, dict(base_env, **OFF), allow_fail=True)
        exact = run(replay_args, dict(base_env, **EXACT), allow_fail=True)
        assert digest(exact) == digest(control), (instance, control, exact)
        assert mismatches(exact) == mismatches(control), (instance, exact)
        for name in ("solve_error_cache_hits", "primal_reuse_hits", "ar_repartitions"):
            assert counter(exact, name) > 0, (instance, name, exact)

        checked = run(replay_args, dict(base_env, **ALL, HBS_EKK_PERSIST_CHECK="1"),
                      allow_fail=True)
        checks, failures = check_summary(checked)
        assert checks > 0 and failures == 0, (instance, checks, failures, checked)
        corrupt = run(replay_args, dict(base_env, **ALL, HBS_EKK_PERSIST_CHECK="1",
                                        HBS_EKK_PERSIST_CHECK_CORRUPT="1"),
                      allow_fail=True)
        corrupt_checks, corrupt_failures = check_summary(corrupt)
        assert corrupt_failures == corrupt_checks == checks, (instance, corrupt)

        every = run(replay_args, dict(base_env, **ALL), allow_fail=True)
        assert "randvec_latch_ignored=1" in every, every
        assert digest(checked) == digest(every), (instance, checked, every)
        assert digest(corrupt) == digest(checked), (instance, corrupt, checked)
        assert mismatches(checked) == mismatches(corrupt) == mismatches(every), instance
        assert mismatches(every) == mismatches(control), (instance, every)
        for name in fired:
            fired[name] += counter(every, name)
        print(f"{Path(instance).name}: digest {digest(control)}, {checks} checks, "
              f"{mismatches(control)} replay mismatches in every arm")
    for name, count in fired.items():
        assert count > 0, (name, fired)

    first = instances[0]
    args = [solver, "-i", first, "-t", "60", "-j", "1", "-r", "lp-lp"]
    control_solve = outcome(run(args, dict(base_env, **OFF)))
    gated_solve = outcome(run(args, dict(base_env, **ALL)))
    reference = load_reference_optimum(first)
    assert control_solve[0] == gated_solve[0] == "Optimal", (control_solve, gated_solve)
    assert reference is not None and math.isclose(gated_solve[1], reference,
                                                  rel_tol=1e-6, abs_tol=1e-6)
    assert math.isclose(control_solve[1], gated_solve[1], rel_tol=1e-9, abs_tol=1e-9)
    print(f"gates fired: {fired}; full solve {gated_solve} matches control")
