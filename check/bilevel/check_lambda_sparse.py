#!/usr/bin/env python3
"""Require cleanup sparse updates to fire without changing a finished search.

Single-threaded OFF/ON controls compare both the tree and cleanup trajectories.
The incremental pair values (HBS_LAMBDA_CLEANUP_PV_INCR, default on) must equal
the full pass at the default and at a non-default candidate weight
(HBS_LAMBDA_CLEANUP_NONCAND_W=1.3, which both weight passes read), and the
check that compares them (HBS_LAMBDA_CLEANUP_PV_CHECK=1) must abort on its
failing control (PV_CHECK=2 perturbs one cached value by one ulp).
The optional parallel control checks a known optimum and auxiliary errors rather
than demanding deterministic node counts between worker schedules.
"""

import argparse
import math
import os
import re
import subprocess

from check_kkt_bounds import load_reference_optimum


def field(output, pattern):
    matches = re.findall(pattern, output, re.M)
    assert matches, f"missing {pattern!r}\n{output}"
    return matches[-1]


def solver_env(fast, deterministic, incremental, check, noncand_w):
    env = dict(os.environ)
    if deterministic is not None:
        env["HBS_DETERMINISTIC"] = deterministic
    env.pop("HBS_NODE_LP_TRACE", None)
    env["HBS_LAMBDA_CLEANUP_STATS"] = "1"
    env["HBS_LAMBDA_CLEANUP_FASTLANE"] = fast
    env["HBS_LAMBDA_CLEANUP_PV_INCR"] = incremental
    env["HBS_LAMBDA_CLEANUP_PV_CHECK"] = check
    if noncand_w is None:
        env.pop("HBS_LAMBDA_CLEANUP_NONCAND_W", None)
    else:
        env["HBS_LAMBDA_CLEANUP_NONCAND_W"] = noncand_w
    return env


def expect_check_abort(binary, instance, backend="highs"):
    """PV_CHECK=2 must make a live check abort: the check is not vacuous."""
    env = solver_env("true", None, "1", "2", None)
    proc = subprocess.run(
        [binary, "-i", instance, "-r", "lp-lp", "-j", "1", "-t", "60",
         "--lp-backend", backend],
        env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        timeout=100,
    )
    assert proc.returncode != 0, f"PV_CHECK=2 did not abort\n{proc.stdout}"
    assert "HBS_LAMBDA_CLEANUP_PV_CHECK mismatch" in proc.stdout, proc.stdout
    print("PV_CHECK=2 failing control aborted as required")


def run(binary, instance, threads, fast, deterministic=None, backend="highs",
        incremental="1", check="1", noncand_w=None):
    env = solver_env(fast, deterministic, incremental, check, noncand_w)
    proc = subprocess.run(
        [binary, "-i", instance, "-r", "lp-lp", "-j", str(threads), "-t", "60",
         "--lp-backend", backend],
        env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        timeout=100,
    )
    out = proc.stdout
    assert proc.returncode == 0, f"solver exit {proc.returncode}\n{out}"
    assert field(out, r"^\s+Status\s+(\S.*?)\s*$") == "Optimal", out
    objective = float(field(out, r"^\s+Primal bound\s+(\S+)\s*$"))
    reference = load_reference_optimum(instance)
    assert reference is not None, f"no independent optimum for {instance}"
    assert math.isfinite(objective) and math.isclose(
        objective, reference, rel_tol=1e-6, abs_tol=1e-6
    ), (objective, reference, out)
    stats = field(out, r"^(\[lambda-cleanup\].*)$").split(" usersol-repair=", 1)[0]
    summary = {
        "objective": objective,
        "nodes": int(field(out, r"^\s+Nodes\s+(\d+)\s*$")),
        "lp_iterations": int(field(out, r"^\s+LP iterations\s+(\d+)\s*$")),
    }
    for name in ("calls", "lp-iters", "cold-retries", "fallbacks", "infeas-prunes",
                 "gap-zero-nodes", "picks-changed", "solve-calls"):
        summary[name] = int(field(stats, rf"(?:^|\s){name}=(\d+)"))
    calls = summary["calls"]
    assert calls > 0 and summary["solve-calls"] >= calls, stats
    assert int(field(stats, r"\berror=(\d+)")) == 0, stats
    sparse_calls = int(field(stats, r"\bsparse-calls=(\d+)"))
    if fast == "0":
        assert sparse_calls == 0, stats
    else:
        assert sparse_calls == calls, stats
        for name in ("bounds", "costs"):
            changed, skipped = field(stats, rf"\b{name}-changed/skipped=(\d+)/(\d+)")
            assert int(changed) > 0 and int(skipped) > 0, stats
    for name in ("update-time", "solve-time"):
        value = float(field(stats, rf"\b{name}=(\S+?)s(?: |$)"))
        assert math.isfinite(value) and value >= 0, stats
    print(f"threads={threads} fastlane={fast}: {summary}\n{stats}")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver")
    parser.add_argument("instance")
    parser.add_argument("--parallel", action="store_true")
    # The sparse route uses neutral LP-interface edits, so it applies to
    # every compiled backend; the serial ON/OFF identity holds per backend.
    parser.add_argument("--backend", default="highs")
    args = parser.parse_args()
    if args.parallel:
        # HBS_DETERMINISTIC=1 (the default) schedules -j 2 serially; the
        # parallel worker schedule is its =0 arm.
        run(args.solver, args.instance, 2, "true", deterministic="0",
            backend=args.backend)
    else:
        control = run(args.solver, args.instance, 1, "0", backend=args.backend)
        sparse = run(args.solver, args.instance, 1, "true", backend=args.backend)
        assert sparse == control, (control, sparse)
        full_pass = run(args.solver, args.instance, 1, "true",
                        backend=args.backend, incremental="0", check="0")
        assert sparse == full_pass, (sparse, full_pass)
        # the two weight passes at a non-default candidate weight
        weighted = run(args.solver, args.instance, 1, "true",
                       backend=args.backend, noncand_w="1.3")
        weighted_full = run(args.solver, args.instance, 1, "true",
                            backend=args.backend, incremental="0", check="0",
                            noncand_w="1.3")
        assert weighted == weighted_full, (weighted, weighted_full)
        expect_check_abort(args.solver, args.instance, backend=args.backend)
    print("PASS: lambda sparse updates retain validated outcomes")


if __name__ == "__main__":
    main()
