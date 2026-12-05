#!/usr/bin/env python3
"""
CTest helper: run kkt_solver on one instance and verify bound consistency.

Exit 0  — bounds are valid (best_bound <= objective for min, or TL with finite bounds).
Exit 1  — bounds violated or solver failed unexpectedly.

Usage:
  check_kkt_bounds.py --kkt-solver <path> --instance <path>
                      [--solver-backend <highs|cplex>]
                      [--time-limit <secs>]
                      [--relaxation <lp-lp|mip-lp>]

mip-lp is internal: the caller sets BEERS_ALLOW_MIP_LP=1 (the ctest
ENVIRONMENT property), else the solver refuses it.
"""

import argparse
import math
import os
import re
import subprocess
import sys


TOL = 1e-6
# Relative tolerance for matching a returned objective to a known reference optimum.
REF_TOL = 1e-4
# Reference optima file lives next to this script.
REF_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "reference_optima.txt")


def load_reference_optimum(instance_base: str):
    """Return the known optimal objective for this instance, or None.

    Looks up the instance basename in reference_optima.txt (independent CPLEX /
    presolve-off ground truth). Used to turn the bound-consistency check into a
    correctness/regression check for instances whose optimum we know exactly.
    """
    name = os.path.basename(instance_base)
    try:
        with open(REF_FILE) as f:
            for line in f:
                line = line.split("#", 1)[0].strip()
                if not line:
                    continue
                parts = line.split()
                if len(parts) >= 2 and parts[0] == name:
                    return float(parts[1])
    except (OSError, ValueError):
        pass
    return None


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--kkt-solver",      required=True)
    p.add_argument("--instance",        required=True)
    p.add_argument("--solver-backend",  default="highs")
    p.add_argument("--time-limit",      type=int, default=60)
    p.add_argument("--relaxation",      default="lp-lp")
    p.add_argument("--branching-rule",  default=None)
    # Require a PROVEN optimum, not merely a bound-consistent one. Without this
    # a run that hits the time limit still passes as long as its incumbent does
    # not beat the reference -- which is exactly what a feature regression looks
    # like when the feature's whole job is closing the gap. Use it for configs
    # expected to prove optimality on instances where the default cannot.
    p.add_argument("--require-optimal", action="store_true")
    # Solver thread count (-j).  Unset runs the solver's default, -j 1.
    p.add_argument("--threads", type=int, default=None)
    # Extra solver arguments, e.g. --solver-arg=-V for the verbose trace a
    # --forbid pattern needs.
    p.add_argument("--solver-arg", action="append", default=[])
    # Fail if the solver output matches this regex (repeatable).  For
    # failures that change no objective, only the work done -- an auxiliary
    # solve that errored and fell back, say.
    p.add_argument("--forbid", action="append", default=[])
    # Fail unless the output matches this regex (repeatable): the evidence
    # that the code a --forbid pattern watches actually ran, so the test
    # cannot pass vacuously.
    p.add_argument("--require", action="append", default=[])
    # Known optimum for this run, in place of the reference_optima.txt entry
    # (which holds lp-lp optima): for a -r mip-lp run, whose optimum differs.
    p.add_argument("--reference-optimum", type=float, default=None)
    # Required solver exit code.  Unset accepts any exit code that is not a
    # signal; a mutation control that asserts a wrong optimum sets 0 here so
    # that an error exit cannot pass.
    p.add_argument("--expect-exit", type=int, default=None)
    # Independent solver runs allowed for the --require patterns: the test
    # passes once one run matches all of them.  Every run must pass every
    # other check.  For evidence whose appearance depends on thread timing.
    p.add_argument("--attempts", type=int, default=1)
    return p.parse_args()


def obj_sense(instance_base: str) -> str:
    """Return 'min' or 'max' by reading the MPS OBJSENSE section."""
    for ext in (".mps.gz", ".mps"):
        path = instance_base + ext
        if not os.path.exists(path):
            continue
        try:
            if ext.endswith(".gz"):
                import subprocess as sp
                text = sp.check_output(["gunzip", "-c", path], text=True)
            else:
                with open(path) as f:
                    text = f.read()
            for line in text.splitlines():
                l = line.strip().upper()
                if l == "MAXIMIZE" or (l.startswith("OBJSENSE") and "MAX" in l):
                    return "max"
                if l == "MINIMIZE" or (l.startswith("OBJSENSE") and "MIN" in l):
                    return "min"
        except Exception:
            pass
    return "min"


def run_solver(kkt_solver, instance, solver_backend, time_limit, relaxation,
               branching_rule=None, threads=None, extra_args=()):
    cmd = [
        kkt_solver,
        "-r", relaxation,
        "-t", str(time_limit),
        "-i", instance,
    ]
    if branching_rule is not None:
        cmd.extend(["-b", branching_rule])
    if threads is not None:
        cmd.extend(["-j", str(threads)])
    cmd.extend(extra_args)
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True,
                              timeout=time_limit + 30)
        return proc.stdout + proc.stderr, proc.returncode
    except subprocess.TimeoutExpired:
        return None, None


def parse_output(output: str) -> dict:
    # The solver leans on HiGHS's own "Solving report" as the single solve
    # summary (Status / Primal bound / Dual bound); the wrapper no longer prints
    # its own copy. The older "Status:/Objective:/Best Bound:" block is accepted
    # as a fallback so the check works against either output style.
    result = {}
    for key, patterns in [
        ("status",     [r"^\s*Status\s+(\S.*?)\s*$", r"^Status:\s+(.+)$"]),
        ("objective",  [r"^\s*Primal bound\s+(\S.*?)\s*$", r"^Objective:\s+(.+)$"]),
        ("best_bound", [r"^\s*Dual bound\s+(\S.*?)\s*$", r"^Best Bound:\s+(.+)$"]),
    ]:
        for pat in patterns:
            m = re.search(pat, output, re.MULTILINE)
            if m:
                result[key] = m.group(1).strip()
                break
    return result


def check_run(args, output, returncode):
    """Check one solver run on everything but --require: 0 pass, 1 fail."""
    if output is None:
        print("FAIL: subprocess wall-clock timeout")
        return 1
    # A solver killed by a signal (an abort on heap corruption, say) can
    # already have printed a complete, correct solving report.
    if returncode < 0:
        print(f"FAIL: solver killed by signal {-returncode}")
        print(output[-800:])
        return 1

    if args.expect_exit is not None and returncode != args.expect_exit:
        print(f"FAIL: solver exit code {returncode}, expected "
              f"{args.expect_exit}")
        print(output[-800:])
        return 1

    for pat in args.forbid:
        m = re.search(pat, output, re.MULTILINE)
        if m:
            print(f"FAIL: output matches forbidden pattern {pat!r}: "
                  f"{m.group(0)!r}")
            return 1

    parsed = parse_output(output)
    status    = parsed.get("status", "UNKNOWN")
    obj_str   = parsed.get("objective", "")
    bound_str = parsed.get("best_bound", "")

    print(f"Status:    {status}")
    print(f"Objective: {obj_str}")
    print(f"BestBound: {bound_str}")

    if args.require_optimal and status.lower() != "optimal":
        print(f"FAIL: --require-optimal but status={status} "
              f"(the configuration under test is expected to PROVE optimality "
              f"here; a time limit means it regressed to not closing the gap)")
        return 1

    # Correctness check against a known reference optimum, when we have one.
    # This is the real regression net: it catches silently-wrong answers that
    # the bound-consistency check below cannot (spurious Infeasible, and
    # complementarity-clean but sub/super-optimal objectives).
    ref = args.reference_optimum
    if ref is None and args.relaxation == "lp-lp":
        ref = load_reference_optimum(args.instance)
    if ref is not None:
        name = os.path.basename(args.instance)
        if status.lower() in ("infeasible", "unbounded"):
            print(f"FAIL: reported {status}, but {name} has known optimum {ref} "
                  f"(spurious infeasibility)")
            return 1
        try:
            robj = float(obj_str)
        except (ValueError, TypeError):
            print("FAIL: could not parse objective for reference check")
            return 1
        if math.isfinite(robj):
            reltol = REF_TOL * max(1.0, abs(ref))
            if status.lower() == "optimal":
                if abs(robj - ref) > reltol:
                    print(f"FAIL: Optimal objective {robj} != known optimum {ref} "
                          f"(diff {robj - ref:.6g})")
                    return 1
                print(f"PASS: matches known optimum {ref}")
                return 0
            else:
                # Non-optimal (e.g. time limit): the incumbent must not be
                # *better* than the true optimum — that would mean a dropped
                # constraint / super-optimal (infeasible) point.
                sense = obj_sense(args.instance)
                beats = ((robj < ref - reltol) if sense == "min"
                         else (robj > ref + reltol))
                if beats:
                    print(f"FAIL: incumbent {robj} beats known optimum {ref} "
                          f"(super-optimal -> dropped constraint)")
                    return 1
                # else: valid incumbent worse-or-equal; fall through to the
                # bound-consistency check below.

    # Infeasible / unbounded — no bounds to check, just confirm no crash
    if status.lower() in ("infeasible", "unbounded"):
        print("PASS: infeasible/unbounded — no bound check needed")
        return 0

    # We need finite objective and best bound
    try:
        obj   = float(obj_str)
        bound = float(bound_str)
    except (ValueError, TypeError):
        print(f"FAIL: could not parse objective/best_bound from output")
        print(output[-800:])
        return 1

    if not (math.isfinite(obj) and math.isfinite(bound)):
        print("PASS: solver hit TL before establishing finite bounds — nothing to verify")
        return 0

    sense = obj_sense(args.instance)
    print(f"ObjSense:  {sense}")

    # Bound consistency: for min, best_bound <= objective; for max, objective <= best_bound
    gap = (obj - bound) if sense == "min" else (bound - obj)
    denom = max(1.0, abs(obj))
    rel_gap = gap / denom

    if rel_gap < -TOL:
        print(f"FAIL: bound violated — gap={gap:.6g}  rel={rel_gap:.6g}")
        return 1

    # If optimal, the gap should be ~0
    if status.lower() == "optimal" and rel_gap > 1e-4:
        print(f"FAIL: status=Optimal but gap={gap:.6g}  rel={rel_gap:.6g}")
        return 1

    print(f"PASS  (gap={gap:.6g}  rel={rel_gap:.6g}  status={status})")
    return 0


def main():
    args = parse_args()

    if not os.path.exists(args.kkt_solver):
        print(f"FAIL: kkt_solver not found: {args.kkt_solver}")
        sys.exit(1)

    print(f"Instance:  {os.path.basename(args.instance)}")
    print(f"Backend:   {args.solver_backend}")
    print(f"TL:        {args.time_limit}s  relaxation: {args.relaxation}"
          + (f"  threads: {args.threads}" if args.threads is not None else ""))

    misses = 0
    for attempt in range(1, args.attempts + 1):
        if args.attempts > 1:
            print(f"Attempt {attempt} of {args.attempts}")
        output, returncode = run_solver(args.kkt_solver, args.instance,
                                        args.solver_backend, args.time_limit,
                                        args.relaxation,
                                        branching_rule=args.branching_rule,
                                        threads=args.threads,
                                        extra_args=args.solver_arg)
        # Every attempt must pass every check but --require: a wrong status,
        # a forbidden pattern or a crash in any attempt fails the test.
        if check_run(args, output, returncode) != 0:
            sys.exit(1)
        missing = [pat for pat in args.require
                   if not re.search(pat, output, re.MULTILINE)]
        if not missing:
            sys.exit(0)
        for pat in missing:
            print(f"output does not match required pattern {pat!r}")
        misses += 1
    print(f"FAIL: no attempt of {args.attempts} matched every required "
          f"pattern ({misses} missed)")
    sys.exit(1)


if __name__ == "__main__":
    main()
