#!/usr/bin/env python3
"""
CTest helper: a refuted guess of the guessed-cutoff sub-MIP is not repeated
(HighsMipSolverData::runGuessedCutoffSubMip, heuristics.md).

  check_guessed_cutoff_refuted.py <check_kkt_bounds.py arguments>

Runs the solver like check_kkt_bounds.py, with its checks (no crash, no
false Infeasible, bound consistency, --require / --forbid), and reads the
-V lines of the calls,

  [guessed-cutoff] at work W node N: ... guess G lb L ub_before U
      ub_after V time T[ infeasible]

A call whose sub-MIP ends Infeasible refutes its guess G1.  The next call
must guess halfway between G1 and the cutoff, which lies at most one
objective unit below its ub_before U2: G2 in [G1 + (U2 - 1 - G1) / 2,
G1 + (U2 - G1) / 2], within a relative 1e-6.  The dual bound L2 at that
call must lie far enough below G1 that a guess from L2 (the rule without
the refuted guess, L2 + (U2 - L2) / 2) falls outside that interval, so the
check tells the two rules apart.  No call may guess a value an earlier
call refuted.

The run may stop at a limit; its primal bound must then equal
--reference-optimum (the run starts from that point, so it is the
incumbent at every call).
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_kkt_bounds as ckb  # noqa: E402

CALL = re.compile(
    r"^\[guessed-cutoff\] at work \d+ node \d+: .* guess (\S+) lb (\S+) "
    r"ub_before (\S+) ub_after (\S+) time \S+( infeasible)?$", re.M)


def check_refuted(output):
    calls = [(float(m.group(1)), float(m.group(2)), float(m.group(3)),
              m.group(5) is not None) for m in CALL.finditer(output)]
    for k, (g, _, u, refuted) in enumerate(calls):
        if not refuted:
            continue
        for g_later, _, _, _ in calls[k + 1:]:
            if abs(g_later - g) <= 1e-6 * max(1.0, abs(u)):
                print(f"FAIL: a later call guesses the refuted value {g:.10g}")
                return 1
    for k in range(len(calls) - 1):
        g1, _, _, refuted = calls[k]
        if not refuted:
            continue
        g2, l2, u2, _ = calls[k + 1]
        tol = 1e-6 * max(1.0, abs(u2))
        lo = g1 + 0.5 * (u2 - 1.0 - g1) - tol
        hi = g1 + 0.5 * (u2 - g1) + tol
        without = l2 + 0.5 * (u2 - l2)
        print(f"refuted guess {g1:.10g}; next call: guess {g2:.10g}, "
              f"lb {l2:.10g}, ub_before {u2:.10g}; expected "
              f"[{lo:.10g}, {hi:.10g}], from the dual bound {without:.10g}")
        if without >= lo:
            print("FAIL: the dual bound is too close to the refuted guess "
                  "for the check to tell the rules apart")
            return 1
        if not lo <= g2 <= hi:
            print("FAIL: the call after the refuted guess does not guess "
                  "halfway between it and the cutoff")
            return 1
        return 0
    print("FAIL: no call refuted its guess with a call after it "
          f"({len(calls)} calls)")
    return 1


def main():
    args = ckb.parse_args()
    output, returncode = ckb.run_solver(
        args.kkt_solver, args.instance, args.solver_backend, args.time_limit,
        args.relaxation, branching_rule=args.branching_rule,
        threads=args.threads, extra_args=args.solver_arg)
    if ckb.check_run(args, output, returncode) != 0:
        sys.exit(1)
    primal = ckb.parse_output(output).get("objective", "")
    ref = args.reference_optimum
    try:
        primal_ok = (ref is not None and
                     abs(float(primal) - ref) <= 1e-6 * max(1.0, abs(ref)))
    except ValueError:
        primal_ok = False
    if not primal_ok:
        print(f"FAIL: primal bound {primal!r} at the stop is not the "
              f"reference optimum {ref}")
        sys.exit(1)
    missing = [p for p in args.require
               if not re.search(p, output, re.MULTILINE)]
    for p in missing:
        print(f"FAIL: output does not match required pattern {p!r}")
    if missing:
        sys.exit(1)
    sys.exit(check_refuted(output))


if __name__ == "__main__":
    main()
