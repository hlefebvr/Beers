#!/usr/bin/env python3
"""
CTest helper: the same instance solved with each simplex solver, the Beers LP
engine (bilevel_simplex_solver=beers-lp, the default) and the built-in HiGHS
simplex (bilevel_simplex_solver=highs), must end with the same status and
objective, and the BEERS-LP arm must have answered node LPs on the engine (BEERS_LP_NODE_LP_REPORT=1, BEERS_LP_NODE_SPARSE status=opt:<k> with
k > 0).  When
reference_optima.txt knows the instance under the relaxation, both arms
must match it.

Usage:
  check_simplex_highs_matched.py --solver <beers> --instance <path>
                                 [--time-limit <s>] [--relaxation lp-lp]
"""
import os
import re
import sys

from beers_check_lib import (primal_bound, reference_optimum, report_word,
                              run_solver, solver_parser)

REL_TOL = 1e-6
REF_TOL = 1e-4


def run(args, options):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               BEERS_LP_NODE_LP_REPORT="1")
    cmd = [args.solver, "-i", args.instance, "-r", args.relaxation,
           "-t", str(args.time_limit), "-j", "1"]
    for o in options:
        cmd += ["-o", o]
    rc, out = run_solver(cmd, env, args.time_limit)
    engine = sum(int(m.group(1)) for m in re.finditer(r"^BEERS_LP_NODE_SPARSE loads.*status=opt:(\d+)", out, re.M))
    return (report_word(out, "Status"), primal_bound(out), engine, rc, out)


def main():
    ap = solver_parser()
    ap.add_argument("--relaxation", default="lp-lp")
    args = ap.parse_args()
    on = run(args, ())
    off = run(args, ("bilevel_simplex_solver=highs",))
    ok = True
    for name, r in (("BEERS-LP", on), ("HIGHS", off)):
        print(f"{name}: status={r[0]} objective={r[1]} engine_optimal_answers={r[2]} rc={r[3]}")
        if r[0] != "Optimal" or r[1] is None or r[3] != 0:
            print(f"FAIL: {name} arm did not prove an optimum")
            ok = False
    if on[2] <= 0:
        print("FAIL: the BEERS-LP arm answered no node LP on the engine (vacuous)")
        ok = False
    if off[2] != 0:
        print("FAIL: the HIGHS arm reports engine answers")
        ok = False
    if ok and abs(on[1] - off[1]) > REL_TOL * max(1.0, abs(off[1])):
        print(f"FAIL: objectives differ: BEERS-LP {on[1]!r} HIGHS {off[1]!r}")
        ok = False
    ref = reference_optimum(args.instance, args.relaxation)
    if ok and ref is not None:
        for name, r in (("BEERS-LP", on), ("HIGHS", off)):
            if abs(r[1] - ref) > REF_TOL * max(1.0, abs(ref)):
                print(f"FAIL: {name} objective {r[1]!r} != reference {ref!r}")
                ok = False
    if not ok:
        print("---- BEERS-LP output tail ----\n" + "\n".join(on[4].splitlines()[-30:]))
        print("---- HIGHS output tail ----\n" + "\n".join(off[4].splitlines()[-30:]))
    print("PASS" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
