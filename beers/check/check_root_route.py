#!/usr/bin/env python3
"""
CTest helper: the root route.  The instance is solved with the given
extra options.  The run must prove an optimum (the reference optimum when
reference_optima.txt knows the instance under the relaxation) and must have answered root
re-solves on the engine: the `root` row of the solving report's LP routes
block with answered > 0, and the BEERS_LP_NODE_ROOT line.  With --integer-root the
main MIP's root (a model with integer columns or without pairs, e.g. under
-r mip-lp) must have answered re-solves (a BEERS_LP_NODE_ROOT line of level
0 with accepted > 0) and handed its basis over to the tree; with --submip a
sub-MIP's root must have (a line of level >= 1).

Usage:
  check_root_route.py --solver <beers> --instance <path> [-r <relaxation>]
                      [--time-limit <s>] [--integer-root]
                      [--submip] [-o name=value ...]
"""
import os
import re
import sys

from beers_check_lib import (primal_bound, reference_optimum, report_word,
                              run_solver, solver_parser)

REF_TOL = 1e-4


def run(args, options):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               BEERS_LP_NODE_LP_REPORT="1")
    if args.relaxation == "mip-lp":
        env["BEERS_ALLOW_MIP_LP"] = "1"  # internal relaxation (solver_options.md)
    cmd = [args.solver, "-i", args.instance, "-r", args.relaxation,
           "-t", str(args.time_limit), "-j", "1"]
    for o in options:
        cmd += ["-o", o]
    rc, out = run_solver(cmd, env, args.time_limit)
    r = {"rc": rc, "out": out}
    r["status"] = report_word(out, "Status")
    r["objective"] = primal_bound(out)
    m = re.search(r"^\s+root: (\d+) offered, (\d+) answered, (\d+) unanswered",
                  out, re.M)
    r["root_row"] = (int(m.group(1)), int(m.group(2)), int(m.group(3))) if m else None
    # per backend: (level, accepted, hand-overs)
    r["root_lines"] = [tuple(int(x) for x in m) for m in re.findall(
        r"^BEERS_LP_NODE_ROOT level=(\d+) .* accepted=(\d+) .* handovers=(\d+)",
        out, re.M)]
    return r


def main():
    ap = solver_parser()
    ap.add_argument("-r", dest="relaxation", default="lp-lp")
    ap.add_argument("--integer-root", action="store_true")
    ap.add_argument("--submip", action="store_true")
    ap.add_argument("-o", dest="options", action="append", default=[])
    args = ap.parse_args()
    on = run(args, args.options)
    arms = [("ON", on)]
    ok = True
    if args.integer_root:
        main_lines = [l for l in on["root_lines"] if l[0] == 0]
        if not any(l[1] > 0 for l in main_lines):
            print("FAIL: the ON arm answered no re-solve of the main root (vacuous)")
            ok = False
        if not any(l[2] > 0 for l in main_lines):
            print("FAIL: the ON arm's main root did not hand over to the tree")
            ok = False
    if args.submip:
        if not any(l[0] >= 1 and l[1] > 0 for l in on["root_lines"]):
            print("FAIL: the ON arm answered no sub-MIP root re-solve (vacuous)")
            ok = False
    for name, r in arms:
        print(f"{name}: status={r['status']} objective={r['objective']} "
              f"root={r['root_row']} rc={r['rc']}")
        if r["status"] != "Optimal" or r["objective"] is None or r["rc"] != 0:
            print(f"FAIL: {name} arm did not prove an optimum")
            ok = False
    if not on["root_row"] or on["root_row"][1] <= 0:
        print("FAIL: the ON arm answered no root re-solve on the engine (vacuous)")
        ok = False
    ref = reference_optimum(args.instance, args.relaxation)
    if ok and ref is not None:
        for name, r in arms:
            if abs(r["objective"] - ref) > REF_TOL * max(1.0, abs(ref)):
                print(f"FAIL: {name} objective {r['objective']!r} != reference {ref!r}")
                ok = False
    if not ok:
        print("---- ON output tail ----\n" + "\n".join(on["out"].splitlines()[-40:]))
    print("PASS" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
