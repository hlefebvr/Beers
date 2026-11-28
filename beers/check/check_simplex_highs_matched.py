#!/usr/bin/env python3
"""
CTest helper: the same instance solved with each simplex solver, the Beers LP
engine (bilevel_simplex_solver=beers-lp, the default) and the built-in HiGHS
simplex (bilevel_simplex_solver=highs), must end with the same status and
objective, and the BEERS-LP arm must have answered node LPs on the engine (BEERS_LP_NODE_LP_REPORT=1, BEERS_LP_NODE_SPARSE status=opt:<k> with
k > 0).  When
reference_optima.txt knows the instance, both arms must match it.

Usage:
  check_simplex_highs_matched.py --solver <beers> --instance <path>
                                 [--time-limit <s>] [--relaxation lp-lp]
"""
import argparse
import os
import re
import subprocess
import sys

REL_TOL = 1e-6
REF_TOL = 1e-4
REF_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "reference_optima.txt")


def reference(instance):
    name = os.path.basename(instance)
    try:
        for line in open(REF_FILE):
            parts = line.split("#", 1)[0].split()
            if len(parts) >= 2 and parts[0] == name:
                return float(parts[1])
    except (OSError, ValueError):
        pass
    return None


def run(args, options):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               BEERS_LP_NODE_LP_REPORT="1")
    cmd = [args.solver, "-i", args.instance, "-r", args.relaxation,
           "-t", str(args.time_limit), "-j", "1"]
    for o in options:
        cmd += ["-o", o]
    p = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=args.time_limit * 4 + 60)
    out = p.stdout + p.stderr
    status = re.search(r"^\s+Status\s+(\S+)", out, re.M)
    primal = re.search(r"^\s+Primal bound\s+(\S+)", out, re.M)
    engine = sum(int(m.group(1)) for m in re.finditer(r"^BEERS_LP_NODE_SPARSE loads.*status=opt:(\d+)", out, re.M))
    return (status.group(1) if status else None,
            float(primal.group(1)) if primal else None, engine, p.returncode, out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--solver", required=True)
    ap.add_argument("--instance", required=True)
    ap.add_argument("--time-limit", type=int, default=60)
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
    ref = reference(args.instance)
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
