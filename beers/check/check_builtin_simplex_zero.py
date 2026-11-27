#!/usr/bin/env python3
"""
CTest helper: under bilevel_simplex_solver=beers-lp no simplex solve of the
run enters the built-in HiGHS simplex.  The solving report's LP routes
block (BEERS_LP_NODE_LP_REPORT=1) counts every built-in simplex solve of the
process ("built-in simplex: N solves") and every solve of the engine as a
solver object's own simplex solver ("engine simplex in solver objects: N
solves").  Each case must report 0 built-in solves; a case marked `seam`
must also report engine solves in solver objects, which shows that the
path it exercises (the simplex clean-up after an interior point solve)
reached the object's simplex solver and so that the count is live.

With --simplex-solver highs the converse: no LP of the run reaches the
engine.  The routes block counts every engine route offer, engine
workspace load and engine solve in a solver object, and it is printed
only when one of them is nonzero, so the run must finish with a solving
report and no routes block.  The positive control is the same run under
beers-lp first: it must print the routes block with its engine answers
and its built-in row, so a renamed or lost block cannot pass as "0".

Usage:
  check_builtin_simplex_zero.py --solver <beers> --instance <path>
      [--relaxation lp-lp|mip-lp] [--threads N] [--option name=value]...
      [--seam] [--time-limit <s>] [--simplex-solver beers-lp|highs]
      [--answered-class <routes class>]...
"""
import argparse
import os
import re
import subprocess
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--solver", required=True)
    ap.add_argument("--instance", required=True)
    ap.add_argument("--relaxation", default="lp-lp")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--option", action="append", default=[])
    ap.add_argument("--seam", action="store_true")
    ap.add_argument("--time-limit", type=float, default=20)
    ap.add_argument("--answered-class", action="append", default=[],
                    help="a routes class whose every offer the engine "
                         "must answer (at least one offer)")
    ap.add_argument("--simplex-solver", default="beers-lp",
                    choices=["beers-lp", "highs"])
    args = ap.parse_args()
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               BEERS_LP_NODE_LP_REPORT="1")
    if args.relaxation == "mip-lp":
        env["BEERS_ALLOW_MIP_LP"] = "1"  # internal relaxation (solver_options.md)
    cmd = [args.solver, "-i", args.instance, "-r", args.relaxation,
           "-t", "%g" % args.time_limit, "-j", str(args.threads),
           "-o", "bilevel_simplex_solver=" + args.simplex_solver]
    for o in args.option:
        cmd += ["-o", o]
    if args.simplex_solver == "highs":
        control = [c if c != "bilevel_simplex_solver=highs"
                   else "bilevel_simplex_solver=beers-lp" for c in cmd]
        q = subprocess.run(control, capture_output=True, text=True, env=env,
                           timeout=args.time_limit * 4 + 60)
        cout = q.stdout + q.stderr
        answered = re.search(r"(\d+) of (\d+) hinted solves answered by the "
                             r"engine", cout)
        if (re.search(r"built-in simplex: 0 solves", cout) is None or
                answered is None or int(answered.group(1)) == 0):
            print(cout[-3000:])
            print("FAIL: positive control: under beers-lp the routes block "
                  "with engine answers and the built-in row is missing")
            return 1
        print("control:", answered.group(0))
    p = subprocess.run(cmd, capture_output=True, text=True, env=env,
                       timeout=args.time_limit * 4 + 60)
    out = p.stdout + p.stderr
    builtin = re.search(r"built-in simplex: (\d+) solves", out)
    seam = re.search(r"engine simplex in solver objects: (\d+) solves "
                     r"\((\d+) unanswered\)", out)
    status = re.search(r"^\s+Status\s+(.+)$", out, re.M)
    print("command:", " ".join(cmd))
    print("status:", status.group(1).strip() if status else None)
    print("built-in:", builtin.group(0) if builtin else None)
    print("seam:", seam.group(0) if seam else None)
    if p.returncode not in (0, 1) or status is None:
        print(out[-3000:])
        print("FAIL: the run did not finish with a solving report")
        return 1
    if args.simplex_solver == "highs":
        engine = re.search(r"answered by the engine", out)
        if builtin is not None or seam is not None or engine is not None:
            print(out[-3000:])
            print("FAIL: the engine counts are not 0 under highs")
            return 1
        print("OK")
        return 0
    if builtin is None:
        print("FAIL: no LP routes block (built-in simplex row)")
        return 1
    if int(builtin.group(1)) != 0:
        print("FAIL: built-in simplex solves under beers-lp")
        return 1
    for cls in args.answered_class:
        m = re.search(r"^\s+" + re.escape(cls) +
                      r": (\d+) offered, (\d+) answered", out, re.M)
        if m is None or int(m.group(1)) == 0 or m.group(1) != m.group(2):
            print(out[-3000:])
            print("FAIL: class '%s' not answered by the route: %s" %
                  (cls, m.group(0) if m else "no row"))
            return 1
        print("class:", m.group(0))
    if args.seam and (seam is None or int(seam.group(1)) == 0):
        print("FAIL: the case was to reach the object's simplex solver")
        return 1
    print("OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
