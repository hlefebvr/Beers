#!/usr/bin/env python3
"""
CTest helper: the root route (bilevel_node_lp_root_resolves).  The instance
is solved twice, with the route on (default) and off
(bilevel_node_lp_root_resolves=off), with the same extra options.  Both
arms must prove the same status and objective (and the reference optimum
when reference_optima.txt knows the instance).  The ON arm must have
answered root re-solves on the engine: the `root` row of the solving
report's LP routes block with answered > 0, and the BEERS_LP_NODE_ROOT
line; the OFF arm must have no root row.  With --restart the ON arm must
restart the tree ([pair-restart] incumbent trigger) and rebuild the route
after the restart (BEERS_LP_NODE_ROOT loads >= 2).  With --integer-root the
main MIP's root (a model with integer columns or without pairs, e.g. under
-r mip-lp) must have answered re-solves (a BEERS_LP_NODE_ROOT line of level
0 with accepted > 0) and handed its basis over to the tree; with --submip a
sub-MIP's root must have (a line of level >= 1), and a third arm with
bilevel_node_lp_mip_trees=off must answer no root re-solve of that kind.

Usage:
  check_root_route.py --solver <beers> --instance <path> [-r <relaxation>]
                      [--time-limit <s>] [--restart] [--integer-root]
                      [--submip] [-o name=value ...]
"""
import argparse
import os
import re
import subprocess
import sys

REL_TOL = 1e-6
REF_TOL = 1e-4
REF_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "reference_optima.txt")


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
    if args.relaxation == "mip-lp":
        env["BEERS_ALLOW_MIP_LP"] = "1"  # internal relaxation (solver_options.md)
    cmd = [args.solver, "-i", args.instance, "-r", args.relaxation,
           "-t", str(args.time_limit), "-j", "1"]
    for o in options:
        cmd += ["-o", o]
    p = subprocess.run(cmd, capture_output=True, text=True, env=env,
                       timeout=args.time_limit * 4 + 60)
    out = p.stdout + p.stderr
    r = {"rc": p.returncode, "out": out}
    m = re.search(r"^\s+Status\s+(\S+)", out, re.M)
    r["status"] = m.group(1) if m else None
    m = re.search(r"^\s+Primal bound\s+(\S+)", out, re.M)
    r["objective"] = float(m.group(1)) if m else None
    m = re.search(r"^\s+root: (\d+) offered, (\d+) answered, (\d+) unanswered",
                  out, re.M)
    r["root_row"] = (int(m.group(1)), int(m.group(2)), int(m.group(3))) if m else None
    loads = [int(x) for x in re.findall(r"^BEERS_LP_NODE_ROOT .* loads=(\d+)", out, re.M)]
    r["root_loads"] = max(loads) if loads else 0
    # per backend: (level, accepted, hand-overs)
    r["root_lines"] = [tuple(int(x) for x in m) for m in re.findall(
        r"^BEERS_LP_NODE_ROOT level=(\d+) .* accepted=(\d+) .* handovers=(\d+)",
        out, re.M)]
    r["restarts"] = len(re.findall(r"^\[pair-restart\] incumbent trigger", out, re.M))
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--solver", required=True)
    ap.add_argument("--instance", required=True)
    ap.add_argument("--time-limit", type=int, default=60)
    ap.add_argument("--restart", action="store_true")
    ap.add_argument("-r", dest="relaxation", default="lp-lp")
    ap.add_argument("--integer-root", action="store_true")
    ap.add_argument("--submip", action="store_true")
    ap.add_argument("-o", dest="options", action="append", default=[])
    args = ap.parse_args()
    on = run(args, args.options)
    off = run(args, args.options + ["bilevel_node_lp_root_resolves=off"])
    arms = [("ON", on), ("OFF", off)]
    if args.integer_root or args.submip:
        nomip = run(args, args.options + ["bilevel_node_lp_mip_trees=off"])
        arms.append(("NO-MIP-TREES", nomip))
    ok = True
    if args.integer_root:
        main_lines = [l for l in on["root_lines"] if l[0] == 0]
        if not any(l[1] > 0 for l in main_lines):
            print("FAIL: the ON arm answered no re-solve of the main root (vacuous)")
            ok = False
        if not any(l[2] > 0 for l in main_lines):
            print("FAIL: the ON arm's main root did not hand over to the tree")
            ok = False
        if nomip["root_row"] is not None:
            print("FAIL: an integer root was routed with the integer-tree route off")
            ok = False
    if args.submip:
        if not any(l[0] >= 1 and l[1] > 0 for l in on["root_lines"]):
            print("FAIL: the ON arm answered no sub-MIP root re-solve (vacuous)")
            ok = False
        if any(l[0] >= 1 for l in nomip["root_lines"]):
            print("FAIL: a sub-MIP root was routed with the integer-tree route off")
            ok = False
    for name, r in arms:
        print(f"{name}: status={r['status']} objective={r['objective']} "
              f"root={r['root_row']} root_loads={r['root_loads']} "
              f"restarts={r['restarts']} rc={r['rc']}")
        if r["status"] != "Optimal" or r["objective"] is None or r["rc"] != 0:
            print(f"FAIL: {name} arm did not prove an optimum")
            ok = False
    if not on["root_row"] or on["root_row"][1] <= 0:
        print("FAIL: the ON arm answered no root re-solve on the engine (vacuous)")
        ok = False
    if off["root_row"] is not None:
        print("FAIL: the OFF arm has a root row")
        ok = False
    if args.restart:
        if on["restarts"] < 1:
            print("FAIL: the ON arm did not restart (vacuous)")
            ok = False
        if on["root_loads"] < 2:
            print("FAIL: the ON arm did not rebuild the root route after the restart")
            ok = False
    if ok and abs(on["objective"] - off["objective"]) > REL_TOL * max(1.0, abs(off["objective"])):
        print(f"FAIL: objectives differ: ON {on['objective']!r} OFF {off['objective']!r}")
        ok = False
    ref = reference(args.instance)
    if ok and ref is not None:
        for name, r in arms:
            if abs(r["objective"] - ref) > REF_TOL * max(1.0, abs(ref)):
                print(f"FAIL: {name} objective {r['objective']!r} != reference {ref!r}")
                ok = False
    if not ok:
        print("---- ON output tail ----\n" + "\n".join(on["out"].splitlines()[-40:]))
        print("---- OFF output tail ----\n" + "\n".join(off["out"].splitlines()[-40:]))
    print("PASS" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
