#!/usr/bin/env python3
"""
CTest helper: the integer-tree route (bilevel_node_lp_mip_trees).  The
instance is solved twice, with the route on and off (its default), with the
same reformulation and extra options.  Both arms must prove the same status
and objective (and, under -r lp-lp, the reference optimum when
reference_optima.txt knows the instance; its optima are the lp-lp ones).  The ON arm must have answered tree node LPs on the engine: the
`mip` row of the solving report's LP routes block with answered > 0 and a
BEERS_LP_NODE_MIP_TREE line; the OFF arm must have no mip row.

  --submip   the ON arm must have answered node LPs of a sub-MIP tree
             (a BEERS_LP_NODE_MIP_TREE line with level >= 1, accepted > 0);
  --trials   ... and strong-branching trials (trial_accepted > 0);
  --restart  ... and restarted the search (Restarting search from the root
             node), with the main tree's route rebuilt after it (loads >= 2
             on a level-0 line);
  --threads  run both arms at this many threads in wall-clock mode
             (BEERS_DETERMINISTIC=0), where the search and the heuristics'
             sub-MIPs run on worker threads with their own LP copies.

Usage:
  check_mip_trees.py --solver <beers> --instance <path> [-r <reformulation>]
                     [--time-limit <s>] [--threads <n>] [--submip]
                     [--trials] [--restart] [-o name=value ...]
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


def field(line, name):
    m = re.search(r"\b%s=(\d+)" % name, line)
    return int(m.group(1)) if m else 0


def run(args, options):
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("BEERS_", "HIGHS_", "HBS_"))}
    env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               BEERS_LP_NODE_LP_REPORT="1")
    if args.threads > 1:
        env["BEERS_DETERMINISTIC"] = "0"
    if args.reformulation == "mip-lp":
        env["BEERS_ALLOW_MIP_LP"] = "1"  # internal relaxation (solver_options.md)
    cmd = [args.solver, "-i", args.instance, "-r", args.reformulation,
           "-t", str(args.time_limit), "-j", str(args.threads)]
    for o in options:
        cmd += ["-o", o]
    p = subprocess.run(cmd, capture_output=True, text=True, env=env,
                       timeout=args.time_limit * 4 + 60)
    out = p.stdout + p.stderr
    r = {"rc": p.returncode, "out": out}
    m = re.search(r"^\s+Status\s+(.+?)\s*$", out, re.M)
    r["status"] = m.group(1) if m else None
    m = re.search(r"^\s+Primal bound\s+(\S+)", out, re.M)
    r["objective"] = float(m.group(1)) if m else None
    m = re.search(r"^\s+mip: (\d+) offered, (\d+) answered, (\d+) unanswered",
                  out, re.M)
    r["mip_row"] = tuple(int(x) for x in m.groups()) if m else None
    lines = re.findall(r"^BEERS_LP_NODE_MIP_TREE .*$", out, re.M)
    r["lines"] = len(lines)
    r["submip_accepted"] = sum(field(l, "accepted") for l in lines
                               if field(l, "level") >= 1)
    r["trial_accepted"] = sum(field(l, "trial_accepted") for l in lines)
    r["main_loads"] = max([field(l, "loads") for l in lines
                           if field(l, "level") == 0] or [0])
    r["restarts"] = len(re.findall(r"Restarting search from the root node",
                                   out))
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--solver", required=True)
    ap.add_argument("--instance", required=True)
    ap.add_argument("-r", dest="reformulation", default="lp-lp")
    ap.add_argument("--time-limit", type=int, default=60)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--submip", action="store_true")
    ap.add_argument("--trials", action="store_true")
    ap.add_argument("--restart", action="store_true")
    ap.add_argument("-o", dest="options", action="append", default=[])
    args = ap.parse_args()
    on = run(args, args.options + ["bilevel_node_lp_mip_trees=on"])
    off = run(args, args.options + ["bilevel_node_lp_mip_trees=off"])
    ok = True
    for name, r in (("ON", on), ("OFF", off)):
        print(f"{name}: status={r['status']} objective={r['objective']} "
              f"mip={r['mip_row']} lines={r['lines']} "
              f"submip_accepted={r['submip_accepted']} "
              f"trial_accepted={r['trial_accepted']} "
              f"main_loads={r['main_loads']} restarts={r['restarts']} "
              f"rc={r['rc']}")
        if r["status"] != "Optimal" or r["objective"] is None or r["rc"] != 0:
            print(f"FAIL: {name} arm did not prove an optimum")
            ok = False
    if not on["mip_row"] or on["mip_row"][1] <= 0 or on["lines"] == 0:
        print("FAIL: the ON arm answered no tree node LP on the engine (vacuous)")
        ok = False
    if off["mip_row"] is not None or off["lines"] != 0:
        print("FAIL: the OFF arm has a mip row")
        ok = False
    if args.submip and on["submip_accepted"] <= 0:
        print("FAIL: the ON arm answered no sub-MIP node LP on the engine")
        ok = False
    if args.trials and on["trial_accepted"] <= 0:
        print("FAIL: the ON arm answered no strong-branching trial on the engine")
        ok = False
    if args.restart:
        if on["restarts"] < 1:
            print("FAIL: the ON arm did not restart (vacuous)")
            ok = False
        if on["main_loads"] < 2:
            print("FAIL: the ON arm did not rebuild the route after the restart")
            ok = False
    if ok and abs(on["objective"] - off["objective"]) > REL_TOL * max(1.0, abs(off["objective"])):
        print(f"FAIL: objectives differ: ON {on['objective']!r} OFF {off['objective']!r}")
        ok = False
    ref = reference(args.instance) if args.reformulation == "lp-lp" else None
    if ok and ref is not None:
        for name, r in (("ON", on), ("OFF", off)):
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
