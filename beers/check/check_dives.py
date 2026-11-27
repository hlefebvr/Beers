#!/usr/bin/env python3
"""
CTest helper: the dive route (bilevel_node_lp_dives).  The instance is
solved twice, with the route on and off, with the same reformulation and
extra options.  Both arms must prove the same status and objective (and,
under -r lp-lp, the reference optimum when reference_optima.txt knows the
instance).  The ON arm must have answered heuristic-search node LPs on the
engine: the `dive` row of the solving report's LP routes block with
answered > 0 and BEERS_LP_NODE_DIVE lines; the OFF arm must have no dive
row.

  --work-limited  the ON arm's dive solves must have carried a work limit
                  (the deterministic budget of the neighbourhood search),
                  and their charged work must stay within the allowed work;
  --shared        ... and at least one LP copy must have taken its
                  workspace from the shared table of its model
                  (shared_loads > 0);
  --threads       run both arms at this many threads in wall-clock mode
                  (BEERS_DETERMINISTIC=0), where heuristic searches run on
                  worker threads, each on its own LP copy.

Usage:
  check_dives.py --solver <beers> --instance <path> [-r <reformulation>]
                 [--time-limit <s>] [--threads <n>] [--work-limited]
                 [--shared] [-o name=value ...]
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
    m = re.search(r"\b%s=(-?[\d.]+)" % name, line)
    return float(m.group(1)) if m else 0.0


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
    m = re.search(r"^\s+dive: (\d+) offered, (\d+) answered, (\d+) unanswered",
                  out, re.M)
    r["dive_row"] = tuple(int(x) for x in m.groups()) if m else None
    lines = re.findall(r"^BEERS_LP_NODE_DIVE .*$", out, re.M)
    r["lines"] = len(lines)
    for key in ("work_limited", "work_stops", "work_allowed", "work_charged",
                "shared_loads", "loads"):
        r[key] = sum(field(l, key) for l in lines)
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--solver", required=True)
    ap.add_argument("--instance", required=True)
    ap.add_argument("-r", dest="reformulation", default="lp-lp")
    ap.add_argument("--time-limit", type=int, default=60)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--work-limited", action="store_true")
    ap.add_argument("--shared", action="store_true")
    ap.add_argument("-o", dest="options", action="append", default=[])
    args = ap.parse_args()
    on = run(args, args.options + ["bilevel_node_lp_dives=on"])
    off = run(args, args.options + ["bilevel_node_lp_dives=off"])
    ok = True
    for name, r in (("ON", on), ("OFF", off)):
        print(f"{name}: status={r['status']} objective={r['objective']} "
              f"dive={r['dive_row']} lines={r['lines']} "
              f"work_limited={r['work_limited']:.0f} "
              f"work_stops={r['work_stops']:.0f} "
              f"work_allowed={r['work_allowed']:.0f} "
              f"work_charged={r['work_charged']:.0f} "
              f"loads={r['loads']:.0f} shared_loads={r['shared_loads']:.0f} "
              f"rc={r['rc']}")
        if r["status"] != "Optimal" or r["objective"] is None or r["rc"] != 0:
            print(f"FAIL: {name} arm did not prove an optimum")
            ok = False
    if not on["dive_row"] or on["dive_row"][1] <= 0 or on["lines"] == 0:
        print("FAIL: the ON arm answered no dive node LP on the engine (vacuous)")
        ok = False
    if off["dive_row"] is not None or off["lines"] != 0:
        print("FAIL: the OFF arm has a dive row")
        ok = False
    if args.work_limited:
        if on["work_limited"] <= 0:
            print("FAIL: no dive solve of the ON arm carried a work limit")
            ok = False
        if on["work_charged"] > on["work_allowed"]:
            print("FAIL: the dive solves were charged more work than allowed")
            ok = False
    if args.shared and on["shared_loads"] <= 0:
        print("FAIL: no LP copy of the ON arm took the shared table")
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
