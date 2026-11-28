#!/usr/bin/env python3
"""
CTest helper: the block solvers of PADM take the node-LP engine controls
of the solve they work for, and PADM's continuous linear block LPs go to
the engine (bilevel_node_lp_padm_blocks).  The instance must be one whose
PADM first block is a MIP (a binarized leader), so a block solve has LPs
of its own: tree nodes, dives of the stock heuristics, sub-MIPs.  Its
second block is a continuous LP.

Four runs, one thread, deterministic mode:

  default                       the LP routes block must have a
                                `padm blocks` line with MIP solves and a
                                `padm block LPs` line whose hinted requests
                                were all attempted by the engine (answered
                                + declined = offered > 0, none unshaped or
                                clamped); and a `padm block` class row
                                whose requests were all attempted by the
                                engine, most of them answered;
  bilevel_node_lp_padm_blocks=off
                                no `padm block` row: no continuous block
                                LP was offered to the engine; the MIP
                                blocks' LPs still are;
  bilevel_node_lp_dives=off     no `dive` row anywhere in the run, block
                                solves included, and no dive entry in the
                                `padm block LPs` line;
  bilevel_simplex_solver=highs  no LP routes block at all: no LP of the
                                run, block solves included, was offered to
                                the engine.

All four must prove the same optimum (the reference optimum where
reference_optima.txt knows the instance).

Usage:
  check_padm_blocks.py --solver <beers> --instance <path> [--time-limit <s>]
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
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("BEERS_", "HIGHS_", "HBS_"))}
    env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    cmd = [args.solver, "-i", args.instance, "-r", "lp-lp",
           "-t", str(args.time_limit), "-j", "1"]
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
    r["routes"] = re.search(r"^\s+LP routes\s", out, re.M) is not None
    r["dive_row"] = re.search(r"^\s+dive: \d+ offered", out, re.M) is not None
    m = re.search(r"^\s+padm blocks: (\d+) continuous solves "
                  r"\((\d+) it, [\d.]+s\), (\d+) MIP solves", out, re.M)
    r["blocks"] = tuple(int(x) for x in m.groups()) if m else None
    m = re.search(r"^\s+padm block: (\d+) offered, (\d+) answered, "
                  r"(\d+) unanswered, (\d+) unshaped, (\d+) clamped", out, re.M)
    r["block_row"] = tuple(int(x) for x in m.groups()) if m else None
    m = re.search(r"^\s+padm block LPs: (.*)$", out, re.M)
    r["block_lps"] = {}
    if m:
        for cls, *counts in re.findall(
                r"(\w+) (\d+) offered, (\d+) answered, (\d+) unanswered, "
                r"(\d+) unshaped, (\d+) clamped", m.group(1)):
            r["block_lps"][cls] = tuple(int(x) for x in counts)
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--solver", required=True)
    ap.add_argument("--instance", required=True)
    ap.add_argument("--time-limit", type=int, default=60)
    args = ap.parse_args()
    runs = [("DEFAULT", run(args, [])),
            ("DIVES-OFF", run(args, ["bilevel_node_lp_dives=off"])),
            ("SIMPLEX-HIGHS", run(args, ["bilevel_simplex_solver=highs"])),
            ("BLOCKS-OFF", run(args, ["bilevel_node_lp_padm_blocks=off"]))]
    ok = True
    for name, r in runs:
        print(f"{name}: status={r['status']} objective={r['objective']} "
              f"routes={r['routes']} dive_row={r['dive_row']} "
              f"blocks={r['blocks']} block_row={r['block_row']} "
              f"block_lps={r['block_lps']} rc={r['rc']}")
        if r["status"] != "Optimal" or r["objective"] is None or r["rc"] != 0:
            print(f"FAIL: {name} did not prove an optimum")
            ok = False
    on, dives_off, simplex_highs, blocks_off = (r for _, r in runs)
    row = on["block_row"]
    if not row or row[0] <= 0:
        print("FAIL: no continuous block LP was offered to the engine "
              "(no `padm block` row in the default run)")
        ok = False
    elif row[1] + row[2] != row[0] or row[3] != 0 or row[4] != 0:
        print("FAIL: continuous block LPs bypassed the engine "
              f"(offered {row[0]}, answered {row[1]}, declined {row[2]}, "
              f"unshaped {row[3]}, clamped {row[4]})")
        ok = False
    elif 2 * row[1] < row[0]:
        print(f"FAIL: the engine answered {row[1]} of {row[0]} continuous "
              "block LPs")
        ok = False
    if blocks_off["block_row"]:
        print("FAIL: a continuous block LP was offered to the engine with "
              "bilevel_node_lp_padm_blocks=off")
        ok = False
    if not blocks_off["blocks"] or blocks_off["blocks"][0] <= 0:
        print("FAIL: the blocks-off run solved no continuous block")
        ok = False
    if not on["blocks"] or on["blocks"][2] <= 0:
        print("FAIL: the default run solved no MIP block (vacuous: the "
              "instance has no MIP first block, or PADM did not run)")
        ok = False
    offered = sum(c[0] for c in on["block_lps"].values())
    attempted = sum(c[1] + c[2] for c in on["block_lps"].values())
    refused = sum(c[3] + c[4] for c in on["block_lps"].values())
    if offered <= 0:
        print("FAIL: no LP of a MIP block was offered to the engine")
        ok = False
    if attempted != offered or refused != 0:
        print("FAIL: LPs of a MIP block bypassed the engine "
              f"(offered {offered}, attempted {attempted}, refused {refused})")
        ok = False
    if "dive" not in on["block_lps"]:
        print("FAIL: the default run's blocks ran no dive (the dives-off "
              "arm would be vacuous)")
        ok = False
    if dives_off["dive_row"] or "dive" in dives_off["block_lps"]:
        print("FAIL: dive node LPs reached the engine with "
              "bilevel_node_lp_dives=off (the block solvers do not take "
              "the host's controls)")
        ok = False
    if not dives_off["blocks"] or dives_off["blocks"][2] <= 0:
        print("FAIL: the dives-off run solved no MIP block")
        ok = False
    if simplex_highs["routes"]:
        print("FAIL: an LP was offered to the engine with "
              "bilevel_simplex_solver=highs")
        ok = False
    if ok:
        for name, r in runs[1:]:
            if abs(r["objective"] - on["objective"]) > REL_TOL * max(1.0, abs(on["objective"])):
                print(f"FAIL: objectives differ: DEFAULT {on['objective']!r} "
                      f"{name} {r['objective']!r}")
                ok = False
    ref = reference(args.instance)
    if ok and ref is not None:
        for name, r in runs:
            if abs(r["objective"] - ref) > REF_TOL * max(1.0, abs(ref)):
                print(f"FAIL: {name} objective {r['objective']!r} != reference {ref!r}")
                ok = False
    if not ok:
        for name, r in runs:
            print(f"---- {name} output tail ----\n" + "\n".join(r["out"].splitlines()[-40:]))
    print("PASS" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
