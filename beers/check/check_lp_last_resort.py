#!/usr/bin/env python3
"""
CTest helper: the last resorts of the recovery chain's standalone step
(DualSimplex::recover, beers_lp_design.md section 7.2).

Each case is a dumped integer-tree node LP (-r mip-lp) that the engine's node
configuration declined in every step of the recovery chain, and the standard
solver answered after the decline.  Replayed from the dumped basis in the node
configuration, the engine must answer it itself in the standalone step
(recovery=standalone:<reason of the first attempt>), with the status the
standard solver gives and, for Optimal, its objective.

  integer-tree-general30-20-20-20-20-6.blpd   pivot rejected: the leaving
      row's only ratio-test candidate has |alpha| = 2e-8, below the pivot
      threshold, from a fresh factor; the standard solver: Infeasible.
  integer-tree-cmflsp50-24-8-8_0_100.blpd     unproven infeasibility: eight
      rows without a ratio-test candidate, each met a few pivots after the
      refactor of its retry, where the absolute rule cannot claim;
      the standard solver: Infeasible.
  integer-tree-general30-30-30-20-20-3.blpd   dual infeasible after the
      shift removal: the primal cleanup's entering column is blocked only by
      a row with |alpha| = 3e-8; the standard solver: Optimal.
  integer-tree-satellites1-25_50_50.blpd      unproven infeasibility: a row
      without a ratio-test candidate, met from a fresh factor, gap 3.75
      against a tolerance of 1e-6, rounding bound 2.9e-5 (7.6e-6 of the
      gap, above the ordinary rule's share of 1e-6); the standard solver:
      Infeasible.
  integer-tree-general20-30-10-20-20-1.blpd   unproven infeasibility: x =
      8 + 8.97e-6 against the bound 8 at a tolerance of 8e-6 (scaled), the
      rounding bound 2e-11 above the ordinary rule's share of the gap; the
      standard solver: Infeasible.

Usage: check_lp_last_resort.py --replay <beers-lp-replay> --dumps <dir>
       [--case <file>:<status>:<reason> ...]
"""
import argparse
import os
import re
import subprocess
import sys

CASES = [
    ("integer-tree-general30-20-20-20-20-6.blpd", "Infeasible", "pivot_rejected"),
    ("integer-tree-cmflsp50-24-8-8_0_100.blpd", "Infeasible", "unproven_infeasible"),
    ("integer-tree-general30-30-30-20-20-3.blpd", "Optimal", "dual_infeasible_after_shift"),
    ("integer-tree-satellites1-25_50_50.blpd", "Infeasible", "unproven_infeasible"),
    ("integer-tree-general20-30-10-20-20-1.blpd", "Infeasible", "unproven_infeasible"),
]


def check(replay, path, status, reason):
    p = subprocess.run([replay, path, "--arms", "native,beers-lp",
                        "--beers-config", "node", "--agree"],
                       capture_output=True, text=True, timeout=600)
    out = p.stdout + p.stderr
    lines = out.splitlines()
    engine = [l for l in lines if l.startswith("LPREPLAY ") and " arm=beers-lp " in l]
    native = [l for l in lines if l.startswith("LPREPLAY ") and " arm=native " in l]
    agree = re.search(r"^LPREPLAY_AGREE .*definitive=(\d+) of=(\d+) .*ok=(\d)", out, re.M)
    name = os.path.basename(path)
    errors = []
    if p.returncode != 0:
        errors.append(f"replay exit status {p.returncode}")
    if len(engine) != 1 or f" status={status} " not in engine[0]:
        errors.append(f"the engine did not answer {status}")
    elif f" recovery=standalone:{reason} " not in engine[0] or " decline=- " not in engine[0]:
        errors.append(f"not answered by the standalone step after {reason}")
    if len(native) != 1 or f" status={status} " not in native[0]:
        errors.append(f"the standard solver did not answer {status}")
    if not agree or agree.group(1) != "2" or agree.group(3) != "1":
        errors.append("the two answers do not agree")
    for e in errors:
        print(f"FAIL {name}: {e}")
    if errors:
        print(out[-3000:])
    else:
        print(f"ok {name}: {status} by the standalone step after {reason}")
    return not errors


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replay", required=True)
    ap.add_argument("--dumps", required=True)
    ap.add_argument("--case", action="append", default=[])
    args = ap.parse_args()
    cases = [tuple(c.split(":")) for c in args.case] or CASES
    ok = True
    for name, status, reason in cases:
        ok = check(args.replay, os.path.join(args.dumps, name), status, reason) and ok
    print("PASS" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
