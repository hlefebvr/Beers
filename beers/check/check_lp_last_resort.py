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
  tree-neos-3754480-nidda_0_100.blpd          unproven infeasibility (-r
      lp-lp pair-tree node LP): no exact proof exists, the leaving row's ray
      carries an entry of about 2e-10 on a column with an infinite bound;
      the recovery chain leaves it unanswered and the tolerance claim after
      the chain answers it (proof=tolerance: no point within a radius of
      about 1e12 of the unbounded sides); the standard solver: Infeasible.
  integer-tree-enigma-0.500000-seed1.blpd     pivot rejected: a fixed
      basic column 4.4e-6 above its bound at an optimal vertex; the leaving
      row's candidates are below the pivot threshold, the largest one (the
      logical of a row with an infinite side, |alpha| = 9.5e-8 scaled) among
      them; the standalone step passed it, flipped the bounded rest and was
      left without a candidate; it takes the small pivot instead; the standard
      solver: Optimal, the same objective.

  integer-tree-enigma-0.500000-seed4.blpd     unproven infeasibility (random
  integer-tree-enigma-0.500000-seed7.blpd     seeds 4 and 7): the leaving
      row's ray is no exact proof, its tableau has entries of about 1e-13
      on nonbasic columns with an infinite side; the tolerance test refused
      the ray as formed by default, whose relative drop of small equality
      row multipliers left residues on free basic columns up to 220 times
      their rounding bound; the same vector with those multipliers kept
      passes it, and the tolerance claim after the chain answers
      (proof=tolerance); the built-in simplex: Infeasible
      (testFarkasUndroppedTolerance, beers_unit_lp_dual_simplex).

The exact rules answer the Infeasible cases (proof=exact or certified)
except tree-neos-3754480-nidda_0_100 and the two enigma-0.500000 cases of
seeds 4 and 7, which the tolerance claim answers.

One case is a lambda-cleanup LP, replayed in the cleanup lane's
configuration and answered by the first attempt (no recovery step):

  cleanup-neos-3754480-nidda_0_100.blpd       (-r mip-lp) two lambda columns
      are negatives of each other to 3e-11, so the primal cleanup's
      entering column, wrong-signed by 0.027 tolD (within tolD, flagged only
      by the unboxed rule's tighter threshold), has pivots of about 5e-9
      only, below the pivot tolerance; the engine exempts it (as the
      standard solver stops there) instead of declining in every step of
      the recovery chain; the standard solver: Optimal, the same objective.

Usage: check_lp_last_resort.py --replay <beers-lp-replay> --dumps <dir>
       [--case <file>:<status>:<reason>[:<proof>[:<config>]] ...]
       (<reason> "-": answered without a recovery step; <proof> "-": none
       required; <config> the replay's --beers-config, default node)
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
    ("tree-neos-3754480-nidda_0_100.blpd", "Infeasible", "unproven_infeasible", "tolerance"),
    ("integer-tree-enigma-0.500000-seed1.blpd", "Optimal", "pivot_rejected"),
    ("integer-tree-enigma-0.500000-seed4.blpd", "Infeasible", "unproven_infeasible", "tolerance"),
    ("integer-tree-enigma-0.500000-seed7.blpd", "Infeasible", "unproven_infeasible", "tolerance"),
    ("cleanup-neos-3754480-nidda_0_100.blpd", "Optimal", "-", "-", "lane"),
]


def check(replay, path, status, reason, proof=None, config="node"):
    p = subprocess.run([replay, path, "--arms", "native,beers-lp",
                        "--beers-config", config, "--agree"],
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
    elif reason == "-" and (" recovery=- " not in engine[0] or " decline=- " not in engine[0]):
        errors.append("not answered by the first attempt")
    elif reason != "-" and (f" recovery=standalone:{reason} " not in engine[0] or " decline=- " not in engine[0]):
        errors.append(f"not answered by the standalone step after {reason}")
    elif status == "Infeasible" and proof is None and not re.search(r" proof=(exact|certified) ", engine[0]):
        errors.append("not answered by an exact rule")
    elif proof not in (None, "-") and f" proof={proof} " not in engine[0]:
        errors.append(f"not answered with proof={proof}")
    if len(native) != 1 or f" status={status} " not in native[0]:
        errors.append(f"the standard solver did not answer {status}")
    if not agree or agree.group(1) != "2" or agree.group(3) != "1":
        errors.append("the two answers do not agree")
    for e in errors:
        print(f"FAIL {name}: {e}")
    if errors:
        print(out[-3000:])
    elif reason == "-":
        print(f"ok {name}: {status} by the first attempt ({config} configuration)")
    else:
        print(f"ok {name}: {status} by the standalone step after {reason}" + (f" ({proof})" if proof else ""))
    return not errors


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replay", required=True)
    ap.add_argument("--dumps", required=True)
    ap.add_argument("--case", action="append", default=[])
    args = ap.parse_args()
    cases = [tuple(c.split(":")) for c in args.case] or CASES
    ok = True
    for case in cases:
        name, status, reason = case[:3]
        proof = case[3] if len(case) > 3 else None
        config = case[4] if len(case) > 4 else "node"
        ok = check(args.replay, os.path.join(args.dumps, name), status, reason, proof, config) and ok
    print("PASS" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
