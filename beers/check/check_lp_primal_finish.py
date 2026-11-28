#!/usr/bin/env python3
"""
CTest helper: the primal finish of the Optimal exit (DualSimplex::primalFinish).
Replays a dumped strong-branching trial of rndgraph-80_1-3-3_007 (-r lp-lp)
whose vertex is optimal within the tolerances but carries boxed columns with
sub-tolerance wrong signs: the exit's flips and the dual iterations they
cause returned to the same pivots until the round caps were used up, in
every restart of the recovery chain, and the engine declined.  The engine's
node configuration must answer it Optimal in its first attempt (no
recovery step) at the standard solver's objective.

Usage: check_lp_primal_finish.py --replay <beers-lp-replay> --dump <file>
"""
import argparse
import re
import subprocess
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replay", required=True)
    ap.add_argument("--dump", required=True)
    args = ap.parse_args()
    p = subprocess.run([args.replay, args.dump, "--arms", "native,beers-lp",
                        "--beers-config", "node", "--agree"],
                       capture_output=True, text=True, timeout=120)
    out = p.stdout + p.stderr
    engine = [l for l in out.splitlines()
              if l.startswith("LPREPLAY ") and "arm=beers-lp" in l]
    native = [l for l in out.splitlines()
              if l.startswith("LPREPLAY ") and "arm=native" in l]
    agree = re.search(r"^LPREPLAY_AGREE .*definitive=(\d+) of=(\d+) .*ok=(\d)",
                      out, re.M)
    ok = True
    if p.returncode != 0:
        print(f"FAIL: replay exit status {p.returncode}")
        ok = False
    if len(engine) != 1 or " status=Optimal " not in engine[0]:
        print("FAIL: the engine did not answer Optimal")
        ok = False
    elif " recovery=- " not in engine[0] or " decline=- " not in engine[0]:
        print("FAIL: the engine needed a recovery step")
        ok = False
    if len(native) != 1 or " status=Optimal " not in native[0]:
        print("FAIL: the standard solver did not answer Optimal")
        ok = False
    if not agree or agree.group(1) != "2" or agree.group(3) != "1":
        print("FAIL: the two answers do not agree")
        ok = False
    if not ok:
        print(out[-3000:])
    print("PASS" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
