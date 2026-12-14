#!/usr/bin/env python3
"""
A/B two beers builds over a list of instances, without lying about it.

WHY THIS EXISTS
---------------
The obvious harness -- run both builds, diff "Status + Primal bound" as a string
-- produces FALSE ALARMS, and did so twice in one session:

  * general20-20-10-20-20-8: the mutated build reported a BETTER "proven
    optimal" than the reference. Looked like unsoundness. It was not: the
    reference had merely TIMED OUT holding a worse incumbent, and the plain
    solver proves optimality at exactly the mutated value.
  * OR30x250-0.50_7.dat-0: base 51359.78 vs new 52047.81, both time-limited.
    Looked like a regression from a pure rename. It was not: the BASELINE
    disagrees with itself across repeated runs (51359.78 / 52238.59 / 52238.59,
    node counts varying ~4%), and the "new" value sits inside that spread.

Both have the same root cause. A time-limited run stops on the WALL CLOCK, so
which incumbent it happens to be holding is machine- and load-dependent. Two
such numbers are not comparable, and an incumbent from a timed-out run is not a
statement about the optimum at all.

WHAT THIS DOES INSTEAD
----------------------
Classify per instance, and only draw a conclusion where one is available:

  BOTH OPTIMAL      -> compare objectives. A mismatch is a REAL defect.
  BOTH TIME-LIMITED -> report, do not compare. Optionally compare DUAL bounds
                       as a soft signal, never as a verdict.
  STATUS DIFFERS    -> candidate only. Re-run the BASELINE --repeat times to
                       measure its own variance before blaming the change; an
                       instance that is unstable against itself cannot indict
                       anything.

Exit 0 if no real mismatch was found, 1 otherwise. "No conclusion available"
is reported loudly rather than counted as agreement.

Usage:
  ab_compare.py --base <binary> --new <binary> --instances <file>
                [--time-limit 60] [--repeat 3] [--args "-r lp-lp"]

--instances is a file of instance stems, one per line (no .mps.gz suffix).
"""

import argparse
import os
import re
import subprocess
import sys

OBJ_TOL = 1e-6

# A number, INCLUDING a negative exponent. The naive "(-?[\d.eE+]+)" omits the
# minus inside the class, so "1.5e-10" captures "1.5e" and float() raises.
NUM = r"([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)"


def parse(out):
    def grab(pat, cast=str):
        m = re.search(pat, out, re.MULTILINE)
        return cast(m.group(1)) if m else None
    return {
        "status": grab(r"^\s*Status\s+(.+?)\s*$"),
        "primal": grab(r"^\s*Primal bound\s+" + NUM, float),
        "dual": grab(r"^\s*Dual bound\s+" + NUM, float),
        "nodes": grab(r"^\s*Nodes\s+(\d+)", int),
    }


def run(binary, stem, time_limit, extra):
    cmd = [binary, "-i", stem] + extra + ["-t", str(time_limit)]
    try:
        p = subprocess.run(cmd, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, universal_newlines=True,
                           timeout=6 * time_limit + 120)
    except subprocess.TimeoutExpired:
        return {"status": "HARD-TIMEOUT", "primal": None, "dual": None,
                "nodes": None}
    r = parse(p.stdout)
    # A crash must not masquerade as "no data". Without this a segfault parses
    # to all-None on BOTH sides, compares equal, and lands in the harmless
    # no-verdict bucket -- the harness would report a segfaulting build as
    # nothing to see.
    #
    # The exit status now CARRIES the outcome (RunBeers.cpp:
    # 0 optimal, 2 infeasible, 3 time limit, 4 numeric or other solve error,
    # 7 memory limit, 8 node, solution or iteration limit, 9 objective target
    # reached, 10 unbounded relaxation, 11 unbounded), so a bare `!= 0` would relabel every legitimate
    # time-limit run as "EXIT-3" and wipe out the comparison. Only a code
    # outside that set -- 1 (usage / unreadable instance / exception), a
    # signal-derived 128+n, or 5/6, which RunBeers never produces -- means
    # the run produced no result.
    if p.returncode not in (0, 2, 3, 4, 7, 8, 9, 10, 11):
        r["status"] = "EXIT-%d" % p.returncode
    return r


def close(a, b):
    if a is None or b is None:
        return False
    return abs(a - b) <= OBJ_TOL * max(1.0, abs(a), abs(b))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--instances", required=True)
    ap.add_argument("--time-limit", type=int, default=60)
    ap.add_argument("--repeat", type=int, default=3,
                    help="baseline re-runs used to measure its own variance "
                         "before a status difference is called a regression")
    ap.add_argument("--args", default="-r lp-lp")
    a = ap.parse_args()
    extra = a.args.split()

    with open(a.instances) as f:
        stems = [l.strip() for l in f if l.strip() and not l.startswith("#")]

    real, incomparable, unstable, agree = [], [], [], []

    for stem in stems:
        name = os.path.basename(stem)
        rb = run(a.base, stem, a.time_limit, extra)
        rn = run(a.new, stem, a.time_limit, extra)
        sb, sn = rb["status"], rn["status"]

        if sb == "Optimal" and sn == "Optimal":
            if rb["primal"] is None or rn["primal"] is None:
                # Claimed optimal but no parsable objective -> the output shape
                # changed under us. Refuse to guess; a silent skip here would
                # quietly shrink the corpus the verdict rests on.
                real.append(name)
                print("UNPARSABLE %-42s optimal but no objective parsed "
                      "(base=%r new=%r)" % (name, rb["primal"], rn["primal"]))
            elif close(rb["primal"], rn["primal"]):
                agree.append(name)
                print("AGREE      %-42s optimal %.9g" % (name, rb["primal"]))
            else:
                real.append(name)
                print("MISMATCH   %-42s base %.9g  new %.9g   <-- REAL"
                      % (name, rb["primal"], rn["primal"]))
        elif sb == sn:
            # Both stopped early. Their incumbents are wall-clock artefacts.
            incomparable.append(name)
            note = ""
            if rb["dual"] is not None and rn["dual"] is not None:
                note = "  dual %.6g vs %.6g (soft)" % (rb["dual"], rn["dual"])
            print("NO-VERDICT %-42s both %-20s%s" % (name, sb, note))
        else:
            # Status differs. Before blaming the change, find out whether
            # EITHER build is stable against itself on this instance. Re-running
            # only the baseline would call it REAL whenever the NEW build is the
            # unstable one -- the same false-positive, just relocated.
            seen_b, seen_n = {sb}, {sn}
            for _ in range(max(0, a.repeat - 1)):
                seen_b.add(run(a.base, stem, a.time_limit, extra)["status"])
                seen_n.add(run(a.new, stem, a.time_limit, extra)["status"])
            if len(seen_b) > 1 or len(seen_n) > 1:
                unstable.append(name)
                print("UNSTABLE   %-42s base gives %s, new gives %s over %d "
                      "runs -- neither can indict the other"
                      % (name, "/".join(sorted(seen_b)),
                         "/".join(sorted(seen_n)), a.repeat))
            else:
                real.append(name)
                print("STATUS     %-42s base %s  new %s   <-- REAL "
                      "(baseline stable over %d runs)"
                      % (name, sb, sn, a.repeat))

    print("\n%d agree, %d real, %d no-verdict (time-limited), %d unstable"
          % (len(agree), len(real), len(incomparable), len(unstable)))
    if incomparable:
        print("NOTE: %d instance(s) yielded NO conclusion. They are not "
              "evidence of agreement." % len(incomparable))
    if real:
        print("REAL differences: " + ", ".join(real))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
