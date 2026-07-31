#!/usr/bin/env python3
"""
CTest helper: assert the product-triple presolve remap is ALIVE and CORRECT.

Why this test exists
--------------------
The product links (HighsLp::bilevel_.product) are pushed from original into
presolved column space by HighsMipSolverData::remapProductTriples() at every
presolve round.  A bug there is SILENT: an index that is stale but still in
range addresses a different column, and the solver reports a plausible answer
rather than crashing.

The benchmark corpus cannot catch that.  Measured while the remap was written:
rotating every mapped index, or just z_col, changes the search substantially
(node counts swing ~25%) yet NEVER changed the answer -- 14/14 instances on the
2AP05 family, 7/7 under the sharper z-only mutation.  That is structural, not
luck: the z columns are contiguous (first_aux_var_idx_ + p) and structurally
interchangeable, so a rotated clamp lands on a near-identical valid range.  So
"the corpus is green" is not evidence that the mapping is right, and a
regression here would ship unnoticed.

What this asserts instead
-------------------------
1. CORRECTNESS -- the run reproduces the known reference optimum.
2. THE REMAP RAN -- a "[product-remap] N/M triples survive" line appears with
   N > 0.  Catches the remap never being called, or dropping everything.
3. THE MAPPED INDICES ARE ACTUALLY READ -- re-running with
   HBS_PRODUCT_PROP_MUT_Z set must CHANGE the node count.  This is the load
   bearing check.  Deliberately corrupting the mapping can only alter the
   search if a consumer is really reading it, so if a future change silently
   disables the feature -- which is exactly what the old
   `model_ != orig_model_` guard did, since HPresolve::okSetInput repoints
   model_ unconditionally -- the counts become identical and this test fails.
   A guard that silently refuses is otherwise indistinguishable from a feature
   that simply never helped.

Note (3) intentionally does NOT assert the mutated objective is wrong.  It
usually is not, for the structural reason above; asserting it would make the
test flaky and would be asserting something known to be false.

Exit 0 — all assertions hold.  Exit 1 — otherwise.
"""

import argparse
import os
import re
import subprocess
import sys

REF_TOL = 1e-4
REF_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "reference_optima.txt")


def load_reference_optimum(instance_base):
    name = os.path.basename(instance_base)
    try:
        with open(REF_FILE) as f:
            for line in f:
                line = line.split("#", 1)[0].strip()
                if not line:
                    continue
                parts = line.split()
                if len(parts) >= 2 and parts[0] == name:
                    return float(parts[1])
    except (OSError, ValueError):
        pass
    return None


def run(solver, instance, time_limit, extra_env):
    env = dict(os.environ)
    env["HBS_PRODUCT_PROP"] = "1"
    env["HBS_PRODUCT_PROP_DEBUG"] = "1"
    env.update(extra_env)
    cmd = [solver, "-i", instance, "-r", "lp-lp", "-R", "-t", str(time_limit)]
    proc = subprocess.run(cmd, env=env, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, universal_newlines=True,
                          timeout=6 * time_limit + 120)
    return proc.returncode, proc.stdout


def parse_nodes(out):
    m = re.search(r"^\s*Nodes\s+(\d+)", out, re.MULTILINE)
    return int(m.group(1)) if m else None


def parse_objective(out):
    m = re.search(r"^\s*Primal bound\s+(-?[\d.eE+]+)", out, re.MULTILINE)
    return float(m.group(1)) if m else None


def parse_survivors(out):
    # "[product-remap] 10/10 triples survive presolve (0 dropped ...), gen 1"
    best = None
    for m in re.finditer(r"\[product-remap\]\s+(\d+)/(\d+)\s+triples survive",
                         out):
        kept, total = int(m.group(1)), int(m.group(2))
        if best is None:
            best = (kept, total)
    return best


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--kkt-solver", required=True)
    p.add_argument("--instance", required=True)
    p.add_argument("--time-limit", type=int, default=60)
    p.add_argument("--mut-z", default="3",
                   help="z_col rotation used for the liveness probe")
    a = p.parse_args()

    failures = []

    def check(ok, what):
        print(("ok:   " if ok else "FAIL: ") + what)
        if not ok:
            failures.append(what)

    rc, base_out = run(a.kkt_solver, a.instance, a.time_limit, {})
    if rc != 0:
        print("FAIL: baseline run exited %d" % rc)
        print(base_out[-4000:])
        return 1

    # (2) the remap ran and kept something
    surv = parse_survivors(base_out)
    check(surv is not None,
          "remap ran (a [product-remap] line was emitted)")
    if surv is None:
        print(base_out[-4000:])
        return 1
    kept, total = surv
    check(kept > 0,
          "remap kept %d/%d triples (a run keeping none proves nothing "
          "downstream)" % (kept, total))

    # (1) correctness against independently-established ground truth
    obj = parse_objective(base_out)
    ref = load_reference_optimum(a.instance)
    check(obj is not None, "baseline reported an objective")
    if ref is None:
        print("FAIL: no reference optimum for %s in reference_optima.txt"
              % os.path.basename(a.instance))
        return 1
    if obj is not None:
        rel = abs(obj - ref) / max(1.0, abs(ref))
        check(rel <= REF_TOL,
              "objective %.9g matches reference %.9g" % (obj, ref))

    base_nodes = parse_nodes(base_out)
    check(base_nodes is not None, "baseline reported a node count")

    # (3) the mapped indices are genuinely consumed
    rc2, mut_out = run(a.kkt_solver, a.instance, a.time_limit,
                       {"HBS_PRODUCT_PROP_MUT_Z": a.mut_z})
    if rc2 != 0:
        print("FAIL: mutated run exited %d" % rc2)
        return 1
    mut_nodes = parse_nodes(mut_out)
    check(mut_nodes is not None, "mutated run reported a node count")

    if base_nodes is not None and mut_nodes is not None:
        check(base_nodes != mut_nodes,
              "corrupting the mapping (MUT_Z=%s) changes the search "
              "(%d -> %d nodes), so a consumer really reads the mapped "
              "indices" % (a.mut_z, base_nodes, mut_nodes))

    if failures:
        print("\n%d assertion(s) failed" % len(failures))
        return 1
    print("\nall remap liveness assertions hold")
    return 0


if __name__ == "__main__":
    sys.exit(main())
