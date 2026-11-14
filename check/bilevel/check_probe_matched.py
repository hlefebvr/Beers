#!/usr/bin/env python3
"""Matched-control check for complementarity-probe policy gates.

Runs the solver twice on one instance with the same binary: the TEST arm
(gate on) and a CONTROL arm (gate off), both with --common environment.
Probe decision counts depend on the LP pivot path, which moves with
last-bit floating-point differences (FMA contraction on ARM64, compiler,
perturbation): an absolute count ("6 sides decided") is platform-fragile.
The gate's effect relative to its own control on the same build is not.

Checks: both arms Optimal with equal objective (and the reference optimum
when known), every --require pattern in the TEST output, and every
--expect relation "metric OP control" (metric: decided, scanned; OP: <, <=,
==, >=, >).  decided = "Compl. probe N sides decided" of the root,
scanned = the first "[probe] pass done: scanned=N".
"""
import argparse
import math
import os
import re
import subprocess
import sys

from check_kkt_bounds import load_reference_optimum


def env_of(spec):
    out = {}
    for kv in filter(None, (spec or "").split(";")):
        k, v = kv.split("=", 1)
        out[k] = v
    return out


def run(args, env):
    p = subprocess.run(args, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       timeout=600)
    return p.stdout


def parse(text):
    st = re.findall(r"^\s*Status\s+(\S.*?)\s*$", text, re.M)
    ob = re.findall(r"^\s*Primal bound\s+(\S+)\s*$", text, re.M)
    dec = re.findall(r"Compl\. probe +(\d+) sides? decided", text)
    sc = re.findall(r"\[probe\] pass done: scanned=(\d+)", text)
    return {"status": st[-1] if st else None, "objective": float(ob[-1]) if ob else None,
            "decided": int(dec[0]) if dec else None, "scanned": int(sc[0]) if sc else None}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--solver", required=True)
    ap.add_argument("--instance", required=True)
    ap.add_argument("--time-limit", default="60")
    ap.add_argument("--common", default="")
    ap.add_argument("--test", default="")
    ap.add_argument("--control", default="")
    ap.add_argument("--require", action="append", default=[])
    ap.add_argument("--expect", action="append", default=[])
    a = ap.parse_args()
    base = dict(os.environ)
    base.update(env_of(a.common))
    args = [a.solver, "-i", a.instance, "-r", "lp-lp", "-t", a.time_limit, "-j", "1"]
    out_t = run(args, dict(base, **env_of(a.test)))
    out_c = run(args, dict(base, **env_of(a.control)))
    t, c = parse(out_t), parse(out_c)
    print("test   :", t)
    print("control:", c)
    fails = []
    for name, r in (("test", t), ("control", c)):
        if r["status"] != "Optimal" or r["objective"] is None:
            fails.append(f"{name} arm not Optimal: {r}")
    if not fails:
        if not math.isclose(t["objective"], c["objective"], rel_tol=1e-6, abs_tol=1e-6):
            fails.append(f"objectives differ: {t['objective']} vs {c['objective']}")
        ref = load_reference_optimum(a.instance)
        if ref is not None and not math.isclose(t["objective"], ref, rel_tol=1e-4, abs_tol=1e-6):
            fails.append(f"objective {t['objective']} != reference {ref}")
    for pat in a.require:
        if not re.search(pat, out_t):
            fails.append(f"test output does not match required pattern {pat!r}")
    ops = {"<": lambda x, y: x < y, "<=": lambda x, y: x <= y, "==": lambda x, y: x == y,
           ">=": lambda x, y: x >= y, ">": lambda x, y: x > y}
    for e in a.expect:
        m = re.fullmatch(r"\s*(decided|scanned)\s*(<=|>=|==|<|>)\s*control\s*", e)
        if not m:
            fails.append(f"bad --expect {e!r}")
            continue
        k, op = m.groups()
        if t[k] is None or c[k] is None or not ops[op](t[k], c[k]):
            fails.append(f"expected {k} {op} control: test {t[k]} control {c[k]}")
    if fails:
        for f in fails:
            print("FAIL:", f)
        print("---- test output tail ----")
        print("\n".join(out_t.splitlines()[-60:]))
        return 1
    print("OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
