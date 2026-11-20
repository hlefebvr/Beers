#!/usr/bin/env python3
"""Ordinary MIPs are untouched by the node-LP engine.

Runs the plain `highs` binary on five MIPs of check/instances (threads 1,
gap 0) twice: with the default options and with bilevel_node_lp_engine off.
Both arms must end Optimal with the same objective, node count and LP
iterations (the engine never routes an ordinary MIP's LPs, and the shared
MIP code it hooks into must behave the same with it on or off).  On x86-64
Linux the counts must also equal the stored ones, which the in-tree
(untuned) LP side produced; elsewhere (other compilers
and FMA contraction move pivot paths) only the objective is compared with them.
"""
import argparse
import os
import platform
import re
import subprocess
import sys
import tempfile

# instance: (objective, nodes, LP iterations) of the in-tree (untuned) LP side
REFERENCE = {
    "bell5": (8966406.49152, 1076, 4528),
    "dcmulti": (188182.0, 15, 9754),
    "egout": (568.1007, 1, 39),
    "p0548": (8691.0, 0, 330),
    "rgn": (82.19999924, 1, 1574),
}


def run(highs, mps, options):
    env = dict(os.environ)
    for k in list(env):
        if k.startswith("BEERS_"):
            del env[k]
    proc = subprocess.run([highs, mps, "--options_file", options], env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          universal_newlines=True, timeout=600)
    out = proc.stdout

    def last(rx):
        m = re.findall(rx, out, re.M)
        return m[-1].strip() if m else None

    return (last(r"^\s*Status\s+(.+)$"), last(r"^\s*Primal bound\s+(\S+)"),
            last(r"^\s*Nodes\s+(\d+)"), last(r"^\s*LP iterations\s+(\d+)"))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--highs", required=True)
    p.add_argument("--instances", required=True)
    a = p.parse_args()
    exact = platform.machine() in ("x86_64", "AMD64") and sys.platform.startswith("linux")
    common = "threads = 1\nmip_rel_gap = 0\ntime_limit = 300\n"
    with tempfile.NamedTemporaryFile("w", suffix=".opt", delete=False) as f:
        f.write(common)
        options = f.name
    with tempfile.NamedTemporaryFile("w", suffix=".opt", delete=False) as f:
        f.write(common + "bilevel_node_lp_engine = false\n")
        options_off = f.name
    failures = 0
    try:
        for name, (obj, nodes, iters) in REFERENCE.items():
            mps = os.path.join(a.instances, name + ".mps")
            on = run(a.highs, mps, options)
            off = run(a.highs, mps, options_off)
            ok = on == off and on[0] == "Optimal" and on[1] is not None
            ok = ok and abs(float(on[1]) - obj) <= 1e-6 * max(1.0, abs(obj))
            if exact:
                ok = ok and on[2] == str(nodes) and on[3] == str(iters)
            print(f"{name}: engine default {on}, engine off {off}, reference "
                  f"{(obj, nodes, iters)}{'' if exact else ' (objective only)'}: "
                  f"{'ok' if ok else 'FAIL'}")
            failures += not ok
    finally:
        os.unlink(options)
        os.unlink(options_off)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
