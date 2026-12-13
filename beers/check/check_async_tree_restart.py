#!/usr/bin/env python3
"""
CTest helper: tree restarts in the asynchronous parallel tree (issue #82;
parallel_tree_search.md, "Tree restarts in the asynchronous tree").

  stock  K5050W12.KNP under -r mip-lp at -j 2 (the asynchronous tree, the
         default): the stock huge-tree vote, cast at worker 0's dive ends,
         stops the fanned-out tree at a pause and restarts it
         (`[async-tree] ... restart`).  The -j 1 run restarts at node 1222
         and solves in under a second; without restarts the asynchronous
         tree does not solve it in 300 s.
         The run must restart in the asynchronous tree at least once and
         find the -j 1 optimum.  Control: the same run with
         mip_allow_restart=false fans out and never restarts.

usage: check_async_tree_restart.py <stock> <beers> <instance-root>
"""
import os
import re
import subprocess
import sys
from pathlib import Path

mode, solver, root = sys.argv[1], sys.argv[2], Path(sys.argv[3])
ENV = {k: v for k, v in os.environ.items() if not k.startswith("BEERS_")}
# The mixed model runs the internal mip-lp relaxation (solver_options.md).
ENV["BEERS_ALLOW_MIP_LP"] = "1"
MIPLP_TREE_HEUR_OFF = ("bilevel_greedy=off", "bilevel_padm_root=off",
                      "bilevel_padm_node=off", "bilevel_dvs_seeded=off",
                      "bilevel_dvs_root_lp=off", "bilevel_dvs_no_point=off")
ASYNC_RE = re.compile(r"^\[async-tree\] workers=(\d+) .*\)( restart)?$", re.M)


def run(instance, relax, threads, limit, *args, codes=(0,)):
    p = subprocess.run([solver, "-i", str(root / instance), "-r", relax,
                        "-j", str(threads), "-t", str(limit), "-V",
                        # under mip-lp the pair tree is under test, not
                        # the exact strong-duality formulation, nor the
                        # heuristics whose early incumbents end the tree
                        # (TestUtil.hpp, kMipLpTreeHeuristicsOff)
                        *(["-o", "bilevel_sd_exact_row=off"]
                          + [a for o in MIPLP_TREE_HEUR_OFF for a in ("-o", o)]
                          if relax == "mip-lp" else []), *args],
                       env=ENV, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=600)
    assert p.returncode in codes, p.stdout
    return p.stdout


def report(out, name):
    rep = out.rsplit("Solving report", 1)[-1]
    m = re.search(r"^  " + re.escape(name) + r" +(.*)$", rep, re.M)
    assert m, (name, out)
    return m.group(1).strip()


def trees(out):
    """(workers, restarted) of every asynchronous tree of the run."""
    return [(int(w), bool(r)) for w, r in ASYNC_RE.findall(out)]


def fanned_out(out):
    w1 = re.search(r"^\[worker-profile\] .* w1=([0-9.e+-]+)s", out, re.M)
    assert w1 and float(w1.group(1)) > 0, out


if mode == "stock":
    inst = "benchmark-interdiction/K5050W12.KNP"
    ref = run(inst, "mip-lp", 1, 60)
    assert report(ref, "Status") == "Optimal", ref
    assert "Restarting search from the root node" in ref, ref
    optimum = float(report(ref, "Primal bound"))

    out = run(inst, "mip-lp", 2, 120)
    t = trees(out)
    assert any(w > 1 and r for w, r in t), (t, out)
    assert report(out, "Status") == "Optimal", out
    got = float(report(out, "Primal bound"))
    assert abs(got - optimum) <= 1e-6 * max(1.0, abs(optimum)), (optimum, got)
    print(f"stock: -j 2 asynchronous trees {t}, optimum {got} (-j 1 {optimum})")

    # Control: restarts off.  The tree fans out and never restarts; the
    # time limit ends it (exit 3) or it solves.
    ctl = run(inst, "mip-lp", 2, 10,
              "-o", "mip_allow_restart=false", codes=(0, 3))
    t = trees(ctl)
    assert t and all(w > 1 and not r for w, r in t), (t, ctl)
    assert "Restarting search" not in ctl, ctl
    fanned_out(ctl)
    print(f"stock control: restarts off, asynchronous trees {t}")
else:
    sys.exit(f"unknown mode {mode}")
