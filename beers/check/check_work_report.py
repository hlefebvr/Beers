#!/usr/bin/env python3
"""The solve's own work W and the heuristics report (issue #461).

Each case solves one instance twice at -j 1 with -V, node-limited and with
the node heuristics' warm-up at 0 so node PADM runs, and checks:

  * the Work row: W > 0 and W at the end of the root <= W at the end;
  * W's joint part against an independent reading: at -j 1, without
    fallback or recovery LPs, it is the master joint LP's work, which the
    report prints as "Synthetic ticks" (HighsLpRelaxation::effort, read
    directly, not through the work accounts);
  * the Heuristics table: the rows that charge the root pool and the node
    pool add up to what those pools were charged (the "pools charged" line);
  * determinism: both runs print the same Work rows and the same table
    except for the wall column.

The -j 2 case solves K5050W12.KNP under -r mip-lp, whose asynchronous tree
restarts (check_async_tree_restart.py), and checks that the other tree
workers' work and the work of the workers a restart destroyed reach W
(not repeatable at -j 2: no two-run comparison).
"""
import os
import re
import subprocess
import sys

solver, instances = sys.argv[1:3]

WORK = re.compile(r"^  Work +([0-9.]+) effort-s(?: \(root ([0-9.]+)\))?$", re.M)
PARTS = re.compile(
    r"^ +([0-9.]+) joint LP, ([0-9.]+) face, ([0-9.]+) clean-up, "
    r"([0-9.]+) completion\n +([0-9.]+) probe, ([0-9.]+) SD root, "
    r"([0-9.]+) root race$", re.M)
ROW = re.compile(
    r"^    (?P<name>\S.{0,19}?) +(?P<calls>\d+) +(?P<pt0>\d+) +(?P<found>\d+)"
    r" +(?P<acc>\d+) +(?P<effort>[0-9.]+|-) +(?P<wall>[0-9.]+)  "
    r"(?P<stops>\d+(?:/\d+){6})  (?P<rest>.*)$", re.M)
SYNTH = re.compile(r"^  Synthetic ticks +([0-9]+)$", re.M)
WORKERS = re.compile(r"tree workers: ([0-9.]+) master, ([0-9.]+) others, "
                     r"([0-9.]+) retired$", re.M)
TPS = float(os.environ.get("BEERS_TICKS_PER_SEC", "2.1e8"))
POOLS = re.compile(r"pools charged: root (\S+) \(rows (\S+)\), "
                   r"node (\S+) \(rows (\S+)\)")


def run(instance, mode, nodes):
    env = dict(os.environ, BEERS_DETERMINISTIC="1", BEERS_NODE_HEUR_START="0")
    if mode == "mip-lp":
        env["BEERS_ALLOW_MIP_LP"] = "1"  # internal relaxation (solver_options.md)
    args = [solver, "-i", os.path.join(instances, instance), "-r", mode,
            "-t", "120", "-j", "1", "-V", "-o", f"mip_max_nodes={nodes}"]
    out = subprocess.run(args, env=env, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, timeout=300).stdout
    w = WORK.search(out)
    assert w, out
    total = float(w.group(1))
    assert total > 0.0, w.group(0)
    assert w.group(2) is not None, "no root W: " + w.group(0)
    root = float(w.group(2))
    assert 0.0 <= root <= total, w.group(0)
    p = PARTS.search(out)
    assert p, out
    parts = [float(x) for x in p.groups()]
    assert all(x >= 0.0 for x in parts), p.group(0)
    # the joint part is the master LP's own counter (printed to 0.0005)
    synth = SYNTH.search(out)
    assert synth, out
    joint_ticks = parts[0] * TPS
    assert abs(joint_ticks - float(synth.group(1))) <= 0.0005 * TPS + 1, (
        f"joint {parts[0]} effort-s = {joint_ticks:.0f} ticks, "
        f"Synthetic ticks {synth.group(1)}")
    rows = ROW.findall(out)
    assert rows, out
    pools = POOLS.search(out)
    assert pools, out
    root_pool, root_rows, node_pool, node_rows = map(float, pools.groups())
    assert abs(root_pool - root_rows) <= 1e-9 * max(1.0, root_pool), pools.group(0)
    assert abs(node_pool - node_rows) <= 1e-9 * max(1.0, node_pool), pools.group(0)
    # what is deterministic: every column but the wall
    table = [(r[0].strip(), r[1], r[2], r[3], r[4], r[5], r[7], r[8])
             for r in rows]
    return (w.group(0), p.group(0), tuple(table), pools.group(0)), out


cases = (
    # PADM with MIP blocks (its stall rescue included), CLNS, node PADM
    ("benchmark-mixed-integer/bmilplib_110_10", "mip-lp", 300),
    # the completion and its polish ahead of PADM, DVS
    ("benchmark-interdiction/general20-20-10-20-20-4", "lp-lp", 300),
)
node_pool_seen = False
for instance, mode, nodes in cases:
    a, out = run(instance, mode, nodes)
    b, _ = run(instance, mode, nodes)
    assert a == b, f"{instance} {mode}: not repeatable\n{a}\n{b}"
    node_pool_seen = node_pool_seen or "node pool" in out
    print(f"{instance} {mode}: {a[0].strip()}; {len(a[2])} rows; {a[3]}")
assert node_pool_seen, "no case ran node PADM"

# -j 2: the other workers and the destroyed ones (TreeSearchDriver::
# destroyOldWorkers retires their tallies at a restart).
env = {k: v for k, v in os.environ.items() if not k.startswith("BEERS_")}
env["BEERS_ALLOW_MIP_LP"] = "1"
off = ("bilevel_sd_exact_row=off", "bilevel_greedy=off",
       "bilevel_padm_root=off", "bilevel_padm_node=off",
       "bilevel_dvs_seeded=off", "bilevel_dvs_root_lp=off",
       "bilevel_dvs_no_point=off")
args = [solver, "-i", os.path.join(instances, "benchmark-interdiction/K5050W12.KNP"),
        "-r", "mip-lp", "-j", "2", "-t", "120", "-V"]
for o in off:
    args += ["-o", o]
out = subprocess.run(args, env=env, text=True, stdout=subprocess.PIPE,
                     stderr=subprocess.STDOUT, timeout=600).stdout
w = WORK.search(out)
m = WORKERS.search(out)
assert w and m, out
total = float(w.group(1))
master, others, retired = map(float, m.groups())
assert master > 0.0 and total >= master, (total, master)
restarted = re.search(r"^\[async-tree\] workers=([2-9]|\d\d+) .* restart$", out, re.M)
assert restarted, "the -j 2 tree did not restart: " + out[-3000:]
assert retired > 0.0, f"destroyed workers' work missing: {m.group(0)}"
# the last tree's other workers, synced at its end (0.159 to 0.173 effort-s
# on ten runs)
assert others > 0.0, f"the other workers' work missing: {m.group(0)}"
print(f"K5050W12.KNP mip-lp -j 2: W {total}; {m.group(0)}")
print("PASS")
