#!/usr/bin/env python3
"""Node PADM must stop at its work budget inside a block solve.

Under HBS_DETERMINISTIC the global deadline is node PADM's only wall stop,
so its work budget has to bind within an LP block solve, not only between
solves.  A tiny policy rate (HBS_TICKS_PER_SEC) makes every node-PADM budget
far smaller than the first block solve on neos-1337307_0_100: an unclamped
solve overshoots it about 40x, the clamp stops it within one simplex
iteration or refactorization.
"""
import os
import pathlib
import re
import subprocess
import sys

solver, instances = sys.argv[1:3]
instance = pathlib.Path(instances) / 'benchmark-pure-integer' / 'neos-1337307_0_100'
env = dict(os.environ, HBS_DETERMINISTIC='1', HBS_TICKS_PER_SEC='1000000',
           HBS_PADM_DEBUG='1')
run = subprocess.run([solver, '-i', str(instance), '-r', 'lp-lp', '-t', '120',
                      '-j', '1', '--highs-option', 'mip_max_nodes=200', '-V'],
                     env=env, text=True, stdout=subprocess.PIPE,
                     stderr=subprocess.STDOUT, timeout=300)
# 0 optimal, 3 time limit; the node limit reports through the limit status.
assert run.returncode in (0, 3, 4), run.stdout
assert 'backend work budgets, serial scheduling' in run.stdout, run.stdout
runs = re.findall(r'^\[padm-node-dbg\] run=(\d+) budget_ticks=(\S+) '
                  r'ticks_used=(\S+) ', run.stdout, re.M)
# The gate fired: node PADM ran under a positive work budget.
assert runs, run.stdout
for number, budget, used in runs:
    budget, used = float(budget), float(used)
    assert budget > 0, run.stdout
    # Slack: the clamp is evaluated once per simplex iteration.
    assert used <= 1.05 * budget, (number, budget, used)
print(f'{len(runs)} node PADM run(s) stopped within their work budgets:',
      [(float(b), float(u)) for _, b, u in runs])
