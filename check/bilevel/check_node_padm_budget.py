#!/usr/bin/env python3
"""Node PADM must stop at its work budget inside a block solve.

Under HBS_DETERMINISTIC the global deadline is node PADM's only wall stop,
so its work budget binds inside an LP block solve, not only between solves:
at 1x the remaining budget once the search holds an incumbent, and only as
a safety clamp at kNodePadmSafetyClampFactor (5) x before that.  A tiny
policy rate (HBS_TICKS_PER_SEC) makes every node-PADM budget far smaller
than the first block solve on neos-1337307_0_100: unclamped, that solve
overshoots it 20-40x; the clamp stops it within one simplex iteration or
refactorization of the cap.
"""
import os
import pathlib
import re
import subprocess
import sys

SAFETY_FACTOR = 5.0
SLACK = 1.05

solver, instances = sys.argv[1:3]
instance = pathlib.Path(instances) / 'benchmark-pure-integer' / 'neos-1337307_0_100'


def node_runs(extra_env, extra_args):
    env = dict(os.environ, HBS_DETERMINISTIC='1', HBS_TICKS_PER_SEC='1000000',
               HBS_PADM_DEBUG='1', **extra_env)
    run = subprocess.run([solver, '-i', str(instance), '-r', 'lp-lp', '-t', '120',
                          '-j', '1', '--highs-option', 'mip_max_nodes=200', '-V']
                         + extra_args, env=env, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, timeout=300)
    # 0 optimal, 3 time limit, 4 other limit (the node limit).
    assert run.returncode in (0, 3, 4), run.stdout
    assert 'backend work budgets, serial scheduling' in run.stdout, run.stdout
    runs = re.findall(r'^\[padm-node-dbg\] run=(\d+) incumbent=(\d) clamp=(\S+)x '
                      r'clamp_hits=(\d+) budget_ticks=(\S+) ticks_used=(\S+) ',
                      run.stdout, re.M)
    assert runs, run.stdout
    return [(int(n), inc == '1', float(c), int(h), float(b), float(u))
            for n, inc, c, h, b, u in runs]


# With an incumbent (the default root heuristics find one): 1x the budget.
with_inc = node_runs({}, [])
assert all(inc for _, inc, *_ in with_inc), with_inc
for number, _, factor, _, budget, used in with_inc:
    assert used <= SLACK * budget, ('incumbent run over budget', number, budget, used)
    assert factor == 1.0 and budget > 0, with_inc

# No incumbent: root heuristics, HiGHS heuristics and the lambda overlay off,
# and node PADM at every published node from the start (no warm-up), so it
# runs before the tree's first feasible leaf.
no_inc = node_runs({'HBS_LAMBDA_CLEANUP': '0', 'HBS_PADM_NODE': '1',
                    'HBS_NODE_HEUR_START': '0'},
                   ['--no-builtin-root-heur',
                    '--highs-option', 'mip_heuristic_effort=0',
                    '--highs-option', 'mip_heuristic_run_feasibility_jump=false'])
first = [r for r in no_inc if not r[1]]
assert first, ('no node-PADM run without an incumbent', no_inc)
for number, _, factor, _, budget, used in first:
    assert used <= SLACK * SAFETY_FACTOR * budget, \
        ('no-incumbent run over the safety clamp', number, budget, used)
    assert factor == SAFETY_FACTOR and budget > 0, no_inc

print('node PADM within budget: incumbent', with_inc, 'no incumbent', first)
