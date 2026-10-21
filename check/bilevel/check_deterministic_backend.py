#!/usr/bin/env python3
"""Backend-self repeatability controls, bounded by nodes/work, never wall ratios."""
import os
import pathlib
import re
import subprocess
import sys

solver, instances, backend = sys.argv[1:4]
root = pathlib.Path(instances)

def execute(instance, mode, threads, active_budget=False, sequential_lanes=False):
    env = dict(os.environ, HBS_DETERMINISTIC='1')
    if sequential_lanes:
        env['HBS_PADM_LANES'] = '2'
    if active_budget:
        env.update(HBS_TICKS_PER_SEC='1', HBS_PADM_DEBUG='1',
                   HBS_HEUR_COMPLETION_UNCAPPED='0', HBS_HEUR_POOL_FRAC='0.0001')
    args = [solver, '-i', str(root / instance), '-r', mode, '-t', '60',
            '-j', str(threads), '--lp-backend', backend, '--parallel-tree',
            '--highs-option', f'threads={threads}',
            '--highs-option', 'parallel=on',
            '--highs-option', f'mip_max_nodes={25 if active_budget else 50}', '-V']
    run = subprocess.run(args, env=env, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, timeout=90)
    # Node-limited solves use the driver's limit exit code.
    assert run.returncode in (0, 4), run.stdout
    assert re.search(r'^  Threads +1$', run.stdout, re.M), run.stdout
    assert 'backend work budgets, serial scheduling' in run.stdout, run.stdout
    report = run.stdout.rsplit('Solving report', 1)[-1]
    signature = []
    for name in ('Status', 'Primal bound', 'Dual bound', 'Nodes', 'LP iterations',
                 'Synthetic ticks', 'Repair LPs', 'Cuts'):
        match = re.search(r'^  ' + re.escape(name) + r' +(.*)$', report, re.M)
        assert match, (name, run.stdout)
        signature.append(match.group(1))
    assert signature[0] != 'Time limit reached', run.stdout
    assert signature[3] == str(25 if active_budget else 50), run.stdout
    if active_budget:
        # This is an exercised budget gate, not just repeats of an easy optimum.
        assert '[dvs-nopoint] result=skip-budget' in run.stdout, run.stdout
        assert 'deterministic structural budget exhausted' in run.stdout, run.stdout
    return tuple(signature)

for instance, mode, binding in (
    ('benchmark-interdiction/hp1.dat-100', 'mip-lp', False),
    ('benchmark-interdiction/general20-20-10-20-20-4', 'lp-lp', True),
):
    reference = execute(instance, mode, 1, binding)
    for threads in (2, 1, 2):
        actual = execute(instance, mode, threads, binding)
        assert actual == reference, (backend, mode, reference, actual)
    print(backend, mode, 'binding budget' if binding else 'node budget', reference)

# The opt-in sequential PADM twin lane is reachable even at effective j1.
# It must use the same work policy, without a relative phase-wall stop.
reference = execute('benchmark-interdiction/general20-20-10-20-20-4',
                    'lp-lp', 1, True, True)
assert execute('benchmark-interdiction/general20-20-10-20-20-4',
               'lp-lp', 2, True, True) == reference

# Optional timing-based pipeline is an explicit error, never silently enabled.
slater = subprocess.run([solver, '-i', str(root / 'synthetic/synth_optimistic'),
                         '--lp-backend', backend], text=True, stdout=subprocess.PIPE,
                        stderr=subprocess.STDOUT,
                        env=dict(os.environ, HBS_DETERMINISTIC='1', HBS_SLATER='1'), timeout=30)
assert slater.returncode == 1 and 'HBS_SLATER requires HBS_DETERMINISTIC=0' in slater.stdout, slater.stdout
print('Deterministic serial admission and backend-self signatures repeat')
