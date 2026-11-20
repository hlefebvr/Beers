#!/usr/bin/env python3
"""Backend-self repeatability controls, bounded by nodes/work, never wall ratios."""
import os
import pathlib
import re
import subprocess
import sys

solver, instances = sys.argv[1:3]
root = pathlib.Path(instances)

# At -j 1, deterministic mode still overrides raw backend parallel settings.
def execute(instance, mode, override_threads, active_budget=False, sequential_lanes=False):
    env = dict(os.environ, BEERS_DETERMINISTIC='1')
    if sequential_lanes:
        env['BEERS_TEST_PADM_LANES_SEQUENTIAL'] = '1'
    if active_budget:
        env.update(BEERS_TICKS_PER_SEC='1', BEERS_PADM_DEBUG='1',
                   BEERS_HEUR_COMPLETION_UNCAPPED='0', BEERS_HEUR_POOL_FRAC='0.0001')
    args = [solver, '-i', str(root / instance), '-r', mode, '-t', '60',
            '-j', '1',
            '--highs-option', f'threads={override_threads}',
            '--highs-option', 'parallel=on',
            '--highs-option', f'mip_max_nodes={25 if active_budget else 50}', '-V']
    run = subprocess.run(args, env=env, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, timeout=90)
    # Node-limited solves use the driver's limit exit code.
    assert run.returncode in (0, 4), run.stdout
    assert re.search(r'^  Threads +1(?: \(requested [0-9]+; deterministic mode\))?$', run.stdout, re.M), run.stdout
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
        assert actual == reference, (mode, reference, actual)
    print(mode, 'binding budget' if binding else 'node budget', reference)

# The opt-in sequential PADM twin lane is reachable even at effective j1.
# It must use the same work policy, without a relative phase-wall stop.
reference = execute('benchmark-interdiction/general20-20-10-20-20-4',
                    'lp-lp', 1, True, True)
assert execute('benchmark-interdiction/general20-20-10-20-20-4',
               'lp-lp', 2, True, True) == reference

print('Deterministic serial admission and backend-self signatures repeat')

# The standalone driver's explicit thread request overrides the serial policy,
# even when a parent environment explicitly enables determinism. Keep a j1
# control for the unset/1 defaults and for the explicit wall-mode opt-out.
for deterministic in (None, '0', '1'):
    for threads in (1, 2, 4):
        env = dict(os.environ)
        env.pop('BEERS_DETERMINISTIC', None)
        if deterministic is not None:
            env['BEERS_DETERMINISTIC'] = deterministic
        run = subprocess.run(
            [solver, '-i', str(root / 'synthetic/synth_elastic'), '-j', str(threads),
             '-t', '30'], env=env, text=True, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, timeout=45)
        assert run.returncode == 0, run.stdout
        assert re.search(r'^  Threads +' + str(threads) + r'$', run.stdout, re.M), run.stdout
        want = 'yes' if threads == 1 and deterministic != '0' else 'no'
        assert re.search(r'^  Deterministic +' + want + r'$', run.stdout, re.M), run.stdout
        assert re.search(r'^  Status +Optimal$', run.stdout, re.M), run.stdout
        primal = re.findall(r'^  Primal bound +(\S+)', run.stdout, re.M)[-1]
        assert abs(float(primal) - 4.0) <= 1e-6, run.stdout
print('Parallel requests disable deterministic mode for unset/0/1 environments')
