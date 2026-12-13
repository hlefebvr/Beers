#!/usr/bin/env python3
"""Backend-self repeatability controls, bounded by nodes/work, never wall ratios."""
import os
import pathlib
import re
import subprocess
import sys

solver, instances = sys.argv[1:3]
root = pathlib.Path(instances)

# Repeatability is a single-thread property; a raw parallel=on cannot
# change a one-thread run. Work budgets remain available at every thread count.
def execute(instance, mode, threads, active_budget=False, sequential_lanes=False):
    env = dict(os.environ, BEERS_DETERMINISTIC='1')
    if mode == 'mip-lp':
        env['BEERS_ALLOW_MIP_LP'] = '1'  # internal relaxation (solver_options.md)
    if sequential_lanes:
        env['BEERS_TEST_PADM_LANES_SEQUENTIAL'] = '1'
    if active_budget:
        env.update(BEERS_TICKS_PER_SEC='1', BEERS_PADM_DEBUG='1',
                   BEERS_HEUR_POOL_FRAC='0.0001')
    args = [solver, '-i', str(root / instance), '-r', mode, '-t', '60',
            '-j', str(threads),
            '-o', f'threads={threads}',
            '-o', 'parallel=on',
            '-o', f'mip_max_nodes={25 if active_budget else 50}', '-V']
    if mode == 'mip-lp':
        # the pair tree is under test, not the exact strong-duality formulation
        args += ['-o', 'bilevel_sd_exact_row=off']
    run = subprocess.run(args, env=env, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, timeout=90)
    # Node-limited solves use the driver's limit exit code.
    assert run.returncode in (0, 8), run.stdout
    assert re.search(r'^  Threads +' + str(threads) + r'$', run.stdout, re.M), run.stdout
    assert 'LP work budgets' in run.stdout, run.stdout
    expected = 'yes' if threads == 1 else 'no'
    assert re.search(r'^  Deterministic +' + expected + r'$', run.stdout, re.M), run.stdout
    if threads > 1:
        # The raw parallel=on requests the parallel tree on every model.
        assert re.search(r'^\[parallel\] threads=' + str(threads) + r' +tree-search=on',
                         run.stdout, re.M), run.stdout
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
    # mip-lp with integer leader columns runs the bilevel heuristics, PADM's
    # MIP first block among them (issue #104); hp1.dat-100 now closes at
    # the root, before the node limit
    ('benchmark-interdiction/general20-20-10-20-20-4', 'mip-lp', False),
    ('benchmark-interdiction/general20-20-10-20-20-4', 'lp-lp', True),
):
    reference = execute(instance, mode, 1, binding)
    for _ in range(3):
        actual = execute(instance, mode, 1, binding)
        assert actual == reference, (mode, reference, actual)
    print(mode, 'binding budget' if binding else 'node budget', reference)

# The opt-in sequential PADM twin lanes run at -j 1 too. They must use the
# same work policy, without a relative phase-wall stop.
reference = execute('benchmark-interdiction/general20-20-10-20-20-4',
                    'lp-lp', 1, True, True)
assert execute('benchmark-interdiction/general20-20-10-20-20-4',
               'lp-lp', 1, True, True) == reference

print('Deterministic serial admission and backend-self signatures repeat')

# Thread requests and work budgets are independent. Keep a j1 control
# for the unset/1 defaults and for the explicit wall-mode opt-out.
for deterministic in (None, '0', '1'):
    for threads in (1, 2, 4):
        env = dict(os.environ)
        env.pop('BEERS_DETERMINISTIC', None)
        if deterministic is not None:
            env['BEERS_DETERMINISTIC'] = deterministic
        run = subprocess.run(
            [solver, '-i', str(root / 'synthetic/synth_elastic'), '-j', str(threads),
             '-t', '30', '-V'], env=env, text=True, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, timeout=45)
        assert run.returncode == 0, run.stdout
        assert re.search(r'^  Threads +' + str(threads) + r'$', run.stdout, re.M), run.stdout
        want = 'yes' if threads == 1 and deterministic != '0' else 'no'
        assert re.search(r'^  Deterministic +' + want + r'$', run.stdout, re.M), run.stdout
        policy = 'wall time budgets' if deterministic == '0' else 'LP work budgets'
        assert policy in run.stdout, run.stdout
        assert re.search(r'^  Status +Optimal$', run.stdout, re.M), run.stdout
        primal = re.findall(r'^  Primal bound +(\S+)', run.stdout, re.M)[-1]
        assert abs(float(primal) - 4.0) <= 1e-6, run.stdout
# Exercise a binding work-budget gate while the run is explicitly parallel.
# Switching this run to wall budgets loses these exhaustion signals.
execute('benchmark-interdiction/general20-20-10-20-20-4',
        'lp-lp', 2, True)
print('Parallel requests retain work budgets without claiming determinism')

# Under tick budgets -j 2 finds the -j 1 answer: the same status and optimum,
# not the same tree. Both the pure-pair model and the model with pairs and
# integer columns run the asynchronous tree. The binding budget arm runs the
# sequential lanes at -j 2.
def answer(instance, mode, threads, active_budget=False, sequential_lanes=False):
    env = dict(os.environ, BEERS_DETERMINISTIC='1')
    if mode == 'mip-lp':
        env['BEERS_ALLOW_MIP_LP'] = '1'  # internal relaxation (solver_options.md)
    if sequential_lanes:
        env['BEERS_TEST_PADM_LANES_SEQUENTIAL'] = '1'
    if active_budget:
        env.update(BEERS_TICKS_PER_SEC='1', BEERS_HEUR_POOL_FRAC='0.0001')
    run = subprocess.run([solver, '-i', str(root / instance), '-r', mode,
                          '-t', '120', '-j', str(threads), '-V',
                          # as in execute(): the pair tree under mip-lp
                          *(['-o', 'bilevel_sd_exact_row=off']
                            if mode == 'mip-lp' else [])], env=env, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=300)
    assert run.returncode == 0, run.stdout
    assert 'LP work budgets' in run.stdout, run.stdout
    report = run.stdout.rsplit('Solving report', 1)[-1]
    assert re.search(r'^  Status +Optimal$', report, re.M), run.stdout
    primal = float(re.search(r'^  Primal bound +(\S+)', report, re.M).group(1))
    return primal, run.stdout

for instance, mode, tree, binding in (
    ('benchmark-interdiction/general20-20-10-20-20-4', 'lp-lp', r'on \(async\)', False),
    ('benchmark-interdiction/general20-20-10-20-20-4', 'lp-lp', r'on \(async\)', True),
    ('benchmark-interdiction/hp1.dat-100', 'mip-lp', r'on \(async\)', False),
):
    reference, _ = answer(instance, mode, 1, binding, binding)
    actual, out = answer(instance, mode, 2, binding, binding)
    assert re.search(r'^\[parallel\] threads=2 +tree-search=' + tree, out, re.M), out
    assert abs(actual - reference) <= 1e-6 * max(1.0, abs(reference)), (instance, reference, actual)
print('-j 2 under tick budgets finds the -j 1 optimum')
