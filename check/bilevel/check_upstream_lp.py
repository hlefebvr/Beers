#!/usr/bin/env python3
"""Functional controls only: no timing comparisons or benchmark campaign."""
import os
import pathlib
import re
import math
import subprocess
import sys

adapter, standalone, solver, instances = sys.argv[1:5]
def run(args, env=None):
    proc = subprocess.run(args, env=env, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=90)
    if proc.returncode:
        raise RuntimeError(f'{args}: exit {proc.returncode}\n{proc.stdout}')
    return proc.stdout
assert run([adapter, '--sequence']) == run([standalone])
# A default deterministic run must refuse, rather than silently drop its budgets.
refused = subprocess.run([solver, '-i', str(pathlib.Path(instances)/'synthetic/synth_optimistic'),
                         '--lp-backend', 'highs-upstream'], text=True,
                        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                        env=dict(os.environ, HBS_DETERMINISTIC='1'), timeout=30)
assert refused.returncode == 1 and 'no deterministic work API' in refused.stdout, refused.stdout
# Hand-derived synthetic references plus matched specialized-backend controls
# on both model-construction modes and both thread configurations.
for mode in ('lp-lp', 'mip-lp'):
    for instance in ('synthetic/synth_optimistic', 'synthetic/synth_release',
                     'benchmark-interdiction/hp1.dat-100'):
        for threads in (1, 2):
            common = [sys.executable,
                      str(pathlib.Path(__file__).with_name('check_kkt_bounds.py')),
                      '--kkt-solver', solver,
                      '--instance', str(pathlib.Path(instances)/instance),
                      '--solver-backend', 'highs', '--time-limit', '30',
                      '--relaxation', mode, '--threads', str(threads),
                      '--require-optimal', '--solver-arg=--lp-backend']
            env = dict(os.environ, HBS_DETERMINISTIC='0')
            native = run(common + ['--solver-arg=highs'], env)
            upstream = run(common + ['--solver-arg=highs-upstream',
                                    '--require', 'LP backend +highs-upstream'], env)
            a = float(re.search(r'Objective:\s+([-+0-9.eE]+)', native).group(1))
            b = float(re.search(r'Objective:\s+([-+0-9.eE]+)', upstream).group(1))
            if not math.isclose(a, b, rel_tol=1e-7, abs_tol=1e-7):
                for backend in ('highs', 'highs-upstream'):
                    diagnostic = run([solver, '-i', str(pathlib.Path(instances)/instance),
                                      '-t', '30', '-r', mode, '-j', str(threads),
                                      '--lp-backend', backend, '-V'], env)
                    print(f'\nFULL MISMATCH DIAGNOSTIC {backend} {instance} {mode} j{threads}\n'
                          f'{diagnostic}', flush=True)
            assert math.isclose(a, b, rel_tol=1e-7, abs_tol=1e-7), (native, upstream)
            if mode == 'mip-lp' and instance.endswith('hp1.dat-100'):
                assert math.isclose(a, 1536, abs_tol=1e-7), native
                assert math.isclose(b, 1536, abs_tol=1e-7), upstream

# These seeds exposed a pre-existing shared presolve defect: protecting a
# continuous complementarity member reversed a doubleton substitution and
# eliminated an integer leader column. Compare against the independently
# certified MIP-LP optimum, not just agreement between the backends.
for seed in (1, 3):
    for threads in (1, 2):
        for backend in ('highs', 'highs-upstream'):
            output = run([
                sys.executable,
                str(pathlib.Path(__file__).with_name('check_kkt_bounds.py')),
                '--kkt-solver', solver,
                '--instance', str(pathlib.Path(instances)/
                                  'benchmark-interdiction/hp1.dat-100'),
                '--solver-backend', 'highs', '--time-limit', '30',
                '--relaxation', 'mip-lp', '--threads', str(threads),
                '--require-optimal', '--solver-arg=--lp-backend',
                '--solver-arg=' + backend, '--solver-arg=--seed',
                '--solver-arg=' + str(seed)
            ], dict(os.environ, HBS_DETERMINISTIC='0'))
            value = float(re.search(r'Objective:\s+([-+0-9.eE]+)', output).group(1))
            assert math.isclose(value, 1536, abs_tol=1e-7), output
print('Standalone sequence, matched mode/thread controls and seeded hp1 optima agree')
