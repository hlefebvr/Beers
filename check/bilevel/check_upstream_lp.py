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
print('Standalone sequence and twelve matched end-to-end mode/thread controls agree')
