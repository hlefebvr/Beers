#!/usr/bin/env python3
"""Functional controls only: no timing comparisons or benchmark campaign."""
import os
import pathlib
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
# Known hand-derived optima on both LP-LP and MIP-LP construction paths.
for mode in ('lp-lp', 'mip-lp'):
    for instance in ('synthetic/synth_optimistic', 'synthetic/synth_release',
                     'benchmark-interdiction/hp1.dat-100'):
        run([sys.executable, str(pathlib.Path(__file__).with_name('check_kkt_bounds.py')),
             '--kkt-solver', solver, '--instance', str(pathlib.Path(instances)/instance),
             '--solver-backend', 'highs', '--time-limit', '30', '--relaxation', mode,
             '--require-optimal', '--solver-arg=--lp-backend', '--solver-arg=highs-upstream',
             '--require', 'LP backend +highs-upstream'],
            dict(os.environ, HBS_DETERMINISTIC='0'))
print('Standalone upstream sequence and six end-to-end mode controls agree')
