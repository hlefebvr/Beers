#!/usr/bin/env python3
"""Automatic structural dispatch, known optima, overrides and integrality."""
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

binary, root = sys.argv[1:]
root = Path(root)

def run(stem, arguments, expected, active):
    command = [binary, '-i', str(root / stem), '-t', '10', '-j', '1', *arguments]
    result = subprocess.run(command, capture_output=True, text=True, timeout=30)
    text = result.stdout + result.stderr
    assert result.returncode == 0, (command, result.returncode, text)
    assert re.search(r'^\s*Status\s+Optimal\s*$', text, re.M), text
    upper = float(re.findall(r'^\s*Primal bound\s+(\S+)\s*$', text, re.M)[-1])
    lower = float(re.findall(r'^\s*Dual bound\s+(\S+)\s*$', text, re.M)[-1])
    assert math.isclose(upper, expected, abs_tol=1e-5, rel_tol=1e-5), text
    assert lower <= expected + 1e-6, text
    assert ('[packing-price] active:' in text) == active, text
    if active:
        assert 'Single-level Reformulation' not in text, text
    elif '--no-packing-price-search' not in arguments:
        assert '[packing-price] fallback to KKT:' in text, text
    print(f'{stem}: {arguments}: objective {upper}, bound {lower}, packing active {active}')

one = 'synthetic/synth_packing_price'
two = 'synthetic/synth_packing_price_two'
for stem, optimum in [(one, 0.5), (two, 3.0)]:
    # No backend/branching flag is needed; explicit KKT remains an A/B control.
    run(stem, [], optimum, True)
    run(stem, ['--no-packing-price-search'], optimum, False)
    run(stem, ['--packing-price-gap', '1e-6'], optimum, True)
    run(stem, ['--packing-price-search'], optimum, True)

# Detection depends on coefficients and level membership, never model names.
with tempfile.TemporaryDirectory() as directory:
    renamed = Path(directory) / 'unrelated_model_name'
    for suffix in ('.mps', '.aux'):
        shutil.copyfile(root / (one + suffix), renamed.with_suffix(suffix))
    run(str(renamed), [], 0.5, True)

# A thread budget of two permits the current single-threaded packing search.
run(one, ['-j', '2'], 0.5, True)
run('benchmark-interdiction/hp1.dat-100', [], 1494.22463768, True)
# Explicit raw KKT options select the KKT engine instead of being ignored.
run(one, ['--highs-option', 'mip_rel_gap=0.1'], 0.5, False)
run(one, ['--preset', 'literature'], 0.5, False)
# Distinct integer optimum prevents accidentally relaxing the leader.
run(one, ['-r', 'mip-lp'], 1.0, False)
run(one, ['-r', 'mip-lp', '--no-packing-price-search'], 1.0, False)
# Objective mismatch and original ranged-row provenance refuse specialization.
run('synthetic/synth_objconst', [], 7.0, False)
run('synthetic/synth_packing_price_ranged', [], 0.5, False)

for arguments in [
    ['--packing-price-gap', 'nan'],
    ['--packing-price-gap', '0'],
    ['--packing-price-gap', '1'],
    ['--no-packing-price-search', '--packing-price-gap', '0.1'],
]:
    result = subprocess.run([binary, '-i', str(root / one), *arguments], capture_output=True, text=True, timeout=15)
    assert result.returncode == 1, (arguments, result.returncode, result.stdout, result.stderr)

result = subprocess.run([binary, '-i', str(root / one), '-t', '0'],
                        capture_output=True, text=True, timeout=15)
assert result.returncode == 3, (result.returncode, result.stdout, result.stderr)
assert 'Time limit reached' in result.stdout, result.stdout
assert '[packing-price] active:' in result.stdout, result.stdout
print('Automatic CLI controls passed')
