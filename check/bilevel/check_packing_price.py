#!/usr/bin/env python3
"""Known optima, active gate, unsupported fallback, and effective integrality."""
import math
from pathlib import Path
import re
import subprocess
import sys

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
    if '--packing-price-search' in arguments and not active:
        assert '[packing-price] fallback to KKT:' in text, text
    print(f'{stem}: {arguments}: objective {upper}, bound {lower}, packing active {active}')

one = 'synthetic/synth_packing_price'
two = 'synthetic/synth_packing_price_two'
for stem, optimum in [(one, 0.5), (two, 3.0)]:
    run(stem, ['-r', 'lp-lp'], optimum, False)
    run(stem, ['-r', 'lp-lp', '--packing-price-search', '--packing-price-gap', '1e-6'], optimum, True)

# The binary leader budget permits at most one interdiction, leaving profit1.
# Relaxing both leaders allows1.5 interdictions and profit0.5. This distinct
# optimum makes the fallback check sensitive to accidentally relaxing a MIP.
run(one, ['-r', 'mip-lp', '--packing-price-search'], 1.0, False)
run(one, ['-r', 'mip-lp'], 1.0, False)
# An unrelated zero-sum certificate alone is not sufficient for the detector.
run('synthetic/synth_objconst', ['--packing-price-search'], 7.0, False)
# The loader records original ranged rows even though its normal path keeps
# only the upper side. The specialized search must refuse that provenance.
run('synthetic/synth_packing_price_ranged', ['--packing-price-search'], 0.5, False)

for arguments in [
    ['--packing-price-gap', '0.1'],
    ['--packing-price-search', '--packing-price-gap', 'nan'],
    ['--packing-price-search', '--packing-price-gap', '0'],
    ['--packing-price-search', '--packing-price-gap', '1'],
    ['--packing-price-search', '-j', '2'],
    ['--packing-price-search', '--highs-option', 'mip_rel_gap=0.1'],
]:
    result = subprocess.run([binary, '-i', str(root / one), *arguments], capture_output=True, text=True, timeout=15)
    assert result.returncode == 1, (arguments, result.returncode, result.stdout, result.stderr)

# A zero budget must produce a timeout, never a false optimal/infeasible result.
result = subprocess.run([binary, '-i', str(root / one), '--packing-price-search', '-t', '0'],
                        capture_output=True, text=True, timeout=15)
assert result.returncode == 3, (result.returncode, result.stdout, result.stderr)
assert 'Time limit reached' in result.stdout, result.stdout
print('CLI controls passed')
