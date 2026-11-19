#!/usr/bin/env python3
"""The in-tree (untuned) HiGHS and pristine 1.15.1 run the same
LP solve sequence (beers/check/LpSequenceDriver.cpp, raw Highs, identical calls) and
must print identical lines: status, objective to 17 digits, simplex
iterations, basis and primal/dual value hashes.  Functional only.

Every listed model must exist and be read on both sides, and both sides must
print output, so a check over fewer models cannot pass."""
import pathlib
import subprocess
import sys

fork, pristine, mode, instances = sys.argv[1:5]
models = ['adlittle', 'afiro', '25fv47', 'e226', 'etamacro', 'israel',
          'klein1', 'perold', 'scrs8', 'shell', 'stair', 'standata',
          'standmps', 'sctest', 'refinery', 'forest6', 'greenbea', '80bau3b',
          'woodinfe', 'lseu', 'p0548', 'egout', 'bell5', 'flugpl', 'gesa2',
          'dcmulti', 'qap04']
paths = [str(pathlib.Path(instances) / (m + '.mps')) for m in models]
missing = [p for p in paths if not pathlib.Path(p).exists()]
if missing:
    raise SystemExit(f'missing models: {missing}')
outs = []
for exe in (fork, pristine):
    proc = subprocess.run([exe, mode] + paths, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=800)
    if proc.returncode:
        raise SystemExit(f'{exe}: exit {proc.returncode}\n{proc.stdout}')
    lines = proc.stdout.splitlines()
    if not lines:
        raise SystemExit(f'{exe}: no output')
    unread = [line for line in lines if line.endswith(': read error')]
    if unread:
        raise SystemExit(f'{exe}: models not read: {unread}')
    headers = [line for line in lines if line.startswith('# ')]
    if len(headers) != len(paths):
        raise SystemExit(f'{exe}: {len(headers)} model headers for '
                         f'{len(paths)} models')
    outs.append(lines)
a, b = outs
assert len(a) == len(b), (len(a), len(b))
bad = [(x, y) for x, y in zip(a, b) if x != y]
for x, y in bad[:20]:
    print('in-tree :', x)
    print('pristine:', y)
assert not bad, f'{len(bad)} of {len(a)} lines differ'
print(f'{mode}: {len(a)} lines identical over {len(paths)} models')
