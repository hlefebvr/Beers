#!/usr/bin/env python3
"""Matched AUTO-off versus provisional resource-core AUTO on its full class.

The frozen cohort is the 60 OR810 cases with one leader budget, quarter
capacity, and item/resource counts in the provisional automatic profile:
OR10/OR30 by 100/250/500 items, ten seeds per cell. Each worker runs one
case's explicit-off control and then its unset-flag AUTO arm. Three workers
run concurrently; each solver itself is single-threaded.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import threading
import time

CAMPAIGN = Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
INPUTS = CAMPAIGN / 'instances-or810'
BASELINE = CAMPAIGN / 'or810-corrected-full/final-audit/analysis.json'
REPO = Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
PIN = REPO / 'build-or810-tightening-20261104/bin/highs-bilevel'
DEFAULT_OUT = CAMPAIGN / 'or810-resource-core-auto-eligible60'
SECONDS = 300
THREADS = 1
JOBS = 3


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def names() -> list[str]:
    return [f'OR{resources}x{items}-0.25_{seed}.dat-0'
            for resources in (10, 30)
            for items in (100, 250, 500)
            for seed in range(1, 11)]


def parse(log: str) -> dict:
    def one(pattern: str):
        matches = re.findall(pattern, log, re.M)
        return matches[-1] if matches else None

    return {
        'status': one(r'^\s*Status\s+(.*)$'),
        'primal': one(r'^\s*Primal bound\s+([-+0-9.eE]+)'),
        'dual': one(r'^\s*Dual bound\s+([-+0-9.eE]+)'),
        'gap_pct': one(r'^\s*Gap\s+([-+0-9.eE]+)%?'),
        'root_relaxation': one(r'^\s*Relaxation\s+([-+0-9.eE]+)'),
        'nodes': one(r'^\s*Nodes\s+([0-9]+)'),
        'policy': [line for line in log.splitlines()
                   if '[packing-resource-floor-policy]' in line
                   or '[resource-core-price-floor]' in line],
    }


def run_arm(name: str, arm: str, out: Path, pin: Path) -> dict:
    stem = INPUTS / name
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(('HBS_', 'HIGHS_COMPL_'))}
    if arm == 'auto_off':
        env['HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS'] = '0'
    cmd = [str(pin), '-i', str(stem), '-r', 'lp-lp', '-t', str(SECONDS),
           '-j', str(THREADS), '--seed', '0']
    started = time.monotonic()
    try:
        run = subprocess.run(cmd, env=env, capture_output=True, text=True,
                             timeout=SECONDS + 10)
        log = run.stdout + run.stderr
        returncode = run.returncode
    except subprocess.TimeoutExpired as exc:
        log = ((exc.stdout or b'').decode(errors='replace')
               if isinstance(exc.stdout, bytes) else (exc.stdout or ''))
        log += ((exc.stderr or b'').decode(errors='replace')
                if isinstance(exc.stderr, bytes) else (exc.stderr or ''))
        returncode = 124
    elapsed = time.monotonic() - started
    dest = out / 'cases' / name
    dest.mkdir(parents=True, exist_ok=True)
    (dest / f'{arm}.log').write_text(log)
    record = {'instance': name, 'arm': arm, 'returncode': returncode,
              'elapsed_seconds': elapsed,
              'output_sha256': hashlib.sha256(log.encode()).hexdigest(),
              **parse(log)}
    (dest / f'{arm}.json').write_text(json.dumps(record, indent=2) + '\n')
    return record


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--execute', action='store_true')
    ap.add_argument('--output', type=Path, default=DEFAULT_OUT)
    ap.add_argument('--jobs', type=int, default=JOBS)
    args = ap.parse_args()
    cohort = names()
    baseline = json.loads(BASELINE.read_text())[
        'runs']['lp-or810-corrected-full-auto-s0-300']['records']
    baseline_rows = []
    for name in cohort:
        mps = Path(str(INPUTS / name) + '.mps.gz')
        aux = Path(str(INPUTS / name) + '.aux')
        assert mps.is_file() and aux.is_file()
        ref = baseline[name]
        assert ref['status'] == 'Time limit reached', (name, ref['status'])
        baseline_rows.append({'instance': name, 'mps_sha256': sha(mps),
                              'aux_sha256': sha(aux),
                              'baseline': {k: ref.get(k) for k in
                                           ('status', 'primal', 'dual', 'gap_pct', 'nodes')}})
    freeze = {'cohort': baseline_rows, 'baseline_sha256': sha(BASELINE),
              'solver_binary': str(PIN), 'binary_sha256': sha(PIN),
              'source_commit': subprocess.check_output(
                  ['git', 'rev-parse', 'HEAD'], cwd=REPO, text=True).strip(),
              'seconds': SECONDS, 'seed': 0, 'solver_threads': THREADS,
              'jobs': args.jobs,
              'arms': {'auto_off': {'HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS': '0'},
                       'auto_default': 'HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS unset'},
              'order': 'For each instance, explicit off completes before unset auto.'}
    if not args.execute:
        print(json.dumps({'status': 'prepared', 'cases': len(cohort),
                          'runs': 2 * len(cohort), 'freeze': freeze}, indent=2))
        return
    args.output.mkdir(parents=True, exist_ok=False)
    (args.output / 'cases').mkdir()
    (args.output / 'execution-freeze.json').write_text(
        json.dumps(freeze, indent=2) + '\n')
    status = {'status': 'running', 'completed_pairs': 0, 'cases': []}
    (args.output / 'status.json').write_text(json.dumps(status, indent=2) + '\n')
    lock = threading.Lock()

    def pair(name: str) -> dict:
        off = run_arm(name, 'auto_off', args.output, PIN)
        auto = run_arm(name, 'auto_default', args.output, PIN)
        return {'instance': name, 'auto_off': off, 'auto_default': auto}

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = {pool.submit(pair, name): name for name in cohort}
        for future in as_completed(futures):
            row = future.result()
            with lock:
                status['cases'].append(row)
                status['completed_pairs'] += 1
                (args.output / 'status.json').write_text(
                    json.dumps(status, indent=2) + '\n')
            print(row['instance'], row['auto_off']['dual'], '->',
                  row['auto_default']['dual'],
                  row['auto_default']['status'], flush=True)
    status['status'] = 'complete'
    (args.output / 'status.json').write_text(json.dumps(status, indent=2) + '\n')
    print(json.dumps({'status': 'complete', 'pairs': len(status['cases'])}))


if __name__ == '__main__':
    main()
