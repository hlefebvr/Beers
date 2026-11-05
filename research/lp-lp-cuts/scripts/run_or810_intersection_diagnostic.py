#!/usr/bin/env python3
"""Run the frozen OR10/OR30 response-intersection diagnostic cohort.

The six cases are the first lexical AUTO timeout in each resource/item-size
cell. One case (OR30x100) is the already completed hard smoke; the other five
are run sequentially at 300s. This is a targeted mechanism study, not a census.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CAMPAIGN = Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
REPO = Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
BASELINE = CAMPAIGN/'or810-corrected-full/final-audit/analysis.json'
INPUTS = CAMPAIGN/'instances-or810'
PIN = Path('/home/tkleinert/bench-pins/lp-or810-intersection-c6ea100c4')
VALIDATION = CAMPAIGN/'or810-intersection-native-validation-complete.json'
KNOWN_PREFLIGHT = CAMPAIGN/'or810-intersection-smoke-stem'
EXISTING_SMOKE = CAMPAIGN/'or810-intersection-smoke-hard'


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse(log: str) -> dict:
    def one(pattern):
        values = re.findall(pattern, log, re.M)
        return values[-1] if values else None
    root = log[log.find('\nRoot\n'):log.find('\nBranch-and-bound\n')]
    return {
        'status': one(r'^\s*Status\s+(.*)$'),
        'primal': one(r'^\s*Primal bound\s+([-+0-9.eE]+)'),
        'dual': one(r'^\s*Dual bound\s+([-+0-9.eE]+)'),
        'nodes': one(r'^\s*Nodes\s+([0-9]+)'),
        'root_relaxation': one(r'^\s*Relaxation\s+([-+0-9.eE]+)'),
        'cut_attempts': [s for s in log.splitlines() if '[packing-response-intersection] call=' in s],
        'cut_witnesses': [s for s in log.splitlines() if '[packing-response-intersection-witness]' in s],
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--campaign', type=Path, default=CAMPAIGN/'or810-intersection-pilot6')
    p.add_argument('--execute', action='store_true')
    args = p.parse_args()
    baseline = json.loads(BASELINE.read_text())['runs']['lp-or810-corrected-full-auto-s0-300']['records']
    names = []
    for r in (10, 30):
        for n in (100, 250, 500):
            hits = sorted(k for k, v in baseline.items()
                          if k.startswith(f'OR{r}x{n}-') and v['status'] == 'Time limit reached')
            assert hits
            names.append(hits[0])
    assert names[3] == 'OR30x100-0.25_1.dat-0'
    rows = []
    for name in names:
        stem = INPUTS/name
        files = {s: Path(str(stem)+s) for s in ('.mps.gz', '.aux')}
        for path in files.values(): assert path.is_file(), path
        rows.append({'instance':name, 'inputs':{s:digest(path) for s,path in files.items()},
                     'baseline':baseline[name]})
    validation = json.loads(VALIDATION.read_text())
    assert validation['status'] == 'passed' and validation['source_commit'] == PIN.joinpath('highs-bilevel.git-commit').read_text().strip()
    for name, expected in validation['native_hashes'].items():
        assert digest(REPO/name) == expected
        raw = subprocess.check_output(['git','show',validation['source_commit']+':'+name],cwd=REPO)
        assert hashlib.sha256(raw).hexdigest() == expected
    if not args.execute:
        print(json.dumps({'status':'prepared','cases':names,'pin':str(PIN)},indent=2)); return
    args.campaign.mkdir(parents=True, exist_ok=False)
    (args.campaign/'cases').mkdir()
    freeze = {'cases':rows,'baseline_analysis_sha256':digest(BASELINE),
              'pin':str(PIN),'pin_commit':validation['source_commit'],
              'validation_sha256':digest(VALIDATION),'profile':'AUTO defaults plus HBS_PACKING_RESPONSE_INTERSECTION_CUTS=1',
              'seconds':300,'seed':0,'threads':1,'jobs':1,
              'environment':'all inherited HBS_* and HIGHS_COMPL_* removed; only the new feature flag set'}
    (args.campaign/'execution-freeze.json').write_text(json.dumps(freeze,indent=2)+'\n')
    preflight = json.loads((KNOWN_PREFLIGHT/'known-optimum.json').read_text())
    known_log = KNOWN_PREFLIGHT/'known-optimum.log'
    assert preflight['returncode'] == 0 and 'Status             Optimal' in known_log.read_text()
    (args.campaign/'preflight.log').write_bytes(known_log.read_bytes())
    result = {'status':'running','cases':[],'preflight':preflight}
    (args.campaign/'status.json').write_text(json.dumps(result,indent=2)+'\n')
    for name in names:
        start=time.monotonic()
        if name == names[3]:
            src=EXISTING_SMOKE/'run.log'
            log=src.read_text()
            seconds=json.loads((EXISTING_SMOKE/'result.json').read_text())['elapsed_seconds']
            code=3
            (args.campaign/'cases'/(name+'.log')).write_text(log)
        else:
            stem=INPUTS/name
            env={k:v for k,v in os.environ.items() if not k.startswith(('HBS_','HIGHS_COMPL_'))}
            env['HBS_PACKING_RESPONSE_INTERSECTION_CUTS']='1'
            cmd=[str(PIN/'highs-bilevel'),'-i',str(stem),'-r','lp-lp','-t','300','-j','1','--seed','0']
            run=subprocess.run(cmd,env=env,capture_output=True,text=True,timeout=310)
            log=run.stdout+run.stderr; code=run.returncode; seconds=time.monotonic()-start
            (args.campaign/'cases'/(name+'.log')).write_text(log)
        parsed=parse(log)
        record={'instance':name,'returncode':code,'elapsed_seconds':seconds,
                'output_sha256':hashlib.sha256(log.encode()).hexdigest(),**parsed}
        result['cases'].append(record)
        result['status']='running'
        (args.campaign/'status.json').write_text(json.dumps(result,indent=2)+'\n')
        print(name, parsed['status'], parsed['primal'], parsed['dual'],
              'calls',len(parsed['cut_attempts']),flush=True)
    result['status']='complete'
    (args.campaign/'status.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'status':'complete','cases':len(rows)},indent=2))


if __name__ == '__main__': main()
