#!/usr/bin/env python3
"""Seven-case mechanism screen; explicit execution after density finalization."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import time

from verify_critical_price_exact import read_aux, read_mps


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fields(line):
    return dict(re.findall(r'\b(\w+)=([^\s]+)', line.partition(' reason=')[0]))


def report(text):
    def last(label):
        values = re.findall(r'^\s*' + label + r'\s+([^\n]+)', text, re.M)
        return values[-1].strip() if values else None
    def number(label):
        value = last(label)
        if value is None:
            return None
        try:
            value = float(value.split()[0].rstrip('%'))
            return value if math.isfinite(value) else None
        except (TypeError, ValueError):
            return None
    root = re.findall(r'^  Relaxation\s+([-+\d.eE]+)\s+\(', text, re.M)
    root_value = float(root[0]) if root else None
    if root_value is not None and not math.isfinite(root_value):
        root_value = None
    return dict(status=last('Status'), primal=number('Primal bound'), dual=number('Dual bound'),
                gap_pct=number('Gap'), first_main_root_token=root[0] if root else None,
                first_main_root=root_value)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plan', type=Path, default=Path(__file__).resolve().parents[1] /
                        'results/corrected_resource_core_queue/plan.json')
    parser.add_argument('--execute', action='store_true')
    args = parser.parse_args()
    p = json.loads(args.plan.read_text())
    gates = [p['gate'], p['holdout_gate']]
    if not args.execute:
        print('SOURCE-ONLY HOLD; explicit --execute and both completed gates required:', gates)
        return
    assert all(Path(gate).is_file() for gate in gates), 'HOLD: initial density42 or holdout42 is not finalized'
    assert p['case_count'] == len(p['instances']) == 7 and len(set(p['instances'])) == 7
    assert p['jobs'] == 3 and p['solver_threads'] == 1 and p['seed'] == 0
    assert p['solver_limit_seconds'] == 19 and p['process_deadline_seconds'] == 20
    # Fail closed before native work if another solver, runner or build exists.
    active = []
    for path in Path('/proc').glob('[0-9]*/cmdline'):
        try:
            words = path.read_bytes().decode(errors='replace').split('\0')
        except OSError:
            continue
        if words and (Path(words[0]).name in {'highs-bilevel', 'highs-bilevel.real', 'cc1plus', 'lto1'} or
                      any(Path(w).name == 'run_benchmark.py' for w in words) or
                      ('cmake' in Path(words[0]).name and '--build' in words)):
            active.append([str(path), words[:6]])
    assert not active, active
    assert os.getloadavg()[0] <= 1.5, 'HOLD: machine load exceeds1.5'
    pin = Path(p['pin'])
    assert (pin/'highs-bilevel.git-commit').read_text().strip() == p['pin_commit']
    assert sha(pin/'manifest.json') == p['pin_manifest_sha256']
    for name, digest in json.loads((pin/'manifest.json').read_text()).items():
        assert sha(pin/name) == digest, name
    for name in ('input_manifest',):
        assert sha(Path(p[name])) == p[name+'_sha256']
    assert sha(Path(p['baseline']['plan'])) == p['baseline']['plan_sha256']
    assert sha(Path(p['reference_sources']['or35'])) == p['reference_sources']['or35_sha256']
    instance_dir = Path(p['instance_dir'])
    for name, digest in json.loads(Path(p['input_manifest']).read_text())['high7'].items():
        assert sha(instance_dir/name) == digest, name
    baseline_dir = Path(p['baseline']['directory'])
    params = json.loads((baseline_dir/'params.json').read_text())
    baseline_plan = json.loads(Path(p['baseline']['plan']).read_text())
    assert params['solver'] == str(pin/'highs-bilevel') and params['git_commit'] == p['pin_commit']
    assert params['env_knobs'] == baseline_plan['common']
    assert params['time_limit'] == 300 and params['jobs'] == 3 and params['solver_threads'] == 1
    assert params['solver_args'] == ['-r','lp-lp','-t','300','-j','1','--seed','0']
    baseline = {}
    for name in p['instances']:
        text = (baseline_dir/(name+'.log')).read_text()
        assert 'wall time:' in text and report(text)['status'] in {'Optimal','Time limit reached'}
        baseline[name] = dict(report(text), path=str(baseline_dir/(name+'.log')),
                              sha256=sha(baseline_dir/(name+'.log')))
    out = Path(p['output']); out.mkdir(exist_ok=False)
    (out/'frozen-plan.json').write_text(json.dumps(p, indent=2)+'\n')
    (out/'controller.py').write_bytes(Path(__file__).read_bytes())
    env = {k:v for k,v in os.environ.items() if not any(k.startswith(t) for t in p['ambient_remove_prefixes'])}
    env.update(p['environment'])
    def run(name):
        command = [str(pin/'highs-bilevel'),'-i',str(instance_dir/name),'-r','lp-lp','-t',str(p['solver_limit_seconds']),'-j','1','--seed','0']
        start = time.monotonic(); killed = False
        proc = subprocess.Popen(command, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors='replace')
        try:
            text, _ = proc.communicate(timeout=max(.001,p['process_deadline_seconds']-(time.monotonic()-start)))
        except subprocess.TimeoutExpired:
            killed = True; proc.kill(); text, _ = proc.communicate()
        except Exception:
            if proc.poll() is None:
                proc.kill()
            text, _ = proc.communicate()
            (out/(name+'.log')).write_text(text)
            raise
        seconds = time.monotonic()-start
        (out/(name+'.log')).write_text(text+f'\ncontroller exit: {proc.returncode}\ncontroller wall: {seconds}\n')
        r = report(text); flags = []
        if killed: flags.append('strict20s_process_watchdog; retain incomplete report')
        if seconds > p['process_deadline_seconds']+.1: flags.append('process deadline overshoot exceeds0.1s')
        if proc.returncode not in (0,3) or r['status'] != ('Optimal' if proc.returncode == 0 else 'Time limit reached'):
            flags.append('exit/status mismatch')
        if r['dual'] is None or r['first_main_root'] is None: flags.append('missing main bound/root report')
        lo, hi = p['references'][name]; tol = 1e-4*max(1,abs(lo),abs(hi))
        if r['primal'] is not None and r['primal'] < lo-tol: flags.append('primal beats independent dual')
        if r['dual'] is not None and r['dual'] > hi+tol: flags.append('dual exceeds independent feasible upper')
        if r['status'] == 'Optimal' and (r['primal'] is None or r['primal'] > hi+tol): flags.append('optimal above reference upper')
        for a,b in ((r['primal'],baseline[name]['dual']),(baseline[name]['primal'],r['dual'])):
            if a is not None and b is not None and a < b-tol: flags.append('cross-budget primal beats valid dual')
        summaries = re.findall(r'^\[resource-core-price-floor\].*$',text,re.M)
        z = fields(summaries[0]) if len(summaries) == 1 else {}
        traces = [fields(t) for t in re.findall(r'^\[resource-core-price-support\].*$',text,re.M)]
        if not z or any(z.get(k) != v for k,v in {'matched':'1','full_rows':'1','probe_mode':'2','configured_full_trials':'0','full_policy_trials':'0'}.items()):
            flags.append('missing expected native core producer')
        else:
            if int(z['added']) != 1+int(z['core_rows']) or not 0 <= int(z['core_rows']) <= 3: flags.append('row count mismatch')
            if sum(int(t['appended']) for t in traces) != int(z['core_rows']): flags.append('appended trace mismatch')
            if int(z['core_rows']) == 0: flags.append('no compensated row delivered')
            if int(z['iterations']) > 200000 or float(z['seconds']) > 10.1 or int(z['native_probe_calls']) > 4: flags.append('producer allowance exceeded')
            if int(z['native_probe_captures']) > int(z['native_probe_calls']) or float(z['native_probe_requested_seconds']) > 2.+1e-9: flags.append('native probe request allowance exceeded')
            if float(z['full_floor']) > hi+tol: flags.append('unconditional floor exceeds independent upper')
        # Check raw resource identity, original dual coordinates and represented
        # C_s-b_s arithmetic; logs lack mu/tau, so this is NOT exact recertification.
        profits, follower_set, _ = read_aux(instance_dir/(name+'.aux'))
        types, coefficients, columns, rhs, _, _, _ = read_mps(instance_dir/(name+'.mps.gz'))
        follower_rows = [n for n,t in types.items() if t != 'N' and n in follower_set]
        resources = [j for j,n in enumerate(follower_rows) if all(c in profits for c in coefficients[n])]
        for t in traces:
            core = [int(x) for x in t['canonical'].split(',')]
            raw = [int(x) for x in t['raw_rows'].split(',')]
            dual = [int(x) for x in t['dual_columns'].split(',')]
            if raw != [resources[j] for j in core] or dual != [len(columns)+j for j in raw]: flags.append('raw/dual map mismatch')
            if t['consumption'] != 'none':
                usage = list(map(float,t['consumption'].split(','))); penalties = list(map(float,t['penalties'].split(',')))
                if len(usage) != len(resources) or len(penalties) != len(resources): flags.append('consumption dimensions')
                else:
                    for j in range(len(resources)):
                        if j not in core and Q(penalties[j]) < Q(usage[j])-rhs[follower_rows[resources[j]]]: flags.append('represented penalty below C-b')
        if re.search(r'^\[(?:density-resource-price-bound|resource-price-cap|native-diagonal-policy-cuts)\].*\badded=[1-9]',text,re.M): flags.append('other experimental source fired')
        return dict(instance=name,command=command,exit=proc.returncode,wall_seconds=seconds,**r,
                    core=z,traces=traces,flags=flags,baseline_descriptive=baseline[name])
    def retained_run(name):
        try:
            row = run(name)
        except Exception as error:
            # A launch failure or malformed/missing report must not erase the
            # other six cases or trigger an unbudgeted replacement solve.
            row = dict(instance=name, flags=['case failure: '+repr(error)],
                       baseline_descriptive=baseline[name])
            log = out/(name+'.log')
            if not log.exists():
                log.write_text('controller case failure: '+repr(error)+'\n')
        (out/(name+'.json')).write_text(json.dumps(row,indent=2,allow_nan=False)+'\n')
        return row
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(retained_run,p['instances']))
    result = dict(scope='single corrected core arm;7cases;19s solver+20s process deadline; baseline300s descriptive only;no runtime comparison',
                  rows=rows,flags=[(r['instance'],f) for r in rows for f in r['flags']],
                  limitations='No mu/tau payload or captured raw source vector; no independent full native-row certificate replay or old-point evaluation.')
    (out/'summary.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(out/'summary.json', 'flags',len(result['flags']))
    raise SystemExit(bool(result['flags']))


if __name__ == '__main__':
    main()
