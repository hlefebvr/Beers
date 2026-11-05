#!/usr/bin/env python3
"""Explicit same-pin OR price-mixing confirmation; metadata-only by default.

Four alternating 300s runs form the matched study. Two subsequent 60s
compact-only runs are diagnostics, excluded from paired timing metrics.
No native build, database write, dashboard edit or publication is performed.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import fcntl
import hashlib
import itertools
import json
from pathlib import Path
import os
import re
import shutil
import subprocess
import sys
import tarfile

import analyze_or810_plan as audit
from run_or810_bound_tightening_pilot import (
    annotate_delivery, check_frozen_support, checked_inputs, historical_checks,
    utc, verify_copied_inputs,
)
from run_or810_price_mixing_pilot import verify_pinned_source
from run_phase2_density_pilot import (
    KNOWN, digest, idle_gate, read, require, verify_finished,
    verify_validation_and_pin, wait_idle, write_new,
)

ORDER = [('control', 0, 300), ('mixing', 0, 300), ('mixing', 1, 300),
         ('control', 1, 300), ('compact_only', 0, 60), ('compact_only', 1, 60)]


def key(profile, seed):
    return profile+'_s'+str(seed)


def metadata(directory):
    freeze = read(directory/'freeze.json')
    for name, expected in freeze['files_sha256'].items():
        require(digest(directory/name) == expected, 'Prospective metadata changed: '+name)
    plan, selection = read(directory/'plan.json'), read(directory/'selection.json')
    require(len(selection['records']) == 1 and selection['records'][0]['instance'] == 'OR5x100-0.25_10.dat-0', 'Expected single won case')
    require([(x['profile'], x['seed'], x['seconds']) for x in plan['runs']] == ORDER, 'Alternation/limits changed')
    require(plan['jobs'] == plan['solver_threads'] == 1, 'Matched jobs/thread settings changed')
    require(plan['profiles'] == {'control': {'HBS_VECTOR_PRICE_SIMPLEX_MIXING': '0'},
        'mixing': {'HBS_VECTOR_PRICE_COMPACT': '1', 'HBS_VECTOR_PRICE_WORK_SCALE': '10', 'HBS_VECTOR_PRICE_SIMPLEX_MIXING': '1'},
        'compact_only': {'HBS_VECTOR_PRICE_COMPACT': '1', 'HBS_VECTOR_PRICE_WORK_SCALE': '10', 'HBS_VECTOR_PRICE_SIMPLEX_MIXING': '0'}}, 'Profile definitions changed')
    require('HBS_VECTOR_PRICE_COMPACT' not in plan['common'] and 'HBS_VECTOR_PRICE_WORK_SCALE' not in plan['common'], 'Control child compact/work must be unset')
    return plan, selection, selection['records'][0]['instance']


def environments(plan, pin, inherited=None):
    inherited = os.environ if inherited is None else inherited
    clean = {k: v for k, v in inherited.items() if not k.startswith(('HBS_', 'HIGHS_COMPL_'))}
    return {profile: {**clean, **plan['common'], **values, 'LD_LIBRARY_PATH': str(pin)} for profile, values in plan['profiles'].items()}


def preflight(plan, pin, envs, directory, known):
    directory.mkdir()
    def one(profile, seed, name):
        cmd = [str(pin/'highs-bilevel'), '-i', str(known/name), '-r', 'lp-lp', '-t', '300', '-j', '1', '--seed', str(seed)]
        result = {'profile': profile, 'seed': seed, 'instance': name, 'passed': False}
        try:
            process = subprocess.run(cmd, env=envs[profile], capture_output=True, text=True, timeout=310)
            text = process.stdout+process.stderr
            values = re.findall(r'^\s*Primal bound\s+(\S+)', text, re.M)
            actual = float(values[-1]) if values else None
            result.update(exit=process.returncode, actual=actual if audit.finite(actual) else None)
            result['passed'] = process.returncode == 0 and audit.finite(actual) and abs(actual-KNOWN[name]) <= 1e-6*max(1, abs(KNOWN[name]))
        except Exception as error:
            text = type(error).__name__+': '+str(error)+'\n'
            result['error'] = text.strip()
        path = directory/(profile+'-s'+str(seed)+'-'+name+'.txt')
        path.write_text(text)
        result['log_sha256'] = digest(path)
        return result
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures = [pool.submit(one, profile, seed, name) for profile in plan['profiles'] for seed in (0, 1) for name in KNOWN]
        results = sorted((future.result() for future in as_completed(futures)), key=lambda x: (x['profile'], x['seed'], x['instance']))
    write_new(directory/'summary.json', results)
    require(len(results) == 36 and all(r['passed'] for r in results), 'Actual-profile/seed preflight failed; every result retained')


def support_hashes(plan):
    folder = Path(__file__).resolve().parent
    paths = [folder/name for name in (Path(__file__).name, 'run_or810_price_mixing_pilot.py',
        'run_or810_bound_tightening_pilot.py', 'run_phase2_density_pilot.py', 'finish_or810_campaign.py',
        'analyze_or810_plan.py', 'analyze_lungo_native.py', 'analyze_frozen_plan.py', 'collect_or_references.py')]
    paths.extend(Path(plan['evaluation'])/name for name in ('run_benchmark.py', 'compare_runs.py'))
    return {str(p): digest(p) for p in paths}


def archive(args, plan, execution, target):
    entries, c = [], Path(plan['campaign'])
    for name in execution['run_names'].values():
        directory = Path(plan['evaluation'])/'results'/name
        for p in sorted(directory.iterdir()) if directory.is_dir() else []:
            if p.suffix == '.log' or p.name in ('params.json', 'PROVENANCE.txt'):
                entries.append((p, 'results/'+name+'/'+p.name))
    for p in sorted(args.metadata.iterdir()):
        if p.is_file(): entries.append((p, 'prospective/'+p.name))
    for name in ('execution-freeze.json', 'timing-finished.json', 'campaign-complete.txt'):
        if (c/name).is_file(): entries.append((c/name, 'campaign/'+name))
    for p in sorted((c/'preflight').iterdir()):
        if p.is_file(): entries.append((p, 'preflight/'+p.name))
    for p in sorted(target.iterdir()):
        if p.is_file() and p.suffix == '.json': entries.append((p, 'analysis/'+p.name))
    pin = Path(execution['pin'])
    for name in ('manifest.json', 'native-source-sha256.json', 'highs-bilevel.git-commit', 'ldd.txt', 'PROVENANCE.txt', 'HConfig.h'):
        if (pin/name).is_file(): entries.append((pin/name, 'pin-metadata/'+name))
    entries.append((args.validation.resolve(), 'pin-metadata/native-validation.json'))
    for name, expected in read(pin/'native-source-sha256.json').items():
        require(not Path(name).is_absolute() and '..' not in Path(name).parts, 'Unsafe native source path')
        raw = subprocess.check_output(['git', 'show', execution['source_commit']+':'+name], cwd=plan['solver_repo'])
        require(hashlib.sha256(raw).hexdigest() == expected, 'Pinned source archive mismatch')
        p = target/'frozen-native-source'/name
        p.parent.mkdir(parents=True, exist_ok=True); p.write_bytes(raw)
        entries.append((p, 'frozen-native-source/'+name))
    for name, expected in execution['support_sha256'].items():
        p = Path(name); require(digest(p) == expected, 'Support changed before archive')
        entries.append((p, 'scripts/'+p.name))
    require(len({m for _, m in entries}) == len(entries), 'Duplicate archive members')
    manifest = [{'member': m, 'bytes': p.stat().st_size, 'sha256': digest(p)} for p, m in entries]
    logs = sum(m['member'].startswith('results/') and m['member'].endswith('.log') for m in manifest)
    audit.write(target/'archive-manifest.json', {'files': manifest, 'logs': logs, 'expected_logs': 6, 'complete_6_log_archive': logs == 6})
    path = target/'or810-price-mixing-confirm-evidence.tar.gz'
    with tarfile.open(path, 'w:gz') as tar:
        for p, member in entries:
            require(p.is_file() and not p.is_symlink(), 'Ordinary archive file required')
            tar.add(p, arcname=member, recursive=False)
        tar.add(target/'archive-manifest.json', arcname='analysis/archive-manifest.json', recursive=False)
    return {'path': str(path), 'sha256': digest(path), 'bytes': path.stat().st_size, 'logs': logs, 'complete_6_log_archive': logs == 6}


def postprocess(args, plan, name, execution, errors):
    wait_idle()
    target = Path(plan['campaign'])/'audit'; target.mkdir()
    flags = list(errors)
    try:
        check_frozen_support(execution)
        require(digest(Path(plan['baseline_analysis'])) == plan['baseline_analysis_sha256'], 'Accepted full baseline changed')
        baseline = read(Path(plan['baseline_analysis']))
        require(baseline['integrity']['status_reference_all_pair_flags'] == 0, 'Accepted baseline flags remain')
        parser = audit.audit.load_parser(Path(plan['evaluation']))
    except Exception as error:
        flags.append('postprocess setup failed: '+str(error)); baseline = {'references': {'references': {}}}; parser = lambda path: {}
    audit.audit.REFERENCES.clear()
    refs = baseline['references']['references'].get(name, [])
    runs = {}
    for item in plan['runs']:
        profile, seed, seconds = item['profile'], item['seed'], item['seconds']
        label = key(profile, seed)
        directory = Path(plan['evaluation'])/'results'/execution['run_names'][label]
        run = {'params': [{}], 'records': {}, 'flags': [], 'primary': item['primary']}
        try:
            params = read(directory/'params.json'); run['params'] = [params]
            expected = {'solver': str(Path(execution['pin'])/'highs-bilevel'), 'git_commit': execution['source_commit'],
                'instance_dir': str(Path(plan['campaign'])/'instances'), 'time_limit': seconds, 'jobs': 1, 'solver_threads': 1,
                'solver_args': ['-r','lp-lp','-t',str(seconds),'-j','1','--seed',str(seed)], 'env_knobs': execution['environment'][profile]}
            for k, value in expected.items(): audit.check(run['flags'], params.get(k) == value, 'parameter mismatch: '+k)
            audit.check(run['flags'], {p.stem for p in directory.glob('*.log')} == {name}, 'Single-case log membership mismatch')
        except Exception as error: run['flags'].append('parameters read failed: '+str(error))
        r = audit.parse_case(directory, name, parser); historical_checks(r, refs); annotate_delivery(r)
        events = r.get('diagnostics', {}).get('vector', [])
        expected_compact, expected_mixing = ('0','0') if profile == 'control' else ('1','1' if profile == 'mixing' else '0')
        audit.check(r['flags'], bool(events) and all(e.get('compact') == expected_compact and e.get('simplex_mixing') == expected_mixing for e in events), 'Actual child mechanism differs from profile')
        run['records'][name] = r; run['flags'].extend(r['flags']); runs[label] = run
        flags.extend(label+': '+f for f in run['flags'])
    comparisons = {}
    for seed in (0,1):
        label = 'control_s'+str(seed)+'__mixing_s'+str(seed)
        try:
            pair = audit.compare(runs[key('control',seed)], runs[key('mixing',seed)], [name])
            comparisons[label] = pair; flags.extend(label+': '+f for f in pair['pair_flags'])
        except Exception as error: flags.append(label+' comparison failed: '+str(error))
    # Bounds remain comparable across seeds/limits even though timing is not.
    for left, right in itertools.combinations(runs, 2):
        x, y = runs[left]['records'][name], runs[right]['records'][name]
        for first, second in ((x,y),(y,x)):
            p,d = first.get('primal'), second.get('dual')
            if audit.finite(p) and audit.finite(d):
                audit.check(flags, p >= d-1e-4*max(1,abs(p),abs(d)), left+'__'+right+': cross-bound violation')
    passes = sum(bool(r['passed']) for r in read(Path(plan['campaign'])/'preflight/summary.json'))
    integrity = {'expected_logs': 6, 'retained_records': len(runs), 'completed_logs': sum(r['records'][name]['complete'] for r in runs.values()),
        'primary_runs': 4, 'diagnostic_runs': 2, 'preflight_passes': passes, 'matched_comparisons': len(comparisons), 'flags': flags, 'audit_clear': not flags}
    report = {'runs': runs, 'comparisons': comparisons, 'integrity': integrity, 'historical_references': {name: refs},
        'qualification': 'Postselected one-case same-pin confirmation. Four300s jobs1/thread1 primary runs paired by seed; two60s compact-only diagnostics excluded from timing comparisons. Bundle includes auxiliary preparation and default cached primal companions; no population estimate.'}
    for file, data in [('analysis.json',report),('integrity.json',integrity),('flags.json',flags)]: audit.write(target/file,data)
    try: evidence = archive(args,plan,execution,target)
    except Exception as error:
        flags.append('archive failed: '+str(error)); integrity.update(flags=flags,audit_clear=False)
        for file,data in [('analysis.json',report),('integrity.json',integrity),('flags.json',flags)]: audit.write(target/file,data)
        evidence = {'error':str(error)}
    audit.write(target/'complete.json',{'created_utc':utc(),'audit_clear':not flags,'archive':evidence})
    (Path(plan['campaign'])/('analysis-ready.txt' if not flags else 'REVIEW-REQUIRED.txt')).write_text('complete\n')
    return not flags


def execute(args, plan, selection, name):
    idle_gate()
    pin = args.pin.resolve(); pin_record = verify_validation_and_pin(args.validation.resolve(),pin)
    verify_pinned_source(plan,pin,pin_record['source_commit'])
    require(str(pin) == plan['expected_pin'] and pin_record['source_commit'] == plan['expected_native_commit'],'Unchanged validated3647pin required')
    for k in ('source_profile_plan','pilot_analysis','baseline_analysis'):
        require(digest(Path(plan[k])) == plan[k+'_sha256'],'Accepted source metadata changed: '+k)
    require(plan['common'] == read(Path(plan['source_profile_plan']))['common'],'Control common profile differs from oldAUTO')
    require(read(Path(plan['pilot_analysis']))['integrity']['audit_clear'],'Prior six-case pilot not clear')
    hashes = checked_inputs(plan,selection)
    c = Path(plan['campaign']); require(not c.exists(),'Fresh confirmation campaign required')
    run_names = {key(x['profile'],x['seed']): 'lp-or810-price-mixing-confirm-'+x['profile']+'-s'+str(x['seed'])+'-'+str(x['seconds']) for x in plan['runs']}
    require(all(not (Path(plan['evaluation'])/'results'/v).exists() for v in run_names.values()),'Fresh result names required')
    c.mkdir(); inputs = c/'instances'; inputs.mkdir()
    for filename in hashes: shutil.copyfile(Path(plan['source_instances'])/filename,inputs/filename)
    verify_copied_inputs(inputs,hashes); envs = environments(plan,pin)
    execution = {'created_utc':utc(),'pin':str(pin),**pin_record,'run_names':run_names,'input_hashes':hashes,
        'environment':{p:{k:v for k,v in e.items() if k.startswith(('HBS_','HIGHS_COMPL_'))} for p,e in envs.items()},
        'runs':plan['runs'],'support_sha256':support_hashes(plan),'prospective_plan_sha256':digest(args.metadata/'plan.json'),
        'prospective_freeze_sha256':digest(args.metadata/'freeze.json')}
    write_new(c/'execution-freeze.json',execution); preflight(plan,pin,envs,c/'preflight',args.known_instances)
    stages,errors = [],[]
    for item in plan['runs']:
        wait_idle(); profile,seed,seconds = item['profile'],item['seed'],item['seconds']; label = key(profile,seed)
        current = verify_validation_and_pin(args.validation.resolve(),pin)
        require(all(current[k] == pin_record[k] for k in ('source_commit','manifest_sha256','validation_sha256')),'Pin/validation changed')
        check_frozen_support(execution); verify_copied_inputs(inputs,hashes)
        command = [sys.executable,'run_benchmark.py',run_names[label],'--solver',str(pin/'highs-bilevel'),'--instances',str(inputs),
            '--time-limit',str(seconds),'--jobs','1','--solver-threads','1','--flag=--seed','--flag',str(seed)]
        for k,v in execution['environment'][profile].items(): command += ['--env',k+'='+v]
        stage = {'run':label,'started_utc':utc(),'seconds':seconds,'primary':item['primary']}
        try:
            with (c/(run_names[label]+'.out')).open('x') as out:
                process = subprocess.run(command,cwd=plan['evaluation'],env=envs[profile],stdout=out,stderr=subprocess.STDOUT,check=False)
            stage['runner_exit_code'] = process.returncode
            if process.returncode: errors.append(label+': runner returned '+str(process.returncode))
            verify_finished(Path(plan['evaluation'])/'results'/run_names[label],[name])
        except Exception as error: stage['error'] = str(error); errors.append(label+': '+str(error))
        stage['finished_utc'] = utc(); stages.append(stage); print('Finished',label,flush=True)
    audit.write(c/'timing-finished.json',{'stages':stages,'errors':errors})
    if not errors: (c/'campaign-complete.txt').write_text('complete\n')
    return 0 if postprocess(args,plan,name,execution,errors) else 1


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--metadata',type=Path,default=Path(__file__).resolve().parents[1]/'results/or810_price_mixing_confirm')
    p.add_argument('--pin',type=Path); p.add_argument('--validation',type=Path)
    p.add_argument('--known-instances',type=Path,default=Path('/home/tkleinert/repositories/bobilib/curated-test-set'))
    p.add_argument('--execute',action='store_true'); args = p.parse_args(); args.metadata = args.metadata.resolve()
    plan,selection,name = metadata(args.metadata)
    if not args.execute:
        print(json.dumps({'status':'metadata-only; no pin/input/log access, files or native solves','instance':name,'primary_runs':4,'diagnostic_runs':2,'preflights':36},indent=2)); return 0
    require(args.pin is not None and args.validation is not None,'Explicit --pin/--validation required')
    with (Path(plan['campaign']).parent/'.or810-price-mixing-confirm-controller.lock').open('a') as lock:
        fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB); return execute(args,plan,selection,name)


if __name__ == '__main__': raise SystemExit(main())
