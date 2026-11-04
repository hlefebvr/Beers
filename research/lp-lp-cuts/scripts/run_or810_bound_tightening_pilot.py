#!/usr/bin/env python3
"""Explicit, sequential 22-case OR810 bound-tightening diagnostic pilot.

Default operation checks prospective metadata only and creates no files.
--execute requires a validated immutable executable/library pin. This script
does not build, change the database, publish, or launch another campaign.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import fcntl
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile

import analyze_or810_plan as audit
from run_phase2_density_pilot import (
    KNOWN, digest, idle_gate, read, require, verify_finished,
    verify_validation_and_pin, wait_idle, write_new,
)

ARMS = ('expanded', 'scaled', 'other')


def utc():
    return datetime.now(timezone.utc).isoformat()


def metadata(directory):
    freeze = read(directory/'freeze.json')
    for name, expected in freeze['files_sha256'].items():
        require(digest(directory/name) == expected, 'Prospective metadata changed: '+name)
    plan, selected = read(directory/'plan.json'), read(directory/'selection.json')
    require(plan['arm_order'] == list(ARMS), 'Arm order changed')
    require((plan['cases_per_arm'], plan['seconds'], plan['seed'], plan['jobs'], plan['solver_threads'])
            == (22, 300, 0, 3, 1), 'Matched settings changed')
    names = sorted(x['instance'] for x in selected['records'])
    require(len(names) == len(set(names)) == 22, 'Expected frozen 22 distinct cases')
    require(names == (directory/'selected-instances.txt').read_text().splitlines(), 'Selected names changed')
    require(digest(directory/'selection.json') == plan['selection_sha256'], 'Selection hash changed')
    expected = {
        'expanded': {'HBS_DENSITY_RESOURCE_PRICE_BOUND': '1', 'HBS_SD_ROOT_AGG_EXACT_SCALE': '0',
                     'HBS_OTHER_RESOURCE_DENSITY_PRICE_BOUND': '0'},
        'scaled': {'HBS_DENSITY_RESOURCE_PRICE_BOUND': '1', 'HBS_SD_ROOT_AGG_EXACT_SCALE': '1',
                   'HBS_OTHER_RESOURCE_DENSITY_PRICE_BOUND': '0'},
        'other': {'HBS_DENSITY_RESOURCE_PRICE_BOUND': '1', 'HBS_SD_ROOT_AGG_EXACT_SCALE': '1',
                  'HBS_OTHER_RESOURCE_DENSITY_PRICE_BOUND': '1'},
    }
    require(plan['variants'] == expected, 'Prospective arm definitions changed')
    require(plan['common'].get('HBS_OTHER_RESOURCE_DENSITY_SECONDS') == '2', 'Other-resource allowance changed')
    return plan, selected, names


def environments(plan, pin, inherited=None):
    inherited = os.environ if inherited is None else inherited
    clean = {k: v for k, v in inherited.items() if not k.startswith(('HBS_', 'HIGHS_COMPL_'))}
    return {arm: {**clean, **plan['common'], **plan['variants'][arm], 'LD_LIBRARY_PATH': str(pin)}
            for arm in ARMS}


def preflight(pin, envs, target, known):
    target.mkdir()
    def one(arm, name):
        command = [str(pin/'highs-bilevel'), '-i', str(known/name), '-r', 'lp-lp',
                   '-t', '300', '-j', '1', '--seed', '0']
        result = {'arm': arm, 'instance': name, 'seed': 0, 'passed': False}
        try:
            process = subprocess.run(command, env=envs[arm], capture_output=True,
                                     text=True, timeout=310)
            text = process.stdout + process.stderr
            values = re.findall(r'^\s*Primal bound\s+(\S+)', text, re.M)
            actual = float(values[-1]) if values else None
            result.update(exit=process.returncode, actual=actual if audit.finite(actual) else None)
            result['passed'] = process.returncode == 0 and audit.finite(actual) and \
                abs(actual-KNOWN[name]) <= 1e-6*max(1, abs(KNOWN[name]))
        except Exception as error:
            text = str(error) + '\n'
            result['error'] = type(error).__name__+': '+str(error)
        path = target/(arm+'-'+name+'.txt')
        path.write_text(text)
        result['log_sha256'] = digest(path)
        return result
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures = [pool.submit(one, arm, name) for arm in ARMS for name in KNOWN]
        results = sorted((f.result() for f in as_completed(futures)), key=lambda x: (x['arm'], x['instance']))
    write_new(target/'summary.json', results)
    require(len(results) == 18 and all(x['passed'] for x in results), 'Actual-profile preflight failed; all evidence retained')


def checked_inputs(plan, selection):
    original = read(Path(plan['source_input_manifest']))['or810']
    require(digest(Path(plan['source_input_manifest'])) == plan['source_input_manifest_sha256'],
            'Original input manifest changed')
    expected = {}
    for row in selection['records']:
        for suffix in ('.aux', '.mps.gz'):
            name = row['instance']+suffix
            require(original.get(name) == row['input_hashes'][suffix], 'Original selected hash changed: '+name)
            source = Path(plan['source_instances'])/name
            require(source.is_file() and not source.is_symlink() and digest(source) == original[name],
                    'Original physical input changed: '+name)
            expected[name] = original[name]
    return expected


def verify_copied_inputs(directory, expected):
    require({p.name for p in directory.iterdir()} == set(expected), 'Physical subset membership changed')
    for name, sha in expected.items():
        p = directory/name
        require(p.is_file() and not p.is_symlink() and digest(p) == sha, 'Physical subset changed: '+name)


def support_hashes(plan):
    scripts = Path(__file__).resolve().parent
    files = [scripts/name for name in (
        Path(__file__).name, 'run_phase2_density_pilot.py', 'finish_or810_campaign.py',
        'analyze_or810_plan.py', 'analyze_lungo_native.py', 'analyze_frozen_plan.py', 'collect_or_references.py')]
    files.extend(Path(plan['evaluation'])/name for name in ('run_benchmark.py', 'compare_runs.py'))
    return {str(p): digest(p) for p in files}


def check_frozen_support(execution):
    for name, expected in execution['support_sha256'].items():
        require(digest(Path(name)) == expected, 'Controller/parser/runner changed during campaign: '+name)


def verify_native_source(plan, pin, commit):
    """Research-only HEAD changes are allowed; native bytes must match pin."""
    repo = Path(plan['solver_repo'])
    for name, expected in read(pin/'native-source-sha256.json').items():
        require(not Path(name).is_absolute() and '..' not in Path(name).parts, 'Unsafe native source path')
        raw = subprocess.check_output(['git', 'show', commit+':'+name], cwd=repo)
        require(hashlib.sha256(raw).hexdigest() == expected and digest(repo/name) == expected,
                'Pinned/current native source differs from validated commit: '+name)


def historical_checks(record, references):
    usable = [r for r in references if r.get('status') in ('Optimal', 'Time limit reached')]
    lows = [r['dual'] for r in usable if audit.finite(r.get('dual'))]
    highs = [r['primal'] for r in usable if audit.finite(r.get('primal'))]
    record['reference_evidence'] = references  # Original statuses and provenance remain intact.
    record['reference_lower'] = max(lows) if lows else None
    record['reference_upper'] = min(highs) if highs else None
    for endpoint, bound, sense in [('primal', record['reference_lower'], -1),
                                   ('dual', record['reference_upper'], 1)]:
        x = record.get(endpoint)
        if audit.finite(x) and audit.finite(bound):
            audit.check(record['flags'], sense*(x-bound) <= 1e-4*max(1, abs(x), abs(bound)),
                        endpoint+' violates recorded historical reference endpoint')
    if highs:
        audit.check(record['flags'], record['status'] != 'Infeasible', 'infeasible against historical feasible incumbent')
    for old in usable:
        if old['status'] == 'Optimal' and record['status'] == 'Optimal' and \
                audit.finite(old.get('primal')) and audit.finite(record.get('primal')):
            x, y = record['primal'], old['primal']
            audit.check(record['flags'], abs(x-y) <= 1e-4*max(1, abs(x), abs(y)),
                        'optimal objective disagrees with historical Optimal row '+str(old.get('label', old.get('source'))))


def annotate_delivery(record):
    try:
        text = Path(record['path']).read_text(errors='replace')
        record['sd_exact_scaling_exponents'] = [int(x) for x in re.findall(
            r'\[sd-root-agg\] exact delivery scaling: exponent=(\d+)', text)]
        record['sd_refused'] = 'SD row batch REFUSED' in text
        record['sd_verdicts'] = [x.strip() for x in text.splitlines() if 'SD root block' in x]
        record['other_resource_density_diagnostics'] = audit.frozen.diagnostic_rows(text, 'other-resource-density-price-bound')
        record['other_resource_density_rows'] = audit.frozen.diagnostic_rows(text, 'other-resource-density-price-bound-row')
        root = text[text.find('\nRoot\n'):text.find('\nBranch-and-bound\n')]
        match = re.search(r'Relaxation\s+([-+0-9.eE]+)', root)
        record['root_relaxation_printed'] = float(match.group(1)) if match else None
    except Exception as error:
        record['flags'].append('delivery diagnostics failed: '+str(error))


def postprocess(args, plan, names, execution, stage_errors):
    """Persist all 66 planned records and all pair/reference flags before verdict."""
    wait_idle()
    target = Path(plan['campaign'])/'audit'
    target.mkdir()
    flags = list(stage_errors)
    try:
        check_frozen_support(execution)
        require(digest(Path(plan['baseline_analysis'])) == plan['baseline_analysis_sha256'], 'Accepted baseline analysis changed')
        baseline = read(Path(plan['baseline_analysis']))
        require(baseline.get('integrity', {}).get('status_reference_all_pair_flags', 1) == 0,
                'Accepted baseline is flagged')
        parser = audit.audit.load_parser(Path(plan['evaluation']))
    except Exception as error:
        flags.append('postprocess setup failed: '+type(error).__name__+': '+str(error))
        baseline = {'runs': {}, 'references': {'references': {}}}
        parser = lambda path: {}  # parse_case retains every parser/setup failure.
    audit.audit.REFERENCES.clear()
    references = baseline.get('references', {}).get('references', {})
    runs = {}
    for arm in ARMS:
        name = execution['run_names'][arm]
        directory = Path(plan['evaluation'])/'results'/name
        run = {'params': [{}], 'records': {}, 'flags': []}
        try:
            params = read(directory/'params.json')
            run['params'] = [params]
            expected = {'solver': str(Path(execution['pin'])/'highs-bilevel'),
                        'git_commit': execution['source_commit'], 'instance_dir': str(Path(plan['campaign'])/'instances'),
                        'time_limit': 300, 'jobs': 3, 'solver_threads': 1,
                        'solver_args': ['-r', 'lp-lp', '-t', '300', '-j', '1', '--seed', '0'],
                        'env_knobs': execution['environment'][arm]}
            for key, value in expected.items():
                audit.check(run['flags'], params.get(key) == value, 'parameter mismatch: '+key)
            audit.check(run['flags'], {p.stem for p in directory.glob('*.log')} == set(names), 'log membership mismatch')
        except Exception as error:
            run['flags'].append('parameters read failed: '+str(error))
        for stem in names:
            r = audit.parse_case(directory, stem, parser)
            historical_checks(r, references.get(stem, []))
            annotate_delivery(r)
            if arm == 'expanded':
                audit.check(r['flags'], not r.get('sd_exact_scaling_exponents'), 'disabled scaling gate fired')
            if arm != 'other':
                audit.check(r['flags'], not r.get('other_resource_density_diagnostics'), 'disabled other-resource gate fired')
            if arm == 'other':
                audit.check(r['flags'], bool(r.get('other_resource_density_diagnostics')), 'enabled other-resource gate produced no summary')
            resources = next(x['resources'] for x in read(args.metadata/'selection.json')['records'] if x['instance'] == stem)
            audit.check(r['flags'], r.get('density_added') == resources, 'forced density cap count differs from raw resources')
            run['records'][stem] = r
            run['flags'].extend(stem+': '+x for x in r['flags'])
        runs[arm] = run
        flags.extend(arm+': '+x for x in run['flags'])
    # Compare all new configurations and their matching accepted old subsets.
    baselines = {}
    for arm in ('none', 'auto', 'density_only'):
        label = execution['baseline_run_names'][arm]
        old = baseline.get('runs', {}).get(label, {})
        if not all(n in old.get('records', {}) for n in names):
            flags.append('baseline lacks selected records: '+arm)
            continue
        baselines['old_'+arm] = {**old, 'records': {n: old['records'][n] for n in names}}
    comparisons = {}
    for left, right in list(itertools.combinations(ARMS, 2)) + [(b, a) for b in baselines for a in ARMS]:
        combined = {**runs, **baselines}
        try:
            result = audit.compare(combined[left], combined[right], names)
            comparisons[left+'__'+right] = result
            flags.extend(left+'__'+right+': '+x for x in result['pair_flags'])
        except Exception as error:
            flags.append(left+'__'+right+': comparison failed: '+str(error))
    preflight_rows = read(Path(plan['campaign'])/'preflight/summary.json')
    integrity = {'planned_logs': 66, 'retained_records': sum(len(r['records']) for r in runs.values()),
                 'completed_logs': sum(bool(r['complete']) for x in runs.values() for r in x['records'].values()),
                 'preflight_passes': sum(bool(x['passed']) for x in preflight_rows),
                 'comparison_count': len(comparisons), 'flags': flags,
                 'audit_clear': not flags}
    report = {'runs': runs, 'baselines': baselines, 'comparisons': comparisons, 'integrity': integrity,
              'reference_qualification': baseline.get('references', {}).get('qualification'),
              'historical_references': {n: references.get(n, []) for n in names},
              'qualification': 'Post-baseline diagnostic selection; old subsets differ in native pin/date and do not isolate changes. Three new arms share one pin and run sequentially. No new baseline or population estimate.'}
    for basename, value in [('analysis.json', report), ('integrity.json', integrity), ('flags.json', flags)]:
        audit.write(target/basename, value)
    try:
        archive = archive_evidence(args, plan, execution, target)
    except Exception as error:
        flags.append('archive failed: '+str(error))
        integrity.update(flags=flags, audit_clear=False)
        audit.write(target/'flags.json', flags)
        audit.write(target/'integrity.json', integrity)
        audit.write(target/'analysis.json', report)
        archive = {'error': str(error)}
    audit.write(target/'complete.json', {'created_utc': utc(), 'audit_clear': not flags, 'archive': archive})
    (Path(plan['campaign'])/('analysis-ready.txt' if not flags else 'REVIEW-REQUIRED.txt')).write_text('complete\n')
    return not flags


def archive_evidence(args, plan, execution, target):
    entries = []
    for run in execution['run_names'].values():
        directory = Path(plan['evaluation'])/'results'/run
        for p in sorted(directory.iterdir()) if directory.is_dir() else []:
            if p.suffix == '.log' or p.name in ('params.json', 'PROVENANCE.txt'):
                entries.append((p, 'results/'+run+'/'+p.name))
    for p in sorted(args.metadata.iterdir()):
        if p.is_file(): entries.append((p, 'prospective/'+p.name))
    for basename in ('execution-freeze.json', 'timing-finished.json', 'campaign-complete.txt'):
        p = Path(plan['campaign'])/basename
        if p.is_file(): entries.append((p, 'campaign/'+basename))
    for p in sorted((Path(plan['campaign'])/'preflight').iterdir()):
        if p.is_file(): entries.append((p, 'preflight/'+p.name))
    for p in sorted(target.iterdir()):
        if p.is_file() and p.suffix == '.json': entries.append((p, 'analysis/'+p.name))
    pin = Path(execution['pin'])
    for name in ('manifest.json', 'native-source-sha256.json', 'highs-bilevel.git-commit', 'ldd.txt', 'PROVENANCE.txt', 'HConfig.h'):
        p = pin/name
        if p.is_file(): entries.append((p, 'pin-metadata/'+name))
    entries.append((args.validation.resolve(), 'pin-metadata/native-validation.json'))
    for name, expected in read(pin/'native-source-sha256.json').items():
        require(not Path(name).is_absolute() and '..' not in Path(name).parts, 'Unsafe native source archive path')
        raw = subprocess.check_output(['git', 'show', execution['source_commit']+':'+name], cwd=plan['solver_repo'])
        require(hashlib.sha256(raw).hexdigest() == expected, 'Frozen native source archive hash mismatch')
        p = target/'frozen-native-source'/name
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(raw)
        entries.append((p, 'frozen-native-source/'+name))
    for name in execution['support_sha256']:
        p = Path(name)
        entries.append((p, 'scripts/'+p.name))
    require(len({member for _, member in entries}) == len(entries), 'Duplicate archive members')
    manifest = [{'member': m, 'bytes': p.stat().st_size, 'sha256': digest(p)} for p, m in entries]
    log_count = sum(m['member'].startswith('results/') and m['member'].endswith('.log') for m in manifest)
    audit.write(target/'archive-manifest.json', {'files': manifest, 'logs': log_count,
          'expected_logs': 66, 'complete_66_log_archive': log_count == 66})
    archive = target/'or810-bound-tightening-pilot22-evidence.tar.gz'
    with tarfile.open(archive, 'w:gz') as tar:
        for p, member in entries:
            require(p.is_file() and not p.is_symlink(), 'Ordinary archive file required: '+str(p))
            tar.add(p, arcname=member, recursive=False)
        tar.add(target/'archive-manifest.json', arcname='analysis/archive-manifest.json', recursive=False)
    return {'path': str(archive), 'sha256': digest(archive), 'bytes': archive.stat().st_size,
            'logs': log_count, 'complete_66_log_archive': log_count == 66}


def execute(args, plan, selection, names):
    idle_gate()
    pin = args.pin.resolve()
    pin_record = verify_validation_and_pin(args.validation.resolve(), pin)
    verify_native_source(plan, pin, pin_record['source_commit'])
    for key, path in [('source_environment_plan_sha256', plan['source_environment_plan']),
                      ('baseline_freeze_sha256', plan['baseline_freeze']),
                      ('baseline_analysis_sha256', plan['baseline_analysis'])]:
        require(digest(Path(path)) == plan[key], 'Accepted source metadata changed: '+path)
    source_plan = read(Path(plan['source_environment_plan']))
    require(all(plan['common'].get(k) == v for k, v in source_plan['common'].items()), 'Common exclusions changed')
    baseline_freeze = read(Path(plan['baseline_freeze']))
    require(pin != Path(baseline_freeze['pin']).resolve(), 'This experiment requires the newly validated native pin')
    expected_inputs = checked_inputs(plan, selection)
    campaign = Path(plan['campaign'])
    require(not campaign.exists(), 'Fresh pilot campaign directory required; do not mix recovery settings')
    run_names = {arm: 'lp-or810-bound-tightening-pilot22-'+arm+'-s0-300' for arm in ARMS}
    for name in run_names.values():
        require(not (Path(plan['evaluation'])/'results'/name).exists(), 'Fresh result name required: '+name)
    campaign.mkdir()
    inputs = campaign/'instances'
    inputs.mkdir()
    for name in expected_inputs:
        shutil.copyfile(Path(plan['source_instances'])/name, inputs/name)
    verify_copied_inputs(inputs, expected_inputs)
    envs = environments(plan, pin)
    execution = {'created_utc': utc(), 'pin': str(pin), **pin_record, 'run_names': run_names,
                 'baseline_run_names': baseline_freeze['run_names'],
                 'prospective_plan_sha256': digest(args.metadata/'plan.json'),
                 'prospective_freeze_sha256': digest(args.metadata/'freeze.json'),
                 'input_hashes': expected_inputs, 'support_sha256': support_hashes(plan),
                 'environment': {a: {k: v for k, v in env.items() if k.startswith(('HBS_', 'HIGHS_COMPL_'))}
                                 for a, env in envs.items()},
                 'settings': {'seconds': 300, 'jobs': 3, 'threads': 1, 'seed': 0},
                 'expected_logs': 66}
    write_new(campaign/'execution-freeze.json', execution)
    preflight(pin, envs, campaign/'preflight', args.known_instances)
    wait_idle()
    stages, errors = [], []
    for arm in ARMS:
        # Only metadata/process/44-file integrity checks between timed arms.
        wait_idle()
        idle_gate()
        current = verify_validation_and_pin(args.validation.resolve(), pin)
        require(all(current[k] == pin_record[k] for k in ('source_commit', 'manifest_sha256', 'validation_sha256')),
                'Native pin/validation changed between arms')
        check_frozen_support(execution)
        verify_copied_inputs(inputs, expected_inputs)
        command = [sys.executable, 'run_benchmark.py', run_names[arm], '--solver', str(pin/'highs-bilevel'),
                   '--instances', str(inputs), '--time-limit', '300', '--jobs', '3', '--solver-threads', '1',
                   '--flag=--seed', '--flag', '0']
        for key, value in execution['environment'][arm].items():
            command += ['--env', key+'='+value]
        result = {'arm': arm, 'started_utc': utc()}
        try:
            with (campaign/(run_names[arm]+'.out')).open('x') as output:
                run = subprocess.run(command, cwd=Path(plan['evaluation']), env=envs[arm],
                                     stdout=output, stderr=subprocess.STDOUT, check=False)
            result['runner_exit_code'] = run.returncode
            if run.returncode: errors.append(arm+': runner returned '+str(run.returncode))
            verify_finished(Path(plan['evaluation'])/'results'/run_names[arm], names)
        except Exception as error:
            result['error'] = type(error).__name__+': '+str(error)
            errors.append(arm+': '+result['error'])
        result['finished_utc'] = utc()
        stages.append(result)
        print('Finished arm', arm, json.dumps(result), flush=True)
    audit.write(campaign/'timing-finished.json', {'created_utc': utc(), 'arms': stages, 'errors': errors})
    if not errors:
        (campaign/'campaign-complete.txt').write_text('complete\n')
    clear = postprocess(args, plan, names, execution, errors)
    print('All planned records retained. Audit clear:', clear, '; no database/publication actions.', flush=True)
    return 0 if clear else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--metadata', type=Path, default=Path(__file__).resolve().parents[1]/'results/or810_bound_tightening_pilot22')
    parser.add_argument('--pin', type=Path)
    parser.add_argument('--validation', type=Path)
    parser.add_argument('--known-instances', type=Path, default=Path('/home/tkleinert/repositories/bobilib/curated-test-set'))
    parser.add_argument('--execute', action='store_true')
    args = parser.parse_args()
    args.metadata = args.metadata.resolve()
    plan, selection, names = metadata(args.metadata)
    if not args.execute:
        print(json.dumps({'status': 'metadata-only; no pin/input/log access, files created or solves',
                          'arm_order': list(ARMS), 'cases_per_arm': len(names), 'total_logs': 66}, indent=2))
        return 0
    require(args.pin is not None and args.validation is not None, '--execute requires explicit --pin and --validation')
    parent = Path(plan['campaign']).parent
    with (parent/'.or810-bound-tightening-pilot22-controller.lock').open('a') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        return execute(args, plan, selection, names)


if __name__ == '__main__':
    raise SystemExit(main())
