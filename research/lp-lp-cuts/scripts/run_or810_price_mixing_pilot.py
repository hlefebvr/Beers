#!/usr/bin/env python3
"""Prepare or explicitly run one price-mixing configuration on frozen OR6.

Default is metadata-only. No native build, pin creation, database mutation,
dashboard publication, or other campaign is performed by this controller.
"""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile

import analyze_or810_plan as audit
from run_or810_corrected_full import preflight
from run_or810_bound_tightening_pilot import (
    annotate_delivery, checked_inputs, check_frozen_support, historical_checks,
    utc, verify_copied_inputs,
)
from run_phase2_density_pilot import (
    digest, idle_gate, read, require, verify_finished, verify_validation_and_pin,
    wait_idle, write_new,
)


def metadata(directory):
    freeze = read(directory/'freeze.json')
    for name, expected in freeze['files_sha256'].items():
        require(digest(directory/name) == expected, 'Prospective metadata changed: '+name)
    plan, selection = read(directory/'plan.json'), read(directory/'selection.json')
    names = sorted(x['instance'] for x in selection['records'])
    require(len(names) == len(set(names)) == 6, 'Expected frozen 6 unique cases')
    require(names == (directory/'selected-instances.txt').read_text().splitlines(), 'Selected names changed')
    require(plan['selection_sha256'] == digest(directory/'selection.json'), 'Selection hash changed')
    require(plan['arm_order'] == ['mixing'], 'Exactly one mixing arm required')
    require(plan['variants'] == {'mixing': {'HBS_VECTOR_PRICE_COMPACT': '1', 'HBS_VECTOR_PRICE_WORK_SCALE': '10', 'HBS_VECTOR_PRICE_SIMPLEX_MIXING': '1'}}, 'Price mixing bundle changed')
    require((plan['cases_per_arm'], plan['seconds'], plan['seed'], plan['jobs'], plan['solver_threads']) == (6, 300, 0, 3, 1), 'Matched settings changed')
    for key in ('HBS_SD_ROOT_AGG_EXACT_SCALE', 'HBS_OTHER_RESOURCE_DENSITY_PRICE_BOUND', 'HBS_PACKING_RESOURCE_RESPONSE_CUTS'):
        require(plan['common'].get(key) == '0', 'New unrelated gate must remain off: '+key)
    require(plan['common'].get('HBS_DENSITY_RESOURCE_PRICE_BOUND', 'auto') == 'auto', 'Density must retain AUTO admission')
    require({(x['resources'], x['items']) for x in selection['records']} == {(r, n) for r in (4, 5) for n in (100, 250, 500)}, 'Required resource/size coverage changed')
    return plan, selection, names


def environment(plan, pin, inherited=None):
    inherited = os.environ if inherited is None else inherited
    clean = {k: v for k, v in inherited.items() if not k.startswith(('HBS_', 'HIGHS_COMPL_'))}
    return {**clean, **plan['common'], **plan['variants']['mixing'], 'LD_LIBRARY_PATH': str(pin)}


def support_hashes(plan):
    scripts = Path(__file__).resolve().parent
    files = [scripts/name for name in (Path(__file__).name,
        'run_or810_bound_tightening_pilot.py', 'run_or810_corrected_full.py',
        'run_phase2_density_pilot.py', 'finish_or810_campaign.py',
        'analyze_or810_plan.py', 'analyze_lungo_native.py', 'analyze_frozen_plan.py', 'collect_or_references.py')]
    files.extend(Path(plan['evaluation'])/name for name in ('run_benchmark.py', 'compare_runs.py'))
    return {str(p): digest(p) for p in files}


def verify_pinned_source(plan, pin, commit):
    """Validate the measured pin independently of later working-tree edits."""
    for name, expected in read(pin/'native-source-sha256.json').items():
        require(not Path(name).is_absolute() and '..' not in Path(name).parts, 'Unsafe pinned source path')
        raw = subprocess.check_output(['git', 'show', commit+':'+name], cwd=plan['solver_repo'])
        require(hashlib.sha256(raw).hexdigest() == expected,
                'Pinned native source differs from validated commit: '+name)


def archive(args, plan, execution, target):
    entries = []
    directory = Path(plan['evaluation'])/'results'/execution['run_name']
    for p in sorted(directory.iterdir()) if directory.is_dir() else []:
        if p.suffix == '.log' or p.name in ('params.json', 'PROVENANCE.txt'):
            entries.append((p, 'results/'+execution['run_name']+'/'+p.name))
    for p in sorted(args.metadata.iterdir()):
        if p.is_file(): entries.append((p, 'prospective/'+p.name))
    c = Path(plan['campaign'])
    for name in ('execution-freeze.json', 'timing-finished.json', 'campaign-complete.txt'):
        if (c/name).is_file(): entries.append((c/name, 'campaign/'+name))
    for p in sorted((c/'preflight').iterdir()):
        if p.is_file(): entries.append((p, 'preflight/'+p.name))
    for p in sorted(target.iterdir()):
        if p.is_file() and p.suffix == '.json': entries.append((p, 'analysis/'+p.name))
    pin = Path(execution['pin'])
    for name in ('manifest.json', 'native-source-sha256.json', 'highs-bilevel.git-commit',
                 'ldd.txt', 'PROVENANCE.txt', 'HConfig.h'):
        if (pin/name).is_file(): entries.append((pin/name, 'pin-metadata/'+name))
    entries.append((args.validation.resolve(), 'pin-metadata/native-validation.json'))
    for name, expected in read(pin/'native-source-sha256.json').items():
        require(not Path(name).is_absolute() and '..' not in Path(name).parts, 'Unsafe native source path')
        raw = subprocess.check_output(['git', 'show', execution['source_commit']+':'+name], cwd=plan['solver_repo'])
        require(hashlib.sha256(raw).hexdigest() == expected, 'Pinned source archive mismatch: '+name)
        p = target/'frozen-native-source'/name
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(raw)
        entries.append((p, 'frozen-native-source/'+name))
    for name, expected in execution['support_sha256'].items():
        p = Path(name)
        require(digest(p) == expected, 'Frozen support script changed before archival: '+name)
        entries.append((p, 'scripts/'+p.name))
    require(len({m for _, m in entries}) == len(entries), 'Duplicate archive member')
    manifest = [{'member': m, 'bytes': p.stat().st_size, 'sha256': digest(p)} for p, m in entries]
    logs = sum(x['member'].startswith('results/') and x['member'].endswith('.log') for x in manifest)
    audit.write(target/'archive-manifest.json', {'files': manifest, 'expected_logs': 6,
                                               'logs': logs, 'complete_6_log_archive': logs == 6})
    output = target/'or810-price-mixing-pilot6-evidence.tar.gz'
    with tarfile.open(output, 'w:gz') as tar:
        for p, member in entries:
            require(p.is_file() and not p.is_symlink(), 'Ordinary archive file required: '+str(p))
            tar.add(p, arcname=member, recursive=False)
        tar.add(target/'archive-manifest.json', arcname='analysis/archive-manifest.json', recursive=False)
    return {'path': str(output), 'sha256': digest(output), 'bytes': output.stat().st_size,
            'logs': logs, 'complete_6_log_archive': logs == 6}


def postprocess(args, plan, selection, names, execution, stage_errors):
    wait_idle()
    target = Path(plan['campaign'])/'audit'
    target.mkdir()
    flags = list(stage_errors)
    try:
        check_frozen_support(execution)
        for key in ('baseline_analysis',):
            require(digest(Path(plan[key])) == plan[key+'_sha256'], 'Accepted analysis changed: '+key)
        old = read(Path(plan['baseline_analysis']))
        require(old['integrity']['status_reference_all_pair_flags'] == 0,
                'Accepted comparison data has unresolved flags')
        parser = audit.audit.load_parser(Path(plan['evaluation']))
    except Exception as error:
        flags.append('postprocess setup failed: '+type(error).__name__+': '+str(error))
        old, parser = {'runs': {}, 'references': {'references': {}}}, lambda path: {}
    references = old.get('references', {}).get('references', {})
    audit.audit.REFERENCES.clear()
    directory = Path(plan['evaluation'])/'results'/execution['run_name']
    run = {'params': [{}], 'records': {}, 'flags': []}
    try:
        params = read(directory/'params.json')
        run['params'] = [params]
        expected = {'solver': str(Path(execution['pin'])/'highs-bilevel'), 'git_commit': execution['source_commit'],
                    'instance_dir': str(Path(plan['campaign'])/'instances'), 'time_limit': 300, 'jobs': 3,
                    'solver_threads': 1, 'solver_args': ['-r', 'lp-lp', '-t', '300', '-j', '1', '--seed', '0'],
                    'env_knobs': execution['environment']}
        for key, value in expected.items():
            audit.check(run['flags'], params.get(key) == value, 'parameter mismatch: '+key)
        audit.check(run['flags'], {p.stem for p in directory.glob('*.log')} == set(names), 'log membership mismatch')
    except Exception as error:
        run['flags'].append('parameters read failed: '+str(error))
    resources = {r['instance']: r['resources'] for r in selection['records']}
    for name in names:
        r = audit.parse_case(directory, name, parser)
        historical_checks(r, references.get(name, []))
        annotate_delivery(r)
        events = r.get('diagnostics', {}).get('vector', [])
        audit.check(r['flags'], bool(events) and all(e.get('compact') == '1' and e.get('simplex_mixing') == '1' for e in events), 'Compact simplex-mixing mechanism did not fire')
        items = next(x['items'] for x in selection['records'] if x['instance'] == name)
        audit.check(r['flags'], r.get('density_added') == (resources[name] if items <= 128 else 0), 'AUTO density admission differs from expected structure')
        audit.check(r['flags'], not r.get('other_resource_density_diagnostics'), 'Disabled other-resource gate fired')
        audit.check(r['flags'], not r.get('sd_exact_scaling_exponents'), 'Disabled scaling gate fired')
        try:
            text = Path(r['path']).read_text(errors='replace')
            audit.check(r['flags'], '[packing-resource-response-cuts]' not in text, 'Disabled mixed response gate fired')
        except Exception as error:
            r['flags'].append('Mechanism log read failed: '+str(error))
        run['records'][name] = r
        run['flags'].extend(name+': '+f for f in r['flags'])
    flags.extend('mixing: '+f for f in run['flags'])
    baselines = {}
    for arm in ('auto',):
        source = old.get('runs', {}).get(execution['baseline_run_names'][arm], {})
        if all(n in source.get('records', {}) for n in names):
            baselines['old_'+arm] = {**source, 'records': {n: source['records'][n] for n in names}}
        else:
            flags.append('old baseline lacks selected records: '+arm)
    comparisons = {}
    for label, base in baselines.items():
        try:
            pair = audit.compare(base, run, names)
            comparisons[label+'__mixing'] = pair
            flags.extend(label+'__mixing: '+f for f in pair['pair_flags'])
        except Exception as error:
            flags.append(label+'__mixing comparison failed: '+str(error))
    passes = sum(bool(r['passed']) for r in read(Path(plan['campaign'])/'preflight/summary.json'))
    integrity = {'expected_logs': 6, 'retained_records': len(run['records']),
                 'completed_logs': sum(bool(r['complete']) for r in run['records'].values()),
                 'preflight_passes': passes, 'comparison_count': len(comparisons), 'flags': flags, 'audit_clear': not flags}
    report = {'runs': {'mixing': run}, 'baselines': baselines, 'comparisons': comparisons, 'integrity': integrity,
              'historical_references': {n: references.get(n, []) for n in names},
              'reference_qualification': old.get('references', {}).get('qualification'),
              'qualification': 'Post-baseline diagnostic selection. One new feature configuration; The old AUTO full810 subset is an existing accepted run on an older pin/date. No same-new-pin baseline rerun or population estimate.'}
    for basename, value in [('analysis.json', report), ('integrity.json', integrity), ('flags.json', flags)]:
        audit.write(target/basename, value)
    try:
        evidence = archive(args, plan, execution, target)
    except Exception as error:
        flags.append('archive failed: '+str(error))
        integrity.update(flags=flags, audit_clear=False)
        for basename, value in [('analysis.json', report), ('integrity.json', integrity), ('flags.json', flags)]:
            audit.write(target/basename, value)
        evidence = {'error': str(error)}
    audit.write(target/'complete.json', {'created_utc': utc(), 'audit_clear': not flags, 'archive': evidence})
    (Path(plan['campaign'])/('analysis-ready.txt' if not flags else 'REVIEW-REQUIRED.txt')).write_text('complete\n')
    return not flags


def execute(args, plan, selection, names):
    idle_gate()
    pin = args.pin.resolve()
    pin_record = verify_validation_and_pin(args.validation.resolve(), pin)
    verify_pinned_source(plan, pin, pin_record['source_commit'])
    for key in ('baseline_analysis', 'baseline_freeze'):
        require(digest(Path(plan[key])) == plan[key+'_sha256'], 'Accepted baseline evidence changed: '+key)
    old = read(Path(plan['baseline_freeze']))
    expected_common = {**old['environment']['auto'], 'HBS_SD_ROOT_AGG_EXACT_SCALE': '0', 'HBS_OTHER_RESOURCE_DENSITY_PRICE_BOUND': '0', 'HBS_PACKING_RESOURCE_RESPONSE_CUTS': '0'}
    require(expected_common == plan['common'], 'Common profile must retain old AUTO exclusions')
    require(str(pin) == plan['expected_pin'] and pin_record['source_commit'] == plan['expected_native_commit'], 'Validated unchanged 3647 pin required')
    expected_inputs = checked_inputs(plan, selection)
    c = Path(plan['campaign'])
    name = 'lp-or810-price-mixing-pilot6-mixing-s0-300'
    require(not c.exists() and not (Path(plan['evaluation'])/'results'/name).exists(), 'Fresh campaign/result name required')
    c.mkdir()
    inputs = c/'instances'
    inputs.mkdir()
    for filename in expected_inputs:
        shutil.copyfile(Path(plan['source_instances'])/filename, inputs/filename)
    verify_copied_inputs(inputs, expected_inputs)
    env = environment(plan, pin)
    execution = {'created_utc': utc(), 'pin': str(pin), **pin_record, 'run_name': name,
                 'baseline_run_names': read(Path(plan['baseline_freeze']))['run_names'],
                 'input_hashes': expected_inputs,
                 'environment': {k: v for k, v in env.items() if k.startswith(('HBS_', 'HIGHS_COMPL_'))},
                 'settings': {'seconds': 300, 'jobs': 3, 'threads': 1, 'seed': 0},
                 'support_sha256': support_hashes(plan), 'prospective_plan_sha256': digest(args.metadata/'plan.json'),
                 'prospective_freeze_sha256': digest(args.metadata/'freeze.json'), 'expected_logs': 6}
    write_new(c/'execution-freeze.json', execution)
    preflight(pin, ['mixing'], {'mixing': env}, c/'preflight', args.known_instances)
    wait_idle()
    current = verify_validation_and_pin(args.validation.resolve(), pin)
    require(all(current[k] == pin_record[k] for k in ('source_commit', 'manifest_sha256', 'validation_sha256')), 'Pin/validation changed')
    check_frozen_support(execution)
    verify_copied_inputs(inputs, expected_inputs)
    command = [sys.executable, 'run_benchmark.py', name, '--solver', str(pin/'highs-bilevel'),
               '--instances', str(inputs), '--time-limit', '300', '--jobs', '3', '--solver-threads', '1',
               '--flag=--seed', '--flag', '0']
    for key, value in execution['environment'].items():
        command += ['--env', key+'='+value]
    errors, stage = [], {'started_utc': utc()}
    try:
        with (c/(name+'.out')).open('x') as output:
            process = subprocess.run(command, cwd=Path(plan['evaluation']), env=env,
                                     stdout=output, stderr=subprocess.STDOUT, check=False)
        stage['runner_exit_code'] = process.returncode
        if process.returncode: errors.append('runner returned '+str(process.returncode))
        verify_finished(Path(plan['evaluation'])/'results'/name, names)
    except Exception as error:
        stage['error'] = type(error).__name__+': '+str(error)
        errors.append(stage['error'])
    stage.update(finished_utc=utc(), errors=errors)
    audit.write(c/'timing-finished.json', stage)
    if not errors: (c/'campaign-complete.txt').write_text('complete\n')
    clear = postprocess(args, plan, selection, names, execution, errors)
    print('All6 planned records retained; audit clear:', clear, '; no DB/dashboard/publication actions.', flush=True)
    return 0 if clear else 1


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--metadata', type=Path, default=Path(__file__).resolve().parents[1]/'results/or810_price_mixing_pilot6')
    p.add_argument('--pin', type=Path)
    p.add_argument('--validation', type=Path)
    p.add_argument('--known-instances', type=Path, default=Path('/home/tkleinert/repositories/bobilib/curated-test-set'))
    p.add_argument('--execute', action='store_true')
    args = p.parse_args()
    args.metadata = args.metadata.resolve()
    plan, selection, names = metadata(args.metadata)
    if not args.execute:
        print(json.dumps({'status': 'metadata-only; no pin/input/log access or files/solves created',
                          'arms': ['mixing'], 'cases': len(names), 'preflights': 6}, indent=2))
        return 0
    require(args.pin is not None and args.validation is not None, '--execute requires explicit --pin and --validation')
    with (Path(plan['campaign']).parent/'.or810-price-mixing-pilot6-controller.lock').open('a') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        return execute(args, plan, selection, names)


if __name__ == '__main__':
    raise SystemExit(main())
