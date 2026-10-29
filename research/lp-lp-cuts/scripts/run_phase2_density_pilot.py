#!/usr/bin/env python3
"""Explicitly launch a reviewed, validated, matched density pilot cohort.

Importing this module does no I/O. Without --execute it checks frozen metadata
only; it neither opens active logs nor creates a pin, input set or run directory.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time


ARMS = ('none', 'auto', 'density_only')
CHECKS = ('hbs', 'ordinary', 'capi', 'mip_lp', 'density_force', 'auto_equivalence')
KNOWN = {'2AP05-1': -38.8571428571, 'weish10.dat-100': 2079.5,
         'rndgraph-80_3-3-3_002': 5.28571428571, 'interdiction35-6': 259.95505618,
         'K5030W09.KNP': 2148.81651376, 'sorrell3_0_100': -256}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


def write_new(path, value):
    with path.open('x') as stream:
        stream.write(json.dumps(value, indent=2, allow_nan=False) + '\n')


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def frozen_metadata(directory):
    """Only committed small metadata is read before the execution gates."""
    freeze = read(directory/'freeze.json')
    for name, expected in freeze['files_sha256'].items():
        require(digest(directory/name) == expected, 'Prospective file changed: '+name)
    plan, selection = read(directory/'plan.json'), read(directory/'selection.json')
    require(digest(directory/'selection.json') == plan['selection_sha256'], 'Selection hash changed')
    require(digest(directory/'selected-instances.txt') == plan['selected_instances_sha256'], 'Names hash changed')
    rows = selection['records']
    names = [row['stem'] for row in rows]
    require(len(rows) == len(set(names)) == 81, 'Expected 81 distinct prospective cases')
    require(set(names) == set((directory/'selected-instances.txt').read_text().splitlines()), 'Names differ')
    for cohort, count in [('lower_resources', 54), ('higher_controls', 27)]:
        require(sum(r['cohort'] == cohort for r in rows) == count, 'Cohort count changed')
    require(all(1 <= r['resource_count'] <= 32 and 1 <= r['items'] <= 2000 and
                1 <= r['leader_budget_rows'] <= 64 for r in rows), 'Outside force-only structural limits')
    require(all((r['resource_count'] <= 5) == (r['cohort'] == 'lower_resources') for r in rows), 'Wrong cohort')
    require(plan['arms']['density_only']['HBS_DENSITY_RESOURCE_PRICE_BOUND'] == '1', 'Density must be forced')
    require(list(plan['arms']) == list(ARMS), 'Arm order changed')
    return plan, rows


def arm_environments(parent, common_plan, pilot_plan):
    """No inherited solver knob, including unlisted experimental flags, leaks."""
    base = {k: v for k, v in parent.items()
            if not k.startswith(('HBS_', 'HIGHS_COMPL_'))}
    for key in common_plan['unset']:
        base.pop(key, None)
    envs = {}
    for arm in ARMS:
        envs[arm] = {**base, **common_plan['common'], **pilot_plan['arms'][arm]}
    return envs


def verify_validation_and_pin(validation_path, pin):
    validation = read(validation_path)
    require(validation.get('status') == 'passed', 'Native validation has not passed')
    require(all(validation.get('checks', {}).get(k) is True for k in CHECKS), 'Missing native check')
    commit = validation.get('source_commit', '')
    require(re.fullmatch('[0-9a-f]{40}', commit) is not None, 'Missing exact source commit')
    require((pin/'highs-bilevel.git-commit').read_text().strip() == commit, 'Pin and validated source differ')
    native = read(pin/'native-source-sha256.json')
    require(native == validation.get('native_hashes') and bool(native), 'Pin native-source hashes differ')
    manifest = read(pin/'manifest.json')
    require('highs-bilevel.real' in manifest and 'highs-bilevel' in manifest and
            any(n.startswith('libhighs.so') for n in manifest), 'Incomplete executable/library pin')
    for name, expected in manifest.items():
        path = pin/name
        require(path.resolve().is_relative_to(pin.resolve()), 'Pin member escapes private directory')
        require(digest(path) == expected, 'Pin hash mismatch: '+name)
    require(os.access(pin/'highs-bilevel', os.X_OK), 'Pin wrapper is not executable')
    env = {**os.environ, 'LD_LIBRARY_PATH': str(pin)}
    result = subprocess.run(['ldd', str(pin/'highs-bilevel.real')], env=env,
                            capture_output=True, text=True, check=True)
    lines = [line for line in result.stdout.splitlines() if 'libhighs' in line]
    require(bool(lines) and all(str(pin.resolve())+'/' in line and 'not found' not in line for line in lines),
            'libhighs does not resolve to private pin')
    return {'source_commit': commit, 'manifest_sha256': digest(pin/'manifest.json'),
            'validation_sha256': digest(validation_path), 'ldd': result.stdout}


def idle_gate():
    from finish_or810_campaign import active_measurement_processes
    require(not active_measurement_processes(), 'A measurement or build is active; no work launched')
    require(os.getloadavg()[0] <= 1.5, 'Machine not idle; no work launched')


def wait_idle():
    from finish_or810_campaign import active_measurement_processes
    while active_measurement_processes() or os.getloadavg()[0] > 1.5:
        time.sleep(30)


def preflight(pin, cohort, envs, directory, known_dir):
    directory.mkdir()
    def one(arm, name):
        result = subprocess.run([str(pin/'highs-bilevel'), '-i', str(known_dir/name),
                                 '-r', 'lp-lp', '-t', '300', '-j', '1', '--seed', '0'],
                                env=envs[arm], capture_output=True, text=True, timeout=310)
        output = result.stdout + result.stderr
        (directory/(arm+'-'+name+'.txt')).write_text(output)
        values = re.findall(r'^\s*Primal bound\s+(\S+)', output, re.M)
        try:
            actual = float(values[-1]) if values else None
        except ValueError:
            actual = None
        passed = result.returncode == 0 and actual is not None and abs(actual-KNOWN[name]) <= 1e-6*max(1, abs(KNOWN[name]))
        return {'arm': arm, 'cohort': cohort, 'instance': name, 'exit': result.returncode,
                'actual': actual if actual is not None and abs(actual) < float('inf') else None,
                'passed': passed}
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures = [pool.submit(one, arm, name) for arm in ARMS for name in KNOWN]
        rows = [future.result() for future in as_completed(futures)]
    write_new(directory/'summary.json', rows)
    require(len(rows) == 18 and all(r['passed'] for r in rows), 'Actual-profile preflight failed; evidence retained')


def verify_finished(directory, names):
    actual = {path.stem for path in directory.glob('*.log')}
    require(actual == set(names), 'Missing or unexpected logs in '+str(directory))
    for name in names:
        # Only completion, never a performance verdict. All error statuses stay.
        with (directory/(name+'.log')).open('rb') as stream:
            stream.seek(max(0, stream.seek(0, 2)-4096))
            require(b'wall time:' in stream.read(), 'Unfinished log: '+name)


def execute(args, prospective, rows):
    from or810_review_gate import require_root_review
    campaign, pin = args.campaign.resolve(), args.pin.resolve()
    require_root_review(campaign)
    require((campaign/'or810-auto-census-campaign-complete.txt').read_text().strip() == 'complete', 'First campaign incomplete')
    require((campaign/'or810-auto-census-analysis-ready.txt').is_file(), 'First analysis not ready')
    idle_gate()  # before reading/hashing raw inputs or the new private pin
    common_path = campaign/'or810-auto-census-plan.json'
    require(digest(common_path) == prospective['source_environment_plan_sha256'], 'Source environment changed')
    common = read(common_path)
    require(pin != Path(common['pin']).resolve(), 'Phase2 needs a new validated pin')
    pin_record = verify_validation_and_pin(args.validation.resolve(), pin)
    cohort = args.cohort
    prefix = 'phase2-density-'+('lower54' if cohort == 'lower_resources' else 'higher27')
    if cohort == 'higher_controls':
        require(args.lower_review is not None, 'Higher controls require explicit lower-cohort root review')
        lower = read(args.lower_review)
        require(lower.get('reviewed_by') == 'root' and lower.get('continue_higher_controls') is True and
                lower.get('replacement_rejected') is False, 'Lower review does not authorize higher controls')
        require(lower.get('lower_freeze_sha256') == digest(campaign/'phase2-density-lower54-freeze.json'), 'Lower review stale')
        lower_freeze = read(campaign/'phase2-density-lower54-freeze.json')
        require(lower_freeze.get('pin') == str(pin) and
                lower_freeze.get('manifest_sha256') == pin_record['manifest_sha256'], 'Higher controls need the same lower-cohort pin')
        require((campaign/'phase2-density-lower54-campaign-complete.txt').read_text().strip() == 'complete', 'Lower cohort incomplete')
        require(lower.get('lower_audit_artifacts_sha256'), 'Missing reviewed lower audit evidence')
        for name, expected in lower['lower_audit_artifacts_sha256'].items():
            path = campaign/name
            require(path.resolve().is_relative_to(campaign) and digest(path) == expected, 'Lower audit evidence changed')
    selected = sorted((r for r in rows if r['cohort'] == cohort), key=lambda r: r['stem'])
    names = [row['stem'] for row in selected]
    result_names = ['lp-'+prefix+'-'+arm+'-s0-300' for arm in ARMS]
    for name in result_names:
        require(not (campaign/'evaluation-worktree/results'/name).exists(), 'Fresh run required: '+name)
    require(not (campaign/(prefix+'-freeze.json')).exists(), 'Cohort already frozen; investigate recovery explicitly')
    input_dir = campaign/('instances-'+prefix)
    require(not input_dir.exists(), 'Fresh cohort input directory required')
    # Source hashes come from the prospective selection; never select by outcome.
    input_dir.mkdir()
    input_hashes = {}
    for row in selected:
        for suffix, key in [('.aux', 'aux_sha256'), ('.mps.gz', 'mps_sha256')]:
            name = row['stem']+suffix
            source = campaign/'instances-or810'/name
            require(digest(source) == row[key], 'Prospective input changed: '+name)
            shutil.copyfile(source, input_dir/name)
            require(digest(input_dir/name) == row[key], 'Input copy mismatch: '+name)
            input_hashes[name] = row[key]
    envs = arm_environments(os.environ, common, prospective)
    for env in envs.values():
        env['LD_LIBRARY_PATH'] = str(pin)
    plan = {'cohort': cohort, 'selected': selected, 'pin': str(pin), **pin_record,
            'prospective_plan_sha256': digest(args.metadata/'plan.json'),
            'root_review_sha256': digest(campaign/'or810-auto-census-root-review.json'),
            'lower_review_sha256': digest(args.lower_review) if args.lower_review else None,
            'input_hashes': input_hashes, 'seconds': 300, 'jobs': 3, 'threads': 1, 'seed': 0,
            'arm_order': list(ARMS), 'result_names': result_names,
            'environment': {arm: {k: v for k, v in env.items() if k.startswith(('HBS_', 'HIGHS_COMPL_'))}
                            for arm, env in envs.items()},
            'created_utc': datetime.now(timezone.utc).isoformat(), 'expected_logs': len(names)*3}
    write_new(campaign/(prefix+'-freeze.json'), plan)
    preflight(pin, cohort, envs, campaign/(prefix+'-preflight'), args.known_instances)
    wait_idle()
    for arm, run_name in zip(ARMS, result_names):
        require(digest(pin/'manifest.json') == pin_record['manifest_sha256'], 'Pin manifest changed')
        require(digest(args.validation.resolve()) == pin_record['validation_sha256'], 'Validation evidence changed')
        verify_validation_and_pin(args.validation.resolve(), pin)
        for name, expected in input_hashes.items():
            require(digest(input_dir/name) == expected, 'Cohort input changed')
        command = [sys.executable, 'run_benchmark.py', run_name, '--solver', str(pin/'highs-bilevel'),
                   '--instances', str(input_dir), '--time-limit', '300', '--jobs', '3',
                   '--solver-threads', '1', '--flag=--seed', '--flag', '0']
        for key, value in plan['environment'][arm].items():
            command.extend(['--env', key+'='+value])
        with (campaign/(run_name+'.out')).open('x') as output:
            subprocess.run(command, cwd=campaign/'evaluation-worktree', env=envs[arm],
                           stdout=output, stderr=subprocess.STDOUT, check=True)
        verify_finished(campaign/'evaluation-worktree/results'/run_name, names)
        print('Completed', run_name, flush=True)
    (campaign/(prefix+'-campaign-complete.txt')).write_text('complete\n')
    print('Cohort complete; root correctness/coverage/performance audit required. No publication or higher cohort launched.', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--metadata', type=Path, default=Path(__file__).resolve().parents[1]/'results/phase2_density_pilot')
    parser.add_argument('--campaign', type=Path, required=True)
    parser.add_argument('--cohort', choices=('lower_resources', 'higher_controls'), required=True)
    parser.add_argument('--pin', type=Path)
    parser.add_argument('--validation', type=Path)
    parser.add_argument('--lower-review', type=Path)
    parser.add_argument('--known-instances', type=Path, default=Path('/home/tkleinert/repositories/bobilib/curated-test-set'))
    parser.add_argument('--execute', action='store_true', help='Starts native preflights and timing only after every gate passes')
    args = parser.parse_args()
    prospective, rows = frozen_metadata(args.metadata)
    if not args.execute:
        print(json.dumps({'status': 'metadata-only; no pin/input/log access, files created, or solves',
                          'cohort': args.cohort, 'cases': sum(r['cohort'] == args.cohort for r in rows)}, indent=2))
        return
    require(args.pin is not None and args.validation is not None, '--execute requires explicit --pin and --validation')
    # Prevent duplicate cohort controllers; hold through preflights and all arms.
    with (args.campaign/'.phase2-density-controller.lock').open('a') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        execute(args, prospective, rows)


if __name__ == '__main__':
    main()
