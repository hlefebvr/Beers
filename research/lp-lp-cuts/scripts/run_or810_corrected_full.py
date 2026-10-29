#!/usr/bin/env python3
"""Run corrected full810 arms explicitly, with a root-audit stop after AUTO.

Default is metadata-only. No native build, private pin creation, analysis,
database ingestion or publication is performed by this adapter.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import fcntl
import json
import os
from pathlib import Path
import re
import subprocess
import sys

from run_phase2_density_pilot import (KNOWN, digest, idle_gate, read, require,
    verify_finished, verify_validation_and_pin, wait_idle, write_new)


def metadata(directory):
    plan, freeze = read(directory/'plan.json'), read(directory/'freeze.json')
    require(digest(directory/'plan.json') == freeze['plan_sha256'], 'Prospective plan changed')
    require(plan['arm_order'] == ['none', 'auto', 'density_only'], 'Arm order changed')
    require(plan['stage_arms'] == {'paired': ['none', 'auto'], 'density': ['density_only']}, 'Stage boundary changed')
    require((plan['cases_per_arm'], plan['seconds'], plan['seed'], plan['jobs'], plan['solver_threads'])
            == (810, 300, 0, 3, 1), 'Matched experiment settings changed')
    return plan, freeze


def artifact_review(path, root):
    review = read(path)
    require(review.get('reviewed_by') == 'root', 'Explicit root review required')
    require(review.get('reviewed_utc'), 'Review timestamp required')
    artifacts = review.get('artifacts_sha256', {})
    require(bool(artifacts), 'Reviewed artifact hashes required')
    for name, expected in artifacts.items():
        member = (root/name).resolve()
        require(member.is_relative_to(root.resolve()) and member.is_file()
                and digest(member) == expected, 'Reviewed evidence changed: '+name)
    return review


def quarantine_gate(parent):
    review = artifact_review(parent/'or810-auto-census-quarantine-review.json', parent)
    require(review.get('original_results_quarantined') is True
            and review.get('authorize_corrected_validation') is True
            and review.get('known_failure') == 'sd-aggregate-delivery',
            'Original failure must be explicitly quarantined before correction validation')
    require({'flags.json', 'integrity.json', 'postprocess-complete.json'} <=
            {Path(n).name for n in review['artifacts_sha256']}, 'Original audit provenance incomplete')
    require(any(n.endswith('.tar.gz') for n in review['artifacts_sha256']),
            'Preserved original evidence archive is required')
    return review


def environments(plan, pin):
    base = {k: v for k, v in os.environ.items() if not k.startswith(('HBS_', 'HIGHS_COMPL_'))}
    for key in plan['unset']:
        base.pop(key, None)
    return {arm: {**base, **plan['common'], **values, 'LD_LIBRARY_PATH': str(pin)}
            for arm, values in plan['variants'].items()}


def preflight(pin, arms, envs, directory, known_dir):
    directory.mkdir()
    def one(arm, name):
        result = subprocess.run([str(pin/'highs-bilevel'), '-i', str(known_dir/name),
            '-r', 'lp-lp', '-t', '300', '-j', '1', '--seed', '0'], env=envs[arm],
            capture_output=True, text=True, timeout=310)
        text = result.stdout + result.stderr
        (directory/(arm+'-'+name+'.txt')).write_text(text)
        values = re.findall(r'^\s*Primal bound\s+(\S+)', text, re.M)
        try:
            actual = float(values[-1]) if values else None
        except ValueError:
            actual = None
        passed = result.returncode == 0 and actual is not None and abs(actual-KNOWN[name]) <= 1e-6*max(1, abs(KNOWN[name]))
        return {'arm': arm, 'seed': 0, 'instance': name, 'exit': result.returncode,
                'actual': actual if actual is not None and abs(actual) < float('inf') else None, 'passed': passed}
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows = list(as_completed([pool.submit(one, arm, name) for arm in arms for name in KNOWN]))
        results = [future.result() for future in rows]
    write_new(directory/'summary.json', results)
    require(len(results) == 6*len(arms) and all(r['passed'] for r in results), 'Actual-profile preflight failed')


def execute(args, plan, prospective):
    c, parent = Path(plan['campaign']), Path(plan['campaign']).parent
    pin, validation_path = args.pin.resolve(), args.validation.resolve()
    quarantine_gate(parent)  # Does not require clearing the original known failures.
    idle_gate()
    for name, key in [('or810-input-manifests.json', 'input_manifest_sha256'),
                      ('full-or-inventory.json', 'inventory_sha256'),
                      ('or810-auto-census-plan.json', 'original_plan_sha256')]:
        require(digest(parent/name) == prospective[key], 'Original frozen metadata changed: '+name)
    old = read(parent/'or810-auto-census-plan.json')
    require(pin != Path(old['pin']).resolve(), 'Corrected kernel requires a new private pin for all arms')
    validation = read(validation_path)
    require(all(validation.get('checks', {}).get(k) is True for k in plan['native_required_checks']),
            'Corrected native validation, including SD delivery and original failure regressions, is incomplete')
    pin_record = verify_validation_and_pin(validation_path, pin)
    inventory = read(Path(plan['inventory']))
    names = sorted(r['stem'] for r in inventory['records'])
    require(len(names) == len(set(names)) == 810, 'Full810 membership changed')
    hashes = read(Path(plan['input_manifest']))['or810']
    require(set(hashes) == {n+suffix for n in names for suffix in ('.aux', '.mps.gz')}, 'Input manifest membership changed')
    inputs = Path(plan['instances'])
    for name, expected in hashes.items():
        require((inputs/name).is_file() and not (inputs/name).is_symlink()
                and digest(inputs/name) == expected, 'Frozen physical input changed: '+name)
    run_names = {arm: 'lp-'+plan['family']+'-'+arm+'-s0-300' for arm in plan['arm_order']}
    if args.stage == 'density':
        require((c/'paired-campaign-complete.txt').read_text().strip() == 'complete', 'Corrected paired campaign incomplete')
        require((c/'paired-analysis-ready.txt').is_file() and not (c/'paired-REVIEW-REQUIRED.txt').exists(),
                'Corrected paired postprocess is not clear/ready')
        previous = read(c/'execution-freeze.json')
        require(previous.get('pin') == str(pin) and
                previous.get('prospective_plan_sha256') == digest(args.metadata/'plan.json'),
                'Density must retain the paired private pin and prospective plan')
        for key in ('source_commit', 'manifest_sha256', 'validation_sha256'):
            require(previous[key] == pin_record[key], 'Density must use the exact paired pin/validation: '+key)
        review = artifact_review(c/'paired-root-review.json', c)
        require(review.get('audit_clear') is True and review.get('proceed_density_only') is True
                and review.get('paired_runs') == [run_names[a] for a in ['none', 'auto']]
                and review.get('paired_freeze_sha256') == digest(c/'execution-freeze.json'), 'Corrected paired root audit is not clear/current')
        require({'paired-audit/'+name for name in ('analysis.json', 'integrity.json', 'flags.json',
                'postprocess-complete.json', 'archive-manifest.json')} <= set(review['artifacts_sha256']),
                'Root review must bind the complete authoritative paired audit and archive manifest')
        for basename in ['flags.json', 'integrity.json', 'analysis.json']:
            require(basename in {Path(n).name for n in review['artifacts_sha256']}, 'Paired audit lacks '+basename)
        for name in review['artifacts_sha256']:
            if Path(name).name == 'flags.json':
                require(read(c/name) == [], 'Corrected paired audit flags remain')
            elif Path(name).name == 'integrity.json':
                integrity = read(c/name)
                require(integrity.get('finalization_allowed') is True and integrity.get('completed_logs') == 1620
                        and integrity.get('retained_records') == 1620 and integrity.get('paired_cases_checked') == 810
                        and integrity.get('preflight_passes') == 12 and integrity.get('status_reference_all_pair_flags') == 0,
                        'Corrected paired audit is incomplete/blocked')
        post = read(c/'paired-audit/postprocess-complete.json')
        archived = post.get('archive', {})
        archive_path = c/'paired-audit/corrected-paired-or810-evidence.tar.gz'
        require(post.get('audit_clear') is True and archived.get('complete_1620_log_archive') is True
                and archived.get('logs') == 1620 and archived.get('path') == str(archive_path)
                and archive_path.is_file() and digest(archive_path) == archived.get('sha256'),
                'Complete unchanged corrected paired evidence archive is required before density timing')
    arms = plan['stage_arms'][args.stage]
    for arm in arms:
        require(not (Path(plan['evaluation'])/'results'/run_names[arm]).exists(), 'Fresh corrected result name required')
    c.mkdir(exist_ok=True)
    with (c/'.controller.lock').open('a') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        envs = environments(plan, pin)
        if args.stage == 'paired':
            write_new(c/'execution-freeze.json', {'prospective_plan_sha256': digest(args.metadata/'plan.json'),
                'pin': str(pin), **pin_record, 'input_manifest_sha256': prospective['input_manifest_sha256'],
                'quarantine_review_sha256': digest(parent/'or810-auto-census-quarantine-review.json'),
                'created_utc': datetime.now(timezone.utc).isoformat(), 'run_names': run_names,
                'settings': {'seconds': 300, 'jobs': 3, 'threads': 1, 'seed': 0},
                'environment': {a: {k: v for k, v in env.items() if k.startswith(('HBS_', 'HIGHS_COMPL_'))}
                                for a, env in envs.items()}})
        preflight(pin, arms, envs, c/(args.stage+'-preflight'), args.known_instances)
        wait_idle()
        for arm in arms:
            current = verify_validation_and_pin(validation_path, pin)
            require(all(current[k] == pin_record[k] for k in ('source_commit', 'manifest_sha256', 'validation_sha256')),
                    'Frozen pin/validation changed between arms')
            for name, expected in hashes.items():
                require(digest(inputs/name) == expected, 'Frozen input changed between arms: '+name)
            command = [sys.executable, 'run_benchmark.py', run_names[arm], '--solver', str(pin/'highs-bilevel'),
                '--instances', str(inputs), '--time-limit', '300', '--jobs', '3', '--solver-threads', '1', '--flag=--seed', '--flag', '0']
            for key, value in {**plan['common'], **plan['variants'][arm]}.items():
                command += ['--env', key+'='+value]
            with (c/(run_names[arm]+'.out')).open('x') as output:
                subprocess.run(command, cwd=Path(plan['evaluation']), env=envs[arm], stdout=output, stderr=subprocess.STDOUT, check=True)
            verify_finished(Path(plan['evaluation'])/'results'/run_names[arm], names)
            print('Completed', run_names[arm], flush=True)
        (c/(args.stage+'-campaign-complete.txt')).write_text('complete\n')
    print('Stage complete. Root correctness audit required; no next stage, analysis or publication launched.', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--metadata', type=Path, default=Path(__file__).resolve().parents[1]/'results/or810_corrected_full')
    parser.add_argument('--stage', choices=('paired', 'density'), required=True)
    parser.add_argument('--pin', type=Path)
    parser.add_argument('--validation', type=Path)
    parser.add_argument('--known-instances', type=Path, default=Path('/home/tkleinert/repositories/bobilib/curated-test-set'))
    parser.add_argument('--execute', action='store_true')
    args = parser.parse_args()
    plan, freeze = metadata(args.metadata)
    if not args.execute:
        print(json.dumps({'status': 'metadata-only; no pin/input/log access or files/solves created',
                          'stage': args.stage, 'arms': plan['stage_arms'][args.stage], 'cases_each': 810}, indent=2))
        return
    require(args.pin is not None and args.validation is not None, 'Execution requires explicit validated --pin and --validation')
    execute(args, plan, freeze)


if __name__ == '__main__':
    main()
