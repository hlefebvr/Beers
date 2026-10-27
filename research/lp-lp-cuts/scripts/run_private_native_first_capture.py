#!/usr/bin/env python3
"""Bounded diagnostic runner for the research-only current native first LP.

Requires an explicitly built helper and pin. Sequential seven-case capture,
not solver timing. Refusals are retained; never invokes a compiler or retries.
"""
import argparse
from collections import Counter
from fractions import Fraction as Q
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import time


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--helper', type=Path, required=True)
    parser.add_argument('--pin', type=Path, required=True)
    parser.add_argument('--campaign', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--replay-only', action='store_true', help='revalidate existing raw captures; starts no processes')
    args = parser.parse_args(); args.output.mkdir(parents=True, exist_ok=True)
    plan_path = args.campaign / 'high7-slack-clause-cglp-plan.json'
    plan = json.loads(plan_path.read_text()); assert Path(plan['pin']) == args.pin
    pin_manifest = json.loads((args.pin / 'manifest.json').read_text())
    assert all(sha(args.pin / name) == value for name, value in pin_manifest.items())
    native_hashes = json.loads((args.pin / 'native-source-sha256.json').read_text())
    assert all(sha(name) == value for name, value in native_hashes.items())
    assert not subprocess.check_output(['git', 'diff', '--name-only', '7dde0945a', '--', 'highs'], text=True).strip()
    env = {k: v for k, v in os.environ.items() if not k.startswith('HBS_')}
    env.update(plan['common']); env.update(plan['variants']['control'])
    env.update({'LD_LIBRARY_PATH': str(args.pin), 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1'})
    ldd = subprocess.check_output(['ldd', str(args.helper)], text=True, env=env)
    (args.output / 'helper.ldd.txt').write_text(ldd)
    resolved = [line.split('=>', 1)[1].strip().split()[0] for line in ldd.splitlines() if 'libhighs.so' in line and '=>' in line]
    assert len(resolved) == 1 and Path(resolved[0]).resolve() == (args.pin / 'libhighs.so.1.15.1').resolve()
    assert sha(resolved[0]) == pin_manifest['libhighs.so.1.15.1']
    census_path = Path('research/lp-lp-cuts/results/conic_automatic_policy/native-census.json')
    census = [r for r in json.loads(census_path.read_text())['records'] if r.get('proposed_lp_lp_preeligible')]
    assert len(census) == 7
    stems = sorted((args.campaign / 'instances-high7').glob('*.aux'))
    assert {p.name[:-4] for p in stems} == {r['instance'] for r in census}
    cpp = Path('research/lp-lp-cuts/scripts/capture_private_native_first.cpp')
    dependencies = Path(args.output / 'helper.d').read_text().replace('\\\n', '').split(':', 1)[1].split()
    metadata = {'profile': 'DECLARED PRIVATE BUILD+SD PROFILE; NOT untouched facade equivalence',
        'pin': str(args.pin), 'pin_manifest': pin_manifest, 'plan_path': str(plan_path), 'plan_sha256': sha(plan_path),
        'helper': str(args.helper), 'helper_sha256': sha(args.helper), 'cpp_source': str(cpp), 'cpp_source_sha256': sha(cpp),
        'runner_sha256': sha(__file__), 'compiler': subprocess.check_output(['g++', '--version'], text=True).splitlines()[0],
        'compile_command': 'g++ -std=c++17 -O2 -DNDEBUG -I. -Ihighs -Ibuild -Iextern -MMD -MF OUTPUT/helper.d SOURCE -L' + str(args.pin) + ' -Wl,-rpath,' + str(args.pin) + ' -lhighs -pthread -o HELPER',
        'dependency_hashes': {p: sha(p) for p in dependencies}, 'native_source_hashes_verified': native_hashes,
        'tracked_highs_diff_from_pin': [], 'census_sha256': sha(census_path), 'effective_hbs': plan['common'],
        'omp_blas_threads': 1, 'sequential': True, 'native_allowance_seconds': 1, 'external_timeout_per_case_seconds': 20,
        'full_driver_prepare': False, 'native_profile': 'constructor raw snapshot; build_model; configure(1,false,choose,false,seed0); if !sd_exact prepare_sd_corners/setup_sd_aggregate_root_template; Highs copy; shared immediate-stop capture',
        'records': []}
    points = []; started = time.monotonic()
    from screen_exchange_recourse_affine import bind_point
    from screen_exchange_recourse_policy import load
    for aux in stems:
        name = aux.name[:-4]; stem = str(aux)[:-4]; record = {'instance': name}; before = time.monotonic()
        raw_json = args.output / (name + '.json'); log = args.output / (name + '.log')
        command = [str(args.helper), stem, str(raw_json)]; record['command'] = command
        census_record = next(r for r in census if r['instance'] == name)
        record['input_hashes'] = {str(p): sha(p) for p in (aux, aux.with_name(name + '.mps.gz'))}
        assert sorted(record['input_hashes'].values()) == sorted(census_record['inputs'].values())
        try:
            if not args.replay_only:
                with log.open('w') as stream:
                    completed = subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, env=env, timeout=20)
                record['exit_code'] = completed.returncode
            else:
                record['exit_code'] = None
                record['execution_scope'] = 'REPLAY ONLY; no native process launched'
            point = json.loads(raw_json.read_text()); record['capture'] = point
            if point.get('valid'):
                assert args.replay_only or completed.returncode == 0
                data, _, binding = bind_point(load(census_record), point)
                # Native row order and lexical raw budget order can differ.
                # Compare COEFFICIENT/RHS PAIRS, never separately sorted arrays.
                native_budgets = Counter((tuple(map(Q, w)), Q(b)) for w, b in zip(point['raw_leader_matrix'], point['raw_leader_capacities']))
                raw_budgets = Counter((tuple(map(Q, w)), Q(b)) for w, b in zip(data['W'], data['A']))
                assert native_budgets == raw_budgets
                record['binding'] = binding
                point['capture_metadata'] = {'cpp_source_sha256': metadata['cpp_source_sha256'], 'helper_sha256': metadata['helper_sha256'],
                    'library_sha256': pin_manifest['libhighs.so.1.15.1'], 'input_hashes': record['input_hashes'], 'profile': metadata['profile']}
                points.append(point)
            else:
                record['refusal'] = point.get('reason', 'native helper refused')
        except Exception as error:
            record['refusal'] = repr(error)
        record['seconds'] = time.monotonic() - before; metadata['records'].append(record)
        (args.output / 'capture-metadata.json').write_text(json.dumps(metadata, indent=2) + '\n')
        (args.output / 'points.json').write_text(json.dumps(points, indent=2) + '\n')
        print(name, 'captured' if name in [p['instance'] for p in points] else 'REFUSED', flush=True)
    metadata.update({'seconds': time.monotonic() - started, 'valid_points': len(points), 'refusals': len(stems) - len(points),
                     'total_native_iterations': sum(p['native_iterations'] for p in points), 'total_native_seconds': sum(p['native_seconds'] for p in points)})
    (args.output / 'capture-metadata.json').write_text(json.dumps(metadata, indent=2) + '\n')
    print(json.dumps({k: metadata[k] for k in ('valid_points', 'refusals', 'seconds', 'total_native_iterations', 'total_native_seconds')}))

if __name__ == '__main__':
    main()
