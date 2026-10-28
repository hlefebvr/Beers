#!/usr/bin/env python3
"""Independently audit the frozen CAP84 logs; never launch or finalize runs."""
import argparse
from collections import Counter
import hashlib
import importlib.util
import itertools
import json
import math
from pathlib import Path
import re


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def number(report, label):
    match = re.search(r'^\s*' + re.escape(label) + r'\s+([-+0-9.eE]+)', report, re.M)
    assert match, label
    value = float(match[1])
    assert math.isfinite(value), (label, value)
    return value


def fields(text, tag):
    rows = []
    for line in re.findall(r'^\[' + re.escape(tag) + r'\].*$', text, re.M):
        body, _, reason = line.partition(' reason=')
        row = dict(re.findall(r'\b(\w+)=([^\s]+)', body))
        row['reason'] = reason
        rows.append(row)
    return rows


def sgm(values, shift):
    return math.expm1(sum(math.log1p(v / shift) for v in values) / len(values)) * shift if values else None


def compare(left, right):
    assert set(left) == set(right)
    common = [k for k in left if left[k]['status'] == right[k]['status'] == 'Optimal']
    result = {'common_count': len(common), 'common_keys': common}
    for label, data in [('base', left), ('candidate', right)]:
        result[label + '_solved'] = sum(r['status'] == 'Optimal' for r in data.values())
        for shift in [1, 10]:
            result[f'{label}_shift{shift}'] = sgm([data[k]['seconds'] for k in common], shift)
    for shift in [1, 10]:
        b, c = result[f'base_shift{shift}'], result[f'candidate_shift{shift}']
        result[f'ratio_shift{shift}'] = c / b if common else None
    result['gained'] = [k for k in left if left[k]['status'] != 'Optimal' and right[k]['status'] == 'Optimal']
    result['lost'] = [k for k in left if left[k]['status'] == 'Optimal' and right[k]['status'] != 'Optimal']
    result['faster'] = [k for k in common if right[k]['seconds'] < left[k]['seconds']]
    result['slower'] = [k for k in common if right[k]['seconds'] > left[k]['seconds']]
    result['tied'] = [k for k in common if right[k]['seconds'] == left[k]['seconds']]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    c, out = args.campaign, args.output
    assert (c / 'high7-resource-price-cap-controller-complete.txt').read_text().strip() == 'complete'
    assert (c / 'high7-resource-price-cap-repeat-controller-complete.txt').read_text().strip() == 'complete'
    repo = Path(__file__).resolve().parents[3]
    archive = repo / 'research/lp-lp-cuts/results'
    plans = [json.loads((c / (p + '-plan.json')).read_text()) for p in ['high7-resource-price-cap', 'high7-resource-price-cap-repeat']]
    pin = Path(plans[0]['pin'])
    assert plans[1]['pin'] == str(pin)
    manifest = json.loads((pin / 'manifest.json').read_text())
    assert all(sha(pin / name) == digest for name, digest in manifest.items())
    inputs = json.loads((c / 'high7-menu-input-manifests.json').read_text())['high7']
    assert all(sha(c / 'instances-high7' / name) == digest for name, digest in inputs.items())
    names = sorted(p.stem for p in (c / 'instances-high7').glob('*.aux'))
    assert len(names) == 7
    assert len(set(names)) == 7
    pf = []
    for prefix, expected in [('high7-resource-price-cap', 24), ('high7-resource-price-cap-repeat', 48)]:
        rows = json.loads((c / (prefix + '-preflight/summary.json')).read_text())
        assert len(rows) == expected and all(r['passed'] for r in rows)
        pf.extend(rows)
    native_refs = {'pb6.dat-50': [667.908277775, 667.968889102], 'sento1.dat-50': [1086.80623343, 1086.91423061]}
    cplex_refs = {'pb6.dat-50': [568.790697, 668.477394], 'sento1.dat-50': [567.594448, 1086.914231]}
    references_path = c / 'or35-reference-intervals.json'
    reference_rows = json.loads(references_path.read_text())
    for name in names:
        if name in reference_rows:
            usable = [r for r in reference_rows[name] if r['status'] in {'Optimal', 'Time limit reached'}]
            native_refs[name] = [max(r['dual'] for r in usable if r['dual'] is not None), min(r['primal'] for r in usable if r['primal'] is not None)]
            independent = [r for r in usable if r['run'] == 'studies-sos1-3600']
            assert len(independent) == 1
            cplex_refs[name] = [independent[0]['dual'], independent[0]['primal']]
    assert set(native_refs) == set(cplex_refs) == set(names)
    spec = importlib.util.spec_from_file_location('cap84_eval_parser', c / 'evaluation-worktree/compare_runs.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    rows, file_hashes, flags = [], {}, []
    for plan in plans:
        for family, arm, subset, seed, jobs in plan['plan']:
            assert subset == 'high7' and jobs == 3
            run = f'lp-{family}-{arm}-s{seed}-300'
            folder = c / 'evaluation-worktree/results' / run
            assert {p.stem for p in folder.glob('*.log')} == set(names)
            params = json.loads((folder / 'params.json').read_text())
            assert params['solver'] == str(pin / 'highs-bilevel')
            assert params['git_commit'] == (pin / 'highs-bilevel.git-commit').read_text().strip()
            assert (params['time_limit'], params['jobs'], params['solver_threads']) == (300, 3, 1)
            assert params['solver_args'] == ['-r', 'lp-lp', '-t', '300', '-j', '1', '--seed', str(seed)]
            assert params['env_knobs'] == {**plan['common'], **plan['variants'][arm]}
            assert params['instance_dir'] == str(c / 'instances-high7')
            file_hashes[str(folder / 'params.json')] = sha(folder / 'params.json')
            for name in names:
                path = folder / (name + '.log')
                text = path.read_text()
                assert '\nSolving report\n' in text
                report = text.rsplit('\nSolving report\n', 1)[1]
                status = re.search(r'^  Status\s+(.+)$', report, re.M)[1].strip()
                assert status in {'Optimal', 'Time limit reached'}
                row = {'run': run, 'arm': arm, 'seed': seed, 'instance': name, 'status': status,
                       'seconds': number(report, 'Timing'), 'primal': number(report, 'Primal bound'),
                       'dual': number(report, 'Dual bound'), 'gap_pct': number(report, 'Gap'),
                       'nodes': int(number(report, 'Nodes')), 'exit_code': int(number(report, 'exit code:')),
                       'wall_seconds': number(report, 'wall time:'), 'load_start': number(report, 'load at start:'),
                       'load_end': number(report, 'load at end:'), 'log_sha256': sha(path)}
                assert row['exit_code'] == (0 if status == 'Optimal' else 3)
                assert 0 < row['seconds'] <= 300.1
                assert row['dual'] <= row['primal'] + 1e-8
                if status == 'Optimal':
                    assert (row['primal'] - row['dual']) / max(1., abs(row['primal'])) <= 1.0001e-4
                # Independent final-report extraction must agree with the evaluator.
                parsed = module.parse_log(str(path))
                assert parsed['status'] == status
                for own, theirs in [('seconds', 'time'), ('primal', 'primal'), ('dual', 'dual')]:
                    assert row[own] == parsed[theirs], (run, name, own)
                for label, refs in [('stored_native', native_refs), ('independent_cplex', cplex_refs)]:
                    low, high = refs[name]
                    tolerance = 1e-4 * max(1., abs(low), abs(high))
                    if row['primal'] < low - tolerance or row['dual'] > high + tolerance:
                        flags.append({'kind': label + '_reference', 'run': run, 'instance': name})
                native = fields(text, 'native-diagonal-policy-cuts')
                cap = fields(text, 'resource-price-cap')
                assert sum(int(r.get('added', 0)) for r in native) == (1 if arm == 'native-policy' else 0)
                assert sum(int(r.get('added', 0)) for r in cap) == (1 if arm in {'box', 'packing-upper'} else 0)
                if cap:
                    assert len(cap) == 1
                    assert int(cap[0]['lp_solves']) == (1 if arm == 'packing-upper' else 0)
                    assert cap[0]['source'] == ('packing-lp-prices' if arm == 'packing-upper' else 'box')
                    assert int(cap[0]['unbounded_before']) == int(cap[0]['finite_implied']) == 15
                row['native_diagnostics'], row['cap_diagnostics'] = native, cap
                file_hashes[str(path)] = row['log_sha256']
                rows.append(row)
    assert len(rows) == 84 and len({(r['arm'], r['seed'], r['instance']) for r in rows}) == 84
    checks = []
    for name in names:
        for a, b in itertools.combinations([r for r in rows if r['instance'] == name], 2):
            violations = []
            for first, second in [(a, b), (b, a)]:
                tolerance = 1e-4 * max(1., abs(first['primal']), abs(second['dual']))
                if first['primal'] < second['dual'] - tolerance:
                    violations.append(first['run'] + ' primal beats ' + second['run'] + ' dual')
            checks.append({'instance': name, 'left': a['run'], 'right': b['run'], 'flags': violations})
            flags.extend(violations)
    assert len(checks) == 462
    arms = ['control', 'native-policy', 'box', 'packing-upper']
    within, pooled = {}, {}
    for a, b in itertools.combinations(arms, 2):
        key = a + '__' + b
        for seed in range(3):
            left = {r['instance']: r for r in rows if r['arm'] == a and r['seed'] == seed}
            right = {r['instance']: r for r in rows if r['arm'] == b and r['seed'] == seed}
            within[key + f'__s{seed}'] = compare(left, right)
        left = {f"s{r['seed']}:{r['instance']}": r for r in rows if r['arm'] == a}
        right = {f"s{r['seed']}:{r['instance']}": r for r in rows if r['arm'] == b}
        pooled[key] = compare(left, right)
    # Retain and cross-check controller outcomes without using them as inputs.
    controller_rows = {}
    for folder in ['high7_resource_price_cap', 'high7_resource_price_cap_repeat']:
        data = json.loads((archive / folder / 'analysis.json').read_text())
        for run, details in data['runs'].items():
            for name, record in details['records'].items():
                controller_rows[(run, name)] = record
    assert len(controller_rows) == 84
    for row in rows:
        old = controller_rows[(row['run'], row['instance'])]
        assert old['status'] == row['status'] and old['time'] == row['seconds']
        assert old['primal'] == row['primal'] and old['dual'] == row['dual']
    result = {'integrity': {'completed_logs': 84, 'parameter_sets': 12, 'passed_preflights': len(pf),
              'reference_outcome_checks': 168, 'all_outcome_pair_checks': len(checks),
              'directional_bound_checks': 2 * len(checks), 'flags': flags,
              'pin_and_inputs_unchanged': True, 'independent_parser_agrees_with_evaluator': True,
              'independent_outcomes_agree_with_controller': True},
              'reference_policy': 'Relative tolerance 1e-4; native intervals are stored proof/feasible intervals, not independent exact optima. CPLEX intervals are independently obtained but weak/time-limited.',
              'stored_native_references': native_refs, 'independent_cplex_references': cplex_refs,
              'status_counts': {a: dict(Counter(r['status'] for r in rows if r['arm'] == a)) for a in arms},
              'within_seed_comparisons': within, 'pooled_paired_comparisons': pooled,
              'outcomes': rows, 'all_outcome_pair_checks': checks, 'source_file_sha256': file_hashes,
              'reference_json_sha256': sha(references_path), 'pin_manifest': manifest}
    out.mkdir(parents=True, exist_ok=True)
    (out / 'audit.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    (out / 'or35-reference-intervals.json').write_bytes(references_path.read_bytes())
    table = ['# All 84 CAP outcomes', '', 'Final main solver report times include preparation. No case or seed is omitted.', '',
             '| Arm | Seed | Instance | Status | Seconds | Primal | Dual | Gap (%) | Nodes |',
             '|---|---:|---|---|---:|---:|---:|---:|---:|']
    for r in rows:
        table.append(f"| {r['arm']} | {r['seed']} | {r['instance']} | {r['status']} | {r['seconds']:.2f} | {r['primal']:.12g} | {r['dual']:.12g} | {r['gap_pct']:.6g} | {r['nodes']} |")
    (out / 'all-outcomes.md').write_text('\n'.join(table) + '\n')
    metrics = ['# Paired CAP timing comparisons', '',
               'Ratios are candidate/base on the stated common solved set; below one is faster. Pooled rows treat each instance/seed pair as one observation. Seeds are repeated measurements of seven selected cases, not 21 independent instances. Gained/lost outcomes are omitted from common solved timing means and listed explicitly in audit.json.', '',
               '| Base | Candidate | Seed | Solved base/candidate | Common | Ratio shift 1 | Ratio shift 10 | Faster/slower | Gained/lost |',
               '|---|---|---|---:|---:|---:|---:|---:|---:|']
    for collection, pooled_rows in [(within, False), (pooled, True)]:
        for key, v in collection.items():
            parts = key.split('__')
            seed = 'pooled 0/1/2' if pooled_rows else parts[2]
            metrics.append(f"| {parts[0]} | {parts[1]} | {seed} | {v['base_solved']}/{v['candidate_solved']} | {v['common_count']} | {v['ratio_shift1']:.6f} | {v['ratio_shift10']:.6f} | {len(v['faster'])}/{len(v['slower'])} | {len(v['gained'])}/{len(v['lost'])} |")
    (out / 'paired-metrics.md').write_text('\n'.join(metrics) + '\n')
    print(json.dumps(result['integrity']))
    print(json.dumps(result['status_counts']))
    for key, value in pooled.items():
        print(key, 'ratios', value['ratio_shift1'], value['ratio_shift10'], 'common', value['common_count'],
              'gain/loss', value['gained'], value['lost'], 'faster/slower', len(value['faster']), len(value['slower']))
    assert not flags, flags


if __name__ == '__main__':
    main()
