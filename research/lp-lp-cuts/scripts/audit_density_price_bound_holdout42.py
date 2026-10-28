#!/usr/bin/env python3
"""Read-only independent raw-report/certificate audit of the density42 seed holdout."""
import argparse
from collections import Counter
from fractions import Fraction as Q
import importlib.util
import itertools
import json
import math
from pathlib import Path
import re

from audit_resource_price_cap84 import compare, fields, number, sha


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--campaign', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    c, out = args.campaign, args.output
    prefix = 'high7-density-price-bound-holdout'
    assert (c / (prefix + '-controller-complete.txt')).read_text().strip() == 'complete'
    plan = json.loads((c / (prefix + '-plan.json')).read_text())
    pin = Path(plan['pin'])
    manifest = json.loads((pin / 'manifest.json').read_text())
    assert all(sha(pin / name) == digest for name, digest in manifest.items())
    input_manifest = json.loads((c / 'high7-menu-input-manifests.json').read_text())['high7']
    assert all(sha(c / 'instances-high7' / name) == digest for name, digest in input_manifest.items())
    names = sorted(p.stem for p in (c / 'instances-high7').glob('*.aux'))
    assert len(names) == 7
    pf = json.loads((c / (prefix + '-preflight/summary.json')).read_text())
    assert len(pf) == 36 and all(r['passed'] for r in pf)
    repo = Path(__file__).resolve().parents[3]
    results = repo / 'research/lp-lp-cuts/results'
    cap_audit = json.loads((results / 'high7_resource_price_cap_audit/audit.json').read_text())
    native_refs, cplex_refs = cap_audit['stored_native_references'], cap_audit['independent_cplex_references']
    canonical = {r['instance']: r['data'] for r in json.loads((results / 'fresh-recourse-diagonal-screen.json').read_text())['records']}
    mechanism = json.loads((c / 'density-price-bound-mechanism/summary.json').read_text())
    assert mechanism['rows'] == len(mechanism['proofs']) == 105 and mechanism['all_exact_native_certificates_pass']
    by_mapping = {(r['instance'], r['row']['follower_row']): r for r in mechanism['proofs']}
    spec = importlib.util.spec_from_file_location('density_eval_parser', c / 'evaluation-worktree/compare_runs.py')
    evaluation = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(evaluation)
    rows, hashes, certificates, flags = [], {}, [], []
    for family, arm, subset, seed, jobs in plan['plan']:
        assert subset == 'high7' and jobs == 3 and arm in {'control', 'density'}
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
        hashes[str(folder / 'params.json')] = sha(folder / 'params.json')
        for name in names:
            path = folder / (name + '.log')
            text = path.read_text()
            assert '\nSolving report\n' in text
            report = text.rsplit('\nSolving report\n', 1)[1]
            status = re.search(r'^  Status\s+(.+)$', report, re.M)[1].strip()
            assert status in {'Optimal', 'Time limit reached'}
            assert re.search(r'^wall time:\s*[0-9.]+s\s*$', report, re.M)
            row = {'run': run, 'arm': arm, 'seed': seed, 'instance': name, 'status': status,
                   'seconds': number(report, 'Timing'), 'primal': number(report, 'Primal bound'),
                   'dual': number(report, 'Dual bound'), 'gap_pct': number(report, 'Gap'),
                   'nodes': int(number(report, 'Nodes')), 'lp_iterations': int(number(report, 'LP iterations')),
                   'synthetic_ticks': int(number(report, 'Synthetic ticks')),
                   'pd_integral': number(report, 'P-D integral'), 'preparation_seconds': number(report, 'Preparation'),
                   'branch_bound_seconds': number(report, 'Branch & bound'),
                   'exit_code': int(number(report, 'exit code:')), 'wall_seconds': number(report, 'wall time:'),
                   'load_start': number(report, 'load at start:'), 'load_end': number(report, 'load at end:'),
                   'log_sha256': sha(path)}
            assert row['exit_code'] == (0 if status == 'Optimal' else 3)
            assert 0 < row['seconds'] <= 300.1 and row['dual'] <= row['primal']
            if status == 'Optimal':
                assert (row['primal'] - row['dual']) / max(1., abs(row['primal'])) <= 1.0001e-4
            parsed = evaluation.parse_log(str(path))
            assert parsed['status'] == status
            for own, theirs in [('seconds', 'time'), ('primal', 'primal'), ('dual', 'dual')]:
                assert row[own] == parsed[theirs]
            for label, refs in [('stored_native', native_refs), ('independent_cplex', cplex_refs)]:
                lo, hi = refs[name]
                tol = 1e-4 * max(1., abs(lo), abs(hi))
                if row['primal'] < lo - tol or row['dual'] > hi + tol:
                    flags.append({'kind': label + '_reference', 'run': run, 'instance': name})
            summaries = fields(text, 'density-resource-price-bound')
            caps = fields(text, 'density-resource-price-bound-row')
            assert len(summaries) == (1 if arm == 'density' else 0)
            assert len(caps) == (15 if arm == 'density' else 0)
            if summaries:
                for key, expected in [('matched', 1), ('added', 15), ('finite_caps', 15), ('unbounded_before', 15), ('lp_solves', 0)]:
                    assert int(summaries[0][key]) == expected
            resources = set()
            for cap in caps:
                proof = by_mapping[(name, cap['follower_row'])]
                resource = proof['resource']
                resources.add(resource)
                for key in ['follower_row', 'resource_row', 'column']:
                    assert cap[key] == proof['row'][key]
                d = canonical[name]
                j = d['resource_names'].index(resource)
                M, upper, rhs = Q(float(cap['cap'])), Q(float(cap['high_load_upper'])), Q(cap['rhs'])
                assert M == Q(float(proof['row']['cap'])) and rhs == Q(d['B'][j])
                exact_high = sum(Q(f) for p, f in zip(d['p'], d['F'][j]) if Q(p) > M * Q(f))
                assert M >= 0 and 0 <= exact_high <= upper < rhs
                certificates.append({'run': run, 'instance': name, 'resource': resource, 'cap': str(M),
                                     'exact_high_capacity': str(exact_high), 'reported_high_upper': str(upper),
                                     'rhs': str(rhs), 'valid': True})
            if caps:
                assert resources == set(canonical[name]['resource_names'])
            row['density_rows'], row['density_diagnostics'] = len(caps), summaries
            row['first_main_root_relaxation'] = number(text.split('\nRoot\n', 1)[1], 'Relaxation')
            hashes[str(path)] = row['log_sha256']
            rows.append(row)
    assert len(rows) == 42 and len({(r['arm'], r['seed'], r['instance']) for r in rows}) == 42
    assert len(certificates) == 315
    pair_checks = []
    for name in names:
        for a, b in itertools.combinations([r for r in rows if r['instance'] == name], 2):
            violations = []
            for first, second in [(a, b), (b, a)]:
                tol = 1e-4 * max(1., abs(first['primal']), abs(second['dual']))
                if first['primal'] < second['dual'] - tol:
                    violations.append(first['run'] + ' primal beats ' + second['run'] + ' dual')
            pair_checks.append({'instance': name, 'left': a['run'], 'right': b['run'], 'flags': violations})
            flags.extend(violations)
    assert len(pair_checks) == 105
    groups = {'all7': names, 'OR5': [n for n in names if n.startswith('OR')], 'pb6_sento1_controls2': [n for n in names if not n.startswith('OR')]}
    assert len(groups['OR5']) == 5 and len(groups['pb6_sento1_controls2']) == 2
    comparisons = {}
    for group, members in groups.items():
        for seed in [3, 4, 5, None]:
            runs = {}
            for arm in ['control', 'density']:
                runs[arm] = {(f"s{r['seed']}:{r['instance']}" if seed is None else r['instance']): r
                             for r in rows if r['arm'] == arm and r['instance'] in members and (seed is None or r['seed'] == seed)}
            comparisons[group + ('__pooled' if seed is None else f'__s{seed}')] = compare(runs['control'], runs['density'])
    per_instance = {}
    for name in names:
        baseline = {f"s{r['seed']}": r for r in rows if r['instance'] == name and r['arm'] == 'control'}
        candidate = {f"s{r['seed']}": r for r in rows if r['instance'] == name and r['arm'] == 'density'}
        metric = compare(baseline, candidate)
        metric['all_three_observed_ratios'] = [candidate[f's{s}']['seconds'] / baseline[f's{s}']['seconds'] for s in range(3, 6)]
        metric['observed_ratio_note'] = 'Uses measured timeout limit where present; censored time is not a solved runtime. Common-solved metrics exclude that observation.'
        metric['nodes_ratios'] = [candidate[f's{s}']['nodes'] / baseline[f's{s}']['nodes'] for s in range(3, 6)]
        metric['lp_iteration_ratios'] = [candidate[f's{s}']['lp_iterations'] / baseline[f's{s}']['lp_iterations'] for s in range(3, 6)]
        metric['ticks_ratios'] = [candidate[f's{s}']['synthetic_ticks'] / baseline[f's{s}']['synthetic_ticks'] for s in range(3, 6)]
        per_instance[name] = metric
    controller = json.loads((results / 'high7_density_price_bound_holdout/analysis.json').read_text())
    for row in rows:
        old = controller['runs'][row['run']]['records'][row['instance']]
        assert old['status'] == row['status'] and old['time'] == row['seconds']
        assert old['primal'] == row['primal'] and old['dual'] == row['dual']
    result = {'integrity': {'completed_logs': 42, 'parameter_sets': 6, 'passed_preflights': 36, 'reference_checks': 84,
              'cross_outcome_pair_checks': 105, 'directional_bound_checks': 210, 'native_caps_recertified_in_timing_logs': 315,
              'pin_inputs_unchanged': True, 'independent_parser_agrees_with_evaluator_and_controller': True, 'flags': flags},
              'status_counts': {a: dict(Counter(r['status'] for r in rows if r['arm'] == a)) for a in ['control', 'density']},
              'comparisons': comparisons, 'per_instance': per_instance, 'outcomes': rows, 'pair_checks': pair_checks,
              'native_certificate_checks': certificates, 'file_sha256': hashes,
              'stored_native_references': native_refs, 'independent_cplex_references': cplex_refs,
              'reference_caution': 'Stored native tolerance intervals are not independent exact optima; independent CPLEX intervals are time limited and weak. Relative bound-check tolerance 1e-4.',
              'load_summary': {a: {'start_min': min(r['load_start'] for r in rows if r['arm'] == a),
                'start_max': max(r['load_start'] for r in rows if r['arm'] == a),
                'end_min': min(r['load_end'] for r in rows if r['arm'] == a),
                'end_max': max(r['load_end'] for r in rows if r['arm'] == a)} for a in ['control','density']}}
    out.mkdir(exist_ok=True, parents=True)
    (out / 'audit.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    table = ['# All 42 density outcomes', '', 'Final solver clocks include preparation; every planned case/arm/seed is retained.', '',
             '| Arm | Seed | Instance | Status | Seconds | Primal | Dual | Gap (%) | Nodes | LP iterations | Ticks | Load start/end |',
             '|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    for r in rows:
        table.append(f"| {r['arm']} | {r['seed']} | {r['instance']} | {r['status']} | {r['seconds']:.2f} | {r['primal']:.12g} | {r['dual']:.12g} | {r['gap_pct']:.6g} | {r['nodes']} | {r['lp_iterations']} | {r['synthetic_ticks']} | {r['load_start']:.2f}/{r['load_end']:.2f} |")
    (out / 'all-outcomes.md').write_text('\n'.join(table) + '\n')
    metrics = ['# Paired density timing metrics', '', 'Ratios are density/control on the stated common solved set. Pooled observations repeat seven cases across three seeds; they are not independent new instances.', '',
               '| Group/seed | Solved control/density | Common | Shift 1 ratio | Shift 10 ratio | Faster/slower | Gained/lost |',
               '|---|---:|---:|---:|---:|---:|---:|']
    for name, v in comparisons.items():
        metrics.append(f"| {name} | {v['base_solved']}/{v['candidate_solved']} | {v['common_count']} | {v['ratio_shift1']:.6f} | {v['ratio_shift10']:.6f} | {len(v['faster'])}/{len(v['slower'])} | {len(v['gained'])}/{len(v['lost'])} |")
    metrics += ['', '| Instance | Observed ratios s3/s4/s5 | Common solved seeds | Shift 1 ratio | Shift 10 ratio |', '|---|---:|---:|---:|---:|']
    for name, v in per_instance.items():
        ratios = '/'.join(f'{r:.6f}' for r in v['all_three_observed_ratios'])
        ratio1 = '—' if v['ratio_shift1'] is None else f"{v['ratio_shift1']:.6f}"
        ratio10 = '—' if v['ratio_shift10'] is None else f"{v['ratio_shift10']:.6f}"
        metrics.append(f"| {name} | {ratios} | {v['common_count']} | {ratio1} | {ratio10} |")
    metrics += ['', 'Any time-limited control is censored at 300 seconds; common-solved metrics exclude those observations.']
    (out / 'paired-metrics.md').write_text('\n'.join(metrics) + '\n')
    print(json.dumps(result['integrity']))
    print(json.dumps(result['status_counts']))
    for name, v in comparisons.items():
        print(name, v['ratio_shift1'], v['ratio_shift10'], 'common', v['common_count'], 'faster/slower',len(v['faster']),len(v['slower']), 'gain/lost', v['gained'], v['lost'])
    assert not flags, flags


if __name__ == '__main__':
    main()
