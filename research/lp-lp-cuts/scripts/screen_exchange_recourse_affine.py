#!/usr/bin/env python3
"""Separate fixed thirty-LP OLD-point affine screen; no solve without --solve.

Prepare/replay/self-test use stdlib only. Run optimization only when scheduled
AFTER all native slack-clause CGLP timing. Stage labels are retained verbatim;
none of these ten old observations is called a current native root point.
"""
import argparse
from collections import Counter
import copy
from fractions import Fraction as Q
import hashlib
import json
import math
import os
from pathlib import Path
import time

import prototype_exchange_recourse_affine as affine
import screen_exchange_recourse_policy as floors


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bind_point(raw_data, point):
    """Exact original names/gates and resource coefficient+RHS pairing."""
    n = raw_data['n']; followers = point['follower_names']; partners = point['gate_partner_names']
    assert point['instance'] == raw_data['instance']
    assert len(followers) == len(partners) == n and len(set(followers + partners)) == 2 * n
    assert set(followers) == set(raw_data['follower_names'])
    permutation = [raw_data['follower_names'].index(name) for name in followers]
    assert partners == [raw_data['gate_partner_names'][j] for j in permutation]
    assert list(map(Q, point['raw_profits'])) == [Q(raw_data['p'][j]) for j in permutation]
    assert len(point['raw_resource_matrix']) == len(point['raw_resource_capacities']) == len(raw_data['F'])
    remaining = list(range(len(raw_data['F']))); order = []
    for row, cap in zip(point['raw_resource_matrix'], point['raw_resource_capacities']):
        assert len(row) == n
        matches = [s for s in remaining if Q(raw_data['B'][s]) == Q(cap) and
                   [Q(raw_data['F'][s][j]) for j in permutation] == list(map(Q, row))]
        assert matches, 'no original resource with these coefficients AND capacity'
        # Identical duplicate row+RHS pairs are interchangeable; record the
        # deterministic named-row match instead of using resource ordinal IDs.
        selected = min(matches, key=lambda s: raw_data['resource_names'][s])
        order.append(selected); remaining.remove(selected)
    assert not remaining
    data = copy.deepcopy(raw_data)
    data.update({'p': [raw_data['p'][j] for j in permutation],
                 'F': [[raw_data['F'][s][j] for j in permutation] for s in order],
                 'B': [raw_data['B'][s] for s in order],
                 'W': [[w[j] for j in permutation] for w in raw_data['W']],
                 'follower_names': followers, 'gate_partner_names': partners,
                 'resource_names': [raw_data['resource_names'][s] for s in order],
                 'original_to_saved_item_permutation': permutation,
                 'original_to_saved_resource_permutation': order})
    assert data['F'] == [[str(Q(v)) for v in row] for row in point['raw_resource_matrix']]
    assert data['B'] == [str(Q(v)) for v in point['raw_resource_capacities']]
    names = point['original_kkt_col_names']; values = point['original_kkt_point']
    assert len(names) == len(values) == point['original_kkt_columns'] and len(set(names)) == len(names)
    original = dict(zip(names, values)); numeric = point['point']
    assert set(followers + partners) <= set(original)
    assert len(point['leader_names']) == len(point['leader_point']) == n
    assert set(point['leader_names']) == set(partners)
    for name, value in zip(point['leader_names'], point['leader_point']):
        assert Q(value) == Q(original[name]) == Q(numeric[name])
    a = [1 - Q(original[name]) for name in partners]
    assert len(point['availability']) == len(point['follower']) == n
    for j, name in enumerate(followers):
        assert Q(point['follower'][j]) == Q(original[name]) == Q(numeric[name])
        # The saved a field is binary64 subtraction. Reconstruct EXACT a from
        # original x for objective guidance and original-space replay.
        assert float(a[j]) == float(point['availability'][j])
    assert all(math.isfinite(float(original[name])) for name in followers + partners)
    box_error = max([Q(0)] + [-v for v in a] + [v - 1 for v in a] +
                    [-Q(v) for v in point['follower']] + [Q(v) - 1 for v in point['follower']])
    assert box_error <= Q(1, 10**5), 'gross saved unit-box mismatch'
    y = list(map(Q, point['follower']))
    gate_error = max([Q(0)] + [yy - aa for yy, aa in zip(y, a)])
    resource_error = max([Q(0)] + [sum(Q(f) * yy for f, yy in zip(row, y)) - Q(cap)
                                    for row, cap in zip(data['F'], data['B'])])
    leader_error = max([Q(0)] + [sum(map(Q, row)) - Q(cap) - sum(Q(w) * aa for w, aa in zip(row, a))
                                  for row, cap in zip(data['W'], data['A'])])
    return data, a, {'exact_max_unit_box_error': str(box_error),
                     'exact_max_gate_error': str(gate_error),
                     'exact_max_resource_error': str(resource_error),
                     'exact_max_leader_error': str(leader_error),
                     'exact_original_availability': list(map(str, a)),
                     'point_scope': 'old saved observation; stage label is descriptive, not a current-root assertion'}


def inputs(points_path, census_path):
    points = json.loads(points_path.read_text()); census = json.loads(census_path.read_text())
    assert len(points) == 10 and len({p['instance'] for p in points}) == 5
    assert set(Counter(p['instance'] for p in points).values()) == {2}
    eligible = {r['instance']: r for r in census['records'] if r.get('proposed_lp_lp_preeligible')}
    assert all(p['instance'] in eligible for p in points)
    return points, eligible


def replay(result):
    assert digest(result['points_path']) == result['points_sha256']
    assert digest(result['census_path']) == result['census_sha256']
    assert digest(result['uniform_reference_path']) == result['uniform_reference_sha256']
    points, eligible = inputs(Path(result['points_path']), Path(result['census_path']))
    assert len(result['records']) == len(points) == 10
    checked = 0; raw_cache = {}
    old = json.loads(Path(result['uniform_reference_path']).read_text())
    for point, record in zip(points, result['records']):
        assert record['saved_point'] == point
        if 'data' not in record:
            continue
        name = point['instance']
        if name not in raw_cache:
            raw_cache[name] = floors.load(eligible[name])
        data, _, binding = bind_point(raw_cache[name], point)
        assert data == record['data'] and binding == record['binding']
        assert floors.reference(eligible[name], old) == record['uniform_reference']
        assert floors.receivers(data) == record['selected_receivers']
        for attempt in record['attempts']:
            r = attempt.get('result', {})
            if 'certificate' not in r:
                continue
            assert affine.replay_result(data, attempt['source'], r, point)
            ref_upper = Q(record['uniform_reference']['conservative_print_interval'][1])
            assert r['published_demand_above_logged_uniform_interval'] == (
                Q(r['evaluation']['exact_original_published_required_profit_at_stored_point']) > ref_upper)
            checked += 1
    return {'records': len(points), 'exact_affine_cuts_replayed': checked,
            'original_input_names_gates_resource_rhs_revalidated': True, 'lp_calls': 0}


def self_test():
    # Binding instrument uses reversed follower/gate order and nonparallel
    # resource rows with capacities; swapping only RHS must be refused.
    raw = {'instance': 'analytic-binding', 'n': 2, 'p': ['3', '1'],
           'F': [['1', '1'], ['1', '2']], 'B': ['1', '9/5'],
           'W': [['5', '1'], ['1', '1']], 'A': ['4', '6/5'],
           'follower_names': ['yH', 'yL'], 'gate_partner_names': ['xL', 'xH'],
           'resource_names': ['resource1', 'resource2']}
    point = {'instance': raw['instance'], 'stage': 'synthetic', 'exact_native_stage': False,
             'follower_names': ['yL', 'yH'], 'gate_partner_names': ['xH', 'xL'],
             'raw_profits': ['1', '3'], 'raw_resource_matrix': [['2', '1'], ['1', '1']],
             'raw_resource_capacities': ['9/5', '1'],
             'original_kkt_columns': 4, 'original_kkt_col_names': ['xL', 'xH', 'yH', 'yL'],
             'original_kkt_point': [.8, 0, .2, .8], 'point': {'xL': .8, 'xH': 0, 'yH': .2, 'yL': .8},
             'leader_names': ['xL', 'xH'], 'leader_point': [.8, 0],
             'availability': [1., float(1 - Q(.8))], 'follower': [.8, .2]}
    data, _, _ = bind_point(raw, point)
    assert data['original_to_saved_item_permutation'] == [1, 0]
    assert data['original_to_saved_resource_permutation'] == [1, 0]
    rejected = []
    for label, mutate in (
            ('capacity-only swap', lambda p: p.update(raw_resource_capacities=['1', '9/5'])),
            ('gate partner swap', lambda p: p.update(gate_partner_names=['xL', 'xH'])),
            ('profit order mismatch', lambda p: p.update(raw_profits=['3', '1'])),
            ('availability mismatch', lambda p: p.update(availability=[.5, .5])),
            ('original point mutation', lambda p: p['point'].update(xL=.7))):
        altered = copy.deepcopy(point); mutate(altered)
        try:
            bind_point(raw, altered)
        except AssertionError:
            rejected.append(label)
        else:
            raise AssertionError('binding mutation accepted: ' + label)
    return {'lp_calls': 0, 'binding_mutations_rejected': rejected,
            'pure_affine_tests': affine.self_test(), 'passed': True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--points', type=Path, default=Path('research/lp-lp-cuts/results/or15_root_price_points/points.json'))
    parser.add_argument('--census', type=Path, default=Path('research/lp-lp-cuts/results/conic_automatic_policy/native-census.json'))
    parser.add_argument('--uniform-reference', type=Path, default=Path('research/lp-lp-cuts/results/high7_global_menu/analysis.json'))
    parser.add_argument('--output', type=Path); parser.add_argument('--solve', action='store_true')
    parser.add_argument('--prepare-only', action='store_true'); parser.add_argument('--self-test', action='store_true')
    parser.add_argument('--replay', type=Path); args = parser.parse_args()
    if args.self_test:
        result = self_test()
    elif args.replay:
        print(json.dumps(replay(json.loads(args.replay.read_text())))); return
    else:
        assert args.output and (args.prepare_only != args.solve)
        global_start = time.monotonic(); points, eligible = inputs(args.points, args.census)
        result = {'plan': 'exchange_recourse_affine_plan.md', 'point_scope': 'old saved observations only',
                  'points_path': str(args.points), 'points_sha256': digest(args.points),
                  'census_path': str(args.census), 'census_sha256': digest(args.census),
                  'uniform_reference_path': str(args.uniform_reference),
                  'uniform_reference_sha256': digest(args.uniform_reference),
                  'source_sha256': digest(__file__), 'math_source_sha256': digest(affine.__file__),
                  'policy_dependency_sha256': digest(affine.policy.__file__),
                  'floor_screen_dependency_sha256': digest(floors.__file__),
                  'solver_threads': 1, 'max_lp_calls': 30, 'max_lp_calls_per_point': 3,
                  'seconds_per_point': 10, 'lp_calls': 0, 'records': []}
        raw_cache = {}; references = {}; receiver_names = {}
        old = None if args.prepare_only else json.loads(args.uniform_reference.read_text())
        for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
            os.environ[key] = '1'
        for ordinal, point in enumerate(points):
            start = global_start if ordinal == 0 else time.monotonic()
            record = {'ordinal': ordinal, 'instance': point['instance'], 'stage': point['stage'],
                      'exact_native_stage_in_old_dump': point['exact_native_stage'],
                      'saved_point': point, 'attempts': []}; result['records'].append(record)
            if args.prepare_only:
                record['status'] = 'queued; no MPS/AUX parse and no optimization'; continue
            try:
                name = point['instance']
                if name not in raw_cache:
                    raw_cache[name] = floors.load(eligible[name])
                data, a_bar, binding = bind_point(raw_cache[name], point)
                selected = floors.receivers(data)
                if name not in references:
                    references[name] = floors.reference(eligible[name], old)
                    receiver_names[name] = [s['follower_name'] for s in selected]
                assert [s['follower_name'] for s in selected] == receiver_names[name]
                record.update({'data': data, 'binding': binding, 'selected_receivers': selected})
                record['uniform_reference'] = references[name]
                for source in selected:
                    remaining = 10 - (time.monotonic() - start)
                    attempt = {'source': source}; record['attempts'].append(attempt)
                    if remaining <= 0:
                        attempt['status'] = 'unattempted: per-point allowance'; continue
                    try:
                        attempt['result'] = affine.solve(data, source, a_bar, point, min(3., remaining))
                        result['lp_calls'] += attempt['result']['lp_calls']
                        if 'evaluation' in attempt['result']:
                            attempt['result']['published_demand_above_logged_uniform_interval'] = (
                                Q(attempt['result']['evaluation']['exact_original_published_required_profit_at_stored_point']) >
                                Q(record['uniform_reference']['conservative_print_interval'][1]))
                    except Exception as error:
                        attempt['error'] = repr(error)
                evaluations = [a['result']['evaluation'] for a in record['attempts'] if 'evaluation' in a.get('result', {})]
                record['certified_cuts'] = len(evaluations)
                record['separating_cuts'] = sum(e['separated_by_more_than_1e_6'] for e in evaluations)
                record['status'] = 'complete; every selected/failed/unattempted policy retained'
            except Exception as error:
                record.update({'status': 'input/binding/prototype refusal', 'error': repr(error)})
            record['seconds'] = time.monotonic() - start; record['over_ten_seconds'] = record['seconds'] > 10
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(json.dumps(result, indent=2) + '\n')
        result['seconds'] = time.monotonic() - global_start
    encoded = json.dumps(result, indent=2) + '\n'
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True); args.output.write_text(encoded)
    else:
        print(encoded, end='')


if __name__ == '__main__':
    main()
