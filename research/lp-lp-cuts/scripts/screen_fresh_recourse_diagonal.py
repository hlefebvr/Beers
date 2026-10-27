#!/usr/bin/env python3
"""Bounded fresh PRIVATE BUILD+SD point diagnostic:7*(1diagonal+3affine).

Source-independent old21/30 screens remain immutable. No native solves/builds;
--solve runs only the expressly authorized bounded numerical research LPs.
"""
import argparse
from collections import Counter
from fractions import Fraction as Q
import hashlib
import json
import math
import os
from pathlib import Path
import time
import warnings

import prototype_exchange_recourse_affine as affine
import screen_exchange_recourse_affine as old
import screen_exchange_recourse_policy as floors

PROFILE = 'DECLARED PRIVATE BUILD+SD PROFILE; NOT untouched facade equivalence'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def capture(folder):
    marker = json.loads((folder / 'COMPLETE.json').read_text())
    assert marker['complete'] and marker['valid_points'] == 7 and marker['refusals'] == 0
    assert marker['points_sha256'] == digest(folder / 'points.json')
    assert marker['metadata_sha256'] == digest(folder / 'capture-metadata.json')
    metadata = json.loads((folder / 'capture-metadata.json').read_text())
    points = json.loads((folder / 'points.json').read_text())
    assert len(points) == len({p['instance'] for p in points}) == 7
    assert marker['profile'] == metadata['profile'] == PROFILE
    assert metadata['full_driver_prepare'] is False and metadata['omp_blas_threads'] == 1
    assert metadata['total_native_capture_calls'] == 7 and metadata['tracked_highs_diff_from_pin'] == []
    pin = Path(metadata['pin'])
    assert all(digest(pin / name) == value for name, value in metadata['pin_manifest'].items())
    assert marker['pin_library_sha256'] == digest(pin / 'libhighs.so.1.15.1')
    for p in points:
        assert p['valid'] and p['profile'] == PROFILE and p['full_driver_prepare'] is False
        assert p['stage'] == 'private-native-kFirstRootLp-declared-build-SD' and p['exact_native_stage']
        assert p['threads'] == 1 and p['private_heuristics'] is False and p['native_status'] == 17
        assert p['capture_metadata']['library_sha256'] == marker['pin_library_sha256']
        assert p['capture_metadata']['profile'] == PROFILE
    return marker, metadata, points


def bind(raw, point):
    data, a, proof = old.bind_point(raw, point)
    # Native and lexical leader-row orders can differ; compare ROW+RHS pairs.
    pairs = lambda W, B: Counter((Q(cap), *map(Q, row)) for row, cap in zip(W, B))
    assert pairs(point['raw_leader_matrix'], point['raw_leader_capacities']) == pairs(data['W'], data['A'])
    proof['point_scope'] = PROFILE + '; private first native LP only, not main rootbound'
    return data, a, proof


def certify_diagonal(data, a, q, resource_multipliers):
    n, p, F, b, _, _ = affine.policy.canonical(data)
    q = list(map(Q, q)); assert len(q) == n and all(0 <= x <= 1 for x in q)
    assert all(sum(f * x for f, x in zip(row, q)) <= cap for row, cap in zip(F, b))
    # Actual binary64 coefficients are rounded DOWN, so c/p remains feasible.
    c = [Q(affine.down(pp * x)) for pp, x in zip(p, q)]
    lam = [max(Q(0), Q(x)) for x in resource_multipliers]
    assert len(lam) == len(F)
    upper = sum(cap * x for cap, x in zip(b, lam))
    upper += sum(max(Q(0), pp * aa - sum(row[j] * x for row, x in zip(F, lam)))
                 for j, (pp, aa) in enumerate(zip(p, a)))
    lower = sum(cc * aa for cc, aa in zip(c, a))
    assert upper >= lower
    certificate = {'q_effective': list(map(str, q)), 'actual_coefficients_exact': list(map(str, c)),
                   'exact_feasible_diagonal_demand': str(lower), 'exact_best_diagonal_upper': str(upper),
                   'exact_primal_dual_gap': str(upper - lower), 'resource_multipliers_clipped': list(map(str, lam))}
    row = affine.map_row(data, {'v_binary64_exact': list(map(str, c)), 'exact_beta': '0'})
    return certificate, row


def diagonal(data, a, point, seconds):
    started = time.monotonic(); record = {'lp_calls': 0}
    import numpy as np
    from scipy.optimize import linprog, OptimizeWarning
    _, p, F, b, _, _ = affine.policy.canonical(data)
    remaining = seconds - (time.monotonic() - started)
    if remaining <= 0:
        return {**record, 'reason': 'setup exhausted allowance', 'seconds': time.monotonic() - started}
    try:
        record['lp_calls'] = 1
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', OptimizeWarning)
            result = linprog([-float(pp * aa) for pp, aa in zip(p, a)], A_ub=np.array(F, dtype=float),
                             b_ub=np.array(b, dtype=float), bounds=(0, 1), method='highs-ds',
                             options={'threads': 1, 'time_limit': remaining, 'maxiter': 200000})
        record.update({'status': int(result.status), 'simplex_iterations': int(result.nit), 'message': result.message})
        if result.x is None or not np.all(np.isfinite(result.x)):
            record['reason'] = 'no finite diagonal primal guidance'; return record
        q = affine.policy.repair_q(data, result.x)
        lam = -np.asarray(result.ineqlin.marginals)
        if not np.all(np.isfinite(lam)):
            record['reason'] = 'no finite resource-dual guidance'; return record
        proof = {'q': list(map(str, q)), 'resource_multipliers': [str(Q(float(x))) for x in lam]}
        certificate, row = certify_diagonal(data, a, **proof)
        pseudo = {'v_binary64_exact': certificate['actual_coefficients_exact'], 'exact_beta': '0'}
        record.update({'proof': proof, 'certificate': certificate, 'original_row': row,
                       'evaluation': affine.evaluate(data, pseudo, row, point)})
    except Exception as error:
        record['error'] = repr(error)
    finally:
        record['seconds'] = time.monotonic() - started
    return record


def classify(affine_result, diagonal_result):
    if 'evaluation' not in affine_result or 'certificate' not in diagonal_result:
        return {'status': 'missing independently certified comparator'}
    demand = Q(affine_result['evaluation']['exact_original_published_required_profit_at_stored_point'])
    upper = Q(diagonal_result['certificate']['exact_best_diagonal_upper'])
    lower = Q(diagonal_result['certificate']['exact_feasible_diagonal_demand'])
    return {'exact_affine_published_demand_minus_diagonal_upper': str(demand - upper),
            'exact_affine_published_demand_minus_diagonal_feasible_lower': str(demand - lower),
            'certified_above_entire_diagonal_family_at_private_point': demand > upper,
            'certified_above_diagonal_by_1e_6': demand - upper > Q(1, 10**6)}


def replay(result):
    _, _, points = capture(Path(result['capture_folder']))
    census = json.loads(Path(result['census_path']).read_text())
    eligible = {r['instance']: r for r in census['records'] if r.get('proposed_lp_lp_preeligible')}
    assert digest(result['census_path']) == result['census_sha256'] and len(result['records']) == 7
    count = 0
    for point, record in zip(points, result['records']):
        assert record['saved_private_point'] == point
        if 'data' not in record:
            continue
        data, a, binding = bind(floors.load(eligible[point['instance']]), point)
        assert data == record['data'] and binding == record['binding']
        assert floors.receivers(data) == record['selected_receivers']
        d = record['diagonal']
        if 'certificate' in d:
            cert, row = certify_diagonal(data, a, **d['proof'])
            assert cert == d['certificate'] and row == d['original_row']
            pseudo = {'v_binary64_exact': cert['actual_coefficients_exact'], 'exact_beta': '0'}
            assert affine.evaluate(data, pseudo, row, point) == d['evaluation']; count += 1
        for attempt in record['affine_attempts']:
            r = attempt.get('result', {})
            if 'certificate' in r:
                assert affine.replay_result(data, attempt['source'], r, point)
                assert classify(r, d) == attempt['comparison']; count += 1
    return {'exact_results_replayed': count, 'cases': 7, 'lp_calls': 0}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--capture', type=Path, default=Path('research/lp-lp-cuts/results/private_native_first_current'))
    parser.add_argument('--census', type=Path, default=Path('research/lp-lp-cuts/results/conic_automatic_policy/native-census.json'))
    parser.add_argument('--output', type=Path, default=Path('research/lp-lp-cuts/results/fresh-recourse-diagonal-screen.json'))
    parser.add_argument('--solve', action='store_true'); parser.add_argument('--replay', type=Path)
    args = parser.parse_args()
    if args.replay:
        print(json.dumps(replay(json.loads(args.replay.read_text())))); return
    assert args.solve
    global_start = time.monotonic(); marker, metadata, points = capture(args.capture)
    census = json.loads(args.census.read_text())
    eligible = {r['instance']: r for r in census['records'] if r.get('proposed_lp_lp_preeligible')}
    assert {p['instance'] for p in points} == set(eligible) and len(eligible) == 7
    for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ[key] = '1'
    result = {'profile': PROFILE, 'capture_folder': str(args.capture), 'capture_complete': marker,
              'capture_metadata_sha256': digest(args.capture / 'capture-metadata.json'),
              'census_path': str(args.census), 'census_sha256': digest(args.census), 'source_sha256': digest(__file__),
              'max_lp_calls': 28, 'max_lp_calls_per_case': 4, 'seconds_per_case': 10, 'solver_threads': 1,
              'lp_calls': 0, 'records': [], 'scope': 'private first LP followerprofit; never main-root bound'}
    for ordinal, point in enumerate(points):
        started = global_start if ordinal == 0 else time.monotonic()
        record = {'instance': point['instance'], 'saved_private_point': point, 'affine_attempts': []}
        result['records'].append(record)
        try:
            data, a, binding = bind(floors.load(eligible[point['instance']]), point)
            selected = floors.receivers(data)
            record.update({'data': data, 'binding': binding, 'selected_receivers': selected})
            remaining = 10 - (time.monotonic() - started)
            record['diagonal'] = diagonal(data, a, point, min(1.5, remaining)) if remaining > 0 else {'reason': 'allowance before diagonal'}
            result['lp_calls'] += record['diagonal'].get('lp_calls', 0)
            for source in selected:
                remaining = 10 - (time.monotonic() - started)
                attempt = {'source': source}; record['affine_attempts'].append(attempt)
                if remaining <= 0:
                    attempt['reason'] = 'unattempted: per-case allowance'; continue
                attempt['result'] = affine.solve(data, source, a, point, min(2.5, remaining))
                result['lp_calls'] += attempt['result']['lp_calls']
                attempt['comparison'] = classify(attempt['result'], record['diagonal'])
            record['status'] = 'complete; all attempted/failed policies retained'
        except Exception as error:
            record.update({'status': 'input/profile/certificate refusal', 'error': repr(error)})
        record['seconds'] = time.monotonic() - started; record['over_ten_seconds'] = record['seconds'] > 10
        args.output.write_text(json.dumps(result, indent=2) + '\n')
        print(record['instance'], record['status'], f"{record['seconds']:.3f}s", flush=True)
    result['seconds'] = time.monotonic() - global_start
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'cases': len(result['records']), 'lp_calls': result['lp_calls'], 'seconds': result['seconds']}))


if __name__ == '__main__':
    main()
