#!/usr/bin/env python3
"""Independent Fraction replay of saved recourse screens. No optimization.

Uses only the existing MPS/AUX lexer and structural admission audit; does not
import either recourse producer, its certificate repair, or its row mapper.
"""
import argparse
from collections import Counter
from fractions import Fraction as Q
import hashlib
import json
import math
from pathlib import Path

from verify_critical_price_exact import read_aux, read_mps
from verify_conic_native_census import exact_structure


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def down(x):
    value = float(x)
    assert math.isfinite(value)
    if Q(value) > x:
        value = math.nextafter(value, -math.inf)
    return value


def raw_match(data, census):
    exact_structure(census)
    paths = list(map(Path, census['inputs']))
    aux = next(p for p in paths if p.suffix == '.aux')
    mps = next(p for p in paths if p != aux)
    profits, follower_rows, _ = read_aux(aux)
    rows, matrix, _, rhs, _, _, _ = read_mps(mps)
    names = data['follower_names']; partners = data['gate_partner_names']
    assert set(names) == set(profits) and len(set(names + partners)) == 2 * len(names)
    assert list(map(Q, data['p'])) == [profits[y] for y in names]
    def row(name):
        sign = 1 if rows[name] == 'L' else -1
        return {j: sign * v for j, v in matrix[name].items()}, sign * rhs.get(name, 0)
    gates = {}; resources = set()
    for name in follower_rows:
        values, cap = row(name)
        xs = set(values) - set(names)
        if xs:
            y = next(j for j in values if j in names)
            gates[y] = next(iter(xs))
        else:
            resources.add(name)
    assert partners == [gates[y] for y in names]
    assert set(data['resource_names']) == resources
    for name, f, b in zip(data['resource_names'], data['F'], data['B']):
        values, cap = row(name)
        assert list(map(Q, f)) == [values.get(y, 0) for y in names] and Q(b) == cap
    budgets = set(rows) - follower_rows - {r for r in rows if rows[r] == 'N'}
    assert set(data['budget_names']) == budgets
    for name, w, b in zip(data['budget_names'], data['W'], data['A']):
        values, cap = row(name)
        assert list(map(Q, w)) == [values.get(x, 0) for x in partners] and Q(b) == cap


def branches(data, source, proof):
    n = data['n']; p = list(map(Q, data['p'])); q = list(map(Q, proof['q']))
    F = [list(map(Q, f)) for f in data['F']]; b = list(map(Q, data['B']))
    i = source['receiver']
    assert source['donors'] == source['alpha'] == [] and source['follower_name'] == data['follower_names'][i]
    assert len(q) == n and q[i] == 0 and all(0 <= x <= 1 for x in q)
    assert all(sum(f * x for f, x in zip(row, q)) <= cap for row, cap in zip(F, b))
    # Derive directly from the donor-free completed policy: fill item i after
    # all other fixed proportional responses q_j*a_j. Include every resource.
    h = [pp * x for pp, x in zip(p, q)]; h[i] = p[i]
    result = [(Q(0), h)]
    for row, cap in zip(F, b):
        if row[i] > 0:
            rate = p[i] / row[i]
            result.append((rate * cap, [(pp - rate * f) * x for pp, f, x in zip(p, row, q)]))
    return result


def bound(data, source, proof, affine):
    terms = branches(data, source, proof)
    W = [list(map(Q, w)) for w in data['W']]
    c = [sum(w) - Q(cap) for w, cap in zip(W, data['A'])]
    n = data['n']; v = list(map(Q, proof['v'])) if affine else [Q(0)] * n
    p = list(map(Q, data['p']))
    assert len(v) == n and all(0 <= x <= pp and Q(float(x)) == x for x, pp in zip(v, p))
    assert len(terms) == len(proof['multipliers'])
    bounds = []; residuals = []
    for (constant, h), multipliers in zip(terms, proof['multipliers']):
        lam = [max(Q(0), Q(x)) for x in multipliers['lambda']]
        assert len(lam) == len(W)
        residual = [h[j] - v[j] - sum(w[j] * x for w, x in zip(W, lam)) for j in range(n)]
        bounds.append(constant + sum(cc * x for cc, x in zip(c, lam)) + sum(min(Q(0), x) for x in residual))
        residuals.append(residual)
    return min(bounds), bounds, residuals


def audit(affine_path, floor_path, census_path):
    affine = json.loads(affine_path.read_text()); floors = json.loads(floor_path.read_text())
    census = {r['instance']: r for r in json.loads(census_path.read_text())['records'] if r.get('proposed_lp_lp_preeligible')}
    for field in ('points', 'census', 'uniform_reference'):
        assert sha(affine[field + '_path']) == affine[field + '_sha256']
    points = json.loads(Path(affine['points_path']).read_text())
    assert len(points) == len(affine['records']) == 10
    assert len(floors['records']) == len(census) == 7
    output = {'lp_calls': 0, 'affine_input_sha256': sha(affine_path), 'floor_input_sha256': sha(floor_path),
              'checker_sha256': sha(__file__), 'affine_rows': [], 'constant_floors': [], 'count': {}}
    raw_seen = set()
    for point, record in zip(points, affine['records']):
        assert point == record['saved_point']
        data = record['data']; key = (record['instance'], tuple(data['follower_names']), tuple(data['resource_names']))
        if key not in raw_seen:
            raw_match(data, census[record['instance']]); raw_seen.add(key)
        names = data['follower_names']; partners = data['gate_partner_names']; p = list(map(Q, data['p']))
        original = dict(zip(point['original_kkt_col_names'], point['original_kkt_point']))
        assert len(original) == point['original_kkt_columns']
        assert all(Q(original[k]) == Q(point['point'][k]) for k in names + partners)
        assert point['follower_names'] == names and point['gate_partner_names'] == partners
        assert list(map(Q, point['raw_profits'])) == p
        assert [list(map(Q, f)) for f in point['raw_resource_matrix']] == [list(map(Q, f)) for f in data['F']]
        assert list(map(Q, point['raw_resource_capacities'])) == list(map(Q, data['B']))
        availability = [1 - Q(original[x]) for x in partners]
        assert [float(x) for x in availability] == point['availability']
        profit = sum(pp * Q(original[y]) for pp, y in zip(p, names))
        ref_upper = Q(record['uniform_reference']['conservative_print_interval'][1])
        for attempt in record['attempts']:
            result = attempt['result']; cert = result['certificate']; row = result['original_row']; ev = result['evaluation']
            beta, bounds, residuals = bound(data, attempt['source'], result['proof'], True)
            v = list(map(Q, result['proof']['v']))
            assert Q(cert['exact_beta']) == beta and cert['binary_beta_down'] == down(beta)
            assert list(map(Q, cert['v_binary64_exact'])) == v and cert['q_effective'] == result['proof']['q']
            assert list(map(Q, cert['branch_lower_bounds'])) == bounds and cert['terms'] == len(bounds)
            assert [list(map(Q, r)) for r in cert['branch_box_residuals']] == residuals
            original_coefs = dict(zip(partners, v)); original_coefs.update(zip(names, p))
            threshold = Q(math.nextafter(1e-9, math.inf)); lower = beta + sum(v)
            retained = {}; omitted = {}
            for name, value in original_coefs.items():
                if 0 < value <= threshold:
                    omitted[name] = str(value); lower -= value
                elif value:
                    assert Q(float(value)) == value
                    retained[name] = float(value)
            assert retained == row['coefficients'] and omitted == row['omitted_positive_coefficients']
            assert Q(row['exact_compensated_lower']) == lower and Q(row['exact_uncompensated_lower']) == beta + sum(v)
            assert Q(row['omission_threshold_exact']) == threshold and row['lower'] == down(lower)
            required = beta + sum(x * aa for x, aa in zip(v, availability))
            violation = Q(row['lower']) - sum(Q(c) * Q(original[k]) for k, c in retained.items())
            published_required = profit + violation
            norm = sum(abs(Q(c)) for c in retained.values())
            for k, value in [('exact_stored_follower_profit', profit), ('exact_required_profit', required),
                             ('exact_availability_violation', required - profit), ('exact_original_published_violation', violation),
                             ('exact_original_published_required_profit_at_stored_point', published_required),
                             ('exact_original_published_l1_norm', norm), ('exact_original_published_normalized_violation', violation / norm)]:
                assert Q(ev[k]) == value
            assert ev['separated_by_more_than_1e_6'] == (violation > Q(1, 10**6))
            assert result['published_demand_above_logged_uniform_interval'] == (published_required > ref_upper)
            # Independent global implication by one old feasible diagonal policy.
            weights = [Q(retained.get(x, 0)) for x in partners]
            diagonal = [w / pp for w, pp in zip(weights, p)]
            factor = max([Q(1)] + [sum(Q(f) * q for f, q in zip(frow, diagonal)) / Q(cap) for frow, cap in zip(data['F'], data['B'])])
            diagonal = [q / factor for q in diagonal]
            assert all(0 <= q <= 1 for q in diagonal)
            assert all(sum(Q(f) * q for f, q in zip(frow, diagonal)) <= Q(cap) for frow, cap in zip(data['F'], data['B']))
            beta_effective = Q(row['lower']) - sum(weights)
            max_affine_minus_diagonal = beta_effective + (1 - 1 / factor) * sum(weights)
            diag_here = sum(pp * q * aa for pp, q, aa in zip(p, diagonal, availability))
            output['affine_rows'].append({'instance': record['instance'], 'stage': point['stage'],
                'old_exact_native_stage': point['exact_native_stage'], 'receiver': attempt['source']['follower_name'],
                'profit': float(profit), 'certified_published_demand': float(published_required), 'uniform_interval_upper': float(ref_upper),
                'above_inherited_uniform_interval': published_required > ref_upper, 'violation': float(violation),
                'beta_exact': str(beta), 'diagonal_repair_factor': str(factor),
                'max_affine_minus_comparator_diagonal_exact': str(max_affine_minus_diagonal),
                'one_diagonal_globally_implies_published_row': max_affine_minus_diagonal <= 0,
                'affine_minus_comparator_at_point': float(published_required - diag_here), 'status': result['status']})
    for record in floors['records']:
        raw_match(record['data'], census[record['instance']])
        certified = []
        for attempt in record['attempts']:
            result = attempt['result']; cert = result['certificate']
            lower, bounds, _ = bound(record['data'], attempt['source'], result['proof'], False)
            lower = max(Q(0), lower)
            assert Q(cert['exact_lower']) == lower and cert['binary_lower'] == down(lower)
            assert list(map(Q, cert['branch_bounds'])) == bounds
            certified.append(lower)
        best = max(certified); assert Q(record['best_certified_lower']) == best
        upper = Q(record['reference']['conservative_print_interval'][1])
        assert record['above_logged_uniform_interval'] == (best > upper)
        output['constant_floors'].append({'instance': record['instance'], 'best_exact_floor': str(best),
            'floor': float(best), 'uniform_interval_upper': float(upper), 'above_inherited_uniform_interval': best > upper})
    assert affine['lp_calls'] == sum(a['result']['lp_calls'] for r in affine['records'] for a in r['attempts']) == 30
    assert floors['lp_calls'] == sum(a['result']['lp_calls'] for r in floors['records'] for a in r['attempts']) == 21
    output['count'] = {'affine_exact_rows': len(output['affine_rows']), 'constant_exact_policies': 21,
        'affine_above_inherited_uniform_interval': sum(r['above_inherited_uniform_interval'] for r in output['affine_rows']),
        'affine_one_diagonal_globally_implies': sum(r['one_diagonal_globally_implies_published_row'] for r in output['affine_rows']),
        'affine_separates_old_point': sum(r['violation'] > 1e-6 for r in output['affine_rows']),
        'constant_above_inherited_uniform_interval': sum(r['above_inherited_uniform_interval'] for r in output['constant_floors'])}
    output['scope'] = 'All point comparisons concern OLD saved observations; inherited uniform log is not a freshly installed floor/current native bound. No closure, runtime, novelty, or full-diagonal domination claim.'
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--affine', type=Path, default=Path('research/lp-lp-cuts/results/exchange-recourse-affine-screen.json'))
    parser.add_argument('--floors', type=Path, default=Path('research/lp-lp-cuts/results/exchange-recourse-screen.json'))
    parser.add_argument('--census', type=Path, default=Path('research/lp-lp-cuts/results/conic_automatic_policy/native-census.json'))
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(); result = audit(args.affine, args.floors, args.census)
    args.output.write_text(json.dumps(result, indent=2) + '\n'); print(json.dumps(result['count']))

if __name__ == '__main__':
    main()
