#!/usr/bin/env python3
"""Separate affine-minorant research prototype; --self-test never runs an LP.

Reuses only exact policy algebra from the frozen constant-floor prototype.
No changes to that prototype, its selection, or its 21-LP screen are made.
"""
from fractions import Fraction as Q
import argparse
import copy
import json
import math
from pathlib import Path
import time
import warnings

import prototype_exchange_recourse_policy as policy


def down(value):
    value = Q(value); result = float(value)
    assert math.isfinite(result)
    if Q(result) > value:
        result = math.nextafter(result, -math.inf)
    assert Q(result) <= value
    return result


def repair_v(data, values):
    _, p, _, _, _, _ = policy.canonical(data)
    assert len(values) == len(p) and all(math.isfinite(float(v)) for v in values)
    result = []
    for value, cap in zip(values, p):
        # Choose the ACTUAL binary64 row coefficient first, before certifying.
        candidate = float(max(Q(0), min(cap, Q(float(value)))))
        if Q(candidate) > cap:
            candidate = math.nextafter(candidate, -math.inf)
        assert 0 <= Q(candidate) <= cap
        result.append(str(Q(candidate)))
    return result


def certify(data, source, q, v, multipliers):
    n, p, _, _, W, B = policy.canonical(data)
    v = list(map(Q, v))
    assert len(v) == n and all(0 <= x <= cap and Q(float(x)) == x for x, cap in zip(v, p))
    branch_terms = policy.terms(data, source, q)
    assert len(multipliers) == len(branch_terms)
    c = [sum(w) - cap for w, cap in zip(W, B)]
    bounds = []; residuals = []
    for (constant, h), candidate in zip(branch_terms, multipliers):
        lam = [max(Q(0), Q(x)) for x in candidate['lambda']]
        assert len(lam) == len(W)
        residual = [h[j] - v[j] - sum(row[j] * x for row, x in zip(W, lam)) for j in range(n)]
        lower = constant + sum(x * rhs for x, rhs in zip(lam, c)) + sum(min(Q(0), x) for x in residual)
        bounds.append(lower); residuals.append(list(map(str, residual)))
    beta = min(bounds)
    return {'exact_beta': str(beta), 'binary_beta_down': down(beta),
            'v_binary64_exact': list(map(str, v)), 'q_effective': list(map(str, q)),
            'branch_lower_bounds': list(map(str, bounds)), 'branch_box_residuals': residuals,
            'terms': len(bounds), 'guidance_restriction': '0<=v_i<=p_i; nonexhaustive search'}


def map_row(data, certificate, small=None):
    if small is None:
        small = Q(math.nextafter(1e-9, math.inf))
    n, p, _, _, _, _ = policy.canonical(data)
    names = data['follower_names']; partners = data['gate_partner_names']
    assert len(names) == len(partners) == n and len(set(names + partners)) == 2 * n
    assert all(Q(float(x)) == x for x in p), 'original profit coefficients must be exactly representable'
    v = list(map(Q, certificate['v_binary64_exact'])); beta = Q(certificate['exact_beta'])
    # SAME stored v in the availability substitution and original x columns.
    lower = beta + sum(v); original = dict(zip(partners, v)); original.update(zip(names, p))
    omitted = {}; retained = {}
    for name, value in original.items():
        if 0 < value <= small:
            omitted[name] = str(value); lower -= value  # genuine unit upper bound
        elif value:
            retained[name] = float(value)
    emitted = down(lower)
    return {'coefficients': retained, 'lower': emitted, 'exact_compensated_lower': str(lower),
            'exact_uncompensated_lower': str(beta + sum(v)), 'omitted_positive_coefficients': omitted,
            'omission_threshold_exact': str(small), 'scope': 'global original-space unit boxes'}


def evaluate(data, certificate, row, point):
    _, p, _, _, _, _ = policy.canonical(data)
    values = point['point']; names = data['follower_names']; partners = data['gate_partner_names']
    a = [1 - Q(values[name]) for name in partners]
    y = [Q(values[name]) for name in names]
    profit = sum(pp * yy for pp, yy in zip(p, y))
    v = list(map(Q, certificate['v_binary64_exact']))
    required = Q(certificate['exact_beta']) + sum(x * aa for x, aa in zip(v, a))
    original_uncompensated = Q(certificate['exact_beta']) + sum(v) - profit - sum(x * Q(values[name]) for x, name in zip(v, partners))
    assert original_uncompensated == required - profit
    delivered = Q(row['lower']) - sum(Q(value) * Q(values[name]) for name, value in row['coefficients'].items())
    norm = sum(abs(Q(value)) for value in row['coefficients'].values())
    return {'exact_stored_follower_profit': str(profit), 'exact_required_profit': str(required),
            'exact_original_published_required_profit_at_stored_point': str(delivered + profit),
            'exact_availability_violation': str(required - profit),
            'exact_original_published_violation': str(delivered),
            'exact_original_published_l1_norm': str(norm),
            'exact_original_published_normalized_violation': str(delivered / norm) if norm else None,
            'separated_by_more_than_1e_6': delivered > Q(1, 10**6)}


def replay_result(data, source, result, point):
    certificate = certify(data, source, **result['proof'])
    row = map_row(data, certificate)
    assert certificate == result['certificate']
    assert row == result['original_row']
    assert evaluate(data, certificate, row, point) == result['evaluation']
    return True


def solve(data, source, a_bar, point, seconds):
    started = time.monotonic()
    import numpy as np
    from scipy.optimize import linprog, OptimizeWarning
    from scipy.sparse import lil_matrix
    n, p, F, b, W, B = policy.canonical(data)
    a_bar = list(map(Q, a_bar)); assert len(a_bar) == n
    offsets = policy.affine_terms(data, source); T = len(offsets); m = len(W)
    # q | beta | v | per-term lambda,mu. beta is free; other variables bounded.
    beta_idx = n; v_first = n + 1; first = 2 * n + 1
    size = first + T * (m + n); count = len(F) + T * (n + 1)
    M = lil_matrix((count, size)); rhs = np.zeros(count)
    for s, (f, cap) in enumerate(zip(F, b)):
        M[s, :n] = list(map(float, f)); rhs[s] = float(cap)
    c = [sum(w) - cap for w, cap in zip(W, B)]
    for t, (constant, h0, diagonal) in enumerate(offsets):
        start = first + t * (m + n); row = len(F) + t * (n + 1)
        for j in range(n):
            M[row + j, j] = -float(diagonal[j]); M[row + j, v_first + j] = 1
            for k, w in enumerate(W):
                M[row + j, start + k] = float(w[j])
            M[row + j, start + m + j] = -1; rhs[row + j] = float(h0[j])
        M[row + n, beta_idx] = 1
        for k, cc in enumerate(c):
            M[row + n, start + k] = -float(cc)
        M[row + n, start + m:start + m + n] = 1; rhs[row + n] = float(constant)
    objective = np.zeros(size); objective[beta_idx] = -1
    objective[v_first:v_first + n] = [-float(x) for x in a_bar]
    bounds = [(0, 1)] * n + [(None, None)] + [(0, float(x)) for x in p] + [(0, None)] * (T * (m + n))
    if not source['donors']:
        bounds[source['receiver']] = (0, 0)
    remaining = seconds - (time.monotonic() - started)
    record = {'lp_calls': 0, 'lp_attempted': False, 'columns': size, 'rows': count}
    if remaining <= 0:
        return {**record, 'reason': 'setup exhausted allowance', 'seconds': time.monotonic() - started}
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', OptimizeWarning)
            record.update({'lp_calls': 1, 'lp_attempted': True})
            result = linprog(objective, A_ub=M.tocsr(), b_ub=rhs, bounds=bounds,
                             method='highs-ds', options={'threads': 1, 'time_limit': remaining, 'maxiter': 200000})
        record.update({'status': int(result.status), 'message': result.message,
                       'simplex_iterations': int(result.nit)})
        if result.x is None or not np.all(np.isfinite(result.x)):
            record['reason'] = 'no finite guidance'; return record
        q = policy.repair_q(data, result.x[:n]); v = repair_v(data, result.x[v_first:v_first + n])
        multipliers = []
        for t in range(T):
            start = first + t * (m + n)
            multipliers.append({'lambda': [str(Q(float(x))) for x in result.x[start:start + m]],
                                'mu_guidance_only': [str(Q(float(x))) for x in result.x[start + m:start + m + n]]})
        proof = {'q': list(map(str, q)), 'v': v, 'multipliers': multipliers}
        record['proof'] = proof
        certificate = certify(data, source, **proof); row = map_row(data, certificate)
        record.update({'certificate': certificate, 'original_row': row,
                       'evaluation': evaluate(data, certificate, row, point)})
    except Exception as error:
        record['error'] = repr(error)
    finally:
        record['seconds'] = time.monotonic() - started
    return record


def self_test():
    basic = policy.analytic(); data = dict(basic['data'], follower_names=['yH', 'yL'], gate_partner_names=['xL', 'xH'])
    source = basic['donor_free']['direction']
    proof = dict(basic['donor_free']['proof'], v=['0', '0'])
    certificate = certify(data, source, **proof); assert certificate['exact_beta'] == '2'
    point = {'point': {'xL': .5, 'xH': 0, 'yH': Q(1, 3), 'yL': Q(2, 3)}}
    row = map_row(data, certificate); assessment = evaluate(data, certificate, row, point)
    assert Q(assessment['exact_original_published_violation']) == Q(1, 3)
    # Nonzero v, reversed gate map, and negative intercept: the exact minorant
    # v=(3,0), beta=-1 is below the known constant2 because aH<=1.
    shifted = {'q': ['0', '1/2'], 'v': ['3', '0'], 'multipliers': [
        {'lambda': ['0'], 'mu_guidance_only': []}, {'lambda': ['0'], 'mu_guidance_only': []}]}
    shifted_cert = certify(data, source, **shifted)
    assert shifted_cert['exact_beta'] == '-1'
    shifted_row = map_row(data, shifted_cert)
    assert shifted_row['coefficients']['xL'] == 3 and 'xH' not in shifted_row['coefficients']
    assert shifted_row['lower'] == 2
    for aH in (Q(1, 2), Q(3, 4), Q(1)):
        for aL in (Q(1, 2), Q(3, 4), Q(1)):
            if aH + aL < Q(3, 2):
                continue
            yH = aH; yL = 1 - aH
            pp = {'point': {'xL': 1 - aH, 'xH': 1 - aL, 'yH': yH, 'yL': yL}}
            assert Q(evaluate(data, shifted_cert, shifted_row, pp)['exact_original_published_violation']) <= 0
    # Unsafe cached beta/row mutations cannot survive recomputation.
    poisoned = dict(shifted_cert, exact_beta='100')
    assert poisoned != certify(data, source, **shifted)
    try:
        certify(data, source, ['1', '1'], ['0', '0'], shifted['multipliers'])
        raise AssertionError('infeasible q accepted')
    except AssertionError as error:
        assert str(error) != 'infeasible q accepted'
    try:
        certify(data, source, shifted['q'], ['4', '0'], shifted['multipliers'])
        raise AssertionError('v bound accepted')
    except AssertionError as error:
        assert str(error) != 'v bound accepted'
    # Tiny positive original x coefficient is dropped only with unit compensation.
    tiny = dict(shifted, v=[str(Q(float(2**-40))), '0'])
    tiny_cert = certify(data, source, **tiny); tiny_row = map_row(data, tiny_cert)
    assert 'xL' in tiny_row['omitted_positive_coefficients']
    assert Q(tiny_row['lower']) <= Q(tiny_row['exact_uncompensated_lower']) - Q(2**-40)
    payload = {'proof': proof, 'certificate': certificate, 'original_row': row, 'evaluation': assessment}
    assert replay_result(data, source, payload, point)
    for target in ('certificate', 'original_row', 'proof'):
        altered = copy.deepcopy(payload)
        if target == 'certificate':
            altered[target]['exact_beta'] = '100'
        elif target == 'original_row':
            altered[target]['lower'] = math.nextafter(altered[target]['lower'], math.inf)
        else:
            altered[target]['v'] = ['3', '0']
        try:
            replay_result(data, source, altered, point)
        except AssertionError:
            pass
        else:
            raise AssertionError('poisoned affine payload accepted: ' + target)
    # A constant-floor limit does not imply an affine minorant limit. On this
    # reverse-radial example every single-receiver constant floor is <=1/4,
    # yet this fixed recourse policy has minorant1/4+a0/4, reaching1/2 at e0.
    local_data = {'n': 3, 'p': [1, 1, 1], 'F': [[2, 2, 2]], 'B': [1],
                  'W': [[1, 1, 1]], 'A': [2], 'follower_names': ['y0', 'y1', 'y2'],
                  'gate_partner_names': ['x0', 'x1', 'x2']}
    local_source = {'receiver': 0, 'donors': [], 'alpha': []}
    local_proof = {'q': ['0', '1/4', '1/4'], 'v': ['1/4', '0', '0'],
                   'multipliers': [{'lambda': ['1/4']}, {'lambda': ['0']}]}
    local = certify(local_data, local_source, **local_proof)
    assert local['exact_beta'] == '1/4'
    assert Q(local['exact_beta']) + Q(local['v_binary64_exact'][0]) == Q(1, 2)
    return {'lp_calls': 0, 'constant_control': certificate, 'affine_control': shifted_cert,
            'reversed_gate_original_row': shifted_row, 'constant_point_evaluation': assessment,
            'affine_beyond_own_constant_floor': local,
            'mutations': ['cached beta', 'infeasible q', 'v bound', 'positive tiny omission',
                          'published RHS', 'proof v'], 'passed': True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--self-test', action='store_true'); parser.add_argument('--output', type=Path)
    args = parser.parse_args(); assert args.self_test
    result = json.dumps(self_test(), indent=2) + '\n'
    if args.output:
        args.output.write_text(result)
    else:
        print(result, end='')


if __name__ == '__main__':
    main()
