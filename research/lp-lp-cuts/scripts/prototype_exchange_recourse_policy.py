#!/usr/bin/env python3
"""Prepared robust one-step exchange policy. No LP runs without --solve.

Input JSON is {'data': canonical n,p,F,B,W,A, 'direction': receiver,donors,alpha}.
All indices must already be in verified native follower order. Reuse
prototype_slack_clause_hull.aligned_data for MPS/AUX alignment, not collect's
different item/resource order. --analytic and --replay require only stdlib.
The prototype is research only; solving is forbidden during native timings.
"""
import argparse
from fractions import Fraction as Q
import json
import math
from pathlib import Path
import time
import warnings


def canonical(data):
    n = data['n']
    p = list(map(Q, data['p']))
    F = [list(map(Q, f)) for f in data['F']]
    b = list(map(Q, data['B']))
    W = [list(map(Q, w)) for w in data['W']]
    B = list(map(Q, data['A']))
    assert n > 0 and len(p) == n and all(v > 0 for v in p)
    assert F and W and len(F) == len(b) and len(W) == len(B)
    assert all(len(row) == n and all(v >= 0 for v in row) for row in F + W)
    assert all(v > 0 for v in b) and all(v >= 0 for v in B)
    return n, p, F, b, W, B


def direction(data, source):
    n, p, F, _, _, _ = canonical(data)
    i = source['receiver']; D = source['donors']; alpha = list(map(Q, source['alpha']))
    assert 0 <= i < n and len(D) == len(alpha) and len(set(D)) == len(D)
    assert i not in D and all(0 <= j < n for j in D) and all(v > 0 for v in alpha)
    d = [Q(0)] * n; d[i] = Q(1)
    for j, v in zip(D, alpha):
        d[j] = -v
    gain = sum(pp * dd for pp, dd in zip(p, d))
    changes = [sum(f * dd for f, dd in zip(row, d)) for row in F]
    omitted = [s for s, v in enumerate(changes) if v > 0]
    assert gain > 0
    return d, gain, changes, omitted


def affine_terms(data, source):
    n, p, F, b, _, _ = canonical(data)
    _, gain, changes, omitted = direction(data, source)
    zero = [Q(0)] * n; i = source['receiver']
    h0 = zero.copy(); h0[i] = gain
    diagonal = p.copy(); diagonal[i] -= gain
    out = [(Q(0), h0, diagonal)]
    for j, alpha in zip(source['donors'], map(Q, source['alpha'])):
        diagonal = p.copy(); diagonal[j] += gain / alpha
        out.append((Q(0), zero.copy(), diagonal))
    for s in omitted:
        rate = gain / changes[s]
        out.append((rate * b[s], zero.copy(), [pp - rate * f for pp, f in zip(p, F[s])]))
    return out


def terms(data, source, q):
    n, _, F, b, _, _ = canonical(data)
    q = list(map(Q, q)); assert len(q) == n and all(0 <= v <= 1 for v in q)
    assert all(sum(f * v for f, v in zip(row, q)) <= cap for row, cap in zip(F, b))
    return [(constant, [v + factor * qq for v, factor, qq in zip(h0, diagonal, q)])
            for constant, h0, diagonal in affine_terms(data, source)]


def repair_q(data, values):
    _, _, F, b, _, _ = canonical(data)
    assert len(values) == data['n'] and all(math.isfinite(float(v)) for v in values)
    q = [max(Q(0), min(Q(1), Q(v))) for v in values]
    scale = max([Q(1)] + [sum(f * v for f, v in zip(row, q)) / cap for row, cap in zip(F, b)])
    return [v / scale for v in q]


def certify(data, source, q, multipliers):
    n, _, _, _, W, B = canonical(data)
    branch_terms = terms(data, source, q)
    assert len(multipliers) == len(branch_terms)
    c = [sum(w) - cap for w, cap in zip(W, B)]
    bounds = []; residuals = []; box_repaired_bounds = []
    for (constant, h), candidate in zip(branch_terms, multipliers):
        lam = [max(Q(0), Q(v)) for v in candidate['lambda']]
        mu = [max(Q(0), Q(v)) for v in candidate['mu']]
        assert len(lam) == len(W) and len(mu) == n
        r = [h[j] - sum(w[j] * v for w, v in zip(W, lam)) + mu[j] for j in range(n)]
        common = constant + sum(v * rhs for v, rhs in zip(lam, c))
        repaired = common - sum(mu) + sum(min(Q(0), v) for v in r)
        # Eliminate mu analytically: this is valid for every nonnegative lambda
        # and is at least as strong as retaining imperfect upper-box guidance.
        bound = common + sum(min(Q(0), h[j] - sum(w[j] * v for w, v in zip(W, lam))) for j in range(n))
        assert bound >= repaired
        bounds.append(bound); box_repaired_bounds.append(str(repaired)); residuals.append(list(map(str, r)))
    lower = max(Q(0), min(bounds))
    emitted = float(lower)
    if Q(emitted) > lower:
        emitted = math.nextafter(emitted, -math.inf)
    assert math.isfinite(emitted) and Q(emitted) <= lower
    return {'exact_lower': str(lower), 'binary_lower': emitted,
            'branch_bounds': list(map(str, bounds)), 'branch_residuals': residuals,
            'explicit_mu_repaired_bounds': box_repaired_bounds,
            'q': list(map(str, q)), 'terms': len(bounds)}


def solve(data, source, seconds):
    """ONE robust-dual LP; numerical status never certifies its floor."""
    started = time.monotonic()
    import numpy as np
    from scipy.optimize import linprog, OptimizeWarning
    from scipy.sparse import lil_matrix
    n, _, F, b, W, B = canonical(data)
    direction(data, source)
    offsets = affine_terms(data, source)
    T = len(offsets); m = len(W)
    size = n + 1 + T * (m + n); row_count = len(F) + T * (n + 1)
    M = lil_matrix((row_count, size)); rhs = np.zeros(row_count)
    for s, (row, cap) in enumerate(zip(F, b)):
        M[s, :n] = list(map(float, row)); rhs[s] = float(cap)
    c = [sum(w) - cap for w, cap in zip(W, B)]
    for t, (constant, h0, diagonal) in enumerate(offsets):
        start = n + 1 + t * (m + n); r = len(F) + t * (n + 1)
        # W'lambda - mu <= h_t(q).
        for j in range(n):
            M[r + j, j] = -float(diagonal[j])
            for k, w in enumerate(W):
                M[r + j, start + k] = float(w[j])
            M[r + j, start + m + j] = -1; rhs[r + j] = float(h0[j])
        # L <= c_t(q) + (W1-B)'lambda - 1'mu.
        M[r + n, n] = 1
        for k, value in enumerate(c):
            M[r + n, start + k] = -float(value)
        M[r + n, start + m:start + m + n] = 1; rhs[r + n] = float(constant)
    objective = np.zeros(size); objective[n] = -1
    bounds = [(0, 1)] * n + [(0, None)] * (size - n)
    if not source['donors']:
        # Its coefficient cancels in every branch. Zero is WLOG and weakens Fq<=b.
        bounds[source['receiver']] = (0, 0)
    remaining = seconds - (time.monotonic() - started)
    if remaining <= 0:
        return {'reason': 'setup exhausted allowance; no LP', 'lp_calls': 0,
                'columns': size, 'rows': row_count, 'seconds': time.monotonic() - started}
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', OptimizeWarning)
        result = linprog(objective, A_ub=M.tocsr(), b_ub=rhs,
                         bounds=bounds, method='highs-ds',
                         options={'threads': 1, 'time_limit': remaining,
                                  'maxiter': 200000})
    record = {'status': int(result.status), 'message': result.message, 'lp_calls': 1,
              'columns': size, 'rows': row_count, 'seconds': time.monotonic() - started}
    if result.x is None or not np.all(np.isfinite(result.x)):
        record['reason'] = 'no finite guidance; no floor'; return record
    q = repair_q(data, result.x[:n]); multipliers = []
    for t in range(T):
        start = n + 1 + t * (m + n)
        multipliers.append({'lambda': [str(Q(float(v))) for v in result.x[start:start + m]],
                            'mu': [str(Q(float(v))) for v in result.x[start + m:start + m + n]]})
    proof = {'q': list(map(str, q)), 'multipliers': multipliers}
    record['proof'] = proof
    try:
        record['certificate'] = certify(data, source, **proof)
    except Exception as error:
        record['certification_error'] = repr(error)
    record['seconds'] = time.monotonic() - started
    return record


def analytic():
    data = {'n': 2, 'p': [3, 1], 'F': [[1, 1]], 'B': [1], 'W': [[1, 1]], 'A': ['1/2']}
    source = {'receiver': 0, 'donors': [1], 'alpha': ['1']}
    proof = {'q': ['1/4', '3/4'], 'multipliers': [
        {'lambda': ['9/4'], 'mu': ['0', '3/2']},
        {'lambda': ['9/4'], 'mu': ['3/2', '0']}]}
    certificate = certify(data, source, **proof)
    assert certificate['exact_lower'] == '15/8' and certificate['terms'] == 2
    a = [Q(1, 2), Q(1)]; y = [Q(1, 3), Q(2, 3)]
    profit = 3 * y[0] + y[1]
    assert profit == Q(5, 3) and sum(y) == 1 and all(v <= cap for v, cap in zip(y, a))
    assert a[0] - y[0] + y[1] <= 1  # old full-cone box cut satisfied
    assert Q(certificate['exact_lower']) - profit == Q(5, 24)
    # A has three vertices; every branch is affine so these checks prove its minimum.
    vertices = [(Q(1, 2), Q(1)), (Q(1), Q(1, 2)), (Q(1), Q(1))]
    assert min(min(cc + sum(hh * aa for hh, aa in zip(h, av))
                   for cc, h in terms(data, source, proof['q'])) for av in vertices) == Q(15, 8)
    # Uniform radial >=5/3: a0>=1/2 and a1<=1 imply a0/(a0+a1)>=1/3.
    # True follower optimum is 1+2a0 on A, whose global minimum is 2.
    # Every diagonal policy at a=(1/2,1) has value1.5*q0+q1<=1.5.
    add_source = {'receiver': 0, 'donors': [], 'alpha': []}
    add_proof = {'q': ['0', '1/2'], 'multipliers': [
        {'lambda': ['3'], 'mu': ['0', '5/2']},
        {'lambda': ['0'], 'mu': ['0', '1']}]}
    add_certificate = certify(data, add_source, **add_proof)
    assert add_certificate['exact_lower'] == '2'
    assert terms(data, add_source, add_proof['q']) == [
        (Q(0), [Q(3), Q(1, 2)]), (Q(3), [Q(0), Q(-1)])]
    # Poisoned nonnegative multipliers need not satisfy link equations; the
    # independent certificate weakens them safely instead of trusting a flag.
    assert Q(certify(data, add_source, add_proof['q'], [
        {'lambda': ['100'], 'mu': ['0', '0']},
        {'lambda': ['100'], 'mu': ['0', '0']}])['exact_lower']) <= 2
    repaired = repair_q(data, [2., 3.])
    assert repaired == [Q(1, 2), Q(1, 2)]
    # q_i cancellation in the donor-free family is exact.
    assert terms(data, add_source, ['1/2', '1/2']) == terms(data, add_source, ['0', '1/2'])
    return {'data': data, 'direction': source, 'proof': proof, 'certificate': certificate,
            'donor_free': {'direction': add_source, 'proof': add_proof, 'certificate': add_certificate},
            'uniform_floor': '5/3', 'best_diagonal_floor': '3/2', 'true_optimum': '2',
            'false_face': {'availability': list(map(str, a)), 'follower': list(map(str, y)),
                           'profit': str(profit), 'new_floor_violation': '5/24'}, 'lp_calls': 0}


def beyond_weighted_radial():
    """Reviewer-derived exact control beyond every single weighted radial floor."""
    data = {'n': 2, 'p': [3, 1], 'F': [[1, 1], [1, 2]], 'B': [1, '9/5'],
            'W': [[5, 1], [1, 1]], 'A': [4, '6/5']}
    source = {'receiver': 1, 'donors': [], 'alpha': []}
    proof = {'q': ['1', '0'], 'multipliers': [
        {'lambda': ['1/2', '1/2'], 'mu': ['0', '0']},
        {'lambda': ['2/5', '0'], 'mu': ['0', '2/5']},
        {'lambda': ['1/2', '0'], 'mu': ['0', '1/2']}]}
    certificate = certify(data, source, **proof)
    assert certificate['exact_lower'] == '7/5'
    assert terms(data, source, proof['q']) == [
        (Q(0), [Q(3), Q(1)]), (Q(1), [Q(2), Q(0)]), (Q(9, 10), [Q(5, 2), Q(0)])]
    aA = [Q(1, 5), Q(1)]; yA = [Q(1, 5), Q(4, 5)]
    aB = [Q(3, 10), Q(1, 2)]; yB = aB.copy()
    for a, y in ((aA, yA), (aB, yB)):
        assert all(v <= cap for v, cap in zip(y, a)) and sum(y) <= 1
        assert y[0] + 2 * y[1] <= Q(9, 5) and 3 * y[0] + y[1] == Q(7, 5)
        assert 5 * a[0] + a[1] >= 2 and sum(a) >= Q(4, 5)
    # p_H/F_sH > p_L/F_sL for BOTH resources, so increasing theta_H
    # increases each radial resource-ratio branch and the unscaled branch.
    # It suffices to upper-bound theta=(1,r), 0<=r<=1. Dropping resource2
    # can only increase this radial policy's value.
    # If r<=9/10, leader B gives R<=9/10+r/2<=27/20.
    # If r>=9/10, leader A gives R<=(3/5+r)/(1/5+r)
    # =1+(2/5)/(1/5+r)<=15/11. Both are <7/5.
    assert Q(27, 20) < Q(15, 11) < Q(7, 5)
    return {'data': data, 'direction': source, 'proof': proof, 'certificate': certificate,
            'true_optimum': '7/5', 'all_single_weighted_radial_floors_upper': '15/11',
            'strict_gap_to_radial_upper': str(Q(7, 5) - Q(15, 11)),
            'leader_vertex_controls': [list(map(str, aA)), list(map(str, aB))],
            'lp_calls': 0, 'limitation': 'Does not dominate joint hulls/intersections of multiple policy disjunctions.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path); parser.add_argument('--output', type=Path)
    parser.add_argument('--analytic', action='store_true'); parser.add_argument('--solve', action='store_true')
    parser.add_argument('--replay', type=Path); parser.add_argument('--seconds', type=float, default=2.)
    args = parser.parse_args()
    if args.analytic:
        record = {'basic_control': analytic(), 'beyond_weighted_radial': beyond_weighted_radial(), 'lp_calls': 0}
    elif args.replay:
        record = json.loads(args.replay.read_text())
        assert certify(record['data'], record['direction'], **record['result']['proof']) == record['result']['certificate']
        print(json.dumps({'exact_replay': True, 'lp_calls': 0})); return
    else:
        assert args.input and args.solve, 'Optimization must be explicitly requested with --solve.'
        assert math.isfinite(args.seconds) and 0 < args.seconds <= 10
        record = json.loads(args.input.read_text())
        record['result'] = solve(record['data'], record['direction'], args.seconds)
    output = json.dumps(record, indent=2) + '\n'
    if args.output:
        args.output.write_text(output)
    else:
        print(output, end='')


if __name__ == '__main__':
    main()
