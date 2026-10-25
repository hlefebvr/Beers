#!/usr/bin/env python3
"""Research-only multi-donor exchange conflicts for unit-cap packing.

Selector LPs provide candidates, never certificates. Exact rational arithmetic
certifies F_D alpha >= F_i and p_D alpha < p_i. The resulting disjunction
is a_i-y_i=0 OR y_j=0 for some positive-weight donor j. Its unit-box conflict
is (a_i-y_i)+sum_D y_j <= |D|. --replay performs no optimization.

Only run the selector screen when the benchmark machine is idle. One solver
thread is enforced; elapsed selector diagnostics are not native solver timing.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import time
import warnings


def rational(value):
    # JSON integers stay integers; JSON floats are interpreted as their actual
    # stored binary values, rather than silently rounded to decimal rationals.
    return Fraction(value)


def validate(point):
    n = len(point['raw_profits'])
    F = point['raw_resource_matrix']
    assert n > 0 and len(F) > 0
    assert all(len(row) == n for row in F)
    assert all(rational(v) >= 0 for row in F for v in row)
    assert all(rational(v) > 0 for v in point['raw_profits'])
    assert len(point['availability']) == len(point['follower']) == n
    return n


def repair(point, receiver, donors, values, bits=40):
    """Discard tiny candidates, round upward, then recheck every exact row."""
    F = point['raw_resource_matrix']; p = point['raw_profits']; Q = 1 << bits
    alpha = {}
    for donor, value in zip(donors, values):
        if not math.isfinite(float(value)) or value < -1e-9:
            return None, 'invalid selector weights'
        if value <= 1e-10:
            continue
        v = Fraction(float(value))*Q
        alpha[int(donor)] = Fraction(-(-v.numerator//v.denominator), Q)
    if not alpha:
        return None, 'empty direction'
    cover = [sum(rational(row[j])*v for j, v in alpha.items()) for row in F]
    if any(rational(row[receiver]) > 0 and v <= 0 for row, v in zip(F, cover)):
        return None, 'uncovered positive resource after filtering'
    scale = max([Fraction(1)] + [rational(row[receiver])/v
                for row, v in zip(F, cover) if v > 0])
    alpha = {j: v*scale for j, v in alpha.items()}
    margins = [sum(rational(row[j])*v for j, v in alpha.items())
               - rational(row[receiver]) for row in F]
    assert all(v >= 0 for v in margins)
    profit_margin = rational(p[receiver])-sum(rational(p[j])*v for j, v in alpha.items())
    cert = {'receiver': int(receiver), 'donors': list(alpha),
            'alpha': [str(v) for v in alpha.values()], 'rounding_bits': bits,
            'post_filter_scale': str(scale),
            'resource_margins': [str(v) for v in margins],
            'profit_margin': str(profit_margin)}
    return cert, 'certified strict' if profit_margin > 0 else 'nonimproving direction'


def pairwise(point, receiver, donor):
    """Exact ideal single-donor predicate corresponding to strict_exchange."""
    ratios = []
    for row in point['raw_resource_matrix']:
        target, source = rational(row[receiver]), rational(row[donor])
        if target and not source:
            return False
        if target:
            ratios.append(target/source)
    alpha = max(ratios, default=Fraction(0))
    return rational(point['raw_profits'][donor])*alpha < rational(point['raw_profits'][receiver])


def violation(point, cert, clip=False):
    a = [rational(v) for v in point['availability']]
    y = [rational(v) for v in point['follower']]
    if clip:
        a = [min(Fraction(1), max(Fraction(0), v)) for v in a]
        y = [min(aa, max(Fraction(0), v)) for aa, v in zip(a, y)]
    i = cert['receiver']; D = cert['donors']
    return a[i]-y[i]+sum(y[j] for j in D)-len(D)


def replay_direction(point, cert):
    n = validate(point); i = cert['receiver']; D = cert['donors']
    assert isinstance(i, int) and 0 <= i < n
    assert D and len(set(D)) == len(D) and i not in D
    assert all(isinstance(j, int) and 0 <= j < n for j in D)
    alpha = [Fraction(v) for v in cert['alpha']]
    assert len(D) == len(alpha) and all(v > 0 for v in alpha)
    margins = [sum(rational(row[j])*v for j, v in zip(D, alpha))
               - rational(row[i]) for row in point['raw_resource_matrix']]
    profit = rational(point['raw_profits'][i])-sum(
        rational(point['raw_profits'][j])*v for j, v in zip(D, alpha))
    assert all(v >= 0 for v in margins)
    assert [str(v) for v in margins] == cert['resource_margins']
    assert str(profit) == cert['profit_margin']
    return profit


def replay_certificate(point, cert):
    assert replay_direction(point, cert) > 0
    i = cert['receiver']; D = cert['donors']
    assert str(violation(point, cert)) == cert['exact_violation']
    assert str(violation(point, cert, True)) == cert['clipped_exact_violation']
    assert cert['pairwise_support_donors'] == [j for j in D if pairwise(point, i, j)]
    assert cert['rhs_x_form'] == 1-len(D)
    if cert['violated']:
        assert violation(point, cert, True) > Fraction(1, 1000000)
    return len(D)


def synthetic():
    point = {'instance': 'strict-three-item', 'stage': 'analytic',
             'raw_resource_matrix': [[2, 3, 1], [2, 1, 3]],
             'raw_resource_capacities': [4, 4], 'raw_profits': [1.5, 1, 1],
             'availability': [1, 1, 1], 'follower': [0, 1, 1],
             'follower_names': ['receiver', 'donor1', 'donor2']}
    cert, reason = repair(point, 0, [1, 2], [.5, .5])
    assert reason == 'certified strict'
    finish_certificate(point, cert)
    assert replay_certificate(point, cert) == 2
    assert cert['exact_violation'] == '1' and not cert['pairwise_support_donors']
    vertices = [
        {'availability': ['1', '1', '1'], 'follower': ['1', '1/2', '1/2'],
         'resource_dual': ['1/4', '1/4'], 'cap_dual': ['1/2', '0', '0'], 'value': '5/2'},
        {'availability': ['0', '1', '1'], 'follower': ['0', '1', '1'],
         'resource_dual': ['0', '0'], 'cap_dual': ['3/2', '1', '1'], 'value': '2'},
        {'availability': ['1', '0', '1'], 'follower': ['1', '0', '2/3'],
         'resource_dual': ['0', '1/3'], 'cap_dual': ['5/6', '2/3', '0'], 'value': '13/6'},
        {'availability': ['1', '1', '0'], 'follower': ['1', '2/3', '0'],
         'resource_dual': ['1/3', '0'], 'cap_dual': ['5/6', '0', '2/3'], 'value': '13/6'}]
    replay_vertices(point, vertices)
    # Non-strict exchanges must not exclude tied follower optima.
    tied = dict(point, raw_profits=[1, 1, 1])
    rejected, why = repair(tied, 0, [1, 2], [.5, .5])
    assert why == 'nonimproving direction' and Fraction(rejected['profit_margin']) == 0
    return {'point': point, 'certificate': cert, 'leader_simplex_vertices': vertices,
            'follower_optimum_at_zero': '5/2', 'bilevel_optimum_leader_budget_one': '2',
            'global_floor_activity': '2', 'both_resources_tight': True,
            'tied_exchange_rejected': True}


def replay_vertices(point, vertices):
    F = point['raw_resource_matrix']; p = [rational(v) for v in point['raw_profits']]
    b = [rational(v) for v in point['raw_resource_capacities']]
    for vertex in vertices:
        a, y, pi, q = [[Fraction(v) for v in vertex[key]] for key in
                      ('availability', 'follower', 'resource_dual', 'cap_dual')]
        assert all(0 <= v <= cap for v, cap in zip(y, a))
        assert all(sum(rational(f)*v for f, v in zip(row, y)) <= cap
                   for row, cap in zip(F, b))
        assert all(v >= 0 for v in pi+q)
        assert all(sum(rational(F[s][i])*pi[s] for s in range(len(F)))+q[i] >= p[i]
                   for i in range(len(p)))
        assert sum(v*w for v, w in zip(p, y)) == Fraction(vertex['value'])
        assert sum(v*w for v, w in zip(b, pi))+sum(v*w for v, w in zip(a, q)) == Fraction(vertex['value'])


def finish_certificate(point, cert):
    i = cert['receiver']; D = cert['donors']
    cert.update({'exact_violation': str(violation(point, cert)),
                 'clipped_exact_violation': str(violation(point, cert, True)),
                 'violation': float(violation(point, cert)),
                 'violated': violation(point, cert, True) > Fraction(1, 1000000),
                 'pairwise_support_donors': [j for j in D if pairwise(point, i, j)],
                 'rhs_x_form': 1-len(D)})
    if 'follower_names' in point:
        cert['receiver_name'] = point['follower_names'][i]
        cert['donor_names'] = [point['follower_names'][j] for j in D]


def screen(points, seconds):
    import numpy as np
    from scipy.optimize import linprog, OptimizeWarning

    started = time.monotonic(); records = []
    for point in points:
        n = validate(point)
        F = np.asarray(point['raw_resource_matrix'], dtype=float)
        profit = np.asarray(point['raw_profits'], dtype=float)
        a = np.clip(point['availability'], 0, 1)
        y = np.minimum(a, np.clip(point['follower'], 0, 1))
        full_donors = np.flatnonzero(y >= 1-1e-6).tolist()
        full_receivers = np.flatnonzero(a-y >= 1-1e-6).tolist()
        record = {'point': point, 'n': n, 'full_donor_count': len(full_donors),
                  'full_receiver_count': len(full_receivers),
                  'wide_donor_count': int(np.count_nonzero(y > .5)),
                  'positive_receiver_count': int(np.count_nonzero(a-y > 1e-6)),
                  'attempts': [], 'certificates': []}
        records.append(record)
        # Use the wider pool only if the stronger initial screen finds no cut.
        modes = [('full', full_donors, full_receivers),
                 ('wide', np.flatnonzero(y > .5).tolist(),
                  np.flatnonzero(a-y > 1e-6).tolist())]
        for mode, donors, receivers in modes:
            if mode == 'wide' and any(c['violated'] for c in record['certificates']):
                record['wide_pool_reason'] = 'not needed: full pool separated'
                break
            for i in receivers:
                left = seconds-(time.monotonic()-started)
                if left <= 0:
                    record['budget_exhausted'] = True
                    break
                pool = [j for j in donors if j != i]
                if not pool:
                    record['attempts'].append({'mode': mode, 'receiver': i,
                                                'reason': 'empty donor pool'})
                    continue
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore', OptimizeWarning)
                    r = linprog(profit[pool], A_ub=-F[:, pool], b_ub=-F[:, i],
                                bounds=(0, None), method='highs-ds',
                                options={'threads': 1, 'time_limit': min(1., left),
                                         'primal_feasibility_tolerance': 1e-9,
                                         'dual_feasibility_tolerance': 1e-9})
                attempt = {'mode': mode, 'receiver': i, 'pool_size': len(pool),
                           'status': int(r.status), 'message': r.message}
                record['attempts'].append(attempt)
                # A candidate can be checked without trusting the LP status.
                if r.x is None:
                    continue
                cert, reason = repair(point, i, pool, r.x)
                attempt['reason'] = reason
                attempt['selector_profit'] = float(profit[pool]@r.x)
                if cert is None:
                    continue
                attempt['direction'] = cert
                if Fraction(cert['profit_margin']) <= 0:
                    continue
                finish_certificate(point, cert)
                replay_certificate(point, cert)
                record['certificates'].append(cert)
        record['violated_cut_count'] = sum(c['violated'] for c in record['certificates'])
        record['pairwise_overlap_count'] = sum(bool(c['pairwise_support_donors'])
                                              for c in record['certificates'])
        record['single_donor_pairs_anywhere'] = sum(pairwise(point, i, j)
                  for i in range(n) for j in range(n) if i != j)
    return records, time.monotonic()-started


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--points', type=Path)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--seconds', type=float, default=60.)
    parser.add_argument('--replay', type=Path)
    args = parser.parse_args()
    if args.replay:
        result = json.loads(args.replay.read_text())
        directions = 0
        for record in result['records']:
            for attempt in record['attempts']:
                if 'direction' in attempt:
                    margin = replay_direction(record['point'], attempt['direction'])
                    assert (margin > 0) == (attempt['reason'] == 'certified strict')
                    directions += 1
        count = sum(replay_certificate(r['point'], c) > 0
                    for r in result['records'] for c in r['certificates'])
        replay_certificate(result['synthetic']['point'], result['synthetic']['certificate'])
        replay_vertices(result['synthetic']['point'], result['synthetic']['leader_simplex_vertices'])
        print(json.dumps({'replayed_selector_directions': directions,
                          'replayed_root_certificates': count, 'synthetic_replayed': True}))
        return
    assert args.points and args.output and args.seconds > 0
    source = args.points.read_bytes(); points = json.loads(source)
    records, elapsed = screen(points, args.seconds)
    result = {'family': 'conic exchange conflict', 'source': str(args.points),
              'source_sha256': hashlib.sha256(source).hexdigest(),
              'selector_threads': 1, 'seconds_budget': args.seconds,
              'diagnostic_wall_seconds': elapsed, 'records': records,
              'synthetic': synthetic()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'points': len(records), 'selector_attempts': sum(len(r['attempts']) for r in records),
                      'violated_cuts': sum(r['violated_cut_count'] for r in records),
                      'pairwise_overlap': sum(r['pairwise_overlap_count'] for r in records),
                      'diagnostic_wall_seconds': elapsed}, indent=2))


if __name__ == '__main__':
    main()
