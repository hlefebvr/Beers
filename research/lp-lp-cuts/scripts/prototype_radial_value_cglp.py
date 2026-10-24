#!/usr/bin/env python3
"""Prepare objective-lifted radial CGLP screens with exact cut certificates.

Research only. U is an explicit previously guarded feasible-upper premise.
The recorded leader points do not contain follower coordinates: the objective
coordinate is their recorded bound, optionally raised to the certified floor.
This is a point-separation screen, not a native root-closure/runtime claim.
Running this script DOES solve LPs. Importing it does not solve any LP.
"""
import argparse
import json
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

from prototype_multiresource_price import collect
from prototype_radial_cglp import lp, matrix
from prototype_radial_cglp_mainroot import leader_order


def rational(value):
    if isinstance(value, float):
        return Fraction.from_float(value)
    return Fraction(value)


def availability_lower(data, theta, mu):
    n = data['n']
    assert len(theta) == n and all(0 <= v <= 1 for v in theta)
    assert len(mu) == len(data['W']) and all(v >= 0 for v in mu)
    c = [sum(w) - a for w, a in zip(data['W'], data['A'])]
    return sum(cc * v for cc, v in zip(c, mu)) + sum(
        min(Fraction(0), data['p'][i] * theta[i] -
            sum(w[i] * v for w, v in zip(data['W'], mu))) for i in range(n))


def replay_uniform_floor(data, evidence):
    """Replay the existing all-branch radial floor, including its finite caps."""
    q = evidence['duals_common_denominator']
    assert isinstance(q, int) and q > 0
    n, m = data['n'], len(data['W'])
    c = [sum(w) - a for w, a in zip(data['W'], data['A'])]
    certs = evidence['certificates']
    assert len(certs) == len(data['F']) + 1
    base = certs[0]
    assert base['kind'] == 'availability' and len(base['alpha_nums']) == m
    assert all(isinstance(v, int) and v <= 0 for v in base['alpha_nums'])
    mu = [Fraction(-v, q) for v in base['alpha_nums']]
    a0 = availability_lower(data, [Fraction(1)] * n, mu)
    assert max(Fraction(0), a0) == Fraction(base['lower'])
    bounds = [max(Fraction(0), a0)]
    for s, cert in enumerate(certs[1:]):
        assert cert['kind'] == 'resource' and cert['resource'] == s
        alpha, beta = cert['alpha_nums'], cert['beta_nums']
        assert len(alpha) == m and len(beta) == n
        assert all(isinstance(v, int) and v <= 0 for v in alpha + beta)
        gamma = cert['gamma_num']
        assert isinstance(gamma, int)
        f, b = data['F'][s], data['B'][s]
        finite_caps = [Fraction(b) * max(Fraction(wi, fi) for wi, fi in zip(w, f)) / cc
                       for w, cc in zip(data['W'], c) if cc > 0]
        assert finite_caps
        cap = Fraction(cert['cap'])
        assert cap >= min(finite_caps) and cap > 0
        residual = [data['p'][i] * q + sum(w[i] * a for w, a in zip(data['W'], alpha))
                    - beta[i] - f[i] * gamma for i in range(n)]
        residual.append(-sum(cc * a for cc, a in zip(c, alpha)) + sum(beta))
        bound = max(Fraction(0), (Fraction(b * gamma) +
                    cap * sum(min(0, v) for v in residual)) / q)
        assert bound == Fraction(cert['lower'])
        bounds.append(bound)
    return min(bounds), a0, mu


def replay_weighted_floor(data, cert):
    q = cert['common_denominator']
    assert isinstance(q, int) and q > 0
    theta = [Fraction(v, q) for v in cert['theta_nums']]
    mus = [[Fraction(v, q) for v in row] for row in cert['mu_nums']]
    assert len(mus) == len(data['F']) + 1
    assert all(len(row) == len(data['W']) and all(v >= 0 for v in row) for row in mus)
    a0 = availability_lower(data, theta, mus[0])
    assert a0 == Fraction(cert['availability_lower'])
    lower = a0
    trial = Fraction(cert['trial'])
    c = [sum(w) - a for w, a in zip(data['W'], data['A'])]
    if a0 > 0:
        for s, (f, b) in enumerate(zip(data['F'], data['B'])):
            mu = [b * v for v in mus[s + 1]]
            bs = sum(cc * v for cc, v in zip(c, mu)) + sum(
                min(Fraction(0), (b * data['p'][i] - trial * f[i]) * theta[i] -
                    sum(w[i] * v for w, v in zip(data['W'], mu))) for i in range(data['n']))
            denominator = min(Fraction(fi, pi) for fi, pi in zip(f, data['p'])) * a0
            lower = min(lower, trial + min(Fraction(0), bs) / denominator)
    else:
        lower = Fraction(0)
    lower = max(Fraction(0), lower)
    assert lower == Fraction(cert['guarantee'])
    return lower, a0, theta, mus[0]


def make_system(data, theta, mu, lower, upper):
    """Exact-rational enlarged union; floating conversion only selects a cut."""
    lower, upper = rational(lower), rational(upper)
    assert 0 <= lower <= upper
    theta, mu = list(map(rational, theta)), list(map(rational, mu))
    a0 = availability_lower(data, theta, mu)
    n = data['n']
    scale = 1
    while scale < sum(data['p']):
        scale *= 2
    tlo, thi = lower / scale, min(Fraction(1), upper / scale)
    assert 0 <= tlo <= thi <= 1
    box_lo = [Fraction(0)] * n + [tlo]
    box_hi = [Fraction(1)] * n + [thi]
    terms = []

    def normalized_row(g, h):
        size = max([Fraction(1), abs(h)] + [abs(v) for v in g])
        return ([v / size for v in g], h / size)

    q = [p * v for p, v in zip(data['p'], theta)]
    terms.append([normalized_row(q + [Fraction(-scale)], Fraction(0))])
    denominators = []
    for f, b in zip(data['F'], data['B']):
        dlo = max(Fraction(0), a0) * min(Fraction(fi, pi) for fi, pi in zip(f, data['p']))
        dhi = sum(fi * v for fi, v in zip(f, theta))
        assert 0 <= dlo <= dhi
        g1 = [(b * p - scale * thi * fi) * v for p, fi, v in zip(data['p'], f, theta)]
        g2 = [(b * p - scale * tlo * fi) * v for p, fi, v in zip(data['p'], f, theta)]
        terms.append([normalized_row(g1 + [-scale * dlo], -scale * thi * dlo),
                      normalized_row(g2 + [-scale * dhi], -scale * tlo * dhi)])
        denominators.append((dlo, dhi))
    return {'c': [sum(w) - a for w, a in zip(data['W'], data['A'])],
            'box_lo': box_lo, 'box_hi': box_hi, 'terms': terms,
            'scale': scale, 'lower': lower, 'upper': upper,
            'theta': theta, 'mu': mu, 'availability_lower': a0,
            'denominator_bounds': denominators}


def describe_system(system):
    return {'lower': str(system['lower']), 'upper': str(system['upper']),
            'scale': system['scale'], 'theta': list(map(str, system['theta'])),
            'availability_mu': list(map(str, system['mu'])),
            'availability_lower': str(system['availability_lower']),
            'denominator_bounds': [[str(lo), str(hi)] for lo, hi in system['denominator_bounds']],
            't_lower': str(system['box_lo'][-1]), 't_upper': str(system['box_hi'][-1])}


def normalization_weight(system, box_width_normalization=False):
    """Candidate selection only; arbitrary finite repaired cuts remain valid."""
    if not box_width_normalization:
        return Fraction(1)
    width = system['box_hi'][-1] - system['box_lo'][-1]
    return max(Fraction(1, 1000000), min(Fraction(1), width))


def separate(data, system, point, seconds, box_width_normalization=False):
    """Weighted-L1 CGLP on (a,t), with exact all-term residual repair.

    Default keeps the historical ||gamma||1+|beta|<=1 model. The optional
    box-width weight only changes direction selection, never certification.
    A positive 1e-6 floor avoids an unbounded beta normalization column.
    """
    n, m = data['n'], len(data['W'])
    dimension = n + 1
    assert len(point) == dimension
    terms = system['terms']
    delta_column = 2 * dimension
    offsets, columns = [], delta_column + 1
    for term in terms:
        offsets.append(columns)
        columns += m + 2 * dimension + len(term)
    cost = np.zeros(columns)
    cost[:dimension] = list(map(float, point))
    cost[dimension:2 * dimension] = -np.asarray(list(map(float, point)))
    cost[delta_column] = -1
    rows, rhs, equalities = [], [], []
    for term, base in zip(terms, offsets):
        tau_start = base + m + 2 * dimension
        for i in range(dimension):
            eq = [(i, 1), (dimension + i, -1), (base + m + i, 1),
                  (base + m + dimension + i, -1)]
            if i < n:
                eq += [(base + j, -w[i]) for j, w in enumerate(data['W'])]
            eq += [(tau_start + j, g[i]) for j, (g, h) in enumerate(term)]
            equalities.append(eq)
        row = [(delta_column, 1)] + [(base + j, -v) for j, v in enumerate(system['c'])]
        row += [(base + m + i, v) for i, v in enumerate(system['box_hi'])]
        row += [(base + m + dimension + i, -v) for i, v in enumerate(system['box_lo'])]
        row += [(tau_start + j, h) for j, (g, h) in enumerate(term)]
        rows.append(row)
        rhs.append(0)
    weight = normalization_weight(system, box_width_normalization)
    rows.append([(i, weight if i % dimension == n else 1)
                 for i in range(2 * dimension)])
    rhs.append(1)
    bounds = [(0, None)] * (2 * dimension) + [(None, None)] + [(0, None)] * (columns - delta_column - 1)
    result = lp(cost, matrix(rows, columns), rhs, bounds, seconds,
                matrix(equalities, columns), np.zeros(len(equalities)))
    if not result.success:
        return {'status': int(result.status), 'message': result.message,
                'normalization_weight': str(weight),
                'box_width_normalization': bool(box_width_normalization)}
    denominator = 1 << 40
    gamma = [Fraction(round(float(result.x[i] - result.x[dimension + i]) * denominator), denominator)
             for i in range(dimension)]
    certificates, lowers = [], []
    for term, base in zip(terms, offsets):
        block = m + 2 * dimension + len(term)
        nums = [max(0, round(float(v) * denominator)) for v in result.x[base:base + block]]
        values = [Fraction(v, denominator) for v in nums]
        mu, up, down = values[:m], values[m:m + dimension], values[m + dimension:m + 2 * dimension]
        tau = values[m + 2 * dimension:]
        constant = sum(cc * v for cc, v in zip(system['c'], mu))
        constant -= sum(v * u for v, u in zip(up, system['box_hi']))
        constant += sum(v * lo for v, lo in zip(down, system['box_lo']))
        constant -= sum(h * v for (g, h), v in zip(term, tau))
        residual = []
        for i in range(dimension):
            value = gamma[i] + up[i] - down[i] + sum(g[i] * v for (g, h), v in zip(term, tau))
            if i < n:
                value -= sum(w[i] * v for w, v in zip(data['W'], mu))
            residual.append(value)
        bound = constant + sum(min(e * lo, e * hi) for e, lo, hi in
                               zip(residual, system['box_lo'], system['box_hi']))
        lowers.append(bound)
        certificates.append({'multiplier_nums': [[i, v] for i, v in enumerate(nums) if v],
                             'term_lower': str(bound)})
    delta = min(lowers)
    violation = delta - sum(g * v for g, v in zip(gamma, point))
    return {'status': 0, 'numerical_cglp_violation': -float(result.fun),
            'repaired_violation': float(violation), 'exact_repaired_violation': str(violation),
            'normalization_weight': str(weight),
            'box_width_normalization': bool(box_width_normalization),
            'repaired_weighted_l1': str(sum(abs(v) for v in gamma[:-1])+weight*abs(gamma[-1])),
            'gamma': list(map(str, gamma[:-1])), 'beta': str(gamma[-1]), 'delta': str(delta),
            'dual_common_denominator': denominator, 'term_certificates': certificates,
            'original_delivery': {'leader_coefficients': [str(-v) for v in gamma[:-1]],
                                  'follower_coefficients': [str(gamma[-1] * p / system['scale']) for p in data['p']],
                                  'rhs': str(delta - sum(gamma[:-1]))}}


def analytic_control(seconds, box_width_normalization=False):
    # For a in [.9,1], z in [.9,1], the availability branch is a<=z.
    # At (a,z)=(1,.9), a leader-only cutoff a<=U is already satisfied,
    # whereas the normalized lifted cut (-a+z)/2>=0 has violation .05.
    data = {'n': 1, 'p': [1], 'W': [[1]], 'A': [Fraction(1, 10)], 'F': [[1]], 'B': [2]}
    system = make_system(data, [Fraction(1)], [Fraction(1)], Fraction(9, 10), Fraction(1))
    point = [Fraction(1), Fraction(9, 10)]
    cut = separate(data, system, point, seconds, box_width_normalization)
    assert cut['status'] == 0 and cut['repaired_violation'] > .049
    return {'system': describe_system(system), 'point': list(map(str, point)), 'separation': cut,
            'leader_only_cutoff_contains_point': True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--points', type=Path, required=True)
    parser.add_argument('--campaign', type=Path, required=True)
    parser.add_argument('--previous-audit', type=Path, required=True)
    parser.add_argument('--radial-screen', type=Path, required=True)
    parser.add_argument('--weighted-screen', type=Path)
    parser.add_argument('--policies', nargs='+', choices=['uniform', 'global'], default=['uniform'])
    parser.add_argument('--floor', choices=['zero', 'uniform', 'best'], default='best')
    parser.add_argument('--objective-mode', choices=['captured', 'floor-lifted'], default='floor-lifted')
    parser.add_argument('--seconds', type=float, default=60)
    parser.add_argument('--per-lp-seconds', type=float, default=3)
    parser.add_argument('--self-test', action='store_true')
    parser.add_argument('--box-width-normalization', action='store_true',
                        help='weight |beta| by max(1e-6,min(1,Thi-Tlo)); default retains historical unweighted L1')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    assert args.seconds > 0 and args.per_lp_seconds > 0
    if 'global' in args.policies and args.weighted_screen is None:
        parser.error('--policies global requires --weighted-screen')
    start = time.monotonic()
    remaining = lambda: max(0., args.seconds - (time.monotonic() - start))
    observed = json.loads(args.points.read_text())
    previous = json.loads(args.previous_audit.read_text())['secondary']['both']['records']
    radial = {r['instance']: r for r in json.loads(args.radial_screen.read_text())['results']}
    weighted = {} if args.weighted_screen is None else {
        r['instance']: r for r in json.loads(args.weighted_screen.read_text())['results']}
    records, floors = [], {}
    control = analytic_control(min(args.per_lp_seconds, remaining()),
                               args.box_width_normalization) if args.self_test else None
    for name, captures in observed.items():
        if remaining() <= .01:
            break
        stem = args.campaign / 'instances-or-high14' / name
        data = collect(stem)
        uniform_evidence = {k: radial[name][k] for k in ['duals_common_denominator', 'certificates']}
        uniform_lower, uniform_a0, uniform_mu = replay_uniform_floor(data, uniform_evidence)
        floor = Fraction(0) if args.floor == 'zero' else uniform_lower
        policies = {'uniform': ([Fraction(1)] * data['n'], uniform_mu)}
        evidence = {'uniform': uniform_evidence, 'source': data['source']}
        if name in weighted:
            wc = weighted[name]['best_certificate']
            if wc is not None:
                weighted_lower, wa0, theta, mu = replay_weighted_floor(data, wc)
                policies['global'] = (theta, mu)
                evidence['weighted'] = wc
                if args.floor == 'best':
                    floor = max(floor, weighted_lower)
        evidence['selected_floor'] = str(floor)
        floors[name] = evidence
        upper = rational(float(previous[name]['private_search']['upper']))
        if upper < floor:
            records.append({'instance': name, 'reason': 'recorded U below exact floor; no cut generated'})
            continue
        if upper == floor:
            records.append({'instance': name, 'reason': 'certified objective bracket already closed; no cut generated'})
            continue
        for mode, capture in captures.items():
            assert capture['stage'] == 'kRoot-kFirst'
            order = leader_order(stem, capture['point'])
            x = [min(Fraction(1), max(Fraction(0), rational(capture['point'][key]))) for key in order]
            availability = [1 - v for v in x]
            captured = rational(capture['dual_bound'])
            objective = max(captured, floor) if args.objective_mode == 'floor-lifted' else captured
            for policy in args.policies:
                if remaining() <= .01:
                    break
                if policy not in policies:
                    records.append({'instance': name, 'mode': mode, 'policy': policy,
                                    'reason': 'requested policy certificate unavailable'})
                    continue
                theta, mu = policies[policy]
                system = make_system(data, theta, mu, floor, upper)
                point = availability + [objective / system['scale']]
                record = {'instance': name, 'mode': mode, 'policy': policy, 'stage': capture['stage'],
                          'source': data['source'], 'leader_names': order,
                          'leader_point': list(map(str, x)), 'point': list(map(str, point)),
                          'observed_root_bound': str(captured), 'objective_coordinate': str(objective),
                          'objective_coordinate_floor_lifted': objective != captured,
                          'objective_coordinate_is_captured_follower_objective': False,
                          'normalization_weight': str(normalization_weight(system, args.box_width_normalization)),
                          'system': describe_system(system)}
                leader_violation = max([Fraction(0)] + [
                    sum(wi * xi for wi, xi in zip(w, x)) - budget
                    for w, budget in zip(data['W'], data['A'])])
                record['exact_max_leader_row_violation'] = str(leader_violation)
                record['max_leader_row_violation'] = float(leader_violation)
                if not floor <= objective <= upper:
                    record['reason'] = 'objective coordinate outside common certified box; no meaningful screen'
                else:
                    record['separation'] = separate(data, system, point, min(args.per_lp_seconds, remaining()),
                                                    args.box_width_normalization)
                records.append(record)
                print(name, mode, policy, 'z', float(objective), 'violation',
                      record.get('separation', {}).get('repaired_violation'), flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({'elapsed_seconds': time.monotonic() - start,
        'floor_mode': args.floor, 'objective_mode': args.objective_mode,
        'box_width_normalization': bool(args.box_width_normalization),
        'global_bound_evidence': floors, 'control': control, 'results': records,
        'note': 'Exact per-term residual certificates conditional on recorded guarded feasible U. '
                'Objective coordinate is a recorded bound or its floor lift, not captured p*y. '
                'No closure or native runtime claim. All failed/nonseparating records are retained.'}, indent=2) + '\n')


if __name__ == '__main__':
    main()
