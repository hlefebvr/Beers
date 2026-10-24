#!/usr/bin/env python3
"""Replay objective-lifted radial cut certificates exactly, with zero LP calls.

The stored U remains an explicit guarded-feasible-upper premise. Replay
verifies the global lower bound, theta-specific denominator bounds, every
multi-row disjunct, exact point violation and original-column delivery.
"""
import argparse
import json
from fractions import Fraction
from pathlib import Path

from prototype_multiresource_price import collect
from prototype_radial_value_cglp import (make_system, describe_system,
    replay_uniform_floor, replay_weighted_floor)


def replay_cut(data, system, point, cut):
    assert cut['status'] == 0
    n, m, dimension = data['n'], len(data['W']), data['n'] + 1
    gamma = [Fraction(v) for v in cut['gamma']] + [Fraction(cut['beta'])]
    assert len(gamma) == dimension
    q = cut['dual_common_denominator']
    assert isinstance(q, int) and q > 0
    certs = cut['term_certificates']
    assert len(certs) == len(system['terms']) == len(data['F']) + 1
    lowers = []
    for term, cert in zip(system['terms'], certs):
        block = m + 2 * dimension + len(term)
        nums, seen = [0] * block, set()
        for i, value in cert['multiplier_nums']:
            assert isinstance(i, int) and 0 <= i < block and i not in seen
            assert isinstance(value, int) and value >= 0
            nums[i] = value
            seen.add(i)
        values = [Fraction(v, q) for v in nums]
        mu = values[:m]
        up, down = values[m:m + dimension], values[m + dimension:m + 2 * dimension]
        tau = values[m + 2 * dimension:]
        constant = sum(c * v for c, v in zip(system['c'], mu))
        constant -= sum(u * v for u, v in zip(system['box_hi'], up))
        constant += sum(lo * v for lo, v in zip(system['box_lo'], down))
        constant -= sum(h * v for (g, h), v in zip(term, tau))
        residual = []
        for i in range(dimension):
            e = gamma[i] + up[i] - down[i]
            if i < n:
                e -= sum(w[i] * v for w, v in zip(data['W'], mu))
            e += sum(g[i] * v for (g, h), v in zip(term, tau))
            residual.append(e)
        bound = constant + sum(min(e * lo, e * hi) for e, lo, hi in
                               zip(residual, system['box_lo'], system['box_hi']))
        assert bound == Fraction(cert['term_lower'])
        lowers.append(bound)
    delta = min(lowers)
    assert delta == Fraction(cut['delta'])
    violation = delta - sum(g * v for g, v in zip(gamma, point))
    assert violation == Fraction(cut['exact_repaired_violation'])
    delivery = cut['original_delivery']
    assert [Fraction(v) for v in delivery['leader_coefficients']] == [-g for g in gamma[:-1]]
    assert [Fraction(v) for v in delivery['follower_coefficients']] == [
        gamma[-1] * p / system['scale'] for p in data['p']]
    assert Fraction(delivery['rhs']) == delta - sum(gamma[:-1])
    return len(lowers)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--screen', type=Path, required=True)
    parser.add_argument('--instance-dir', type=Path, required=True)
    args = parser.parse_args()
    screen = json.loads(args.screen.read_text())
    models, verified_floors = {}, {}
    for name, evidence in screen['global_bound_evidence'].items():
        data = collect(args.instance_dir / name)
        assert all(data['source'][key] == evidence['source'][key]
                   for key in ['mps_sha256', 'aux_sha256'])
        uniform, a0, mu = replay_uniform_floor(data, evidence['uniform'])
        floor = Fraction(0) if screen['floor_mode'] == 'zero' else uniform
        if 'weighted' in evidence:
            weighted, wa0, theta, wmu = replay_weighted_floor(data, evidence['weighted'])
            if screen['floor_mode'] == 'best':
                floor = max(floor, weighted)
        assert floor == Fraction(evidence['selected_floor'])
        models[name], verified_floors[name] = data, floor
    cuts = terms = separating = 0
    if screen.get('control') is not None:
        control = screen['control']
        data = {'n': 1, 'p': [1], 'W': [[1]], 'A': [Fraction(1, 10)], 'F': [[1]], 'B': [2]}
        system = make_system(data, [Fraction(1)], [Fraction(1)], Fraction(9, 10), Fraction(1))
        assert control['system'] == describe_system(system)
        point = [Fraction(v) for v in control['point']]
        assert point == [Fraction(1), Fraction(9, 10)]
        terms += replay_cut(data, system, point, control['separation'])
        assert Fraction(control['separation']['exact_repaired_violation']) > Fraction(49, 1000)
        cuts += 1
        separating += 1
    for row in screen['results']:
        if 'system' not in row:
            continue
        data = models[row['instance']]
        assert all(data['source'][key] == row['source'][key]
                   for key in ['mps_sha256', 'aux_sha256'])
        description = row['system']
        lower, upper = Fraction(description['lower']), Fraction(description['upper'])
        assert lower == verified_floors[row['instance']]
        theta = [Fraction(v) for v in description['theta']]
        mu = [Fraction(v) for v in description['availability_mu']]
        system = make_system(data, theta, mu, lower, upper)
        assert description == describe_system(system)
        point = [Fraction(v) for v in row['point']]
        x = [Fraction(v) for v in row['leader_point']]
        assert point[:-1] == [1 - v for v in x] and all(0 <= v <= 1 for v in x)
        assert point[-1] * system['scale'] == Fraction(row['objective_coordinate'])
        cut = row.get('separation')
        if cut is None or cut['status'] != 0:
            continue
        assert lower <= Fraction(row['objective_coordinate']) <= upper
        terms += replay_cut(data, system, point, cut)
        separating += Fraction(cut['exact_repaired_violation']) > 0
        cuts += 1
    print(json.dumps({'global_floors_replayed': len(verified_floors), 'cuts_replayed': cuts,
                      'separating_cuts': separating, 'terms_replayed': terms,
                      'all_exact_checks_pass': True, 'lp_solves': 0,
                      'upper_bound_premise': 'recorded guarded feasible U; not recertified here'}))


if __name__ == '__main__':
    main()
