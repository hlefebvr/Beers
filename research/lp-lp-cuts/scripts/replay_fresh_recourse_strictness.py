#!/usr/bin/env python3
"""Exact feasible witnesses beyond ALL diagonal rows; ZERO optimization.

Uses already computed diagonal duals and recourse policies. Repairs the old/
private leader toward availability1, then scales the feasible finite-step
follower policy to profit between diagonal upper and the published affine row.
No claim about native SD/ordinary cuts or the whole previous profile.
"""
from fractions import Fraction as Q
import argparse
import hashlib
import json
from pathlib import Path


def witness(data, point, affine_result, diagonal_result):
    n = data['n']; p = list(map(Q, data['p'])); F = [list(map(Q, row)) for row in data['F']]
    b = list(map(Q, data['B'])); W = [list(map(Q, row)) for row in data['W']]
    B = list(map(Q, data['A'])); names = data['follower_names']; partners = data['gate_partner_names']
    a0 = [1 - Q(point['point'][name]) for name in partners]
    a = [max(Q(0), min(Q(1), aa)) for aa in a0]
    c = [sum(w) - cap for w, cap in zip(W, B)]
    eps = Q(0)
    for w, lower in zip(W, c):
        load = sum(x * aa for x, aa in zip(w, a))
        if load < lower:
            assert sum(w) > load
            eps = max(eps, (lower - load) / (sum(w) - load))
    scale = 1 << 40
    eps = Q(-((-eps.numerator * scale) // eps.denominator), scale)
    assert 0 <= eps <= 1
    a = [aa + eps * (1 - aa) for aa in a]
    assert all(0 <= aa <= 1 for aa in a)
    assert all(sum(x * aa for x, aa in zip(w, a)) >= lower for w, lower in zip(W, c))
    q = list(map(Q, affine_result['proof']['q']))
    assert len(q) == n and all(0 <= qq <= 1 for qq in q)
    assert all(sum(x * qq for x, qq in zip(f, q)) <= cap for f, cap in zip(F, b))
    # Donor-free receiver is the unique zero q coordinate chosen by the source;
    # use its explicit saved index, never infer it from a numeric q pattern.
    receiver = affine_result['_receiver_for_replay']
    base = [qq * aa for qq, aa in zip(q, a)]
    step = (1 - q[receiver]) * a[receiver]
    for f, cap in zip(F, b):
        if f[receiver] > 0:
            step = min(step, (cap - sum(x * yy for x, yy in zip(f, base))) / f[receiver])
    assert step >= 0
    feasible = base.copy(); feasible[receiver] += step
    value = sum(pp * yy for pp, yy in zip(p, feasible))
    lam = [max(Q(0), Q(x)) for x in diagonal_result['proof']['resource_multipliers']]
    upper = sum(cap * x for cap, x in zip(b, lam))
    upper += sum(max(Q(0), p[j] * a[j] - sum(f[j] * x for f, x in zip(F, lam))) for j in range(n))
    row = affine_result['original_row']; x = dict(zip(partners, [1 - aa for aa in a]))
    demand = Q(row['lower']) - sum(Q(v) * x[name] for name, v in row['coefficients'].items() if name in x)
    assert all(Q(row['coefficients'].get(name, 0)) == pp for name, pp in zip(names, p))
    assert value >= demand > upper >= 0
    target = (upper + demand) / 2
    y = [yy * target / value for yy in feasible]
    assert all(0 <= yy <= aa for yy, aa in zip(y, a))
    assert all(sum(fj * yy for fj, yy in zip(f, y)) <= cap for f, cap in zip(F, b))
    profit = sum(pp * yy for pp, yy in zip(p, y)); assert profit == target > upper
    violation = demand - profit; assert violation > 0
    return {'availability': list(map(str, a)), 'follower': list(map(str, y)),
            'leader_repair_mixture_with_one': str(eps),
            'exact_diagonal_family_upper': str(upper), 'exact_published_affine_demand': str(demand),
            'exact_feasible_recourse_policy_value': str(value), 'exact_witness_profit': str(profit),
            'exact_affine_violation': str(violation),
            'proof': 'genuine primalP; all diagonal policies <= certified dualupper < witnessprofit < affine demand',
            'scope_excludes': 'native dual/SD/ordinary cuts and other old optimality cut families'}


def generate(folder):
    fresh_path = folder / 'fresh-recourse-diagonal-screen.json'
    old_path = folder / 'old-four-affine-diagonal-upper.json'
    fresh = json.loads(fresh_path.read_text()); old = json.loads(old_path.read_text()); records = []
    for r in fresh['records']:
        for attempt in r['affine_attempts']:
            if not attempt['comparison'].get('certified_above_diagonal_by_1e_6'):
                continue
            result = dict(attempt['result'], _receiver_for_replay=attempt['source']['receiver'])
            records.append({'scope': fresh['profile'], 'instance': r['instance'],
                            'receiver': attempt['source']['follower_name'],
                            'witness': witness(r['data'], r['saved_private_point'], result, r['diagonal'])})
    for r in old['records']:
        receiver = r['data']['follower_names'].index(r['receiver'])
        result = dict(r['old_affine_result'], _receiver_for_replay=receiver)
        records.append({'scope': 'old saved observation', 'instance': r['instance'], 'stage': r['stage'],
                        'receiver': r['receiver'],
                        'witness': witness(r['data'], r['saved_old_point'], result, r['diagonal'])})
    return {'lp_calls': 0, 'input_sha256': {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in (fresh_path, old_path)},
            'fresh_witnesses': 2, 'old_witnesses': 4, 'records': records}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=Path('research/lp-lp-cuts/results'))
    parser.add_argument('--output', type=Path, default=Path('research/lp-lp-cuts/results/fresh-recourse-strictness.json'))
    parser.add_argument('--replay', type=Path); args = parser.parse_args()
    result = generate(args.results)
    if args.replay:
        assert json.loads(args.replay.read_text()) == result
    else:
        args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'lp_calls': 0, 'fresh_witnesses': 2, 'old_witnesses': 4,
                      'violations': [float(Q(r['witness']['exact_affine_violation'])) for r in result['records']]}))


if __name__ == '__main__':
    main()
