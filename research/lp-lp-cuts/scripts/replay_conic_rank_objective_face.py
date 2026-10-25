#!/usr/bin/env python3
"""Exact algebra only: conic rank witnesses on objective/maximality faces.

No LP or numerical package is used. Free coordinates are filled by bounded
coordinate increases; two points on one resource equality are interpolated.
"""
import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

import analyze_conic_triangle_rank as rank
import prototype_conic_exchange as conic


def fill(context, seed, mode):
    point = context['point']; a = list(map(Q, seed['availability']))
    y = list(map(Q, seed['follower'])); F = point['raw_resource_matrix']
    B = point['raw_resource_capacities']; p = point['raw_profits']
    frozen = set(context['rank_row']['receivers']+context['rank_row']['donors'])
    free = [i for i in range(len(y)) if i not in frozen]
    if mode == 'low_profit_resource9':
        y = [v if i in frozen else Q(0) for i, v in enumerate(y)]
        order = sorted(free, key=lambda i: (Q(p[i], F[9][i]), i))
    else:
        assert mode == 'high_profit'
        order = sorted(free, key=lambda i: (-p[i], i))
    current = dict(point, availability=list(map(str, a)), follower=list(map(str, y)))
    assert all(rank.common_checks(current, context['common']).values())
    residual = [Q(b)-sum(f*v for f, v in zip(row, y)) for row, b in zip(F, B)]
    slack = [-conic.violation(current, c) for c in context['unit_certificates']]
    assert all(v >= 0 for v in slack)
    steps = []
    for i in order:
        coefficients = [int(i in c['donors'])-int(i == c['receiver'])
                        for c in context['unit_certificates']]
        room = min([a[i]-y[i]]+[v/row[i] for row, v in zip(F, residual) if row[i]]+
                   [v/c for v, c in zip(slack, coefficients) if c > 0])
        assert room >= 0
        if not room:
            continue
        y[i] += room; steps.append([i, str(room)])
        residual = [v-row[i]*room for row, v in zip(F, residual)]
        slack = [v-c*room for v, c in zip(slack, coefficients)]
    return {'availability': list(map(str, a)), 'follower': list(map(str, y)),
            'coordinate_fill_mode': mode, 'coordinate_steps': steps}


def checks(context, witness):
    point = dict(context['point'], availability=witness['availability'], follower=witness['follower'])
    a = list(map(Q, point['availability'])); y = list(map(Q, point['follower']))
    p = point['raw_profits']; profit = sum(pp*yy for pp, yy in zip(p, y))
    F = point['raw_resource_matrix']; B = point['raw_resource_capacities']
    tight = [i for i, (row, b) in enumerate(zip(F, B)) if sum(f*v for f, v in zip(row, y)) == b]
    violations = [conic.violation(point, c) for c in context['unit_certificates']]
    R = context['rank_row']['receivers']; D = context['rank_row']['donors']
    theta = min([Q(1)]+[Q(b)/sum(f*v for f, v in zip(row, a))
                        for row, b in zip(F, B)])
    radial_value = theta*sum(pp*aa for pp, aa in zip(p, a))
    return {'common_linear_domain': rank.common_checks(point, context['common']),
            'stored_unit_row_count': len(violations),
            'all_stored_units_satisfied': all(v <= 0 for v in violations),
            'max_stored_unit_exact_violation': str(max(violations)),
            'rank_exact_violation': str(rank.exact_violation(point, R, D)),
            'profit': str(profit), 'tight_raw_resource_indices': tight,
            'maximality_union_satisfied': y == a or bool(tight),
            'uniform_global_floor_satisfied': profit >= Q(context['uniform_floor']),
            'weighted_global_floor_satisfied': profit >= Q(context['weighted_floor']),
            'recorded_reference_cutoff_satisfied': profit <= Q(context['recorded_reference_upper']),
            'pointwise_uniform_radial_value': str(radial_value),
            'pointwise_uniform_radial_condition_satisfied': profit >= radial_value}


def generate(context, seed):
    low = fill(context, seed, 'low_profit_resource9'); high = fill(context, seed, 'high_profit')
    low['checks'] = checks(context, low); high['checks'] = checks(context, high)
    assert 9 in low['checks']['tight_raw_resource_indices'] and 9 in high['checks']['tight_raw_resource_indices']
    lo, hi = Q(low['checks']['profit']), Q(high['checks']['profit'])
    witnesses = {'low': low, 'high': high}
    for target in (Q(26000), Q(26400)):
        assert lo < target < hi
        weight = (target-lo)/(hi-lo)
        y = [(1-weight)*Q(v)+weight*Q(w) for v, w in zip(low['follower'], high['follower'])]
        witness = {'availability': low['availability'], 'follower': list(map(str, y)),
                   'target_profit': str(target), 'high_endpoint_weight': str(weight)}
        witness['checks'] = checks(context, witness)
        assert Q(witness['checks']['profit']) == target
        assert Q(witness['checks']['rank_exact_violation']) == Q(1, 2)
        assert all(witness['checks'][k] for k in ('all_stored_units_satisfied',
            'maximality_union_satisfied', 'uniform_global_floor_satisfied',
            'weighted_global_floor_satisfied', 'recorded_reference_cutoff_satisfied'))
        assert all(witness['checks']['common_linear_domain'].values())
        witnesses['objective_'+str(target)] = witness
    return witnesses


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('rank-screen', 'radial-screen', 'weighted-screen', 'output', 'replay'):
        parser.add_argument('--'+name, type=Path)
    args = parser.parse_args()
    if args.replay:
        result = json.loads(args.replay.read_text()); context = result['context']
        for c in context['unit_certificates']:
            assert conic.replay_direction(context['point'], c) > 0
        assert rank.triangle_proof(context['rank_row']['certificates']) == context['rank_row']['proof']
        assert generate(context, result['seed']) == result['witnesses']
        print(json.dumps({'exact_witnesses_replayed': len(result['witnesses']),
                          'objective_faces': [26000, 26400], 'rank_violation': '1/2', 'lp_solves': 0}))
        return
    assert args.rank_screen and args.radial_screen and args.weighted_screen and args.output
    source = json.loads(args.rank_screen.read_text())
    instance = next(r for r in source['instances'] if r['instance'] == 'OR30x100-0.50_6.dat-50')
    row = next(r for r in instance['deduplicated_union_rank_rows'] if r['receivers'] == [28, 46, 54])
    seed = next(w for w in row['donor_decrease_witnesses'] if w['decreased_donors'] == [26, 30, 55])
    records = [r for r in source['inputs']['screen']['records'] if r['point']['instance'] == instance['instance']]
    for record in source['inputs']['screen']['records']:
        for c in record['certificates']:
            conic.replay_certificate(record['point'], c)
    original = next(r['point'] for r in records if r['point']['stage'] == seed['source_stage'])
    fields = ('instance', 'stage', 'raw_resource_matrix', 'raw_resource_capacities',
              'raw_profits', 'availability', 'follower', 'follower_names')
    radial = next(r for r in json.loads(args.radial_screen.read_text())['results'] if r['instance'] == instance['instance'])
    weighted = next(r for r in json.loads(args.weighted_screen.read_text())['results'] if r['instance'] == instance['instance'])
    context = {'point': {k: original[k] for k in fields}, 'rank_row': row,
        'common': source['inputs']['common'][instance['instance']],
        'unit_certificates': [c for r in records for c in r['certificates']],
        'uniform_floor': radial['certified_radial_lower'],
        'weighted_floor': weighted['best_certificate']['guarantee'],
        'recorded_reference_upper': str(radial['reference_upper'])}
    result = {'lp_solves': 0, 'context': context, 'seed': seed,
        'source_hashes': {str(path): hashlib.sha256(path.read_bytes()).hexdigest()
                          for path in (args.rank_screen, args.radial_screen, args.weighted_screen)},
        'witnesses': generate(context, seed)}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({key: float(Q(w['checks']['profit'])) for key, w in result['witnesses'].items()}))


if __name__ == '__main__':
    main()
