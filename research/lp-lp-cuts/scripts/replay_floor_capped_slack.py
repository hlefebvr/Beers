#!/usr/bin/env python3
"""Two fixed slack rows with certified-profit-floor residual caps; no LPs."""
import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

import prototype_slack_assisted_conic as slack


def min_cover(row, profit, floor):
    row = list(map(Q, row)); profit = list(map(Q, profit))
    assert 0 <= floor <= sum(profit) and all(p > 0 for p in profit)
    order = sorted(range(len(profit)), key=lambda j: (row[j]/profit[j], j))
    y = [Q(0)]*len(profit); remaining = floor; multiplier = Q(0)
    for j in order:
        if remaining == 0:
            break
        y[j] = min(Q(1), remaining/profit[j]); remaining -= profit[j]*y[j]
        multiplier = row[j]/profit[j]
    assert remaining == 0
    primal = sum(Q(f)*v for f, v in zip(row, y))
    dual = multiplier*floor-sum(max(Q(0), multiplier*p-Q(f)) for p, f in zip(profit, row))
    assert primal == dual
    return {'greedy_order': order, 'primal_y': list(map(str, y)),
            'profit_floor': str(floor), 'dual_multiplier': str(multiplier),
            'exact_resource_minimum': str(dual)}


def analytic_strictness():
    control = slack.synthetic(); point = dict(control['point'], follower=['3/8', '7/8'])
    proof = min_cover(point['raw_resource_matrix'][0], point['raw_profits'], Q(1))
    assert proof['exact_resource_minimum'] == '1'
    y = list(map(Q, point['follower'])); residual = 4-3*y[0]-y[1]
    assert y[0]+3*y[1] == 3 and Q(3, 2)*y[0]+y[1] == Q(23, 16)
    assert slack.violation(point, control['certificate']) == 0
    strengthened = 1-y[0]+y[1]+residual/3-2
    assert strengthened == Q(1, 6)
    return {'point': point, 'global_floor': '1', 'min_cover_proof': proof,
            'residual_cap': '3', 'ordinary_slack_conflict_at_equality': True,
            'maximality_tight_resource': 1, 'follower_profit': '23/16',
            'strengthened_exact_violation': '1/6',
            'strengthened_row': '3*x0+6*y0-2*y1>=1',
            'floor_validity_source': 'Replayed analytic leader-simplex primal/dual certificates.'}


def generate(context):
    point = context['point']; F = point['raw_resource_matrix']; p = point['raw_profits']
    B = point['raw_resource_capacities']; result = []
    for control in context['controls']:
        certificate = control['certificate']; slack.replay(point, certificate)
        i = certificate['receiver']; D = certificate['donors']; s = certificate['slack_resource']; b = Q(B[s])
        row_result = {'receiver': i, 'donors': D, 'slack_resource': s, 'floors': []}
        for name, value in context['floors'].items():
            L = Q(value); proof = min_cover(F[s], p, L); minimum = Q(proof['exact_resource_minimum'])
            M = b-minimum; assert 0 < M <= b
            coefficients = list(map(Q, F[s])); coefficients[i] += M
            for j in D:
                coefficients[j] -= M
            row = {'leader_coefficient': str(M), 'follower_coefficients': list(map(str, coefficients)),
                   'rhs': str(b-M*len(D))}
            emitted = slack.binary_row(row)
            assert Q(emitted['leader_coefficient']) >= M and Q(emitted['rhs']) <= Q(row['rhs'])
            assert all(Q(v) >= c for v, c in zip(emitted['follower_coefficients'], coefficients))
            evaluations = []
            witnesses = {'own_fixed_control': control, **context['rank_witnesses']}
            for label, witness in witnesses.items():
                a = list(map(Q, witness['availability'])); y = list(map(Q, witness['follower']))
                profit = sum(Q(pp)*yy for pp, yy in zip(p, y)); assert profit >= L
                residual = b-sum(Q(f)*yy for f, yy in zip(F[s], y)); assert 0 <= residual <= M
                cap_donors = a[i]-y[i]+sum(y[j] for j in D)-len(D)-1
                original = cap_donors+residual/b; strengthened = cap_donors+residual/M
                assert strengthened >= original
                activity = M*(1-a[i])+sum(c*yy for c, yy in zip(coefficients, y))
                assert Q(row['rhs'])-activity == M*strengthened
                evaluations.append({'witness': label, 'profit': str(profit),
                    'original_exact_violation': str(original), 'strengthened_exact_violation': str(strengthened),
                    'exact_violation_improvement': str(strengthened-original)})
            row_result['floors'].append({'name': name, 'min_cover_proof': proof,
                'residual_cap': str(M), 'original_residual_cap': str(b),
                'exact_residual_rescaling': str(b/M), 'row': row,
                'outward_binary_row': emitted, 'evaluations': evaluations})
        result.append(row_result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('slack-analysis', 'rank-witnesses', 'output', 'replay'):
        parser.add_argument('--'+name, type=Path)
    args = parser.parse_args()
    if args.replay:
        result = json.loads(args.replay.read_text())
        assert generate(result['context']) == result['fixed_rows']
        assert analytic_strictness() == result['analytic_strictness']
        print(json.dumps({'fixed_rows_replayed': 2, 'floor_variants': 4,
                          'fixed_evaluations': 20, 'analytic_strictness_replayed': True, 'lp_solves': 0}))
        return
    assert args.slack_analysis and args.rank_witnesses and args.output
    analysis = json.loads(args.slack_analysis.read_text()); rank = json.loads(args.rank_witnesses.read_text())
    instance = next(i for i in analysis['instances'] if i['instance'] == 'OR30x100-0.50_6.dat-50')
    point = next(r['point'] for r in analysis['inputs']['conic']['records'] if r['point']['instance'] == instance['instance'])
    fields = ('instance', 'raw_resource_matrix', 'raw_resource_capacities', 'raw_profits', 'availability', 'follower')
    context = {'point': {k: point[k] for k in fields}, 'controls': instance['single_donor_witnesses'],
        'floors': dict(zip(('uniform_certified_global_floor', 'weighted_certified_global_floor'),
                          analysis['inputs']['floors'][instance['instance']])),
        'rank_witnesses': {name: {'availability': w['availability'], 'follower': w['follower']}
                           for name, w in rank['witnesses'].items()},
        'floor_validity_premise': 'Existing exact globally certified radial bounds; inherited premise, not recertified here.'}
    assert len(context['controls']) == 2
    result = {'lp_solves': 0, 'context': context, 'fixed_rows': generate(context),
        'analytic_strictness': analytic_strictness(),
        'source_hashes': {str(path): hashlib.sha256(path.read_bytes()).hexdigest()
                          for path in (args.slack_analysis, args.rank_witnesses)}}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'fixed_rows': 2, 'floor_variants': 4, 'fixed_evaluations': 20, 'lp_solves': 0}))


if __name__ == '__main__':
    main()
