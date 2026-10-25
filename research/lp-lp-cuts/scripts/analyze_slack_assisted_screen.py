#!/usr/bin/env python3
"""Exact source-only post-screen analysis and four fixed primal fill controls."""
import argparse
from collections import Counter
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

import analyze_conic_triangle_rank as rank
import prototype_conic_exchange as conic
import prototype_slack_assisted_conic as slack
import replay_conic_rank_objective_face as fill


def classify(point, certificate, units):
    i = certificate['receiver']; D = certificate['donors']; p = point['raw_profits']
    row_bounds = [Q(row[i])*min(Q(p[j], row[j]) for j in D)
                  for row in point['raw_resource_matrix']]
    bound = max(row_bounds); s = row_bounds.index(bound)
    dominated = any(c['receiver'] == i and set(c['donors']) <= set(D) for c in units)
    return {'known_full_unit_support_subset': dominated,
            'full_cone_cost_row_lower_bound': str(bound), 'lower_bound_resource': s,
            'same_support_full_cone_impossible_by_resource_bound': bound >= Q(p[i]),
            'emitted_nonzero_count': 1+sum(Q(v) != 0 for v in certificate['follower_coefficients'])}


def check_witness(point, data, units, certificate, floors, upper):
    y = list(map(Q, point['follower'])); a = list(map(Q, point['availability']))
    p = point['raw_profits']; F = point['raw_resource_matrix']; B = point['raw_resource_capacities']
    profit = sum(Q(pp)*yy for pp, yy in zip(p, y))
    theta = min([Q(1)]+[Q(b)/sum(Q(f)*aa for f, aa in zip(row, a)) for row, b in zip(F, B)])
    policy = theta*sum(Q(pp)*aa for pp, aa in zip(p, a))
    tight = [s for s, (row, b) in enumerate(zip(F, B)) if sum(Q(f)*yy for f, yy in zip(row, y)) == b]
    violations = [conic.violation(point, c) for c in units]
    return {'common_linear_domain': rank.common_checks(point, data),
            'stored_full_unit_count': len(units), 'all_stored_full_units_satisfied': all(v <= 0 for v in violations),
            'max_stored_full_unit_exact_violation': str(max(violations)),
            'profit': str(profit), 'uniform_floor': str(floors[0]), 'weighted_floor': str(floors[1]),
            'uniform_floor_satisfied': profit >= floors[0], 'weighted_floor_satisfied': profit >= floors[1],
            'recorded_reference_upper': str(upper), 'reference_cutoff_satisfied': profit <= upper,
            'tight_raw_resources': tight, 'maximality_union_satisfied': y == a or bool(tight),
            'slack_cut_exact_violation': str(slack.violation(point, certificate)),
            'pointwise_uniform_radial_value': str(policy), 'pointwise_uniform_radial_condition_satisfied': profit >= policy}


def analyze(inputs):
    source = inputs['conic']; common = inputs['common']; mined = inputs['mined']; output = []
    names = sorted({r['point']['instance'] for r in source['records']})
    for name in names:
        records = [r for r in source['records'] if r['point']['instance'] == name]
        units = [c for r in records for c in r['certificates']]
        for r in records:
            for c in r['certificates']:
                conic.replay_certificate(r['point'], c)
        candidates = [r for r in mined if r['instance'] == name]; classified = []; witnesses = []
        for record in candidates:
            point = next(r['point'] for r in records if r['point']['stage'] == record['source_stage'])
            c = record['certificate']; slack.replay(point, c)
            classified.append({'receiver': c['receiver'], 'donors': c['donors'], 'resource': c['slack_resource'],
                               **classify(point, c, units)})
            if len(c['donors']) != 1:
                continue
            context = {'point': point, 'common': common[name], 'unit_certificates': units,
                       'rank_row': {'receivers': [c['receiver']], 'donors': c['donors']}}
            seed = rank.repaired_baseline(point, common[name])
            # Only four fixed controls, with one predeclared fill order each.
            witness = fill.fill(context, seed, 'low_profit_resource9')
            new_point = dict(point, availability=witness['availability'], follower=witness['follower'])
            floors = tuple(map(Q, inputs['floors'][name])); upper = Q(inputs['uppers'][name])
            checks = check_witness(new_point, common[name], units, c, floors, upper)
            witnesses.append({'receiver': c['receiver'], 'donors': c['donors'], 'slack_resource': c['slack_resource'],
                'certificate': c, 'source_stage': point['stage'], 'availability': witness['availability'],
                'follower': witness['follower'], 'coordinate_steps': witness['coordinate_steps'], 'checks': checks})
        evaluations = []
        for r in records:
            point = r['point']; values = [slack.violation(point, c['certificate']) for c in candidates]
            scores = [Q(c['certificate']['leader_coefficient'])*v /
                      (abs(Q(c['certificate']['leader_coefficient']))+
                       sum(abs(Q(q)) for q in c['certificate']['follower_coefficients']))
                      for c, v in zip(candidates, values)]
            full_values = [conic.violation(point, c)/Q(len(c['donors'])+2) for c in units]
            evaluations.append({'stage': point['stage'], 'violated_slack_rows': sum(v > Q(1, 1000000) for v in values),
                'max_slack_blocker_violation': str(max(values)),
                'max_slack_row_l1_normalized_violation': str(max(scores)),
                'max_full_unit_l1_normalized_violation': str(max(full_values))})
        output.append({'instance': name, 'candidate_count': len(candidates),
            'support_sizes': dict(sorted(Counter(str(len(c['certificate']['donors'])) for c in candidates).items())),
            'point_evaluations': evaluations, 'candidate_classifications': classified, 'single_donor_witnesses': witnesses})
    return output


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('mined-screen', 'rank-screen', 'radial-screen', 'weighted-screen', 'output', 'replay'):
        p.add_argument('--'+name, type=Path)
    args = p.parse_args()
    if args.replay:
        result = json.loads(args.replay.read_text()); assert analyze(result['inputs']) == result['instances']
        print(json.dumps({'candidates_replayed': len(result['inputs']['mined']),
            'fixed_witnesses_replayed': sum(len(i['single_donor_witnesses']) for i in result['instances']), 'lp_solves': 0}))
        return
    assert all((args.mined_screen, args.rank_screen, args.radial_screen, args.weighted_screen, args.output))
    mined = json.loads(args.mined_screen.read_text()); source = json.loads(args.rank_screen.read_text())
    radial = {r['instance']: r for r in json.loads(args.radial_screen.read_text())['results']}
    weighted = {r['instance']: r for r in json.loads(args.weighted_screen.read_text())['results']}
    names = source['inputs']['common']
    inputs = {'conic': source['inputs']['screen'], 'common': source['inputs']['common'],
        'mined': [{'instance': r['instance'], 'source_stage': r['source_point']['stage'],
                   'certificate': r['certificate']} for r in mined['mined_candidates']],
        'floors': {n: [radial[n]['certified_radial_lower'], weighted[n]['best_certificate']['guarantee']] for n in names},
        'uppers': {n: str(radial[n]['reference_upper']) for n in names}}
    result = {'lp_solves': 0, 'inputs': inputs, 'instances': analyze(inputs),
        'source_hashes': {str(path): hashlib.sha256(path.read_bytes()).hexdigest() for path in
                          (args.mined_screen, args.rank_screen, args.radial_screen, args.weighted_screen)}}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'candidates': len(inputs['mined']),
                      'fixed_witnesses': sum(len(i['single_donor_witnesses']) for i in result['instances']), 'lp_solves': 0}))


if __name__ == '__main__':
    main()
