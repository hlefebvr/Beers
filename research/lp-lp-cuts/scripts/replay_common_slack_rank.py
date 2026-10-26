#!/usr/bin/env python3
"""Bounded exact common-resource slack triangle check; no optimization.

Checks only the72 saved directions, their33 resource pools and103 triples.
No selector mining, subset search beyond those triples, native edits or LPs.
"""
import argparse
from fractions import Fraction as Q
from itertools import combinations
import hashlib
import json
from pathlib import Path
import prototype_slack_assisted_conic as slack
import prototype_conic_exchange as conic
from replay_floor_capped_slack import min_cover


def edge(c):
    return frozenset([('cap', c['receiver'])]+[('y', j) for j in c['donors']])


def triangle(edges):
    a, b, c = edges
    return bool(a & b and a & c and b & c and not a & b & c)


def evaluate(point, receivers, donors, resource, cap):
    a = list(map(Q, point['availability'])); y = list(map(Q, point['follower']))
    p = list(map(Q, point['raw_profits'])); b = Q(point['raw_resource_capacities'][resource])
    row = list(map(Q, point['raw_resource_matrix'][resource]))
    residual = b-sum(f*v for f, v in zip(row, y)); cap = Q(cap)
    total = sum(a[i]-y[i] for i in receivers)+sum(y[j] for j in donors)
    return {'profit': str(sum(pi*yi for pi, yi in zip(p, y))),
            'residual': str(residual), 'normalization_cap': str(cap),
            'cap_premise_holds_at_point': 0 <= residual <= cap,
            'exact_rank_violation': str(total+2*residual/cap-len(receivers)-len(donors))}


def mapped_row(point, receivers, donors, resource, cap):
    cap = Q(cap); b = Q(point['raw_resource_capacities'][resource])
    coefficients = [2*Q(f) for f in point['raw_resource_matrix'][resource]]
    for i in receivers: coefficients[i] += cap
    for j in donors: coefficients[j] -= cap
    return {'receivers': receivers, 'leader_coefficient': str(cap),
            'follower_coefficients': list(map(str, coefficients)),
            'rhs': str(2*b-cap*len(donors))}


def synthetic():
    point = {'instance': 'common-resource-slack-rank', 'stage': 'analytic',
             'raw_resource_matrix': [[2, 1, 1, 3], [1, 2, 1, 2], [1, 1, 2, 2]],
             'raw_resource_capacities': [3, '9/4', '9/4'],
             'raw_profits': ['3/2', 1, 1, '3/2'],
             'availability': ['3/4', '3/4', '3/4', 1],
             'follower': [0, '3/4', '3/4', 0]}
    certificates = [slack.direction(point, 0, {1: Q(1)}),
                    slack.direction(point, 0, {2: Q(1)}),
                    slack.direction(point, 3, {1: Q(2, 3), 2: Q(2, 3)})]
    assert all(c is not None for c in certificates)
    for c in certificates:
        slack.replay(point, c); assert slack.violation(point, c) == 0
    edges = [edge(c) for c in certificates]; assert triangle(edges)
    receivers, donors = [0, 3], [1, 2]
    evaluation = evaluate(point, receivers, donors, 0, 3)
    assert evaluation['exact_rank_violation'] == '1/4'
    row = mapped_row(point, receivers, donors, 0, 3)
    assert row['follower_coefficients'] == ['7', '-1', '-1', '9'] and row['rhs'] == '0'
    a = list(map(Q, point['availability'])); y = list(map(Q, point['follower']))
    r = Q(evaluation['residual'])/3
    assert r == Q(1, 2)
    # Any unit direction with all positive blockers would have receiver0
    # or3 and only donors1,2. Resource0 alone gives cost>=2 or3>profit3/2.
    for i in receivers:
        lower = Q(point['raw_resource_matrix'][0][i])*min(
            Q(point['raw_profits'][j])/Q(point['raw_resource_matrix'][0][j]) for j in donors)
        assert lower > Q(point['raw_profits'][i])
    # All other unit clauses contain a zero blocker. Hence all rank cuts
    # derived from the COMPLETE full-cone unit clause family also hold.
    # Plain one-resource slack rows: zero receiver/donor blockers suffice;
    # otherwise only receivers0,3 and supports drawn from{1,2} matter.
    for i in receivers:
        for size in [1, 2]:
            for D in combinations(donors, size):
                if i == 3 and size == 1:
                    # To cover retained resources1,2 from either donor
                    # needs weight>=2 and cost2>=p3=3/2, impossible strict.
                    assert max(Q(point['raw_resource_matrix'][s][3])/
                               Q(point['raw_resource_matrix'][s][D[0]]) for s in [1, 2]) >= 2
                    continue
                assert a[i]-y[i]+sum(y[j] for j in D)+r <= size+1
    # Omitting retained resource1 or2 instead leaves resource0 requiring
    # cost2/3 for receivers0/3 from donors1,2, so no profitable direction.
    for s in [1, 2]:
        activity = sum(Q(f)*v for f, v in zip(point['raw_resource_matrix'][s], y))
        assert activity == Q(point['raw_resource_capacities'][s])
    return {'point': point, 'certificates': certificates,
            'rank_evaluation': evaluation, 'mapped_row': row,
            'all_plain_slack_rows_hold_by_positive_blocker_cases': True,
            'complete_full_cone_unit_clause_family_and_its_rank_rows_hold': True,
            'maximality_tight_resources': [1, 2],
            'global_floor': '0', 'loose_valid_profit_upper': '5',
            'floor_scope': 'All leader unit boxes allowed; x=1 gives optimum0. No positive-floor strictness claim.'}


def compact_inputs(source, triangles, faces, floors, analysis):
    return {'points': source['source_points'],
            'directions': [{'instance': r['instance'], 'source_stage': r['source_point']['stage'],
                            'certificate': r['certificate']} for r in source['mined_candidates']],
            'units': [{'instance': r['point']['instance'], 'source_stage': r['point']['stage'], 'certificate': c}
                      for r in triangles['inputs']['screen']['records'] for c in r['certificates']],
            'old_rank_rows': [{'instance': r['instance'], 'rows': r['deduplicated_union_rank_rows']}
                             for r in triangles['instances']],
            'faces': faces,
            'floors': floors['context']['floors'],
            'floor_instance': floors['context']['point']['instance'],
            'slack_witnesses': [{'instance': r['instance'], 'witnesses': r['single_donor_witnesses']}
                                for r in analysis['instances']]}


def analyze(inputs):
    points = inputs['points']; lookup = {(p['instance'], p['stage']): p for p in points}
    by_instance = {p['instance']: p for p in points}; groups = {}
    for record in inputs['directions']:
        point = lookup[(record['instance'], record['source_stage'])]; c = record['certificate']
        slack.replay(point, c)
        groups.setdefault((record['instance'], c['slack_resource']), {})[edge(c)] = c
    for record in inputs['units']:
        conic.replay_certificate(lookup[(record['instance'], record['source_stage'])], record['certificate'])
    results = []; checked = 0
    for (name, resource), pool in sorted(groups.items()):
        ordered = sorted(pool, key=lambda E: sorted(E))
        for edges in combinations(ordered, 3):
            checked += 1
            if not triangle(edges): continue
            union = set().union(*edges); point = by_instance[name]
            receivers = sorted(i for kind, i in union if kind == 'cap')
            donors = sorted(i for kind, i in union if kind == 'y')
            b = Q(point['raw_resource_capacities'][resource])
            old = next(r['rows'] for r in inputs['old_rank_rows'] if r['instance'] == name)
            contained_units = [r['certificate'] for r in inputs['units'] if r['instance'] == name
                               and edge(r['certificate']) <= union]
            contained_ranks = [r for r in old if
                {('cap', i) for i in r['receivers']} | {('y', j) for j in r['donors']} <= union]
            evaluations = []
            candidate_points = [(p['stage'], p) for p in points if p['instance'] == name]
            if name == inputs['floor_instance']:
                for label, w in inputs['faces']['witnesses'].items():
                    candidate_points.append(('rank-face:'+label, dict(point, availability=w['availability'], follower=w['follower'])))
            for record in inputs['slack_witnesses']:
                if record['instance'] != name: continue
                for w in record['witnesses']:
                    label = 'slack-face:'+str(w['receiver'])+'-'+','.join(map(str, w['donors']))
                    candidate_points.append((label, dict(point, availability=w['availability'], follower=w['follower'])))
            caps = [('plain', b, None)]
            cap_proofs = {}
            if name == inputs['floor_instance']:
                for label, floor in inputs['floors'].items():
                    proof = min_cover(point['raw_resource_matrix'][resource], point['raw_profits'], Q(floor))
                    M = b-Q(proof['exact_resource_minimum']); assert 0 < M <= b
                    caps.append((label, M, Q(floor))); cap_proofs[label] = proof
            for label, p in candidate_points:
                values = []
                for cap_label, M, floor in caps:
                    record = evaluate(p, receivers, donors, resource, M)
                    record.update({'cap_label': cap_label, 'floor_premise_holds_at_point':
                                   floor is None or Q(record['profit']) >= floor})
                    values.append(record)
                evaluations.append({'point': label, 'values': values})
            results.append({'instance': name, 'resource': resource, 'receivers': receivers, 'donors': donors,
                'typed_edges': [[list(t) for t in sorted(E)] for E in edges],
                'certificates': [pool[E] for E in edges], 'zero_rank': 2,
                'row': mapped_row(point, receivers, donors, resource, b),
                'cap_proofs': cap_proofs, 'evaluations': evaluations,
                'contained_old_units': contained_units, 'contained_old_rank_rows': contained_ranks,
                'dominance_scope': 'Containment plus global unit boxes only; no general polyhedral implication test.'})
    return {'directions_replayed': len(inputs['directions']), 'unit_directions_replayed': len(inputs['units']),
            'resource_groups': len(groups), 'triples_checked': checked, 'triangles': results,
            'lp_solves': 0}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ['screen', 'triangle-screen', 'rank-faces', 'floor-caps', 'slack-analysis', 'output', 'replay']:
        p.add_argument('--'+name, type=Path)
    a = p.parse_args()
    if a.replay:
        result = json.loads(a.replay.read_text())
        assert synthetic() == result['synthetic']
        assert analyze(result['inputs']) == result['analysis']
        print(json.dumps({'replayed': True, **{k: v for k, v in result['analysis'].items() if k != 'triangles'},
                          'same_resource_triangles': len(result['analysis']['triangles'])})); return
    assert all([a.screen, a.triangle_screen, a.rank_faces, a.floor_caps, a.slack_analysis, a.output])
    paths = [a.screen, a.triangle_screen, a.rank_faces, a.floor_caps, a.slack_analysis]
    loaded = [json.loads(path.read_text()) for path in paths]
    inputs = compact_inputs(*loaded); analysis = analyze(inputs)
    result = {'synthetic': synthetic(), 'inputs': inputs, 'analysis': analysis,
              'source_hashes': {str(path): hashlib.sha256(path.read_bytes()).hexdigest() for path in paths},
              'note': 'Bounded exact saved-pool screen only; no LP/native timing/novelty claim.'}
    a.output.parent.mkdir(parents=True, exist_ok=True); a.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({**{k: v for k, v in analysis.items() if k != 'triangles'},
                      'same_resource_triangles': len(analysis['triangles'])}))


if __name__ == '__main__': main()
