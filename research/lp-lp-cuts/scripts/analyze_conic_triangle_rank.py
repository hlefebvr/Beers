#!/usr/bin/env python3
"""No-LP rank-two strengthening of three intersecting conic zero clauses."""
import argparse
from collections import Counter
from fractions import Fraction as Q
import hashlib
from itertools import combinations, product
import json
from pathlib import Path

import prototype_conic_exchange as conic


def edge(c):
    return frozenset([('cap', c['receiver'])]+[('y', j) for j in c['donors']])


def eligible(triple):
    a, b, c = map(edge, triple)
    return bool(a & b and a & c and b & c and not a & b & c)


def rank_sets(triple):
    union = set().union(*(edge(c) for c in triple))
    return sorted(i for kind, i in union if kind == 'cap'), sorted(i for kind, i in union if kind == 'y')


def exact_violation(point, R, D):
    a = list(map(Q, point['availability'])); y = list(map(Q, point['follower']))
    return sum(a[i]-y[i] for i in R)+sum(y[j] for j in D)-(len(R)+len(D)-2)


def triangle_proof(triple):
    edges = list(map(edge, triple)); union = sorted(set().union(*edges))
    assert eligible(triple)
    hitting_pair = next(pair for pair in combinations(union, 2)
                        if all(set(pair) & E for E in edges))
    pair_vertices = [min(edges[i] & edges[j]) for i, j in ((0, 1), (1, 2), (0, 2))]
    assert len(set(pair_vertices)) == 3
    zeros = {v: Q(1, 2) for v in pair_vertices}
    assert all(sum(zeros.get(v, 0) for v in E) == 1 for E in edges)
    assert sum(zeros.values()) == Q(3, 2)
    return {'minimum_hitting_number': 2, 'hitting_pair': [list(v) for v in hitting_pair],
            'half_zero_vertices': [list(v) for v in pair_vertices],
            'abstract_box_rank_violation': '1/2', 'all_three_unit_rows_at_equality': True}


def common_checks(point, data):
    a = list(map(Q, point['availability'])); y = list(map(Q, point['follower']))
    return {'unit_boxes_and_gates': all(0 <= yy <= aa <= 1 for aa, yy in zip(a, y)),
            'leader_budgets': all(sum(Q(w)*(1-aa) for w, aa in zip(row, a)) <= cap
                                  for row, cap in zip(data['W'], data['A'])),
            'follower_resources': all(sum(Q(f)*yy for f, yy in zip(row, y)) <= Q(cap)
                                      for row, cap in zip(point['raw_resource_matrix'], point['raw_resource_capacities']))}


def repaired_baseline(point, data):
    # Outward repair uses exact monotonicity only, without an optimization call.
    x = [min(Q(1), max(Q(0), 1-Q(a))) for a in point['availability']]
    scale = min([Q(1)]+[Q(cap)/activity for row, cap in zip(data['W'], data['A'])
                        if (activity := sum(Q(w)*xx for w, xx in zip(row, x))) > cap])
    a = [1-xx*scale for xx in x]
    y = [min(aa, max(Q(0), Q(v))) for aa, v in zip(a, point['follower'])]
    scale = min([Q(1)]+[Q(cap)/activity for row, cap in
                        zip(point['raw_resource_matrix'], point['raw_resource_capacities'])
                        if (activity := sum(Q(f)*yy for f, yy in zip(row, y))) > cap])
    repaired = dict(point, availability=[str(aa) for aa in a], follower=[str(yy*scale) for yy in y])
    assert all(common_checks(repaired, data).values())
    return repaired


def witnesses(triple, records, all_certificates, data, floor):
    edges = list(map(edge, triple)); choices = [sorted(edges[i] & edges[j])
                                              for i, j in ((0, 1), (1, 2), (0, 2))]
    R, D = rank_sets(triple); results = []
    for record in records:
        original = record['point']; base = repaired_baseline(original, data)
        for vertices in product(*choices):
            if not all(kind == 'y' and Q(original['follower'][i]) >= Q(999999, 1000000)
                       for kind, i in vertices):
                continue
            selected = sorted(i for _, i in vertices)
            y = list(map(Q, base['follower']))
            for i in selected:
                y[i] = min(y[i], Q(1, 2))
            point = dict(base, follower=list(map(str, y)))
            violations = [conic.violation(point, c) for c in all_certificates]
            profit = sum(Q(p)*yy for p, yy in zip(point['raw_profits'], y))
            availability = list(map(Q, point['availability']))
            maximality = y == availability or any(
                sum(Q(f)*yy for f, yy in zip(row, y)) == Q(cap) for row, cap in
                zip(point['raw_resource_matrix'], point['raw_resource_capacities']))
            results.append({'source_stage': original['stage'], 'decreased_donors': selected,
                'availability': point['availability'], 'follower': point['follower'],
                'common_linear_domain_checks': common_checks(point, data),
                'rank_exact_violation': str(exact_violation(point, R, D)),
                'stored_unit_row_count': len(all_certificates),
                'stored_unit_rows_satisfied': sum(v <= 0 for v in violations),
                'stored_unit_max_exact_violation': str(max(violations)),
                'follower_profit': str(profit), 'recorded_certified_radial_floor': str(floor),
                'recorded_floor_satisfied': profit >= floor,
                'maximality_necessary_union_satisfied': maximality})
    return results


def analyze(screen, common, floors):
    names = sorted({r['point']['instance'] for r in screen['records']}); output = []
    for name in names:
        records = [r for r in screen['records'] if r['point']['instance'] == name]
        all_certificates = []
        for record in records:
            for certificate in record['certificates']:
                conic.replay_certificate(record['point'], certificate)
                all_certificates.append(certificate)
        ref = records[0]['point']; data = common[name]
        assert data['p'] == ref['raw_profits']
        assert Counter((b, *row) for b, row in zip(data['B'], data['F'])) == Counter(
            (b, *row) for b, row in zip(ref['raw_resource_capacities'], ref['raw_resource_matrix']))
        assert all(r['point']['raw_profits'] == ref['raw_profits'] and
                   r['point']['raw_resource_matrix'] == ref['raw_resource_matrix'] and
                   r['point']['follower_names'] == ref['follower_names'] for r in records)
        pooled = [t for t in combinations(all_certificates, 3) if eligible(t)]
        unique_rows = {}
        for triple in pooled:
            R, D = rank_sets(triple); key = (tuple(R), tuple(D))
            if key in unique_rows:
                unique_rows[key]['generating_triangle_count'] += 1; continue
            proof = triangle_proof(triple)
            unique_rows[key] = {'receivers': R, 'donors': D,
                'receiver_names': [ref['follower_names'][i] for i in R],
                'donor_names': [ref['follower_names'][j] for j in D],
                'certificates': list(triple), 'proof': proof, 'generating_triangle_count': 1,
                'rhs_x_form': 2-len(D), 'receiver_donor_role_overlap': sorted(set(R)&set(D)),
                'implied_by_unit_gates_alone': len(set(R)&set(D)) >= 2,
                'point_evaluations': [{'stage': r['point']['stage'],
                    'exact_violation': str(exact_violation(r['point'], R, D))} for r in records],
                'donor_decrease_witnesses': witnesses(triple, records, all_certificates, data, floors[name])}
        output.append({'instance': name, 'point_triangle_counts': [
            {'stage': r['point']['stage'], 'certificate_count': len(r['certificates']),
             'eligible_triangle_count': sum(eligible(t) for t in combinations(r['certificates'], 3))}
            for r in records], 'pooled_certificate_count': len(all_certificates),
            'pooled_eligible_triangles': len(pooled), 'deduplicated_union_rank_rows': list(unique_rows.values())})
    return output


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for option in ('screen', 'common-screen', 'floor-screen', 'output', 'replay'):
        p.add_argument('--'+option, type=Path)
    args = p.parse_args()
    if args.replay:
        result = json.loads(args.replay.read_text())
        for instance in result['instances']:
            for row in instance['deduplicated_union_rank_rows']:
                assert triangle_proof(row['certificates']) == row['proof']
                assert rank_sets(row['certificates']) == (row['receivers'], row['donors'])
                assert row['rhs_x_form'] == 2-len(row['donors'])
        # Reconstruct the entire census from saved exact inputs, without LPs.
        assert analyze(result['inputs']['screen'], result['inputs']['common'],
                       {k: Q(v) for k, v in result['inputs']['floors'].items()}) == result['instances']
        print(json.dumps({'replayed_rank_rows': sum(len(i['deduplicated_union_rank_rows']) for i in result['instances']), 'lp_solves': 0}))
        return
    assert args.screen and args.common_screen and args.floor_screen and args.output
    screen = json.loads(args.screen.read_text())
    common_records = json.loads(args.common_screen.read_text())['records']
    common = {r['point']['instance']: r['data'] for r in common_records}
    floors = {r['instance']: Q(r['certified_radial_lower']) for r in
              json.loads(args.floor_screen.read_text())['results']}
    needed = {r['point']['instance'] for r in screen['records']}
    common = {k: common[k] for k in needed}; floors = {k: floors[k] for k in needed}
    result = {'lp_solves': 0, 'source_hashes': {str(path): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in (args.screen, args.common_screen, args.floor_screen)},
        'inputs': {'screen': screen, 'common': common, 'floors': {k: str(v) for k, v in floors.items()}},
        'instances': analyze(screen, common, floors)}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'pooled_triangles': sum(i['pooled_eligible_triangles'] for i in result['instances']),
                     'union_rank_rows': sum(len(i['deduplicated_union_rank_rows']) for i in result['instances']), 'lp_solves': 0}))


if __name__ == '__main__':
    main()
