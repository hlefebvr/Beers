#!/usr/bin/env python3
"""Fifteen fixed conic pools: exact degree packing rank proofs, no search/LP."""
from collections import Counter
from fractions import Fraction as Q
import argparse
import hashlib
import json
from pathlib import Path

import analyze_conic_triangle_rank as triangle
import prototype_conic_exchange as conic

DENOMINATOR = 232792560  # lcm(1,...,20); accumulated values require 64-bit.


def packing_certificate(edges, degrees, local):
    denominator = DENOMINATOR
    divisors = [max(degrees[v] for v in E) if local else max(degrees.values()) for E in edges]
    assert all(1 <= d <= 20 and denominator % d == 0 for d in divisors)
    nums = [denominator//d for d in divisors]
    loads = {v: sum(n for E, n in zip(edges, nums) if v in E) for v in degrees}
    assert all(0 <= v <= denominator for v in loads.values())
    total = sum(nums); rank = (total+denominator-1)//denominator
    return {'common_denominator': denominator, 'edge_numerators': nums,
            'vertex_load_numerators': [[list(v), loads[v]] for v in sorted(loads)],
            'sum_numerator': total, 'exact_weight_sum': str(Q(total, denominator)),
            'certified_zero_count': rank}


def analyze(source, triangles):
    names = sorted({r['point']['instance'] for r in source['records']}); output = []
    for record in source['records']:
        for c in record['certificates']:
            conic.replay_certificate(record['point'], c)
    for name in names:
        records = [r for r in source['records'] if r['point']['instance'] == name]
        fixed = [(r['point']['stage'], r['certificates']) for r in records]
        fixed.append(('pooled-both-points', [c for r in records for c in r['certificates']]))
        prior_rows = next(i['deduplicated_union_rank_rows'] for i in triangles['instances'] if i['instance'] == name)
        for stage, certificates in fixed:
            unique = {tuple(sorted(triangle.edge(c))): c for c in certificates}
            ordered = sorted(unique); edges = [set(E) for E in ordered]
            degrees = Counter(v for E in edges for v in E); union = set(degrees)
            uniform = packing_certificate(edges, degrees, False)
            local = packing_certificate(edges, degrees, True)
            rank = local['certified_zero_count']
            assert rank >= uniform['certified_zero_count']
            R = sorted(i for kind, i in union if kind == 'cap')
            D = sorted(i for kind, i in union if kind == 'y')
            dominance = None
            if rank == 1:
                dominance = {'kind': 'single-unit-edge-plus-global-unit-boxes', 'edge': list(map(list, ordered[0]))}
            if rank == 2:
                for old in prior_rows:  # At most three already-saved rows, not a subset search.
                    old_union = {('cap', i) for i in old['receivers']} | {('y', j) for j in old['donors']}
                    if old_union <= union:
                        assert triangle.triangle_proof(old['certificates']) == old['proof']
                        for c in old['certificates']:
                            assert conic.replay_direction(records[0]['point'], c) > 0
                        dominance = {'kind': 'existing-triangle-plus-global-unit-boxes',
                                     'receivers': old['receivers'], 'donors': old['donors']}
                        break
                if name == 'OR30x100-0.50_5.dat-50' and stage == 'kRootDone-before-deferred':
                    # Two fixed known clauses suffice; do not search hitting sets.
                    first = next(E for E, c in unique.items() if c['receiver'] == 54)
                    second = next(E for E, c in unique.items() if c['receiver'] == 84)
                    assert not set(first) & set(second)
                    dominance = {'kind': 'two-disjoint-unit-edges-plus-global-unit-boxes',
                                 'first': list(map(list, first)), 'second': list(map(list, second))}
            evaluations = []
            for record in records:
                point = record['point']; a = list(map(Q, point['availability'])); y = list(map(Q, point['follower']))
                violation = sum(a[i]-y[i] for i in R)+sum(y[j] for j in D)-(len(R)+len(D)-rank)
                evaluations.append({'stage': point['stage'], 'exact_violation': str(violation)})
            output.append({'instance': name, 'pool': stage, 'input_certificate_count': len(certificates),
                'distinct_clauses': len(edges), 'union_size': len(union), 'maximum_degree': max(degrees.values()),
                'edges': [list(map(list, E)) for E in ordered], 'uniform_certificate': uniform,
                'local_degree_certificate': local, 'receivers': R, 'donors': D,
                'rhs_x_form': rank-len(D), 'point_evaluations': evaluations,
                'previous_rows_imply_rank_row': dominance,
                'common_vertex_coordinates': [list(v) for v in sorted(set.intersection(*edges))]})
    assert len(output) == 15
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('conic-screen', 'triangle-screen', 'output', 'replay'):
        parser.add_argument('--'+name, type=Path)
    args = parser.parse_args()
    if args.replay:
        result = json.loads(args.replay.read_text())
        assert analyze(result['inputs']['conic'], result['inputs']['triangles']) == result['fixed_pools']
        print(json.dumps({'fixed_pools_replayed': 15, 'packing_certificates_replayed': 30,
            'new_rank_rows_beyond_existing': sum(r['previous_rows_imply_rank_row'] is None for r in result['fixed_pools']),
            'lp_solves': 0}))
        return
    assert args.conic_screen and args.triangle_screen and args.output
    source = json.loads(args.conic_screen.read_text()); triangles = json.loads(args.triangle_screen.read_text())
    result = {'lp_solves': 0, 'inputs': {'conic': source,
        'triangles': {'instances': [{k: i[k] for k in ('instance', 'deduplicated_union_rank_rows')}
                                    for i in triangles['instances']]}},
        'source_hashes': {str(path): hashlib.sha256(path.read_bytes()).hexdigest()
                          for path in (args.conic_screen, args.triangle_screen)}}
    result['fixed_pools'] = analyze(result['inputs']['conic'], result['inputs']['triangles'])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'fixed_pools': 15, 'packing_certificates': 30,
        'maximum_certified_zero_count': max(r['local_degree_certificate']['certified_zero_count'] for r in result['fixed_pools']),
        'new_rank_rows_beyond_existing': sum(r['previous_rows_imply_rank_row'] is None for r in result['fixed_pools']), 'lp_solves': 0}))


if __name__ == '__main__':
    main()
