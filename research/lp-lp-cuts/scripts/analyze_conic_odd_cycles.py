#!/usr/bin/env python3
"""No-LP donor-graph odd-cycle rank checks for saved exact conic conflicts.

Edges have two donor endpoints and carry an exactly certified receiver label.
For an odd cycle of length l=2t+1, sum_edge s_receiver+sum_vertex y <= l+t.
Actual primal variables remain continuous. The proof enumerates supports of
positive donor coordinates, then bounds every coordinate by one.
"""
import argparse
from collections import defaultdict
from fractions import Fraction
import hashlib
import json
from pathlib import Path

import prototype_conic_exchange as conic


def support_proof(length):
    assert length >= 3 and length % 2 == 1
    values = []
    for mask in range(1 << length):
        vertices = mask.bit_count()
        active_edges = sum(bool(mask & (1 << i)) and
                           bool(mask & (1 << ((i+1) % length))) for i in range(length))
        # If both donors are positive, the edge's receiver slack is zero.
        values.append(length-active_edges+vertices)
    bound = max(values)
    assert bound == length+length//2
    return {'length': length, 'donor_positive_supports_checked': len(values),
            'exact_unit_box_rank_bound': bound, 'continuous_variables': True}


def simple_cycles(edges, lengths=(3, 5, 7)):
    adjacency = defaultdict(set)
    for edge in edges:
        a, b = edge['certificate']['donors']; adjacency[a].add(b); adjacency[b].add(a)
    found = set(); limit = max(lengths)
    for start in sorted(adjacency):
        def visit(path):
            node = path[-1]
            if len(path) in lengths and start in adjacency[node]:
                reverse = (path[0], *reversed(path[1:]))
                found.add(min(tuple(path), reverse))
            if len(path) == limit:
                return
            for neighbor in sorted(adjacency[node]):
                if neighbor > start and neighbor not in path:
                    visit(path+[neighbor])
        visit([start])
    return sorted(found, key=lambda cycle: (len(cycle), cycle))


def rank_violation(point, vertices, edge_certificates):
    assert len(vertices) == len(edge_certificates) and len(vertices) % 2 == 1
    a = [Fraction(v) for v in point['availability']]
    y = [Fraction(v) for v in point['follower']]
    lhs = sum(a[c['receiver']]-y[c['receiver']] for c in edge_certificates)
    lhs += sum(y[v] for v in vertices)
    return lhs-(len(vertices)+len(vertices)//2)


def replay_cycle(point, vertices, certificates):
    assert len(set(vertices)) == len(vertices) and len(vertices) >= 3
    for k, certificate in enumerate(certificates):
        conic.replay_certificate(point, certificate)
        assert set(certificate['donors']) == {vertices[k], vertices[(k+1) % len(vertices)]}
    return support_proof(len(vertices))


def synthetic_triangle():
    length = 3; n = 2*length
    # Receiver edge columns are the averages of consecutive donor columns.
    F = [[1+int(s == i)+int(s == (i+1) % length) for i in range(length)] +
         [1+2*int(s == i) for i in range(length)] for s in range(length)]
    point = {'instance': 'analytic-conic-triangle', 'stage': 'synthetic',
             'raw_resource_matrix': F, 'raw_resource_capacities': [5]*length,
             'raw_profits': [1.5]*length+[1]*length,
             'availability': [1]*n, 'follower': [0]*length+[.5]*length,
             'follower_names': ['receiver'+str(i) for i in range(length)]+
                               ['donor'+str(i) for i in range(length)]}
    certificates = []
    for i in range(length):
        c, reason = conic.repair(point, i, [length+i, length+(i+1) % length], [.5, .5])
        assert reason == 'certified strict'
        conic.finish_certificate(point, c); certificates.append(c)
        assert Fraction(c['exact_violation']) == 0
    vertices = list(range(length, n)); proof = replay_cycle(point, vertices, certificates)
    violation = rank_violation(point, vertices, certificates)
    assert violation == Fraction(1, 2)
    return {'point': point, 'vertices': vertices, 'certificates': certificates,
            'support_proof': proof, 'rank_exact_violation': str(violation),
            'all_unit_conflicts_at_equality': True}


def analyze(screen):
    grouped = defaultdict(list)
    for record in screen['records']:
        grouped[record['point']['instance']].append(record)
    output = []
    for name, records in sorted(grouped.items()):
        reference = records[0]['point']; edges = []; seen = set()
        for record in records:
            point = record['point']
            assert all(point[k] == reference[k] for k in
                       ('raw_resource_matrix', 'raw_profits', 'follower_names'))
            for certificate in record['certificates']:
                conic.replay_certificate(point, certificate)
                if len(certificate['donors']) != 2:
                    continue
                key = (certificate['receiver'], tuple(sorted(certificate['donors'])))
                if key not in seen:
                    seen.add(key); edges.append({'certificate': certificate,
                                                'source_stage': point['stage'], 'source_point': point})
        cycles = simple_cycles(edges); cycle_records = []
        for vertices in cycles:
            certificates = []
            for k, vertex in enumerate(vertices):
                pair = {vertex, vertices[(k+1) % len(vertices)]}
                # One deterministic receiver label suffices for a valid cycle.
                choices = [e['certificate'] for e in edges if set(e['certificate']['donors']) == pair]
                certificates.append(min(choices, key=lambda c: (c['receiver'], tuple(c['alpha']))))
            # Resource/profit checks are point-independent; stored violation
            # fields belong to the original generating guidance point only.
            for certificate in certificates:
                assert conic.replay_direction(reference, certificate) > 0
            proof = support_proof(len(vertices))
            cycle_records.append({'vertices': list(vertices),
                'vertex_names': [reference['follower_names'][v] for v in vertices],
                'certificates': certificates, 'support_proof': proof,
                'point_evaluations': [{'stage': r['point']['stage'],
                    'exact_violation': str(rank_violation(r['point'], vertices, certificates))}
                    for r in records]})
        output.append({'instance': name, 'source_point_count': len(records),
                       'two_donor_edges': edges, 'cycles': cycle_records,
                       'triangle_count': sum(len(c) == 3 for c in cycles),
                       'five_cycle_count': sum(len(c) == 5 for c in cycles),
                       'seven_cycle_count': sum(len(c) == 7 for c in cycles),
                       'point_evaluation_reason': 'no cycle exists' if not cycles else 'all saved points evaluated'})
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--screen', type=Path)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--replay', type=Path)
    args = parser.parse_args()
    if args.replay:
        result = json.loads(args.replay.read_text()); synthetic = result['synthetic']
        assert replay_cycle(synthetic['point'], synthetic['vertices'], synthetic['certificates']) == synthetic['support_proof']
        assert str(rank_violation(synthetic['point'], synthetic['vertices'], synthetic['certificates'])) == synthetic['rank_exact_violation']
        assert result['generic_support_proofs'] == [support_proof(n) for n in (3, 5, 7)]
        for record in result['instances']:
            for edge in record['two_donor_edges']:
                conic.replay_certificate(edge['source_point'], edge['certificate'])
            assert len(simple_cycles(record['two_donor_edges'])) == len(record['cycles'])
        print(json.dumps({'root_cycles': sum(len(r['cycles']) for r in result['instances']),
                          'synthetic_rank_violation': synthetic['rank_exact_violation'],
                          'positive_support_patterns_checked': sum(p['donor_positive_supports_checked'] for p in result['generic_support_proofs']),
                          'lp_solves': 0}))
        return
    assert args.screen and args.output
    source = args.screen.read_bytes(); screen = json.loads(source)
    result = {'source': str(args.screen), 'source_sha256': hashlib.sha256(source).hexdigest(),
              'lp_solves': 0, 'instances': analyze(screen), 'synthetic': synthetic_triangle(),
              'generic_support_proofs': [support_proof(n) for n in (3, 5, 7)]}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'instances': len(result['instances']),
                      'two_donor_edges': sum(len(r['two_donor_edges']) for r in result['instances']),
                      'root_cycles': sum(len(r['cycles']) for r in result['instances']), 'lp_solves': 0}))


if __name__ == '__main__':
    main()
