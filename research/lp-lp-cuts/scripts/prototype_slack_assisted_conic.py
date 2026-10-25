#!/usr/bin/env python3
"""Prepared post-timing exact mining; no LP or numerical packages.

Do not run the broad --screen mode during native timing. --synthetic checks
only one analytic direction. One omitted resource supplies an extra blocker.
"""
import argparse
from fractions import Fraction as Q
import hashlib
import json
import math
from pathlib import Path
import time

import prototype_conic_exchange as conic


def direction(point, receiver, alpha):
    conic.validate(point)
    assert alpha and receiver not in alpha and all(v > 0 for v in alpha.values())
    changes = [Q(row[receiver])-sum(Q(row[j])*v for j, v in alpha.items())
               for row in point['raw_resource_matrix']]
    omitted = [s for s, value in enumerate(changes) if value > 0]
    profit = Q(point['raw_profits'][receiver])-sum(Q(point['raw_profits'][j])*v for j, v in alpha.items())
    if profit <= 0 or len(omitted) != 1:
        return None
    s = omitted[0]; b = Q(point['raw_resource_capacities'][s]); assert b > 0
    coefficients = list(map(Q, point['raw_resource_matrix'][s]))
    coefficients[receiver] += b
    for j in alpha:
        coefficients[j] -= b
    return {'receiver': receiver, 'donors': list(alpha), 'alpha': list(map(str, alpha.values())),
            'resource_changes': list(map(str, changes)), 'strict_profit_gain': str(profit),
            'slack_resource': s, 'leader_coefficient': str(b),
            'follower_coefficients': list(map(str, coefficients)),
            'rhs': str(b*(1-len(alpha)))}


def violation(point, certificate):
    i = certificate['receiver']; D = certificate['donors']; s = certificate['slack_resource']
    a = list(map(Q, point['availability'])); y = list(map(Q, point['follower']))
    b = Q(point['raw_resource_capacities'][s]); row = point['raw_resource_matrix'][s]
    residual = b-sum(Q(f)*v for f, v in zip(row, y))
    return a[i]-y[i]+sum(y[j] for j in D)+residual/b-len(D)-1


def outward(value, upper):
    value = Q(value); rounded = float(value)
    assert math.isfinite(rounded)
    if upper and Q(rounded) < value:
        rounded = math.nextafter(rounded, math.inf)
    if not upper and Q(rounded) > value:
        rounded = math.nextafter(rounded, -math.inf)
    assert math.isfinite(rounded)
    return rounded


def binary_row(certificate):
    # All original variables are nonnegative: rounding every >= coefficient
    # upward and RHS downward weakens the row. Exact Fraction comparisons
    # establish that fact rather than relying on the host rounding mode.
    return {'leader_coefficient': outward(certificate['leader_coefficient'], True),
            'follower_coefficients': [outward(v, True) for v in certificate['follower_coefficients']],
            'rhs': outward(certificate['rhs'], False)}


def replay(point, certificate):
    alpha = {j: Q(v) for j, v in zip(certificate['donors'], certificate['alpha'])}
    assert direction(point, certificate['receiver'], alpha) == certificate
    numerical = binary_row(certificate)
    assert Q(numerical['leader_coefficient']) >= Q(certificate['leader_coefficient'])
    assert all(Q(v) >= Q(exact) for v, exact in
               zip(numerical['follower_coefficients'], certificate['follower_coefficients']))
    assert Q(numerical['rhs']) <= Q(certificate['rhs'])
    a = list(map(Q, point['availability'])); y = list(map(Q, point['follower']))
    activity = Q(certificate['leader_coefficient'])*(1-a[certificate['receiver']])
    activity += sum(Q(c)*v for c, v in zip(certificate['follower_coefficients'], y))
    b = Q(point['raw_resource_capacities'][certificate['slack_resource']])
    assert Q(certificate['rhs'])-activity == b*violation(point, certificate)
    return numerical


def synthetic():
    point = {'instance': 'slack-assisted-two-item', 'stage': 'analytic',
        'raw_resource_matrix': [[3, 1], [1, 3]], 'raw_resource_capacities': [4, 3],
        'raw_profits': [1.5, 1], 'availability': [1, 1], 'follower': [0, 1],
        'follower_names': ['receiver', 'donor']}
    certificate = direction(point, 0, {1: Q(1)})
    assert certificate and certificate['slack_resource'] == 0
    assert violation(point, certificate) == Q(3, 4)
    assert all(not conic.pairwise(point, i, j) for i, j in ((0, 1), (1, 0)))
    vertices = [
        {'availability': ['1', '1'], 'follower': ['1', '2/3'],
         'resource_dual': ['0', '1/3'], 'cap_dual': ['7/6', '0'], 'value': '13/6'},
        {'availability': ['0', '1'], 'follower': ['0', '1'],
         'resource_dual': ['0', '0'], 'cap_dual': ['3/2', '1'], 'value': '1'},
        {'availability': ['1', '0'], 'follower': ['1', '0'],
         'resource_dual': ['0', '0'], 'cap_dual': ['3/2', '1'], 'value': '3/2'}]
    conic.replay_vertices(point, vertices)
    return {'point': point, 'certificate': certificate, 'safe_binary_row': replay(point, certificate),
            'exact_violation': '3/4', 'maximality_tight_resource': 1,
            'leader_simplex_vertex_certificates': vertices,
            'global_optimum_floor_and_cutoff': '1', 'follower_profit_at_guidance': '1'}


def candidates(point, base_certificate, include_full_base=False):
    i = base_certificate['receiver']; full = dict(zip(base_certificate['donors'], map(Q, base_certificate['alpha'])))
    bases = [{j: Q(1)} for j in full]
    bases += [{j: v for j, v in full.items() if j != dropped} for dropped in full if len(full) > 1]
    if include_full_base:
        bases.insert(0, full)
    F = point['raw_resource_matrix']
    for base in bases:
        covers = [sum(Q(row[j])*v for j, v in base.items()) for row in F]
        for omitted in range(len(F)):
            ratios = []; possible = True
            for s, (row, cover) in enumerate(zip(F, covers)):
                if s == omitted:
                    continue
                if cover <= 0 and Q(row[i]) > 0:
                    possible = False; break
                if cover > 0:
                    ratios.append(Q(row[i])/cover)
            if not possible:
                continue
            scale = max(ratios, default=Q(0))
            if scale <= 0:
                continue
            result = direction(point, i, {j: scale*v for j, v in base.items()})
            if result:
                yield result


def screen(source, extra, include_failed=False):
    # PREPARED ONLY: run after native timing completes and permission resumes.
    records = source['records']; results = []; seen = set()
    for record in records:
        point = record['point']
        seeds = [(c, False) for c in record['certificates']]
        if include_failed:
            seeds += [(a['direction'], True) for a in record['attempts']
                      if a.get('reason') == 'nonimproving direction' and 'direction' in a]
        for certificate, failed in seeds:
            if failed:
                assert conic.replay_direction(point, certificate) <= 0
            else:
                conic.replay_certificate(point, certificate)
            for candidate in candidates(point, certificate, include_full_base=failed):
                key = (point['instance'], candidate['receiver'], tuple(sorted(candidate['donors'])), candidate['slack_resource'])
                if key in seen:
                    continue
                seen.add(key); replay(point, candidate)
                evaluations = [{'stage': r['point']['stage'],
                    'exact_violation': str(violation(r['point'], candidate))}
                    for r in records if r['point']['instance'] == point['instance']]
                extra_evaluations = []
                if extra and extra['context']['point']['instance'] == point['instance']:
                    for name, witness in extra['witnesses'].items():
                        pp = dict(extra['context']['point'], availability=witness['availability'], follower=witness['follower'])
                        extra_evaluations.append({'witness': name, 'known_checks': witness['checks'],
                                                  'exact_violation': str(violation(pp, candidate))})
                results.append({'instance': point['instance'], 'source_point': point,
                    'certificate': candidate, 'safe_binary_row': binary_row(candidate),
                    'stored_point_evaluations': evaluations, 'objective_face_evaluations': extra_evaluations})
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--synthetic', action='store_true')
    parser.add_argument('--include-failed-selector-supports', action='store_true',
                        help='deferred extension: independently recertify nonprofitable selector supports')
    for name in ('screen', 'extra-witnesses', 'output', 'replay'):
        parser.add_argument('--'+name, type=Path)
    args = parser.parse_args()
    if args.replay:
        result = json.loads(args.replay.read_text()); control = result['synthetic']
        assert synthetic() == control
        for record in result.get('mined_candidates', []):
            assert replay(record['source_point'], record['certificate']) == record['safe_binary_row']
            for evaluation in record['stored_point_evaluations']:
                point = next(p for p in result['source_points'] if p['instance'] == record['instance']
                             and p['stage'] == evaluation['stage'])
                assert str(violation(point, record['certificate'])) == evaluation['exact_violation']
            for evaluation in record['objective_face_evaluations']:
                extra = result['objective_face_source']; witness = extra['witnesses'][evaluation['witness']]
                point = dict(extra['context']['point'], availability=witness['availability'], follower=witness['follower'])
                assert str(violation(point, record['certificate'])) == evaluation['exact_violation']
                assert evaluation['known_checks'] == witness['checks']
        print(json.dumps({'synthetic_replayed': True,
                          'mined_directions_replayed': len(result.get('mined_candidates', [])), 'lp_solves': 0}))
        return
    assert args.output and (args.synthetic or args.screen)
    result = {'lp_solves': 0, 'synthetic': synthetic(), 'broad_screen_executed': bool(args.screen)}
    if args.screen:
        started = time.monotonic()
        source = json.loads(args.screen.read_text())
        extra = json.loads(args.extra_witnesses.read_text()) if args.extra_witnesses else None
        result['source_sha256'] = hashlib.sha256(args.screen.read_bytes()).hexdigest()
        result['included_failed_selector_supports'] = args.include_failed_selector_supports
        result['mined_candidates'] = screen(source, extra, args.include_failed_selector_supports)
        result['source_points'] = [r['point'] for r in source['records']]
        result['objective_face_source'] = extra
        result['diagnostic_seconds'] = time.monotonic()-started
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'broad_screen_executed': result['broad_screen_executed'],
                      'mined_directions': len(result.get('mined_candidates', [])), 'lp_solves': 0}))


if __name__ == '__main__':
    main()
