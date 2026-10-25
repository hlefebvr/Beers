#!/usr/bin/env python3
"""Research-only joint primal maximality CGLP for dense positive packing.

No incumbent or radial policy is used. A true follower optimum lies in
{all gates tight} OR {resource s tight, for some s}. The union is necessary,
not sufficient for follower optimality. Certificates repair every term with
exact Fraction residuals over the global unit box. Closure objectives are
numerical diagnostics, not certified bounds or native timing claims.

This source can be prepared during timing; DO NOT RUN while another campaign
is timing. --replay reads saved certificates without optimization calls.
"""
from __future__ import annotations
import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import time

import numpy as np
from prototype_multiresource_price import collect
from prototype_radial_cglp import lp, matrix


def scaled_row(entries, rhs):
    """Exact binary normalization of integer/rational halfspaces."""
    entries = {i: Fraction(v) for i, v in entries.items() if v}
    rhs = Fraction(rhs)
    size = max([Fraction(1), abs(rhs)] + [abs(v) for v in entries.values()])
    # Integer arithmetic avoids log/overflow and preserves exact row meaning.
    scale = 1
    while scale < size:
        scale *= 2
    return ({i: v/scale for i, v in entries.items()}, rhs/scale)


def model(data):
    n = data['n']; d = 2*n; rows = []
    for w, cap in zip(data['W'], data['A']):
        rows.append(scaled_row({i: -v for i, v in enumerate(w)}, cap-sum(w)))
    for f, cap in zip(data['F'], data['B']):
        rows.append(scaled_row({n+i: v for i, v in enumerate(f)}, cap))
    for i in range(n):
        rows.append(({i: Fraction(-1), n+i: Fraction(1)}, Fraction(0)))
    for i in range(d):
        rows.append(({i: Fraction(-1)}, Fraction(0)))
        rows.append(({i: Fraction(1)}, Fraction(1)))
    gate = {i: p for i, p in enumerate(data['p'])}
    gate.update({n+i: -p for i, p in enumerate(data['p'])})
    terms = [scaled_row(gate, 0)]
    for f, cap in zip(data['F'], data['B']):
        terms.append(scaled_row({n+i: -v for i, v in enumerate(f)}, -cap))
    return rows, terms


def exact_certificate(rows, terms, gamma, nums, denominator):
    """Return exact all-term lower bounds; no assumed dual feasibility."""
    d = len(gamma); certs = []
    for term, values in zip(terms, nums):
        source = rows+[term]
        assert len(values) == len(source)
        error = list(gamma); lower = Fraction(0)
        for (coeff, rhs), value in zip(source, values):
            assert isinstance(value, int) and value >= 0
            multiplier = Fraction(value, denominator)
            lower -= multiplier*rhs
            for j, a in coeff.items():
                error[j] += multiplier*a
        lower += sum(min(Fraction(0), value) for value in error)
        certs.append({'multiplier_nums': [[i, v] for i, v in enumerate(values) if v],
                      'term_lower': str(lower)})
    return min(Fraction(c['term_lower']) for c in certs), certs


def separate(rows, terms, point, seconds):
    d = len(point); t = len(terms); block = len(rows)+1
    columns = 2*d+1+t*block; delta = 2*d
    cost = np.r_[point, -np.asarray(point), -1., np.zeros(t*block)]
    eq = []; inequalities = []; rhs = []
    for s, term in enumerate(terms):
        source = rows+[term]; base = 2*d+1+s*block
        identity = [[(j, 1), (d+j, -1)] for j in range(d)]
        bound = [(delta, 1)]
        for k, (coeff, h) in enumerate(source):
            for j, a in coeff.items():
                identity[j].append((base+k, float(a)))
            if h:
                bound.append((base+k, float(h)))
        eq.extend(identity); inequalities.append(bound); rhs.append(0.)
    inequalities.append([(j, 1) for j in range(2*d)]); rhs.append(1.)
    bounds = [(0., None)]*(2*d)+[(None, None)]+[(0., None)]*(t*block)
    result = lp(cost, matrix(inequalities, columns), rhs, bounds, seconds,
                matrix(eq, columns), np.zeros(t*d))
    if not result.success:
        return {'status': int(result.status), 'message': result.message}
    Q = 1 << 40
    gamma = [Fraction(round(float(result.x[j]-result.x[d+j])*Q), Q)
             for j in range(d)]
    nums = [[max(0, round(float(v)*Q)) for v in
             result.x[2*d+1+s*block:2*d+1+(s+1)*block]] for s in range(t)]
    lower, certs = exact_certificate(rows, terms, gamma, nums, Q)
    exact_point = [Fraction.from_float(float(v)) for v in point]
    violation = lower-sum(g*v for g, v in zip(gamma, exact_point))
    return {'status': 0, 'numerical_violation': -float(result.fun),
            'repaired_violation': float(violation), 'exact_violation': str(violation),
            'gamma': [str(v) for v in gamma], 'delta': str(lower),
            'dual_common_denominator': Q, 'term_certificates': certs,
            'cglp_columns': columns, 'cglp_equalities': t*d}


def replay(data, cut):
    rows, terms = model(data); gamma = [Fraction(v) for v in cut['gamma']]
    assert len(gamma) == 2*data['n'] and len(cut['term_certificates']) == len(terms)
    block = len(rows)+1; nums = []
    for cert in cut['term_certificates']:
        values = [0]*block; seen = set()
        for i, value in cert['multiplier_nums']:
            assert isinstance(i, int) and 0 <= i < block and i not in seen
            assert isinstance(value, int) and value >= 0
            seen.add(i); values[i] = value
        nums.append(values)
    lower, certs = exact_certificate(rows, terms, gamma, nums,
                                     cut['dual_common_denominator'])
    assert str(lower) == cut['delta']
    assert all(a['term_lower'] == b['term_lower']
               for a, b in zip(certs, cut['term_certificates']))
    return len(terms)


def closure(rows, n, profit, cuts, floor, seconds):
    source = list(rows)
    for cut in cuts:
        source.append(({j: -Fraction(v) for j, v in enumerate(cut['gamma']) if Fraction(v)},
                       -Fraction(cut['delta'])))
    if floor is not None:
        source.append(({n+i: -Fraction(p) for i, p in enumerate(profit)}, -Fraction(floor)))
    return lp(np.r_[np.zeros(n), profit],
              matrix([list(c.items()) for c, _ in source], 2*n),
              [float(h) for _, h in source], [(0., 1.)]*(2*n), seconds)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--instance-dir', type=Path, required=True)
    parser.add_argument('--instances-file', type=Path)
    parser.add_argument('--points', type=Path,
                        help='optional JSON list of {instance, availability, follower}')
    parser.add_argument('--radial-screen', type=Path)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--replay', type=Path)
    parser.add_argument('--seconds', type=float, default=60.)
    parser.add_argument('--cglp-seconds', type=float, default=4.)
    parser.add_argument('--rounds', type=int, default=3)
    args = parser.parse_args()
    if args.replay:
        count = terms = 0
        for record in json.loads(args.replay.read_text())['results']:
            data = collect(args.instance_dir/record['instance'])
            assert all(data['source'][k] == record['source'][k]
                       for k in ['mps_sha256', 'aux_sha256'])
            for step in record['iterations']:
                cut = step.get('separation', {})
                if cut.get('status') == 0:
                    terms += replay(data, cut); count += 1
        print(json.dumps({'cuts_replayed': count, 'terms_replayed': terms,
                          'all_exact_checks_pass': True, 'lp_solves': 0}))
        return
    if not args.output or not (args.instances_file or args.points):
        parser.error('provide --output and --instances-file or --points')
    if not all(math.isfinite(v) and v > 0 for v in [args.seconds, args.cglp_seconds]):
        parser.error('time limits must be finite and positive')
    points = json.loads(args.points.read_text()) if args.points else None
    names = ([r['instance'] for r in points] if points else
             [v.strip() for v in args.instances_file.read_text().splitlines()
              if v.strip() and not v.startswith('#')])
    floors = ({r['instance']: r['certified_radial_lower'] for r in
               json.loads(args.radial_screen.read_text())['results']}
              if args.radial_screen else {})
    started = time.monotonic(); output = []
    remaining = lambda: args.seconds-(time.monotonic()-started)
    for index, name in enumerate(names):
        if remaining() < .05:
            break
        data = collect(args.instance_dir/name); rows, terms = model(data)
        record = {'instance': name, 'source': data['source'], 'iterations': [],
                  'radial_floor': floors.get(name), 'point_source': 'captured joint point' if points else 'basic primal closure'}
        if points:
            record['point_provenance'] = {k: v for k, v in points[index].items()
                if k not in ['availability', 'follower', 'point', 'original_native_vectors', 'leader_point']}
        cuts = []; output.append(record)
        for iteration in range(1 if points else args.rounds):
            if remaining() < .05:
                break
            if points:
                point = points[index]['availability']+points[index]['follower']
                assert len(point) == 2*data['n']
                assert all(math.isfinite(v) and 0 <= v <= 1 for v in point)
            else:
                result = closure(rows, data['n'], data['p'], cuts,
                                 floors.get(name), min(2., remaining()))
                if not result.success:
                    record['closure_failure'] = result.message; break
                point = list(result.x)
            cut = separate(rows, terms, point, min(args.cglp_seconds, remaining()))
            step = {'point': point, 'objective': sum(p*y for p, y in zip(data['p'], point[data['n']:])),
                    'separation': cut}
            record['iterations'].append(step)
            if cut.get('status') != 0 or cut['repaired_violation'] <= 1e-7:
                break
            cuts.append(cut)
        record['accepted_cuts'] = len(cuts)
        print(name, 'accepted', len(cuts), 'violations',
              [s['separation'].get('repaired_violation') for s in record['iterations']], flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({'results': output,
        'elapsed_seconds': time.monotonic()-started,
        'note': 'Research only; necessary primal maximality union, exact global unit-box term certificates. No timing/closure-bound certificate claim.'}, indent=2)+'\n')


if __name__ == '__main__':
    main()
