#!/usr/bin/env python3
"""Certified joint leader-budget and competitive-price-simplex RLT screen.

Source-only preparation is permitted during other campaigns. DO NOT RUN
optimization while benchmark timing is active. --replay performs no LPs.
All numerical LP objectives are diagnostics; exact finite-box residual
certificates supply saved global lower bounds conditional on inherited U.
"""
from __future__ import annotations
import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import time
from prototype_multiresource_price import collect
from prototype_price_simplex_mixing import build as compact_build, certify, fraction
from prototype_radial_cglp import lp, matrix

VARIANTS = ('compact', 'mixing', 'leader-rlt', 'price-rlt', 'combined-rlt')


def control_data():
    # Both positive resources are nonredundant. The bilevel optimum is1/2.
    return {'n': 2, 'p': [1, 1],
            'F': [[Fraction(19, 25), Fraction(37, 50)],
                  [Fraction(37, 50), Fraction(19, 25)]],
            'B': [Fraction(1, 2)]*2, 'W': [[1, 1]], 'A': [Fraction(3, 2)]}


def build(data, upper, variant, low=None, high=None):
    assert variant in VARIANTS
    n = data['n']; k = len(data['F']); upper = fraction(upper)
    # Rational certificate bounds use the EXACT competitive caps U/b. The
    # floating LP only selects multipliers; its rounded model is untrusted.
    if high is None:
        high = [upper/fraction(b) for b in data['B']]
    cost, bounds, rows, labels, mixing_count = compact_build(
        data, upper, variant == 'mixing', low, high)
    if variant in ('compact', 'mixing'):
        return cost, bounds, rows, labels, {'mixing_rows': mixing_count, 'product_columns': 0}
    low = [l for l, _ in bounds[n:n+k]]
    high = [u for _, u in bounds[n:n+k]]
    original = len(cost)
    def v(s, i): return original+s*n+i
    cost = cost+[Fraction(0)]*(n*k)
    bounds = bounds+[(Fraction(0), high[s]) for s in range(k) for _ in range(n)]
    rows = list(rows); labels = list(labels)
    counts = {'mixing_rows': 0, 'product_columns': n*k, 'product_rows': 0,
              'leader_rlt_rows': 0, 'price_rlt_rows': 0, 'lifted_item_rows': 0}
    def add(entries, rhs, label):
        # Sum repeated columns before exact binary normalization.
        coeff = {}
        for j, value in entries:
            coeff[j] = coeff.get(j, Fraction(0))+fraction(value)
        coeff = {j: value for j, value in coeff.items() if value}
        rhs = fraction(rhs); scale = 1
        while scale < max([Fraction(1), abs(rhs)]+[abs(value) for value in coeff.values()]):
            scale *= 2
        rows.append(({j: value/scale for j, value in coeff.items()}, rhs/scale))
        labels.append(label)
    for s in range(k):
        l, u = low[s], high[s]
        for i in range(n):
            if l:  # At l=0 this first McCormick row is already v>=0.
                add([(i, l), (v(s, i), -1)], 0, 'mc-low'+str((s, i)))
                counts['product_rows'] += 1
            add([(i, u), (n+s, 1), (v(s, i), -1)], u, 'mc-diagonal'+str((s, i)))
            add([(v(s, i), 1), (i, -u)], 0, 'mc-up'+str((s, i)))
            add([(v(s, i), 1), (n+s, -1), (i, -l)], -l, 'mc-complement'+str((s, i)))
            counts['product_rows'] += 3
    for i, p in enumerate(data['p']):
        add([(i, p), (n+k+i, -1)]+[(v(s, i), -data['F'][s][i]) for s in range(k)],
            0, 'lifted-item'+str(i))
        counts['lifted_item_rows'] += 1
    if variant in ('leader-rlt', 'combined-rlt'):
        for s in range(k):
            l, u = low[s], high[s]
            for j, (w, A) in enumerate(zip(data['W'], data['A'])):
                c = sum(w)-A
                # (W*a-c)*(lambda_s-l)>=0.
                add([(v(s, i), -wi) for i, wi in enumerate(w)]+
                    [(i, l*wi) for i, wi in enumerate(w)]+[(n+s, c)],
                    c*l, 'leader-low'+str((s, j)))
                # (W*a-c)*(u-lambda_s)>=0.
                add([(v(s, i), wi) for i, wi in enumerate(w)]+
                    [(i, -u*wi) for i, wi in enumerate(w)]+[(n+s, -c)],
                    -c*u, 'leader-up'+str((s, j)))
                counts['leader_rlt_rows'] += 2
    if variant in ('price-rlt', 'combined-rlt'):
        for i in range(n):
            # a_i*(U-b.lambda)>=0.
            add([(v(s, i), b) for s, b in enumerate(data['B'])]+[(i, -upper)],
                0, 'price-availability'+str(i))
            # (1-a_i)*(U-b.lambda)>=0.
            add([(n+s, b) for s, b in enumerate(data['B'])]+
                [(v(s, i), -b) for s, b in enumerate(data['B'])]+[(i, upper)],
                upper, 'price-complement'+str(i))
            counts['price_rlt_rows'] += 2
    return cost, bounds, rows, labels, counts


def check_point(data, upper, variant, availability, prices, z, products=None):
    """Exact no-optimization instrument for the analytic comparison points."""
    _, bounds, rows, _, _ = build(data, upper, variant)
    point = [fraction(v) for v in availability+prices+z+(products or [])]
    assert len(point) == len(bounds)
    assert all(l <= x <= u for x, (l, u) in zip(point, bounds))
    for coeff, rhs in rows:
        assert sum(a*point[j] for j, a in coeff.items()) <= rhs


def source_controls():
    data = control_data(); U = Fraction(1, 2)
    check_point(data, U, 'mixing', [Fraction(1, 4)]*2,
                [Fraction(1, 8)]*2, [Fraction(1, 16)]*2)
    check_point(data, U, 'leader-rlt', [Fraction(1, 2)]*2,
                [Fraction(1, 3)]*2, [Fraction(0)]*2, [Fraction(1, 3)]*4)
    check_point(data, U, 'combined-rlt', [Fraction(2, 5)]*2,
                [Fraction(1, 5)]*2, [Fraction(1, 10)]*2, [Fraction(1, 5)]*4)
    # Replacing all F by f=19/25 weakens the joint LP. Symmetrization
    # gives w<=t,2w<=s,w<=s-1/4+t/4, r>=s-2*f*w.
    # A nonnegative combination proves objective t+2r>=1-4*f/5.
    f = Fraction(19, 25)
    alpha, beta, gamma = 4*f/5, 16*f/5-2, 4-16*f/5
    assert min(alpha, beta, gamma) >= 0
    assert alpha+gamma/4 == 1 and beta+gamma == 2
    assert alpha+2*beta+gamma == 4*f
    assert gamma/4 == Fraction(49, 125) > Fraction(1, 3) > Fraction(1, 4)
    return {'mixing_feasible_upper': '1/4', 'leader_rlt_feasible_upper': '1/3',
            'combined_analytic_lower': '49/125', 'combined_feasible_upper': '2/5',
            'lp_solves': 0}


def solve(data, upper, variant, seconds):
    started = time.monotonic(); cost, bounds, rows, _, counts = build(data, upper, variant)
    result = lp([float(v) for v in cost], matrix([list(c.items()) for c, _ in rows], len(cost)),
                [float(h) for _, h in rows], [(float(l), float(u)) for l, u in bounds], seconds)
    record = {'variant': variant, 'status': int(result.status), 'message': result.message,
              'seconds': time.monotonic()-started, 'columns': len(cost), 'rows': len(rows), **counts}
    if not result.success: return record
    Q = 1 << 40; nums = [max(0, round(-float(v)*Q)) for v in result.ineqlin.marginals]
    lower = certify(cost, bounds, rows, nums, Q)
    record.update({'numerical_objective': float(result.fun), 'restricted_lower': str(lower),
                   'global_lower': str(min(fraction(upper), lower)), 'dual_common_denominator': Q,
                   'multiplier_nums': [[i, v] for i, v in enumerate(nums) if v]})
    return record


def replay(data, upper, record):
    if record['status'] != 0: return 0
    cost, bounds, rows, _, _ = build(data, upper, record['variant'])
    nums = [0]*len(rows); seen = set()
    for i, value in record['multiplier_nums']:
        assert isinstance(i, int) and 0 <= i < len(rows) and i not in seen
        assert isinstance(value, int) and value >= 0
        seen.add(i); nums[i] = value
    lower = certify(cost, bounds, rows, nums, record['dual_common_denominator'])
    assert str(lower) == record['restricted_lower']
    assert str(min(fraction(upper), lower)) == record['global_lower']
    return 1


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--instance-dir', type=Path)
    p.add_argument('--instances-file', type=Path)
    p.add_argument('--previous-audit', type=Path)
    p.add_argument('--upper-json', type=Path)
    p.add_argument('--output', type=Path)
    p.add_argument('--replay', type=Path)
    p.add_argument('--source-controls', action='store_true', help='exact arithmetic only; no optimization')
    p.add_argument('--controls-only', action='store_true', help='runs actual tiny control LPs; needs idle machine')
    p.add_argument('--variants', nargs='+', choices=VARIANTS, default=list(VARIANTS))
    p.add_argument('--seconds', type=float, default=90.)
    p.add_argument('--lp-seconds', type=float, default=8.)
    args = p.parse_args()
    if args.source_controls:
        print(json.dumps(source_controls(), indent=2)); return
    if args.replay:
        screen = json.loads(args.replay.read_text()); count = 0
        for variant in screen.get('controls', {}).get('variants', {}).values():
            count += replay(control_data(), Fraction(1, 2), variant)
        for row in screen['results']:
            assert args.instance_dir
            data = collect(args.instance_dir/row['instance'])
            assert all(data['source'][k] == row['source'][k] for k in ['mps_sha256', 'aux_sha256'])
            for variant in row['variants'].values(): count += replay(data, row['upper_exact'], variant)
        print(json.dumps({'certificates_replayed': count, 'all_exact_checks_pass': True, 'lp_solves': 0})); return
    if not args.output or (not args.controls_only and not
            (args.instance_dir and args.instances_file and (args.previous_audit or args.upper_json))):
        p.error('provide output and membership/upper source, or --controls-only')
    if not all(math.isfinite(v) and v > 0 for v in [args.seconds, args.lp_seconds]):
        p.error('time limits must be positive and finite')
    started = time.monotonic(); remaining = lambda: args.seconds-(time.monotonic()-started)
    controls = {'analytic': source_controls(), 'variants': {}}
    for variant in args.variants:
        if remaining() < .05: break
        controls['variants'][variant] = solve(control_data(), Fraction(1, 2), variant,
                                               min(3., args.lp_seconds, remaining()))
    results = []
    if not args.controls_only:
        if args.upper_json:
            uppers = json.loads(args.upper_json.read_text()); provenance = str(args.upper_json)
        else:
            audit = json.loads(args.previous_audit.read_text())['secondary']['both']['records']
            uppers = {name: row['private_search']['upper'] for name, row in audit.items()}; provenance = str(args.previous_audit)
        names = [v.strip() for v in args.instances_file.read_text().splitlines() if v.strip() and not v.startswith('#')]
        for name in names:
            if remaining() < .05: break
            data = collect(args.instance_dir/name); upper = fraction(uppers[name])
            if not args.upper_json:
                # Native audit headers print round-trip double precision.
                # Recover that float and move outward before exact LP use.
                upper = Fraction.from_float(math.nextafter(float(uppers[name]), math.inf))
            row = {'instance': name, 'source': data['source'], 'upper_exact': str(upper),
                   'upper_provenance': provenance, 'upper_revalidated_here': False, 'variants': {}}
            for variant in args.variants:
                if remaining() < .05: break
                row['variants'][variant] = solve(data, upper, variant, min(args.lp_seconds, remaining()))
            results.append(row)
            print(name, {v: r.get('numerical_objective') for v, r in row['variants'].items()}, flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({'controls': controls, 'results': results,
        'elapsed_seconds': time.monotonic()-started,
        'note': 'Exact finite-box LP residual certificates on competitive price simplex. Inherited guarded-U provenance, no independently revalidated incumbents or native performance claim.'}, indent=2)+'\n')


if __name__ == '__main__': main()
