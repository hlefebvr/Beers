#!/usr/bin/env python3
"""Certified research LP screen for compact price-simplex mixing rows.

No native performance claim. A guarded valid U is read from an existing
native audit; this script does not certify that audit's incumbent anew.
All returned LP lower certificates use exact Fraction finite-box residual
repair. Restricted competitive-price certificates are capped by U before
being interpreted as global bilevel lower bounds.

Source preparation is safe during timing; DO NOT RUN solves during another
campaign. --replay performs no LP optimization.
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


def fraction(v):
    return Fraction.from_float(v) if isinstance(v, float) else Fraction(v)


def build(data, upper, mixing, low=None, high=None):
    """Exact halfspaces and finite boxes, availability then prices then z."""
    n = data['n']; k = len(data['F']); upper = fraction(upper)
    assert upper > 0
    low = [Fraction(0)]*k if low is None else [fraction(v) for v in low]
    # Match outward finite caps; the exact simplex still has RHS upper.
    high = ([Fraction.from_float(math.nextafter(float(upper/b), math.inf))
             for b in data['B']] if high is None else [fraction(v) for v in high])
    assert len(low) == len(high) == k and all(0 <= l <= u for l, u in zip(low, high))
    residual_budget = upper-sum(b*l for b, l in zip(data['B'], low))
    assert residual_budget >= 0, 'box entirely outside competitive simplex'
    d = 2*n+k; cost = [Fraction(0)]*n+[Fraction(v) for v in data['B']]+[Fraction(1)]*n
    bounds = ([(Fraction(0), Fraction(1))]*n+list(zip(low, high))+
              [(Fraction(0), Fraction(p)) for p in data['p']])
    rows = []; labels = []
    def add(coeff, rhs, label):
        coeff = {j: fraction(v) for j, v in coeff.items() if v}
        rhs = fraction(rhs)
        # Binary row normalization is exact and keeps coefficient magnitudes
        # reasonable. Certificate replay reconstructs this deterministic scale.
        scale = 1
        while scale < max([Fraction(1), abs(rhs)]+[abs(v) for v in coeff.values()]):
            scale *= 2
        rows.append(({j: v/scale for j, v in coeff.items()}, rhs/scale)); labels.append(label)
    for r, (w, cap) in enumerate(zip(data['W'], data['A'])):
        add({i: -v for i, v in enumerate(w)}, cap-sum(w), 'leader'+str(r))
    # Explicitly restrict to price values that can improve U. The complement
    # b'lambda>U already has objective>U since each true z is nonnegative.
    add({n+s: b for s, b in enumerate(data['B'])}, upper, 'price-simplex')
    mixing_count = 0
    for i, p in enumerate(data['p']):
        f = [row[i] for row in data['F']]
        at_low = sum(F*l for F, l in zip(f, low)); at_high = sum(F*u for F, u in zip(f, high))
        qu = max(Fraction(0), Fraction(p)-at_low)
        ql = max(Fraction(0), Fraction(p)-at_high)
        z = n+k+i
        add({i: ql, z: -1}, 0, 'q-low'+str(i))
        coeff = {i: qu, z: -1}
        coeff.update({n+s: -F for s, F in enumerate(f)})
        add(coeff, qu-p, 'projected-mc'+str(i))
        if not mixing or qu == 0:
            continue
        # The useful nonzero breakpoints suffice: each row family is affine
        # in tau between F_s/b_s breakpoints, and RHS<=0 once P-C*tau<=0.
        for tau in sorted(set(Fraction(F, b) for F, b in zip(f, data['B']))):
            a_coeff = qu-residual_budget*tau
            if a_coeff <= 0:
                continue
            gain_coeff = [max(Fraction(0), Fraction(F)-b*tau)
                          for F, b in zip(f, data['B'])]
            coeff = {i: a_coeff, z: -1}
            coeff.update({n+s: -v for s, v in enumerate(gain_coeff) if v})
            # z >= (P-C*tau)*a -g'(lambda-low).
            add(coeff, -sum(v*l for v, l in zip(gain_coeff, low)),
                'mixing'+str(i)+'@'+str(tau))
            mixing_count += 1
    return cost, bounds, rows, labels, mixing_count


def certify(cost, bounds, rows, nums, denominator):
    assert len(rows) == len(nums) and denominator > 0
    residual = list(cost); value = Fraction(0)
    for (coeff, rhs), number in zip(rows, nums):
        assert isinstance(number, int) and number >= 0
        mu = Fraction(number, denominator)
        value -= mu*rhs
        for j, a in coeff.items(): residual[j] += mu*a
    value += sum(min(r*l, r*u) for r, (l, u) in zip(residual, bounds))
    return value


def solve(data, upper, mixing, seconds):
    started = time.monotonic(); cost, bounds, rows, labels, count = build(data, upper, mixing)
    result = lp([float(v) for v in cost], matrix([list(c.items()) for c, _ in rows], len(cost)),
                [float(h) for _, h in rows], [(float(l), float(u)) for l, u in bounds], seconds)
    record = {'status': int(result.status), 'message': result.message,
              'seconds': time.monotonic()-started, 'columns': len(cost),
              'rows': len(rows), 'mixing_rows': count, 'mixing': bool(mixing)}
    if not result.success:
        return record
    Q = 1 << 40
    nums = [max(0, round(-float(v)*Q)) for v in result.ineqlin.marginals]
    lower = certify(cost, bounds, rows, nums, Q)
    record.update({'numerical_objective': float(result.fun), 'restricted_lower': str(lower),
                   'global_lower': str(min(fraction(upper), lower)),
                   'dual_common_denominator': Q,
                   'multiplier_nums': [[i, v] for i, v in enumerate(nums) if v]})
    return record


def replay_variant(data, upper, variant):
    if variant['status'] != 0:
        return 0
    cost, bounds, rows, _, _ = build(data, upper, variant['mixing'])
    nums = [0]*len(rows); seen = set()
    for i, value in variant['multiplier_nums']:
        assert isinstance(i, int) and 0 <= i < len(rows) and i not in seen
        assert isinstance(value, int) and value >= 0
        seen.add(i); nums[i] = value
    lower = certify(cost, bounds, rows, nums, variant['dual_common_denominator'])
    assert str(lower) == variant['restricted_lower']
    assert str(min(fraction(upper), lower)) == variant['global_lower']
    return 1


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--instance-dir', type=Path, required=True)
    p.add_argument('--instances-file', type=Path)
    p.add_argument('--previous-audit', type=Path)
    p.add_argument('--upper-json', type=Path, help='alternative mapping instance -> guarded upper rational/string')
    p.add_argument('--output', type=Path)
    p.add_argument('--replay', type=Path)
    p.add_argument('--seconds', type=float, default=60.)
    p.add_argument('--lp-seconds', type=float, default=4.)
    args = p.parse_args()
    if args.replay:
        count = 0
        for row in json.loads(args.replay.read_text())['results']:
            data = collect(args.instance_dir/row['instance'])
            assert all(data['source'][k] == row['source'][k] for k in ['mps_sha256', 'aux_sha256'])
            for variant in row['variants'].values(): count += replay_variant(data, row['upper_exact'], variant)
        print(json.dumps({'certificates_replayed': count, 'all_exact_checks_pass': True, 'lp_solves': 0}))
        return
    if not args.instances_file or not args.output or not (args.previous_audit or args.upper_json):
        p.error('provide membership/output and guarded upper source')
    if not all(math.isfinite(v) and v > 0 for v in [args.seconds, args.lp_seconds]):
        p.error('time limits must be finite and positive')
    if args.upper_json:
        uppers = json.loads(args.upper_json.read_text()); provenance = str(args.upper_json)
    else:
        previous = json.loads(args.previous_audit.read_text())['secondary']['both']['records']
        uppers = {name: row['private_search']['upper'] for name, row in previous.items()}
        provenance = str(args.previous_audit)
    names = [v.strip() for v in args.instances_file.read_text().splitlines() if v.strip() and not v.startswith('#')]
    started = time.monotonic(); results = []
    remaining = lambda: args.seconds-(time.monotonic()-started)
    for name in names:
        if remaining() < .05: break
        data = collect(args.instance_dir/name); upper = fraction(uppers[name])
        row = {'instance': name, 'source': data['source'], 'upper_exact': str(upper),
               'upper_provenance': provenance, 'upper_revalidated_here': False, 'variants': {}}
        for label, mixing in [('compact', False), ('simplex-mixing', True)]:
            if remaining() < .05: break
            row['variants'][label] = solve(data, upper, mixing, min(args.lp_seconds, remaining()))
        results.append(row)
        print(name, {label: v.get('numerical_objective') for label, v in row['variants'].items()}, flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({'results': results, 'elapsed_seconds': time.monotonic()-started,
        'note': 'Exact finite-box LP residual certificates under competitive price simplex b.lambda<=U. Guarded incumbent provenance inherited, not independently recertified here. No native runtime claim.'}, indent=2)+'\n')


if __name__ == '__main__':
    main()
