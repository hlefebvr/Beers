#!/usr/bin/env python3
"""Research-only local-policy radial CGLP on recorded named root leaders.

No native code changes. Every LP requests one HiGHS thread. A follower LP
selects theta_i=clamp(y_i/a_i,0,1), with zero at a_i=0; its objective/status
is diagnostic, never a certificate. Arbitrary boxed theta is a globally
feasible radial follower policy after radial scaling. All accepted CGLP
rows have exact Fraction residual certificates for ALL disjunct terms.

At an exact follower optimum, theta*a=y*, radial scale=1 and R_theta(a)
equals phi(a). Thus adaptive policies cover the whole true forbidden
region phi(a)>U. This does NOT guarantee CGLP separation: the point can
remain inside the convex hull of the policy disjunction. Matching phi(a)
also need not maximize CGLP violation. No native timing claim follows.

Typical invocation (run only after native timing campaigns finish):
  python3 prototype_local_radial_cglp.py --points ROOT_POINTS.json \
    --campaign CAMPAIGN --previous-audit AUDIT.json --output SCREEN.json

Optional --global-policies JSON maps instance names to weight lists, or
instance names to {capture-label: weight-list}. Rational strings are allowed.
Every point remains in the output, including skipped/failed/nonseparating
cases. Replay the resulting file with replay_local_radial_cglp.py; no LP is
needed to check the saved weights, halfspaces, multipliers and cut validity.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import time

import numpy as np

from prototype_multiresource_price import collect
from prototype_radial_cglp import lp, separate
from prototype_radial_cglp_mainroot import leader_order


def fraction(value):
    """Keep binary floating inputs exact; rational strings stay rational."""
    return Fraction.from_float(value) if isinstance(value, float) else Fraction(value)


def policy_weights(values, n):
    if len(values) != n:
        raise ValueError('policy weight dimension differs')
    result = [fraction(value) for value in values]
    if any(value < 0 or value > 1 for value in result):
        raise ValueError('policy weights must lie in [0,1]')
    return result


def weighted_branches(data, upper, weights):
    """Exact policy coefficients, followed by outward floating halfspaces.

    Round coefficient DOWN and RHS UP after positive term normalization.
    These stored floating-rational terms enlarge each exact disjunct.
    """
    upper = fraction(upper)
    result = []
    for resource in range(-1, len(data['F'])):
        if resource < 0:
            g = [p*theta for p, theta in zip(data['p'], weights)]
            h = upper
        else:
            g = [theta*(data['B'][resource]*p-upper*f)
                 for p, f, theta in zip(data['p'], data['F'][resource], weights)]
            h = Fraction(0)
        scale = max([Fraction(1), abs(h)] + [abs(value) for value in g])
        g = [Fraction.from_float(math.nextafter(float(value/scale), -math.inf))
             for value in g]
        h = (Fraction.from_float(math.nextafter(float(h/scale), math.inf))
             if h else Fraction(0))
        result.append((g, h))
    return result


def exact_policy_value(data, availability, weights):
    numerator = sum(p*theta*a for p, theta, a in zip(data['p'], weights, availability))
    scale = max([Fraction(1)] + [
        sum(f*theta*a for f, theta, a in zip(row, weights, availability))/b
        for row, b in zip(data['F'], data['B'])])
    return numerator/scale


def serializable_terms(terms):
    return [{'g': [str(value) for value in g], 'h': str(h)} for g, h in terms]


def select_local_policy(data, availability, seconds):
    started = time.monotonic()
    result = lp(-np.asarray(data['p'], dtype=float),
                np.asarray(data['F'], dtype=float), np.asarray(data['B'], dtype=float),
                [(0., a) for a in availability], seconds)
    record = {'status': int(result.status), 'message': str(result.message),
              'success': bool(result.success), 'seconds': time.monotonic()-started,
              'objective_is_certificate': False, 'threads': 1}
    if result.fun is not None and math.isfinite(float(result.fun)):
        record['numerical_objective'] = -float(result.fun)
    if result.x is None or len(result.x) != data['n']:
        record['reason'] = 'no dimension-valid follower primal candidate'
        return record, None
    y = [float(value) for value in result.x]
    if not all(math.isfinite(value) for value in y):
        record['reason'] = 'nonfinite follower primal candidate'
        return record, None
    # Comparisons implement clipping before division and avoid overflow at
    # tiny positive a. The resulting finite boxed weights are the policy;
    # no claimed LP feasibility/optimality is needed for cut validity.
    theta = [0. if a <= 0 or value <= 0 else 1. if value >= a else value/a
             for a, value in zip(availability, y)]
    record['primal_candidate'] = y
    record['policy_weights_float'] = theta
    record['zero_availability_items'] = sum(a == 0 for a in availability)
    record['reason'] = 'boxed policy selected; follower LP objective untrusted'
    return record, policy_weights(theta, data['n'])


def compare_policy(data, upper, availability, weights, seconds):
    exact_availability = [Fraction.from_float(value) for value in availability]
    terms = weighted_branches(data, upper, weights)
    value = exact_policy_value(data, exact_availability, weights)
    record = {'weights': [str(value) for value in weights],
              'terms': serializable_terms(terms),
              'exact_policy_value': str(value),
              'policy_exceeds_upper': value > Fraction.from_float(upper),
              'accepted': False}
    if seconds < .01:
        record['status'] = 'not-run'
        record['reason'] = 'shared wall allowance exhausted before CGLP'
        return record
    # Always attempt separation, even when the pointwise policy test fails;
    # retaining those negative controls avoids screening only successes.
    cut = separate(data, terms, availability, seconds)
    record['separation'] = cut
    record['status'] = 'certified' if cut.get('status') == 0 else 'lp-failed'
    if cut.get('status') == 0:
        gamma = [Fraction(value) for value in cut['gamma']]
        violation = Fraction(cut['delta']) - sum(
            g*a for g, a in zip(gamma, exact_availability))
        cut['exact_point_violation'] = str(violation)
        cut['leader_coefficients_exact'] = [str(-g) for g in gamma]
        cut['leader_rhs_exact'] = str(Fraction(cut['delta'])-sum(gamma))
        record['accepted'] = violation > Fraction('0.0000001')
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--points', type=Path, required=True)
    parser.add_argument('--campaign', type=Path,
                        help='contains instances-or-high14; alternatively use --instance-dir')
    parser.add_argument('--instance-dir', type=Path)
    parser.add_argument('--previous-audit', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--global-policies', type=Path)
    parser.add_argument('--skip-uniform', action='store_true')
    parser.add_argument('--seconds', type=float, default=60.)
    parser.add_argument('--follower-seconds', type=float, default=.25)
    parser.add_argument('--cglp-seconds', type=float, default=3.)
    parser.add_argument('--max-items', type=int, default=250)
    parser.add_argument('--max-resources', type=int, default=32)
    args = parser.parse_args()
    if args.instance_dir is None and args.campaign is None:
        parser.error('provide --campaign or --instance-dir')
    for name in ['seconds', 'follower_seconds', 'cglp_seconds']:
        if not math.isfinite(getattr(args, name)) or getattr(args, name) <= 0:
            parser.error(name+' must be finite and positive')
    instance_dir = args.instance_dir or args.campaign/'instances-or-high14'
    observed = json.loads(args.points.read_text())
    prior = json.loads(args.previous_audit.read_text())['secondary']['both']['records']
    globals_ = json.loads(args.global_policies.read_text()) if args.global_policies else {}
    started = time.monotonic()
    remaining = lambda: args.seconds-(time.monotonic()-started)
    results = []
    for name, captures in observed.items():
        data = None
        for label, capture in captures.items():
            row = {'instance': name, 'mode': label, 'stage': capture.get('stage'),
                   'observed_root_bound': capture.get('dual_bound'),
                   'observed_incumbent': capture.get('incumbent'),
                   'status': 'not-run', 'policies': {}}
            results.append(row)
            if remaining() < .01:
                row['reason'] = 'shared wall allowance exhausted'
                continue
            try:
                if capture.get('stage') != 'kRoot-kFirst':
                    raise ValueError('expected an actual kRoot-kFirst capture')
                stem = instance_dir/name
                if data is None:
                    data = collect(stem)
                row['source'] = data['source']
                if data['n'] > args.max_items or len(data['F']) > args.max_resources:
                    row['reason'] = 'size allowance refused'
                    continue
                upper = float(prior[name]['private_search']['upper'])
                if not math.isfinite(upper) or upper < 0:
                    raise ValueError('recorded guarded upper must be finite and nonnegative')
                order = leader_order(stem, capture['point'])
                original_x = [float(capture['point'][key]) for key in order]
                if any(not math.isfinite(x) or x < -1e-5 or x > 1+1e-5 for x in original_x):
                    raise ValueError('captured leader point outside tolerated unit box')
                x = [max(0., min(1., value)) for value in original_x]
                availability = [1.-value for value in x]
                row.update({'upper': upper, 'upper_exact': str(Fraction.from_float(upper)),
                            'upper_provenance': 'previous native guarded feasible upper; not independently revalidated here',
                            'leader_names': order, 'original_leader_point': original_x,
                            'leader_point': x, 'availability': availability,
                            'availability_exact': [str(Fraction.from_float(a)) for a in availability]})
                if remaining() < .01:
                    row['reason'] = 'shared wall allowance exhausted before follower LP'
                    continue
                follower, local = select_local_policy(data, availability,
                    min(args.follower_seconds, remaining()))
                row['follower_selection'] = follower
                policies = []
                if local is not None:
                    policies.append(('local', local))
                else:
                    row['policies']['local'] = {'status': 'not-run', 'accepted': False,
                                                'reason': follower['reason']}
                if not args.skip_uniform:
                    policies.append(('uniform', [Fraction(1)]*data['n']))
                if name in globals_:
                    weights = globals_[name]
                    if isinstance(weights, dict):
                        weights = weights.get(label)
                    if weights is not None:
                        policies.append(('global', policy_weights(weights, data['n'])))
                for policy_name, weights in policies:
                    record = compare_policy(data, upper, availability, weights,
                                            min(args.cglp_seconds, max(0., remaining())))
                    row['policies'][policy_name] = record
                row['status'] = 'completed'
                row['accepted_policy_count'] = sum(
                    bool(record.get('accepted')) for record in row['policies'].values())
            except Exception as error:
                row['status'] = 'error'
                row['reason'] = type(error).__name__+': '+str(error)
            print(name, label, row['status'],
                  {key: record.get('separation', {}).get('exact_point_violation')
                   for key, record in row['policies'].items()}, flush=True)
    output = {'elapsed_seconds': time.monotonic()-started, 'threads': 1,
              'points_sha256': hashlib.sha256(args.points.read_bytes()).hexdigest(),
              'previous_audit_sha256': hashlib.sha256(args.previous_audit.read_bytes()).hexdigest(),
              'results': results,
              'note': 'Research only; recorded original root points, no native timing claim. U is a supplied guarded upper premise. Follower LP and CGLP objectives are never certificates. Exact residual certificates cover every term, including nonseparating candidate cuts. Adaptive policies match phi pointwise at an exact follower optimum, but convex-hull CGLP separation is not guaranteed.'}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False)+'\n')
    print('DONE', len(results), 'points', output['elapsed_seconds'], flush=True)


if __name__ == '__main__':
    main()
