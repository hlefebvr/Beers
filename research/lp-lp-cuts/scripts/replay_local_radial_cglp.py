#!/usr/bin/env python3
"""Replay all saved local/global/uniform radial CGLP candidates, with zero LPs.

Revalidates exact weights, outward branch construction, source hashes,
all-term residual certificates and the exact violation/acceptance decision.
This verifies cut validity CONDITIONAL ON the supplied objective upper U;
it does not independently re-establish the earlier native upper witness.
"""
import argparse
from fractions import Fraction
import json
from pathlib import Path

from prototype_multiresource_price import collect
from prototype_local_radial_cglp import (exact_policy_value, policy_weights,
                                        serializable_terms, weighted_branches)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--screen', type=Path, required=True)
    parser.add_argument('--instance-dir', type=Path, required=True)
    args = parser.parse_args()
    screen = json.loads(args.screen.read_text())
    candidates = accepted = term_count = nonseparating = policies = 0
    cache = {}
    for row in screen['results']:
        if 'availability_exact' not in row:
            assert not any(record.get('accepted') for record in row['policies'].values())
            continue
        name = row['instance']
        if name not in cache:
            cache[name] = collect(args.instance_dir/name)
        data = cache[name]
        for key in ['mps_sha256', 'aux_sha256']:
            assert data['source'][key] == row['source'][key]
        n, m = data['n'], len(data['W'])
        block = m+2*n+1
        upper = Fraction.from_float(row['upper'])
        assert upper == Fraction(row['upper_exact']) and upper >= 0
        availability = [Fraction(value) for value in row['availability_exact']]
        assert len(availability) == n and all(0 <= a <= 1 for a in availability)
        assert availability == [Fraction.from_float(a) for a in row['availability']]
        c = [sum(w)-a for w, a in zip(data['W'], data['A'])]
        for label, record in row['policies'].items():
            if 'weights' not in record:
                assert not record.get('accepted')
                continue
            weights = policy_weights(record['weights'], n)
            terms = weighted_branches(data, row['upper'], weights)
            assert record['terms'] == serializable_terms(terms)
            # Independently check every outward halfspace against the exact
            # original policy; sharing a branch builder alone is not enough
            # to establish that its rounding direction is valid.
            for resource, (g, h) in enumerate(terms, start=-1):
                if resource < 0:
                    original = [p*theta for p, theta in zip(data['p'], weights)]
                    original_rhs = upper
                else:
                    original = [theta*(data['B'][resource]*p-upper*f)
                                for p, f, theta in zip(data['p'], data['F'][resource], weights)]
                    original_rhs = Fraction(0)
                scale = max([Fraction(1), abs(original_rhs)]+[abs(v) for v in original])
                assert all(v <= exact/scale for v, exact in zip(g, original))
                assert h >= original_rhs/scale
            value = exact_policy_value(data, availability, weights)
            assert value == Fraction(record['exact_policy_value'])
            assert record['policy_exceeds_upper'] == (value > upper)
            if label == 'uniform':
                assert weights == [Fraction(1)]*n
            if label == 'local':
                selection = row['follower_selection']
                assert weights == [Fraction.from_float(theta)
                                   for theta in selection['policy_weights_float']]
                y = selection['primal_candidate']
                expected = [0. if a <= 0 or yi <= 0 else 1. if yi >= a else yi/a
                            for a, yi in zip(row['availability'], y)]
                assert expected == selection['policy_weights_float']
            policies += 1
            cut = record.get('separation')
            if not cut or cut.get('status') != 0:
                assert not record.get('accepted')
                continue
            gamma = [Fraction(value) for value in cut['gamma']]
            denominator = cut['dual_common_denominator']
            assert len(gamma) == n and isinstance(denominator, int) and denominator > 0
            assert len(cut['term_certificates']) == len(terms)
            lowers = []
            for (g, h), certificate in zip(terms, cut['term_certificates']):
                nums = [0]*block
                seen = set()
                for index, value in certificate['multiplier_nums']:
                    assert isinstance(index, int) and 0 <= index < block and index not in seen
                    assert isinstance(value, int) and value >= 0
                    seen.add(index)
                    nums[index] = value
                mu, up, low = nums[:m], nums[m:m+n], nums[m+n:m+2*n]
                tau = Fraction(nums[-1], denominator)
                residual = [gamma[i]-Fraction(sum(w[i]*v for w, v in zip(data['W'], mu)), denominator)
                            +Fraction(up[i]-low[i], denominator)+g[i]*tau for i in range(n)]
                bound = Fraction(sum(cc*v for cc, v in zip(c, mu))-sum(up), denominator)
                bound -= h*tau
                bound += sum(min(Fraction(0), value) for value in residual)
                assert bound == Fraction(certificate['term_lower'])
                lowers.append(bound)
                term_count += 1
            delta = min(lowers)
            assert delta == Fraction(cut['delta'])
            assert [Fraction(value) for value in cut['leader_coefficients_exact']] == [-g for g in gamma]
            assert Fraction(cut['leader_rhs_exact']) == delta-sum(gamma)
            violation = delta-sum(g*a for g, a in zip(gamma, availability))
            assert violation == Fraction(cut['exact_point_violation'])
            is_accepted = violation > Fraction('0.0000001')
            assert record['accepted'] == is_accepted
            candidates += 1
            accepted += int(is_accepted)
            nonseparating += int(not is_accepted)
    print(json.dumps({'policies_checked': policies, 'candidates_replayed': candidates,
                      'accepted_cuts_replayed': accepted, 'nonseparating_candidates_replayed': nonseparating,
                      'terms_replayed': term_count, 'all_exact_checks_pass': True,
                      'lp_solves': 0,
                      'upper_bound_premise': 'supplied earlier native guarded upper; not revalidated'}))


if __name__ == '__main__':
    main()
