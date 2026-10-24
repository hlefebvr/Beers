#!/usr/bin/env python3
"""Replay complete radial-policy portfolio lower proofs exactly, with zero LPs."""
import argparse
import itertools
import json
from fractions import Fraction
from pathlib import Path

from prototype_multiresource_price import collect
from prototype_radial_policy_portfolio import trial_components
from prototype_radial_value_cglp import replay_uniform_floor, replay_weighted_floor


def replay_trial(data, policies, trial):
    count = trial['policy_count']
    assert 1 <= count <= len(policies)
    active = policies[:count]
    assert all(len(theta) == data['n'] and all(0 <= v <= 1 for v in theta) for theta in active)
    value = Fraction(trial['trial'])
    assert value >= 0
    term_count = len(data['F']) + 1
    expected = set(itertools.product(range(term_count), repeat=count))
    assert trial['expected_branches'] == len(expected)
    domain, tables = trial_components(data, active, value)
    seen, proved, certificates = set(), set(), 0
    for leaf in trial['branches']:
        branch = tuple(leaf['branch'])
        assert branch in expected and branch not in seen
        seen.add(branch)
        cert = leaf.get('certificate')
        if cert is None:
            assert not leaf.get('certified_empty', False)
            continue
        rows = domain + [table[choice] for table, choice in zip(tables, branch)]
        denominator = cert['common_denominator']
        assert isinstance(denominator, int) and denominator > 0
        nums, used = [0] * len(rows), set()
        for index, number in cert['multiplier_nums']:
            assert isinstance(index, int) and 0 <= index < len(rows) and index not in used
            assert isinstance(number, int) and number >= 0
            nums[index] = number
            used.add(index)
        multipliers = [(Fraction(v, denominator), row) for v, row in zip(nums, rows) if v]
        rhs = sum(v * h for v, (g, h) in multipliers)
        combined = [sum(v * g[i] for v, (g, h) in multipliers) for i in range(data['n'])]
        margin = sum(min(Fraction(0), v) for v in combined) - rhs
        assert margin == Fraction(cert['empty_margin'])
        assert leaf['certified_empty'] == (margin > 0)
        if margin > 0:
            proved.add(branch)
        certificates += 1
    assert trial['covered_branches'] == len(proved)
    if trial['complete']:
        assert proved == expected and seen == expected
    else:
        assert proved != expected
    return value if trial['complete'] else None, certificates


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--screen', type=Path, required=True)
    parser.add_argument('--instance-dir', type=Path, required=True)
    args = parser.parse_args()
    screen = json.loads(args.screen.read_text())
    names = [row['instance'] for row in screen['results']]
    assert names == screen['cohort'] and len(names) == len(set(names)) == 5
    complete_trials = certificates = 0
    if screen.get('control') is not None:
        control = screen['control']
        data = {'n': 2, 'p': [1, 1], 'W': [[1, 1]], 'A': [1], 'F': [[1, 1]], 'B': [2]}
        policies = [[Fraction(v) for v in row] for row in control['policies']]
        assert policies == [[1, 0], [0, 1]]
        assert control['individual_guarantees'] == ['0', '0']
        assert Fraction(control['exact_joint_optimum']) == Fraction(1, 2)
        bound, count = replay_trial(data, policies, control['trial_certificate'])
        assert bound == Fraction(49, 100)
        complete_trials += 1
        certificates += count
    for row in screen['results']:
        data = collect(args.instance_dir / row['instance'])
        assert all(data['source'][key] == row['source'][key] for key in ['mps_sha256', 'aux_sha256'])
        uniform, a0, mu = replay_uniform_floor(data, row['uniform_evidence'])
        weighted, wa0, theta, wmu = replay_weighted_floor(data, row['weighted_evidence'])
        initial = max(uniform, weighted)
        assert initial == Fraction(row['initial_lower'])
        assert uniform == Fraction(row['uniform_lower']) and weighted == Fraction(row['weighted_lower'])
        policies = [[Fraction(v) for v in policy['theta']] for policy in row['policies']]
        assert policies[0] == [1] * data['n'] and policies[1] == theta and len(policies) <= 3
        assert all(len(policy) == data['n'] and all(0 <= v <= 1 for v in policy) for policy in policies)
        best, row_complete = initial, 0
        for trial in row['trials']:
            bound, count = replay_trial(data, policies, trial)
            certificates += count
            if bound is not None:
                best = max(best, bound)
                complete_trials += 1
                row_complete += 1
        assert best == Fraction(row['certified_lower'])
        assert row_complete == row['complete_trial_count']
        assert row['upper_search_guide_enters_proof'] is False
    print(json.dumps({'instances_replayed': len(names), 'complete_trials_replayed': complete_trials,
                      'branch_certificates_replayed': certificates,
                      'all_exact_checks_pass': True, 'lp_solves': 0,
                      'upper_bound_or_infeasibility_status_trusted': False}))


if __name__ == '__main__':
    main()
