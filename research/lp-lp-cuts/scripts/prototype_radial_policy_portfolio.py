#!/usr/bin/env python3
"""Unconditional lower bounds from a portfolio of feasible radial policies.

At trial L, enumerate every branch of the intersection {R_theta<=L for all
policies}. An arbitrary nonnegative row multiplier vector proves one branch
empty only when its exact finite-box margin is positive. All branches must
certify before L becomes a lower bound. Phase-I statuses/objectives and the
recorded feasible upper guide selection only; no incumbent cutoff is used.
Importing this module performs no optimization. Running main DOES solve LPs.
"""
import argparse
import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path

from prototype_multiresource_price import collect
from prototype_radial_cglp import lp, matrix
from prototype_radial_value_cglp import replay_uniform_floor, replay_weighted_floor


def rational(value):
    return Fraction.from_float(value) if isinstance(value, float) else Fraction(value)


def normalized(g, h):
    g, h = list(map(rational, g)), rational(h)
    scale = max([Fraction(1), abs(h)] + [abs(v) for v in g])
    return [v / scale for v in g], h / scale


def policy_terms(data, theta, trial):
    assert len(theta) == data['n'] and all(0 <= v <= 1 for v in theta)
    assert trial >= 0
    terms = [normalized([p * v for p, v in zip(data['p'], theta)], trial)]
    for f, b in zip(data['F'], data['B']):
        terms.append(normalized([(b * p - trial * fi) * v
                                 for p, fi, v in zip(data['p'], f, theta)], 0))
    return terms


def trial_components(data, policies, trial):
    rows = [normalized([-v for v in w], a - sum(w))
            for w, a in zip(data['W'], data['A'])]
    return rows, [policy_terms(data, theta, trial) for theta in policies]


def branch_rows(data, policies, trial, branch):
    assert len(branch) == len(policies)
    rows, tables = trial_components(data, policies, trial)
    return rows + [table[choice] for table, choice in zip(tables, branch)]


def exact_margin(rows, multiplier_nums, denominator):
    assert denominator > 0 and len(multiplier_nums) == len(rows)
    assert all(isinstance(v, int) and v >= 0 for v in multiplier_nums)
    n = len(rows[0][0])
    active = [(Fraction(num, denominator), row) for num, row in zip(multiplier_nums, rows) if num]
    combined = [sum(g[i] * v for v, (g, h) in active) for i in range(n)]
    rhs = sum(h * v for v, (g, h) in active)
    return sum(min(Fraction(0), v) for v in combined) - rhs


class WorkBudget:
    def __init__(self, seconds, max_lps, per_lp_seconds):
        self.start = time.monotonic()
        self.deadline = self.start + seconds
        self.max_lps = max_lps
        self.per_lp_seconds = per_lp_seconds
        self.lp_solves = 0

    def remaining(self, deadline=None):
        return max(0., min(self.deadline, deadline or self.deadline) - time.monotonic())

    def allowance(self, deadline=None):
        if self.lp_solves >= self.max_lps:
            return 0.
        return min(self.per_lp_seconds, self.remaining(deadline))


def phase_one(data, rows, budget, deadline):
    n = data['n']
    seconds = budget.allowance(deadline)
    if seconds < .01:
        return {'reason': 'shared wall or LP allowance exhausted', 'lp_solved': False}
    aub = matrix([list(enumerate(g)) + [(n, -1)] for g, h in rows], n + 1)
    cost = [0.] * n + [1.]
    # Normalized rows have |g_i|<=1, |h|<=1. Thus rho<=n+2 is a finite
    # enclosing phase-I box. It is only a candidate-generation LP.
    budget.lp_solves += 1
    try:
        result = lp(cost, aub, [float(h) for g, h in rows],
                    [(0., 1.)] * n + [(0., float(n + 2))], seconds)
    except Exception as error:
        return {'lp_solved': True, 'reason': 'phase-I candidate solve failed: ' + str(error)}
    record = {'lp_solved': True, 'status': int(result.status), 'message': result.message}
    if getattr(result, 'x', None) is not None and len(result.x) == n + 1:
        values = [float(v) for v in result.x[:n]]
        if all(math.isfinite(v) for v in values):
            record['hint'] = [str(rational(min(1., max(0., v)))) for v in values]
            record['hint_is_feasible_or_upper_certificate'] = False
        if math.isfinite(float(result.x[n])):
            record['phase_one_rho_diagnostic'] = float(result.x[n])
    marginals = getattr(getattr(result, 'ineqlin', None), 'marginals', None)
    if marginals is None or len(marginals) != len(rows):
        record['reason'] = 'no row multiplier guidance'
        return record
    duals = [float(v) for v in marginals]
    if not all(math.isfinite(v) for v in duals):
        record['reason'] = 'nonfinite row multiplier guidance'
        return record
    denominator = 1 << 40
    scaled = [-v * denominator for v in duals]
    if not all(math.isfinite(v) for v in scaled):
        record['reason'] = 'nonfinite quantized row multiplier guidance'
        return record
    nums = [max(0, round(v)) for v in scaled]
    margin = exact_margin(rows, nums, denominator)
    record['certificate'] = {'common_denominator': denominator,
        'multiplier_nums': [[i, value] for i, value in enumerate(nums) if value],
        'empty_margin': str(margin)}
    record['certified_empty'] = margin > 0
    return record


def certify_trial(data, policies, trial, budget, deadline, max_branches):
    terms = len(data['F']) + 1
    expected = terms ** len(policies)
    record = {'trial': str(trial), 'policy_count': len(policies),
              'expected_branches': expected, 'covered_branches': 0,
              'complete': False, 'branches': []}
    if expected > max_branches:
        record['reason'] = 'complete branch-count allowance refused'
        return record
    domain, tables = trial_components(data, policies, trial)
    for branch in itertools.product(range(terms), repeat=len(policies)):
        rows = domain + [table[choice] for table, choice in zip(tables, branch)]
        result = phase_one(data, rows, budget, deadline)
        leaf = {'branch': list(branch), **result}
        record['branches'].append(leaf)
        if not result.get('certified_empty', False):
            record['reason'] = 'branch not exactly certified empty; no trial bound claim'
            if 'hint' in result:
                record['hint'] = result['hint']
                record['hint_is_feasible_or_upper_certificate'] = False
            return record
        record['covered_branches'] += 1
    assert record['covered_branches'] == expected
    record['complete'] = True
    record['reason'] = 'every branch has an exact positive finite-box emptiness margin'
    return record


def search(data, policies, low, high, rounds, budget, deadline, max_branches):
    history, hint = [], None
    for iteration in range(rounds):
        if budget.allowance(deadline) < .01 or high <= low:
            break
        trial = Fraction(round(((low + high) / 2) * 1000000), 1000000)
        if not low < trial < high:
            break
        result = certify_trial(data, policies, trial, budget, deadline, max_branches)
        history.append(result)
        if result['complete']:
            low = trial
        else:
            # Unproved trials merely guide bisection. No solver status,
            # phase-I objective or clipped point certifies this ceiling.
            high = trial
            if 'hint' in result:
                hint = [Fraction(v) for v in result['hint']]
    return low, high, history, hint


def local_policy(data, availability, budget, deadline):
    seconds = budget.allowance(deadline)
    if seconds < .01:
        return {'valid': False, 'reason': 'no local-policy LP allowance'}
    n = data['n']
    budget.lp_solves += 1
    try:
        result = lp([-float(p) for p in data['p']],
            matrix([list(enumerate(f)) for f in data['F']], n), data['B'],
            [(0., float(a)) for a in availability], seconds)
    except Exception as error:
        return {'valid': False, 'reason': 'local-policy candidate solve failed: ' + str(error)}
    record = {'valid': False, 'status': int(result.status), 'message': result.message,
              'lp_objective_is_upper_or_lower_certificate': False}
    if getattr(result, 'x', None) is None or len(result.x) != n:
        return record
    values = [float(v) for v in result.x]
    if not all(math.isfinite(v) for v in values):
        return record
    denominator = 1000000
    nums = []
    for y, a in zip(values, availability):
        af = float(a)
        theta = 0. if af <= 0 or y <= 0 else 1. if y >= af else y / af
        nums.append(min(denominator, max(0, round(theta * denominator))))
    record.update(valid=True, theta_nums=nums, common_denominator=denominator)
    return record


def analytic_control(budget):
    data = {'n': 2, 'p': [1, 1], 'W': [[1, 1]], 'A': [1],
            'F': [[1, 1]], 'B': [2]}
    policies = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    trial = Fraction(49, 100)
    result = certify_trial(data, policies, trial, budget, budget.deadline, 4)
    assert result['complete'] and result['expected_branches'] == 4
    return {'policies': [[str(v) for v in p] for p in policies],
            'individual_guarantees': ['0', '0'], 'exact_joint_optimum': '1/2',
            'trial_certificate': result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--instance-dir', type=Path, required=True)
    parser.add_argument('--radial-screen', type=Path, required=True)
    parser.add_argument('--weighted-screen', type=Path, required=True)
    parser.add_argument('--previous-audit', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=60)
    parser.add_argument('--rounds', type=int, default=8)
    parser.add_argument('--max-lps', type=int, default=20000)
    parser.add_argument('--max-branches', type=int, default=4096)
    parser.add_argument('--per-lp-seconds', type=float, default=.5)
    parser.add_argument('--local', action='store_true')
    parser.add_argument('--self-test', action='store_true')
    args = parser.parse_args()
    assert math.isfinite(args.seconds) and 0 < args.seconds <= 180
    assert 0 <= args.rounds <= 8 and args.max_lps > 0 and 0 < args.max_branches <= 4096
    assert math.isfinite(args.per_lp_seconds) and args.per_lp_seconds > 0
    budget = WorkBudget(args.seconds, args.max_lps, args.per_lp_seconds)
    radial = {r['instance']: r for r in json.loads(args.radial_screen.read_text())['results']}
    weighted_rows = json.loads(args.weighted_screen.read_text())['results']
    names = [row['instance'] for row in weighted_rows]
    assert len(names) == len(set(names)) == 5, 'the entire five-instance weighted cohort is required'
    weighted = {row['instance']: row for row in weighted_rows}
    prior = json.loads(args.previous_audit.read_text())['secondary']['both']['records']
    control = analytic_control(budget) if args.self_test else None
    output = []
    for index, name in enumerate(names):
        calls_before = budget.lp_solves
        # Reserve a fair wall share for every member; even an exhausted member
        # still receives a record instead of disappearing from the cohort.
        deadline = time.monotonic() + budget.remaining() / (len(names) - index)
        data = collect(args.instance_dir / name)
        uniform_evidence = {k: radial[name][k] for k in ['duals_common_denominator', 'certificates']}
        uniform, a0, mu = replay_uniform_floor(data, uniform_evidence)
        wc = weighted[name]['best_certificate']
        assert wc is not None
        individual, wa0, theta, wmu = replay_weighted_floor(data, wc)
        for source in [radial[name]['source'], weighted[name]['source']]:
            assert all(source[key] == data['source'][key] for key in ['mps_sha256', 'aux_sha256'])
        policies = [[Fraction(1)] * data['n'], theta]
        policy_records = [{'kind': 'uniform', 'theta': ['1'] * data['n']},
                          {'kind': 'global', 'theta': list(map(str, theta))}]
        initial = max(uniform, individual)
        guide = rational(float(prior[name]['private_search']['upper']))
        first_rounds = max(1, args.rounds // 2) if args.local and args.rounds else args.rounds
        low, high, trials, hint = search(data, policies, initial, guide, first_rounds,
                                       budget, deadline, args.max_branches)
        record = {'instance': name, 'source': data['source'],
                  'initial_lower': str(initial), 'uniform_lower': str(uniform),
                  'weighted_lower': str(individual), 'upper_search_guide': str(guide),
                  'upper_search_guide_enters_proof': False,
                  'uniform_evidence': uniform_evidence, 'weighted_evidence': wc,
                  'policies': policy_records, 'trials': trials}
        if args.local and len(record['trials']) < args.rounds and hint is not None and budget.allowance(deadline) >= .01:
            local = local_policy(data, hint, budget, deadline)
            record['local_selection'] = local
            record['local_hint'] = list(map(str, hint))
            record['local_hint_is_feasible_or_upper_certificate'] = False
            if local['valid']:
                candidate = [Fraction(v, local['common_denominator']) for v in local['theta_nums']]
                if candidate not in policies:
                    policies.append(candidate)
                    record['policies'].append({'kind': 'local', 'theta': list(map(str, candidate)),
                                              'common_denominator': local['common_denominator']})
                    # A third policy changes the portfolio; earlier numerical
                    # search ceilings say nothing about its achievable value.
                    high = guide
        rounds_left = args.rounds - len(record['trials'])
        if rounds_left > 0 and budget.allowance(deadline) >= .01:
            low, high, more, hint = search(data, policies, low, high, rounds_left,
                                          budget, deadline, args.max_branches)
            record['trials'].extend(more)
        record['certified_lower'] = str(low)
        record['certified_lower_decimal'] = float(low)
        record['improvement_over_best_individual'] = float(low - initial)
        record['upper_search_bracket_diagnostic'] = str(high)
        record['lp_solves'] = budget.lp_solves - calls_before
        record['complete_trial_count'] = sum(trial['complete'] for trial in record['trials'])
        record['reason'] = 'unconditional lower proof uses only complete exact branch covers'
        output.append(record)
        print(name, 'individual', float(initial), 'portfolio', float(low),
              'certified_trials', record['complete_trial_count'], 'LPs', record['lp_solves'], flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({'elapsed_seconds': time.monotonic() - budget.start,
        'lp_solves': budget.lp_solves, 'cohort': names, 'control': control, 'results': output,
        'note': 'Unconditional bounds; no incumbent cutoff rows. Every accepted trial covers all '
                'policy branch combinations with exact positive emptiness margins. Solver status, '
                'phase-I objective, clipped points and upper search brackets are guidance only. '
                'Failed and interrupted trial certificates are retained; no native timing claim.'}, indent=2) + '\n')


if __name__ == '__main__':
    main()
