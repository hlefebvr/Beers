#!/usr/bin/env python3
"""At most six CGLPs for fixed saved slack-clause witnesses; exact replay.

Run optimization only between timing campaigns. --replay uses only the Python
standard library and no optimization. This is standard disjunctive separation,
not a novelty or native performance claim.
"""
import argparse
from collections import Counter
from fractions import Fraction as Q
import hashlib
import json
import math
from pathlib import Path
import signal
import time

import analyze_conic_triangle_rank as ranks
import prototype_conic_exchange as unit
import prototype_slack_assisted_conic as slack
import replay_common_slack_rank as common_rank
from replay_floor_capped_slack import min_cover
from verify_critical_price_exact import read_aux, read_mps


def encoded_row(row):
    coefficients, rhs = row
    return {'coefficients': [[j, str(v)] for j, v in sorted(coefficients.items()) if v], 'rhs': str(rhs)}


def decoded_row(row):
    return {j: Q(v) for j, v in row['coefficients']}, Q(row['rhs'])


def scaled(coefficients, rhs):
    coefficients = {j: Q(v) for j, v in coefficients.items() if v}
    rhs = Q(rhs)
    scale = Q(1)
    while scale < max([Q(1), abs(rhs)] + [abs(v) for v in coefficients.values()]):
        scale *= 2
    return {j: v / scale for j, v in coefficients.items()}, rhs / scale


def primal_rows(data):
    n = data['n']
    rows = [scaled({i: -Q(v) for i, v in enumerate(w)}, Q(b) - sum(map(Q, w)))
            for w, b in zip(data['W'], data['A'])]
    rows += [scaled({n + i: Q(v) for i, v in enumerate(f)}, b)
             for f, b in zip(data['F'], data['B'])]
    rows += [({i: Q(-1), n + i: Q(1)}, Q(0)) for i in range(n)]
    for j in range(2 * n):
        rows += [({j: Q(-1)}, Q(0)), ({j: Q(1)}, Q(1))]
    return rows


def terms(data, certificate):
    n = data['n']; i = certificate['receiver']; s = certificate['slack_resource']
    return [({i: Q(1), n + i: Q(-1)}, Q(0))] + [
        ({n + j: Q(1)}, Q(0)) for j in certificate['donors']] + [
        scaled({n + j: -Q(f) for j, f in enumerate(data['F'][s])}, -Q(data['B'][s]))]


def exact_common(rows, branches, multipliers, guard=lambda: None):
    """Every nonnegative multiplier vector certifies a term bound, no status premise."""
    assert len(branches) == len(multipliers)
    term_coefficients = []; term_rhs = []
    dimension = 1 + max(j for coefficients, _ in rows for j in coefficients)
    for branch, values in zip(branches, multipliers):
        guard()
        source = rows + [branch]
        assert len(values) == len(source) and all(v >= 0 for v in values)
        coefficients = [Q(0)] * dimension; rhs = Q(0)
        for number, ((row, bound), value) in enumerate(zip(source, values)):
            if number % 32 == 0:
                guard()
            if not value:
                continue
            rhs -= value * bound
            for j, a in row.items():
                coefficients[j] -= value * a
        term_coefficients.append(coefficients); term_rhs.append(rhs)
    # z=(a,y)>=0: larger LHS coefficients and smaller RHS preserve validity.
    coefficients = [max(term[j] for term in term_coefficients) for j in range(dimension)]
    rhs = min(term_rhs)
    return coefficients, rhs


def represented(coefficients, rhs):
    def outward(value, upper):
        candidate = float(value)
        assert math.isfinite(candidate)
        if (upper and Q(candidate) < value) or (not upper and Q(candidate) > value):
            candidate = math.nextafter(candidate, math.inf if upper else -math.inf)
        assert math.isfinite(candidate)
        return candidate
    return [outward(v, True) for v in coefficients], outward(rhs, False)


def evaluate(coefficients, rhs, point):
    norm = sum(abs(v) for v in coefficients)
    violation = rhs - sum(c * z for c, z in zip(coefficients, point))
    return {'exact_violation': str(violation), 'exact_l1_norm': str(norm),
            'exact_l1_normalized_violation': str(violation / norm) if norm else None}


def plain_slack_row(data, certificate):
    n = data['n']; i = certificate['receiver']; s = certificate['slack_resource']; b = Q(data['B'][s])
    coefficients = [Q(0)] * n + list(map(Q, data['F'][s]))
    coefficients[i] -= b; coefficients[n + i] += b
    for j in certificate['donors']:
        coefficients[n + j] -= b
    return coefficients, -b * len(certificate['donors'])


def comparison(data, record, coefficients, rhs):
    basic, bound = plain_slack_row(data, record['selected_certificate'])
    point = list(map(Q, record['availability'] + record['follower']))
    nonzero = next(j for j, v in enumerate(basic) if v)
    scale = coefficients[nonzero] / basic[nonzero]
    return {'selected_boxsum': evaluate(basic, bound, point),
            'exact_positive_multiple_of_selected_boxsum': scale > 0 and
                coefficients == [scale * v for v in basic] and rhs == scale * bound}


def positive_instrument():
    rows = [({0: Q(-1)}, Q(0)), ({0: Q(1)}, Q(1)),
            ({1: Q(-1)}, Q(0)), ({1: Q(1)}, Q(1))]
    branches = [({0: Q(1)}, Q(0)), ({1: Q(1)}, Q(0))]
    multipliers = [[Q(0), Q(0), Q(0), Q(1), Q(1)],
                   [Q(0), Q(1), Q(0), Q(0), Q(1)]]
    coefficients, rhs = exact_common(rows, branches, multipliers)
    assert coefficients == [Q(-1), Q(-1)] and rhs == -1
    evidence = evaluate(coefficients, rhs, [Q(3, 4), Q(3, 4)])
    assert evidence['exact_violation'] == '1/2'
    return {'cut': '-z0-z1 >= -1', 'box_point': ['3/4', '3/4'],
            'exact_replayed': True, 'lp_calls': 0, **evidence}


def aligned_data(instance_dir, source_point, common):
    """Rebuild exact original P in saved item AND raw-resource order before any LP."""
    stem = instance_dir / source_point['instance']
    mps = Path(str(stem) + '.mps.gz')
    if not mps.exists():
        mps = Path(str(stem) + '.mps')
    profit, follower_rows, aux_hash = read_aux(Path(str(stem) + '.aux'))
    row_sense, matrix, columns, rhs, lower, upper, mps_hash = read_mps(mps)
    followers = source_point['follower_names']; follower_set = set(followers)
    leaders = columns - follower_set
    assert len(followers) == len(follower_set) == len(leaders) and follower_set == set(profit)
    assert [profit[y] for y in followers] == list(map(Q, source_point['raw_profits']))
    assert all(lower.get(x, 0) == 0 and upper.get(x) == 1 for x in leaders)
    assert all(lower.get(y, 0) == 0 and (upper.get(y) is None or upper[y] >= 1) for y in followers)
    objective = [r for r in row_sense if row_sense[r] == 'N']; assert len(objective) == 1
    assert not rhs.get(objective[0], 0)
    assert all(matrix[objective[0]].get(y, 0) == profit[y] for y in followers)
    assert not any(matrix[objective[0]].get(x, 0) for x in leaders)
    partners = {}; resource_names = []
    for name in sorted(follower_rows):
        assert row_sense[name] == 'L'
        row = matrix.get(name, {})
        cx = {c: v for c, v in row.items() if c in leaders}
        dy = {c: v for c, v in row.items() if c in follower_set}
        if cx:
            assert len(cx) == len(dy) == 1 and rhs.get(name, 0) == 1
            x, y = next(iter(cx)), next(iter(dy))
            assert cx[x] == dy[y] == 1 and y not in partners and x not in partners.values()
            partners[y] = x
        else:
            assert all(v >= 0 for v in dy.values()) and rhs.get(name, 0) > 0
            resource_names.append(name)
    assert set(partners) == follower_set
    assert [partners[y] for y in followers] == source_point['gate_partner_names']
    unused = set(resource_names); ordered_names = []
    for f, b in zip(source_point['raw_resource_matrix'], source_point['raw_resource_capacities']):
        matches = [r for r in unused if rhs.get(r, 0) == Q(b) and
                   [matrix[r].get(y, 0) for y in followers] == list(map(Q, f))]
        assert len(matches) == 1, 'resource coefficient/RHS identity must be unambiguous'
        ordered_names.append(matches[0]); unused.remove(matches[0])
    assert not unused
    budget_names = sorted(set(row_sense) - follower_rows - set(objective))
    W = []; A = []
    for name in budget_names:
        assert row_sense[name] == 'L' and rhs.get(name, 0) >= 0
        assert all(c in leaders and v >= 0 for c, v in matrix.get(name, {}).items())
        W.append([matrix.get(name, {}).get(partners[y], Q(0)) for y in followers]); A.append(rhs.get(name, Q(0)))
    assert Counter((Q(b), *map(Q, w)) for w, b in zip(W, A)) == Counter(
        (Q(b), *map(Q, w)) for w, b in zip(common['W'], common['A']))
    data = {'instance': stem.name, 'n': len(followers),
            'p': list(map(str, (profit[y] for y in followers))),
            'F': [[str(matrix[r].get(y, 0)) for y in followers] for r in ordered_names],
            'B': [str(rhs.get(r, 0)) for r in ordered_names],
            'W': [list(map(str, w)) for w in W], 'A': list(map(str, A)),
            'source': {'mps': str(mps), 'mps_sha256': mps_hash, 'aux_sha256': aux_hash},
            'resource_names_in_saved_order': ordered_names,
            'follower_names': followers, 'gate_partner_names': [partners[y] for y in followers]}
    assert data['F'] == [[str(Q(v)) for v in row] for row in source_point['raw_resource_matrix']]
    assert data['B'] == [str(Q(v)) for v in source_point['raw_resource_capacities']]
    return data


def fixed_witnesses(inputs):
    faces = inputs['faces']; name = faces['context']['point']['instance']
    selected = [{'label': 'rank-face:' + label, 'instance': name, 'kind': 'rank-face',
                 'availability': witness['availability'], 'follower': witness['follower']}
                for label, witness in faces['witnesses'].items()]
    controls = next(r['witnesses'] for r in inputs['slack_witnesses'] if r['instance'] == name)
    assert len(selected) == 4 and len(controls) == 2
    selected += [{'label': 'slack-control:' + str(i), 'instance': name, 'kind': 'old-slack-positive-control',
                  'availability': w['availability'], 'follower': w['follower'],
                  'selected_certificate': w['certificate']} for i, w in enumerate(controls)]
    assert len(selected) == 6
    return selected


def margins(point, certificate):
    a = list(map(Q, point['availability'])); y = list(map(Q, point['follower']))
    s = certificate['slack_resource']
    return [a[certificate['receiver']] - y[certificate['receiver']]] + [
        y[j] for j in certificate['donors']] + [Q(point['raw_resource_capacities'][s]) -
        sum(Q(f) * v for f, v in zip(point['raw_resource_matrix'][s], y))]


def old_checks(point, inputs, directions):
    name = point['instance']; a = list(map(Q, point['availability'])); y = list(map(Q, point['follower']))
    assert name == inputs['floor_instance']
    units = [r['certificate'] for r in inputs['units'] if r['instance'] == name]
    old_ranks = next(r['rows'] for r in inputs['old_rank_rows'] if r['instance'] == name)
    profit = sum(Q(p) * v for p, v in zip(point['raw_profits'], y))
    families = {'saved_full_unit': [unit.violation(point, c) for c in units],
                'saved_plain_slack': [slack.violation(point, c) for c in directions],
                'saved_unit_triangle_rank': [ranks.exact_violation(point, r['receivers'], r['donors']) for r in old_ranks],
                'constant_global_floors': [Q(v) - profit for v in inputs['floors'].values()]}
    caps = {}
    def cap(s, floor):
        key = (s, floor)
        if key not in caps:
            caps[key] = Q(point['raw_resource_capacities'][s]) - Q(min_cover(
                point['raw_resource_matrix'][s], point['raw_profits'], floor)['exact_resource_minimum'])
        assert caps[key] > 0
        return caps[key]
    families['saved_floor_capped_slack'] = []
    for c in directions:
        s = c['slack_resource']; b = Q(point['raw_resource_capacities'][s])
        residual = b - sum(Q(f) * v for f, v in zip(point['raw_resource_matrix'][s], y))
        for floor in map(Q, inputs['floors'].values()):
            if profit >= floor:
                families['saved_floor_capped_slack'].append(a[c['receiver']] - y[c['receiver']] +
                    sum(y[j] for j in c['donors']) + residual / cap(s, floor) - len(c['donors']) - 1)
    families['saved_common_slack_rank'] = []
    families['saved_floor_capped_common_slack_rank'] = []
    for r in inputs['common_rank_rows']:
        if r['instance'] == name:
            families['saved_common_slack_rank'].append(Q(common_rank.evaluate(point, r['receivers'],
                r['donors'], r['resource'], point['raw_resource_capacities'][r['resource']])['exact_rank_violation']))
            for floor in map(Q, inputs['floors'].values()):
                if profit >= floor:
                    families['saved_floor_capped_common_slack_rank'].append(Q(common_rank.evaluate(
                        point, r['receivers'], r['donors'], r['resource'], cap(r['resource'], floor))['exact_rank_violation']))
    return {'profit': str(profit), 'families': {label: {'row_count': len(values),
                'violated': sum(v > 0 for v in values), 'max_exact_violation': str(max(values)) if values else None}
                for label, values in families.items()},
            'all_checked_old_rows_satisfied': all(v <= 0 for values in families.values() for v in values),
            'scope': 'Saved families only; floor premises inherited from prior certified artifacts.'}


def solve_cglp(rows, branches, point, seconds):
    # Import numerical libraries only on the optimization route, never replay.
    import numpy as np
    from scipy.optimize import linprog, OptimizeWarning
    from scipy.sparse import coo_matrix
    import warnings
    d = len(point); block = len(rows) + 1; t = len(branches); columns = 2 * d + 1 + t * block
    delta = 2 * d; eq = []; inequalities = []
    for s, branch in enumerate(branches):
        base = 2 * d + 1 + s * block
        identity = [[(j, 1.), (d + j, -1.)] for j in range(d)]
        rhs = [(delta, 1.)]
        for k, (row, bound) in enumerate(rows + [branch]):
            for j, value in row.items():
                identity[j].append((base + k, float(value)))
            if bound:
                rhs.append((base + k, float(bound)))
        eq.extend(identity); inequalities.append(rhs)
    inequalities.append([(j, 1.) for j in range(2 * d)])
    def matrix(source):
        entries = [(i, j, value) for i, row in enumerate(source) for j, value in row if value]
        return coo_matrix(([v for _, _, v in entries], ([i for i, _, _ in entries],
            [j for _, j, _ in entries])), shape=(len(source), columns)).tocsr()
    cost = np.r_[np.asarray(point), -np.asarray(point), -1., np.zeros(t * block)]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', OptimizeWarning)
        result = linprog(cost, A_ub=matrix(inequalities), b_ub=[0.] * t + [1.],
            A_eq=matrix(eq), b_eq=np.zeros(t * d),
            bounds=[(0., None)] * (2 * d) + [(None, None)] + [(0., None)] * (t * block),
            method='highs-ds', options={'threads': 1, 'time_limit': seconds,
                'primal_feasibility_tolerance': 1e-9, 'dual_feasibility_tolerance': 1e-9})
    record = {'status': int(result.status), 'message': str(result.message), 'solver_success': bool(result.success),
              'columns': columns, 'equalities': t * d}
    if result.x is None or not all(math.isfinite(float(v)) for v in result.x):
        return record, None
    # LP status is not a proof premise. Clamp finite negative guidance to zero;
    # then exact binary64 Fractions give valid per-term Farkas combinations.
    values = [[max(0., float(v)) for v in result.x[2 * d + 1 + s * block:2 * d + 1 + (s + 1) * block]]
              for s in range(t)]
    record['multiplier_binary64_hex'] = [[[i, value.hex()] for i, value in enumerate(term) if value]
                                         for term in values]
    return record, [[Q(v) for v in term] for term in values]


def replay_record(data, record):
    rows = primal_rows(data); point = list(map(Q, record['availability'] + record['follower']))
    assert all(sum(c * point[j] for j, c in row.items()) <= b for row, b in rows)
    if 'cut' not in record:
        return 0
    cut = record['cut']; branches = terms(data, record['selected_certificate'])
    multipliers = []
    for term in record['cglp']['multiplier_binary64_hex']:
        values = [Q(0)] * (len(rows) + 1); seen = set()
        for i, value in term:
            assert 0 <= i < len(values) and i not in seen
            seen.add(i); candidate = float.fromhex(value); assert math.isfinite(candidate) and candidate >= 0
            values[i] = Q(candidate)
        multipliers.append(values)
    coefficients, rhs = exact_common(rows, branches, multipliers)
    assert list(map(str, coefficients)) == cut['exact_coefficients'] and str(rhs) == cut['exact_rhs']
    binary, binary_rhs = represented(coefficients, rhs)
    assert binary == cut['binary64_coefficients'] and binary_rhs == cut['binary64_rhs']
    assert evaluate(list(map(Q, binary)), Q(binary_rhs), point) == cut['stored_rational_witness']
    assert evaluate(list(map(Q, binary)), Q(binary_rhs), list(map(Q, map(float, point)))) == cut['binary64_guidance']
    assert comparison(data, record, coefficients, rhs) == cut['boxsum_comparison']
    assert cut['additional_content_witness'] == (Q(cut['stored_rational_witness']['exact_violation']) > 0 and
        record['old_checks']['all_checked_old_rows_satisfied'])
    return len(branches)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=Path('research/lp-lp-cuts/results/common_slack_rank/fixed-screen.json'))
    parser.add_argument('--instance-dir', type=Path)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--replay', type=Path)
    parser.add_argument('--seconds', type=float, default=10.)
    args = parser.parse_args()
    if args.replay:
        report = json.loads(args.replay.read_text()); assert positive_instrument() == report['positive_instrument']
        if 'data' not in report:
            assert report['lp_calls'] == 0
            print(json.dumps({'terms_replayed': 0, 'lp_calls': 0, 'positive_instrument': True,
                              'budget_stop_before_data': True})); return
        source_bytes = Path(report['input_path']).read_bytes()
        assert hashlib.sha256(source_bytes).hexdigest() == report['input_sha256']
        source = json.loads(source_bytes); inputs = source['inputs']
        inputs['common_rank_rows'] = source['analysis']['triangles']
        point = next(p for p in inputs['points'] if p['instance'] == report['data']['instance'])
        assert report['data']['F'] == [[str(Q(v)) for v in row] for row in point['raw_resource_matrix']]
        assert report['data']['B'] == list(map(lambda v: str(Q(v)), point['raw_resource_capacities']))
        assert report['data']['p'] == list(map(lambda v: str(Q(v)), point['raw_profits']))
        directions = [r['certificate'] for r in inputs['directions'] if r['instance'] == point['instance']]
        for record in report['records']:
            if 'old_checks' in record:
                witness = dict(point, **record)
                assert old_checks(witness, inputs, directions) == record['old_checks']
            if 'selected_certificate' in record:
                slack.replay(point, record['selected_certificate'])
        count = sum(replay_record(report['data'], r) for r in report['records'])
        print(json.dumps({'terms_replayed': count, 'lp_calls': 0, 'positive_instrument': True})); return
    assert args.instance_dir and args.output and 0 < args.seconds <= 10
    started = time.monotonic(); deadline = started + args.seconds
    report = {'records': [], 'lp_calls': 0, 'max_lp_calls': 6, 'solver_threads': 1,
              'budget_seconds': args.seconds, 'positive_instrument': positive_instrument(),
              'note': 'Standard slack-blocker disjunctive CGLP; no native performance or novelty claim.'}
    def guard(*unused):
        if time.monotonic() >= deadline:
            raise TimeoutError('ten-second total computation allowance exhausted')
    signal.signal(signal.SIGALRM, guard)
    signal.setitimer(signal.ITIMER_REAL, args.seconds)
    try:
        content = args.input.read_bytes(); source = json.loads(content); inputs = source['inputs']
        inputs['common_rank_rows'] = source['analysis']['triangles']
        selected = fixed_witnesses(inputs); report['records'] = selected
        source_point = next(p for p in inputs['points'] if p['instance'] == selected[0]['instance'])
        data = aligned_data(args.instance_dir, source_point, inputs['faces']['context']['common'])
        report.update(data=data, input_sha256=hashlib.sha256(content).hexdigest(), input_path=str(args.input))
        rows = primal_rows(data)
        direction_records = [r for r in inputs['directions'] if r['instance'] == source_point['instance']]
        directions = [r['certificate'] for r in direction_records]
        for c in directions:
            guard(); slack.replay(source_point, c)
        for r in inputs['units']:
            if r['instance'] == source_point['instance']:
                guard(); assert unit.replay_direction(source_point, r['certificate']) > 0
        for r in next(r['rows'] for r in inputs['old_rank_rows'] if r['instance'] == source_point['instance']):
            assert ranks.triangle_proof(r['certificates']) == r['proof']
        # Check every fixed point and prior family before the first CGLP call.
        for record in selected:
            guard(); point = dict(source_point, **record)
            exact_point = list(map(Q, record['availability'] + record['follower']))
            assert all(sum(c * exact_point[j] for j, c in row.items()) <= b for row, b in rows)
            record['exact_original_P_feasible'] = True
            record['old_checks'] = old_checks(point, inputs, directions)
            if 'selected_certificate' not in record:
                eligible = [c for c in directions if all(v > 0 for v in margins(point, c))]
                if not eligible:
                    record['inactive'] = 'every saved clause contains a zero blocker; point is on a branch'
                    continue
                record['selected_certificate'] = min(eligible, key=lambda c: (
                    -Q(evaluate(*plain_slack_row(data, c), exact_point)['exact_l1_normalized_violation']), c['receiver'],
                    tuple(c['donors']), c['slack_resource']))
            certificate = record['selected_certificate']; slack.replay(source_point, certificate)
            record['selected_plain_slack_violation'] = str(slack.violation(point, certificate))
            record['blocker_margins'] = list(map(str, margins(point, certificate)))
        # Positive controls receive the first bounded calls, without changing
        # the six fixed witnesses or choosing clauses from subsequent results.
        for record in sorted(selected, key=lambda r: r['kind'] != 'old-slack-positive-control'):
            guard()
            if 'inactive' in record:
                continue
            if deadline - time.monotonic() < .1:
                record['inactive'] = 'insufficient remaining global budget'; continue
            assert report['lp_calls'] < 6
            point = list(map(Q, record['availability'] + record['follower']))
            branches = terms(data, record['selected_certificate'])
            report['lp_calls'] += 1
            cglp, multipliers = solve_cglp(rows, branches, list(map(float, point)), min(1., deadline - time.monotonic()))
            record['cglp'] = cglp
            if multipliers is None:
                continue
            guard(); coefficients, rhs = exact_common(rows, branches, multipliers, guard)
            binary, binary_rhs = represented(coefficients, rhs)
            evaluation = evaluate(list(map(Q, binary)), Q(binary_rhs), point)
            record['cut'] = {'exact_coefficients': list(map(str, coefficients)), 'exact_rhs': str(rhs),
                'binary64_coefficients': binary, 'binary64_rhs': binary_rhs,
                'boxsum_comparison': comparison(data, record, coefficients, rhs),
                'stored_rational_witness': evaluation,
                'binary64_guidance': evaluate(list(map(Q, binary)), Q(binary_rhs), list(map(Q, map(float, point)))),
                'additional_content_witness': Q(evaluation['exact_violation']) > 0 and
                    record['old_checks']['all_checked_old_rows_satisfied']}
            replay_record(data, record)
            print(record['label'], cglp['status'], evaluation['exact_violation'], flush=True)
    except TimeoutError as error:
        report['budget_stop'] = str(error)
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
    for record in report['records']:
        if 'cglp' not in record and 'inactive' not in record:
            record['inactive'] = 'global budget exhausted before CGLP'
    report['compute_elapsed_seconds'] = time.monotonic() - started
    report['positive_saved_controls_separated'] = sum(r['kind'] == 'old-slack-positive-control' and
        'cut' in r and Q(r['cut']['stored_rational_witness']['exact_violation']) > 0 for r in report['records'])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
