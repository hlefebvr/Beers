#!/usr/bin/env python3
"""Budget-lifted hybrid clipped response: source-only until root schedules --solve.

--self-test, --prepare-only and --replay use stdlib and perform zero LPs.
--solve permits one fixed-q robust LP per each of seven stored private points.
No old source, native solver, build or capture is changed or invoked.
"""
import argparse
import copy
from fractions import Fraction as Q
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import time
import warnings

import prototype_exchange_recourse_affine as affine
import screen_fresh_recourse_diagonal as fresh
import screen_exchange_recourse_policy as floors

RESEARCH = Path(__file__).resolve().parents[1]
DEFAULT_SOURCE = RESEARCH / 'results/fresh-recourse-diagonal-screen.json'
DEFAULT_PLAN = RESEARCH / 'results/hybrid-clipped-policy-plan.json'
DEFAULT_READY = RESEARCH / 'results/hybrid-clipped-policy-ready.json'
DEFAULT_OUTPUT = RESEARCH / 'results/hybrid-clipped-policy-screen.json'
TIMING_COMPLETE = Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023/high7-native-diagonal-policy-repeat-controller-complete.txt')


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def object_digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def feasible_q(data, q):
    n, _, F, b, _, _ = affine.policy.canonical(data)
    q = list(map(Q, q))
    assert len(q) == n and all(0 <= x <= 1 for x in q)
    assert all(sum(f * x for f, x in zip(row, q)) <= cap for row, cap in zip(F, b))
    return q


def select(data, q, availability):
    n, p, _, _, _, _ = affine.policy.canonical(data)
    q = feasible_q(data, q); a = list(map(Q, availability))
    assert len(a) == n and len(set(data['follower_names'])) == n
    scores = [pp * (min(aa, qq) - qq * aa) for pp, aa, qq in zip(p, a, q)]
    selected = sorted((i for i in range(n) if scores[i] > 0),
                      key=lambda i: (-scores[i], data['follower_names'][i]))[:3]
    return {'indices': selected, 'names': [data['follower_names'][i] for i in selected],
            'exact_positive_gains': [str(scores[i]) for i in selected],
            'all_exact_pointwise_gains': list(map(str, scores)),
            'rule': 'top at most3 strictly positive exact p_i*(min(a_i,q_i)-q_i*a_i); lexical follower-name ties',
            'point_for_selection': 'exact1-x from original stored point; no clipping'}


def terms(data, q, selected):
    n, p, _, _, _, _ = affine.policy.canonical(data)
    q = feasible_q(data, q); K = list(selected)
    assert len(K) <= 3 and len(set(K)) == len(K) and all(type(i) is int and 0 <= i < n for i in K)
    out = []
    for bits in itertools.product((0, 1), repeat=len(K)):
        h = [pp * qq for pp, qq in zip(p, q)]; constant = Q(0)
        for i, saturated in zip(K, bits):
            if saturated:
                constant += p[i] * q[i]; h[i] = Q(0)
            else:
                h[i] = p[i]
        out.append((constant, h))
    assert len(out) == 2 ** len(K)
    return out


def certify(data, q, selected, v, multipliers):
    n, p, _, _, W, B = affine.policy.canonical(data)
    branch_terms = terms(data, q, selected); v = list(map(Q, v))
    assert len(v) == n and all(0 <= x <= cap and Q(float(x)) == x for x, cap in zip(v, p))
    assert len(multipliers) == len(branch_terms), 'all2^K branch multipliers required'
    c = [sum(w) - cap for w, cap in zip(W, B)]
    bounds, residuals, clipped = [], [], []
    for (constant, h), candidate in zip(branch_terms, multipliers):
        lam = [max(Q(0), Q(x)) for x in candidate['lambda']]
        assert len(lam) == len(W)
        residual = [h[j] - v[j] - sum(row[j] * x for row, x in zip(W, lam)) for j in range(n)]
        lower = constant + sum(x * rhs for x, rhs in zip(lam, c)) + sum(min(Q(0), x) for x in residual)
        bounds.append(lower); residuals.append(list(map(str, residual))); clipped.append(list(map(str, lam)))
    beta = min(bounds)
    return {'exact_beta': str(beta), 'binary_beta_down': affine.down(beta),
            'v_binary64_exact': list(map(str, v)), 'q_effective': list(map(str, feasible_q(data, q))),
            'selected': list(selected), 'terms': len(bounds), 'expected_terms': 2 ** len(selected),
            'branch_lower_bounds': list(map(str, bounds)), 'branch_box_residuals': residuals,
            'clipped_nonnegative_multipliers': clipped,
            'guidance_restriction': 'fixed feasible q; at most3 clipped coordinates;0<=v_i<=p_i; beta free; nonexhaustive'}


def replay_result(data, result, point):
    cert = certify(data, **result['proof']); row = affine.map_row(data, cert)
    assert result['certificate'] == cert
    assert result['original_row'] == row
    assert result['evaluation'] == affine.evaluate(data, cert, row, point)
    return True


def compare(result, diagonal, uniform):
    if 'evaluation' not in result:
        return {'status': 'no independently certified hybrid row'}
    demand = Q(result['evaluation']['exact_original_published_required_profit_at_stored_point'])
    upper = Q(diagonal['certificate']['exact_best_diagonal_upper'])
    uniform_hi = Q(uniform['conservative_print_interval'][1])
    return {'exact_published_demand_minus_entire_diagonal_upper': str(demand - upper),
            'certified_above_entire_diagonal_family': demand > upper,
            'certified_above_entire_diagonal_by_1e_6': demand - upper > Q(1, 10**6),
            'exact_published_demand_minus_inherited_uniform_interval_upper': str(demand - uniform_hi),
            'above_inherited_logged_uniform_interval': demand > uniform_hi,
            'above_both_comparators_by_1e_6': demand - max(upper, uniform_hi) > Q(1, 10**6)}


def solve(data, q, selected, a, point, seconds):
    started = time.monotonic()
    import numpy as np
    from scipy.optimize import linprog, OptimizeWarning
    from scipy.sparse import lil_matrix
    n, p, _, _, W, B = affine.policy.canonical(data)
    branch_terms = terms(data, q, selected); T = len(branch_terms); m = len(W)
    # beta | v | per-term lambda,mu. q is fixed input, never a variable.
    first = n + 1; size = first + T * (m + n); rows = T * (n + 1)
    M = lil_matrix((rows, size)); rhs = np.zeros(rows)
    c = [sum(w) - cap for w, cap in zip(W, B)]
    for t, (constant, h) in enumerate(branch_terms):
        start = first + t * (m + n); row = t * (n + 1)
        for j in range(n):
            M[row + j, 1 + j] = 1
            for k, w in enumerate(W):
                M[row + j, start + k] = float(w[j])
            M[row + j, start + m + j] = -1; rhs[row + j] = float(h[j])
        M[row + n, 0] = 1
        for k, cc in enumerate(c):
            M[row + n, start + k] = -float(cc)
        M[row + n, start + m:start + m + n] = 1; rhs[row + n] = float(constant)
    objective = np.zeros(size); objective[0] = -1; objective[1:1 + n] = [-float(aa) for aa in a]
    bounds = [(None, None)] + [(0, float(pp)) for pp in p] + [(0, None)] * (T * (m + n))
    record = {'lp_calls': 0, 'columns': size, 'rows': rows, 'expected_terms': T}
    remaining = seconds - (time.monotonic() - started)
    if remaining <= 0:
        return {**record, 'reason': 'setup exhausted per-call allowance', 'seconds': time.monotonic() - started}
    try:
        record['lp_calls'] = 1
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', OptimizeWarning)
            result = linprog(objective, A_ub=M.tocsr(), b_ub=rhs, bounds=bounds, method='highs-ds',
                             options={'threads': 1, 'time_limit': remaining, 'maxiter': 200000})
        record.update({'status': int(result.status), 'message': result.message, 'simplex_iterations': int(result.nit)})
        if result.x is None or not np.all(np.isfinite(result.x)):
            record['reason'] = 'no finite guidance; no certified hybrid row'; return record
        v = affine.repair_v(data, result.x[1:1 + n]); multipliers = []
        for t in range(T):
            start = first + t * (m + n)
            multipliers.append({'lambda': [str(Q(float(x))) for x in result.x[start:start + m]],
                                'mu_guidance_only': [str(Q(float(x))) for x in result.x[start + m:start + m + n]]})
        proof = {'q': list(map(str, q)), 'selected': list(selected), 'v': v, 'multipliers': multipliers}
        cert = certify(data, **proof); row = affine.map_row(data, cert)
        record.update({'proof': proof, 'certificate': cert, 'original_row': row,
                       'evaluation': affine.evaluate(data, cert, row, point)})
    except Exception as error:
        record['error'] = repr(error)
    finally:
        record['seconds'] = time.monotonic() - started
    return record


def self_test():
    data = {'n': 2, 'p': [1, 1], 'F': [[1, 1]], 'B': [1], 'W': [[1, 1]], 'A': ['1/2'],
            'follower_names': ['yB', 'yA'], 'gate_partner_names': ['xA', 'xB']}
    q = ['1/2', '1/2']; a = [Q(3, 4), Q(3, 4)]
    chosen = select(data, q, a); assert chosen['indices'] == [1, 0]  # lexical names break exact ties
    proof = {'q': q, 'selected': chosen['indices'], 'v': ['0', '0'],
             'multipliers': [{'lambda': ['1']}, {'lambda': ['1']}, {'lambda': ['1']}, {'lambda': ['0']}]}
    cert = certify(data, **proof); assert cert['exact_beta'] == '1' and cert['terms'] == 4
    point = {'point': {'xA': .25, 'xB': .25, 'yA': .25, 'yB': .5}}
    row = affine.map_row(data, cert); evaluation = affine.evaluate(data, cert, row, point)
    assert Q(evaluation['exact_original_published_required_profit_at_stored_point']) == 1
    # Entire diagonal envelope: p_i*a_i=3/4 and q0+q1<=1.
    entire_diagonal_upper = Q(3, 4)
    assert Q(evaluation['exact_original_published_violation']) == Q(1, 4)
    assert Q(evaluation['exact_original_published_required_profit_at_stored_point']) > entire_diagonal_upper
    # All branch affine minima occur at these three genuine leader vertices.
    vertices = [(Q(1, 2), Q(1)), (Q(1), Q(1, 2)), (Q(1), Q(1))]
    for av in vertices + [tuple(a)]:
        response = [min(aa, Q(qq)) for aa, qq in zip(av, q)]
        assert sum(response) <= 1 and all(yy <= aa for yy, aa in zip(response, av))
        value = min(C + sum(hh * aa for hh, aa in zip(H, av)) for C, H in terms(data, q, chosen['indices']))
        assert value == sum(response) == 1
    # Box-only root chord gives3/4 at the point; removing the leader budget
    # must destroy the constant1 claim under exact recertification.
    box_data = dict(data, A=['2'])
    assert Q(certify(box_data, **proof)['exact_beta']) <= 0
    # Nonzero binary v verifies reversed original gate mapping and exact omission.
    shifted = copy.deepcopy(proof); shifted['v'] = ['1/4', '0']
    shifted_cert = certify(data, **shifted); shifted_row = affine.map_row(data, shifted_cert)
    assert shifted_row['coefficients']['xA'] == .25 and 'xB' not in shifted_row['coefficients']
    tiny = copy.deepcopy(proof); tiny['v'] = [str(Q(2**-40)), '0']
    tiny_cert = certify(data, **tiny); tiny_row = affine.map_row(data, tiny_cert)
    assert tiny_row['omitted_positive_coefficients']['xA'] == str(Q(2**-40))
    assert Q(tiny_row['lower']) <= Q(tiny_row['exact_uncompensated_lower']) - Q(2**-40)
    payload = {'proof': proof, 'certificate': cert, 'original_row': row, 'evaluation': evaluation}
    assert replay_result(data, payload, point)
    rejected = []
    for label, mutate in (
            ('cached beta', lambda r: r['certificate'].update(exact_beta='2')),
            ('published RHS', lambda r: r['original_row'].update(lower=math.nextafter(row['lower'], math.inf))),
            ('infeasible q', lambda r: r['proof'].update(q=['1', '1'])),
            ('omitted branch', lambda r: r['proof']['multipliers'].pop()),
            ('changed selected K', lambda r: r['proof'].update(selected=[1])),
            ('duplicate coordinate', lambda r: r['proof'].update(selected=[1, 1])),
            ('v above profit', lambda r: r['proof'].update(v=['2', '0'])),
            ('nonbinary v', lambda r: r['proof'].update(v=['1/3', '0']))):
        altered = copy.deepcopy(payload); mutate(altered)
        try:
            replay_result(data, altered, point)
        except AssertionError:
            rejected.append(label)
        else:
            raise AssertionError('poisoned hybrid proof accepted: ' + label)
    # Negative multiplier guidance is safely clamped, never trusted as dual feasibility.
    clamped = copy.deepcopy(proof); clamped['multipliers'][0]['lambda'] = ['-1']
    assert certify(data, **clamped)['clipped_nonnegative_multipliers'][0] == ['0']
    inactive = select(data, ['1', '0'], a); assert inactive['indices'] == []
    # Exercise genuine hybrid coordinates outsideK, including zero availability.
    hybrid_data = {'n': 4, 'p': [4, 3, 2, 1], 'F': [[1, 1, 1, 1]], 'B': [1],
                   'W': [[1, 1, 1, 1]], 'A': [2]}
    hybrid_q = [Q(1, 4)] * 4; hybrid_K = [0, 2, 3]
    for av in itertools.product((Q(0), Q(1, 2), Q(1)), repeat=4):
        response = [min(aa, qq) if i in hybrid_K else aa * qq for i, (aa, qq) in enumerate(zip(av, hybrid_q))]
        assert all(0 <= yy <= qq and yy <= aa for yy, qq, aa in zip(response, hybrid_q, av))
        assert sum(response) <= 1
        value = min(C + sum(hh * aa for hh, aa in zip(H, av)) for C, H in terms(hybrid_data, hybrid_q, hybrid_K))
        assert value == sum(pp * yy for pp, yy in zip(hybrid_data['p'], response))
    return {'passed': True, 'lp_calls': 0, 'analytic_data': data, 'selection': chosen,
            'strictness_proof': proof, 'strictness_certificate': cert, 'original_row': row,
            'evaluation': evaluation, 'entire_diagonal_upper': str(entire_diagonal_upper),
            'exact_diagonal_strictness': '1/4', 'uniform_comparison': 'uniform floor equals1 here; no strictness claim over uniform',
            'box_without_budget_certificate': certify(box_data, **proof),
            'tiny_omission_original_row': tiny_row, 'rejected_bad_proofs': rejected}


def context(source_path, uniform_path):
    source = json.loads(source_path.read_text())
    _, _, points = fresh.capture(Path(source['capture_folder']))
    census_path = Path(source['census_path']); assert digest(census_path) == source['census_sha256']
    census = json.loads(census_path.read_text()); uniform = json.loads(uniform_path.read_text())
    eligible = {r['instance']: r for r in census['records'] if r.get('proposed_lp_lp_preeligible')}
    assert len(source['records']) == len(points) == len(eligible) == 7
    assert {r['instance'] for r in source['records']} == set(eligible) == {p['instance'] for p in points}
    return source, points, eligible, uniform


def prepare_case(old, point, eligible, uniform):
    assert old['saved_private_point'] == point and old['instance'] == point['instance']
    data, a, binding = fresh.bind(floors.load(eligible), point)
    assert data == old['data'] and binding == old['binding']
    diagonal = old['diagonal']; certificate, row = fresh.certify_diagonal(data, a, **diagonal['proof'])
    assert certificate == diagonal['certificate'] and row == diagonal['original_row']
    pseudo = {'v_binary64_exact': certificate['actual_coefficients_exact'], 'exact_beta': '0'}
    assert affine.evaluate(data, pseudo, row, point) == diagonal['evaluation']
    q = feasible_q(data, diagonal['proof']['q']); selection = select(data, q, a)
    return {'instance': point['instance'], 'data': data, 'binding': binding,
            'saved_private_point': point, 'q': list(map(str, q)), 'selection': selection,
            'baseline_diagonal': diagonal, 'uniform_reference': floors.reference(eligible, uniform),
            'source_record_sha256': object_digest(old)}


def sources():
    # Include every imported math/structure reader that could change this proof.
    directory = Path(__file__).resolve().parent
    names = ['prototype_hybrid_clipped_policy.py', 'prototype_exchange_recourse_affine.py',
             'prototype_exchange_recourse_policy.py', 'screen_fresh_recourse_diagonal.py',
             'screen_exchange_recourse_affine.py', 'screen_exchange_recourse_policy.py',
             'verify_conic_native_census.py', 'verify_critical_price_exact.py']
    result = {str(directory / name): digest(directory / name) for name in names}
    document = RESEARCH / 'docs/hybrid_clipped_policy_plan.md'
    result[str(document)] = digest(document)
    return result


def frozen_selection(record):
    return {k: record[k] for k in ('instance', 'q', 'selection', 'source_record_sha256')}


def replay(screen):
    assert all(digest(path) == sha for path, sha in screen['input_sha256'].items())
    source, points, eligible, uniform = context(Path(screen['source_path']), Path(screen['uniform_reference_path']))
    assert len(screen['records']) == len(source['records']) == 7
    count = 0
    for old, point, record in zip(source['records'], points, screen['records']):
        try:
            prepared = prepare_case(old, point, eligible[point['instance']], uniform)
        except Exception as error:
            assert record['status'] == 'input/profile/certificate refusal' and record['error'] == repr(error)
            assert record.get('result', {}).get('lp_calls', 0) == 0
            continue
        for key, value in prepared.items():
            assert record[key] == value, key
        result = record['result']
        if 'certificate' in result:
            assert result['proof']['q'] == prepared['q']
            assert result['proof']['selected'] == prepared['selection']['indices']
            assert replay_result(prepared['data'], result, point)
            count += 1
        assert compare(result, prepared['baseline_diagonal'], prepared['uniform_reference']) == record['comparison']
    return {'cases': 7, 'exact_hybrid_results_replayed': count, 'lp_calls': 0}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--self-test', action='store_true'); mode.add_argument('--prepare-only', action='store_true')
    mode.add_argument('--solve', action='store_true'); mode.add_argument('--replay', type=Path)
    parser.add_argument('--source', type=Path, default=DEFAULT_SOURCE)
    parser.add_argument('--uniform-reference', type=Path, default=RESEARCH / 'results/high7_global_menu/analysis.json')
    parser.add_argument('--plan', type=Path, default=DEFAULT_PLAN); parser.add_argument('--ready', type=Path, default=DEFAULT_READY)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--timing-completion', type=Path, default=TIMING_COMPLETE)
    args = parser.parse_args()
    if args.self_test:
        result = self_test()
        if args.output:
            args.output.write_text(json.dumps(result, indent=2) + '\n')
        print(json.dumps(result, indent=2)); return
    if args.replay:
        print(json.dumps(replay(json.loads(args.replay.read_text())))); return
    if args.solve:
        assert args.timing_completion.is_file(), 'native timing completion or explicitly coordinated idle marker required'
    started = time.monotonic()
    source, points, eligible, uniform = context(args.source, args.uniform_reference)
    if args.prepare_only:
        test = self_test(); assert test['passed']
        prepared = [prepare_case(old, point, eligible[point['instance']], uniform)
                    for old, point in zip(source['records'], points)]
        dependencies = sources()
        inputs = {str(args.source): digest(args.source), str(args.uniform_reference): digest(args.uniform_reference),
                  source['census_path']: digest(source['census_path'])}
        capture_folder = Path(source['capture_folder'])
        inputs.update({str(capture_folder / name): digest(capture_folder / name)
                       for name in ('COMPLETE.json', 'capture-metadata.json', 'points.json')})
        plan = {'status': 'FROZEN SOURCE-ONLY;0LPs; root schedules only after native diagonal63 timings or coordinated idle',
                'timing_completion_required': str(args.timing_completion),
                'source_path': str(args.source), 'uniform_reference_path': str(args.uniform_reference),
                'input_sha256': inputs, 'source_sha256': dependencies,
                'profile': fresh.PROFILE, 'cases': 7, 'max_lp_calls': 7, 'max_lp_calls_per_case': 1,
                'seconds_per_call_including_setup': 1, 'seconds_per_case_including_binding_certificate': 10,
                'solver_threads': 1, 'simplex_iteration_limit_per_call': 200000,
                'max_selected_coordinates': 3, 'selected': [frozen_selection(r) for r in prepared],
                'inactive_handling': 'retain; no LP whenK empty; certify existing fixed-q diagonal row withzero multipliers',
                'policy': 'T_i=min(a_i,q_i) onK;T_i=q_i*a_i elsewhere; fixed feasibleq fromprior fresh bestdiagonal proof',
                'comparators': ['ENTIRE bestdiagonal exactdualupper at same stored privatepoint', 'inherited loggeduniform floor interval'],
                'retain': 'all7 cases;negative,inactive,no-guidance,timeout,unattempted,certificate refusal;no replacements or retries',
                'scope': 'private declared BUILD+SD firstpoint; not mainrootbound, timing benefit or novelty claim'}
        args.plan.write_text(json.dumps(plan, indent=2) + '\n')
        ready = {'ready': True, 'executed_lp_calls': 0, 'pure_analytic_controls_passed': True,
                 'plan_path': str(args.plan), 'plan_sha256': digest(args.plan),
                 'source_sha256': dependencies, 'input_sha256': inputs,
                 'pure_analytic_controls_object_sha256': object_digest(test),
                 'selected_case_hashes': {r['instance']: object_digest(frozen_selection(r)) for r in prepared}}
        args.ready.write_text(json.dumps(ready, indent=2) + '\n')
        print(json.dumps({'prepared': len(prepared), 'lp_calls': 0, 'plan': str(args.plan), 'ready': str(args.ready)})); return
    plan = json.loads(args.plan.read_text()); ready = json.loads(args.ready.read_text())
    assert ready['ready'] and ready['executed_lp_calls'] == 0 and digest(args.plan) == ready['plan_sha256']
    assert sources() == plan['source_sha256'] == ready['source_sha256']
    assert all(digest(path) == sha for path, sha in plan['input_sha256'].items())
    assert str(args.source) == plan['source_path'] and str(args.uniform_reference) == plan['uniform_reference_path']
    for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ[key] = '1'
    output = args.output or DEFAULT_OUTPUT
    result = {'plan_path': str(args.plan), 'plan_sha256': digest(args.plan), **plan,
              'timing_completion_path': str(args.timing_completion), 'timing_completion_sha256': digest(args.timing_completion),
              'status': 'screen running; alloutcomes retained', 'lp_calls': 0, 'records': []}
    for ordinal, (old, point) in enumerate(zip(source['records'], points)):
        case_started = started if ordinal == 0 else time.monotonic()
        record = {'instance': point['instance']}; result['records'].append(record)
        try:
            record.update(prepare_case(old, point, eligible[point['instance']], uniform))
            assert frozen_selection(record) == plan['selected'][ordinal]
            assert object_digest(frozen_selection(record)) == ready['selected_case_hashes'][record['instance']]
            selection = record['selection']['indices']; remaining = 10 - (time.monotonic() - case_started)
            if not selection:
                n, p, _, _, W, _ = affine.policy.canonical(record['data'])
                proof = {'q': record['q'], 'selected': [],
                         'v': affine.repair_v(record['data'], [float(pp * Q(qq)) for pp, qq in zip(p, record['q'])]),
                         'multipliers': [{'lambda': ['0'] * len(W)}]}
                cert = certify(record['data'], **proof); row = affine.map_row(record['data'], cert)
                record['result'] = {'lp_calls': 0, 'reason': 'inactive K; certified fixed-q diagonal fallback',
                                    'proof': proof, 'certificate': cert, 'original_row': row,
                                    'evaluation': affine.evaluate(record['data'], cert, row, point)}
            elif remaining <= 0:
                record['result'] = {'lp_calls': 0, 'reason': 'unattempted:10s percase allowance'}
            else:
                record['result'] = solve(record['data'], record['q'], selection,
                    list(map(Q, record['binding']['exact_original_availability'])), point, min(1, remaining))
            result['lp_calls'] += record['result']['lp_calls']
            record['comparison'] = compare(record['result'], record['baseline_diagonal'], record['uniform_reference'])
            record['status'] = 'complete; alloutcomes retained'
        except Exception as error:
            record.update({'status': 'input/profile/certificate refusal', 'error': repr(error)})
            record.setdefault('result', {'lp_calls': 0, 'reason': 'refused; no new LP'})
            if 'baseline_diagonal' in record and 'uniform_reference' in record:
                record['comparison'] = compare(record['result'], record['baseline_diagonal'], record['uniform_reference'])
        record['seconds'] = time.monotonic() - case_started; record['over_ten_seconds'] = record['seconds'] > 10
        output.write_text(json.dumps(result, indent=2) + '\n')
        print(record['instance'], record['status'], flush=True)
    assert result['lp_calls'] <= 7
    result['seconds'] = time.monotonic() - started; result['status'] = 'complete; all7 outcomes retained'
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'cases': len(result['records']), 'lp_calls': result['lp_calls'], 'seconds': result['seconds']}))


if __name__ == '__main__':
    main()
