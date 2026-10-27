#!/usr/bin/env python3
"""Exact replay of TestSlackClauseRootCuts --export-proof JSON; no solver calls.

Hex strings encode binary64 exactly. Fraction arithmetic independently checks
source direction, represented proof-domain enlargement, every Farkas term,
and the final original-column mapping/omission compensation.
"""
import argparse
import copy
from fractions import Fraction as Q
import hashlib
import json
import math
from pathlib import Path
import sys


class InvalidProof(ValueError):
    pass


def need(condition, message):
    if not condition:
        raise InvalidProof(message)


def number(value):
    need(isinstance(value, str), 'proof numbers must be explicit binary64 hex strings')
    try:
        v = float.fromhex(value)
    except ValueError as exc:
        raise InvalidProof('invalid hex number') from exc
    need(math.isfinite(v), 'nonfinite proof number')
    return Q.from_float(v)


def vector(values):
    need(isinstance(values, list), 'numeric vector is not a list')
    return [number(v) for v in values]


def integers(values, size, label):
    need(isinstance(values, list) and len(values) == size, label + ' dimension')
    need(all(type(v) is int for v in values), label + ' has a noninteger index')
    return values


def sparse(rows, width, label):
    result = []
    need(isinstance(rows, list), label + ' is not a list')
    for raw in rows:
        row, previous = {}, -1
        for pair in raw:
            need(isinstance(pair, list) and len(pair) == 2, label + ' entry shape')
            j, h = pair
            need(type(j) is int and previous < j < width, label + ' unsorted/invalid index')
            previous = j
            v = number(h)
            if v:
                row[j] = v
        result.append(row)
    return result


def proof_rows(rows, width):
    result = []
    for r in rows:
        ii, vv = r['index'], vector(r['value_hex'])
        integers(ii, len(vv), 'proof row')
        need(all(0 <= j < width for j in ii) and ii == sorted(set(ii)), 'invalid proof-row support')
        result.append(({j: v for j, v in zip(ii, vv) if v}, number(r['rhs_hex'])))
    return result


def power_of_two(v):
    return v > 0 and v.numerator & (v.numerator - 1) == 0 and v.denominator & (v.denominator - 1) == 0


def check_normalized(actual, raw, enlarged, label):
    aa, ab = actual
    rr, rb = raw
    need(set(aa) == set(rr), label + ' changed support')
    if not rr:
        # An all-zero original common packing row is redundant. The retained
        # zero row must remain redundant, independent of the chosen scaling.
        need(rb >= 0 and ab >= 0, label + ' zero row was strengthened')
        return Q(1)
    first = next(iter(rr))
    scale = rr[first] / aa[first]
    need(power_of_two(scale) and scale >= 1, label + ' scaling is not a positive power of two >=1')
    need(all(aa[j] * scale == rr[j] for j in rr), label + ' changed coefficient')
    need(max([abs(ab)] + [abs(v) for v in aa.values()]) <= 1, label + ' not normalized')
    if enlarged:
        need(ab >= rb / scale, label + ' leader RHS is not an enlargement')
    else:
        need(ab == rb / scale, label + ' changed exact RHS')
    return scale


def rational(v):
    return str(v.numerator) + '/' + str(v.denominator)


def audit(payload, require_separation=True):
    d = payload['data']; n = d['n']
    need(type(n) is int and 1 <= n <= 128, 'item count')
    p, caps, budgets = vector(d['p_hex']), vector(d['b_hex']), vector(d['d_hex'])
    need(len(p) == n and all(v > 0 for v in p), 'profit vector')
    F, W = sparse(d['F'], n, 'F'), sparse(d['W'], n, 'W')
    need(1 <= len(F) == len(caps) <= 32 and len(W) == len(budgets) <= 64, 'packing row dimensions')
    need(all(v > 0 for v in caps) and all(v >= 0 for v in budgets), 'packing capacities')
    need(all(v >= 0 for rows in (F, W) for r in rows for v in r.values()), 'negative packing coefficient')
    leader = integers(d['leader_column'], n, 'leader map')
    need(sorted(leader) == list(range(n)), 'leader map is not bijective')
    follower = integers(d['follower_row'], len(F), 'follower-row map')
    gates = integers(d['cap_row'], n, 'gate-row map')
    need(sorted(follower + gates) == list(range(n + len(F))), 'follower/gate maps do not partition original rows')
    s = payload['source']; receiver, resource = s['receiver'], s['resource']
    need(type(receiver) is int and 0 <= receiver < n and type(resource) is int and 0 <= resource < len(F), 'source indices')
    weights = vector(s['weights_hex']); donors = integers(s['donors'], len(weights), 'donors')
    need(1 <= len(donors) <= 6 and donors == sorted(set(donors)), 'donor support')
    need(all(0 <= j < n and j != receiver for j in donors) and all(w > 0 for w in weights), 'invalid improving direction')
    profit_gain = p[receiver] - sum((p[j] * w for j, w in zip(donors, weights)), Q())
    residuals = [row.get(receiver, Q()) - sum((row.get(j, Q()) * w for j, w in zip(donors, weights)), Q()) for row in F]
    need(profit_gain > 0 and residuals[resource] > 0, 'source has no strict profit/omitted-resource increase')
    need(all(v <= 0 for k, v in enumerate(residuals) if k != resource), 'source violates a retained resource')
    raw = []
    for row, b in zip(W, budgets): raw.append(({j: -v for j, v in row.items()}, b - sum(row.values(), Q())))
    for row, b in zip(F, caps): raw.append(({n+j: v for j, v in row.items()}, b))
    for j in range(n): raw.append(({j: Q(-1), n+j: Q(1)}, Q()))
    for j in range(2*n): raw.extend([({j: Q(-1)}, Q()), ({j: Q(1)}, Q(1))])
    common = proof_rows(payload['common'], 2*n)
    need(len(common) == len(raw), 'common proof-domain row count')
    scales = [check_normalized(a, b, k < len(W), 'common row ' + str(k)) for k, (a, b) in enumerate(zip(common, raw))]
    raw_branches = [({receiver: Q(1), n+receiver: Q(-1)}, Q())]
    raw_branches += [({n+j: Q(1)}, Q()) for j in donors]
    raw_branches += [({n+j: -v for j, v in F[resource].items()}, -caps[resource])]
    branches = proof_rows(payload['branches'], 2*n)
    need(len(branches) == len(donors) + 2, 'missing zero-face disjunction term')
    for k, (a, b) in enumerate(zip(branches, raw_branches)):
        check_normalized(a, b, False, 'branch ' + str(k))
    mu = [vector(r) for r in payload['multipliers_hex']]
    need(len(mu) == len(branches), 'multiplier term count')
    gamma, delta = vector(payload['gamma_hex']), number(payload['delta_hex'])
    need(len(gamma) == 2*n, 'gamma dimension')
    term_reports = []
    for k, (weights_for_term, branch) in enumerate(zip(mu, branches)):
        term = common + [branch]
        need(len(weights_for_term) == len(term) and all(v >= 0 for v in weights_for_term), 'negative/incomplete Farkas multipliers')
        coefficients, rhs = [Q() for _ in range(2*n)], Q()
        for weight, (aa, bb) in zip(weights_for_term, term):
            rhs -= weight * bb
            for j, value in aa.items(): coefficients[j] -= weight * value
        coefficient_slack = [g - c for g, c in zip(gamma, coefficients)]
        need(all(v >= 0 for v in coefficient_slack), 'gamma is below a term coefficient')
        need(delta <= rhs, 'delta exceeds a term RHS')
        term_reports.append({'term': k, 'minimum_coefficient_slack': rational(min(coefficient_slack)), 'rhs_slack': rational(rhs - delta)})
    aa, yy = vector(payload['point']['a_hex']), vector(payload['point']['y_hex'])
    need(len(aa) == len(yy) == n and all(0 <= v <= 1 for v in aa + yy), 'guidance box/dimension')
    z = aa + yy
    canonical_violation = delta - sum((g * v for g, v in zip(gamma, z)), Q())
    pub = payload['published']; tiny = number(pub['small_matrix_value_hex'])
    need(0 <= tiny, 'negative backend threshold')
    effective_tiny = Q.from_float(math.nextafter(float(tiny), math.inf))
    expected = {leader[j]: -gamma[j] for j in range(n)}
    expected.update({n+j: gamma[n+j] for j in range(n)})
    raw_rhs = delta - sum(gamma[:n], Q())
    omitted = {j: v for j, v in expected.items() if abs(v) <= effective_tiny}
    expected = {j: v for j, v in expected.items() if abs(v) > effective_tiny}
    compensation = sum((v for v in omitted.values() if v > 0), Q())
    compensated_rhs = raw_rhs - compensation
    values = vector(pub['value_hex']); ii = integers(pub['index'], len(values), 'published support')
    need(ii == sorted(set(ii)) and ii == sorted(expected), 'published original-column map/support differs')
    need(all(v == expected[j] for j, v in zip(ii, values)), 'published coefficient changed from represented gamma')
    lower = number(pub['lower_hex'])
    need(lower <= compensated_rhs, 'published RHS exceeds exact mapped/tiny-compensated RHS')
    original_point = [Q() for _ in range(2*n)]
    for j in range(n): original_point[leader[j]] = 1-aa[j]; original_point[n+j] = yy[j]
    published_violation = lower - sum((v * original_point[j] for j, v in zip(ii, values)), Q())
    if require_separation:
        need(canonical_violation > 0 and published_violation > Q.from_float(1e-7), 'exported publisher row does not actually separate its guidance')
    grid_count = 0
    if payload.get('fixture') == 'asymmetric-reversed-gate-two-item':
        need(n == 2 and p == [Q(3,2), Q(1)] and W == [{0: Q(2), 1: Q(1)}] and budgets == [Q(2)] and
             F == [{0: Q(3), 1: Q(1)}, {0: Q(1), 1: Q(3)}] and caps == [Q(4), Q(3)] and leader == [1,0], 'known raw fixture coefficients differ')
        for i in range(9):
            for j in range(9):
                a0, a1 = Q(i,8), Q(j,8)
                if 2*a0 + a1 < 1: continue
                y0, y1 = a0, min(a1, 1-a0/3)
                point = [1-a1, 1-a0, y0, y1]
                need(sum((v * point[col] for col, v in zip(ii, values)), Q()) >= lower, 'published row removes a true follower optimum')
                grid_count += 1
    return {'passed': True, 'item_count': n, 'common_rows': len(common), 'terms': len(branches),
            'profit_gain_exact': rational(profit_gain), 'resource_changes_exact': list(map(rational, residuals)),
            'term_checks': term_reports, 'canonical_violation_exact': rational(canonical_violation),
            'published_violation_exact': rational(published_violation), 'positive_tiny_compensation_exact': rational(compensation),
            'publication_rhs_safety_slack_exact': rational(compensated_rhs-lower), 'true_follower_grid_points': grid_count,
            'normalization_scales': list(map(rational, scales)),
            'scope': 'Exact binary64 payload replay; general raw-instance/KKT binding requires separate native/hash evidence. No optimization calls.'}


def self_test():
    hx = lambda v: float(v).hex()
    pr = lambda row, rhs: {'index': sorted(row), 'value_hex': [hx(row[j]) for j in sorted(row)], 'rhs_hex': hx(rhs)}
    common = [pr({0:-1,1:-.5},-.5), pr({2:.75,3:.25},1), pr({2:.25,3:.75},.75),
              pr({0:-1,2:1},0), pr({1:-1,3:1},0)]
    for j in range(4): common.extend([pr({j:-1},0), pr({j:1},1)])
    mu = [[0.]*14 for _ in range(3)]
    for j in (12,13): mu[0][j] = 1.
    for j in (6,9,13): mu[1][j] = 1.
    mu[2][13] = mu[2][2] = 4.
    for j in (10,11,6): mu[2][j] = 1.
    payload = {'fixture':'asymmetric-reversed-gate-two-item', 'data':{'n':2,'p_hex':[hx(1.5),hx(1)],
        'W':[[[0,hx(2)],[1,hx(1)]]], 'd_hex':[hx(2)], 'F':[[[0,hx(3)],[1,hx(1)]],[[0,hx(1)],[1,hx(3)]]],
        'b_hex':[hx(4),hx(3)], 'leader_column':[1,0], 'follower_row':[0,1], 'cap_row':[2,3]},
        'source':{'receiver':0,'resource':0,'donors':[1],'weights_hex':[hx(math.nextafter(1/3,math.inf))]},
        'common':common,'branches':[pr({0:1,2:-1},0),pr({3:1},0),pr({2:-.75,3:-.25},-1)],
        'multipliers_hex':[[hx(v) for v in row] for row in mu], 'gamma_hex':[hx(-1),hx(0),hx(1),hx(-1)], 'delta_hex':hx(-1),
        'published':{'index':[1,2,3],'value_hex':[hx(1),hx(1),hx(-1)],'lower_hex':hx(0),'small_matrix_value_hex':hx(1e-9)},
        'point':{'a_hex':[hx(1),hx(1)],'y_hex':[hx(.375),hx(.875)]}}
    need(audit(payload)['true_follower_grid_points'] == 61, 'calibration positive grid count')
    mutations = []
    for name in ['source','negative_mu','missing_term','gamma','delta','domain','branch','map','rhs']:
        bad = copy.deepcopy(payload)
        if name == 'source': bad['source']['weights_hex'] = [hx(0)]
        elif name == 'negative_mu': bad['multipliers_hex'][0][0] = hx(-1e-20)
        elif name == 'missing_term': bad['multipliers_hex'].pop()
        elif name == 'gamma': bad['gamma_hex'][0] = hx(-2)
        elif name == 'delta': bad['delta_hex'] = hx(-.5)
        elif name == 'domain': bad['common'][0]['rhs_hex'] = hx(-1)
        elif name == 'branch': bad['branches'][2]['rhs_hex'] = hx(-2)
        elif name == 'map': bad['published']['index'][0] = 0
        elif name == 'rhs': bad['published']['lower_hex'] = hx(.01)
        try: audit(bad)
        except InvalidProof: mutations.append(name)
        else: raise InvalidProof('mutation escaped checker: '+name)
    tiny = copy.deepcopy(payload); eps = 2.**-40
    tiny['gamma_hex'][0] = hx(-eps)
    tiny['published'] = {'index':[2,3],'value_hex':[hx(1),hx(-1)], 'lower_hex':hx(-1),'small_matrix_value_hex':hx(1e-9)}
    need(audit(tiny,False)['positive_tiny_compensation_exact'] == rational(Q.from_float(eps)), 'positive tiny calibration did not fire')
    tiny['published']['lower_hex'] = hx(-1+eps)
    try: audit(tiny,False)
    except InvalidProof: mutations.append('missing_positive_tiny_compensation')
    else: raise InvalidProof('uncompensated positive tiny omission escaped')
    return {'passed':True, 'positive_exact_follower_grid_points':61, 'rejected_mutations':mutations, 'optimization_calls':0}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--proof', type=Path)
    ap.add_argument('--output', type=Path)
    ap.add_argument('--self-test', action='store_true')
    args = ap.parse_args()
    if not args.proof and not args.self_test: ap.error('supply --proof or --self-test')
    result = {}
    try:
        if args.self_test: result['calibration'] = self_test()
        if args.proof:
            data = args.proof.read_bytes()
            result['audit'] = audit(json.loads(data))
            result['proof_path'] = str(args.proof)
            result['proof_sha256'] = hashlib.sha256(data).hexdigest()
        result['passed'] = True
    except (InvalidProof, ValueError, KeyError, TypeError, OSError) as exc:
        result = {'passed':False, 'error':str(exc)}
    result['checker_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    text = json.dumps(result,indent=2)+'\n'
    if args.output: args.output.write_text(text)
    sys.stdout.write(text)
    return 0 if result['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
