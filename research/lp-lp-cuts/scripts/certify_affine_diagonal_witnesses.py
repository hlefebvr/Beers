#!/usr/bin/env python3
"""Zero-LP exact primal witnesses beyond ALL diagonal rows plus uniform floor.

Fixed four old affine cuts; all guidance is reused from frozen prior outputs.
No SciPy, optimizer, native executable, or numerical LP invocation.
"""
import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

from audit_exchange_recourse_affine import bound, raw_match

FIXED = [
    ('OR30x100-0.50_10.dat-50', 'kRoot-kFirst-native-origin-unasserted', 'y53'),
    ('OR30x100-0.50_10.dat-50', 'kRootDone-before-deferred', 'y53'),
    ('OR30x100-0.50_10.dat-50', 'kRootDone-before-deferred', 'y48'),
    ('OR30x100-0.50_7.dat-50', 'kRootDone-before-deferred', 'y0'),
]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def repair_a(data, values):
    """Clip to box, then move minimally on this segment toward feasible all-ones."""
    a = [min(Q(1), max(Q(0), Q(v))) for v in values]
    theta = Q(0)
    for row, budget in zip(data['W'], data['A']):
        row = list(map(Q, row)); total = sum(row); current = sum(w * x for w, x in zip(row, a))
        required = total - Q(budget)
        if current < required:
            assert total > current and required <= total
            theta = max(theta, (required - current) / (total - current))
    assert 0 <= theta <= 1
    repaired = [x + theta * (1 - x) for x in a]
    assert all(0 <= x <= 1 for x in repaired)
    assert all(sum(Q(w) * x for w, x in zip(row, repaired)) >= sum(map(Q, row)) - Q(cap)
               for row, cap in zip(data['W'], data['A']))
    return repaired, theta


def lambda_caps(data):
    p = list(map(Q, data['p']))
    return [max([Q(0)] + [pp / Q(f) for pp, f in zip(p, row) if Q(f) > 0]) for row in data['F']]


def diagonal_upper(data, a, prices):
    lam = [max(Q(0), Q(v)) for v in prices]
    assert len(lam) == len(data['F'])
    F = [list(map(Q, row)) for row in data['F']]
    # Clamp to the proved finite box. This cannot worsen the exact dual bound.
    caps = lambda_caps(data); original = lam
    lam = [min(x, cap) for x, cap in zip(lam, caps)]
    def evaluate(values):
        residuals = [max(Q(0), Q(pp) * aa - sum(row[j] * x for row, x in zip(F, values)))
                     for j, (pp, aa) in enumerate(zip(data['p'], a))]
        return sum(Q(b) * x for b, x in zip(data['B'], values)) + sum(residuals), residuals
    upper, residuals = evaluate(lam)
    assert upper <= evaluate(original)[0]
    return upper, lam, residuals


def recourse_response(data, source, q, a):
    q = list(map(Q, q)); i = source['receiver']; n = data['n']
    assert source['donors'] == source['alpha'] == [] and q[i] == 0
    assert len(q) == len(a) == n and all(0 <= x <= 1 for x in q)
    assert all(sum(Q(f) * x for f, x in zip(row, q)) <= Q(cap) for row, cap in zip(data['F'], data['B']))
    y = [x * aa for x, aa in zip(q, a)]
    steps = [a[i]]
    for row, cap in zip(data['F'], data['B']):
        if Q(row[i]) > 0:
            steps.append((Q(cap) - sum(Q(f) * yy for f, yy in zip(row, y))) / Q(row[i]))
    step = min(steps); assert step >= 0
    y[i] += step
    assert all(0 <= yy <= aa for yy, aa in zip(y, a))
    assert all(sum(Q(f) * yy for f, yy in zip(row, y)) <= Q(cap) for row, cap in zip(data['F'], data['B']))
    return y, step


def implication_lower(data, v, beta, leader_multipliers, residual_multipliers):
    """Pure finite-box Lagrangian lower proof for optional implication LP.

Minimize b'lambda+1't-v'a-beta with Wa>=W1-B and
F'lambda+t-p*a>=0. Any nonnegative multipliers below are valid.
"""
    p = list(map(Q, data['p'])); v = list(map(Q, v)); F = [list(map(Q, r)) for r in data['F']]
    W = [list(map(Q, r)) for r in data['W']]
    eta = [max(Q(0), Q(x)) for x in leader_multipliers]
    nu = [max(Q(0), Q(x)) for x in residual_multipliers]
    assert len(eta) == len(W) and len(nu) == len(p) == len(v)
    c = [sum(w) - Q(b) for w, b in zip(W, data['A'])]
    a_cost = [-v[j] - sum(w[j] * x for w, x in zip(W, eta)) + p[j] * nu[j] for j in range(len(p))]
    l_cost = [Q(b) - sum(f * x for f, x in zip(row, nu)) for row, b in zip(F, data['B'])]
    return (-Q(beta) + sum(cc * x for cc, x in zip(c, eta)) + sum(min(Q(0), x) for x in a_cost)
            + sum(cap * min(Q(0), x) for cap, x in zip(lambda_caps(data), l_cost))
            + sum(pp * min(Q(0), 1 - x) for pp, x in zip(p, nu)))


def verify_primal(data, point):
    p = list(map(Q, data['p'])); names = data['follower_names']; partners = data['gate_partner_names']
    a = [1 - Q(point[x]) for x in partners]; y = [Q(point[name]) for name in names]
    assert all(0 <= x <= 1 for x in a) and all(0 <= yy <= aa for yy, aa in zip(y, a))
    assert all(sum(Q(w) * aa for w, aa in zip(row, a)) >= sum(map(Q, row)) - Q(cap)
               for row, cap in zip(data['W'], data['A']))
    resource_slacks = [Q(cap) - sum(Q(f) * yy for f, yy in zip(row, y)) for row, cap in zip(data['F'], data['B'])]
    assert all(x >= 0 for x in resource_slacks)
    return a, y, sum(pp * yy for pp, yy in zip(p, y)), resource_slacks


def construct(data, source, result, saved_point, dual_prices, uniform_upper):
    beta, bounds, _ = bound(data, source, result['proof'], True)
    assert Q(result['certificate']['exact_beta']) == beta
    assert list(map(Q, result['certificate']['branch_lower_bounds'])) == bounds
    names = data['follower_names']; partners = data['gate_partner_names']; p = list(map(Q, data['p']))
    row = result['original_row']; assert set(row['coefficients']) <= set(names + partners)
    assert [Q(row['coefficients'].get(y, 0)) for y in names] == p
    v = [Q(row['coefficients'].get(x, 0)) for x in partners]
    beta_published = Q(row['lower']) - sum(v)
    # Validate actual row weakens the independently proved represented minorant.
    original_v = list(map(Q, result['proof']['v']))
    assert all(0 <= w <= vv for w, vv in zip(v, original_v))
    assert beta_published <= beta  # removing positive tiny x terms is compensated
    old_a = [1 - Q(saved_point['point'][x]) for x in partners]
    a, theta = repair_a(data, old_a)
    upper, lam, residuals = diagonal_upper(data, a, dual_prices)
    demand = beta_published + sum(w * aa for w, aa in zip(v, a))
    target = max(upper, Q(uniform_upper))
    assert demand > target, 'cannot certify strictness after exact leader repair and uniform floor'
    improving_y, step = recourse_response(data, source, result['proof']['q'], a)
    improving_profit = sum(pp * yy for pp, yy in zip(p, improving_y))
    assert improving_profit >= demand > target >= 0
    scale = target / improving_profit
    false_y = [scale * yy for yy in improving_y]
    false_point = {x: str(1 - aa) for x, aa in zip(partners, a)}
    false_point.update({y: str(yy) for y, yy in zip(names, false_y)})
    actual_a, _, profit, slacks = verify_primal(data, false_point)
    assert actual_a == a and profit == target >= upper
    violation = Q(row['lower']) - sum(Q(value) * Q(false_point[name]) for name, value in row['coefficients'].items())
    assert violation == demand - target > 0
    # Any feasible global diagonal q obeys p'(a*q)<=U by weak duality.
    # Thus this ONE primal point satisfies every such row simultaneously.
    return {'original_availability': list(map(str, old_a)), 'repaired_availability': list(map(str, a)),
        'leader_repair_theta': str(theta), 'maximum_availability_change': str(max(abs(x-y) for x,y in zip(a, old_a))),
        'diagonal_resource_multipliers': list(map(str, lam)), 'diagonal_upper_residuals': list(map(str, residuals)),
        'entire_diagonal_envelope_upper': str(upper), 'inherited_uniform_interval_upper': str(Q(uniform_upper)),
        'published_affine_demand': str(demand), 'target_profit': str(target),
        'feasible_improving_follower': list(map(str, improving_y)), 'recourse_step': str(step),
        'improving_profit': str(improving_profit), 'follower_scaling_factor': str(scale),
        'false_original_primal_point': false_point, 'false_profit': str(profit),
        'false_resource_slacks': list(map(str, slacks)), 'published_affine_violation': str(violation),
        'published_affine_violation_decimal': float(violation), 'lp_calls': 0,
        'scope': 'Exact primal point satisfies ALL genuine primal constraints, ALL globally feasible diagonal policy rows, inherited uniform floor; violates certified affine row and follower optimality. No full KKT-extension or current-root-bound claim.'}


def self_test():
    data = {'n':2,'p':['3','1'],'F':[['1','1']],'B':['1'],'W':[['1','1']],'A':['1/2'],
            'follower_names':['yH','yL'],'gate_partner_names':['xL','xH']}
    source={'receiver':0,'follower_name':'yH','donors':[],'alpha':[]}
    result={'proof':{'q':['0','1/2'],'v':['0','0'],'multipliers':[{'lambda':['3']},{'lambda':['0']}]},
            'certificate':{'exact_beta':'2','branch_lower_bounds':['2','2']},
            'original_row':{'coefficients':{'yH':3.,'yL':1.},'lower':2.}}
    saved={'point':{'xL':.5,'xH':0.,'yH':0.,'yL':0.}}
    witness=construct(data,source,result,saved,['3/2'],'5/3')
    assert Q(witness['entire_diagonal_envelope_upper'])==Q(3,2)
    assert Q(witness['published_affine_violation'])==Q(1,3)
    assert Q(witness['false_profit'])==Q(5,3)
    # A nonzero leader interpolation is live, and the bounded LP proof uses
    # lower-box residues rather than trusting a solver's dual link equations.
    a,theta=repair_a(data,[Q(2,5),Q(1)])
    assert a==[Q(1,2),Q(1)] and theta==Q(1,6)
    assert implication_lower(data,['0','0'],0,['0'],['0','0'])==0
    one={'p':['2'],'F':[['1']],'B':['1/2'],'W':[['1']],'A':['1/2']}
    # Here psi(a)=a on a>=1/2. Nonzero item/leader multipliers are live.
    assert implication_lower(one,['1'],0,['0'],['1/2'])==0
    assert implication_lower(one,['0'],'1/2',['1'],['1/2'])==0
    assert implication_lower(one,['1'],'1/4',['0'],['1/2'])==Q(-1,4)
    assert diagonal_upper(data,[Q(1,2),Q(1)],['100'])[1]==[Q(3)]
    rejected=[]
    for label, mutate in [('leader',lambda point:point.update(xL='1')),('follower',lambda point:point.update(yH='10'))]:
        point=dict(witness['false_original_primal_point']);mutate(point)
        try:verify_primal(data,point)
        except AssertionError:rejected.append(label)
        else:raise AssertionError('mutation accepted: '+label)
    return {'passed':True,'lp_calls':0,'analytic_violation':'1/3','mutations_rejected':rejected}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--affine',type=Path,default=Path('research/lp-lp-cuts/results/exchange-recourse-affine-screen.json'))
    parser.add_argument('--diagonal',type=Path,default=Path('research/lp-lp-cuts/results/old-four-affine-diagonal-upper.json'))
    parser.add_argument('--census',type=Path,default=Path('research/lp-lp-cuts/results/conic_automatic_policy/native-census.json'))
    parser.add_argument('--output',type=Path);parser.add_argument('--self-test',action='store_true')
    parser.add_argument('--fresh-input',type=Path,help='independently construct the fixed two fresh positive cases; no LP')
    args=parser.parse_args()
    if args.self_test:
        print(json.dumps(self_test()));return
    assert args.output
    if args.fresh_input:
        fresh=json.loads(args.fresh_input.read_text())
        floor_path=Path('research/lp-lp-cuts/results/exchange-recourse-screen.json')
        floors=json.loads(floor_path.read_text())
        census={r['instance']:r for r in json.loads(args.census.read_text())['records']}
        records=[]
        for name,receiver in [('OR30x100-0.50_10.dat-50','y53'),('pb6.dat-50','y10')]:
            r=next(r for r in fresh['records'] if r['instance']==name)
            attempt=next(a for a in r['affine_attempts'] if a['source']['follower_name']==receiver)
            raw_match(r['data'],census[name])
            uniform=next(r for r in floors['records'] if r['instance']==name)['reference']['conservative_print_interval'][1]
            record={'instance':name,'receiver':receiver}
            try:
                record['witness']=construct(r['data'],attempt['source'],attempt['result'],r['saved_private_point'],
                    r['diagonal']['proof']['resource_multipliers'],uniform)
            except Exception as error:
                record['refusal']=repr(error)
            records.append(record)
        out={'lp_calls':0,'source_sha256':sha(__file__),'fresh_input_sha256':sha(args.fresh_input),
             'uniform_reference_sha256':sha(floor_path),'census_sha256':sha(args.census),
             'independent_certificate_dependency_sha256':sha(Path(__file__).with_name('audit_exchange_recourse_affine.py')),
             'exact_fresh_witnesses':sum('witness' in r for r in records),'records':records}
        args.output.write_text(json.dumps(out,indent=2)+'\n')
        print(json.dumps({'exact_fresh_witnesses':out['exact_fresh_witnesses'],'lp_calls':0,
            'violations':[r['witness']['published_affine_violation_decimal'] for r in records if 'witness' in r]}))
        return
    affine=json.loads(args.affine.read_text());diagonal=json.loads(args.diagonal.read_text())
    census={r['instance']:r for r in json.loads(args.census.read_text())['records']}
    assert [(r['instance'],r['stage'],r['receiver']) for r in diagonal['records']]==FIXED
    out={'lp_calls':0,'source_sha256':sha(__file__),'affine_sha256':sha(args.affine),'diagonal_sha256':sha(args.diagonal),
         'census_sha256':sha(args.census),
         'independent_certificate_dependency_sha256':sha(Path(__file__).with_name('audit_exchange_recourse_affine.py')),
         'fixed_four':FIXED,'records':[]}
    for old in diagonal['records']:
        r=next(r for r in affine['records'] if (r['instance'],r['stage'])==(old['instance'],old['stage']))
        attempt=next(a for a in r['attempts'] if a['source']['follower_name']==old['receiver'])
        assert old['data']==r['data'] and old['old_affine_result']==attempt['result'] and old['saved_old_point']==r['saved_point']
        raw_match(r['data'],census[r['instance']])
        record={'instance':r['instance'],'stage':r['stage'],'receiver':old['receiver']}
        try:
            record['witness']=construct(r['data'],attempt['source'],attempt['result'],r['saved_point'],
                old['diagonal']['proof']['resource_multipliers'],r['uniform_reference']['conservative_print_interval'][1])
        except Exception as error:
            record['refusal']=repr(error)
        out['records'].append(record)
    out['exact_primal_witnesses']=sum('witness' in r for r in out['records']);out['refusals']=4-out['exact_primal_witnesses']
    args.output.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'exact_primal_witnesses':out['exact_primal_witnesses'],'refusals':out['refusals'],'lp_calls':0,
        'violations':[r['witness']['published_affine_violation_decimal'] for r in out['records'] if 'witness' in r]}))

if __name__=='__main__':main()
