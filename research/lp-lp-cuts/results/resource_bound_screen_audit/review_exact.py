#!/usr/bin/env python3
"""Recompute saved screen certificates and comparisons without importing solvers."""
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

out = Path(__file__).resolve().parent
results = out.parent
competitive = json.loads((results / 'competitive-resource-cap-screen.json').read_text())
density = json.loads((results / 'density-resource-dual-bound-screen.json').read_text())
source = json.loads(Path(competitive['source_path']).read_text())
assert len(competitive['records']) == len(density['records']) == len(source['records']) == 7
summary, allrows = [], []
certificates = 0
for saved, selected, capcase, case in zip(source['records'], competitive['selected'], competitive['records'], density['records']):
    name = case['instance']
    assert saved['instance'] == selected['instance'] == capcase['instance'] == name
    data = saved['data']
    model = case['canonical_model']
    assert data['p'] == model['p'] and data['F'] == model['F'] and data['B'] == model['b']
    p = list(map(Q, model['p']))
    F = [list(map(Q, row)) for row in model['F']]
    b = list(map(Q, model['b']))
    W = [list(map(Q, row)) for row in data['W']]
    budgets = list(map(Q, data['A']))
    q = list(map(Q, case['full_box_feasible_q']))
    assert len(q) == len(p) and all(0 <= z <= 1 for z in q)
    assert all(sum(v*z for v,z in zip(row,q)) <= rhs for row,rhs in zip(F,b))
    full = sum(v*z for v,z in zip(p,q))
    assert full == Q(case['full_box_feasible_profit']) == Q(selected['full_box_feasible_profit'])
    for candidate in capcase['certified_candidates']:
        cert = candidate['certificate']
        x, pi = list(map(Q, cert['x'])), list(map(Q, cert['nonnegative_prices']))
        assert len(x) == len(p) and len(pi) == len(F) and all(0 <= z <= 1 for z in x) and all(z >= 0 for z in pi)
        assert all(sum(v*z for v,z in zip(row,x)) <= rhs for row,rhs in zip(W,budgets))
        reduced = [max(Q(0), p[i]-sum(row[i]*z for row,z in zip(F,pi))) for i in range(len(p))]
        upper = sum(v*z for v,z in zip(b,pi)) + sum((1-z)*v for z,v in zip(x,reduced))
        assert upper == Q(cert['exact_upper']) <= Q(cert['binary_upper_exact'])
        assert Q(cert['binary_upper_up']) == Q(cert['binary_upper_exact'])
        certificates += 1
    chosen = capcase['chosen']['certificate']
    U = Q(chosen['binary_upper_exact'])
    assert U == min(Q(z['certificate']['binary_upper_exact']) for z in capcase['certified_candidates'])
    oldcap = Q(capcase['all_follower_cap']['exact_binary64_upper'])
    assert oldcap == Q(case['caps']['packing-upper']['exact_binary64_upper'])
    low, high = Q(selected['recorded_independent_reference_lower']), Q(selected['recorded_independent_reference_upper'])
    assert low <= high < U < full < oldcap
    case_rows = []
    assert len(case['resources']) == len(F) == 15
    for rr in case['resources']:
        r = rr['row_index']
        cert = rr['selection']['certificate']
        M = Q(cert['exact_binary64_bound'])
        assert Q(cert['represented_bound']) == M
        high_items = [i for i in range(len(p)) if p[i] > M * F[r][i]]
        load = sum(F[r][i] for i in high_items)
        assert load < b[r]
        assert load == Q(cert['exact_potential_high_capacity'])
        assert b[r]-load == Q(cert['exact_strict_capacity_margin'])
        assert [model['item_names'][i] for i in high_items] == cert['strict_high_items']
        assert M < full/b[r] < oldcap/b[r]
        assert oldcap/b[r]-M > Q(1,10**6)
        diagnostic = rr['outward_interval_diagnostic']
        if 'load_upper_binary_exact' in diagnostic:
            assert diagnostic['accepted'] == (Q(diagnostic['load_upper_binary_exact']) < Q(diagnostic['rhs_lower_binary_exact']))
        row = {'instance': name, 'resource': rr['row_name'], 'index': r, 'M_exact': str(M), 'M': float(M),
               'strict_capacity_margin': str(b[r]-load), 'M_over_recorded_cap_div_b': float(M*b[r]/oldcap),
               'M_over_fullbox_feasible_profit_div_b': float(M*b[r]/full), 'M_over_competitive_cap_div_b': float(M*b[r]/U),
               'interval_diagnostic_accepted': diagnostic['accepted']}
        case_rows.append(row)
        allrows.append(row)
    summary.append({'instance': name, 'stored_reference_lower': float(low), 'stored_reference_upper': float(high),
                    'competitive_upper': float(U), 'fullbox_feasible_profit': float(full), 'recorded_all_follower_upper': float(oldcap),
                    'competitive_over_recorded_cap': float(U/oldcap), 'competitive_over_fullbox_feasible_profit': float(U/full),
                    'competitive_over_reference_upper': float(U/high),
                    'density_over_recorded_cap_div_b_min': min(z['M_over_recorded_cap_div_b'] for z in case_rows),
                    'density_over_recorded_cap_div_b_max': max(z['M_over_recorded_cap_div_b'] for z in case_rows),
                    'interval_diagnostic_accepted': sum(z['interval_diagnostic_accepted'] for z in case_rows)})
assert certificates == 14 and len(allrows) == 105
assert sum(z['interval_diagnostic_accepted'] for z in allrows) == 63
result = {'cases': 7, 'recomputed_competitive_certificates': certificates, 'recomputed_density_certificates': len(allrows),
          'lp_calls': 0, 'all_selected_competitive_above_stored_reference_upper_and_below_fullbox_lower': True,
          'all_density_below_recorded_cap_and_fullbox_feasible_profit_per_capacity': True,
          'scope_caution': 'Individual density bounds versus U/b do not establish dominance over aggregate b*lambda<=U; competitive caps preserve global optima only.',
          'cases_reviewed': summary, 'all_density_rows': allrows,
          'screen_sha256': {name: hashlib.sha256((results/name).read_bytes()).hexdigest() for name in ['competitive-resource-cap-screen.json','density-resource-dual-bound-screen.json']}}
(out/'review.json').write_text(json.dumps(result,indent=2)+'\n')
table=['# All 105 density rows','','These compare individual price bounds only; every row is retained.','','| Instance | Resource | M | M / (recorded cap / b) | M / (full-box feasible profit / b) | Interval diagnostic |','|---|---|---:|---:|---:|---|']
for z in allrows:
    table.append(f"| {z['instance']} | {z['resource']} | {z['M']:.9g} | {z['M_over_recorded_cap_div_b']:.6f} | {z['M_over_fullbox_feasible_profit_div_b']:.6f} | {'accept' if z['interval_diagnostic_accepted'] else 'refuse'} |")
(out/'all-density-rows.md').write_text('\n'.join(table)+'\n')
print(json.dumps({'competitive_certificates':certificates,'density_certificates':len(allrows),'interval_diagnostic':63,'lp_calls':0}))
