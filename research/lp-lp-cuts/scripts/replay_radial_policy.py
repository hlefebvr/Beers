#!/usr/bin/env python3
"""Replay radial-policy certificates with exact rational arithmetic, no LP solves."""
import argparse
import json
from fractions import Fraction
from pathlib import Path
from prototype_multiresource_price import collect

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--screen', type=Path, required=True)
parser.add_argument('--instance-dir', type=Path, required=True)
args = parser.parse_args()
rows = json.loads(args.screen.read_text())['results']
count = 0
for row in rows:
    data = collect(args.instance_dir / row['instance'])
    assert all(data['source'][key] == row['source'][key]
               for key in ['mps_sha256', 'aux_sha256'])
    n = data['n']; p = data['p']; W = data['W']; F = data['F']; B = data['B']
    c = [sum(w) - a for w, a in zip(W, data['A'])]
    q = row['duals_common_denominator']
    assert isinstance(q, int) and q > 0
    values = []; resources = []; availability = 0
    for cert in row['certificates']:
        alpha = cert['alpha_nums']
        assert len(alpha) == len(W) and all(isinstance(v, int) and v <= 0 for v in alpha)
        if cert['kind'] == 'availability':
            availability += 1
            bound = Fraction(sum(-cc * aa for cc, aa in zip(c, alpha)) +
                             sum(min(0, p[i] * q + sum(w[i] * aa for w, aa in zip(W, alpha)))
                                 for i in range(n)), q)
        else:
            s = cert['resource']; resources.append(s)
            f = F[s]; b = B[s]; beta = cert['beta_nums']; gamma = cert['gamma_num']
            assert len(beta) == n and all(isinstance(v, int) and v <= 0 for v in beta)
            assert isinstance(gamma, int)
            cap = Fraction(cert['cap'])
            exact = min(Fraction(b) * max(Fraction(wi, fi) for wi, fi in zip(w, f)) / cc
                        for w, cc in zip(W, c) if cc > 0)
            assert cap >= exact
            residual = [p[i] * q + sum(w[i] * aa for w, aa in zip(W, alpha)) - beta[i] - f[i] * gamma
                        for i in range(n)]
            residual.append(-sum(cc * aa for cc, aa in zip(c, alpha)) + sum(beta))
            bound = (Fraction(b * gamma) + cap * sum(min(0, v) for v in residual)) / q
        bound = max(Fraction(0), bound)
        assert bound == Fraction(cert['lower']), (row['instance'], cert['kind'])
        values.append(bound); count += 1
    assert availability == 1
    if row['complete']:
        assert sorted(resources) == list(range(len(F)))
        assert min(values) == Fraction(row['certified_radial_lower'])
print(json.dumps({'instances': len(rows), 'certificates_replayed': count,
                  'all_exact_checks_pass': True, 'lp_solves': 0}))
