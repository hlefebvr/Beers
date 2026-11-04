#!/usr/bin/env python3
"""Exact replay of native other-resource cap records after pilot timing ends.

Uses original hash-bound MPS/AUX data and the reported binary64 witnesses.
No optimizer is imported. This proves the recorded raw-data inequalities;
actual KKT mapping still relies on the separately validated native binder.
"""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from run_phase2_density_pilot import idle_gate, read, require, digest
from verify_critical_price_exact import read_aux, read_mps


def replay(campaign, output):
    idle_gate()
    require((campaign/'analysis-ready.txt').is_file(), 'Pilot audit must finish and be clear first')
    execution = read(campaign/'execution-freeze.json')
    analysis = read(campaign/'audit/analysis.json')
    proofs, cases, negative_control = [], [], False
    for name, record in analysis['runs']['other']['records'].items():
        stem = campaign/'instances'/name
        aux, mps = Path(str(stem)+'.aux'), Path(str(stem)+'.mps.gz')
        p, follower_set, ha = read_aux(aux)
        senses, matrix, columns, rhs, lb, ub, hm = read_mps(mps)
        require(ha == execution['input_hashes'][aux.name] and
                hm == execution['input_hashes'][mps.name], 'Raw input hash changed')
        ys, xs = set(p), columns-set(p)
        n = len(ys)
        require(n == len(xs) and all(v > 0 for v in p.values()), 'Unsupported item/profit data')
        require(all(lb.get(y, 0) == 0 and (ub.get(y) is None or ub[y] >= 1) for y in ys),
                'Follower bounds do not support unit availability')
        require(all(lb.get(x, 0) == 0 and ub.get(x) == 1 for x in xs), 'Leader boxes changed')
        order = aux.read_text().split('@CONSTRSBEGIN', 1)[1].split('@CONSTRSEND', 1)[0].split()
        require(set(order) == follower_set and len(order) == len(follower_set), 'Follower row order mismatch')
        resources, partner = [], {}
        for local, row in enumerate(order):
            require(senses[row] == 'L', 'Unsupported follower row sense')
            ax = {x: v for x, v in matrix.get(row, {}).items() if x in xs}
            fy = {y: v for y, v in matrix.get(row, {}).items() if y in ys}
            if ax:
                require(len(ax) == len(fy) == 1 and list(ax.values()) == list(fy.values()) == [1]
                        and rhs.get(row, 0) == 1, 'Noncanonical availability gate')
                y, x = next(iter(fy)), next(iter(ax))
                require(y not in partner and x not in partner.values(), 'Nonbijective gates')
                partner[y] = x
            else:
                require(rhs.get(row, 0) > 0 and all(v >= 0 for v in fy.values()), 'Nonpacking resource')
                resources.append((local, row, fy, rhs[row]))
        require(set(partner) == ys and set(partner.values()) == xs, 'Missing unit gates')
        require(all(Q(float(v)) == v for v in [*p.values(),
                    *(a for _, _, f, b in resources for a in [*f.values(), b])]),
                'Raw rational coefficients differ from their native binary64 image')
        rows = record['other_resource_density_rows']
        seen = set()
        for row in rows:
            r, local = int(row['resource']), int(row['follower_row'])
            require(0 <= r < len(resources) and resources[r][0] == local and r not in seen,
                    'Native resource enumeration or local row mapping differs')
            seen.add(r)
            require(int(row['column']) == 2*n+local, 'Native original dual-column mapping differs')
            M, old, upper = (Q(float(row[k])) for k in ('cap', 'old_cap', 'load_upper'))
            prices = [Q(float(v)) for v in str(row['prices']).split(',')]
            require(len(prices) == len(resources) and all(v >= 0 for v in prices) and prices[r] == 0,
                    'Invalid nonnegative other-resource prices')
            target, capacity = resources[r][2:]
            require(0 <= M < old, 'No strict cap improvement')
            H = [y for y in ys if p[y] > M*target.get(y, 0)]
            U = sum((b*prices[s] for s, (_, _, _, b) in enumerate(resources)), Q(0))
            U += sum((max(Q(0), target.get(y, 0)-sum(
                (f.get(y, 0)*prices[s] for s, (_, _, f, _) in enumerate(resources)), Q(0))) for y in H), Q(0))
            require(0 <= U <= upper < capacity, 'Exact native weak-dual certificate failed')
            # Live false-certificate control: cap=0, zero guidance includes all
            # positive-profit items and cannot pass when total load fills r.
            negative_control |= sum(target.values(), Q(0)) >= capacity
            proofs.append({'instance': name, 'resource': resources[r][1], 'cap': str(M),
                           'exact_upper': str(U), 'printed_upper': str(upper),
                           'capacity': str(capacity), 'strict_margin': str(capacity-U),
                           'log_sha256': record['log_sha256']})
        cases.append({'instance': name, 'caps': len(rows), 'status': record['status']})
    require(len(cases) == 22 and proofs and negative_control, 'Missing cases/certificates/live negative control')
    output.write_text(json.dumps({'cases': cases, 'caps': len(proofs), 'all_exact_certificates_pass': True,
        'rejected_zero_cap_zero_price_control': bool(negative_control), 'proofs': proofs,
        'analysis_sha256': digest(campaign/'audit/analysis.json')}, indent=2)+'\n')
    print('PASS', len(cases), 'cases;', len(proofs), 'exact native certificates')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    replay(args.campaign.resolve(), args.output.resolve())
