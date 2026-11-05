#!/usr/bin/env python3
"""Replay activity-cover bounds using saved certificates; no LP/native calls.

All decisions use Fraction. The raw leader-feasibility and exact core-floor
proofs are inherited from the hash-bound source audits, not re-solved here.
"""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def fractional_support(costs, loads):
    """Exact max c't over 0<=t<=1, z't<=1, with a dual certificate."""
    require(all(v >= 0 for v in costs.values()), "negative cover weight")
    require(all(loads[s] >= 0 for s in costs), "negative point load")
    order = sorted(costs, key=lambda s: (loads[s] > 0,
                   -costs[s] / loads[s] if loads[s] else Q(0), s))
    remaining, value, theta = Q(1), Q(0), Q(0)
    for s in order:
        if loads[s] == 0:
            value += costs[s]
            continue
        take = min(Q(1), remaining / loads[s])
        value += take * costs[s]
        remaining -= take * loads[s]
        theta = costs[s] / loads[s]
        if remaining == 0:
            break
    if remaining > 0:
        theta = Q(0)
    dual = theta + sum((max(Q(0), costs[s] - theta * loads[s])
                        for s in costs), Q(0))
    require(value == dual, "fractional primal/dual support mismatch")
    return value, theta


def audit_case(case, capture, upper_record):
    n, nx, k = capture['items'], capture['nx'], capture['resources']
    require(capture['valid'] and capture['baseline']['valid'], "invalid baseline")
    require((n, k) == (case['items'], case['resources']), "case dimensions differ")
    p = list(map(Q, capture['p']))
    F = [list(map(Q, row)) for row in capture['F']]
    b, caps = list(map(Q, capture['b'])), list(map(Q, capture['M']))
    y = list(map(Q, capture['baseline']['point'][nx:nx+n]))
    require(len(y) == n and len(F) == k and len(b) == k and len(caps) == k,
            "inconsistent dimensions")
    require(all(v >= 0 for v in p + y + caps) and all(v > 0 for v in b),
            "unsupported point/cap/capacity signs")
    require(all(len(row) == n and all(v >= 0 for v in row) for row in F),
            "unsupported resource matrix")
    # Every represented M independently passes the ALL-KKT density theorem.
    cap_loads = []
    for row, br, cap in zip(F, b, caps):
        high_load = sum((v for pi, v in zip(p, row) if pi > cap*v), Q(0))
        require(high_load < br, "native density cap fails exact strict certificate")
        cap_loads.append(str(high_load))
    loads = [sum((v*yi for v, yi in zip(row, y)), Q(0))/br
             for row, br in zip(F, b)]
    profit = sum((pi*yi for pi, yi in zip(p, y)), Q(0))
    witness = upper_record['competitive_witness']
    x, prices = list(map(Q, witness['leader'])), list(map(Q, witness['prices']))
    require(len(x) == n and len(prices) == k and
            all(0 <= v <= 1 for v in x) and all(v >= 0 for v in prices),
            "invalid saved upper-witness boxes/prices")
    upper = sum((br*pi for br, pi in zip(b, prices)), Q(0)) + sum(
        ((1-x[i])*max(Q(0), p[i]-sum((F[s][i]*prices[s] for s in range(k)), Q(0)))
         for i in range(n)), Q(0))
    require(upper == Q(witness['upper']), "saved weak-dual upper mismatch")
    rows = []
    for core in case['cores']:
        r, floor = core['resource'], Q(core['lower'])
        baseline = next(v for v in core['evaluations'] if v['arm'] == 'baseline')
        require(profit == Q(baseline['profit']), "core/capture baseline profit mismatch")
        require(Q(core['represented_rhs']) <= floor, "unsafe represented core floor")
        costs = {}
        for term in core['penalties']:
            s, a = term['resource'], Q(term['exact_penalty'])
            require(s != r and s not in costs, "duplicate/retained penalty resource")
            require(a == Q(term['policy_consumption_upper'])-b[s], "penalty mismatch")
            require(Q(term['represented_penalty']) >= a, "unsafe represented penalty")
            costs[s] = max(Q(0), a)*caps[s]
        require(set(costs) == set(range(k))-{r}, "incomplete omitted-resource costs")
        total = sum(costs.values(), Q(0))
        support, theta = fractional_support(costs, loads)
        # Any violated cover has z(T)<1; its c(T) is at most support.
        d_upper = floor-total+support
        eligible = floor > upper
        order = sorted(costs, key=lambda s: (-costs[s], s))
        residual, chosen = total, []
        if eligible:
            for s in order:
                if floor-residual > upper:
                    break
                chosen.append(s)
                residual -= costs[s]
            require(floor-residual > upper, "full omitted set failed eligible cover")
            # Largest costs maximize c(T) at every cardinality. The previous
            # cardinality failing proves the exact minimum-cardinality cover.
            require(not chosen or floor-residual-costs[chosen[-1]] <= upper,
                    "minimum-cardinality certificate failed")
        row = {'instance': case['instance'], 'resources': k, 'items': n,
               'core': r, 'floor': str(floor), 'certified_upper': str(upper),
               'baseline_profit': str(profit), 'core_floor_gt_certified_upper': eligible,
               'total_cover_cost': str(total), 'fractional_support_upper': str(support),
               'fractional_support_dual_price': str(theta),
               'max_D_when_cover_load_le_one': str(d_upper),
               'competitive_no_violated_cover_proved': d_upper <= upper,
               'unconditional_no_violated_cover_proved': max(Q(0), d_upper) <= profit,
               'minimum_cardinality': len(chosen) if eligible else None,
               'minimum_cardinality_T': chosen,
               'minimum_cardinality_cover_D': str(floor-residual) if eligible else None,
               'minimum_cardinality_cover_load': str(sum((loads[s] for s in chosen), Q(0)))
                   if eligible else None,
               'minimum_point_resource_load': str(min(loads))}
        rows.append(row)
    return rows, {'instance': case['instance'], 'resources': k, 'items': n,
                  'normalized_resource_loads': list(map(str, loads)),
                  'native_density_caps': list(map(str, caps)),
                  'exact_strict_high_support_loads': cap_loads,
                  'all_density_caps_recertified': True,
                  'saved_weak_dual_upper_recomputed': str(upper)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cores', type=Path, default=ROOT/'results/or810_exact_resource_core_screen.json')
    parser.add_argument('--uppers', type=Path, default=ROOT/'results/or810_local_density_screen.json')
    parser.add_argument('--captures', type=Path, default=ROOT/'results/or810_subset_mixed_native')
    parser.add_argument('--output-dir', type=Path, default=ROOT/'results/or810_activity_covers')
    args = parser.parse_args()
    screen, uppers = json.loads(args.cores.read_text()), json.loads(args.uppers.read_text())
    records = {r['instance']: r for r in uppers['records']}
    files = {str(args.cores.relative_to(ROOT)): sha(args.cores),
             str(args.uppers.relative_to(ROOT)): sha(args.uppers)}
    freeze_path = args.captures/'freeze.json'
    freeze = json.loads(freeze_path.read_text())
    for source in (screen, uppers):
        require(source['files_sha256'][str(freeze_path.relative_to(ROOT))] == sha(freeze_path),
                "capture freeze hash mismatch")
    files[str(freeze_path.relative_to(ROOT))] = sha(freeze_path)
    names = [c['instance'] for c in screen['results']]
    require(len(names) == len(set(names)) == 9 and set(names) == set(freeze['names']),
            "frozen nine-case membership mismatch")
    rows, cases = [], []
    for case in screen['results']:
        path = args.captures/(case['instance']+'.json')
        key, digest = str(path.relative_to(ROOT)), sha(path)
        for source in (screen, uppers):
            require(source['files_sha256'][key] == digest, "capture input hash mismatch")
        files[key] = digest
        result, certificates = audit_case(case, json.loads(path.read_text()), records[case['instance']])
        rows.extend(result)
        cases.append(certificates)
    require(len(rows) == 159, "expected 159 retained singleton-core/baseline pairs")
    counts = {'cases': len(cases), 'core_baseline_pairs': len(rows),
              'eligible_cores': sum(r['core_floor_gt_certified_upper'] for r in rows),
              'competitive_no_violated_cover_proved': sum(r['competitive_no_violated_cover_proved'] for r in rows),
              'unconditional_no_violated_cover_proved': sum(r['unconditional_no_violated_cover_proved'] for r in rows),
              'lp_calls': 0, 'native_calls': 0}
    output = {'scope': 'All 159 singleton cores against nine archived baseline points only; no actual node domains or native performance measurement.',
              'certificate_scope': 'Raw leader-feasibility and exact scalar core-floor certificates are inherited from the hash-bound input audits. Weak-dual upper evaluation, native density caps and cover nonseparation are replayed here exactly.',
              'arithmetic': 'fractions.Fraction, including exact binary64 capture values; no clipping or tolerances',
              'script_sha256': sha(__file__), 'files_sha256': files,
              'inherited_original_input_sha256': freeze['input_hashes'],
              'counts': counts, 'cases': cases, 'rows': rows}
    args.output_dir.mkdir(parents=True, exist_ok=True)
    (args.output_dir/'audit.json').write_text(json.dumps(output, indent=2)+'\n')
    with (args.output_dir/'per-core.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows({**r, 'minimum_cardinality_T': json.dumps(r['minimum_cardinality_T'])}
                         for r in rows)
    require(counts['eligible_cores'] == 5 and
            counts['competitive_no_violated_cover_proved'] == 159 and
            counts['unconditional_no_violated_cover_proved'] == 159,
            "archived negative result did not reproduce")
    require(all(r['minimum_cardinality'] == 28 for r in rows if r['core_floor_gt_certified_upper']),
            "eligible minimum-cardinality covers changed")
    print(json.dumps(counts, sort_keys=True))


if __name__ == '__main__':
    main()
