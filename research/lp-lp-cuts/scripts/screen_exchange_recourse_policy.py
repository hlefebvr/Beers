#!/usr/bin/env python3
"""Predeclared seven-case research screen. Execute only after native timing.

At most three coefficient-selected donor-free policies / ten seconds per case.
--prepare-only reads no models and runs no LP; --replay uses stdlib exact math.
"""
import argparse
from fractions import Fraction as Q
import hashlib
import json
import os
from pathlib import Path
import re
import time

import prototype_exchange_recourse_policy as policy


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(record):
    # Exact prior verifier includes original objective, boxes, signs, gate
    # bijection, dimension guards and both MPS/AUX hashes from native census.
    from verify_conic_native_census import exact_structure
    from verify_critical_price_exact import read_aux, read_mps
    audit = exact_structure(record); assert audit['lp_lp_preeligible']
    paths = list(map(Path, record['inputs']))
    aux = next(p for p in paths if p.suffix == '.aux'); mps = next(p for p in paths if p != aux)
    profits, follower_rows, _ = read_aux(aux)
    rows, matrix, _, rhs, _, _, _ = read_mps(mps)
    names = list(profits); followers = set(names); partner = {}; resources = []
    def normal(name):
        sign = Q(1 if rows[name] == 'L' else -1)
        return {j: sign * v for j, v in matrix.get(name, {}).items()}, sign * rhs.get(name, 0)
    for name in sorted(follower_rows):
        row, cap = normal(name); xs = set(row) - followers
        if xs:
            partner[next(j for j in row if j in followers)] = next(iter(xs))
        else:
            resources.append((name, row, cap))
    budgets = [(name, *normal(name)) for name in sorted(set(rows) - follower_rows) if rows[name] != 'N']
    # Every matrix and its RHS are built from the SAME named row. Never zip
    # separately sorted coefficient and capacity sequences or import old IDs.
    data = {'instance': record['instance'], 'n': len(names), 'p': [str(profits[j]) for j in names],
            'F': [[str(row.get(j, 0)) for j in names] for _, row, _ in resources],
            'B': [str(cap) for _, _, cap in resources],
            'W': [[str(row.get(partner[j], 0)) for j in names] for _, row, _ in budgets],
            'A': [str(cap) for _, _, cap in budgets],
            'follower_names': names, 'gate_partner_names': [partner[j] for j in names],
            'resource_names': [name for name, _, _ in resources],
            'budget_names': [name for name, _, _ in budgets], 'input_hashes': record['inputs'],
            'exact_structure_verification': audit}
    policy.canonical(data)
    assert (data['n'], len(resources), len(budgets)) == (record['follower_items'], record['resources'], record['budgets'])
    return data


def receivers(data):
    n, p, F, b, _, _ = policy.canonical(data); names = data['follower_names']
    def efficiency(i, denominator):
        return (denominator == 0, p[i] / denominator if denominator else p[i])
    scores = [[(False, v) for v in p],
              [efficiency(i, sum(row[i] / cap for row, cap in zip(F, b))) for i in range(n)],
              [efficiency(i, max(row[i] / cap for row, cap in zip(F, b))) for i in range(n)]]
    selected = []
    for label, values in zip(('profit', 'mean-resource-efficiency', 'bottleneck-resource-efficiency'), scores):
        eligible = [i for i in range(n) if i not in [r['receiver'] for r in selected]]
        if not eligible:
            break
        i = min(eligible, key=lambda i: (-int(values[i][0]), -values[i][1], names[i]))
        selected.append({'receiver': i, 'follower_name': names[i], 'score_family': label,
                         'exact_score': 'infinite: zero resource use' if values[i][0] else str(values[i][1]),
                         'donors': [], 'alpha': []})
    return selected


def reference(record, old):
    rows = old['runs']['lp-high7-global-menu-static-bundle-s0-300']['records']
    row = rows[record['instance']]; radial = row['new_diagnostics']['radial']
    assert len(radial) == 1 and radial[0]['added'] == '1'
    from decimal import Decimal
    printed = radial[0]['lower']; value = Q(printed)
    log = Path(row['path']).read_text()
    logged = [re.search(r'\blower=([^ ]+)', line).group(1) for line in log.splitlines()
              if line.startswith('[radial-policy-bound]') and re.search(r'\blower=([^ ]+)', line)]
    assert logged == [printed], 'saved uniform comparison differs from original producer log'
    last = Q(10) ** Decimal(printed).as_tuple().exponent
    # Logged only to six significant digits: retain this uncertainty instead
    # of presenting the printed value as the exact uniform policy optimum.
    return {'printed_uniform_floor': printed,
            'conservative_print_interval': [str(value - last), str(value + last)],
            'old_log': row['path'], 'old_log_sha256': digest(row['path']),
            'premise': 'Inherited certified producer; decimal logging is not a rational branch proof.'}


def replay(result):
    checked = 0
    for record in result['records']:
        if 'data' not in record:
            continue
        assert receivers(record['data']) == record['selected_receivers']
        for attempt in record.get('attempts', []):
            if 'proof' in attempt.get('result', {}):
                r = attempt['result']
                assert policy.certify(record['data'], attempt['source'], **r['proof']) == r['certificate']
                checked += 1
    return {'exact_policies_replayed': checked, 'records': len(result['records']), 'lp_calls': 0}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--census', type=Path, default=Path('research/lp-lp-cuts/results/conic_automatic_policy/native-census.json'))
    parser.add_argument('--uniform-reference', type=Path, default=Path('research/lp-lp-cuts/results/high7_global_menu/analysis.json'))
    parser.add_argument('--output', type=Path)
    parser.add_argument('--prepare-only', action='store_true'); parser.add_argument('--replay', type=Path)
    parser.add_argument('--solve', action='store_true'); args = parser.parse_args()
    if args.replay:
        print(json.dumps(replay(json.loads(args.replay.read_text())))); return
    assert args.output and (args.prepare_only != args.solve)
    census = json.loads(args.census.read_text())
    selected = [r for r in census['records'] if r.get('proposed_lp_lp_preeligible')]
    assert len(selected) == 7 and len({r['instance'] for r in selected}) == len(selected)
    result = {'plan': 'exchange_recourse_policy_plan.md', 'solver_threads': 1, 'seconds_per_instance': 10,
              'max_policies_per_instance': 3, 'lp_calls': 0, 'census_sha256': digest(args.census),
              'reference_sha256': digest(args.uniform_reference), 'source_sha256': digest(__file__),
              'math_source_sha256': digest(Path(policy.__file__)), 'records': []}
    if args.prepare_only:
        result['records'] = [{'instance': r['instance'], 'family': r['family'], 'inputs': r['inputs'],
                              'status': 'queued; no model read or optimization'} for r in selected]
    else:
        for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
            os.environ[key] = '1'
        # Import/setup time is inside the first case's clock below.
        old = json.loads(args.uniform_reference.read_text())
        for raw in selected:
            start = time.monotonic(); record = {'instance': raw['instance'], 'family': raw['family'], 'attempts': []}
            result['records'].append(record)
            try:
                data = load(raw); record['data'] = data; record['reference'] = reference(raw, old)
                record['selected_receivers'] = receivers(data)
                for source in record['selected_receivers']:
                    remaining = 10 - (time.monotonic() - start)
                    if remaining <= 0:
                        record['attempts'].append({'source': source, 'status': 'unattempted: per-case deadline'}); continue
                    attempt = {'source': source}; record['attempts'].append(attempt)
                    try:
                        # Three-second branch-model limit; setup/repair remain
                        # charged to the whole ten-second research allowance.
                        attempt['result'] = policy.solve(data, source, min(3., remaining))
                        result['lp_calls'] += attempt['result']['lp_calls']
                    except Exception as error:
                        attempt['error'] = repr(error)
                floors = [Q(a['result']['certificate']['exact_lower']) for a in record['attempts']
                          if 'certificate' in a.get('result', {})]
                record['best_certified_lower'] = str(max(floors)) if floors else None
                ref = record['reference']['conservative_print_interval']
                record['above_logged_uniform_interval'] = bool(floors and max(floors) > Q(ref[1]))
                record['status'] = 'complete; all attempted/failed policies retained'
            except Exception as error:
                record.update({'status': 'parse/reference/prototype refusal', 'error': repr(error)})
            record['seconds'] = time.monotonic() - start
            record['over_ten_seconds'] = record['seconds'] > 10
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(json.dumps(result, indent=2) + '\n')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
