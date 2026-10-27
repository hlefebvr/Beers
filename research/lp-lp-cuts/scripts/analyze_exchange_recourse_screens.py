#!/usr/bin/env python3
"""Summarize both frozen recourse screens and independent audit; zero LPs."""
import argparse
from collections import Counter
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import re


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def budgets(screen):
    records = screen['records']; attempts = [a for r in records for a in r['attempts']]
    results = [a['result'] for a in attempts if 'result' in a]
    iterations = [r['simplex_iterations'] for r in results if 'simplex_iterations' in r]
    return {'records': len(records), 'selected_attempts': len(attempts), 'logged_lp_calls': screen['lp_calls'],
            'status_counts': dict(Counter(str(r.get('status', 'missing')) for r in results)),
            'per_record_seconds_sum': sum(r['seconds'] for r in records),
            'whole_screen_seconds_if_recorded': screen.get('seconds'),
            'per_record_seconds_range': [min(r['seconds'] for r in records), max(r['seconds'] for r in records)],
            'per_call_seconds_range': [min(r['seconds'] for r in results), max(r['seconds'] for r in results)],
            'over_ten_seconds': sum(r['over_ten_seconds'] for r in records),
            'errors_or_refusals': sum('error' in r or 'error' in a or 'status' not in a.get('result', {})
                                     for r in records for a in r['attempts']),
            'certified_terms': sum(r['certificate']['terms'] for r in results),
            'simplex_iterations_total_if_recorded': sum(iterations) if iterations else None,
            'simplex_iterations_range_if_recorded': [min(iterations), max(iterations)] if iterations else None,
            'simplex_iteration_records': len(iterations), 'solver_threads': screen['solver_threads']}


def analyze(folder):
    floor_path = folder / 'exchange-recourse-screen.json'
    affine_path = folder / 'exchange-recourse-affine-screen.json'
    audit_path = folder / 'exchange-recourse-independent-audit.json'
    floor = json.loads(floor_path.read_text()); affine = json.loads(affine_path.read_text())
    audit = json.loads(audit_path.read_text())
    assert audit['floor_input_sha256'] == digest(floor_path)
    assert audit['affine_input_sha256'] == digest(affine_path) and audit['lp_calls'] == 0
    floors = []
    for r in floor['records']:
        best = max(r['attempts'], key=lambda a: Q(a['result']['certificate']['exact_lower']))
        value = Q(best['result']['certificate']['exact_lower'])
        lo, hi = map(Q, r['reference']['conservative_print_interval']); midpoint = (lo + hi) / 2
        text = Path(r['reference']['old_log']).read_text()
        assert digest(r['reference']['old_log']) == r['reference']['old_log_sha256']
        native_bounds = re.findall(r'^\s+Separation\s+.*?objective\s+([^ ]+)', text, re.M)
        old = Q(native_bounds[0]) if native_bounds else None
        floors.append({'instance': r['instance'], 'best_receiver': best['source']['follower_name'],
                       'receiver_off_certificates': [
                           {'receiver': a['source']['follower_name'], 'leader_x_equals_unit_receiver_feasible':
                            all(Q(w[a['source']['receiver']]) <= Q(cap) for w, cap in zip(r['data']['W'], r['data']['A']))}
                           for a in r['attempts']],
                       'exact_floor': str(value), 'floor': float(value),
                       'printed_uniform': str(midpoint), 'uniform_print_interval': [str(lo), str(hi)],
                       'ratio_to_printed_uniform': float(value / midpoint),
                       'above_uniform_interval': value > hi,
                       'historical_static_bundle_first_separation_bound': str(old) if old is not None else None,
                       'historical_native_difference': float(value - old) if old is not None else None,
                       'historical_native_ratio': float(value / old) if old else None,
                       'historical_comparison_scope': 'different old source/profile; not a current-root or runtime comparison',
                       'seconds': r['seconds']})
    exact_rows = {(r['instance'], r['stage'], r['receiver']): r for r in audit['affine_rows']}
    points = []; unresolved = []
    for r in affine['records']:
        attempts = r['attempts']
        best = max(attempts, key=lambda a: Q(a['result']['evaluation']['exact_original_published_required_profit_at_stored_point']))
        ev = best['result']['evaluation']; ref = r['uniform_reference']
        matches = [exact_rows[(r['instance'], r['stage'], a['source']['follower_name'])] for a in attempts]
        for row in matches:
            if not row['one_diagonal_globally_implies_published_row']:
                unresolved.append(row)
        points.append({'instance': r['instance'], 'stage': r['stage'],
                       'old_exact_native_stage': r['exact_native_stage_in_old_dump'],
                       'stored_profit': float(Q(ev['exact_stored_follower_profit'])),
                       'best_receiver_by_published_demand': best['source']['follower_name'],
                       'best_published_demand': float(Q(ev['exact_original_published_required_profit_at_stored_point'])),
                       'best_row_normalized_violation': float(Q(ev['exact_original_published_normalized_violation'])),
                       'all_three_rows_separate': all(a['result']['evaluation']['separated_by_more_than_1e_6'] for a in attempts),
                       'all_three_demands_above_uniform_print_interval': all(a['result']['published_demand_above_logged_uniform_interval'] for a in attempts),
                       'uniform_printed': ref['printed_uniform_floor'],
                       'rows_implied_by_one_diagonal': sum(m['one_diagonal_globally_implies_published_row'] for m in matches),
                       'all_beta_nonpositive': all(Q(a['result']['certificate']['exact_beta']) <= 0 for a in attempts),
                       'seconds': r['seconds'], 'primal_residuals': r['binding']})
    assert len(floors) == 7 and len(points) == 10 and len(exact_rows) == 30
    return {'lp_calls': 0, 'input_sha256': {str(p): digest(p) for p in (floor_path, affine_path, audit_path)},
            'source_sha256': digest(__file__), 'floor_budgets': budgets(floor), 'affine_budgets': budgets(affine),
            'floors': floors, 'old_points': points, 'independent_audit_counts': audit['count'],
            'four_rows_not_proven_implied_by_this_diagonal_comparator': unresolved,
            'limitations': ['The floor screen is negative on all five OR15 cases relative to uniform.',
                            'Independent audit proves26/30 published affine rows implied by feasible diagonal rows.',
                            'The other four are unresolved against the full diagonal family, not established new content.',
                            'Old first-observation native origin is unasserted; no current native-root/timing claim.',
                            'Constant-floor results omit achieved iteration counts; source requests a200000 cap.']}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=Path('research/lp-lp-cuts/results'))
    parser.add_argument('--output', type=Path, default=Path('research/lp-lp-cuts/results/exchange-recourse-screen-summary.json'))
    args = parser.parse_args(); result = analyze(args.results)
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'lp_calls': 0, 'cases': len(result['floors']), 'old_points': len(result['old_points']),
                      'independent_counts': result['independent_audit_counts']}))


if __name__ == '__main__':
    main()
