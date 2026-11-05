#!/usr/bin/env python3
"""Summarize the frozen, paired 60-case resource-core AUTO census."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import statistics

REPO = Path(__file__).resolve().parents[3]
CAMPAIGN = Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023/or810-resource-core-auto-eligible60')
OUT = REPO / 'research/lp-lp-cuts/results/or810_resource_core_auto_eligible60'


def number(value):
    if value is None:
        return None
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign', type=Path, default=CAMPAIGN)
    parser.add_argument('--output', type=Path, default=OUT)
    args = parser.parse_args()
    status = json.loads((args.campaign / 'status.json').read_text())
    freeze = json.loads((args.campaign / 'execution-freeze.json').read_text())
    if status.get('status') != 'complete' or status.get('completed_pairs') != 60:
        raise SystemExit('refusing incomplete census')
    if len(status.get('cases', [])) != 60 or len(freeze.get('cohort', [])) != 60:
        raise SystemExit('census/freeze cohort size mismatch')
    frozen_names = {row['instance'] for row in freeze['cohort']}
    if {row['instance'] for row in status['cases']} != frozen_names:
        raise SystemExit('completed cases differ from frozen cohort')

    rows = []
    for pair in sorted(status['cases'], key=lambda row: row['instance']):
        off, auto = pair['auto_off'], pair['auto_default']
        if off.get('status') != 'Time limit reached' or auto.get('status') != 'Time limit reached':
            raise SystemExit(f"unexpected status for {pair['instance']}: {off.get('status')} / {auto.get('status')}")
        # Names encode the two detected resource-count families and item sizes.
        family, rest = pair['instance'].split('x', 1)
        item_count = int(rest.split('-', 1)[0])
        dual_off, dual_auto = number(off.get('dual')), number(auto.get('dual'))
        gap_off, gap_auto = number(off.get('gap_pct')), number(auto.get('gap_pct'))
        node_off, node_auto = number(off.get('nodes')), number(auto.get('nodes'))
        rows.append({
            'instance': pair['instance'], 'family': family, 'items': item_count,
            'status_off': off.get('status'), 'status_auto': auto.get('status'),
            'primal_off': number(off.get('primal')), 'primal_auto': number(auto.get('primal')),
            'dual_off': dual_off, 'dual_auto': dual_auto,
            'dual_delta_auto_minus_off': dual_auto-dual_off if dual_off is not None and dual_auto is not None else None,
            'gap_pct_off': gap_off, 'gap_pct_auto': gap_auto,
            'gap_delta_auto_minus_off': gap_auto-gap_off if gap_off is not None and gap_auto is not None else None,
            'nodes_off': node_off, 'nodes_auto': node_auto,
            'node_ratio_auto_over_off': node_auto/node_off if node_off not in (None, 0) and node_auto is not None else None,
            'elapsed_off_seconds': number(off.get('elapsed_seconds')),
            'elapsed_auto_seconds': number(auto.get('elapsed_seconds')),
            'off_log_sha256': off.get('output_sha256'),
            'auto_log_sha256': auto.get('output_sha256'),
            'auto_rows': sum('[resource-core-price-floor]' in line and 'added=1' in line for line in auto.get('policy', [])),
        })

    by_cell = []
    for family in ('OR10', 'OR30'):
        for item_count in (100, 250, 500):
            cell = [row for row in rows if row['family'] == family and row['items'] == item_count]
            deltas = [row['dual_delta_auto_minus_off'] for row in cell]
            gap_deltas = [row['gap_delta_auto_minus_off'] for row in cell]
            node_ratios = [row['node_ratio_auto_over_off'] for row in cell if row['node_ratio_auto_over_off'] is not None]
            by_cell.append({
                'family': family, 'items': item_count, 'n': len(cell),
                'positive_dual_deltas': sum(value > 0 for value in deltas),
                'negative_dual_deltas': sum(value < 0 for value in deltas),
                'near_flat_abs_dual_delta_lt_10': sum(abs(value) < 10 for value in deltas),
                'dual_delta_min': min(deltas), 'dual_delta_median': statistics.median(deltas),
                'dual_delta_mean': statistics.mean(deltas), 'dual_delta_max': max(deltas),
                'gap_delta_median_percentage_points': statistics.median(gap_deltas),
                'node_ratio_median_auto_over_off': statistics.median(node_ratios) if node_ratios else None,
                'node_ratios_available': len(node_ratios),
                'auto_solves': sum(row['status_auto'] != 'Time limit reached' for row in cell),
            })

    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / 'per_instance.csv').open('w', newline='') as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    summary = {
        'campaign': str(args.campaign),
        'execution_freeze': freeze,
        'status': status['status'],
        'pairs': len(rows), 'arms': 2*len(rows),
        'off_timeouts': sum(row['status_off'] == 'Time limit reached' for row in rows),
        'auto_timeouts': sum(row['status_auto'] == 'Time limit reached' for row in rows),
        'off_solved': sum(row['status_off'] != 'Time limit reached' for row in rows),
        'auto_solved': sum(row['status_auto'] != 'Time limit reached' for row in rows),
        'positive_dual_deltas': sum(row['dual_delta_auto_minus_off'] > 0 for row in rows),
        'negative_dual_deltas': sum(row['dual_delta_auto_minus_off'] < 0 for row in rows),
        'near_flat_abs_dual_delta_lt_10': sum(abs(row['dual_delta_auto_minus_off']) < 10 for row in rows),
        'dual_delta_gt_1000': sum(row['dual_delta_auto_minus_off'] > 1000 for row in rows),
        'dual_delta_mean': statistics.mean(row['dual_delta_auto_minus_off'] for row in rows),
        'dual_delta_median': statistics.median(row['dual_delta_auto_minus_off'] for row in rows),
        'gap_delta_median_percentage_points': statistics.median(row['gap_delta_auto_minus_off'] for row in rows),
        'cells': by_cell,
        'logs': 'Raw paired logs remain at the absolute campaign path above; per-log SHA-256 values are in per_instance.csv.',
    }
    (args.output / 'summary.json').write_text(json.dumps(summary, indent=2, sort_keys=True) + '\n')
    (args.output / 'execution-freeze.json').write_text(json.dumps(freeze, indent=2, sort_keys=True) + '\n')
    print(json.dumps({key: summary[key] for key in ('pairs','positive_dual_deltas','negative_dual_deltas','near_flat_abs_dual_delta_lt_10','dual_delta_gt_1000','off_solved','auto_solved','cells')}, indent=2))


if __name__ == '__main__':
    main()
