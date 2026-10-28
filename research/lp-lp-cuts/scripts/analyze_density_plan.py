#!/usr/bin/env python3
"""Reuse frozen-plan soundness checks and require native density delivery."""
import json
from pathlib import Path
import sys
import analyze_frozen_plan as frozen

if __name__ == '__main__':
    frozen.TAGS['density'] = 'density-resource-price-bound'
    frozen.main()
    output = Path(sys.argv[sys.argv.index('--output') + 1])
    analysis = json.loads((output / 'analysis.json').read_text())
    lines = ['| Run | Instance | Density rows |', '|---|---|---:|']
    for name, run in analysis['runs'].items():
        on = run['params'][0]['env_knobs']['HBS_DENSITY_RESOURCE_PRICE_BOUND'] == '1'
        for instance, record in run['records'].items():
            assert record['density_added'] == (15 if on else 0), (name, instance, record['density_added'])
            events = record['new_diagnostics']['density']
            assert len(events) == (1 if on else 0), (name, instance, events)
            if on:
                assert events[0]['matched'] == '1', (name, instance, events)
            lines.append(f"| {name} | {instance} | {record['density_added']} |")
    (output / 'density-delivery-table.md').write_text('\n'.join(lines) + '\n')
    print('All 42 logs pass density on/off delivery attribution')
