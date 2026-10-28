#!/usr/bin/env python3
"""Read-only independent combined audit of the predefined common-slack-rank sweep."""
import argparse
import hashlib
import itertools
import json
import math
import re
from pathlib import Path

import analyze_frozen_plan as frozen
import analyze_lungo_native as native


def shifted(values, shift):
    return math.exp(sum(math.log(v + shift) for v in values) / len(values)) - shift


def compare(records, base, candidate, keys):
    b, v = records[base], records[candidate]
    solved = lambda r: r['status'] in native.SOLVED
    common = [k for k in keys if solved(b[k]) and solved(v[k])]
    out = dict(base=base, candidate=candidate, expected=len(keys), common=len(common),
               base_solved=sum(solved(b[k]) for k in keys),
               candidate_solved=sum(solved(v[k]) for k in keys),
               gained=[k for k in keys if solved(v[k]) and not solved(b[k])],
               lost=[k for k in keys if solved(b[k]) and not solved(v[k])],
               faster=sum(v[k]['time'] < b[k]['time'] for k in common),
               slower=sum(v[k]['time'] > b[k]['time'] for k in common),
               equal=sum(v[k]['time'] == b[k]['time'] for k in common))
    for label, selected, cap in [('common', common, False), ('capped', keys, True)]:
        if not selected:
            out[label + '_ratios'] = {'1': None, '10': None}
            continue
        out[label + '_ratios'] = {
            str(s): shifted([min(300., v[k]['time']) if cap else v[k]['time'] for k in selected], s)
            / shifted([min(300., b[k]['time']) if cap else b[k]['time'] for k in selected], s)
            for s in [1, 10]
        }
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[3]
    campaign, evaluation = args.campaign, args.campaign / 'evaluation-worktree'
    parse_log = native.load_parser(evaluation)
    for name, rows in json.loads((campaign / 'or35-reference-intervals.json').read_text()).items():
        valid = [r for r in rows if r.get('status') in {'Optimal', 'Time limit reached'}]
        lows = [r['dual'] for r in valid if r.get('dual') is not None and math.isfinite(r['dual'])]
        highs = [r['primal'] for r in valid if r.get('primal') is not None and math.isfinite(r['primal'])]
        if lows and highs:
            native.REFERENCES[name] = max(lows), min(highs)
    records, provenance, checks = {}, {}, []
    for group in ['high7_common_slack_rank', 'high7_common_slack_rank_repeat']:
        directory = root / 'research/lp-lp-cuts/results' / group
        plan = json.loads((directory / (group.replace('_', '-') + '-plan.json')).read_text())
        saved = json.loads((directory / 'analysis.json').read_text())
        pin = Path(plan['pin'])
        manifest = json.loads((directory / 'pin/manifest.json').read_text())
        assert all(hashlib.sha256((pin / f).read_bytes()).hexdigest() == h for f, h in manifest.items())
        inputs = json.loads((directory / 'input-manifests.json').read_text())
        assert all(hashlib.sha256((campaign / ('instances-' + subset) / f).read_bytes()).hexdigest() == h
                   for subset, fs in inputs.items() for f, h in fs.items())
        preflight = json.loads((directory / 'preflight/summary.json').read_text())
        assert len(preflight) == 6 * len(plan['plan']) and all(p['passed'] for p in preflight)
        for family, variant, subset, seed, jobs in plan['plan']:
            run = f'lp-{family}-{variant}-s{seed}-300'
            run_dir = evaluation / 'results' / run
            names = sorted(f.stem for f in (campaign / ('instances-' + subset)).glob('*.aux'))
            assert len(names) == 7 and {p.stem for p in run_dir.glob('*.log')} == set(names)
            actual = native.read_run([run_dir], names, parse_log, 1e-4)
            assert not actual['flags'], actual['flags']
            params = actual['params'][0]
            expected_env = {**plan['common'], **plan['variants'][variant]}
            assert params['env_knobs'] == expected_env and 'HBS_PLUNGE' not in expected_env
            assert params['solver_args'] == ['-r', 'lp-lp', '-t', '300', '-j', '1', '--seed', str(seed)]
            assert (params['time_limit'], params['jobs'], params['solver_threads']) == (300, jobs, 1)
            assert params['solver'] == str(pin / 'highs-bilevel')
            assert params['git_commit'] == (pin / 'highs-bilevel.git-commit').read_text().strip()
            provenance[run] = params
            for case, record in actual['records'].items():
                text = Path(record['path']).read_text()
                assert len(re.findall(r'^wall time: [\d.]+s$', text, re.M)) == 1
                assert json.loads(re.search(r'^env knobs: (.+)$', text, re.M)[1]) == expected_env
                assert record['exit_code'] == (3 if record['status'] == 'Time limit reached' else 0)
                assert record['time_source'] == 'solver Timing'
                record.update(frozen.new_diagnostics(text))
                previous = saved['runs'][run]['records'][case]
                # Later private-delivery diagnostics are absent from this frozen schema.
                assert all(record[k] == 0 for k in record if k.startswith(('private_', 'core_', 'slack_cglp_', 'native_policy_', 'resource_cap_')))
                comparable = {k: v for k, v in record.items() if not k.startswith(('private_', 'core_', 'slack_cglp_', 'native_policy_', 'resource_cap_'))}
                assert comparable['new_diagnostics'].get('private', []) == []
                assert comparable['new_diagnostics'].get('core', []) == []
                assert comparable['new_diagnostics'].get('slack_cglp', []) == []
                assert comparable['new_diagnostics'].get('native_policy', []) == []
                assert comparable['new_diagnostics'].get('resource_cap', []) == []
                comparable['new_diagnostics'] = {k: v for k, v in comparable['new_diagnostics'].items() if k not in {'private', 'core', 'slack_cglp', 'native_policy', 'resource_cap'}}
                assert all(comparable[k] == previous[k] for k in comparable), (run, case)
                assert record['conic_floor_cap_added'] == record['menu_registered'] == 0
                assert record['conic_rank_added'] == 0
                diagnostic = record['new_diagnostics']['conic']
                if variant != 'control':
                    assert len(diagnostic) == 1 and record['radial_added'] == 1
                    d = diagnostic[0]
                    assert int(d['common_slack_rank']) == (variant == 'rank19plus1')
                    assert int(d['rank_reserved']) == (variant == 'rank19plus1')
                    assert int(d['base_cut_limit']) == (20 if variant == 'slack20' else 19)
                    assert record['conic_added'] == record['conic_unit_added'] + record['conic_slack_added'] + record['conic_slack_rank_added']
                record['seed'] = seed
                record['case'] = case
                record['raw_sha256'] = hashlib.sha256(text.encode()).hexdigest()
                records.setdefault(variant, {})[f'{case}@s{seed}'] = record
        checks.append(dict(group=group, logs=7 * len(plan['plan']), preflights=len(preflight),
                           hashes_configs_headers_raw_records_and_diagnostics_pass=True))
    keys = sorted(records['control'])
    assert len(keys) == 21 and all(set(v) == set(keys) for v in records.values())
    for base, candidate in itertools.combinations(records, 2):
        for key in keys:
            for b, v in [(base, candidate), (candidate, base)]:
                primal, dual = records[b][key]['primal'], records[v][key]['dual']
                assert primal >= dual - 1e-4 * max(1., abs(primal), abs(dual)), (base, candidate, key)
    prefix_fields = ['unit_added', 'slack_added', 'rounds', 'probes', 'captures', 'selector_solves', 'certified', 'iterations']
    for key in keys:
        b = records['slack19'][key]['new_diagnostics']['conic'][0]
        v = records['rank19plus1'][key]['new_diagnostics']['conic'][0]
        assert all(b[f] == v[f] for f in prefix_fields), key
    selections = {'all21': keys,
                  **{f'seed{s}': [k for k in keys if k.endswith(f'@s{s}')] for s in range(3)},
                  'OR15_all15': [k for k in keys if k.startswith('OR')],
                  'imkp_all6': [k for k in keys if not k.startswith('OR')],
                  **{case: [k for k in keys if k.startswith(case + '@')] for case in sorted({r['case'] for r in records['control'].values()})}}
    pairs = {selection: [compare(records, b, v, selected) for b, v in itertools.combinations(records, 2)]
             for selection, selected in selections.items()}
    args.output.mkdir(exist_ok=True, parents=True)
    (args.output / 'combined-analysis.json').write_text(json.dumps(dict(checks=checks, records=records,
        provenance=provenance, pairs=pairs, base19_preparation_counter_match_fields=prefix_fields,
        all21_base19_preparation_counters_match=True, all126_same_seed_pair_bound_checks_pass=True), indent=2, allow_nan=False) + '\n')
    columns = ['variant', 'case', 'seed', 'status', 'time', 'nodes', 'gap_pct', 'conic_unit_added',
               'conic_slack_added', 'conic_slack_rank_added', 'conic_slack_rank_pool',
               'conic_slack_rank_candidates', 'conic_slack_rank_certified', 'raw_sha256']
    lines = ['\t'.join(columns)]
    for variant, rs in records.items():
        for key in sorted(rs):
            r = {'variant': variant, **rs[key]}
            lines.append('\t'.join(str(r[k]) for k in columns))
    (args.output / 'all-cases.tsv').write_text('\n'.join(lines) + '\n')
    print(json.dumps(dict(checks=checks, all21_base19_preparation_counters_match=True,
                         pooled_pairs=pairs['all21']), indent=2))


if __name__ == '__main__':
    main()
