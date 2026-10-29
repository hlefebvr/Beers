#!/usr/bin/env python3
"""Audit all corrected NONE/AUTO full810 records after the timing/idle gate.

Reuses the first census's failure-retaining parsers and comparison functions.
Paths and native provenance come from the corrected prospective/execution
freezes. This command never builds, solves, ingests or publishes anything.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

import analyze_or810_plan as original
from collect_or_references import finite, invalid_tagged
from run_or810_corrected_full import metadata, quarantine_gate

REGRESSIONS = ('OR30x500-0.75_5.dat-0', 'OR5x100-0.75_1.dat-50')


def evaluate_pair(plan, names, items, references, evaluation, pin, commit, parse):
    """Always retain every planned case; errors never select the cohort."""
    flags, refs, runs, by_arm = [], references['references'], {}, {}
    for name in names:
        rows = refs.get(name, [])
        if any(invalid_tagged(row.get('tags')) for row in rows):
            flags.append(name+': collector leaked explicitly invalid-tagged reference; retained in evidence, excluded from endpoints')
        usable = [row for row in rows if not invalid_tagged(row.get('tags'))]
        lower = [r['dual'] for r in usable if r.get('status') in ('Optimal', 'Time limit reached') and finite(r.get('dual'))]
        upper = [r['primal'] for r in usable if r.get('status') in ('Optimal', 'Time limit reached') and finite(r.get('primal'))]
        if lower and upper:
            original.check(flags, max(lower) <= min(upper)+1e-4*max(1, abs(max(lower)), abs(min(upper))),
                           name+': recorded reference intervals conflict')
    original.audit.REFERENCES.clear()
    for arm in ('none', 'auto'):
        run_name = 'lp-'+plan['family']+'-'+arm+'-s0-300'
        directory = evaluation/'results'/run_name
        run = {'params': [{}], 'records': {}, 'flags': []}
        try:
            params = json.loads((directory/'params.json').read_text())
            run['params'] = [params]
            expected = {'solver': str(pin/'highs-bilevel'), 'git_commit': commit, 'time_limit': 300,
                        'jobs': 3, 'solver_threads': 1,
                        'instance_dir': plan['instances'],
                        'solver_args': ['-r', 'lp-lp', '-t', '300', '-j', '1', '--seed', '0'],
                        'env_knobs': {**plan['common'], **plan['variants'][arm]}}
            for key, value in expected.items():
                original.check(run['flags'], params.get(key) == value, 'parameter mismatch: '+key)
        except Exception as error:
            run['flags'].append('parameter read failed: '+str(error))
        actual = {p.stem for p in directory.glob('*.log')}
        original.check(run['flags'], actual == set(names),
                       f'log membership mismatch missing={sorted(set(names)-actual)} extra={sorted(actual-set(names))}')
        for name in names:
            row = original.parse_case(directory, name, parse)
            evidence = refs.get(name, [])
            usable = [r for r in evidence if not invalid_tagged(r.get('tags'))]
            lo = [r['dual'] for r in usable if r.get('status') in ('Optimal', 'Time limit reached') and finite(r.get('dual'))]
            hi = [r['primal'] for r in usable if r.get('status') in ('Optimal', 'Time limit reached') and finite(r.get('primal'))]
            row.update(reference_evidence=evidence, reference_lower=max(lo) if lo else None,
                       reference_upper=min(hi) if hi else None)
            for endpoint, bound, sense in [('primal', row['reference_lower'], -1), ('dual', row['reference_upper'], 1)]:
                x = row.get(endpoint)
                if finite(x) and finite(bound):
                    original.check(row['flags'], sense*(x-bound) <= 1e-4*max(1, abs(x), abs(bound)),
                                   endpoint+' violates recorded reference endpoint')
            if hi:
                original.check(row['flags'], row['status'] != 'Infeasible', 'infeasible against recorded feasible incumbent')
            if arm == 'none':
                zero = [k for k in row if k.endswith('_added')] + ['radial_queued', 'deferred_floor_attempts',
                    'private_registered', 'menu_registered', 'cached_primal_events']
                for key in zero:
                    original.check(row['flags'], not row.get(key), f'NONE gate leakage: {key}={row.get(key)}')
                for key, events in row.get('diagnostics', {}).items():
                    original.check(row['flags'], not events, 'NONE unexpected producer/cached-primal diagnostic: '+key)
            if name in REGRESSIONS:
                original.check(row['flags'], row.get('status') in ('Optimal', 'Time limit reached')
                               and finite(row.get('primal')), 'original SD-delivery regression has no feasible incumbent; root review required')
            run['records'][name] = row
            run['flags'].extend(name+': '+f for f in row['flags'])
        runs[run_name], by_arm[arm] = run, run
    full = original.compare(by_arm['none'], by_arm['auto'], names)
    groups = {}
    for item in items:
        name = item['stem']
        resource, size = item['raw_resource_count_estimate_aux_constraints_minus_vars'], item['follower_items_from_aux_numvars']
        match = re.search(r'x\d+-([\d.]+)_', name)
        rho = match.group(1) if match else 'unavailable'
        for group in [f'resources={resource}', f'items={size}', f'rho={rho}',
                      f'resources={resource}/items={size}', f'resources={resource}/items={size}/rho={rho}']:
            groups.setdefault(group, []).append(name)
    subgroups = {key: original.compare(by_arm['none'], by_arm['auto'], sorted(values)) for key, values in groups.items()}
    flags += [name+': '+f for name, run in runs.items() for f in run['flags']] + full['pair_flags']
    regression = {name: {arm: {key: by_arm[arm]['records'][name].get(key)
        for key in ('status', 'primal', 'dual', 'complete', 'flags')} for arm in ('none', 'auto')}
        for name in REGRESSIONS if name in names}
    return runs, full, subgroups, flags, regression


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('campaign', 'solver-repo', 'references', 'output', 'validation'):
        parser.add_argument('--'+key, type=Path, required=True)
    parser.add_argument('--metadata', type=Path, default=Path(__file__).resolve().parents[1]/'results/or810_corrected_full')
    args = parser.parse_args()
    c, flags, evidence = args.campaign.resolve(), [], {}
    from finish_corrected_or810 import wait_ready
    wait_ready(c, once=True)  # Standalone invocation cannot bypass timing protection.
    plan, prospective = metadata(args.metadata)
    execution = json.loads((c/'execution-freeze.json').read_text())
    parent, evaluation, pin = c.parent, Path(plan['evaluation']), Path(execution['pin'])
    args.output.mkdir(parents=True, exist_ok=True)
    inventory = json.loads(Path(plan['inventory']).read_text())
    items, names = inventory['records'], sorted(r['stem'] for r in inventory['records'])
    original.check(flags, len(names) == len(set(names)) == 810, 'inventory must retain exactly 810 unique cases')
    original.check(flags, Path(plan['campaign']).resolve() == c, 'corrected campaign directory mismatch')
    for key, path in [('inventory_sha256', Path(plan['inventory'])), ('input_manifest_sha256', Path(plan['input_manifest'])),
                      ('original_plan_sha256', parent/'or810-auto-census-plan.json')]:
        original.check(flags, original.digest(path) == prospective[key], 'prospective '+key+' mismatch')
    original.check(flags, execution.get('prospective_plan_sha256') == original.digest(args.metadata/'plan.json'), 'execution prospective plan hash mismatch')
    original.check(flags, execution.get('input_manifest_sha256') == prospective['input_manifest_sha256'], 'execution input manifest mismatch')
    original.check(flags, execution.get('settings') == {'seconds': 300, 'jobs': 3, 'threads': 1, 'seed': 0}, 'execution settings mismatch')
    expected_runs = {arm: 'lp-'+plan['family']+'-'+arm+'-s0-300' for arm in plan['arm_order']}
    original.check(flags, execution.get('run_names') == expected_runs, 'execution result names mismatch')
    expected_env = {arm: {**plan['common'], **plan['variants'][arm]} for arm in plan['arm_order']}
    original.check(flags, execution.get('environment') == expected_env, 'execution solver profiles mismatch')
    try:
        quarantine_gate(parent)
        original.check(flags, original.digest(parent/'or810-auto-census-quarantine-review.json') == execution['quarantine_review_sha256'], 'quarantine review changed')
    except Exception as error:
        flags.append('quarantine evidence failed: '+str(error))
    commit = (pin/'highs-bilevel.git-commit').read_text().strip()
    original.check(flags, commit == execution.get('source_commit'), 'new pin commit differs from execution freeze')
    original.check(flags, original.digest(pin/'manifest.json') == execution.get('manifest_sha256'), 'new pin manifest differs from execution freeze')
    for member, expected in json.loads((pin/'manifest.json').read_text()).items():
        try:
            original.check(flags, original.digest(pin/member) == expected, 'pin hash mismatch: '+member)
        except Exception as error:
            flags.append('pin verification failed '+member+': '+str(error))
    native = json.loads((pin/'native-source-sha256.json').read_text())
    validation = json.loads(args.validation.read_text())
    original.check(flags, original.digest(args.validation) == execution.get('validation_sha256'), 'native validation certificate changed')
    original.check(flags, validation.get('status') == 'passed' and validation.get('source_commit') == commit
                   and validation.get('native_hashes') == native, 'native validation/source identity mismatch')
    original.check(flags, all(validation.get('checks', {}).get(k) is True for k in plan['native_required_checks']),
                   'required corrected native checks incomplete')
    for member, expected in native.items():
        try:
            raw = subprocess.check_output(['git', 'show', commit+':'+member], cwd=args.solver_repo)
            original.check(flags, hashlib.sha256(raw).hexdigest() == expected, 'new pinned git source hash mismatch: '+member)
        except Exception as error:
            flags.append('new pinned source verification failed '+member+': '+str(error))
    hashes = json.loads(Path(plan['input_manifest']).read_text())['or810']
    original.check(flags, set(hashes) == {n+s for n in names for s in ('.aux', '.mps.gz')}, 'input manifest membership mismatch')
    for member, expected in hashes.items():
        try:
            original.check(flags, original.digest(Path(plan['instances'])/member) == expected, 'input hash mismatch: '+member)
        except Exception as error:
            flags.append('input verification failed '+member+': '+str(error))
    preflight = json.loads((c/'paired-preflight/summary.json').read_text())
    known = {'2AP05-1', 'weish10.dat-100', 'rndgraph-80_3-3-3_002', 'interdiction35-6', 'K5030W09.KNP', 'sorrell3_0_100'}
    original.check(flags, {(v.get('arm'), v.get('seed'), v.get('instance')) for v in preflight} ==
                   {(arm, 0, n) for arm in ('none', 'auto') for n in known}, 'actual-profile preflight membership mismatch')
    original.check(flags, len(preflight) == 12 and all(v.get('passed') for v in preflight), '12 actual-profile preflight passes required')
    references = json.loads(args.references.read_text())
    flags.extend('reference collection: '+json.dumps(error, sort_keys=True) for error in references.get('collection_errors', []))
    original.check(flags, not references.get('finalization_blocked'), 'reference collection blocks corrected audit')
    original.check(flags, set(references.get('references', {})) == set(names), 'reference report must retain all810 names')
    supplemental = json.loads((parent/'or35-reference-intervals.json').read_text())
    for name, rows in supplemental.items():
        if name in references['references']:
            references['references'][name].extend({**row, 'source': 'previously audited or35-reference-intervals.json'} for row in rows)
    parse = original.audit.load_parser(evaluation)
    runs, full, subgroups, pair_flags, regressions = evaluate_pair(plan, names, items, references, evaluation, pin, commit, parse)
    flags += pair_flags
    evidence.update(pin_commit=commit, frozen_native_source_hashes=native, preflight=preflight,
                    native_validation_sha256=original.digest(args.validation),
                    analysis_script_sha256=original.digest(Path(__file__)),
                    shared_analysis_script_sha256=original.digest(Path(original.__file__)),
                    evaluation_parser_sha256=original.digest(evaluation/'compare_runs.py'),
                    original_failure_regressions=regressions,
                    quarantine_policy='Original paired full810 evidence is quarantined, never a performance comparator or accepted reference endpoint.')
    refs = references['references']
    integrity = {'expected_runs': 2, 'completed_runs': len(runs), 'expected_logs': 1620,
        'retained_records': sum(len(v['records']) for v in runs.values()),
        'completed_logs': sum(r['complete'] for v in runs.values() for r in v['records'].values()),
        'preflight_passes': sum(bool(v.get('passed')) for v in preflight), 'paired_cases_checked': full['paired_names_checked'],
        'status_reference_all_pair_flags': len(flags), 'flags': flags, 'finalization_allowed': not flags,
        'reference_coverage': {'names_with_rows': sum(bool(refs.get(n)) for n in names),
          'missing_any': [n for n in names if not refs.get(n)],
          'missing_lower': [n for n in names if not any(finite(v.get('dual')) for v in refs.get(n, []))],
          'missing_upper': [n for n in names if not any(finite(v.get('primal')) for v in refs.get(n, []))]}}
    report = dict(runs=runs, pairs={'none__auto': full}, subgroups=subgroups, integrity=integrity, evidence=evidence,
                  references=references, coverage={name: original.coverage(run) for name, run in runs.items()})
    for name, value in [('analysis.json', report), ('integrity.json', integrity), ('flags.json', flags)]:
        original.write(args.output/name, value)
    lines = ['# Corrected full810 NONE/AUTO audit', '', f'Retained {integrity["retained_records"]}/1620 records; flags: {len(flags)}.',
             'Complete predefined cohort; all errors and regressions retained. No third-arm launch or publication.', '',
             '| Run | Instance | Status | Seconds | Primal | Dual | Gap % | Density rows | Flags |',
             '|---|---|---|---:|---:|---:|---:|---:|---|']
    for run_name, run in runs.items():
        for name, row in run['records'].items():
            values = [run_name, name, row.get('status'), row.get('time'), row.get('primal'), row.get('dual'),
                      row.get('gap_pct'), row.get('density_added'), '; '.join(row['flags'])]
            lines.append('| '+' | '.join(str(v).replace('|', '\\|') for v in values)+' |')
    (args.output/'per-instance-table.md').write_text('\n'.join(lines)+'\n')
    print(json.dumps(integrity))
    return 1 if flags else 0


if __name__ == '__main__':
    raise SystemExit(main())
