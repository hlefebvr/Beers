#!/usr/bin/env python3
"""Complete, failure-retaining audit of the frozen OR810 AUTO/NONE campaign.

Only run after timing has finished and all benchmark/build processes are idle.
Every planned record, parser failure and numerical/status flag is persisted
before returning failure. No case can be dropped to improve an aggregate.
"""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re
import statistics
import subprocess

import analyze_frozen_plan as frozen
import analyze_lungo_native as audit
from collect_or_references import finite

TAGS = {**frozen.TAGS, 'density': 'density-resource-price-bound',
        'critical': 'critical-price-bound', 'vector': 'vector-price-bound',
        'vector_policy': 'packing-cut-policy', 'vector_primal': 'vector-price-primal',
        'packing': 'packing-cuts', 'response': 'response-cuts',
        'density_row': 'density-resource-price-bound-row'}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def clean(value):
    """Keep nonfinite evidence JSON-safe without discarding its sign."""
    if isinstance(value, float) and not math.isfinite(value):
        return str(value)
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [clean(v) for v in value]
    return value


def write(path, value):
    path.write_text(json.dumps(clean(value), indent=2, allow_nan=False) + '\n')


def check(flags, condition, message):
    if not condition:
        flags.append(message)


def parse_case(directory, name, parser):
    """Contain failures to a single case, keeping raw evidence and defaults."""
    path = directory / (name + '.log')
    record = dict(path=str(path), status=None, time=None, primal=None, dual=None,
                  complete=False, gap_pct=None, exit_code=None, nodes=None,
                  flags=[], log_sha256=None, log_bytes=None)
    try:
        text = path.read_text(errors='replace')
        record.update(log_sha256=digest(path), log_bytes=path.stat().st_size)
    except Exception as error:
        record['flags'].append(f'log read failed: {type(error).__name__}: {error}')
        return record
    record.update(complete=bool(re.search(r'^wall time:\s*[\d.]+s\s*$', text, re.M)),
                  exit_code=audit.last_number(text, 'exit code:'),
                  nodes=audit.last_number(text, 'Nodes'), gap_pct=audit.last_number(text, 'Gap'))
    # Reuse final-main-report parser/reference checks, containing any exception.
    try:
        run = audit.read_run([directory], [name], parser, 1e-4)
        record.update(run['records'][name])
        record['flags'].extend(run['flags'])
    except Exception as error:
        record['flags'].append(f'parser failed: {type(error).__name__}: {error}')
    try:
        record.update(frozen.new_diagnostics(text))
        record['diagnostics'] = {key: frozen.diagnostic_rows(text, tag) for key, tag in TAGS.items()}
        record['density_added'] = sum(int(r.get('added', 0)) for r in record['diagnostics']['density'])
        record['cached_primal_events'] = len(record['diagnostics']['vector_primal'])
    except Exception as error:
        record['flags'].append(f'diagnostic parse failed: {type(error).__name__}: {error}')
    # These evidence lines include numerical warnings anywhere, even if final
    # status later recovers; review is required rather than suppressing them.
    record['numerical_evidence'] = [line for line in text.splitlines() if re.search(
        r'numerical (?:failure|error|trouble|difficult|issue|instabil)|\bNaN\b|'
        r'assertion .*failed|segmentation fault|terminate called|std::bad_alloc', line, re.I)]
    if record['numerical_evidence']:
        record['flags'].append('numerical/runtime evidence requires review')
    check(record['flags'], record['exit_code'] == (3 if record['status'] == 'Time limit reached' else 0),
          'unexpected runner exit code for final status')
    for key in ('primal', 'dual'):
        if record['status'] == 'Optimal':
            check(record['flags'], finite(record.get(key)), f'Optimal without finite {key}')
    check(record['flags'], finite(record.get('time')) and record['time'] >= 0, 'invalid/missing solver time')
    if finite(record.get('primal')) and finite(record.get('dual')):
        p, d = record['primal'], record['dual']
        check(record['flags'], p >= d - 1e-4 * max(1, abs(p), abs(d)), 'own primal beats own dual')
    return record


def compare(left, right, names):
    # Sanitize timing only in copied metric views. Raw records/statuses/bounds
    # stay intact, and audit.analyze still checks cross-bounds for every name.
    metric_flags = []
    def view(run, label):
        records = {}
        for n in names:
            record = run['records'][n]
            t = record.get('time')
            valid = finite(t) and t >= 0
            records[n] = {**record, 'time': t if valid else None}
            if not valid:
                metric_flags.append(f'{n}: {label} invalid/missing solver time {t!r}; omitted from timing metrics only')
        return {**run, 'records': records}
    result = audit.analyze(view(left, 'none'), view(right, 'auto'), names, 1e-4)
    result['pair_flags'].extend(metric_flags)
    common = result['common_solved']
    result['faster'] = sum(right['records'][n]['time'] < left['records'][n]['time'] for n in common)
    result['slower'] = sum(right['records'][n]['time'] > left['records'][n]['time'] for n in common)
    result['equal'] = len(common) - result['faster'] - result['slower']
    result['status_flips'] = {n: [left['records'][n]['status'], right['records'][n]['status']]
                              for n in names if left['records'][n]['status'] != right['records'][n]['status']}
    result['gap_pairs'] = {n: {'none': left['records'][n]['gap_pct'], 'auto': right['records'][n]['gap_pct']}
                           for n in names}
    result['gap_delta_statistics'] = stats([right['records'][n]['gap_pct'] - left['records'][n]['gap_pct']
        for n in names if finite(left['records'][n]['gap_pct']) and finite(right['records'][n]['gap_pct'])])
    for label, run in [('none', left), ('auto', right)]:
        result[label + '_all_case_time_statistics'] = stats([run['records'][n]['time'] for n in names])
        result[label + '_all_case_gap_statistics'] = stats([run['records'][n]['gap_pct'] for n in names])
        # All-case capped aggregates retain timeouts; missing times remain
        # explicit missing evidence, never silently assigned a favorable time.
        times = [run['records'][n]['time'] for n in names]
        result[label + '_all_case_capped_sgm'] = {
            str(shift): audit.shifted_geo([min(300, t) for t in times], shift)
            if all(finite(t) and t >= 0 for t in times) else None for shift in (1, 10)}
    for n in names:
        x, y = left['records'][n], right['records'][n]
        if (x['status'] == 'Infeasible' and finite(y['primal'])) or (y['status'] == 'Infeasible' and finite(x['primal'])):
            result['pair_flags'].append(f'{n}: infeasible against paired feasible incumbent')
        if {x['status'], y['status']} == {'Optimal', 'Infeasible'}:
            result['pair_flags'].append(f'{n}: Optimal/Infeasible flip')
        if x['status'] == y['status'] == 'Optimal' and finite(x['primal']) and finite(y['primal']):
            check(result['pair_flags'], abs(x['primal']-y['primal']) <= 1e-4 * max(1, abs(x['primal']), abs(y['primal'])),
                  f'{n}: optimal objective disagreement')
    result['paired_names_checked'] = len(names)
    return result


def stats(values):
    values = [v for v in values if finite(v)]
    return {'finite_count': len(values), 'min': min(values) if values else None,
            'max': max(values) if values else None,
            'mean': statistics.mean(values) if values else None,
            'median': statistics.median(values) if values else None}


def finite_number(value):
    try:
        return math.isfinite(float(value))
    except (ValueError, TypeError):
        return False


def coverage(run):
    result = {}
    for key in TAGS:
        rows = [(n, r.get('diagnostics', {}).get(key, [])) for n, r in run['records'].items()]
        result[key] = {'instances_with_events': sum(bool(v) for _, v in rows),
                       'event_count': sum(len(v) for _, v in rows),
                       'added': sum(int(e.get('added', 0)) for _, v in rows for e in v),
                       'matched_counts': dict(Counter(e.get('matched', 'not reported') for _, v in rows for e in v)),
                       'reasons': dict(Counter(e.get('reason', 'not reported') for _, v in rows for e in v)),
                       'numeric_field_totals': {field: sum(float(e[field]) for _, v in rows for e in v if field in e and finite_number(e[field]))
                           for field in sorted({f for _, v in rows for e in v for f in e if any(finite_number(x.get(f)) for x in v)})}}
    result['qualification'] = 'Quiet automatic nonmatches do not log refusal reasons; absent diagnostics are not evidence of detector acceptance.'
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ('campaign', 'solver-repo', 'output', 'references'):
        p.add_argument('--' + key, type=Path, required=True)
    a = p.parse_args()
    c, e = a.campaign, a.campaign / 'evaluation-worktree'
    a.output.mkdir(parents=True, exist_ok=True)
    flags, evidence = [], {}
    plan_path, freeze_path = c/'or810-auto-census-plan.json', c/'or810-auto-census-freeze.json'
    plan, freeze = json.loads(plan_path.read_text()), json.loads(freeze_path.read_text())
    inventory_path = c/'full-or-inventory.json'
    inventory = json.loads(inventory_path.read_text())
    items = inventory['records']
    names = sorted(r['stem'] for r in items)
    check(flags, len(names) == len(set(names)) == 810, 'inventory must retain exactly 810 unique cases')
    for key, path in [('plan_sha256', plan_path), ('inventory_sha256', inventory_path),
                      ('input_manifest_sha256', c/'or810-input-manifests.json'),
                      ('profile_review_sha256', c/'full-or-profiles-review.json')]:
        check(flags, digest(path) == freeze[key], f'frozen {key} mismatch')
    pin = Path(plan['pin'])
    commit = (pin/'highs-bilevel.git-commit').read_text().strip()
    evidence['pin_commit'] = commit
    for f, expected in json.loads((pin/'manifest.json').read_text()).items():
        try:
            check(flags, digest(pin/f) == expected, f'pin hash mismatch: {f}')
        except Exception as error:
            flags.append(f'pin verification failed {f}: {error}')
    # Current worktree may already contain phase-two research. Validate the
    # native source archive against the recorded pinned commit, never HEAD.
    source_hashes = json.loads((pin/'native-source-sha256.json').read_text())
    evidence['frozen_native_source_hashes'] = source_hashes
    for f, expected in source_hashes.items():
        try:
            raw = subprocess.check_output(['git', 'show', f'{commit}:{f}'], cwd=a.solver_repo)
            check(flags, hashlib.sha256(raw).hexdigest() == expected, f'pinned git source hash mismatch: {f}')
        except Exception as error:
            flags.append(f'pinned source verification failed {f}: {error}')
    for subset, mapping in json.loads((c/'or810-input-manifests.json').read_text()).items():
        for f, expected in mapping.items():
            try:
                check(flags, digest(c/('instances-'+subset)/f) == expected, f'input hash mismatch: {f}')
            except Exception as error:
                flags.append(f'input verification failed {f}: {error}')
    pf = json.loads((c/'or810-auto-census-preflight/summary.json').read_text())
    evidence['preflight'] = pf
    known = {'2AP05-1', 'weish10.dat-100', 'rndgraph-80_3-3-3_002', 'interdiction35-6', 'K5030W09.KNP', 'sorrell3_0_100'}
    check(flags, {(v.get('arm'), v.get('seed'), v.get('instance')) for v in pf} == {(arm, 0, n) for arm in ('none', 'auto') for n in known}, 'preflight actual profile/six-instance membership mismatch')
    check(flags, len(pf) == freeze['preflight_count'] == 12 and all(v.get('passed') for v in pf), '12 actual-profile preflight passes required')
    references = json.loads(a.references.read_text())
    refs = references['references']
    flags.extend('reference collection stage: ' + json.dumps(error, sort_keys=True)
                 for error in references.get('collection_errors', []))
    check(flags, not references.get('finalization_blocked'), 'reference collection stage blocks finalization')
    initial = json.loads((c/'or35-reference-intervals.json').read_text())
    for n, rows in initial.items():
        if n in refs:
            refs[n].extend({**r, 'source': 'previously audited or35-reference-intervals.json'} for r in rows)
    # One-sided endpoints remain usable; do not require both bounds to audit.
    audit.REFERENCES.clear()
    for n, rows in refs.items():
        lo = [r['dual'] for r in rows if r.get('status') in ('Optimal', 'Time limit reached') and finite(r.get('dual'))]
        hi = [r['primal'] for r in rows if r.get('status') in ('Optimal', 'Time limit reached') and finite(r.get('primal'))]
        if lo or hi:
            audit.REFERENCES[n] = (max(lo) if lo else -math.inf, min(hi) if hi else math.inf)
            if lo and hi:
                check(flags, max(lo) <= min(hi) + 1e-4*max(1, abs(max(lo)), abs(min(hi))), f'{n}: recorded reference intervals conflict')
    # audit.read_run's joint tolerance is inappropriate for one-sided
    # intervals. Apply explicit finite-endpoint guards to every record below.
    audit.REFERENCES.clear()
    evidence['evaluation_parser_sha256'] = digest(e/'compare_runs.py')
    evidence['analysis_script_sha256'] = digest(Path(__file__))
    parse = audit.load_parser(e)
    runs, by_arm = {}, {}
    for family, arm, subset, seed, jobs in plan['plan']:
        run_name = f'lp-{family}-{arm}-s{seed}-300'
        directory = e/'results'/run_name
        run = {'params': [{}], 'records': {}, 'flags': []}
        try:
            params = json.loads((directory/'params.json').read_text())
            run['params'] = [params]
            expected = {'solver': str(pin/'highs-bilevel'), 'git_commit': commit, 'time_limit': 300,
                        'jobs': jobs, 'solver_threads': 1,
                        'solver_args': ['-r', 'lp-lp', '-t', '300', '-j', '1', '--seed', str(seed)],
                        'env_knobs': {**plan['common'], **plan['variants'][arm]}}
            for key, value in expected.items():
                check(run['flags'], params.get(key) == value, f'parameter mismatch: {key}')
        except Exception as error:
            run['flags'].append(f'parameter read failed: {error}')
        actual = {f.stem for f in directory.glob('*.log')}
        check(run['flags'], actual == set(names), f'log membership mismatch missing={sorted(set(names)-actual)} extra={sorted(actual-set(names))}')
        for n in names:
            r = parse_case(directory, n, parse)
            rows = refs.get(n, [])
            lo = [v['dual'] for v in rows if v.get('status') in ('Optimal', 'Time limit reached') and finite(v.get('dual'))]
            hi = [v['primal'] for v in rows if v.get('status') in ('Optimal', 'Time limit reached') and finite(v.get('primal'))]
            r['reference_evidence'] = rows
            r['reference_lower'], r['reference_upper'] = max(lo) if lo else None, min(hi) if hi else None
            for endpoint, bound, sense in [('primal', r['reference_lower'], -1), ('dual', r['reference_upper'], 1)]:
                x = r.get(endpoint)
                if finite(x) and finite(bound):
                    check(r['flags'], sense*(x-bound) <= 1e-4*max(1, abs(x), abs(bound)), f'{endpoint} violates recorded reference endpoint')
            if hi:
                check(r['flags'], r['status'] != 'Infeasible', 'infeasible against recorded feasible incumbent')
            if arm == 'none':
                zero_keys = [k for k in r if k.endswith('_added')] + ['radial_queued', 'deferred_floor_attempts', 'private_registered', 'menu_registered', 'cached_primal_events']
                for key in zero_keys:
                    check(r['flags'], not r.get(key), f'NONE gate leakage: {key}={r.get(key)}')
                # No new family event is expected under explicit all-five-off.
                for key, events in r.get('diagnostics', {}).items():
                    check(r['flags'], not events, f'NONE unexpected producer/cached-primal diagnostic: {key}')
            run['records'][n] = r
            run['flags'].extend(f'{n}: {v}' for v in r['flags'])
        runs[run_name] = run
        by_arm[arm] = run
    full = compare(by_arm['none'], by_arm['auto'], names)
    groups = {}
    for item in items:
        n = item['stem']
        resource = item['raw_resource_count_estimate_aux_constraints_minus_vars']
        size = item['follower_items_from_aux_numvars']
        rho = re.search(r'x\d+-([\d.]+)_', n).group(1)
        for group in [f'resources={resource}', f'items={size}', f'rho={rho}',
                      f'resources={resource}/items={size}', f'resources={resource}/items={size}/rho={rho}']:
            groups.setdefault(group, []).append(n)
    subgroups = {k: compare(by_arm['none'], by_arm['auto'], sorted(v)) for k, v in groups.items()}
    all_flags = flags + [f'{name}: {v}' for name, run in runs.items() for v in run['flags']] + full['pair_flags']
    integrity = {'expected_runs': 2, 'completed_runs': len(runs), 'expected_logs': 1620,
                 'retained_records': sum(len(v['records']) for v in runs.values()),
                 'completed_logs': sum(r['complete'] for v in runs.values() for r in v['records'].values()),
                 'preflight_passes': sum(bool(v.get('passed')) for v in pf),
                 'paired_cases_checked': full['paired_names_checked'],
                 'status_reference_all_pair_flags': len(all_flags), 'flags': all_flags,
                 'finalization_allowed': not all_flags,
                 'reference_coverage': {'names_with_rows': sum(bool(refs.get(n)) for n in names),
                    'missing_any': [n for n in names if not refs.get(n)],
                    'missing_lower': [n for n in names if not any(finite(v.get('dual')) for v in refs.get(n, []))],
                    'missing_upper': [n for n in names if not any(finite(v.get('primal')) for v in refs.get(n, []))]}}
    report = dict(runs=runs, pairs={'none__auto': full}, subgroups=subgroups, integrity=integrity,
                  evidence=evidence, references=references, coverage={name: coverage(run) for name, run in runs.items()})
    write(a.output/'analysis.json', report)
    write(a.output/'integrity.json', integrity)
    write(a.output/'flags.json', all_flags)
    lines = ['# Complete OR810 AUTO / NONE audit', '',
             f"Retained {integrity['retained_records']}/1620 planned records; flags: {len(all_flags)}.",
             'All selected cases, failures and regressions remain in the JSON and table. Timing includes preparation.', '',
             '| Run | Instance | Status | Seconds | Primal | Dual | Gap % | Density rows | Flags |',
             '|---|---|---|---:|---:|---:|---:|---:|---|']
    for name, run in runs.items():
        for n, r in run['records'].items():
            vals = [name, n, r['status'], r['time'], r['primal'], r['dual'], r['gap_pct'], r.get('density_added'), '; '.join(r['flags'])]
            lines.append('| ' + ' | '.join(str(v).replace('|', '\\|') for v in vals) + ' |')
    (a.output/'per-instance-table.md').write_text('\n'.join(lines)+'\n')
    print(json.dumps(integrity))
    return 1 if all_flags else 0


if __name__ == '__main__':
    raise SystemExit(main())
