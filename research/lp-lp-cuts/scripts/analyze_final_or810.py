#!/usr/bin/env python3
"""Audit the corrected full810 NONE/AUTO/DENSITY-ONLY comparison.

Use only after third-stage completion and idle. The controller supplies a
fresh paired recheck, never substitutes the earlier reviewed audit, and retains
all2430 records. This module does no native execution or database mutation.
"""
import argparse
from datetime import datetime
import itertools
import json
from pathlib import Path
import re

import analyze_or810_plan as shared
from analyze_corrected_or810 import REGRESSIONS
from collect_or_references import finite, invalid_tagged
from run_or810_corrected_full import KNOWN, artifact_review, metadata

ARMS = ('none', 'auto', 'density_only')


def compare_named(left, right, left_arm, right_arm, names):
    result = shared.compare(left, right, names)
    # The reused two-arm helper calls its all-case fields none/auto. Use
    # explicit base/candidate roles so AUTO/DENSITY never inherit those names.
    for key in list(result):
        if key.startswith(('none_', 'auto_')):
            result[('base_' if key.startswith('none_') else 'candidate_')+key.split('_', 1)[1]] = result.pop(key)
    result['gap_pairs'] = {name: {left_arm: row['none'], right_arm: row['auto']}
                           for name, row in result['gap_pairs'].items()}
    result['roles'] = {'base': left_arm, 'candidate': right_arm}
    return result


def density_run(plan, names, references, evaluation, pin, commit, parse):
    run_name = 'lp-'+plan['family']+'-density_only-s0-300'
    directory = evaluation/'results'/run_name
    run = {'params': [{}], 'records': {}, 'flags': []}
    try:
        params = json.loads((directory/'params.json').read_text())
        run['params'] = [params]
        expected = {'solver': str(pin/'highs-bilevel'), 'git_commit': commit, 'time_limit': 300,
                    'jobs': 3, 'solver_threads': 1, 'instance_dir': plan['instances'],
                    'solver_args': ['-r', 'lp-lp', '-t', '300', '-j', '1', '--seed', '0'],
                    'env_knobs': {**plan['common'], **plan['variants']['density_only']}}
        for key, value in expected.items():
            shared.check(run['flags'], params.get(key) == value, 'parameter mismatch: '+key)
    except Exception as error:
        run['flags'].append('parameter read failed: '+str(error))
    actual = {p.stem for p in directory.glob('*.log')}
    shared.check(run['flags'], actual == set(names),
                 f'log membership mismatch missing={sorted(set(names)-actual)} extra={sorted(actual-set(names))}')
    for name in names:
        row = shared.parse_case(directory, name, parse)
        evidence = references.get(name, [])
        if any(invalid_tagged(r.get('tags')) for r in evidence):
            row['flags'].append('invalid-tagged reference leaked; retained in evidence, excluded from endpoints')
        usable = [r for r in evidence if not invalid_tagged(r.get('tags'))]
        lo = [r['dual'] for r in usable if r.get('status') in ('Optimal', 'Time limit reached') and finite(r.get('dual'))]
        hi = [r['primal'] for r in usable if r.get('status') in ('Optimal', 'Time limit reached') and finite(r.get('primal'))]
        row.update(reference_evidence=evidence, reference_lower=max(lo) if lo else None,
                   reference_upper=min(hi) if hi else None)
        for endpoint, bound, sense in [('primal', row['reference_lower'], -1), ('dual', row['reference_upper'], 1)]:
            value = row.get(endpoint)
            if finite(value) and finite(bound):
                shared.check(row['flags'], sense*(value-bound) <= 1e-4*max(1, abs(value), abs(bound)),
                             endpoint+' violates recorded reference endpoint')
        if hi:
            shared.check(row['flags'], row.get('status') != 'Infeasible', 'infeasible against recorded feasible incumbent')
        zero = [k for k in row if k.endswith('_added') and k != 'density_added'] + [
            'radial_queued', 'deferred_floor_attempts', 'private_registered', 'menu_registered', 'cached_primal_events']
        for key in zero:
            shared.check(row['flags'], not row.get(key), f'DENSITY-ONLY other-family leakage: {key}={row.get(key)}')
        for key, events in row.get('diagnostics', {}).items():
            if key not in ('density', 'density_row'):
                shared.check(row['flags'], not events, 'DENSITY-ONLY unexpected other-family/cached-primal diagnostic: '+key)
        if name in REGRESSIONS:
            shared.check(row['flags'], row.get('status') in ('Optimal', 'Time limit reached') and finite(row.get('primal')),
                         'original SD-delivery regression has no feasible incumbent; root review required')
        run['records'][name] = row
        run['flags'].extend(name+': '+flag for flag in row['flags'])
    return run_name, run


def final_report(plan, paired, names, items, evaluation, pin, commit, parse, extra_flags=(), preflight=()):
    runs = dict(paired['runs'])
    refs = paired['references']['references']  # Fresh paired audit includes the unchanged35 supplement.
    density_name, density = density_run(plan, names, refs, evaluation, pin, commit, parse)
    runs[density_name] = density
    by_arm = {arm: runs['lp-'+plan['family']+'-'+arm+'-s0-300'] for arm in ARMS}
    pairs = {left+'__'+right: compare_named(by_arm[left], by_arm[right], left, right, names)
             for left, right in itertools.combinations(ARMS, 2)}
    groups = {}
    for item in items:
        name, resource, size = item['stem'], item['raw_resource_count_estimate_aux_constraints_minus_vars'], item['follower_items_from_aux_numvars']
        match = re.search(r'x\d+-([\d.]+)_', name)
        rho = match.group(1) if match else 'unavailable'
        for key in [f'resources={resource}', f'items={size}', f'rho={rho}', f'resources={resource}/items={size}',
                    f'resources={resource}/items={size}/rho={rho}']:
            groups.setdefault(key, []).append(name)
    subgroups = {key: {left+'__'+right: compare_named(by_arm[left], by_arm[right], left, right, sorted(values))
                      for left, right in itertools.combinations(ARMS, 2)} for key, values in groups.items()}
    flags = list(extra_flags) + list(paired['integrity']['flags']) + [density_name+': '+f for f in density['flags']]
    flags += [key+': '+flag for key, pair in pairs.items() for flag in pair['pair_flags']]
    missing = [{'instance': n, 'density_added': density['records'][n].get('density_added', 0),
                'diagnostics': density['records'][n].get('diagnostics', {}).get('density', []),
                'status': density['records'][n].get('status'), 'resource_count': item['raw_resource_count_estimate_aux_constraints_minus_vars'],
                'items': item['follower_items_from_aux_numvars']}
               for item in items for n in [item['stem']]
               if not (finite(density['records'][n].get('density_added')) and density['records'][n]['density_added'] > 0)]
    integrity = {'expected_runs': 3, 'completed_runs': len(runs), 'expected_logs': 2430,
        'retained_records': sum(len(v['records']) for v in runs.values()),
        'completed_logs': sum(r['complete'] for v in runs.values() for r in v['records'].values()),
        'expected_pairs': 3, 'completed_pairs': len(pairs), 'unique_cases_checked': len(names),
        'pair_case_checks': sum(v['paired_names_checked'] for v in pairs.values()),
        'preflight_passes': sum(bool(row.get('passed')) for row in preflight),
        'status_reference_all_pair_flags': len(flags), 'flags': flags, 'finalization_allowed': not flags,
        'reference_coverage': paired['integrity'].get('reference_coverage')}
    replacement = {'density_delivered_cases': len(names)-len(missing), 'density_no_delivery_cases': missing,
        'universal_replacement_rejected_by_coverage': bool(missing),
        'density_vs_auto_gained_solves': pairs['auto__density_only']['gained_solves'],
        'density_vs_auto_lost_solves': pairs['auto__density_only']['lost_solves'],
        'qualification': 'No-delivery/refusal cases remain in all comparisons and reject universal replacement. Single-seed performance is descriptive; investigate/confirm regressions. No method deletion is authorized by this analyzer.'}
    regressions = {name: {arm: {k: by_arm[arm]['records'][name].get(k) for k in ('status', 'primal', 'dual', 'complete', 'flags')}
                  for arm in ARMS} for name in REGRESSIONS if name in names}
    return {'runs': runs, 'pairs': pairs, 'subgroups': subgroups, 'integrity': integrity,
            'references': paired['references'], 'coverage': {n: shared.coverage(r) for n, r in runs.items()},
            'replacement_evidence': replacement, 'evidence': {'preflight': list(preflight),
            'original_failure_regressions': regressions, 'fresh_paired_evidence': paired.get('evidence', {})}}


def persist(output, report):
    for name, value in [('analysis.json', report), ('integrity.json', report['integrity']),
                        ('flags.json', report['integrity']['flags']), ('replacement-evidence.json', report['replacement_evidence'])]:
        shared.write(output/name, value)
    lines = ['# Corrected full810 three-arm audit', '',
             f'Retained {report["integrity"]["retained_records"]}/2430 records; flags: {len(report["integrity"]["flags"])}.',
             'Every case/refusal/regression retained; all pair roles explicit; no automatic deletion/publication.', '',
             '| Run | Instance | Status | Seconds | Primal | Dual | Gap % | Density rows | Flags |',
             '|---|---|---|---:|---:|---:|---:|---:|---|']
    for run_name, run in report['runs'].items():
        for name, row in run['records'].items():
            values = [run_name, name, row.get('status'), row.get('time'), row.get('primal'), row.get('dual'),
                      row.get('gap_pct'), row.get('density_added'), '; '.join(row.get('flags', []))]
            lines.append('| '+' | '.join(str(v).replace('|', '\\|') for v in values)+' |')
    (output/'per-instance-table.md').write_text('\n'.join(lines)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('campaign', 'paired-analysis', 'output'):
        parser.add_argument('--'+key, type=Path, required=True)
    parser.add_argument('--metadata', type=Path, default=Path(__file__).resolve().parents[1]/'results/or810_corrected_full')
    args = parser.parse_args()
    from finish_final_or810 import wait_ready
    c = args.campaign.resolve()
    wait_ready(c, once=True)
    plan, _ = metadata(args.metadata)
    execution = json.loads((c/'execution-freeze.json').read_text())
    paired = json.loads(args.paired_analysis.read_text())
    flags = []
    shared.check(flags, Path(plan['campaign']).resolve() == c, 'final campaign directory mismatch')
    shared.check(flags, paired['integrity'].get('retained_records') == 1620 and paired['integrity'].get('paired_cases_checked') == 810,
                 'fresh paired recheck must retain all1620 records/810pairs')
    inventory = json.loads(Path(plan['inventory']).read_text())
    names = sorted(item['stem'] for item in inventory['records'])
    shared.check(flags, len(names) == len(set(names)) == 810, 'full810 membership required')
    review = artifact_review(c/'paired-root-review.json', c)
    shared.check(flags, review.get('audit_clear') is True and review.get('proceed_density_only') is True
                 and review.get('paired_freeze_sha256') == shared.digest(c/'execution-freeze.json')
                 and review.get('paired_runs') == [execution['run_names'][a] for a in ('none', 'auto')], 'paired root review mismatch')
    shared.check(flags, {'paired-audit/'+name for name in ('analysis.json', 'integrity.json', 'flags.json',
                 'postprocess-complete.json', 'archive-manifest.json')} <= set(review['artifacts_sha256']),
                 'paired root review lacks authoritative complete audit/archive hashes')
    reviewed_flags = json.loads((c/'paired-audit/flags.json').read_text())
    reviewed_post = json.loads((c/'paired-audit/postprocess-complete.json').read_text())
    shared.check(flags, reviewed_flags == [] and reviewed_post.get('audit_clear') is True
                 and reviewed_post.get('archive', {}).get('complete_1620_log_archive') is True
                 and not (c/'paired-REVIEW-REQUIRED.txt').exists(), 'paired reviewed audit was not clear/complete')
    preflight = json.loads((c/'paired-preflight/summary.json').read_text())+json.loads((c/'density-preflight/summary.json').read_text())
    shared.check(flags, len(preflight) == 18 and {(r.get('arm'), r.get('seed'), r.get('instance')) for r in preflight}
                 == {(arm, 0, name) for arm in ARMS for name in KNOWN}, '18 actual-profile preflight membership required')
    shared.check(flags, all(r.get('passed') and r.get('exit') == 0 and finite(r.get('actual'))
                 and abs(r['actual']-KNOWN.get(r.get('instance'), float('inf'))) <= 1e-6*max(1, abs(KNOWN.get(r.get('instance'), 0)))
                 for r in preflight), 'all18 known-objective preflights must pass')
    # Recheck record/parameter identities even if invoked independently of the controller.
    for run_name, run in paired['runs'].items():
        shared.check(flags, set(run['records']) == set(names), run_name+': paired membership mismatch')
        for name, row in run['records'].items():
            try:
                shared.check(flags, shared.digest(Path(row['path'])) == row.get('log_sha256'), run_name+': paired log changed: '+name)
            except Exception as error:
                flags.append(run_name+': paired log verification failed '+name+': '+str(error))
        try:
            actual = json.loads((Path(plan['evaluation'])/'results'/run_name/'params.json').read_text())
            shared.check(flags, actual == run['params'][0], run_name+': paired parameters changed')
        except Exception as error:
            flags.append(run_name+': parameter identity failed: '+str(error))
    density_params = json.loads((Path(plan['evaluation'])/'results'/execution['run_names']['density_only']/'params.json').read_text())
    try:
        reviewed, launched = [datetime.fromisoformat(v.replace('Z', '+00:00')) for v in (review['reviewed_utc'], density_params['date'])]
        shared.check(flags, reviewed.tzinfo is not None and launched.tzinfo is not None and reviewed <= launched,
                     'density launch must follow timestamped paired root review')
    except (KeyError, TypeError, ValueError) as error:
        flags.append('density/root-review launch chronology unavailable: '+str(error))
    parse = shared.audit.load_parser(Path(plan['evaluation']))
    report = final_report(plan, paired, names, inventory['records'], Path(plan['evaluation']),
                          Path(execution['pin']), execution['source_commit'], parse, flags, preflight)
    report['evidence'].update(fresh_paired_analysis_sha256=shared.digest(args.paired_analysis),
                             paired_root_review_sha256=shared.digest(c/'paired-root-review.json'),
                             final_analysis_script_sha256=shared.digest(Path(__file__)))
    args.output.mkdir(parents=True, exist_ok=True)
    persist(args.output, report)
    print(json.dumps(report['integrity']))
    return 1 if report['integrity']['flags'] else 0


if __name__ == '__main__':
    raise SystemExit(main())
