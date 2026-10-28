#!/usr/bin/env python3
"""Read-only independent raw-log audit of the 42 preregistered slack-clause CGLP holdout outcomes.

Reads frozen plans, params, raw logs, saved preflights and immutable pin/input
hashes. Writes only task-local research evidence. Uses the final main solver
report's Timing (including preparation), never runner wall time. The diagnostic
term-count audit is not an independent replay of the numerical Farkas payload.
"""
import argparse
from collections import Counter
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import subprocess
import analyze_lungo_native as native

ARMS = ('control', 'one-row')
PHASES = ('high7-slack-clause-cglp-holdout',)
COMPARISONS = (('control', 'one-row'),)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def last(text, label, cast=float):
    values = re.findall(r'^\s*' + re.escape(label) + r'\s+(.+?)\s*$', text, re.M)
    assert values, label
    return cast(values[-1])


def diagnostic(line):
    return dict(re.findall(r'\b(\w+)=([^\s]+)', line.partition(' reason=')[0]))


def sgm(values, shift):
    return math.expm1(sum(math.log1p(max(0., v) / shift) for v in values) / len(values)) * shift if values else None


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--campaign', type=Path, default=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023'))
    ap.add_argument('--research', type=Path, default=Path(__file__).resolve().parents[1])
    args = ap.parse_args()
    c, research = args.campaign, args.research
    evaluation = c / 'evaluation-worktree'
    out = research / 'results/slack_clause_cglp_holdout_audit'
    out.mkdir(exist_ok=True)
    references = dict(native.REFERENCES)
    for name, rows in json.loads((c / 'or35-reference-intervals.json').read_text()).items():
        rows = [r for r in rows if r.get('status') in {'Optimal', 'Time limit reached'}]
        lo = [r['dual'] for r in rows if r.get('dual') is not None and math.isfinite(r['dual'])]
        hi = [r['primal'] for r in rows if r.get('primal') is not None and math.isfinite(r['primal'])]
        if lo and hi:
            references[name] = (max(lo), min(hi))
    manifests = json.loads((c / 'high7-menu-input-manifests.json').read_text())['high7']
    for name, digest in manifests.items():
        assert sha(c / 'instances-high7' / name) == digest, name
    names = sorted(p.stem for p in (c / 'instances-high7').glob('*.aux'))
    assert len(names) == 7 and len(manifests) == 14
    records, checks, flags, pins = [], {}, [], set()
    preflight_records = []
    for phase in PHASES:
        plan_path = c / (phase + '-plan.json')
        plan = json.loads(plan_path.read_text())
        saved_plan = research / 'results/high7_slack_clause_cglp_holdout' / plan_path.name
        assert saved_plan.read_bytes() == plan_path.read_bytes()
        assert [(arm, seed) for _, arm, _, seed, _ in plan['plan']] == [
            ('control', 3), ('one-row', 3), ('one-row', 4), ('control', 4),
            ('control', 5), ('one-row', 5)]
        assert plan['variants'] == {'control': {}, 'one-row': {
            'HBS_SLACK_CLAUSE_CGLP_CUTS': '1', 'HBS_SLACK_CLAUSE_CGLP_MAXROWS': '1'}}
        pin = Path(plan['pin'])
        assert (pin / 'highs-bilevel.git-commit').read_text().strip().startswith('7dde0945a')
        assert (pin / 'libhighs.so.1').resolve() == (pin / 'libhighs.so.1.15.1').resolve()
        assert str(pin / 'libhighs.so.1') in (pin / 'ldd.txt').read_text()
        assert 'LD_LIBRARY_PATH=' + str(pin) in (pin / 'highs-bilevel').read_text()
        pins.add(str(pin))
        for name, digest in json.loads((pin / 'manifest.json').read_text()).items():
            assert sha(pin / name) == digest, (pin, name)
        source_hashes = json.loads((pin / 'native-source-sha256.json').read_text())
        commit = (pin / 'highs-bilevel.git-commit').read_text().strip()
        for relative, digest in source_hashes.items():
            content = subprocess.check_output(['git', '-C', str(research.parents[1]), 'show', commit + ':' + relative])
            assert hashlib.sha256(content).hexdigest() == digest, relative
        pf = json.loads((c / (phase + '-preflight/summary.json')).read_text())
        assert len(pf) == 6 * len(plan['plan']) and all(r['passed'] and r['exit'] == 0 for r in pf)
        # Reparse every saved preflight, rather than trusting its summary flag.
        known = {'2AP05-1': -38.8571428571, 'weish10.dat-100': 2079.5,
                 'rndgraph-80_3-3-3_002': 5.28571428571, 'interdiction35-6': 259.95505618,
                 'K5030W09.KNP': 2148.81651376, 'sorrell3_0_100': -256.}
        expected_pf = {(arm, seed, name) for _, arm, _, seed, _ in plan['plan'] for name in known}
        assert {(r['arm'], r['seed'], r['instance']) for r in pf} == expected_pf
        assert len(expected_pf) == len(pf) == 36
        for r in pf:
            pp = c / (phase + '-preflight') / f"{r['arm']}-s{r['seed']}-{r['instance']}.txt"
            pt = pp.read_text()
            actual = last(pt, 'Primal bound')
            assert last(pt, 'Status', str) == 'Optimal'
            assert abs(actual - known[r['instance']]) <= 1e-6 * max(1., abs(known[r['instance']]))
            assert actual == r['actual']
            assert re.findall(r'^  Relaxation\s+(\S+)', pt, re.M)[0] == 'lp-lp'
            assert last(pt, 'Threads', int) == 1 and last(pt, 'Random seed', int) == r['seed']
            assert last(pt, 'Time limit', str) == '300 s'
            expected_knobs = {**plan['common'], **plan['variants'][r['arm']]}
            assert set(last(pt, 'Env knobs', str).split(', ')) == set(expected_knobs)
            # Quiet preflight logs print knob names, not values. Frozen runner +
            # plan bind values; timing logs independently print the full values.
            preflight_records.append(dict(**r, path=str(pp), sha256=sha(pp),
                expected=known[r['instance']], logged_status='Optimal'))
        checks[phase] = {'preflights': len(pf), 'plan_sha256': sha(plan_path),
            'pin_manifest_sha256': sha(pin / 'manifest.json'),
            'input_manifest_sha256': sha(c / 'high7-menu-input-manifests.json'),
            'reference_intervals_sha256': sha(c / 'or35-reference-intervals.json'),
            'runner_sha256': sha(c / 'run-frozen-campaign.py'),
            'verified_pinned_source_files': len(source_hashes), 'runs': []}
        for family, arm, subset, seed, jobs in plan['plan']:
            assert arm in ARMS and seed in (3, 4, 5) and subset == 'high7'
            run = f'lp-{family}-{arm}-s{seed}-300'
            directory = evaluation / 'results' / run
            params = json.loads((directory / 'params.json').read_text())
            knobs = {**plan['common'], **plan['variants'][arm]}
            assert params['env_knobs'] == knobs
            assert params['solver'] == str(pin / 'highs-bilevel')
            assert params['git_commit'] == (pin / 'highs-bilevel.git-commit').read_text().strip()
            assert params['time_limit'] == 300 and params['jobs'] == jobs == 3 and params['solver_threads'] == 1
            assert params['solver_args'] == ['-r', 'lp-lp', '-t', '300', '-j', '1', '--seed', str(seed)]
            assert {p.stem for p in directory.glob('*.log')} == set(names)
            checks[phase]['runs'].append({'run': run, 'date': params['date'], 'params_sha256': sha(directory / 'params.json')})
            for name in names:
                path = directory / (name + '.log')
                text = path.read_text()
                assert 'wall time:' in text and json.loads(last(text, 'env knobs:', str)) == knobs
                status = last(text, 'Status', str)
                assert status in {'Optimal', 'Time limit reached'}, (run, name, status)
                exit_code = last(text, 'exit code:', int)
                assert exit_code == (0 if status == 'Optimal' else 3), (run, name)
                seconds = float(re.findall(r'^  Timing\s+([0-9.]+)s total\s*$', text, re.M)[-1])
                primal, dual = last(text, 'Primal bound'), last(text, 'Dual bound')
                assert math.isfinite(primal) and math.isfinite(dual)
                assert dual <= primal + 1e-4 * max(1., abs(primal), abs(dual))
                if status == 'Optimal':
                    assert primal - dual <= 1.0001e-4 * max(1., abs(primal))
                for tag in ('resource-core-price-floor', 'conic-exchange-cuts', 'radial-profit-cuts'):
                    assert not re.search(r'^\[' + tag + r'\]', text, re.M)
                lo, hi = references[name]
                tolerance = 1e-4 * max(1., abs(primal), abs(lo), abs(hi))
                if primal < lo - tolerance or dual > hi + tolerance:
                    flags.append([run, name, 'stored_reference_violation'])
                if status == 'Optimal' and primal > hi + tolerance:
                    flags.append([run, name, 'optimal_above_reference_incumbent'])
                lines = re.findall(r'^\[slack-clause-cglp-cuts\].*$', text, re.M)
                source_lines = re.findall(r'^\[slack-clause-cglp-source\].*$', text, re.M)
                assert len(lines) == (0 if arm == 'control' else 1)
                z = diagnostic(lines[0]) if lines else {}
                sources = [diagnostic(line) for line in source_lines]
                successful = [s for s in sources if s['appended'] == '1']
                if z:
                    limit = 1 if arm == 'one-row' else 3
                    assert z['matched'] == '1' and int(z['row_limit']) == limit
                    assert len(successful) == int(z['added']) <= limit
                    assert z['certified_terms'] == z['expected_terms']
                    assert int(z['certified_terms']) == sum(int(s['terms']) for s in successful)
                    assert int(z['cglp_calls']) <= 3 and int(z['direct_iterations']) <= 200000
                    assert int(z['captures']) <= int(z['probes']) <= 4
                    assert float(z['seconds']) <= 10.1
                    assert all(z[f] == '0' for f in ('unit_added', 'slack_added', 'rank_added', 'radial_added'))
                    for s in successful:
                        assert s['valid'] == '1' and s['terms'] == s['expected_terms']
                        assert int(s['terms']) == len(s['donors'].split(',')) + 2
                        assert len(s['donors'].split(',')) == len(s['weights'].split(','))
                        assert all(math.isfinite(float(w)) and float(w) >= 0 for w in s['weights'].split(','))
                        assert float(s['actual_violation']) > 0 and float(s['math_violation']) > 0
                else:
                    assert not sources
                root_relax = float(re.findall(r'^  Relaxation\s+([-+0-9.eE]+) \(', text, re.M)[-1])
                root_sep_matches = re.findall(r'^  Separation\s+.*?objective ([-+0-9.eE]+) \(', text, re.M)
                # Main B&B's first progress bound has more printed digits than the root heading.
                progress = re.findall(r'^\s*(?:[A-Z*]\s+)?\d+s\s+[\d,]+\s+[\d,]+\s+(\S+)\s+(\S+)\s+(\S+)\s+([0-9.]+)%', text, re.M)
                assert progress, (run, name, 'main B&B progress')
                record = dict(run=run, seed=seed, arm=arm, instance=name, status=status,
                    seconds=seconds, preparation=last(text, 'Preparation', lambda v: float(v.rstrip('s'))),
                    nodes=last(text, 'Nodes', int), primal=primal, dual=dual,
                    gap_pct=float(last(text, 'Gap', str).split('%')[0]), exit_code=exit_code,
                    root_relaxation_printed=root_relax,
                    root_after_separation_printed=float(root_sep_matches[-1]) if root_sep_matches else None,
                    main_bb_initial_bound=float(progress[0][1]),
                    main_total_reported_cuts=last(text, 'Cuts', int),
                    path=str(path), sha256=sha(path), cglp=z, sources=sources,
                    summary_line=lines[0] if lines else '', source_lines=source_lines)
                records.append(record)
    assert len(records) == 42 and len(pins) == 1
    by = {(r['seed'], r['instance'], r['arm']): r for r in records}
    keys = sorted({(r['seed'], r['instance']) for r in records})
    assert len(by) == 42 and len(keys) == 21
    for seed, name in keys:
        for aa, bb in itertools.permutations(ARMS, 2):
            p, q = by[seed, name, aa], by[seed, name, bb]
            if p['primal'] < q['dual'] - 1e-4 * max(1., abs(p['primal']), abs(q['dual'])):
                flags.append([seed, name, aa, bb, 'primal_beats_paired_dual'])

    def compare(base, candidate, selected):
        common = [key for key in selected if by[key + (base,)]['status'] == by[key + (candidate,)]['status'] == 'Optimal']
        def values(arm, kk):
            return [by[key + (arm,)]['seconds'] for key in kk]
        ratios, capped, geomeans = {}, {}, {}
        for shift in (1, 10):
            b, v = sgm(values(base, common), shift), sgm(values(candidate, common), shift)
            geomeans[str(shift)] = {base: b, candidate: v}
            ratios[str(shift)] = v / b if b and v is not None else None
            capped[str(shift)] = sgm([min(300., x) for x in values(candidate, selected)], shift) / sgm([min(300., x) for x in values(base, selected)], shift)
        return dict(base=base, candidate=candidate, pairs=len(selected), common=len(common),
            base_solves=sum(by[key + (base,)]['status'] == 'Optimal' for key in selected),
            candidate_solves=sum(by[key + (candidate,)]['status'] == 'Optimal' for key in selected),
            gained=[list(key) for key in selected if by[key + (base,)]['status'] != 'Optimal' and by[key + (candidate,)]['status'] == 'Optimal'],
            lost=[list(key) for key in selected if by[key + (base,)]['status'] == 'Optimal' and by[key + (candidate,)]['status'] != 'Optimal'],
            faster=sum(by[key + (candidate,)]['seconds'] < by[key + (base,)]['seconds'] for key in common),
            slower=sum(by[key + (candidate,)]['seconds'] > by[key + (base,)]['seconds'] for key in common),
            ratios=ratios, common_shifted_geomeans=geomeans, capped_ratios=capped,
            common_pair_ratios=[dict(seed=k[0], instance=k[1], ratio=by[k + (candidate,)]['seconds'] / by[k + (base,)]['seconds']) for k in common])

    comparisons = {f'{b}__{v}': compare(b, v, keys) for b, v in COMPARISONS}
    per_seed = {str(seed): {f'{b}__{v}': compare(b, v, [k for k in keys if k[0] == seed]) for b, v in COMPARISONS} for seed in (3, 4, 5)}
    per_instance = {name: {f'{b}__{v}': compare(b, v, [k for k in keys if k[1] == name]) for b, v in COMPARISONS} for name in names}
    mechanism = {}
    for arm in ARMS:
        rows = [r for r in records if r['arm'] == arm]
        zs = [r['cglp'] for r in rows if r['cglp']]
        captured = [z for z in zs if int(z['added']) and z['final_capture'] == '1']
        totals = {f: sum(int(z[f]) for z in zs) for f in ('added', 'certified_terms', 'expected_terms', 'cglp_calls', 'cglp_solves', 'probes', 'captures', 'direct_iterations', 'native_iterations')}
        totals.update(cases=len(rows), inactive=sum(int(z['added']) == 0 for z in zs),
            final_capture_cases=len(captured),
            flat_final_captures=sum(abs(float(z['last_probe_objective']) - float(z['first_probe_objective'])) <= 1e-9 * max(1., abs(float(z['first_probe_objective']))) for z in captured),
            preparation_sum=sum(r['preparation'] for r in rows), preparation_max=max(r['preparation'] for r in rows),
            module_seconds_sum=sum(float(z['seconds']) for z in zs),
            module_seconds_max=max((float(z['seconds']) for z in zs), default=0),
            native_seconds_sum=sum(float(z['native_seconds']) for z in zs),
            rows_histogram=dict(Counter(int(z['added']) for z in zs)))
        mechanism[arm] = totals
    roots, source_prefixes = [], []
    for seed, name in keys:
        r = {'seed': seed, 'instance': name}
        for arm in ARMS:
            row = by[seed, name, arm]
            r[arm] = {field: row[field] for field in ('root_relaxation_printed', 'root_after_separation_printed', 'main_bb_initial_bound')}
        r['changed_fields'] = [f for f in r['control'] if r['control'][f] != r['one-row'][f]]
        roots.append(r)
        one = by[seed, name, 'one-row']
        successful = [s for s in one['sources'] if s['appended'] == '1']
        assert len(successful) <= 1
        source_prefixes.append(dict(seed=seed, instance=name, actual_rows=len(successful),
            source_attempts=len(one['sources']), first_delivered_source=successful[0] if successful else None,
            reason=one['summary_line'].partition(' reason=')[2],
            auxiliary_first_objective=one['cglp']['first_probe_objective'],
            auxiliary_last_objective=one['cglp']['last_probe_objective']))
    output = dict(scope='42 complete holdout outcomes, 21 paired case/seeds, 2 arms, seeds 3/4/5 only; all 7 cases retained',
        pin=next(iter(pins)), pin_commit=(Path(next(iter(pins))) / 'highs-bilevel.git-commit').read_text().strip(),
        preflights=len(preflight_records), preflight_records=preflight_records,
        configuration_checks=checks, input_files=len(manifests),
        references={name: references[name] for name in names}, flags=flags,
        comparisons=comparisons, per_seed=per_seed, per_instance=per_instance, mechanism=mechanism,
        source_prefixes=source_prefixes, main_root_pairing=roots, records=records,
        limitations=['Descriptive three-seed holdout, not formal statistical significance; exploratory seeds 0/1/2 are excluded from all holdout statistics.',
            'Quiet-log certificate/term coverage audit; no independent numerical replay of all real-model Farkas multipliers.',
            'Preflight raw logs print knob names only; values are bound by frozen plan/runner and independently checked in timing-log footers.',
            'Main root headings have limited printed precision; auxiliary native captures are not main root bounds.',
            'Whole preparation/capture/discovery/row package compared; no probe-only/no-row arm isolates installed-row effects.'])
    (out / 'independent-holdout-audit.json').write_text(json.dumps(output, indent=2) + '\n')
    (out / 'first-delivered-source-prefixes.json').write_text(json.dumps(source_prefixes, indent=2) + '\n')
    (out / 'main-root-pairing.json').write_text(json.dumps(roots, indent=2) + '\n')
    columns = ['seed', 'instance', 'arm', 'status', 'seconds', 'preparation', 'nodes', 'primal', 'dual', 'gap_pct', 'root_relaxation_printed', 'root_after_separation_printed', 'main_bb_initial_bound', 'main_total_reported_cuts']
    fields = ['added', 'row_limit', 'cglp_calls', 'certified_terms', 'expected_terms', 'selectors', 'clauses', 'probes', 'captures', 'final_capture', 'first_probe_objective', 'last_probe_objective', 'direct_iterations', 'native_iterations', 'native_seconds', 'seconds']
    lines = ['\t'.join(columns + ['cglp_' + f for f in fields])]
    for row in sorted(records, key=lambda r: (r['seed'], r['instance'], ARMS.index(r['arm']))):
        lines.append('\t'.join(str(row[f]) for f in columns) + '\t' + '\t'.join(row['cglp'].get(f, 'NA') for f in fields))
    (out / 'all-holdout-cases.tsv').write_text('\n'.join(lines) + '\n')
    write_report(research, output, by, keys, names)
    print(json.dumps({key: output[key] for key in ('scope', 'preflights', 'flags', 'comparisons', 'per_seed', 'per_instance', 'mechanism')}, indent=2))
    assert not flags, flags


def write_report(research, output, by, keys, names):
    def fmt(x):
        return 'n/a' if x is None else f'{x:.6f}'
    def ratio(v):
        return f"{fmt(v['ratios']['1'])} / {fmt(v['ratios']['10'])}"
    pooled = output['comparisons']['control__one-row']
    report = ['# Slack-clause CGLP: preregistered holdout', '',
        'The holdout does not retain the exploratory gains on OR `_5` or `pb6.dat-50`. Both are slower in aggregate on new seeds 3/4/5. The full seven-case cohort is about 2% faster on common solves, with large seed variation and no solve gain. This supports keeping the module experimental and off by default; it does not establish an automatic trigger or a reliable general speedup.', '',
        'All **42 completed logs, 21 paired case-seeds and 36 saved actual-configuration preflights** are retained. All use immutable executable/library pin `lp-slack-clause-cglp-7dde0945a`, 300s including preparation, jobs 3 and one solver thread. Arm order is control/one-row at seed3, one-row/control at seed4, control/one-row at seed5. All seven cases and both OR `_7` timeout pairs remain in the denominator. The frozen plan predates holdout outcomes and names OR `_5`/pb6 gains, OR `_7` lost-solve risk and OR `_9` regressions as hypotheses. No source or trigger tuning took place for this holdout.', '',
        'Exploratory seeds 0/1/2 are described in the [earlier report](SLACK_CLAUSE_CGLP_TIMING_REPORT.md). They are not pooled into any holdout number below.', '',
        '## Full-cohort and per-seed timing', '',
        'Ratios below one favor one-row. Shifted geometric means use final main solver `Timing` on the common solved set, including discovery, native captures, CGLPs, certification and installation. Capped ratios include every pair with runtime capped at 300s; they are descriptive summaries affected by deadlines.', '',
        '| Scope | One / off solves | Common / all pairs | Faster / slower | Shift1 / shift10 | Capped1 / capped10 | Gained / lost |',
        '|---|---:|---:|---:|---:|---:|---:|']
    for label, v in [('Holdout pooled', pooled)] + [(f'Seed {s}', output['per_seed'][str(s)]['control__one-row']) for s in (3, 4, 5)]:
        report.append(f"| {label} | {v['candidate_solves']} / {v['base_solves']} | {v['common']} / {v['pairs']} | {v['faster']} / {v['slower']} | {ratio(v)} | {fmt(v['capped_ratios']['1'])} / {fmt(v['capped_ratios']['10'])} | {len(v['gained'])} / {len(v['lost'])} |")
    report += ['', 'Seed4 supplies the large pooled improvement; the one-row profile is about 15% slower at seed3, 19% faster at seed4, and 2% faster at seed5. Matching seeds and alternating arm order do not remove trajectory or run-level variation. Three paired seeds do not establish statistical significance.', '',
        '## Preregistered hypotheses and every instance', '',
        '| Instance | One / off shift1 / shift10 | Common / all seeds | Faster / slower | Gained / lost |',
        '|---|---:|---:|---:|---:|']
    for name in names:
        v = output['per_instance'][name]['control__one-row']
        report.append(f"| {name} | {ratio(v)} | {v['common']} / {v['pairs']} | {v['faster']} / {v['slower']} | {len(v['gained'])} / {len(v['lost'])} |")
    report += ['',
        'OR `_5` fails the gain hypothesis: one-row is slower in seeds3/5 and faster only in seed4; pooled shift1/10 ratios are 1.089668/1.090270. The exploratory all-seed improvement therefore does not reproduce. Pb6 also fails: the seed4 improvement is only 0.11s, seed3 is 0.12s slower and seed5 is 4.48s slower; pooled ratios are 1.050295/1.050146. No three-for-three holdout gain survives for either named favorable instance.', '',
        'OR `_7` has no gained or lost solve: both arms solve seed3 close to the deadline (297.64/299.86s off/one), and both time out at seeds4/5. The exploratory lost-solve risk does not recur as an arm-specific loss, but the difficult deadline behavior persists. OR `_9` does not retain its exploratory regression: it improves at seeds3/4 and regresses at seed5, with pooled ratios 0.904508/0.904198. These outcomes are retained even though they reverse the exploratory directions.', '',
        '| Seed | Instance | Off s | One-row s | Off nodes | One nodes |',
        '|---:|---|---:|---:|---:|---:|']
    for seed, name in keys:
        off, one = by[seed, name, 'control'], by[seed, name, 'one-row']
        def clock(r):
            return f"{r['seconds']:.2f}" + (' (TL)' if r['status'] != 'Optimal' else '')
        report.append(f"| {seed} | {name} | {clock(off)} | {clock(one)} | {off['nodes']} | {one['nodes']} |")
    report += ['', '## Delivered sources and main-root attribution', '',
        'Each one-row arm is allowed at most one installed row. Source attempts are not installed-cut counts, and the main solving report’s total Cuts counter includes ordinary cut families. The source-prefix artifact retains the exact first delivered receiver, donors, weights, resource map, mathematical/mapped violation and all-term counts independently of timing status.', '',
        '| Instance | Seed3 rows / donors / terms | Seed4 rows / donors / terms | Seed5 rows / donors / terms |',
        '|---|---:|---:|---:|']
    sources = {(r['seed'], r['instance']): r for r in output['source_prefixes']}
    for name in names:
        parts = []
        for seed in (3, 4, 5):
            r = sources[seed, name]
            z = r['first_delivered_source']
            parts.append(f"{r['actual_rows']} / {len(z['donors'].split(',')) if z else 0} / {z['terms'] if z else 0}")
        report.append('| ' + name + ' | ' + ' | '.join(parts) + ' |')
    report += ['', '| Arm | Delivered rows | Certified / expected terms | Inactive cases | Final captured / flat | Preparation sum / max s | Module sum / max s |',
        '|---|---:|---:|---:|---:|---:|---:|']
    for arm in ARMS:
        z = output['mechanism'][arm]
        report.append(f"| {arm} | {z['added']} | {z['certified_terms']} / {z['expected_terms']} | {z['inactive']} | {z['final_capture_cases']} / {z['flat_final_captures']} | {z['preparation_sum']:.2f} / {z['preparation_max']:.2f} | {z['module_seconds_sum']:.6f} / {z['module_seconds_max']:.6f} |")
    changed = [r for r in output['main_root_pairing'] if r['changed_fields']]
    report += ['',
        'Pb6 seeds3/4 install no row and have identical off/one node counts (83859 and 82423 respectively); their ±0.12s moves cannot be attributed to an installed CGLP row. Pb6 seed5 installs one row and is 4.48s slower. Thus the preregistered pb6 timing hypothesis fails alongside the absence of delivery in two holdout seeds.', '',
        'Every delivered source is logged valid and independently re-certified by the module, has positive mathematical and actual violation, and covers donor-count+2 terms. Summary certified/expected terms equal the delivered-source totals. Old conic/slack/rank/radial installation counters remain zero and their installation tags are absent. This is a log-level certificate coverage check; quiet logs do not provide full multipliers for independent numerical proof replay.', '',
        'The main root relaxation is identical at printed precision in all 21 pairs. Only OR `_9` changes after-separation and initial B&B bounds: the candidate is weaker at seed3 and stronger at seeds4/5. Neither main-bound direction consistently predicts its timing direction.', '',
        'All available final native captures after installation are flat to 1e-9 relative tolerance. Native first-LP capture objectives are auxiliary guidance, not main root bounds. Root heading values have limited printed precision; the initial main B&B bound is separately retained in the [root pairing](../results/slack_clause_cglp_holdout_audit/main-root-pairing.json).', '',
        '| Seed / instance | Changed printed main-root fields | Off relaxation / separated / B&B start | One relaxation / separated / B&B start |',
        '|---|---|---:|---:|']
    for r in changed:
        def triple(arm):
            return ' / '.join(str(v) for v in r[arm].values())
        report.append(f"| {r['seed']} / {r['instance']} | {', '.join(r['changed_fields'])} | {triple('control')} | {triple('one-row')} |")
    if not changed:
        report.append('| All 21 pairs | None | Identical at printed precision | Identical at printed precision |')
    report += ['',
        'Flat auxiliary captures do not show that a row is irrelevant; source-point violation does not show a main-root gain. Off/on compares the complete preparation and row package. A probe-only/no-row arm would be needed to separate capture/discovery effects from installed-row effects.', '',
        '## Integrity and reproduction', '',
        f"The audit independently reparses 42 final main reports, statuses, exit codes and runner completion markers; 36 saved preflight logs and their six known objectives; all six frozen parameter sets and timing-log knob values; 14 input-file hashes; every immutable-pin manifest entry, and 16 pinned source hashes against the recorded commit. Stored-reference and paired primal-versus-proven-dual checks use the solver’s 1e-4 relative gap tolerance. Flags: **{len(output['flags'])}**. No logs or outcomes were excluded. Internal objective agreement is not an independent correctness proof; current-source proof replay belongs to the separate native-validation evidence.", '',
        'Preflight logs print knob names but not values. Their names, LP-LP mode, seed, thread count and time limit are checked directly; values are linked by the frozen plan and runner and independently printed and checked in each timing log. Saved pin loader evidence resolves `libhighs` inside the private pin. The audit reads files only and launches no build or solver.', '',
        'Run `python3 research/lp-lp-cuts/scripts/audit_slack_clause_cglp_holdout.py` to regenerate this report and artifacts. Evidence: [audit JSON](../results/slack_clause_cglp_holdout_audit/independent-holdout-audit.json), [all 42 outcomes](../results/slack_clause_cglp_holdout_audit/all-holdout-cases.tsv), [first delivered sources](../results/slack_clause_cglp_holdout_audit/first-delivered-source-prefixes.json). The frozen plan, saved preflights and pin provenance are in [`high7_slack_clause_cglp_holdout`](../results/high7_slack_clause_cglp_holdout).', '']
    (research / 'docs/SLACK_CLAUSE_CGLP_HOLDOUT_REPORT.md').write_text('\n'.join(report))


if __name__ == '__main__':
    main()
