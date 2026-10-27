#!/usr/bin/env python3
"""Read-only independent raw-log audit of all 63 slack-clause CGLP outcomes.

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
import analyze_lungo_native as native

ARMS = ('control', 'one-row', 'three-rows')
PHASES = ('high7-slack-clause-cglp', 'high7-slack-clause-cglp-repeat')
COMPARISONS = (('control', 'one-row'), ('control', 'three-rows'), ('one-row', 'three-rows'))
SOURCE_FIELDS = ('receiver', 'resource', 'raw_resource_row', 'donors', 'weights',
                 'valid', 'terms', 'expected_terms', 'math_violation', 'actual_violation', 'appended')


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
    out = research / 'results/slack_clause_cglp_all_seeds'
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
    for phase in PHASES:
        plan_path = c / (phase + '-plan.json')
        plan = json.loads(plan_path.read_text())
        pin = Path(plan['pin'])
        pins.add(str(pin))
        for name, digest in json.loads((pin / 'manifest.json').read_text()).items():
            assert sha(pin / name) == digest, (pin, name)
        pf = json.loads((c / (phase + '-preflight/summary.json')).read_text())
        assert len(pf) == 6 * len(plan['plan']) and all(r['passed'] and r['exit'] == 0 for r in pf)
        checks[phase] = {'preflights': len(pf), 'plan_sha256': sha(plan_path), 'runs': []}
        for family, arm, subset, seed, jobs in plan['plan']:
            assert arm in ARMS and seed in (0, 1, 2) and subset == 'high7'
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
                    # Old families must remain absent, not merely have zero counters in the new module.
                    for tag in ('resource-core-price-floor', 'conic-exchange-cuts', 'radial-profit-cuts'):
                        assert not re.search(r'^\[' + tag + r'\]', text, re.M)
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
    assert len(records) == 63 and len(pins) == 1
    by = {(r['seed'], r['instance'], r['arm']): r for r in records}
    keys = sorted({(r['seed'], r['instance']) for r in records})
    assert len(by) == 63 and len(keys) == 21
    for seed, name in keys:
        for aa, bb in itertools.permutations(ARMS, 2):
            p, q = by[seed, name, aa], by[seed, name, bb]
            if p['primal'] < q['dual'] - 1e-4 * max(1., abs(p['primal']), abs(q['dual'])):
                flags.append([seed, name, aa, bb, 'primal_beats_paired_dual'])

    def compare(base, candidate, selected):
        common = [key for key in selected if by[key + (base,)]['status'] == by[key + (candidate,)]['status'] == 'Optimal']
        def values(arm, kk):
            return [by[key + (arm,)]['seconds'] for key in kk]
        ratios, capped = {}, {}
        for shift in (1, 10):
            b, v = sgm(values(base, common), shift), sgm(values(candidate, common), shift)
            ratios[str(shift)] = v / b if b and v is not None else None
            capped[str(shift)] = sgm([min(300., x) for x in values(candidate, selected)], shift) / sgm([min(300., x) for x in values(base, selected)], shift)
        return dict(base=base, candidate=candidate, pairs=len(selected), common=len(common),
            base_solves=sum(by[key + (base,)]['status'] == 'Optimal' for key in selected),
            candidate_solves=sum(by[key + (candidate,)]['status'] == 'Optimal' for key in selected),
            gained=[list(key) for key in selected if by[key + (base,)]['status'] != 'Optimal' and by[key + (candidate,)]['status'] == 'Optimal'],
            lost=[list(key) for key in selected if by[key + (base,)]['status'] == 'Optimal' and by[key + (candidate,)]['status'] != 'Optimal'],
            faster=sum(by[key + (candidate,)]['seconds'] < by[key + (base,)]['seconds'] for key in common),
            slower=sum(by[key + (candidate,)]['seconds'] > by[key + (base,)]['seconds'] for key in common),
            ratios=ratios, capped_ratios=capped,
            common_pair_ratios=[dict(seed=k[0], instance=k[1], ratio=by[k + (candidate,)]['seconds'] / by[k + (base,)]['seconds']) for k in common])

    comparisons = {f'{b}__{v}': compare(b, v, keys) for b, v in COMPARISONS}
    per_seed = {str(seed): {f'{b}__{v}': compare(b, v, [k for k in keys if k[0] == seed]) for b, v in COMPARISONS} for seed in (0, 1, 2)}
    per_instance = {name: {f'{b}__{v}': compare(b, v, [k for k in keys if k[1] == name]) for b, v in COMPARISONS} for name in names}
    pairing = []
    for seed, name in keys:
        one, three = by[seed, name, 'one-row'], by[seed, name, 'three-rows']
        one_rows = [s for s in one['sources'] if s['appended'] == '1']
        three_rows = [s for s in three['sources'] if s['appended'] == '1']
        changed = [field for field in SOURCE_FIELDS if one_rows and three_rows and one_rows[0][field] != three_rows[0][field]]
        pairing.append(dict(seed=seed, instance=name, one_rows=len(one_rows), three_rows=len(three_rows),
            prefix_both_empty=not one_rows and not three_rows,
            first_success_presence_mismatch=bool(one_rows) != bool(three_rows), first_success_changed_fields=changed,
            one_reason=one['summary_line'].partition(' reason=')[2], three_reason=three['summary_line'].partition(' reason=')[2]))
    first_source_structure = []
    regime_keys = {'inactive': [], 'singleton-donor': [], 'multiple-donors': []}
    for seed, name in keys:
        successful = [s for s in by[seed, name, 'one-row']['sources'] if s['appended'] == '1']
        donor_count = len(successful[0]['donors'].split(',')) if successful else 0
        regime = 'inactive' if not donor_count else 'singleton-donor' if donor_count == 1 else 'multiple-donors'
        regime_keys[regime].append((seed, name))
        first_source_structure.append(dict(seed=seed, instance=name, donor_count=donor_count,
            term_count=int(successful[0]['terms']) if successful else 0, regime=regime))
    source_regime_comparisons = {regime: compare('control', 'one-row', selected) for regime, selected in regime_keys.items()}
    mechanism = {}
    for arm in ARMS:
        rows = [r for r in records if r['arm'] == arm]
        zs = [r['cglp'] for r in rows if r['cglp']]
        captured = [z for z in zs if int(z['added']) and z['final_capture'] == '1']
        flat = lambda z: abs(float(z['last_probe_objective']) - float(z['first_probe_objective'])) <= 1e-9 * max(1., abs(float(z['first_probe_objective'])))
        totals = {f: sum(int(z[f]) for z in zs) for f in ('added', 'certified_terms', 'expected_terms', 'cglp_calls', 'cglp_solves', 'probes', 'captures', 'direct_iterations', 'native_iterations')}
        totals.update(cases=len(rows), inactive=sum(int(z['added']) == 0 for z in zs),
            final_capture_cases=len(captured), flat_final_captures=sum(flat(z) for z in captured),
            preparation_sum=sum(r['preparation'] for r in rows), preparation_max=max(r['preparation'] for r in rows),
            module_seconds_sum=sum(float(z['seconds']) for z in zs), module_seconds_max=max((float(z['seconds']) for z in zs), default=0),
            native_seconds_sum=sum(float(z['native_seconds']) for z in zs),
            rows_histogram=dict(Counter(int(z['added']) for z in zs)))
        mechanism[arm] = totals
    roots = []
    for seed, name in keys:
        r = {'seed': seed, 'instance': name}
        for arm in ARMS:
            row = by[seed, name, arm]
            r[arm] = {field: row[field] for field in ('root_relaxation_printed', 'root_after_separation_printed', 'main_bb_initial_bound')}
        roots.append(r)
    output = dict(scope='63 complete outcomes, 21 paired case/seeds, 3 arms, immutable pin 7dde0945a; no outcome exclusions',
        pin=next(iter(pins)), pin_commit=(Path(next(iter(pins))) / 'highs-bilevel.git-commit').read_text().strip(),
        preflights=sum(z['preflights'] for z in checks.values()), configuration_checks=checks, input_files=len(manifests),
        references={name: references[name] for name in names}, flags=flags,
        comparisons=comparisons, per_seed=per_seed, per_instance=per_instance, mechanism=mechanism,
        first_success_pairing=pairing, first_source_structure=first_source_structure,
        source_regime_comparisons=source_regime_comparisons, main_root_pairing=roots, records=records,
        limitations=['Log-level certificate coverage audit; no independent replay of all real-model multipliers from quiet logs.',
                      'Main root values have limited printed precision; auxiliary native first-LP values are not main root bounds.',
                      'Paired three-seed descriptive study, not formal statistical significance; no probe-only/no-row arm.'])
    (out / 'independent-pooled-audit.json').write_text(json.dumps(output, indent=2) + '\n')
    (out / 'first-success-prefix-pairing.json').write_text(json.dumps(pairing, indent=2) + '\n')
    (out / 'main-root-pairing.json').write_text(json.dumps(roots, indent=2) + '\n')
    columns = ['seed', 'instance', 'arm', 'status', 'seconds', 'preparation', 'nodes', 'primal', 'dual', 'gap_pct', 'root_relaxation_printed', 'root_after_separation_printed', 'main_bb_initial_bound', 'main_total_reported_cuts']
    fields = ['added', 'row_limit', 'cglp_calls', 'certified_terms', 'expected_terms', 'selectors', 'clauses', 'probes', 'captures', 'final_capture', 'first_probe_objective', 'last_probe_objective', 'direct_iterations', 'native_iterations', 'native_seconds', 'seconds']
    lines = ['\t'.join(columns + ['cglp_' + f for f in fields])]
    for row in sorted(records, key=lambda r: (r['seed'], r['instance'], ARMS.index(r['arm']))):
        lines.append('\t'.join(str(row[f]) for f in columns) + '\t' + '\t'.join(row['cglp'].get(f, 'NA') for f in fields))
    (out / 'all-cases.tsv').write_text('\n'.join(lines) + '\n')
    write_report(research, output, by, keys, names)
    print(json.dumps({key: output[key] for key in ('scope', 'preflights', 'flags', 'comparisons', 'mechanism')}, indent=2))
    assert not flags, flags


def write_report(research, output, by, keys, names):
    fmt = lambda x: 'n/a' if x is None else f'{x:.6f}'
    report = ['# Slack-clause CGLP: complete three-seed timing study', '',
        'The one-row profile has a modest pooled improvement and improves `pb6.dat-50` in all three paired seeds. The three-row profile is slower overall. This is evidence for continued work on cheap, selective delivery; it does not justify automatic activation or a novelty claim.', '',
        'All seven predefined structurally eligible LUNGO cases, three arms and seeds 0/1/2 are retained: **63 completed logs and 54 saved actual-configuration preflights**. All use immutable executable/library pin `lp-slack-clause-cglp-7dde0945a`, 300s, jobs 3, solver threads 1. Arms ran sequentially. Solver `Timing` includes preparation, discovery, native captures, CGLPs, certification and installation. Root guidance uses native first-LP captures; no old conic/slack/rank/radial/resource-core rows are installed. These are matched controls under the same binary, not comparisons with an older reference build.', '',
        '## Pooled comparisons', '',
        'Ratios below one favor the candidate. Shifted geometric means use each pair\'s common solved set; solve gains/losses are reported separately. Capped ratios include all 21 pairs with each runtime capped at 300s, and are descriptive timeout-sensitive summaries.', '',
        '| Candidate / reference | Solves | Common | Faster / slower | Shift1 | Shift10 | Capped1 / capped10 |',
        '|---|---:|---:|---:|---:|---:|---:|']
    for v in output['comparisons'].values():
        report.append(f"| {v['candidate']} / {v['base']} | {v['candidate_solves']} / {v['base_solves']} | {v['common']} | {v['faster']} / {v['slower']} | {fmt(v['ratios']['1'])} | {fmt(v['ratios']['10'])} | {fmt(v['capped_ratios']['1'])} / {fmt(v['capped_ratios']['10'])} |")
    report += ['', '## Per-seed comparisons', '', '| Seed | Candidate / reference | Common | Shift1 / shift10 | Gained / lost solves |', '|---:|---|---:|---:|---:|']
    for seed, items in output['per_seed'].items():
        for v in items.values():
            report.append(f"| {seed} | {v['candidate']} / {v['base']} | {v['common']} | {fmt(v['ratios']['1'])} / {fmt(v['ratios']['10'])} | {len(v['gained'])} / {len(v['lost'])} |")
    report += ['', '## Every instance', '',
        'Every row retains all three seeds. Ratios use the common solved seeds for the indicated pair. The complete per-seed times and statuses follow so that timeout exclusions remain visible.', '',
        '| Instance | One / off shift1 / shift10 | Three / off shift1 / shift10 | Three / one shift1 / shift10 |', '|---|---:|---:|---:|']
    for name in names:
        cells = []
        for b, v in COMPARISONS:
            z = output['per_instance'][name][f'{b}__{v}']
            cells.append(f"{fmt(z['ratios']['1'])} / {fmt(z['ratios']['10'])} (n={z['common']})")
        report.append('| ' + name + ' | ' + ' | '.join(cells) + ' |')
    report += ['', '| Seed | Instance | Off s | One-row s | Three-rows s |', '|---:|---|---:|---:|---:|']
    for seed, name in keys:
        cells = []
        for arm in ARMS:
            z = by[seed, name, arm]
            cells.append(f"{z['seconds']:.2f}" + (' (TL)' if z['status'] != 'Optimal' else ''))
        report.append('| ' + str(seed) + ' | ' + name + ' | ' + ' | '.join(cells) + ' |')
    report += ['', '## Solve flips and subset interpretation', '',
        'The seed0 control times out on OR `_7`; both enabled arms solve in 297.15/297.05s. Seed1 control and one-row solve `_7` in 277.87/298.02s, while three-rows takes 275.64s. Seed2 control and three-rows solve `_7` in 298.63/291.97s, while one-row times out. Thus the one-row seed0 gained solve is offset by its seed2 lost solve; the three-row gained `_7` solve is offset by its seed1 lost `_9` solve (300s versus 198.54s control and 204.93s one-row). All of these deadline outcomes remain in the analysis. Near-deadline flips do not establish a reliable speedup.', '',
        '`pb6.dat-50` is the clearest repeatable one-row subset: 21.47/26.24/23.85s versus 25.53/32.36/26.73s off, improvements of 15.9%, 18.9%, 10.8%. Three-rows instead takes 33.38/26.25/30.62s, and publishes only one row in seed1. This supports the one-row profile on this instance; one retrospectively identified instance and three seeds do not define a general automatic selection rule.', '',
        'OR `_5` is also faster with one-row in all seeds (135.24/134.16/121.29s versus 140.87/229.08/126.15s). The large pooled gain is driven by the slow seed1 control; seeds0/2 improve only about4%. OR `_10` is nominally faster in all seeds, but seed0 publishes no cut and improves only 0.5%, so that row-free move cannot be attributed to a delivered CGLP row. OR `_9` regresses with one-row in all seeds. Sento1 and OR `_6` have mixed directions. None of these models is discarded.', '',
        'No formal significance claim is made. This is a predefined seven-case, three-paired-seed study with trajectory and run-level variation. The promising pb6 result merits a further controlled repeat or a structural hypothesis; the present data do not establish a safe automatic trigger. More cuts are not consistently better, and root-only progress is not substituted for end-to-end performance.', '',
        '## First delivered source structure', '',
        'The first successful row is identical between the one-row and three-row profiles whenever either is active. Donor counts below are generation data, independently of time-limit completion. Term count equals donor-count+2; zero means no delivered row. These are retrospective descriptive groups of sources found at the captured point, not a validated automatic policy.', '',
        '| Instance | Seed0 donors / terms | Seed1 donors / terms | Seed2 donors / terms |', '|---|---:|---:|---:|']
    source_lookup = {(z['seed'], z['instance']): z for z in output['first_source_structure']}
    for name in names:
        cells = [f"{source_lookup[seed, name]['donor_count']} / {source_lookup[seed, name]['term_count']}" for seed in (0, 1, 2)]
        report.append('| ' + name + ' | ' + ' | '.join(cells) + ' |')
    report += ['', '| First-source group | Pairs / common | One / off solves | Shift1 / shift10 | Gained / lost |', '|---|---:|---:|---:|---:|']
    for regime, v in output['source_regime_comparisons'].items():
        report.append(f"| {regime} | {v['pairs']} / {v['common']} | {v['candidate_solves']} / {v['base_solves']} | {fmt(v['ratios']['1'])} / {fmt(v['ratios']['10'])} | {len(v['gained'])} / {len(v['lost'])} |")
    report += ['', 'The naturally defined singleton-donor group contains OR `_5` in all three seeds and the two active OR `_10` seeds, but also the OR `_6` seed0 regression and sento1 seed2 regression. All pb6 winners instead have multiple donors, as do all three OR `_9` regressions. Donor count alone therefore does not explain or safely select the favorable cases. A further matched repeat of the consistently favorable OR `_5` profile would test reproducibility; an automatic structural trigger needs additional evidence.', '',
        '## Delivery, certification and timing', '',
        '| Arm | Delivered rows | Complete logged terms | Inactive cases | Final captured prefixes / flat | Preparation sum / max s | Module sum / max s |', '|---|---:|---:|---:|---:|---:|---:|']
    for arm, m in output['mechanism'].items():
        report.append(f"| {arm} | {m['added']} | {m['certified_terms']} / {m['expected_terms']} | {m['inactive']} | {m['final_capture_cases']} / {m['flat_final_captures']} | {m['preparation_sum']:.2f} / {m['preparation_max']:.2f} | {m['module_seconds_sum']:.6f} / {m['module_seconds_max']:.6f} |")
    paired = output['first_success_pairing']
    mismatches = sum(bool(p['first_success_changed_fields']) or p['first_success_presence_mismatch'] for p in paired)
    empty = sum(p['prefix_both_empty'] for p in paired)
    report += ['',
        f'The independent raw-log audit finds {mismatches} first-success prefix mismatches across 21 paired one/three-row case-seeds; {empty} pair has no successful source in either arm. Prefix comparison includes receiver, donor IDs and weights, resource maps, all-term counts and actual/math violation. It is separate from row-count/deadline effects: the three-row profile may add later rows, while pb6 seed1 stops after its shared first row because the current pool has no further eligible clause. Neither seed0 OR `_10` arm adds a row; all other active prefixes are retained.', '',
        'Every logged delivered source is marked independently re-certified by the native module, has positive mathematical and mapped violation, and covers donor-count+2 terms. Summary terms equal the sum of all delivered source terms. Old-family installation counters are zero. This analysis audits quiet-log consistency and term coverage; it does not replay the complete multipliers for every real-model row. Exact proof replay and current-source correctness validation are separate artifacts under `slack_clause_cglp_native_validation`.', '',
        'Every available final native capture after an installed prefix is flat to 1e-9 relative tolerance. Auxiliary native first-LP objectives are guidance and are kept separate from the main solver root relaxation, after-separation objective, and initial B&B bound. Main root values are retained with their printed precision in the root-pairing artifact. The timings can change through trajectories or geometry without changing the objective; a flat bound neither proves irrelevance nor establishes a benefit. Conversely, source-point violation alone is not a main root-bound gain.', '',
        'The main root relaxation is identical at its printed precision for all three arms on every paired case. Main after-separation/B&B-start bounds also agree except OR `_9`. In seeds 0/2, both enabled profiles reach 18292.82087 versus 18281.96566 off; in seed1, off/three reach 18292.82087 while one-row starts at 18281.96566. OR `_9` nevertheless regresses with one-row in every seed. This distinguishes a main-root change after ordinary separation from an auxiliary native capture, and shows why neither bound movement nor source violation is a timing verdict.', '',
        'Native capture simplex iterations/seconds are logged separately from direct CGLP/selector work; the direct 200000-iteration allowance does not bound native work. All preparation stays inside the shared 10s limit here. Off/on includes the entire capture/discovery/row package; no probe-only/no-row arm isolates installed-row effects.', '',
        '## Integrity and reproduction', '',
        f"All 63 final statuses/exit codes/completion markers, 54 preflight passes, 14 input hashes, immutable pin hashes, frozen flags and all paired primal-versus-proven-dual checks pass; reference flags: **{len(output['flags'])}**. No logs or outcomes were excluded. Stored independent reference intervals are included in the JSON; a status of Optimal uses the solver's 1e-4 relative gap tolerance.", '',
        'Run `python3 research/lp-lp-cuts/scripts/audit_slack_clause_cglp_campaign.py` after timing to regenerate the artifacts without builds or solver calls. Evidence: [`independent-pooled-audit.json`](../results/slack_clause_cglp_all_seeds/independent-pooled-audit.json), [`all-cases.tsv`](../results/slack_clause_cglp_all_seeds/all-cases.tsv), [`first-success-prefix-pairing.json`](../results/slack_clause_cglp_all_seeds/first-success-prefix-pairing.json), [`main-root-pairing.json`](../results/slack_clause_cglp_all_seeds/main-root-pairing.json). Frozen plans, pin provenance, actual-configuration preflights and finalized generic analyses remain in `high7_slack_clause_cglp` and `high7_slack_clause_cglp_repeat`.']
    (research / 'docs/SLACK_CLAUSE_CGLP_TIMING_REPORT.md').write_text('\n'.join(report) + '\n')


if __name__ == '__main__':
    main()
