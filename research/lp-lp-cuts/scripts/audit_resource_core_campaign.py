#!/usr/bin/env python3
"""Small standard-library raw audit; no solver calls or benchmark mutation."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def tag(line): return dict(re.findall(r'(\w+)=([^\s]+)', line.split(' reason=', 1)[0]))
def last(text, pattern, conv=float):
    values = re.findall(pattern, text, re.M)
    assert values, pattern
    return conv(values[-1])
def sgm(values, shift): return math.exp(sum(math.log(v + shift) for v in values) / len(values)) - shift


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--campaign', type=Path, default=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023'))
    ap.add_argument('--research', type=Path, default=Path(__file__).resolve().parents[1])
    args = ap.parse_args()
    out = args.research / 'results/resource_core_all_seeds'; out.mkdir(exist_ok=True)
    rows, checks, manifest_checks, pair_flags = [], {}, {}, []
    for phase in ('high7_resource_core', 'high7_resource_core_repeat'):
        root = args.research / 'results' / phase
        analysis = json.loads((root / 'analysis.json').read_text())
        plan = json.loads((root / (phase.replace('_', '-') + '-plan.json')).read_text())
        assert analysis['integrity']['status_reference_all_pair_flags'] == 0
        pin = Path(plan['pin']); pin_manifest = json.loads((pin / 'manifest.json').read_text())
        verified = {str(pin / f): sha(pin / f) == h for f, h in pin_manifest.items()}
        assert all(verified.values()); manifest_checks.update(verified)
        manifests = json.loads((root / 'input-manifests.json').read_text())
        input_manifest = manifests['high7']
        for f, h in input_manifest.items():
            assert sha(args.campaign / 'instances-high7' / f) == h
        pf = json.loads((root / 'preflight/summary.json').read_text())
        assert len(pf) == analysis['integrity']['preflight_passes'] and all(p['passed'] and p['exit'] == 0 for p in pf)
        checks[phase] = {'preflights': len(pf), 'integrity': analysis['integrity'], 'plan_sha256': sha(root / (phase.replace('_', '-') + '-plan.json'))}
        for run, data in analysis['runs'].items():
            first_record = next(iter(data['records'].values()))
            directory = Path(first_record['path']).parent
            params = json.loads((directory / 'params.json').read_text())
            arm = next(a for a in ('control', 'full-floor', 'core-cuts') if f'-{a}-s' in run)
            seed = int(re.search(r'-s(\d+)-300$', run)[1])
            expected = dict(plan['common']); expected.update(plan['variants'][arm])
            assert params['env_knobs'] == expected
            assert params['solver'] == str(pin / 'highs-bilevel') and params['git_commit'].startswith('2937d3f72')
            assert params['jobs'] == 3 and params['solver_threads'] == 1 and params['time_limit'] == 300
            assert params['solver_args'] == ['-r', 'lp-lp', '-t', '300', '-j', '1', '--seed', str(seed)]
            assert len(data['records']) == len(list(directory.glob('*.log'))) == 7
            for name, reference in data['records'].items():
                path = directory / (name + '.log'); text = path.read_text()
                assert json.loads(last(text, r'^env knobs: (.+)$', str)) == expected
                assert 'wall time:' in text
                assert not re.search(r'^\[(radial-policy-bound|conic-exchange-cuts|conic-private-rank)\]', text, re.M)
                assert 'HBS_PLUNGE' not in set(re.findall(r'HBS_\w+', last(text, r'^  Env knobs\s+(.+)$', str)))
                core_lines = re.findall(r'^\[resource-core-price-floor\].*$', text, re.M)
                assert len(core_lines) == (0 if arm == 'control' else 1)
                c = tag(core_lines[0]) if core_lines else None
                r = {'run': run, 'arm': arm, 'seed': seed, 'instance': name, 'path': str(path), 'sha256': sha(path),
                     'status': last(text, r'^  Status\s+(.+)$', str), 'seconds': last(text, r'^  Timing\s+([0-9.]+)s total$'),
                     'preparation': last(text, r'^    Preparation\s+([0-9.]+)s$'),
                     'nodes': last(text, r'^  Nodes\s+(\d+)$', int), 'exit': last(text, r'^exit code: (\d+)$', int),
                     'primal': last(text, r'^  Primal bound\s+([-+0-9.eE]+)$'), 'dual': last(text, r'^  Dual bound\s+([-+0-9.eE]+)$'),
                     'gap_pct': last(text, r'^  Gap\s+([0-9.]+)%'), 'core': c,
                     'reference_lower': reference['reference_lower'], 'reference_upper': reference['reference_upper']}
                assert r['exit'] == (0 if r['status'] == 'Optimal' else 3)
                tol = 1e-4 * max(1., abs(r['primal']))
                assert r['primal'] >= r['reference_lower'] - tol and r['dual'] <= r['reference_upper'] + tol
                if r['status'] == 'Optimal': assert r['primal'] <= r['reference_upper'] + tol
                if c:
                    assert c['matched'] == '1' and c['full_rows'] == '1'
                    assert int(c['added']) == int(c['full_rows']) + int(c['core_rows']) <= 10
                    assert int(c['iterations']) <= 200000 and float(c['seconds']) <= 10.03
                    assert int(c['policy_lp_solves']) + int(c['usage_lp_solves']) + int(c['probes']) <= 200
                    assert abs(float(c['seconds']) - r['preparation']) <= .012
                    if arm == 'full-floor': assert c['core_rows'] == c['probes'] == '0'
                    else: assert c['probe_source'] == 'plain-original-kkt-lp'
                rows.append(r)
    assert len(rows) == 63
    by = {(r['seed'], r['instance'], r['arm']): r for r in rows}
    keys = sorted({(r['seed'], r['instance']) for r in rows})
    floor_pairs = []
    fields = ['full_floor', 'full_policy_trials', 'full_policy_lp_solves', 'full_policy_iterations']
    for seed, name in keys:
        a = by[seed, name, 'full-floor']['core']; b = by[seed, name, 'core-cuts']['core']
        floor_pairs.append({'seed': seed, 'instance': name, 'full_floor': {f: a[f] for f in fields},
                            'core_cuts': {f: b[f] for f in fields}, 'printed_floor_equal': a['full_floor'] == b['full_floor'],
                            'all_logged_prefix_fields_equal': all(a[f] == b[f] for f in fields),
                            'changed_fields': [f for f in fields if a[f] != b[f]],
                            'plain_probe_flat_at_logged_precision': b['first_probe_objective'] == b['last_probe_objective']})
        for aa in ('control', 'full-floor', 'core-cuts'):
            for bb in ('control', 'full-floor', 'core-cuts'):
                p = by[seed, name, aa]; q = by[seed, name, bb]
                assert p['primal'] >= q['dual'] - 1e-4 * max(1, abs(p['primal']))
    def compare(base, candidate, selected):
        common = [(s, n) for s, n in selected if by[s,n,base]['status'] == by[s,n,candidate]['status'] == 'Optimal']
        vals = lambda arm, kk: [by[s,n,arm]['seconds'] for s,n in kk]
        return {'base': base, 'candidate': candidate, 'pairs': len(selected), 'common': len(common),
                'base_solves': sum(by[s,n,base]['status'] == 'Optimal' for s,n in selected),
                'candidate_solves': sum(by[s,n,candidate]['status'] == 'Optimal' for s,n in selected),
                'gained': [[s,n] for s,n in selected if by[s,n,base]['status'] != 'Optimal' and by[s,n,candidate]['status'] == 'Optimal'],
                'lost': [[s,n] for s,n in selected if by[s,n,base]['status'] == 'Optimal' and by[s,n,candidate]['status'] != 'Optimal'],
                'faster': sum(by[s,n,candidate]['seconds'] < by[s,n,base]['seconds'] for s,n in common),
                'slower': sum(by[s,n,candidate]['seconds'] > by[s,n,base]['seconds'] for s,n in common),
                'ratios': {str(k): sgm(vals(candidate,common), k)/sgm(vals(base,common), k) for k in (1,10)},
                'capped_ratios': {str(k): sgm([min(300,v) for v in vals(candidate,selected)],k)/sgm([min(300,v) for v in vals(base,selected)],k) for k in (1,10)}}
    comparisons = {f'{base}__{candidate}': compare(base,candidate,keys) for base,candidate in [('control','full-floor'),('control','core-cuts'),('full-floor','core-cuts')]}
    for seed in (0,1,2):
        for base,candidate in [('control','full-floor'),('control','core-cuts'),('full-floor','core-cuts')]:
            comparisons[f'seed{seed}:{base}__{candidate}'] = compare(base,candidate,[k for k in keys if k[0] == seed])
    output = {'scope': '63 raw logs,21 paired model/seeds,plain probe formulation; logged full floors have limited printed precision.',
              'configuration_checks': checks, 'current_pin_manifest_checks': manifest_checks, 'input_files_per_phase': 14,
              'preflights': sum(v['preflights'] for v in checks.values()), 'comparisons': comparisons,
              'full_floor_pairing': floor_pairs, 'records': rows, 'flags': pair_flags}
    (out/'independent-pooled-audit.json').write_text(json.dumps(output,indent=2)+'\n')
    columns = ['seed','instance','arm','status','seconds','preparation','nodes','gap_pct']
    extra = ['full_floor','full_policy_trials','full_policy_lp_solves','full_policy_iterations','core_rows','cores','probes','first_probe_objective','last_probe_objective','policy_lp_solves','usage_lp_solves','iterations','seconds']
    lines = ['\t'.join(columns+['core_'+c for c in extra])]
    for r in sorted(rows,key=lambda r:(r['seed'],r['instance'],r['arm'])):
        lines.append('\t'.join(str(r[c]) for c in columns)+'\t'+'\t'.join(str((r['core'] or {}).get(c,'')) for c in extra))
    (out/'all-cases.tsv').write_text('\n'.join(lines)+'\n')
    (out/'full-floor-pairing.json').write_text(json.dumps(floor_pairs,indent=2)+'\n')
    print(json.dumps({'logs':len(rows),'preflights':output['preflights'],'comparisons':{k:v for k,v in comparisons.items() if not k.startswith('seed')},
                      'full_floor_printed_mismatches':sum(not f['printed_floor_equal'] for f in floor_pairs),
                      'prefix_field_mismatches':sum(not f['all_logged_prefix_fields_equal'] for f in floor_pairs),
                      'flat_plain_probes':sum(f['plain_probe_flat_at_logged_precision'] for f in floor_pairs)},indent=2))

if __name__ == '__main__': main()
