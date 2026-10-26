#!/usr/bin/env python3
"""Independent raw-log audit of the frozen private-rank seven-case campaign.

No solver calls. Run from any directory; --campaign/--output accept local paths.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def tag(line):
    return dict(re.findall(r'(\w+)=([^\s]+)', line.split(' reason=', 1)[0]))


def last(text, pattern, conv=float):
    matches = re.findall(pattern, text, re.M)
    assert matches, pattern
    return conv(matches[-1])


def sgm(values, shift):
    return math.exp(sum(math.log(v + shift) for v in values) / len(values)) - shift


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--campaign', type=Path, default=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023'))
    parser.add_argument('--output', type=Path, default=Path(__file__).resolve().parents[1] / 'results/high7_private_rank')
    args = parser.parse_args()
    campaign, out = args.campaign, args.output
    plan_path = campaign / 'high7-private-rank-plan.json'
    plan = json.loads(plan_path.read_text())
    pin = Path(plan['pin'])
    manifest = json.loads((pin / 'manifest.json').read_text())
    pin_checks = {name: digest(pin / name) == expected for name, expected in manifest.items()}
    assert all(pin_checks.values())
    assert 'libhighs.so.1 => ' + str(pin) in (pin / 'ldd.txt').read_text()
    assert 'LD_LIBRARY_PATH' in (pin / 'highs-bilevel').read_text()
    inputs = json.loads((out / 'input-manifests.json').read_text())['high7']
    input_checks = {name: digest(campaign / 'instances-high7' / name) == expected for name, expected in inputs.items()}
    assert len(input_checks) == 14 and all(input_checks.values())
    cases = sorted(name[:-4] for name in inputs if name.endswith('.aux'))
    records, config_checks, rows = {}, {}, []
    for arm in ('control', 'private-static', 'private-passive'):
        run = 'lp-high7-private-rank-' + arm + '-s0-300'
        directory = campaign / 'evaluation-worktree/results' / run
        params = json.loads((directory / 'params.json').read_text())
        assert params['jobs'] == 3 and params['solver_threads'] == 1 and params['time_limit'] == 300
        assert params['solver'] == str(pin / 'highs-bilevel') and params['git_commit'].startswith('f2100cf74')
        assert params['solver_args'] == ['-r', 'lp-lp', '-t', '300', '-j', '1', '--seed', '0']
        assert not params['synchronised_by_instance']
        expected = dict(plan['common']); expected.update(plan['variants'][arm])
        knobs = params['env_knobs']
        assert knobs == expected
        assert 'HBS_RADIAL_POLICY_BOUND' not in knobs and 'HBS_PLUNGE' not in knobs
        assert knobs['HBS_CONIC_EXCHANGE_SLACK_FLOOR_CAP'] == '0'
        logs = sorted(directory.glob('*.log'))
        assert {p.stem for p in logs} == set(cases)
        config_checks[arm] = {'params_sha256': digest(directory / 'params.json'), 'date': params['date'], 'exact_plan_match': True}
        records[arm] = {}
        for name in cases:
            path = directory / (name + '.log'); text = path.read_text()
            raw_knobs = json.loads(last(text, r'^env knobs: (.+)$', str))
            assert raw_knobs == expected
            actual_knobs = set(re.findall(r'HBS_\w+', last(text, r'^  Env knobs\s+(.+)$', str)))
            assert 'HBS_RADIAL_POLICY_BOUND' not in actual_knobs and 'HBS_PLUNGE' not in actual_knobs
            assert 'wall time:' in text and 'exit code:' in text
            assert not re.search(r'^\[(radial-policy-bound|conic-exchange-cuts|conic-global-menu-prepare)\]', text, re.M)
            status = last(text, r'^  Status\s+(.+)$', str)
            seconds = last(text, r'^  Timing\s+([0-9.]+)s total$')
            preparation = last(text, r'^    Preparation\s+([0-9.]+)s$')
            entry = {'arm': arm, 'instance': name, 'path': str(path), 'sha256': digest(path), 'status': status,
                     'seconds': seconds, 'preparation_printed_seconds': preparation,
                     'nodes': last(text, r'^  Nodes\s+(\d+)$', int),
                     'primal': last(text, r'^  Primal bound\s+([-+0-9.eE]+)$'),
                     'dual': last(text, r'^  Dual bound\s+([-+0-9.eE]+)$'),
                     'gap_pct': last(text, r'^  Gap\s+([0-9.]+)%'),
                     'exit': last(text, r'^exit code: (\d+)$', int)}
            assert entry['exit'] == (0 if status == 'Optimal' else 3)
            private = [tag(line) for line in text.splitlines() if line.startswith('[conic-private-rank]')]
            menu = [tag(line) for line in text.splitlines() if line.startswith('[conic-global-menu]')]
            entry['private'] = private[0] if private else None; entry['menu_events'] = menu
            if arm == 'control':
                assert not private and not menu
            else:
                assert len(private) == 1
                p = private[0]
                assert p['matched'] == '1' and p['delivery'] == ('static' if arm == 'private-static' else 'passive')
                assert p['worker_radial_added'] == '1' and p['radial_solves'] == '16'
                assert int(p['worker_prepared']) == int(p['worker_base']) + int(p['worker_rank']) <= 20
                assert int(p['worker_base']) <= 19 and int(p['worker_rank']) in (0, 1)
                rank = int(p['worker_rank'])
                assert int(p['rank_found']) == int(p['payload_rows']) == rank
                assert int(p['main_added']) == (rank if arm == 'private-static' else 0)
                assert int(p['registered']) == (rank if arm == 'private-passive' else 0)
                assert 0 < float(p['seconds']) <= 5
                assert abs(preparation - float(p['seconds'])) <= .011  # two-decimal report plus tiny ordinary prep
                assert seconds >= preparation
                if arm == 'private-static' or not rank:
                    assert not menu
                else:
                    mapped = [m for m in menu if m['stage'] == 'map']
                    seeded = [m for m in menu if m['stage'] == 'post-root-done']
                    assert mapped and seeded
                    assert all(m['original'] == m['mapped'] == '1' and m['refused'] == '0' for m in mapped)
                    assert all(m['seeded'] == m['mapped'] == '1' and m['main_rows_added'] == m['extra_lp_solves'] == '0' for m in seeded)
            records[arm][name] = entry; rows.append(entry)
    for name in cases:
        static = records['private-static'][name]['private']; passive = records['private-passive'][name]['private']
        for key in ('profit_floor', 'worker_prepared', 'worker_base', 'worker_rank', 'selectors', 'probes', 'radial_iterations', 'conic_iterations'):
            assert static[key] == passive[key], (name, key)
        for arm in ('control', 'private-static', 'private-passive'):
            p = records[arm][name]
            for other in ('control', 'private-static', 'private-passive'):
                q = records[other][name]
                assert p['primal'] >= q['dual'] - 1e-4 * max(1, abs(p['primal']))
    comparisons = {}
    for arm in ('private-static', 'private-passive'):
        base = records['control']; candidate = records[arm]
        common = [n for n in cases if base[n]['status'] == candidate[n]['status'] == 'Optimal']
        comparisons[arm] = {
            'solves': sum(v['status'] == 'Optimal' for v in candidate.values()),
            'gained': [n for n in cases if base[n]['status'] != 'Optimal' and candidate[n]['status'] == 'Optimal'],
            'lost': [n for n in cases if base[n]['status'] == 'Optimal' and candidate[n]['status'] != 'Optimal'],
            'common': common,
            'faster_common': [n for n in common if candidate[n]['seconds'] < base[n]['seconds']],
            'slower_common': [n for n in common if candidate[n]['seconds'] > base[n]['seconds']],
            'ratios': {str(shift): sgm([candidate[n]['seconds'] for n in common], shift) / sgm([base[n]['seconds'] for n in common], shift) for shift in (1, 10)},
            'capped_ratios': {str(shift): sgm([min(300, candidate[n]['seconds']) for n in cases], shift) / sgm([min(300, base[n]['seconds']) for n in cases], shift) for shift in (1, 10)}}
    preflight = json.loads((campaign / 'high7-private-rank-preflight/summary.json').read_text())
    assert len(preflight) == 18 and all(p['passed'] and p['exit'] == 0 for p in preflight)
    assert all(sum(p['arm'] == arm for p in preflight) == 6 for arm in records)
    output = {'source': 'independent raw-log parse, not generic private-counter defaults', 'plan_sha256': digest(plan_path),
              'pin_current_hash_checks': pin_checks, 'input_current_hash_checks': input_checks,
              'preflight_passes': len(preflight), 'configuration_checks': config_checks,
              'comparisons': comparisons, 'records': rows, 'flags': [],
              'scope': 'Single seed0, seven eligible models,300s all work charged; no repeat/significance claim. Menu node-selected diagnostics log only first event, not total insertions.'}
    (out / 'independent-private-audit.json').write_text(json.dumps(output, indent=2) + '\n')
    fields = ['arm', 'instance', 'status', 'seconds', 'nodes', 'gap_pct', 'preparation_printed_seconds']
    extra = ['worker_radial_added', 'radial_solves', 'profit_floor', 'worker_prepared', 'worker_base', 'worker_rank', 'payload_rows', 'main_added', 'registered', 'seconds']
    lines = ['\t'.join(fields + ['private_' + k for k in extra] + ['first_menu_depth'])]
    for r in rows:
        p = r['private'] or {}; depths = [m['depth'] for m in r['menu_events'] if m['stage'] == 'node-selected']
        lines.append('\t'.join(str(r[k]) for k in fields) + '\t' + '\t'.join(str(p.get(k, '')) for k in extra) + '\t' + ','.join(depths))
    (out / 'independent-private-cases.tsv').write_text('\n'.join(lines) + '\n')
    print(json.dumps({'logs': len(rows), 'preflights': 18, 'flags': [], 'comparisons': comparisons}, indent=2))


if __name__ == '__main__':
    main()
