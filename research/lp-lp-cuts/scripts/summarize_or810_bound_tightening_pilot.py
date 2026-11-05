#!/usr/bin/env python3
"""Package a failure-retaining report of the completed 22-case pilot.

Read-only with respect to native runs, pins, databases and archived evidence.
Creates only the explicitly selected report directory. Launches no solver.
"""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import shutil
import statistics
import tarfile


ARMS = ('old_none', 'old_auto', 'old_density_only', 'expanded', 'scaled', 'other')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


def write(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False)+'\n')


def stat(values):
    return {'count': len(values), 'mean': statistics.mean(values) if values else None,
            'median': statistics.median(values) if values else None,
            'min': min(values) if values else None, 'max': max(values) if values else None}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign', type=Path, required=True, help='Parent campaign containing or810-bound-tightening-pilot22')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    root = args.campaign
    c = root/'or810-bound-tightening-pilot22'
    a = c/'audit'
    report = read(a/'analysis.json')
    execution = read(c/'execution-freeze.json')
    done = read(a/'complete.json')
    integrity = read(a/'integrity.json')
    proof = read(a/'other-resource-exact-replay.json')
    manifest = read(a/'archive-manifest.json')
    archive = Path(done['archive']['path'])
    assert sha(archive) == done['archive']['sha256']
    # Independently verify every archived byte against the original manifest.
    with tarfile.open(archive, 'r:gz') as tar:
        members = {m.name: m for m in tar.getmembers()}
        assert len(members) == len(tar.getmembers()) and all(m.isfile() for m in members.values())
        for row in manifest['files']:
            raw = tar.extractfile(members[row['member']]).read()
            assert len(raw) == row['bytes'] and hashlib.sha256(raw).hexdigest() == row['sha256']
        logs = [m for m in members if m.startswith('results/') and m.endswith('.log')]
        assert len(logs) == 66
        assert all(sum(Path(m).parts[1] == run for m in logs) == 22 for run in execution['run_names'].values())
    assert integrity['retained_records'] == integrity['completed_logs'] == 66
    assert integrity['preflight_passes'] == 18 and integrity['flags'] == [] and done['audit_clear']
    assert proof['all_exact_certificates_pass'] and proof['caps'] == 313
    assert proof['rejected_zero_cap_zero_price_control']
    assert proof['analysis_sha256'] == sha(a/'analysis.json')
    runs = {**report['baselines'], **report['runs']}
    names = sorted(runs['expanded']['records'])
    assert len(names) == 22 and all(set(run['records']) == set(names) for run in runs.values())
    old_audit = read(Path(__file__).resolve().parents[1]/'results/or810_bound_tightening_pilot22/selection.json')
    meta = {r['instance']: r for r in old_audit['records']}
    rows = []
    summary = {'selection_qualification': report['qualification'], 'arm_order': list(ARMS),
               'arms': {}, 'comparisons': report['comparisons']}
    for arm in ARMS:
        records = runs[arm]['records']
        timeout = [v for v in records.values() if v['status'] == 'Time limit reached']
        scalings, refusals, cap_ratios, other_seconds, other_lps = [], [], [], 0., 0
        for name in names:
            record = records[name]
            path = Path(record['path'])
            assert sha(path) == record['log_sha256']
            text = path.read_text()
            # Old accepted records predate these diagnostic fields.
            refused = 'SD row batch REFUSED' in text
            root_text = text[text.find('\nRoot\n'):text.find('\nBranch-and-bound\n')]
            root_bound = re.search(r'Relaxation\s+([-+0-9.eE]+)', root_text)
            power = [int(x) for x in re.findall(r'\[sd-root-agg\] exact delivery scaling: exponent=(\d+)', text)]
            other_rows = record.get('other_resource_density_rows', [])
            caps = len(other_rows)
            for r in other_rows:
                cap_ratios.append(float(r['cap'])/float(r['old_cap']))
            for event in record.get('other_resource_density_diagnostics', []):
                other_seconds += float(event.get('seconds', 0))
                other_lps += int(event.get('lp_solves', 0))
            if refused: refusals.append(name)
            if power: scalings.append(name)
            rows.append({'instance': name, 'arm': arm, 'resources': meta[name]['resources'],
                         'items': meta[name]['items'], 'status': record['status'], 'seconds': record['time'],
                         'gap_pct': record['gap_pct'], 'primal': record['primal'], 'dual': record['dual'],
                         'nodes': record['nodes'],
                         'root_relaxation_printed': float(root_bound.group(1)) if root_bound else None,
                         'sd_refused': refused, 'sd_scale_exponents': json.dumps(power),
                         'density_rows': record.get('density_added', 0), 'other_resource_caps': caps,
                         'reference_lower': record.get('reference_lower'),
                         'reference_upper': record.get('reference_upper'), 'log_sha256': record['log_sha256']})
        summary['arms'][arm] = {'optimal': sum(r['status'] == 'Optimal' for r in records.values()),
            'timeouts': len(timeout), 'timeout_gap_pct': stat([r['gap_pct'] for r in timeout]),
            'sd_refusal_cases': refusals, 'sd_scaled_cases': scalings,
            'density_caps': sum(r.get('density_added', 0) for r in records.values()),
            'other_caps': len(cap_ratios), 'other_cap_ratio': stat(cap_ratios),
            'other_lp_solves': other_lps, 'other_seconds': other_seconds}
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    with (out/'per-instance.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader(); writer.writerows(rows)
    comparison_rows = []
    for key, p in report['comparisons'].items():
        comparison_rows.append({'comparison': key, 'common_solved': len(p['common_solved']),
            'candidate_over_base_shift1': p['common_shift1_candidate_over_base'],
            'candidate_over_base_shift10': p['common_shift10_candidate_over_base'],
            'gained': json.dumps(p['gained_solves']), 'lost': json.dumps(p['lost_solves']),
            'faster': p['faster'], 'slower': p['slower'], 'equal': p['equal'],
            'pair_cases_checked': p['paired_names_checked'], 'flags': json.dumps(p['pair_flags'])})
    with (out/'comparisons.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(comparison_rows[0]), lineterminator='\n')
        writer.writeheader(); writer.writerows(comparison_rows)
    write(out/'summary.json', summary)
    for source, name in [(a/'integrity.json', 'integrity.json'), (a/'flags.json', 'flags.json'),
            (a/'complete.json', 'postprocess-complete.json'), (a/'archive-manifest.json', 'archive-manifest.json'),
            (a/'other-resource-exact-replay.json', 'other-resource-exact-replay.json'),
            (c/'execution-freeze.json', 'execution-freeze.json'), (archive, archive.name),
            (root/'or810-tightening-native-validation-complete.json', 'native-validation.json')]:
        shutil.copyfile(source, out/name)
        assert sha(source) == sha(out/name)
    write(out/'provenance.json', {'created_utc': datetime.now(timezone.utc).isoformat(),
        'campaign': str(c), 'analysis_path': str(a/'analysis.json'), 'analysis_sha256': sha(a/'analysis.json'),
        'native_pin': execution['pin'], 'native_commit': execution['source_commit'],
        'validation_sha256': execution['validation_sha256'], 'pin_manifest_sha256': execution['manifest_sha256'],
        'archive_sha256': sha(archive), 'archive_members_verified': len(members),
        'archive_manifest_hashes_verified': len(manifest['files']), 'archive_logs_verified': 66,
        'all_132_new_and_old_logs_rehashed': True,
        'source_script_sha256': sha(Path(__file__)),
        'proof_supplement_note': '313 exact native cap certificates were replayed after the sealed 66-log archive; proof JSON is a separate hash-bound supplement. Original archive unchanged.',
        'proof_sha256': sha(a/'other-resource-exact-replay.json'),
        'proof_replay_script_sha256': sha(Path(__file__).resolve().parent/'replay_or810_other_resource_native.py'),
        'no_native_solves_builds_database_or_dashboard_changes': True})
    print(json.dumps({'records': len(rows), 'comparisons': len(comparison_rows),
                      'archive_logs_verified': 66, 'native_caps_certified': 313, 'output': str(out)}, indent=2))


if __name__ == '__main__':
    main()
