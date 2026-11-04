#!/usr/bin/env python3
"""Wait for corrected paired810 completion/idle, audit/archive, stop for root.

No native solves, builds, database writes, dashboard edits or publication.
Starting this controller must be an explicit root action. It cannot launch
DENSITY-ONLY; a clear report still needs the separate root review marker.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import time

from analyze_or810_plan import digest, write
from collect_or_references import collect
from finish_or810_campaign import active_measurement_processes, python_entrypoint, ensure_reference_report
from run_or810_corrected_full import metadata


def active_processes(proc=Path('/proc')):
    active = active_measurement_processes(proc)
    ids = {v['pid'] for v in active}
    for path in proc.iterdir():
        if not path.name.isdigit() or int(path.name) in ids or int(path.name) == os.getpid():
            continue
        try:
            words = (path/'cmdline').read_bytes().decode(errors='replace').split('\0')
            entry = python_entrypoint(words) if words and Path(words[0]).name.startswith('python') else None
            if entry and Path(entry).name in ('run_or810_corrected_full.py', 'run_phase2_density_pilot.py'):
                active.append({'pid': int(path.name), 'executable': words[0], 'arguments': words[1:]})
        except (OSError, ValueError):
            continue
    return active


def wait_ready(campaign, once=False):
    """Only completion marker, process metadata and load are read while timing."""
    marker = campaign/'paired-campaign-complete.txt'
    while True:
        active = active_processes()
        ready = marker.is_file() and marker.read_text().strip() == 'complete' and not active and os.getloadavg()[0] <= 1.5
        if ready:
            return
        status = {'time': datetime.now(timezone.utc).isoformat(), 'paired_complete': marker.is_file(),
                  'active_measurement_or_build_processes': active, 'load1': os.getloadavg()[0]}
        if campaign.is_dir():
            write(campaign/'paired-postprocess-wait.json', status)
        print(json.dumps(status), flush=True)
        if once:
            raise SystemExit('Corrected paired completion/idle gate closed; no native logs or databases opened')
        time.sleep(30)


def collect_references(parent, evaluation, output):
    inventory = json.loads((parent/'full-or-inventory.json').read_text())
    try:
        report = collect(inventory, [Path('/home/tkleinert/repositories/bilevel-benchmarks/results/runs.db'),
                                    evaluation/'results/runs.db'],
                         excluded_prefix=('lp-or810-auto-census-', 'lp-or810-corrected-full-'))
        stage = {'exit_code': 1 if report.get('finalization_blocked') else 0,
                 'excluded_prefixes': ['lp-or810-auto-census-', 'lp-or810-corrected-full-']}
    except Exception as error:
        report = collect(inventory, [])
        report['collection_errors'].append({'stage': 'collector', 'error': f'{type(error).__name__}: {error}'})
        report['finalization_blocked'] = True
        stage = {'exit_code': 1, 'error': f'{type(error).__name__}: {error}'}
    write(output/'recorded-references.json', report)
    ensure_reference_report(parent, output/'recorded-references.json', stage)
    return stage


def salvage_records(plan, execution, output, stage):
    """An unexpected metadata-stage exception cannot erase planned records."""
    import analyze_corrected_or810 as corrected
    import analyze_or810_plan as original
    inventory = json.loads(Path(plan['inventory']).read_text())
    names = sorted(row['stem'] for row in inventory['records'])
    references = json.loads((output/'recorded-references.json').read_text())
    parser = original.audit.load_parser(Path(plan['evaluation']))
    runs, pair, groups, flags, regressions = corrected.evaluate_pair(plan, names, inventory['records'], references,
        Path(plan['evaluation']), Path(execution['pin']), execution.get('source_commit', 'unknown'), parser)
    flags.insert(0, 'Corrected analyzer metadata stage failed; salvaged all records for root review: '+json.dumps(stage))
    integrity = {'expected_runs': 2, 'completed_runs': len(runs), 'expected_logs': 1620,
                 'retained_records': sum(len(r['records']) for r in runs.values()),
                 'completed_logs': sum(v['complete'] for r in runs.values() for v in r['records'].values()),
                 'paired_cases_checked': pair['paired_names_checked'], 'preflight_passes': None,
                 'status_reference_all_pair_flags': len(flags), 'flags': flags, 'finalization_allowed': False}
    report = {'runs': runs, 'pairs': {'none__auto': pair}, 'subgroups': groups,
              'integrity': integrity, 'evidence': {'metadata_failure': stage, 'original_failure_regressions': regressions},
              'references': references, 'coverage': {name: original.coverage(run) for name, run in runs.items()}}
    for name, value in [('analysis.json', report), ('integrity.json', integrity), ('flags.json', flags)]:
        write(output/name, value)


def archive(campaign, solver_repo, prospective_dir, output, plan, execution, validation):
    """Archive every available quiet log, including failed/unexpected records."""
    entries, pin = [], Path(execution['pin'])
    names = [execution['run_names'][a] for a in ('none', 'auto')]
    for name in names:
        directory = Path(plan['evaluation'])/'results'/name
        for path in sorted(directory.iterdir()) if directory.is_dir() else []:
            if path.suffix == '.log' or path.name in ('params.json', 'PROVENANCE.txt'):
                entries.append((path, 'results/'+name+'/'+path.name))
    for name in ('plan.json', 'freeze.json', 'README.md'):
        entries.append((prospective_dir/name, 'prospective/'+name))
    for name in ('execution-freeze.json', 'paired-campaign-complete.txt'):
        entries.append((campaign/name, 'campaign/'+name))
    for path in sorted((campaign/'paired-preflight').glob('*')):
        if path.suffix in ('.txt', '.json'):
            entries.append((path, 'campaign/paired-preflight/'+path.name))
    parent = campaign.parent
    for name in ('or810-input-manifests.json', 'full-or-inventory.json', 'or35-reference-intervals.json',
                 'or810-auto-census-plan.json', 'full-or-profiles-review.json', 'or810-auto-census-quarantine-review.json'):
        entries.append((parent/name, 'source-campaign/'+name))
    quarantine = json.loads((parent/'or810-auto-census-quarantine-review.json').read_text())
    for name, expected in quarantine['artifacts_sha256'].items():
        path = (parent/name).resolve()
        if not path.is_relative_to(parent.resolve()) or digest(path) != expected:
            raise ValueError('Quarantined original evidence changed: '+name)
        if path.suffix not in ('.json', '.md', '.txt', '.gz'):
            raise ValueError('Unexpected quarantine archive member: '+name)
        entries.append((path, 'quarantined-original/'+name))
    if digest(validation) != execution['validation_sha256']:
        raise ValueError('Native validation certificate changed')
    entries.append((validation, 'pin-metadata/native-validation.json'))
    for name in ('manifest.json', 'native-source-sha256.json', 'highs-bilevel.git-commit', 'ldd.txt'):
        entries.append((pin/name, 'pin-metadata/'+name))
    # Pins made by the manual validation route carry PROVENANCE/HConfig;
    # bench.sh pins carry source/CMakeCache. Preserve the actual sealed layout
    # without adding files to, or changing the manifest of, an immutable pin.
    for alternatives in (('source.txt', 'PROVENANCE.txt'), ('CMakeCache.txt', 'HConfig.h')):
        present = [name for name in alternatives if (pin/name).is_file()]
        if not present:
            raise ValueError('Pinned provenance missing: '+', '.join(alternatives))
        for name in present:
            entries.append((pin/name, 'pin-metadata/'+name))
    commit = (pin/'highs-bilevel.git-commit').read_text().strip()
    source_dir = output/'frozen-native-source'
    for name, expected in json.loads((pin/'native-source-sha256.json').read_text()).items():
        if Path(name).is_absolute() or '..' in Path(name).parts:
            raise ValueError('Unsafe pinned native source member: '+name)
        raw = subprocess.check_output(['git', 'show', commit+':'+name], cwd=solver_repo)
        if hashlib.sha256(raw).hexdigest() != expected:
            raise ValueError('New pinned native source hash mismatch: '+name)
        path = source_dir/name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
        entries.append((path, 'frozen-native-source/'+name))
    scripts = Path(__file__).resolve().parent
    for name in ('analyze_corrected_or810.py', 'finish_corrected_or810.py', 'run_or810_corrected_full.py',
                 'run_phase2_density_pilot.py', 'analyze_or810_plan.py', 'analyze_lungo_native.py',
                 'analyze_frozen_plan.py', 'collect_or_references.py', 'finish_or810_campaign.py'):
        entries.append((scripts/name, 'analysis-scripts/'+name))
    entries.append((Path(plan['evaluation'])/'compare_runs.py', 'analysis-scripts/evaluation-compare_runs.py'))
    for path in sorted(output.iterdir()):
        if path.is_file() and path.suffix in ('.json', '.txt', '.md') and path.name not in (
                'archive-manifest.json', 'archive-error.json', 'postprocess-complete.json'):
            entries.append((path, 'analysis/'+path.name))
    manifest = []
    for path, member in entries:
        if not path.is_file() or path.is_symlink() or Path(member).is_absolute() or '..' in Path(member).parts:
            raise ValueError('Archive requires ordinary safe file: '+str(path))
        manifest.append({'member': member, 'bytes': path.stat().st_size, 'sha256': digest(path)})
    if len({r['member'] for r in manifest}) != len(manifest):
        raise ValueError('Duplicate archive member')
    logs = [r for r in manifest if r['member'].startswith('results/') and r['member'].endswith('.log')]
    write(output/'archive-manifest.json', {'files': manifest, 'log_count': len(logs),
          'total_bytes': sum(v['bytes'] for v in manifest),
          'policy': 'All available corrected quiet logs, independent of status/outcome. Full1620 required for clear audit. No binaries/libraries/databases/credentials.'})
    target = output/'corrected-paired-or810-evidence.tar.gz'
    with tarfile.open(target, 'w:gz') as tar:
        for path, member in entries:
            tar.add(path, arcname=member, recursive=False)
        tar.add(output/'archive-manifest.json', arcname='analysis/archive-manifest.json')
    return {'path': str(target), 'sha256': digest(target), 'bytes': target.stat().st_size,
            'logs': len(logs), 'complete_1620_log_archive': len(logs) == 1620,
            'raw_log_bytes': sum(v['bytes'] for v in logs)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('campaign', 'solver-repo', 'validation'):
        parser.add_argument('--'+key, type=Path, required=True)
    parser.add_argument('--metadata', type=Path, default=Path(__file__).resolve().parents[1]/'results/or810_corrected_full')
    parser.add_argument('--once', action='store_true')
    args = parser.parse_args()
    c = args.campaign.resolve()
    wait_ready(c, args.once)  # Before prospective, pin, raw logs or database reads.
    plan, prospective = metadata(args.metadata)
    if Path(plan['campaign']).resolve() != c:
        raise ValueError('Corrected campaign path mismatch')
    execution = json.loads((c/'execution-freeze.json').read_text())
    output = c/'paired-audit'
    output.mkdir(exist_ok=False)  # Never overwrite a previous audit/archive.
    stages = [collect_references(c.parent, Path(plan['evaluation']), output)]
    command = [sys.executable, str(Path(__file__).with_name('analyze_corrected_or810.py')),
               '--campaign', str(c), '--solver-repo', str(args.solver_repo), '--metadata', str(args.metadata),
               '--references', str(output/'recorded-references.json'), '--output', str(output),
               '--validation', str(args.validation)]
    with (output/'stage-analysis.txt').open('w') as log:
        try:
            result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT,
                                    env={**os.environ, 'PYTHONDONTWRITEBYTECODE': '1'})
            stages.append({'command': command, 'exit_code': result.returncode})
        except OSError as error:
            stages.append({'command': command, 'exit_code': 1, 'error': str(error)})
    if not (output/'analysis.json').is_file():
        try:
            salvage_records(plan, execution, output, stages[-1])
        except Exception as error:
            write(output/'salvage-error.json', {'error': f'{type(error).__name__}: {error}'})
    write(output/'audit-review.json', {'stages': stages, 'controller_never_publishes': True,
          'root_review_required': True, 'density_only_not_started': True,
          'required_review': 'All1620 logs/810 pairs/12PF, all flags/references/activation and original failure regressions. No case may be removed to clear flags.',
          'publication_note': 'Full canonical/task history and all historical metric columns/aggregates need reconciliation before any future export. This controller never opens databases for writes or exports anything.'})
    try:
        evidence = archive(c, args.solver_repo, args.metadata, output, plan, execution, args.validation)
    except Exception as error:
        evidence = {'complete_1620_log_archive': False, 'error': f'{type(error).__name__}: {error}'}
        write(output/'archive-error.json', evidence)
    integrity = json.loads((output/'integrity.json').read_text()) if (output/'integrity.json').is_file() else {}
    clear = all(v['exit_code'] == 0 for v in stages) and integrity.get('finalization_allowed') is True and evidence.get('complete_1620_log_archive') is True
    write(output/'postprocess-complete.json', {'audit_clear': clear, 'archive': evidence,
          'requires_root_review': True, 'density_only_started': False, 'finalized': False})
    marker = 'paired-analysis-ready.txt' if clear else 'paired-REVIEW-REQUIRED.txt'
    (c/marker).write_text('Corrected complete paired evidence retained; root review required. No next arm or publication launched.\n')
    return 0 if clear else 1


if __name__ == '__main__':
    raise SystemExit(main())
