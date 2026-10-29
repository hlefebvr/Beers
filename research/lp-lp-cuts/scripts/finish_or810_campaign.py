#!/usr/bin/env python3
"""Wait for OR810 completion and idle, then collect/audit/archive; never publish.

Starting this controller is an explicit root action. Source preparation alone
does not start it. Any audit flag blocks finalization and requires root review.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
import tarfile
import time

from analyze_or810_plan import digest, write
from collect_or_references import collect


def python_entrypoint(words):
    """Find an actual Python script/module, ignoring interpreter flags and -c."""
    i = 1
    while i < len(words) and words[i]:
        word = words[i]
        if word == '--':
            return words[i+1] if i+1 < len(words) else None
        if word in ('-c', '-') or word.startswith('-c'):
            return None
        if word == '-m':
            return words[i+1] if i+1 < len(words) else None
        if word in ('-W', '-X', '--check-hash-based-pycs'):
            i += 2
        elif word.startswith('-'):
            i += 1
        else:
            return word
    return None


def ensure_reference_report(campaign, path, stage):
    """A failed collector must not prevent full log analysis and archival."""
    inventory = json.loads((campaign/'full-or-inventory.json').read_text())
    names = {r['stem'] for r in inventory['records']}
    try:
        report = json.loads(path.read_text())
        if not isinstance(report.get('references'), dict) or set(report['references']) != names:
            raise ValueError('reference report does not retain every inventory name')
        if not all(isinstance(v, list) for v in report['references'].values()):
            raise ValueError('reference rows must be lists')
        if not isinstance(report.get('collection_errors', []), list):
            raise ValueError('reference collection errors must be a list')
    except (OSError, ValueError, TypeError, AttributeError) as error:
        report = collect(inventory, [])
        report['collection_errors'].append({'stage': 'collector output', 'error': f'{type(error).__name__}: {error}'})
    if stage['exit_code'] and not report.get('collection_errors'):
        report.setdefault('collection_errors', []).append({'stage': 'collector process', **stage})
    if report.get('finalization_blocked') and not report.get('collection_errors'):
        report.setdefault('collection_errors', []).append({'stage': 'collector output', 'error': 'collector explicitly blocked finalization'})
    report['finalization_blocked'] = bool(report.get('collection_errors'))
    write(path, report)
    return report


def active_measurement_processes(proc=Path('/proc')):
    """Read process metadata only; avoid own waiter and shell text false matches."""
    active = []
    for path in proc.iterdir():
        if not path.name.isdigit() or int(path.name) == os.getpid():
            continue
        try:
            words = (path/'cmdline').read_bytes().decode(errors='replace').split('\0')
            if not words or not words[0]:
                continue
            executable = Path(words[0]).name
            # A shell containing a command string is not an actual solver.
            benchmark = executable.startswith(('highs-bilevel', 'sos1_kkt'))
            entrypoint = python_entrypoint(words) if executable.startswith('python') else None
            python_runner = entrypoint is not None and Path(entrypoint).name in (
                'run_benchmark.py', 'run-frozen-campaign.py', 'run_benchmark', 'run-frozen-campaign')
            build = executable in ('cmake', 'ninja', 'make', 'gmake', 'cc1', 'cc1plus', 'clang', 'clang++', 'g++', 'gcc')
            if benchmark or python_runner or build:
                active.append({'pid': int(path.name), 'executable': words[0], 'arguments': words[1:]})
        except (OSError, ValueError):
            continue
    return active


def wait_until_ready(campaign, once=False):
    marker = campaign/'or810-auto-census-campaign-complete.txt'
    while True:
        active = active_measurement_processes()
        ready = marker.is_file() and marker.read_text().strip() == 'complete' and not active and os.getloadavg()[0] <= 1.5
        if ready:
            return
        status = {'time': datetime.now(timezone.utc).isoformat(), 'campaign_marker': marker.is_file(),
                  'active_measurement_or_build_processes': active, 'load1': os.getloadavg()[0]}
        write(campaign/'or810-auto-census-postprocess-wait.json', status)
        print(json.dumps(status), flush=True)
        if once:
            raise SystemExit('Completion/idle gate not satisfied; no raw logs opened')
        time.sleep(30)


def database_plan(campaign, run_names):
    """Read-only history/pending check. Publication remains a reviewed root step."""
    live_path = Path('/home/tkleinert/repositories/bilevel-benchmarks/results/runs.db')
    task_path = campaign/'evaluation-worktree/results/runs.db'
    snapshots, result_hashes = [], []
    for path in [live_path, task_path]:
        with sqlite3.connect(path.as_uri()+'?mode=ro', uri=True) as db:
            snapshots.append({r[0]: (r[1], r[2]) for r in db.execute(
                'SELECT r.label,r.dirname,COUNT(i.instance) FROM runs r LEFT JOIN instance_results i ON i.run_id=r.id GROUP BY r.id')})
            hashes = {}
            for row in db.execute('SELECT r.label,i.instance,i.status,i.primal,i.dual,i.time_s,i.nodes,i.gap_pct FROM runs r JOIN instance_results i ON i.run_id=r.id ORDER BY r.label,i.instance'):
                hashes.setdefault(row[0], hashlib.sha256()).update(json.dumps(row[1:], allow_nan=True, separators=(',', ':')).encode()+b'\n')
            result_hashes.append({name: h.hexdigest() for name, h in hashes.items()})
    live, task = snapshots
    missing = {k: v for k, v in live.items() if k not in task or task[k] != v}
    changed_results = {label: {'live': h, 'task': result_hashes[1].get(label)} for label, h in result_hashes[0].items() if result_hashes[1].get(label) != h}
    old_dirs = {v[0] for v in task.values()}
    pending = sorted({p.parent.name for p in (campaign/'evaluation-worktree/results').glob('*/params.json')} - old_dirs)
    return {'live_database': str(live_path), 'task_database': str(task_path),
            'live_labels': len(live), 'task_labels': len(task),
            'missing_or_different_live_history': missing,
            'changed_or_missing_live_result_fingerprints': changed_results,
            'pending_directories': pending, 'requested_directories': run_names,
            'pending_exactly_requested_campaign': set(pending) == set(run_names),
            'requirement': 'Before publication back up and recheck full live history, including instance result rows; targeted campaign ingestion only if unrelated pending directories exist. Never export a partial database.'}


def archive(campaign, solver_repo, output, run_names):
    """Preserve every quiet log and provenance, excluding executables/secrets."""
    plan = json.loads((campaign/'or810-auto-census-plan.json').read_text())
    pin = Path(plan['pin'])
    entries = []
    for run_name in run_names:
        directory = campaign/'evaluation-worktree/results'/run_name
        for path in sorted(directory.iterdir()) if directory.is_dir() else []:
            if path.suffix == '.log' or path.name in ('params.json', 'PROVENANCE.txt'):
                entries.append((path, 'results/'+run_name+'/'+path.name))
    fixed = ['or810-auto-census-plan.json', 'or810-auto-census-freeze.json',
             'full-or-inventory.json', 'or810-input-manifests.json', 'full-or-profiles-review.json',
             'or35-reference-intervals.json', 'or810-auto-census-campaign-complete.txt']
    for name in fixed:
        entries.append((campaign/name, 'campaign/'+name))
    for path in sorted((campaign/'or810-auto-census-preflight').glob('*')):
        if path.suffix in ('.txt', '.json'):
            entries.append((path, 'campaign/preflight/'+path.name))
    for name in ['manifest.json', 'native-source-sha256.json', 'highs-bilevel.git-commit',
                 'source.txt', 'CMakeCache.txt', 'ldd.txt']:
        entries.append((pin/name, 'pin-metadata/'+name))
    # Source provenance is small and exact; omit pinned executable/libraries.
    commit = (pin/'highs-bilevel.git-commit').read_text().strip()
    source_dir = output/'frozen-native-source'
    source_dir.mkdir(exist_ok=True)
    for name, expected in json.loads((pin/'native-source-sha256.json').read_text()).items():
        raw = subprocess.check_output(['git', 'show', f'{commit}:{name}'], cwd=solver_repo)
        path = source_dir/name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
        if hashlib.sha256(raw).hexdigest() != expected:
            raise ValueError('Pinned native source archive mismatch: '+name)
        entries.append((path, 'frozen-native-source/'+name))
    for script in ['collect_or_references.py', 'analyze_or810_plan.py', 'finish_or810_campaign.py', 'analyze_lungo_native.py', 'analyze_frozen_plan.py']:
        path = Path(__file__).resolve().parent/script
        entries.append((path, 'analysis-scripts/'+script))
    entries.append((campaign/'evaluation-worktree/compare_runs.py', 'analysis-scripts/evaluation-compare_runs.py'))
    for path in sorted(output.glob('*.json')) + sorted(output.glob('*.md')) + sorted(output.glob('stage-*.txt')):
        if path.name not in ('archive-manifest.json', 'archive-error.json', 'postprocess-complete.json'):
            entries.append((path, 'analysis/'+path.name))
    manifest = []
    for path, member in entries:
        if path.is_symlink() or not path.is_file():
            raise ValueError('Archive requires ordinary existing file: '+str(path))
        manifest.append({'member': member, 'sha256': digest(path), 'bytes': path.stat().st_size})
    logs = [row for row in manifest if row['member'].endswith('.log')]
    write(output/'archive-manifest.json', {'files': manifest, 'log_count': len(logs),
          'total_bytes': sum(r['bytes'] for r in manifest),
          'deliberate_all_log_archive': 'All 1620 OR810 quiet logs retained, regardless of size/status/outcome. No binaries, libraries, credentials, or database files included.'})
    target = output/'or810-auto-census-evidence.tar.gz'
    with tarfile.open(target, 'w:gz') as tar:
        for path, member in entries:
            tar.add(path, arcname=member, recursive=False)
        tar.add(output/'archive-manifest.json', arcname='analysis/archive-manifest.json')
    return {'path': str(target), 'sha256': digest(target), 'bytes': target.stat().st_size,
            'logs': len(logs), 'complete_1620_log_archive': len(logs) == 1620, 'raw_log_bytes': sum(r['bytes'] for r in logs),
            'run_bytes': {n: sum(r['bytes'] for r in manifest if r['member'].startswith('results/'+n+'/')) for n in run_names}}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--campaign', type=Path, required=True)
    p.add_argument('--solver-repo', type=Path, required=True)
    p.add_argument('--once', action='store_true', help='Fail immediately if the completion/idle gate is closed')
    a = p.parse_args()
    c = a.campaign.resolve()
    wait_until_ready(c, a.once)
    output = c/'or810-auto-census-analysis'
    output.mkdir(exist_ok=True)
    scripts = Path(__file__).resolve().parent
    env = os.environ.copy()
    env['PYTHONDONTWRITEBYTECODE'] = '1'
    refs = output/'recorded-references.json'
    commands = [
        [sys.executable, str(scripts/'collect_or_references.py'), '--inventory', str(c/'full-or-inventory.json'),
         '--database', '/home/tkleinert/repositories/bilevel-benchmarks/results/runs.db',
         '--database', str(c/'evaluation-worktree/results/runs.db'), '--output', str(refs)],
        [sys.executable, str(scripts/'analyze_or810_plan.py'), '--campaign', str(c),
         '--solver-repo', str(a.solver_repo), '--references', str(refs), '--output', str(output)]]
    results = []
    for i, command in enumerate(commands):
        with (output/f'stage-{i}.txt').open('w') as log:
            try:
                result = subprocess.run(command, env=env, stdout=log, stderr=subprocess.STDOUT)
                stage = {'command': command, 'exit_code': result.returncode}
            except OSError as error:
                stage = {'command': command, 'exit_code': 1, 'error': f'{type(error).__name__}: {error}'}
                log.write(json.dumps(stage)+'\n')
        results.append(stage)
        if i == 0:
            ensure_reference_report(c, refs, stage)
    plan = json.loads((c/'or810-auto-census-plan.json').read_text())
    run_names = [f'lp-{f}-{arm}-s{s}-300' for f, arm, sub, s, j in plan['plan']]
    try:
        database = database_plan(c, run_names)
    except (sqlite3.Error, OSError, ValueError, TypeError) as error:
        database = {'error': f'{type(error).__name__}: {error}', 'review_required': True}
    database_review = bool(database.get('error') or database.get('missing_or_different_live_history')
                          or database.get('changed_or_missing_live_result_fingerprints')
                          or not database.get('pending_exactly_requested_campaign'))
    finalization = {'controller_never_publishes': True, 'stages': results,
                    'database': database, 'database_review_required': database_review,
                    'comparators': {run_names[0]: run_names[1], run_names[1]: run_names[0]},
                    'required_review': 'Root must review complete flags, references, regressions, mechanism coverage and archive before finalization. A soundness flag stops finalization; do not drop cases or override validity checks.',
                    'size_policy': 'Archive all logs. If either run exceeds finalize_run.py 20 MiB guard, record the deliberate all-810-log size exception before --force; this option also rewrites existing provenance. Do not use generic finalize_frozen_plan.py control-arm assumptions.',
                    'publication_plan': ['Require zero audit flags and all1620 complete logs; verify archive hashes.',
                        'Recheck live full database/history and all pending params directories. Preserve unrelated runs.',
                        'Use paired NONE/AUTO comparators explicitly; label NONE as paired control. Disclose partial independent-reference coverage and cached-primal AUTO bundle.',
                        'Targeted ingest/export from complete database; stage only two run directories, their complete logs/params/provenance, .gitignore exceptions, results/overrides.json and site/data.json.',
                        'Never stage runs.db, binaries, libraries or credentials; verify 1620 tracked logs, both new labels and all prior live labels/results before commit/push.']}
    write(output/'finalization-review.json', finalization)
    try:
        archive_info = archive(c, a.solver_repo, output, run_names)
    except Exception as error:
        archive_info = {'error': f'{type(error).__name__}: {error}', 'complete_1620_log_archive': False}
        write(output/'archive-error.json', archive_info)
    integrity_path = output/'integrity.json'
    integrity = json.loads(integrity_path.read_text()) if integrity_path.exists() else {}
    clear = all(r['exit_code'] == 0 for r in results) and len(results) == 2 and integrity.get('finalization_allowed') is True and archive_info.get('complete_1620_log_archive') is True and not database_review
    write(output/'postprocess-complete.json', {'audit_clear': clear, 'archive': archive_info,
          'requires_root_review': True, 'finalized': False})
    if not clear:
        (c/'or810-auto-census-REVIEW-REQUIRED.txt').write_text('Audit failed or soundness/status flags remain. Evidence retained. Finalization STOPPED for root review.\n')
        return 1
    (c/'or810-auto-census-analysis-ready.txt').write_text('Analysis and complete evidence archive ready; root review before finalization.\n')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
