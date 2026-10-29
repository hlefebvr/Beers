#!/usr/bin/env python3
"""Wait for the reviewed third arm, audit/archive all2430 logs, stop for root.

Source preparation does not launch this controller. No solve, build, ingestion,
dashboard edit, method deletion or publication is ever performed here.
"""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import time

import finish_corrected_or810 as paired_controller
from analyze_or810_plan import digest, write
from run_or810_corrected_full import metadata


def wait_ready(campaign, once=False):
    marker = campaign/'density-campaign-complete.txt'
    while True:
        active = paired_controller.active_processes()
        ready = marker.is_file() and marker.read_text().strip() == 'complete' and not active and os.getloadavg()[0] <= 1.5
        if ready:
            return
        status = {'time': datetime.now(timezone.utc).isoformat(), 'third_arm_complete': marker.is_file(),
                  'active_measurement_or_build_processes': active, 'load1': os.getloadavg()[0]}
        if campaign.is_dir():
            write(campaign/'final-postprocess-wait.json', status)
        print(json.dumps(status), flush=True)
        if once:
            raise SystemExit('Third-arm completion/idle gate closed; no raw logs, pin or databases opened')
        time.sleep(30)


def run_stage(command, path):
    with path.open('w') as log:
        try:
            result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT,
                                    env={**os.environ, 'PYTHONDONTWRITEBYTECODE': '1'})
            return {'command': command, 'exit_code': result.returncode}
        except OSError as error:
            return {'command': command, 'exit_code': 1, 'error': str(error)}


def salvage_final(plan, execution, paired_output, output, stage):
    """Write all2430 records if final metadata fails; never clear that failure."""
    import analyze_final_or810 as final
    import analyze_or810_plan as shared
    inventory = json.loads(Path(plan['inventory']).read_text())
    names = sorted(row['stem'] for row in inventory['records'])
    paired = json.loads((paired_output/'analysis.json').read_text())
    report = final.final_report(plan, paired, names, inventory['records'], Path(plan['evaluation']),
        Path(execution['pin']), execution.get('source_commit', 'unknown'), shared.audit.load_parser(Path(plan['evaluation'])),
        ['Final metadata audit failed; all records salvaged for root review: '+json.dumps(stage)])
    final.persist(output, report)


def archive(campaign, solver_repo, prospective, output, plan, execution, validation):
    """Extend the existing paired evidence assembler with the third arm.

The final archive has all2430 logs directly under results/, plus reviewed
paired evidence. The temporary paired assembly is never mistaken for the
final archive and does not change the original paired-audit/ archive.
"""
    base = paired_controller.archive(campaign, solver_repo, prospective, output, plan, execution, validation)
    base_manifest = json.loads((output/'archive-manifest.json').read_text())
    entries = []
    name = execution['run_names']['density_only']
    directory = Path(plan['evaluation'])/'results'/name
    for path in sorted(directory.iterdir()) if directory.is_dir() else []:
        if path.suffix == '.log' or path.name in ('params.json', 'PROVENANCE.txt'):
            entries.append((path, 'results/'+name+'/'+path.name))
    entries += [(campaign/'density-campaign-complete.txt', 'campaign/density-campaign-complete.txt'),
                (campaign/'paired-root-review.json', 'campaign/paired-root-review.json')]
    for path in sorted((campaign/'density-preflight').glob('*')):
        if path.suffix in ('.txt', '.json'):
            entries.append((path, 'campaign/density-preflight/'+path.name))
    # Preserve exactly the evidence root reviewed before allowing the third arm.
    review = json.loads((campaign/'paired-root-review.json').read_text())
    for name, expected in review['artifacts_sha256'].items():
        path = (campaign/name).resolve()
        if not path.is_relative_to(campaign.resolve()) or digest(path) != expected:
            raise ValueError('Reviewed paired artifact changed: '+name)
        if path.suffix not in ('.json', '.txt', '.md', '.gz'):
            raise ValueError('Unexpected paired review member: '+name)
        entries.append((path, 'reviewed-paired/'+name))
    post = json.loads((campaign/'paired-audit/postprocess-complete.json').read_text())
    paired_archive = campaign/'paired-audit/corrected-paired-or810-evidence.tar.gz'
    if digest(paired_archive) != post.get('archive', {}).get('sha256'):
        raise ValueError('Original reviewed corrected-paired archive changed')
    entries.append((paired_archive, 'reviewed-paired/corrected-paired-or810-evidence.tar.gz'))
    for path in sorted((output/'paired-check').glob('*')):
        if path.is_file() and path.suffix in ('.json', '.txt', '.md'):
            entries.append((path, 'fresh-paired-check/'+path.name))
    scripts = Path(__file__).resolve().parent
    for name in ('analyze_final_or810.py', 'finish_final_or810.py'):
        entries.append((scripts/name, 'analysis-scripts/'+name))
    entries.append((scripts.parent/'docs/or810_final_analysis.md', 'analysis-scripts/or810_final_analysis.md'))
    manifest = list(base_manifest['files'])
    for path, member in entries:
        if not path.is_file() or path.is_symlink() or Path(member).is_absolute() or '..' in Path(member).parts:
            raise ValueError('Final archive requires ordinary safe member: '+str(path))
        manifest.append({'member': member, 'sha256': digest(path), 'bytes': path.stat().st_size})
    if len({r['member'] for r in manifest}) != len(manifest):
        raise ValueError('Duplicate final archive member')
    logs = [r for r in manifest if r['member'].startswith('results/') and r['member'].endswith('.log')]
    write(output/'archive-manifest.json', {'files': manifest, 'log_count': len(logs),
          'total_bytes': sum(r['bytes'] for r in manifest), 'temporary_paired_assembly_sha256': base['sha256'],
          'policy': 'All2430 quiet logs directly retained with statuses/refusals/errors; no binaries, libraries, databases or credentials.'})
    target = output/'corrected-three-arm-or810-evidence.tar.gz'
    with tarfile.open(base['path'], 'r:gz') as source, tarfile.open(target, 'w:gz') as dest:
        for member in source:
            if member.name == 'analysis/archive-manifest.json':
                continue
            if not member.isfile():
                raise ValueError('Unexpected non-file in paired assembly')
            dest.addfile(member, source.extractfile(member))
        for path, member in entries:
            dest.add(path, arcname=member, recursive=False)
        dest.add(output/'archive-manifest.json', arcname='analysis/archive-manifest.json')
    return {'path': str(target), 'sha256': digest(target), 'bytes': target.stat().st_size,
            'logs': len(logs), 'complete_2430_log_archive': len(logs) == 2430,
            'raw_log_bytes': sum(r['bytes'] for r in logs), 'temporary_paired_assembly': base}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('campaign', 'solver-repo', 'validation'):
        parser.add_argument('--'+key, type=Path, required=True)
    parser.add_argument('--metadata', type=Path, default=Path(__file__).resolve().parents[1]/'results/or810_corrected_full')
    parser.add_argument('--once', action='store_true')
    args = parser.parse_args()
    c = args.campaign.resolve()
    wait_ready(c, args.once)  # No raw/prospective/pin/DB access before third-stage completion and idle.
    plan, _ = metadata(args.metadata)
    if Path(plan['campaign']).resolve() != c:
        raise ValueError('Final campaign path mismatch')
    execution = json.loads((c/'execution-freeze.json').read_text())
    output = c/'final-audit'
    output.mkdir(exist_ok=False)
    stages = [paired_controller.collect_references(c.parent, Path(plan['evaluation']), output)]
    pair_output = output/'paired-check'
    pair_output.mkdir()
    # Recheck pin/source/cert/inputs/profiles and NONE/AUTO after the third arm;
    # never reuse a stale earlier audit as if it were this recheck.
    scripts = Path(__file__).resolve().parent
    command = [sys.executable, str(scripts/'analyze_corrected_or810.py'), '--campaign', str(c),
               '--solver-repo', str(args.solver_repo), '--validation', str(args.validation),
               '--metadata', str(args.metadata), '--references', str(output/'recorded-references.json'), '--output', str(pair_output)]
    stages.append(run_stage(command, pair_output/'stage-analysis.txt'))
    if not (pair_output/'analysis.json').is_file():
        # Existing salvage expects references alongside its output.
        (pair_output/'recorded-references.json').write_bytes((output/'recorded-references.json').read_bytes())
        try:
            paired_controller.salvage_records(plan, execution, pair_output, stages[-1])
        except Exception as error:
            write(pair_output/'salvage-error.json', {'error': str(error)})
    command = [sys.executable, str(scripts/'analyze_final_or810.py'), '--campaign', str(c),
               '--metadata', str(args.metadata), '--paired-analysis', str(pair_output/'analysis.json'), '--output', str(output)]
    stages.append(run_stage(command, output/'stage-final-analysis.txt'))
    if not (output/'analysis.json').is_file():
        try:
            salvage_final(plan, execution, pair_output, output, stages[-1])
        except Exception as error:
            write(output/'salvage-error.json', {'error': str(error)})
    write(output/'audit-review.json', {'stages': stages, 'root_review_required': True,
          'controller_never_publishes': True, 'no_method_deleted': True,
          'required_review': 'All2430 records/logs; all810 cases in all3 comparisons; all18 actual-profile preflights; every status/reference/configuration flag, original regression and density-only coverage failure.',
          'publication_note': 'Preserve/reconcile full historical database metrics and aggregates before any separately reviewed export. No database mutation/export is done here.'})
    try:
        evidence = archive(c, args.solver_repo, args.metadata, output, plan, execution, args.validation)
    except Exception as error:
        evidence = {'complete_2430_log_archive': False, 'error': f'{type(error).__name__}: {error}'}
        write(output/'archive-error.json', evidence)
    integrity = json.loads((output/'integrity.json').read_text()) if (output/'integrity.json').is_file() else {}
    clear = all(r['exit_code'] == 0 for r in stages) and integrity.get('finalization_allowed') is True and evidence.get('complete_2430_log_archive') is True
    write(output/'postprocess-complete.json', {'audit_clear': clear, 'archive': evidence,
          'requires_root_review': True, 'no_method_deleted': True, 'finalized': False})
    marker = 'final-analysis-ready.txt' if clear else 'final-REVIEW-REQUIRED.txt'
    (c/marker).write_text('Complete three-arm evidence retained; root review and separate simplicity decision required. No method deleted or results published.\n')
    return 0 if clear else 1


if __name__ == '__main__':
    raise SystemExit(main())
