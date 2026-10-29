#!/usr/bin/env python3
"""Shared, read-only root-review gate for work following the OR810 census.

This module never creates the review marker or finalizes a run. The root
records review only after inspecting the complete audit and archive. A marker
is tied to the exact audited files so rerunning or editing an audit closes it.
"""
import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path

ARTIFACTS = ('analysis.json', 'integrity.json', 'flags.json',
             'postprocess-complete.json', 'archive-manifest.json',
             'finalization-review.json')
MARKER = 'or810-auto-census-root-review.json'


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def load(path):
    require(path.is_file() and not path.is_symlink(), 'Missing ordinary file: ' + str(path))
    return json.loads(path.read_text())


def audit_snapshot(campaign):
    """Read completed audit artifacts only, never native logs or databases."""
    c = Path(campaign).resolve()
    output = c / 'or810-auto-census-analysis'
    require((c/'or810-auto-census-campaign-complete.txt').is_file()
            and (c/'or810-auto-census-campaign-complete.txt').read_text().strip() == 'complete',
            'OR810 census is not complete')
    require((c/'or810-auto-census-analysis-ready.txt').is_file(), 'OR810 analysis is not ready')
    require(not (c/'or810-auto-census-REVIEW-REQUIRED.txt').exists(),
            'OR810 review-required marker remains; investigate before recording clear review')
    files = {name: load(output/name) for name in ARTIFACTS}
    integrity = files['integrity.json']
    expected = {'expected_runs': 2, 'completed_runs': 2, 'expected_logs': 1620,
                'retained_records': 1620, 'completed_logs': 1620,
                'preflight_passes': 12, 'paired_cases_checked': 810,
                'status_reference_all_pair_flags': 0, 'finalization_allowed': True}
    for key, value in expected.items():
        require(integrity.get(key) == value, 'OR810 integrity gate failed: ' + key)
    require(integrity.get('flags') == [] and files['flags.json'] == [], 'OR810 audit flags remain')
    require(files['analysis.json'].get('integrity') == integrity,
            'Analysis and standalone integrity disagree')
    post = files['postprocess-complete.json']
    require(post.get('audit_clear') is True and post.get('finalized') is False,
            'OR810 postprocess did not stop at a clear, unfinalized audit')
    archive = post.get('archive', {})
    require(archive.get('complete_1620_log_archive') is True and archive.get('logs') == 1620,
            'OR810 full evidence archive is incomplete')
    archive_path = output/'or810-auto-census-evidence.tar.gz'
    require(archive.get('path') == str(archive_path), 'Unexpected OR810 archive path')
    require(archive_path.is_file() and not archive_path.is_symlink(), 'Missing ordinary OR810 archive')
    require(archive.get('sha256') == digest(archive_path), 'OR810 archive hash changed')
    manifest = files['archive-manifest.json']
    require(manifest.get('log_count') == 1620, 'OR810 archive manifest lacks 1620 logs')
    require(not files['finalization-review.json'].get('database_review_required', True),
            'OR810 full database/pending-directory review is unresolved')
    return {'schema_version': 1, 'campaign': str(c),
            'campaign_plan_sha256': digest(c/'or810-auto-census-plan.json'),
            'artifacts_sha256': {name: digest(output/name) for name in ARTIFACTS}}


def require_root_review(campaign):
    """Fail closed before any post-census build, pilot or finalization work."""
    c = Path(campaign).resolve()
    marker = load(c/MARKER)  # No audit/archive reads until root has recorded review.
    require(marker.get('reviewed_by') == 'root' and marker.get('audit_clear') is True,
            'Explicit clear root review is missing')
    try:
        reviewed = datetime.fromisoformat(marker['reviewed_utc'].replace('Z', '+00:00'))
        require(reviewed.tzinfo is not None, 'Root review timestamp must include timezone')
    except (KeyError, TypeError, AttributeError, ValueError) as error:
        raise ValueError('Invalid root review timestamp') from error
    expected = audit_snapshot(c)
    for key, value in expected.items():
        require(marker.get(key) == value, 'Root review no longer matches: ' + key)
    return marker


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign', type=Path, required=True)
    parser.add_argument('--template', action='store_true',
                        help='Print an UNAPPROVED marker template after completed-audit checks; write nothing')
    args = parser.parse_args()
    if args.template:
        value = {**audit_snapshot(args.campaign), 'reviewed_by': None,
                 'audit_clear': False, 'reviewed_utc': None}
    else:
        value = require_root_review(args.campaign)
    print(json.dumps(value, indent=2))


if __name__ == '__main__':
    main()
