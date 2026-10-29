#!/usr/bin/env python3
"""Synthetic controls for the post-census root-review gate; no real logs/DBs."""
from datetime import datetime, timezone
import json
from pathlib import Path
import tempfile
import unittest

import or810_review_gate as gate


def put(path, value):
    path.write_text(json.dumps(value))


def completed_fixture(c):
    output = c/'or810-auto-census-analysis'
    output.mkdir()
    (c/'or810-auto-census-campaign-complete.txt').write_text('complete\n')
    (c/'or810-auto-census-analysis-ready.txt').write_text('ready\n')
    put(c/'or810-auto-census-plan.json', {'frozen': 'synthetic'})
    integrity = dict(expected_runs=2, completed_runs=2, expected_logs=1620,
                     retained_records=1620, completed_logs=1620,
                     preflight_passes=12, paired_cases_checked=810,
                     status_reference_all_pair_flags=0, flags=[], finalization_allowed=True)
    put(output/'integrity.json', integrity)
    put(output/'analysis.json', {'integrity': integrity})
    put(output/'flags.json', [])
    archive = output/'or810-auto-census-evidence.tar.gz'
    archive.write_bytes(b'synthetic archive, not benchmark data')
    put(output/'postprocess-complete.json', {'audit_clear': True, 'finalized': False,
        'archive': {'complete_1620_log_archive': True, 'logs': 1620,
                    'path': str(archive), 'sha256': gate.digest(archive)}})
    put(output/'archive-manifest.json', {'log_count': 1620})
    put(output/'finalization-review.json', {'database_review_required': False})
    return output


def record(c):
    marker = {**gate.audit_snapshot(c), 'reviewed_by': 'root', 'audit_clear': True,
              'reviewed_utc': datetime.now(timezone.utc).isoformat()}
    put(c/gate.MARKER, marker)
    return marker


class ReviewGateControls(unittest.TestCase):
    def test_absent_marker_blocks_before_audit_reads(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaisesRegex(ValueError, 'root-review.json'):
                gate.require_root_review(Path(d))

    def test_complete_review_passes(self):
        with tempfile.TemporaryDirectory() as d:
            c = Path(d)
            completed_fixture(c)
            marker = record(c)
            self.assertEqual(gate.require_root_review(c), marker)

    def test_changed_artifact_plan_and_archive_close_gate(self):
        for filename in ('analysis.json', 'campaign-plan', 'archive'):
            with self.subTest(filename=filename), tempfile.TemporaryDirectory() as d:
                c = Path(d)
                output = completed_fixture(c)
                record(c)
                if filename == 'campaign-plan':
                    put(c/'or810-auto-census-plan.json', {'changed': True})
                elif filename == 'archive':
                    (output/'or810-auto-census-evidence.tar.gz').write_bytes(b'changed')
                else:
                    value = json.loads((output/filename).read_text())
                    value['changed'] = True
                    put(output/filename, value)
                with self.assertRaises(ValueError):
                    gate.require_root_review(c)

    def test_incomplete_counts_and_pending_review_block_snapshot(self):
        for problem in ('count', 'review-marker', 'database-review'):
            with self.subTest(problem=problem), tempfile.TemporaryDirectory() as d:
                c = Path(d)
                output = completed_fixture(c)
                if problem == 'count':
                    v = json.loads((output/'integrity.json').read_text())
                    v['completed_logs'] = 1619
                    put(output/'integrity.json', v)
                elif problem == 'review-marker':
                    (c/'or810-auto-census-REVIEW-REQUIRED.txt').write_text('unresolved')
                else:
                    put(output/'finalization-review.json', {'database_review_required': True})
                with self.assertRaises(ValueError):
                    gate.audit_snapshot(c)

    def test_template_cannot_count_as_review(self):
        with tempfile.TemporaryDirectory() as d:
            c = Path(d)
            completed_fixture(c)
            value = {**gate.audit_snapshot(c), 'reviewed_by': None, 'audit_clear': False,
                     'reviewed_utc': None}
            put(c/gate.MARKER, value)
            with self.assertRaisesRegex(ValueError, 'Explicit clear root review'):
                gate.require_root_review(c)

    def test_naive_timestamp_is_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            c = Path(d)
            completed_fixture(c)
            marker = record(c)
            marker['reviewed_utc'] = '2026-10-29T00:00:00'
            put(c/gate.MARKER, marker)
            with self.assertRaisesRegex(ValueError, 'timestamp'):
                gate.require_root_review(c)


if __name__ == '__main__':
    unittest.main()
