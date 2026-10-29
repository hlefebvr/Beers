#!/usr/bin/env python3
"""Pure gate controls: temporary metadata and mocks; no native subprocesses."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import validate_phase2_density as validation


class ValidationGateControls(unittest.TestCase):
    def test_missing_root_review_prevents_native_execution_even_with_execute(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            with patch.object(validation.subprocess, 'run') as native, \
                    patch.object(validation.subprocess, 'check_output') as metadata:
                with self.assertRaises(ValueError):
                    validation.main(['--campaign', str(root), '--solver-repo', str(root),
                                     '--root-review', str(root/'or810-auto-census-root-review.json'),
                                     '--execute'])
                native.assert_not_called()
                metadata.assert_not_called()
                self.assertEqual(list(root.iterdir()), [])

    def test_alternate_review_path_cannot_bypass_shared_gate(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            with patch.object(validation, 'require_root_review') as shared:
                with self.assertRaisesRegex(ValueError, 'shared campaign'):
                    validation.review_gate(root, root/'other-review.json')
                shared.assert_not_called()

    def test_existing_solver_blocks_before_build(self):
        with patch.object(validation, 'active_measurement_processes', return_value=[{'pid': 42}]), \
                patch.object(validation.os, 'getloadavg', return_value=(0., 0., 0.)):
            with self.assertRaisesRegex(ValueError, 'Active solver'):
                validation.idle_gate()

    def test_initial_load_gate_but_not_decay_from_own_previous_stage(self):
        with patch.object(validation, 'active_measurement_processes', return_value=[]), \
                patch.object(validation.os, 'getloadavg', return_value=(3., 3., 3.)):
            with self.assertRaisesRegex(ValueError, 'load'):
                validation.idle_gate()
            validation.idle_gate(check_load=False)

    def test_default_checks_only_creates_no_outputs_and_executes_no_native_command(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            with patch.object(validation, 'review_gate', return_value={'root_review_sha256': 'a'}), \
                    patch.object(validation, 'idle_gate'), \
                    patch.object(validation, 'tracked_clean'), \
                    patch.object(validation, 'git', return_value='123456789abcdef'), \
                    patch.object(validation, 'source_hashes', return_value={'native.cpp': 'sha'}), \
                    patch.object(validation.subprocess, 'run') as native, \
                    contextlib.redirect_stdout(io.StringIO()) as output:
                result = validation.main(['--campaign', str(root), '--solver-repo', str(root),
                                          '--root-review', str(root/'or810-auto-census-root-review.json')])
                self.assertEqual(result, 0)
                self.assertEqual(json.loads(output.getvalue())['execute'], False)
                native.assert_not_called()
                self.assertEqual(list(root.iterdir()), [])

    def test_existing_completion_certificate_prevents_accidental_rerun(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root/'phase2-density-validation-complete.json').write_text('{}')
            with patch.object(validation, 'review_gate', return_value={}), \
                    patch.object(validation, 'idle_gate'), \
                    patch.object(validation, 'tracked_clean'), \
                    patch.object(validation, 'git', return_value='123456789abcdef'), \
                    patch.object(validation, 'source_hashes', return_value={}), \
                    patch.object(validation.subprocess, 'run') as native:
                with self.assertRaisesRegex(ValueError, 'already exists'):
                    validation.main(['--campaign', str(root), '--solver-repo', str(root),
                                     '--root-review', str(root/'or810-auto-census-root-review.json'),
                                     '--execute'])
                native.assert_not_called()


if __name__ == '__main__':
    unittest.main()
