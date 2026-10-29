#!/usr/bin/env python3
"""Pure metadata and guard tests. Never invokes a solver, build, ldd or real DB."""
import copy
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import run_phase2_density_pilot as pilot


ROOT = Path(__file__).resolve().parents[1]
METADATA = ROOT/'results/phase2_density_pilot'
COMMON = ROOT/'results/or810_auto_census_setup/or810-auto-census-plan.json'


class PilotGuards(unittest.TestCase):
    def test_frozen_prospective_metadata(self):
        plan, rows = pilot.frozen_metadata(METADATA)
        self.assertEqual(len(rows), 81)
        self.assertEqual(sum(r['cohort'] == 'lower_resources' for r in rows), 54)
        self.assertEqual({r['resource_count'] for r in rows}, {1, 2, 4, 5, 9, 15, 29})
        self.assertEqual({r['items'] for r in rows}, {100, 250, 500})
        self.assertEqual(plan['arms']['density_only']['HBS_DENSITY_RESOURCE_PRICE_BOUND'], '1')

    def test_no_inherited_solver_knobs(self):
        plan, _ = pilot.frozen_metadata(METADATA)
        common = json.loads(COMMON.read_text())
        parent = {'PATH': '/usr/bin', 'HBS_UNKNOWN_NEW_FLAG': '1',
                  'HIGHS_COMPL_TEST': 'bad', 'HBS_VECTOR_PRICE_SECONDS': '999',
                  'HBS_DENSITY_RESOURCE_PRICE_BOUND': '0'}
        saved = copy.deepcopy(parent)
        envs = pilot.arm_environments(parent, common, plan)
        self.assertEqual(parent, saved)
        for env in envs.values():
            self.assertEqual(env['PATH'], '/usr/bin')
            self.assertNotIn('HBS_UNKNOWN_NEW_FLAG', env)
            self.assertNotIn('HIGHS_COMPL_TEST', env)
            self.assertNotIn('HBS_VECTOR_PRICE_SECONDS', env)
        for flag in ('HBS_CRITICAL_PRICE_BOUND', 'HBS_VECTOR_PRICE_BOUND',
                     'HBS_VECTOR_PRICE_PRIMAL', 'HBS_RADIAL_POLICY_BOUND',
                     'HBS_DENSITY_RESOURCE_PRICE_BOUND'):
            self.assertNotIn(flag, envs['auto'])
            self.assertEqual(envs['none'][flag], '0')
        self.assertEqual(envs['density_only']['HBS_DENSITY_RESOURCE_PRICE_BOUND'], '1')
        for flag in ('HBS_CRITICAL_PRICE_BOUND', 'HBS_VECTOR_PRICE_BOUND',
                     'HBS_VECTOR_PRICE_PRIMAL', 'HBS_RADIAL_POLICY_BOUND'):
            self.assertEqual(envs['density_only'][flag], '0')

    def test_dry_metadata_mode_cannot_reach_execution(self):
        with patch.object(sys, 'argv', ['pilot', '--campaign', '/does/not/exist',
                                      '--cohort', 'lower_resources']), \
             patch.object(pilot, 'execute', side_effect=AssertionError('executed')), \
             patch('builtins.print'):
            pilot.main()

    def test_incomplete_validation_refuses_before_subprocess(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            validation = directory/'validation.json'
            validation.write_text(json.dumps({'status': 'passed', 'checks': {}}))
            with patch.object(subprocess, 'run', side_effect=AssertionError('native access')), \
                 self.assertRaisesRegex(ValueError, 'Missing native check'):
                pilot.verify_validation_and_pin(validation, directory/'pin-does-not-exist')

    def test_wrong_commit_refuses_before_ldd(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            validation = directory/'validation.json'
            validation.write_text(json.dumps({'status': 'passed', 'checks': {k: True for k in pilot.CHECKS},
                                              'source_commit': 'a'*40}))
            (directory/'highs-bilevel.git-commit').write_text('b'*40+'\n')
            with patch.object(subprocess, 'run', side_effect=AssertionError('native access')), \
                 self.assertRaisesRegex(ValueError, 'Pin and validated source differ'):
                pilot.verify_validation_and_pin(validation, directory)

    def test_footer_coverage_retains_failed_cases(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            (directory/'failed.log').write_text('NO_SUMMARY\nexit code: 4\nwall time: 2.0\n')
            pilot.verify_finished(directory, ['failed'])
            with self.assertRaisesRegex(ValueError, 'Missing or unexpected'):
                pilot.verify_finished(directory, ['failed', 'absent'])
            (directory/'failed.log').write_text('started but unfinished\n')
            with self.assertRaisesRegex(ValueError, 'Unfinished log'):
                pilot.verify_finished(directory, ['failed'])

    def test_idle_gate_refuses_before_raw_input_access(self):
        with patch('finish_or810_campaign.active_measurement_processes', return_value=[{'pid': 123}]), \
             self.assertRaisesRegex(ValueError, 'measurement or build is active'):
            pilot.idle_gate()


if __name__ == '__main__':
    unittest.main()
