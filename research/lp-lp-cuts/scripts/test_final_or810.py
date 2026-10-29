#!/usr/bin/env python3
"""Synthetic final2430 controls; no native code or real timing/DB/model data."""
import copy
import hashlib
import io
import json
from pathlib import Path
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch

import analyze_final_or810 as final
import finish_final_or810 as controller
from test_corrected_or810 import cohort, save


def fixture(root):
    names, items = cohort()
    pin = root/'pin'
    plan = {'family': 'test', 'evaluation': str(root), 'instances': 'synthetic-inputs',
            'inventory': str(root/'inventory.json'), 'common': {},
            'variants': {'none': {}, 'auto': {}, 'density_only': {'HBS_DENSITY_RESOURCE_PRICE_BOUND': '1'}}}
    save(root/'inventory.json', {'records': items})
    standard = dict(status='Optimal', time=2., primal=10., dual=10., complete=True, gap_pct=0., flags=[])
    params = dict(solver=str(pin/'highs-bilevel'), git_commit='new', time_limit=300, jobs=3, solver_threads=1,
                  instance_dir='synthetic-inputs', solver_args=['-r', 'lp-lp', '-t', '300', '-j', '1', '--seed', '0'])
    runs = {f'lp-test-{arm}-s0-300': {'params': [{**params, 'env_knobs': {}}],
            'records': {n: copy.deepcopy(standard) for n in names}, 'flags': []} for arm in ('none', 'auto')}
    paired = {'runs': runs, 'references': {'references': {n: [] for n in names}},
              'integrity': {'flags': [], 'reference_coverage': {'missing_any': names}}}
    directory = root/'results/lp-test-density_only-s0-300'
    save(directory/'params.json', {**params, 'env_knobs': plan['variants']['density_only']})
    for n in names:
        (directory/(n+'.log')).write_text('synthetic')
    return plan, paired, names, items, pin, standard


class FinalControls(unittest.TestCase):
    def test_all2430_three_pairs_explicit_roles_and_refusals_retained(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            plan, paired, names, items, pin, standard = fixture(root)
            def parse(directory, name, unused):
                row = copy.deepcopy(standard)
                row['density_added'] = 0 if name == names[0] else 2
                row['diagnostics'] = {'density': [{'matched': '0' if name == names[0] else '1',
                    'added': str(row['density_added']), 'reason': 'synthetic refusal' if name == names[0] else 'certified'}]}
                return row
            with patch.object(final.shared, 'parse_case', side_effect=parse):
                report = final.final_report(plan, paired, names, items, root, pin, 'new', None,
                                            preflight=[{'passed': True}]*18)
            self.assertEqual(report['integrity']['retained_records'], 2430)
            self.assertEqual(report['integrity']['pair_case_checks'], 2430)
            self.assertEqual(report['integrity']['preflight_passes'], 18)
            self.assertEqual(report['integrity']['flags'], [])
            self.assertEqual(set(report['pairs']), {'none__auto', 'none__density_only', 'auto__density_only'})
            pair = report['pairs']['auto__density_only']
            self.assertEqual(pair['roles'], {'base': 'auto', 'candidate': 'density_only'})
            self.assertEqual(set(pair['gap_pairs'][names[0]]), {'auto', 'density_only'})
            self.assertIn('base_all_case_time_statistics', pair)
            self.assertNotIn('none_all_case_time_statistics', pair)
            evidence = report['replacement_evidence']
            self.assertTrue(evidence['universal_replacement_rejected_by_coverage'])
            self.assertEqual(evidence['density_no_delivery_cases'][0]['instance'], names[0])
            self.assertEqual(evidence['density_no_delivery_cases'][0]['diagnostics'][0]['reason'], 'synthetic refusal')
            self.assertEqual(report['subgroups']['resources=1']['auto__density_only']['paired_names_checked'], 810)

    def test_density_other_family_cached_primal_and_real_case_guards_block(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            plan, paired, names, items, pin, standard = fixture(root)
            def parse(directory, name, unused):
                row = copy.deepcopy(standard)
                row['density_added'] = 2
                if name == final.REGRESSIONS[0]:
                    row.update(status='Infeasible', primal=None, dual=None, critical_price_added=1, cached_primal_events=1)
                return row
            with patch.object(final.shared, 'parse_case', side_effect=parse):
                report = final.final_report(plan, paired, names, items, root, pin, 'new', None)
            self.assertEqual(report['integrity']['retained_records'], 2430)
            flags = report['integrity']['flags']
            self.assertTrue(any('other-family leakage: critical_price_added' in f for f in flags))
            self.assertTrue(any('cached_primal_events' in f for f in flags))
            self.assertTrue(any('original SD-delivery regression' in f for f in flags))
            self.assertFalse(report['integrity']['finalization_allowed'])

    def test_paired_complete_alone_never_opens_final_metadata_or_databases(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root/'paired-campaign-complete.txt').write_text('complete\n')
            argv = ['finish', '--campaign', str(root), '--solver-repo', str(root), '--validation', str(root/'absent'), '--once']
            with patch.object(sys, 'argv', argv), patch.object(controller.paired_controller, 'active_processes', return_value=[]), \
                 patch.object(controller.os, 'getloadavg', return_value=(0., 0., 0.)), patch.object(controller, 'metadata') as meta:
                with self.assertRaisesRegex(SystemExit, 'Third-arm completion/idle gate closed'):
                    controller.main()
            meta.assert_not_called()
            self.assertFalse((root/'final-audit').exists())

    def test_metadata_failure_salvage_retains_all2430(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            plan, paired, names, items, pin, standard = fixture(root)
            paired_output = root/'paired-check'
            save(paired_output/'analysis.json', paired)
            with patch.object(final.shared.audit, 'load_parser', return_value=None), \
                 patch.object(final.shared, 'parse_case', side_effect=lambda *a: {**copy.deepcopy(standard), 'density_added': 2}):
                controller.salvage_final(plan, {'pin': str(pin), 'source_commit': 'new'}, paired_output, root,
                                         {'exit_code': 1, 'error': 'synthetic metadata failure'})
            result = json.loads((root/'analysis.json').read_text())
            self.assertEqual(result['integrity']['retained_records'], 2430)
            self.assertEqual(result['integrity']['pair_case_checks'], 2430)
            self.assertFalse(result['integrity']['finalization_allowed'])
            self.assertIn('synthetic metadata failure', result['integrity']['flags'][0])

    def test_final_archive_has_all2430_direct_logs_and_reviewed_evidence(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            c, out, e = root/'campaign', root/'output', root/'evaluation'
            c.mkdir(); out.mkdir(); e.mkdir()
            names, _ = cohort()
            execution = {'run_names': {'none': 'none-run', 'auto': 'auto-run', 'density_only': 'density-run'}}
            directory = e/'results/density-run'
            directory.mkdir(parents=True)
            for name in names:
                (directory/(name+'.log')).write_text('synthetic refusal/error retained\n')
            save(directory/'params.json', {})
            (c/'density-campaign-complete.txt').write_text('complete\n')
            save(c/'paired-audit/flags.json', [])
            reviewed_archive = c/'paired-audit/corrected-paired-or810-evidence.tar.gz'
            reviewed_archive.write_bytes(b'synthetic reviewed paired archive')
            save(c/'paired-audit/postprocess-complete.json', {'archive': {'sha256': controller.digest(reviewed_archive)}})
            save(c/'paired-root-review.json', {'artifacts_sha256': {'paired-audit/flags.json': controller.digest(c/'paired-audit/flags.json')}})
            save(out/'paired-check/analysis.json', {})
            base_path, base_files = out/'base-assembly.tar.gz', []
            with tarfile.open(base_path, 'w:gz') as tar:
                for arm in ('none-run', 'auto-run'):
                    for name in names:
                        member = 'results/'+arm+'/'+name+'.log'
                        raw = b'synthetic baseline errors retained\n'
                        info = tarfile.TarInfo(member); info.size = len(raw)
                        tar.addfile(info, io.BytesIO(raw))
                        base_files.append({'member': member, 'bytes': len(raw), 'sha256': hashlib.sha256(raw).hexdigest()})
            def paired_assembly(*args):
                save(out/'archive-manifest.json', {'files': base_files, 'log_count': 1620})
                return {'path': str(base_path), 'sha256': controller.digest(base_path), 'logs': 1620}
            with patch.object(controller.paired_controller, 'archive', side_effect=paired_assembly):
                result = controller.archive(c, root, root, out, {'evaluation': str(e)}, execution, root/'unused-validation')
            self.assertTrue(result['complete_2430_log_archive'])
            with tarfile.open(result['path']) as tar:
                members = tar.getnames()
                self.assertEqual(sum(n.startswith('results/') and n.endswith('.log') for n in members), 2430)
                self.assertIn('reviewed-paired/corrected-paired-or810-evidence.tar.gz', members)
                self.assertFalse(any(n.endswith(('.db', '.so', '.real')) for n in members))


if __name__ == '__main__':
    unittest.main()
