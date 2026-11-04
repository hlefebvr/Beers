#!/usr/bin/env python3
"""Synthetic corrected-census controls; no real logs/DBs/native code used."""
import copy
import json
from pathlib import Path
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch

import analyze_corrected_or810 as analysis
import finish_corrected_or810 as controller
from collect_or_references import collect
from test_or810_analysis import reference_database


def save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value))


def cohort():
    names = sorted(list(analysis.REGRESSIONS)+[f'OR1x100-0.25_{i}.dat-0' for i in range(808)])
    items = [{'stem': n, 'raw_resource_count_estimate_aux_constraints_minus_vars': 1,
              'follower_items_from_aux_numvars': 100} for n in names]
    return names, items


class CorrectedControls(unittest.TestCase):
    def test_all1620_records810pairs_errors_and_original_regressions_retained(self):
        with tempfile.TemporaryDirectory() as d:
            e, names_items = Path(d), cohort()
            names, items = names_items
            plan = {'family': 'test', 'instances': 'inputs', 'common': {}, 'variants': {'none': {}, 'auto': {}}}
            for arm in ('none', 'auto'):
                save(e/'results'/('lp-test-'+arm+'-s0-300')/'params.json', {})
            refs = {'references': {n: [] for n in names}}
            standard = dict(status='Optimal', time=2., primal=10., dual=10., complete=True, gap_pct=0., flags=[])
            def parse(directory, name, unused):
                row = copy.deepcopy(standard)
                if 'auto' in directory.name and name == analysis.REGRESSIONS[0]:
                    row.update(status='Infeasible', primal=None, dual=None)
                if 'none' in directory.name and name == names[0]:
                    row['density_added'] = 1
                return row
            with patch.object(analysis.original, 'parse_case', side_effect=parse):
                runs, pair, groups, flags, regressions = analysis.evaluate_pair(
                    plan, names, items, refs, e, Path('/synthetic/pin'), 'new-pin-commit', None)
            self.assertEqual(sum(len(v['records']) for v in runs.values()), 1620)
            self.assertEqual(pair['paired_names_checked'], 810)
            self.assertEqual(set(regressions), set(analysis.REGRESSIONS))
            self.assertTrue(any('original SD-delivery regression' in f for f in flags))
            self.assertTrue(any('infeasible against paired' in f for f in flags))
            self.assertTrue(any('NONE gate leakage: density_added' in f for f in flags))
            self.assertIn('resources=1', groups)

    def test_original_and_current_campaigns_and_invalid_tags_retained_as_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/'synthetic.db'
            db = reference_database(path)
            labels = ['lp-or810-auto-census-none-s0-300', 'lp-or810-corrected-full-auto-s0-300', 'invalid-old', 'clean']
            for i, label in enumerate(labels):
                db.execute('INSERT INTO runs VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)',
                           (i, label, label, 'date', 'commit', 'highs-bilevel', 'pin', 'inputs',
                            '["-r","lp-lp"]', '{}', 'invalid' if label == 'invalid-old' else '',
                            'results', 'retained notes', 300, 3, 1))
                db.execute('INSERT INTO instance_results VALUES(?,?,?,?,?,?,?)', (i, 'case', 'Optimal', 10., 10., 1., 0.))
            db.commit()
            db.close()
            report = collect({'records': [{'stem': 'case'}]}, [path],
                             excluded_prefix=('lp-or810-auto-census-', 'lp-or810-corrected-full-'))
            self.assertEqual([v['label'] for v in report['references']['case']], ['clean'])
            self.assertEqual(len(report['rejected']), 3)
            self.assertTrue(all(v['primal'] == 10. and v['notes'] == 'retained notes' for v in report['rejected']))

    def test_controller_gate_runs_before_any_metadata_log_or_database_access(self):
        with tempfile.TemporaryDirectory() as d:
            c = Path(d)
            argv = ['finish', '--campaign', str(c), '--solver-repo', str(c), '--validation', str(c/'missing.json'), '--once']
            with patch.object(sys, 'argv', argv), patch.object(controller, 'active_processes', return_value=[]), \
                 patch.object(controller.os, 'getloadavg', return_value=(0., 0., 0.)), \
                 patch.object(controller, 'metadata') as metadata, patch.object(controller, 'collect_references') as collect_refs:
                with self.assertRaisesRegex(SystemExit, 'gate closed'):
                    controller.main()
            metadata.assert_not_called()
            collect_refs.assert_not_called()
            self.assertFalse((c/'paired-audit').exists())

    def test_actual_corrected_runner_detection_handles_python_flags(self):
        with tempfile.TemporaryDirectory() as d:
            proc = Path(d)
            for pid, words in [(900001, ['/usr/bin/python3', '-B', '-X', 'dev', '/task/run_or810_corrected_full.py']),
                               (900002, ['/bin/bash', '-c', 'python3 run_or810_corrected_full.py']),
                               (900003, ['/usr/bin/python3', '-u', '/task/finish_corrected_or810.py'])]:
                path = proc/str(pid)
                path.mkdir()
                (path/'cmdline').write_bytes(('\0'.join(words)+'\0').encode())
            self.assertEqual([v['pid'] for v in controller.active_processes(proc)], [900001])

    def test_metadata_failure_salvage_persists_all_records_and_blocks_audit(self):
        with tempfile.TemporaryDirectory() as d:
            root, names_items = Path(d), cohort()
            names, items = names_items
            save(root/'inventory.json', {'records': items})
            save(root/'recorded-references.json', {'references': {n: [] for n in names}})
            plan = {'family': 'test', 'instances': 'inputs', 'inventory': str(root/'inventory.json'),
                    'evaluation': str(root), 'common': {}, 'variants': {'none': {}, 'auto': {}}}
            row = dict(status='Optimal', time=2., primal=10., dual=10., complete=True, gap_pct=0., flags=[])
            with patch.object(analysis.original.audit, 'load_parser', return_value=None), \
                 patch.object(analysis.original, 'parse_case', side_effect=lambda *a: copy.deepcopy(row)):
                controller.salvage_records(plan, {'pin': '/synthetic/pin', 'source_commit': 'new'}, root,
                                           {'exit_code': 1, 'error': 'synthetic metadata failure'})
            report = json.loads((root/'analysis.json').read_text())
            self.assertEqual(report['integrity']['retained_records'], 1620)
            self.assertEqual(report['integrity']['paired_cases_checked'], 810)
            self.assertFalse(report['integrity']['finalization_allowed'])
            self.assertIn('synthetic metadata failure', report['integrity']['flags'][0])

    def test_archive_keeps_all1620_quiet_logs_and_quarantine_without_binaries(self):
        with tempfile.TemporaryDirectory() as d:
            parent, names_items = Path(d), cohort()
            names, _ = names_items
            c, e, pin, meta, out = [parent/n for n in ('corrected', 'evaluation', 'pin', 'prospective', 'output')]
            for directory in (c, e, pin, meta, out):
                directory.mkdir()
            (e/'compare_runs.py').write_text('# synthetic parser')
            plan = {'evaluation': str(e)}
            execution = {'pin': str(pin), 'run_names': {'none': 'none-run', 'auto': 'auto-run'}}
            for run in execution['run_names'].values():
                directory = e/'results'/run
                directory.mkdir(parents=True)
                for name in names:
                    (directory/(name+'.log')).write_text('Status Infeasible\nwall time: 1.0s\n')
                save(directory/'params.json', {})
            for name in ('plan.json', 'freeze.json'):
                save(meta/name, {})
            (meta/'README.md').write_text('synthetic')
            for name in ('execution-freeze.json', 'paired-campaign-complete.txt'):
                (c/name).write_text('synthetic')
            for name in ('or810-input-manifests.json', 'full-or-inventory.json', 'or35-reference-intervals.json',
                         'or810-auto-census-plan.json', 'full-or-profiles-review.json'):
                save(parent/name, {})
            q = parent/'preserved'
            q.mkdir()
            artifact = q/'original-evidence.tar.gz'
            artifact.write_bytes(b'synthetic old archive')
            save(parent/'or810-auto-census-quarantine-review.json', {'artifacts_sha256': {
                'preserved/original-evidence.tar.gz': controller.digest(artifact)}})
            validation = parent/'validation.json'
            save(validation, {})
            execution['validation_sha256'] = controller.digest(validation)
            for name in ('manifest.json', 'native-source-sha256.json'):
                save(pin/name, {})
            for name in ('highs-bilevel.git-commit', 'PROVENANCE.txt', 'HConfig.h', 'ldd.txt'):
                (pin/name).write_text('synthetic')
            result = controller.archive(c, parent, meta, out, plan, execution, validation)
            self.assertTrue(result['complete_1620_log_archive'])
            with tarfile.open(result['path']) as tar:
                members = tar.getnames()
                self.assertEqual(sum(n.startswith('results/') and n.endswith('.log') for n in members), 1620)
                self.assertTrue(any(n.startswith('quarantined-original/') for n in members))
                self.assertIn('pin-metadata/PROVENANCE.txt', members)
                self.assertIn('pin-metadata/HConfig.h', members)
                self.assertFalse(any(n.endswith(('.db', '.so', '.real')) for n in members))


if __name__ == '__main__':
    unittest.main()
