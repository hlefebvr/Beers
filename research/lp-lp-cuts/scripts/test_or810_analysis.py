#!/usr/bin/env python3
"""Small synthetic controls; never open active campaign logs or launch solvers."""
import copy
import json
import math
import sys
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

import analyze_or810_plan as analysis
import collect_or_references as references
import finish_or810_campaign as controller


def reference_database(path):
    db = sqlite3.connect(path)
    db.executescript(
        "CREATE TABLE runs(id integer,label,dirname,date,git_commit,solver,solver_path,instance_dir,solver_args,env_knobs,tags,results_dir,notes,time_limit,jobs,solver_threads); "
        "CREATE TABLE instance_results(run_id,instance,status,primal,dual,time_s,gap_pct);")
    return db


class AnalysisControls(unittest.TestCase):
    def test_diagnostic_reason_and_density_delivery(self):
        rows = analysis.frozen.diagnostic_rows('[density-resource-price-bound] matched=1 added=29 reason=valid exact cap certificate\n', analysis.TAGS['density'])
        self.assertEqual(rows, [{'matched': '1', 'added': '29', 'reason': 'valid exact cap certificate'}])

    def test_parser_failure_keeps_diagnostics_and_evidence(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            (p/'params.json').write_text('{}')
            (p/'case.log').write_text('[density-resource-price-bound] matched=1 added=4 reason=certificate\nNumerical failure\nwall time: 2.0s\nexit code: 1\n')
            def fail(path):
                raise ValueError('synthetic malformed main report')
            r = analysis.parse_case(p, 'case', fail)
            self.assertEqual(r['density_added'], 4)
            self.assertTrue(r['log_sha256'])
            self.assertTrue(r['numerical_evidence'])
            self.assertTrue(any('parser failed' in f for f in r['flags']))

    def test_numeric_dominance_text_is_not_nan(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            (p/'params.json').write_text('{}')
            (p/'case.log').write_text('Dominance count: 4\n  Timing  2.0s\nwall time: 2.1s\nexit code: 0\n')
            r = analysis.parse_case(p, 'case', lambda path: dict(status='Optimal', time=2., primal=10., dual=10.))
            self.assertEqual(r['numerical_evidence'], [])
            self.assertEqual(r['flags'], [])

    def test_missing_log_retained(self):
        with tempfile.TemporaryDirectory() as d:
            r = analysis.parse_case(Path(d), 'missing', lambda path: {})
            self.assertIsNone(r['status'])
            self.assertTrue(r['flags'])

    def test_full810_cross_guard_keeps_every_name(self):
        names = [f'case{i:03d}' for i in range(810)]
        r = dict(status='Optimal', time=2., primal=10., dual=10., complete=True, gap_pct=0.)
        left = {'params': [dict(solver='pin', git_commit='frozen')], 'records': {n: copy.deepcopy(r) for n in names}}
        right = copy.deepcopy(left)
        right['records'][names[-1]]['dual'] = 11.
        result = analysis.compare(left, right, names)
        self.assertEqual(result['paired_names_checked'], 810)
        self.assertEqual(len(result['common_solved']), 810)
        self.assertEqual(len(result['gap_pairs']), 810)
        self.assertTrue(any(names[-1] in f for f in result['pair_flags']))

    def test_time_limited_feasible_against_infeasible(self):
        a = {'params': [dict(solver='pin', git_commit='frozen')], 'records': {'x': dict(status='Time limit reached', time=300., primal=10., dual=9., complete=True, gap_pct=10.)}}
        b = copy.deepcopy(a)
        b['records']['x'].update(status='Infeasible', primal=None, dual=None)
        self.assertTrue(analysis.compare(a, b, ['x'])['pair_flags'])

    def test_lp_lp_requires_explicit_metadata(self):
        self.assertTrue(references.lp_lp('["-r","lp-lp"]'))
        self.assertFalse(references.lp_lp('["-r","mip-lp"]'))
        self.assertFalse(references.lp_lp('[]'))
        self.assertFalse(references.lp_lp('malformed'))

    def test_reference_rejections_and_holes_survive(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/'runs.db'
            db = reference_database(path)
            for i, relax in [(1, 'lp-lp'), (2, 'mip-lp')]:
                db.execute('INSERT INTO runs VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)', (i, 'r'+str(i), 'r'+str(i), 'date', 'hash', 'sos1_kkt', 'pin', 'instances', json.dumps(['-r', relax]), '{}', 'cplex', 'results', 'recorded study', 300, 3, 1))
                db.execute('INSERT INTO instance_results VALUES(?,?,?,?,?,?,?)', (i, 'x', 'Time limit reached', 10., 9., 300., 10.))
            db.commit()
            db.close()
            report = references.collect({'records': [{'stem': 'x'}, {'stem': 'y'}]}, [path])
            self.assertEqual(len(report['references']['x']), 1)
            self.assertEqual(len(report['rejected']), 1)
            self.assertEqual(report['missing_any_evidence'], ['y'])

    def test_nonfinite_reference_endpoints_are_serializable_with_provenance(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/'runs.db'
            db = reference_database(path)
            db.execute('INSERT INTO runs VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)',
                       (1, 'ref', 'ref', 'date', 'hash', 'sos1_kkt', 'pin', 'instances',
                        '["-r","lp-lp"]', '{}', 'cplex', 'results', '', 300, 3, 1))
            db.execute('INSERT INTO instance_results VALUES(?,?,?,?,?,?,?)',
                       (1, 'x', 'Time limit reached', float('inf'), 9., 300., float('inf')))
            db.commit()
            db.close()
            report = references.collect({'records': [{'stem': 'x'}]}, [path])
            row = report['references']['x'][0]
            self.assertIsNone(row['primal'])
            self.assertIsNone(row['gap_pct'])
            self.assertEqual(row['dual'], 9.)
            self.assertEqual(row['nonfinite_numeric_provenance']['primal']['sqlite_value_repr'], 'inf')
            self.assertTrue(report['coverage']['x']['finite_lower'])
            self.assertFalse(report['coverage']['x']['finite_upper'])
            json.dumps(report, allow_nan=False)
            nan = references.normalize_numeric_fields({'primal': float('nan'), 'dual': 9.})
            self.assertIsNone(nan['primal'])
            self.assertEqual(nan['nonfinite_numeric_provenance']['primal']['sqlite_value_repr'], 'nan')

    def test_explicit_invalid_tag_excludes_all_endpoints_but_retains_provenance(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/'runs.db'
            db = reference_database(path)
            for i, tags, objective in [(1, 'baseline, invalid', 20.),
                                       (2, 'INVALID,old', 30.),
                                       (3, 'invalidated-experiment', 10.)]:
                db.execute('INSERT INTO runs VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)',
                           (i, 'ref'+str(i), 'ref'+str(i), 'date', 'hash', 'highs-bilevel',
                            'pin', 'instances', '["-r","lp-lp"]', '{}', tags, 'results',
                            'Historical curation remains available', 300, 3, 1))
                db.execute('INSERT INTO instance_results VALUES(?,?,?,?,?,?,?)',
                           (i, 'x', 'Optimal', objective, objective, 2., 0.))
            db.commit()
            db.close()
            report = references.collect({'records': [{'stem': 'x'}]}, [path])
            self.assertEqual([r['label'] for r in report['references']['x']], ['ref3'])
            self.assertEqual(len(report['rejected']), 2)
            self.assertEqual(report['invalid_tagged_evidence']['run_labels'], ['ref1', 'ref2'])
            self.assertEqual(report['invalid_tagged_evidence']['rejected_rows'], 2)
            for row in report['rejected']:
                self.assertIn('explicitly tagged invalid', row['rejection'])
                self.assertEqual(row['notes'], 'Historical curation remains available')
                self.assertEqual(row['database'], str(path))
                self.assertIsNotNone(row['primal'])
                self.assertIsNotNone(row['dual'])
            self.assertEqual(report['missing_any_evidence'], [])
            self.assertFalse(report['finalization_blocked'])

    def test_unavailable_and_bad_schema_databases_keep_coverage(self):
        with tempfile.TemporaryDirectory() as d:
            missing, empty = Path(d)/'missing.db', Path(d)/'empty.db'
            sqlite3.connect(empty).close()
            report = references.collect({'records': [{'stem': 'x'}]}, [missing, empty])
            self.assertEqual(len(report['collection_errors']), 2)
            self.assertEqual(report['missing_any_evidence'], ['x'])
            self.assertTrue(report['finalization_blocked'])
            self.assertFalse(missing.exists())
            json.dumps(report, allow_nan=False)

    def test_invalid_times_keep_raw_records_and_all_pair_checks_when_written(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            (p/'params.json').write_text('{}')
            names = ['negative', 'string', 'nan']
            times = [-20., 'clock error', float('nan')]
            right = {'params': [dict(solver='pin', git_commit='frozen')], 'records': {}}
            for n, t in zip(names, times):
                (p/(n+'.log')).write_text('  Timing  2.0s\nwall time: 2.1s\nexit code: 0\n')
                record = analysis.parse_case(p, n, lambda path, t=t: dict(status='Optimal', time=t, primal=10., dual=10.))
                self.assertTrue(any('invalid/missing solver time' in f for f in record['flags']))
                right['records'][n] = record
            left = copy.deepcopy(right)
            for r in left['records'].values():
                r['time'] = 2.
            right['records']['nan']['dual'] = 11.
            result = analysis.compare(left, right, names)
            self.assertEqual(result['common_solved'], [])
            self.assertEqual(result['paired_names_checked'], 3)
            self.assertTrue(any('nan: one run' in f for f in result['pair_flags']))
            self.assertTrue(math.isnan(right['records']['nan']['time']))
            output = p/'analysis.json'
            analysis.write(output, {'runs': [left, right], 'pairs': result})
            saved = json.loads(output.read_text())
            self.assertEqual(sum(len(v['records']) for v in saved['runs']), 6)
            self.assertEqual(saved['runs'][1]['records']['negative']['time'], -20.)
            self.assertEqual(saved['runs'][1]['records']['string']['time'], 'clock error')
            self.assertEqual(saved['runs'][1]['records']['nan']['time'], 'nan')
            self.assertTrue(all(r['status'] == 'Optimal' for r in saved['runs'][1]['records'].values()))

    def test_flags_aware_process_detection_ignores_shell_and_own_controller(self):
        with tempfile.TemporaryDirectory() as d:
            proc = Path(d)
            commands = [
                ['/usr/bin/python3', '-u', '/task/run-frozen-campaign.py', 'or810-auto-census'],
                ['/usr/bin/python3', '-B', '-X', 'dev', '/task/run_benchmark.py', 'run'],
                ['/usr/bin/python3', '-m', 'run_benchmark', 'run'],
                ['/bin/bash', '-c', 'python3 -u run_benchmark.py run'],
                ['/usr/bin/python3', '-c', 'print("run_benchmark.py")'],
                ['/usr/bin/python3', '-u', '/task/finish-or810-auto-census.py'],
                ['/usr/bin/python3', '-W', 'ignore', '--', '/task/run_benchmark.py'],
            ]
            for i, words in enumerate(commands, 900000):
                directory = proc/str(i)
                directory.mkdir()
                (directory/'cmdline').write_bytes(('\0'.join(words)+'\0').encode())
            self.assertCountEqual([r['pid'] for r in controller.active_measurement_processes(proc)],
                             [900000, 900001, 900002, 900006])

    def test_collector_process_and_database_plan_errors_still_attempt_archive(self):
        with tempfile.TemporaryDirectory() as d:
            c = Path(d)
            (c/'full-or-inventory.json').write_text(json.dumps({'records': [{'stem': 'x'}]}))
            (c/'or810-auto-census-plan.json').write_text(json.dumps({'plan': [['family', 'none', 'or810', 0, 3], ['family', 'auto', 'or810', 0, 3]]}))
            calls = []
            def stage(command, **kwargs):
                calls.append(command)
                if len(calls) == 2:
                    report = json.loads((c/'or810-auto-census-analysis/recorded-references.json').read_text())
                    self.assertTrue(report['collection_errors'])
                    self.assertEqual(report['references'], {'x': []})
                return type('Result', (), {'returncode': 1})()
            with patch.object(sys, 'argv', ['controller', '--campaign', str(c), '--solver-repo', str(c)]), \
                 patch.object(controller, 'wait_until_ready'), \
                 patch.object(controller.subprocess, 'run', side_effect=stage), \
                 patch.object(controller, 'database_plan', side_effect=sqlite3.OperationalError('synthetic unavailable database')), \
                 patch.object(controller, 'archive', return_value={'complete_1620_log_archive': True}) as archive:
                self.assertEqual(controller.main(), 1)
            self.assertEqual(len(calls), 2)
            archive.assert_called_once()
            review = json.loads((c/'or810-auto-census-analysis/finalization-review.json').read_text())
            self.assertTrue(review['database_review_required'])
            self.assertIn('synthetic unavailable', review['database']['error'])
            self.assertTrue((c/'or810-auto-census-REVIEW-REQUIRED.txt').is_file())
            self.assertFalse(json.loads((c/'or810-auto-census-analysis/postprocess-complete.json').read_text())['audit_clear'])

    def test_main_writes_all1620_records_before_reference_and_clock_flag_exit(self):
        with tempfile.TemporaryDirectory() as d:
            c = Path(d)
            pin = c/'pin'
            pin.mkdir()
            def save(path, value):
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(json.dumps(value))
            names = [f'OR1x100-0.25_{i}.dat-0' for i in range(810)]
            inventory = {'records': [{'stem': n, 'raw_resource_count_estimate_aux_constraints_minus_vars': 1,
                                      'follower_items_from_aux_numvars': 100} for n in names]}
            save(c/'full-or-inventory.json', inventory)
            plan = {'pin': str(pin), 'common': {}, 'variants': {'none': {}, 'auto': {}},
                    'plan': [['family', arm, 'or810', 0, 3] for arm in ['none', 'auto']]}
            save(c/'or810-auto-census-plan.json', plan)
            save(c/'or810-input-manifests.json', {})
            save(c/'full-or-profiles-review.json', {})
            save(c/'or35-reference-intervals.json', {})
            save(pin/'manifest.json', {})
            save(pin/'native-source-sha256.json', {})
            (pin/'highs-bilevel.git-commit').write_text('pinned')
            freeze = {key: analysis.digest(c/name) for key, name in [
                ('plan_sha256', 'or810-auto-census-plan.json'), ('inventory_sha256', 'full-or-inventory.json'),
                ('input_manifest_sha256', 'or810-input-manifests.json'), ('profile_review_sha256', 'full-or-profiles-review.json')]}
            freeze['preflight_count'] = 12
            save(c/'or810-auto-census-freeze.json', freeze)
            known = ['2AP05-1', 'weish10.dat-100', 'rndgraph-80_3-3-3_002', 'interdiction35-6', 'K5030W09.KNP', 'sorrell3_0_100']
            save(c/'or810-auto-census-preflight/summary.json', [
                {'arm': arm, 'seed': 0, 'instance': n, 'passed': True} for arm in ['none', 'auto'] for n in known])
            e = c/'evaluation-worktree'
            e.mkdir()
            (e/'compare_runs.py').write_text('# synthetic parser provenance')
            for arm in ['none', 'auto']:
                save(e/'results'/f'lp-family-{arm}-s0-300'/'params.json',
                     {'solver': str(pin/'highs-bilevel'), 'git_commit': 'pinned', 'time_limit': 300,
                      'jobs': 3, 'solver_threads': 1, 'solver_args': ['-r', 'lp-lp', '-t', '300', '-j', '1', '--seed', '0'], 'env_knobs': {}})
            refs = references.collect(inventory, [])
            refs['collection_errors'] = [{'error': 'synthetic reference database unavailable'}]
            refs['finalization_blocked'] = True
            save(c/'refs.json', refs)
            bad = dict(zip(names[:3], [-20., 'clock error', float('nan')]))
            def record(directory, name, parser):
                return {'status': 'Optimal', 'time': bad.get(name, 2.), 'primal': 10., 'dual': 10.,
                        'complete': True, 'gap_pct': 0., 'flags': ['synthetic invalid clock'] if name in bad else []}
            output = c/'output'
            with patch.object(sys, 'argv', ['analysis', '--campaign', str(c), '--solver-repo', str(c),
                                           '--references', str(c/'refs.json'), '--output', str(output)]), \
                 patch.object(analysis.audit, 'load_parser', return_value=lambda path: {}), \
                 patch.object(analysis, 'parse_case', side_effect=record), patch('builtins.print'):
                self.assertEqual(analysis.main(), 1)
            saved = json.loads((output/'analysis.json').read_text())
            self.assertEqual(sum(len(v['records']) for v in saved['runs'].values()), 1620)
            self.assertEqual(saved['integrity']['paired_cases_checked'], 810)
            self.assertFalse(saved['integrity']['finalization_allowed'])
            self.assertTrue(any('synthetic reference database unavailable' in f for f in saved['integrity']['flags']))
            for run in saved['runs'].values():
                self.assertEqual(run['records'][names[0]]['time'], -20.)
                self.assertEqual(run['records'][names[1]]['time'], 'clock error')
                self.assertEqual(run['records'][names[2]]['time'], 'nan')
            self.assertTrue((output/'flags.json').is_file())
            self.assertTrue((output/'per-instance-table.md').is_file())


if __name__ == '__main__':
    unittest.main()
