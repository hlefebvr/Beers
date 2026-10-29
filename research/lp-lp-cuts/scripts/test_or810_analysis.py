#!/usr/bin/env python3
"""Small synthetic controls; never open active campaign logs or launch solvers."""
import copy
import json
from pathlib import Path
import sqlite3
import tempfile
import unittest

import analyze_or810_plan as analysis
import collect_or_references as references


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
            db = sqlite3.connect(path)
            db.executescript('CREATE TABLE runs(id integer,label,dirname,date,git_commit,solver,solver_path,instance_dir,solver_args,env_knobs,tags,results_dir,notes,time_limit,jobs,solver_threads); CREATE TABLE instance_results(run_id,instance,status,primal,dual,time_s,gap_pct);')
            for i, relax in [(1, 'lp-lp'), (2, 'mip-lp')]:
                db.execute('INSERT INTO runs VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)', (i, 'r'+str(i), 'r'+str(i), 'date', 'hash', 'sos1_kkt', 'pin', 'instances', json.dumps(['-r', relax]), '{}', 'cplex', 'results', 'recorded study', 300, 3, 1))
                db.execute('INSERT INTO instance_results VALUES(?,?,?,?,?,?,?)', (i, 'x', 'Time limit reached', 10., 9., 300., 10.))
            db.commit()
            db.close()
            report = references.collect({'records': [{'stem': 'x'}, {'stem': 'y'}]}, [path])
            self.assertEqual(len(report['references']['x']), 1)
            self.assertEqual(len(report['rejected']), 1)
            self.assertEqual(report['missing_any_evidence'], ['y'])


if __name__ == '__main__':
    unittest.main()
