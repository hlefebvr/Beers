"""Nonvacuous checks for numerical failure/rejection accounting."""
import unittest
from unittest.mock import patch
import numpy as np
from bilevel_cuts.cuts import Cut,solve_relaxation
from bilevel_cuts.examples import coupled_tent
from bilevel_cuts.oracle import enumerate_regions
from experiments.benchmark import run_method


class BenchmarkSafetyTests(unittest.TestCase):
    def test_baseline_failure_preserves_a_valid_fallback_bound(self):
        p=coupled_tent()
        with patch('experiments.benchmark.solve_kkt_relaxation',side_effect=ValueError('injected failure')):
            result=run_method(p,'triangle',None,None,enumerate_regions(p),2)
        self.assertEqual(len(result['lp_failures']),1)
        self.assertAlmostEqual(result['bound'],solve_relaxation(p).fun)
        self.assertEqual(result['cuts'],0)

    def test_invalid_cut_is_detected_and_never_applied(self):
        p=coupled_tent()
        invalid=Cut(np.zeros(len(p.c)),-1.,'deliberately_invalid')
        with patch('experiments.benchmark.vertex_envelope_cut',return_value=invalid):
            result=run_method(p,'value',None,None,enumerate_regions(p),2)
        self.assertEqual(result['cuts'],0)
        self.assertEqual(len(result['numerical_rejections']),1)
        self.assertAlmostEqual(result['bound'],solve_relaxation(p).fun)


if __name__=='__main__':
    unittest.main()
