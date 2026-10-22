import unittest
from unittest.mock import patch

import numpy as np
from scipy.optimize import OptimizeResult
from scipy.sparse import csr_matrix

from bilevel_cuts.regularization import refine_certificate_lp


class RegularizationTests(unittest.TestCase):
    def degenerate_case(self):
        primary = OptimizeResult(success=True, status=0, fun=1.,
                                 x=np.array([1., 1000., -1000.]))
        kwargs = dict(objective=[1., 0., 0.],
                      A_ub=csr_matrix([[-1., 0., 0.]]), b_ub=[-1.],
                      A_eq=csr_matrix([[0., 1., 1.]]), b_eq=[0.],
                      bounds=[(0., 2.), (None, None), (None, None)],
                      alpha_matrix=csr_matrix([[0., 1., 0.], [0., 0., 1.]]),
                      alpha_offset=[0., 0.], beta_vector=[1., 0., 0.])
        return primary, kwargs

    def test_small_output_cut_preserves_primary_value_constraints_and_bounds(self):
        primary, kwargs = self.degenerate_case()
        result = refine_certificate_lp(primary, **kwargs)
        self.assertTrue(result.success)
        self.assertTrue(result.refined)
        self.assertEqual(result.x.shape, (3,))
        self.assertAlmostEqual(result.fun, 1.)
        self.assertAlmostEqual(result.primary_optimum, 1.)
        self.assertAlmostEqual(result.cut_norm, 1.)
        np.testing.assert_allclose(result.x, [1., 0., 0.], atol=1e-8)
        np.testing.assert_array_equal(primary.x, [1., 1000., -1000.])

    def test_absolute_offset_and_broadcast_free_bounds(self):
        primary = OptimizeResult(success=True, fun=0., x=np.array([8.]))
        result = refine_certificate_lp(primary, [0.], None, None, None, None,
                                       (None, None), [[1.]], [3.], [0.])
        self.assertTrue(result.refined)
        self.assertAlmostEqual(result.x[0], -3.)
        self.assertAlmostEqual(result.cut_norm, 0.)
        self.assertAlmostEqual(result.fun, 0.)

    def test_primary_objective_sacrifice_is_explicitly_bounded(self):
        primary = OptimizeResult(success=True, fun=0., x=np.array([0., 1.]))
        result = refine_certificate_lp(
            primary, [1., 0.], [[-1., -1.]], [-1.], None, None,
            [(0., 1.), (0., 1.)], [[0., 1.]], [0.], [0., 0.],
            objective_tolerance=.1)
        self.assertTrue(result.refined)
        self.assertLessEqual(result.fun, .1 + 1e-9)
        self.assertAlmostEqual(result.fun, .1)
        self.assertAlmostEqual(result.cut_norm, .9)

    def test_failed_secondary_falls_back_without_mutating_primary(self):
        primary, kwargs = self.degenerate_case()
        with patch('bilevel_cuts.regularization.linprog',
                   return_value=OptimizeResult(success=False, status=4)):
            result = refine_certificate_lp(primary, **kwargs)
        self.assertFalse(result.refined)
        self.assertAlmostEqual(result.cut_norm, 2001.)
        self.assertAlmostEqual(result.fun, 1.)
        np.testing.assert_array_equal(result.x, primary.x)
        self.assertIsNot(result.x, primary.x)
        self.assertNotIn('refined', primary)

    def test_nominal_success_with_bad_feasibility_falls_back(self):
        primary, kwargs = self.degenerate_case()
        invalid = OptimizeResult(success=True, status=0, fun=0.,
                                 x=np.array([0., 0., 0., 0., 0., 0.]))
        with patch('bilevel_cuts.regularization.linprog', return_value=invalid):
            result = refine_certificate_lp(primary, **kwargs)
        self.assertFalse(result.refined)
        np.testing.assert_array_equal(result.x, primary.x)

    def test_failed_primary_is_not_resolved(self):
        primary, kwargs = self.degenerate_case()
        primary.success, primary.fun, primary.x = False, None, None
        with patch('bilevel_cuts.regularization.linprog') as solve:
            result = refine_certificate_lp(primary, **kwargs)
        solve.assert_not_called()
        self.assertFalse(result.refined)
        self.assertIsNone(result.x)

    def test_rejects_bad_shapes_and_negative_tolerance(self):
        primary, kwargs = self.degenerate_case()
        with self.assertRaises(ValueError):
            refine_certificate_lp(primary, **{**kwargs, 'objective_tolerance': -1.})
        with self.assertRaises(ValueError):
            refine_certificate_lp(primary, **{**kwargs, 'beta_vector': [1.]})


if __name__ == '__main__':
    unittest.main()
