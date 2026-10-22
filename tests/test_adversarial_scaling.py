"""Analytically checked scaling cases; validity does not depend on the oracle.

The tiny-row case previously yielded y<=-1, even though its unique follower
optimum is y=0. Absolute unnormalized certificate residuals were only 1e-10.
"""
import unittest

import numpy as np

from bilevel_cuts.model import BilevelProblem
from bilevel_cuts.cuts import (affine_response_cut, direction_cover_cuts,
                               relaxation)
from bilevel_cuts.direction_minorant import direction_minorant_cut
from bilevel_cuts.hinges import hinge_response_cuts
from bilevel_cuts.partition import split_response_cut
from bilevel_cuts.oracle import optimize_bilevel, max_cut_violation


def tiny_row_problem(scale=1e-10, objective_scale=1.):
    return BilevelProblem(
        A=np.zeros((3, 1)), B=[[scale], [1.], [-1.]],
        b=[0., -1., -1.], d=[objective_scale],
        x_lower=[0.], x_upper=[0.], C=np.zeros((0, 2)), h=[],
        c=[0., -1.], name='adversarial_tiny_binding_row')


class AdversarialScalingTests(unittest.TestCase):
    def valid_or_rejected(self, factory, point):
        # Rejection is safe for a research separator faced with conditioning
        # it cannot certify. Silently accepting an invalid cut is not.
        try:
            result = factory()
        except (ArithmeticError, ValueError):
            return
        cuts = result if isinstance(result, list) else [result]
        for cut in cuts:
            if cut is not None:
                self.assertLessEqual(cut.violation(point), 1e-7)

    def test_tiny_binding_row_follower_and_oracle_preserve_exact_optimum(self):
        for scale in (1e-12, 1e-10, 1., 1e10, 1e12):
            for objective_scale in (1e-12, 1., 1e12):
                with self.subTest(scale=scale, objective_scale=objective_scale):
                    p = tiny_row_problem(scale, objective_scale)
                    follower = p.follower([0.])
                    self.assertTrue(follower.success)
                    self.assertAlmostEqual(follower.x[0], 0., places=7)
                    self.assertAlmostEqual(follower.fun / objective_scale, 0., places=7)
                    result = optimize_bilevel(p)
                    self.assertTrue(result.success)
                    self.assertAlmostEqual(result.value, 0., places=7)
                    violation = max_cut_violation(p, [0., 1.], 0.)
                    self.assertAlmostEqual(violation.value, 0., places=7)

    def test_cover_cannot_omit_a_tiny_negative_blocker(self):
        for scale in (1e-12, 1e-10, 1., 1e10):
            with self.subTest(scale=scale):
                p = tiny_row_problem(scale)
                G, h = relaxation(p)
                self.valid_or_rejected(lambda: direction_cover_cuts(p, G, h), [0., 0.])
                # Deliberately incomplete caller support: recompute it or
                # reject the direction rather than trusting this certificate.
                self.valid_or_rejected(
                    lambda: direction_cover_cuts(p, G, h,
                        directions=[(np.array([-1.]), (1,))]), [0., 0.])

    def test_minorant_cannot_amplify_a_small_unnormalized_residual(self):
        for scale in (1e-12, 1e-10, 1., 1e10):
            with self.subTest(scale=scale):
                p = tiny_row_problem(scale)
                self.valid_or_rejected(lambda: direction_minorant_cut(
                    p, [0., .5], direction=[-1.]), [0., 0.])

    def test_nearly_tangent_direction_is_valid_or_rejected(self):
        # Every row has order-one norm. The small normalizer is geometric,
        # so central row normalization alone cannot resolve this case.
        eps = 1e-10
        p = BilevelProblem(
            A=np.zeros((5, 1)),
            B=[[0., -1.], [1., 0.], [eps, 1.], [-1., 0.], [0., 1.]],
            b=[0., -1., 0., -1., -1.], d=[1., 0.],
            x_lower=[0.], x_upper=[0.], C=np.zeros((0, 3)), h=[],
            c=[0., -1., 0.], name='adversarial_nearly_tangent_direction')
        # y2<=0 and eps*y1+y2>=0 imply y1>=0. The unique optimum is (0,0).
        self.valid_or_rejected(lambda: direction_minorant_cut(
            p, [0., .5, 0.], direction=[-1., eps]), [0., 0., 0.])

    def test_response_families_cannot_drop_a_scaled_binding_row(self):
        for scale in (1e-12, 1e-10, 1., 1e10):
            with self.subTest(scale=scale):
                p = tiny_row_problem(scale)
                z = [0., .5]
                self.valid_or_rejected(lambda: affine_response_cut(p, z), [0., 0.])
                self.valid_or_rejected(lambda: hinge_response_cuts(
                    p, z, [1., 0.]), [0., 0.])
                self.valid_or_rejected(lambda: split_response_cut(
                    p, z, [1., 0.]), [0., 0.])

    def test_empty_split_cell_is_safe_for_both_response_families(self):
        p = tiny_row_problem(1.)
        for beta in (-1., 1.):
            with self.subTest(beta=beta):
                self.valid_or_rejected(lambda: hinge_response_cuts(
                    p, [0., .5], [0., 0.], beta), [0., 0.])
                self.valid_or_rejected(lambda: split_response_cut(
                    p, [0., .5], [0., 0.], beta), [0., 0.])


if __name__ == '__main__':
    unittest.main()
