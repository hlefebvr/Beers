from dataclasses import replace
import unittest

import numpy as np
from numpy.testing import assert_allclose

from bilevel_cuts.basis_cuts import basis_region_cut
from bilevel_cuts.instances import hand_example, random_instance
from bilevel_cuts.oracle import max_cut_violation


class BasisRegionTests(unittest.TestCase):
    def test_local_tent_policy_and_global_kink(self):
        problem = hand_example()
        cut = basis_region_cut(problem, [0.2, 1.5], [0.0], [0.4])
        self.assertIsNotNone(cut)
        assert_allclose(cut.alpha, [1.0, 1.0])
        self.assertAlmostEqual(cut.beta, 1.0)
        assert_allclose(cut.metadata["K"], [[-1.0]])
        self.assertLessEqual(max_cut_violation(problem, cut.alpha, cut.beta,
                                               [0.0], [0.4]).value, 1e-9)
        self.assertIsNone(basis_region_cut(problem, [0.2, 1.5]))
        self.assertIsNone(basis_region_cut(problem, [0.5, 1.5]))

    def test_small_crossing_is_not_hidden_by_active_tolerance(self):
        # The proposed left policy violates the second branch by 2e-10.
        # An active-row tolerance of 1e-6 must not certify this whole box.
        problem = hand_example()
        cut = basis_region_cut(problem, [0.2, 1.0], [0.0], [0.5000000001],
                                tolerance=1e-6)
        self.assertIsNone(cut)

    def test_fixed_box_and_zero_objective_ties(self):
        problem = replace(hand_example(), d=np.zeros(1))
        cut = basis_region_cut(problem, [0.2, 1.5], [0.2], [0.2])
        self.assertIsNotNone(cut)
        assert_allclose(cut.alpha, [0.0, 0.0])
        self.assertAlmostEqual(cut.beta, 0.0)
        self.assertLessEqual(max_cut_violation(problem, cut.alpha, cut.beta).value, 1e-12)

    def test_random_validity_and_exact_value_on_fixed_box(self):
        found = 0
        for seed in range(30):
            problem = random_instance(seed, n_x=1 + seed % 3,
                                       n_y=1 + seed // 10)
            x = np.zeros(problem.n_x)
            point = np.r_[x, np.zeros(problem.n_y)]
            for radius in (0.0, 0.02):
                lo, hi = x - radius, x + radius
                cut = basis_region_cut(problem, point, lo, hi)
                if cut is None:
                    continue
                found += 1
                check = max_cut_violation(problem, cut.alpha, cut.beta, lo, hi)
                self.assertLessEqual(check.value, 1e-7)
                if radius == 0.0:
                    follower = problem.follower(x)
                    self.assertAlmostEqual(float(cut.alpha[problem.n_x:] @ follower.x),
                                           cut.beta - cut.alpha[:problem.n_x] @ x, places=8)
        self.assertGreater(found, 25)

    def test_objective_and_input_row_scale_invariance(self):
        base = hand_example()
        for objective_scale in (1e-12, 1.0, 1e12):
            for row_scale in (1e-10, 1.0, 1e10):
                problem = replace(base, A=base.A * row_scale,
                                   B=base.B * row_scale, b=base.b * row_scale,
                                   d=base.d * objective_scale)
                cut = basis_region_cut(problem, [0.2, 1.5], [0.0], [0.4])
                self.assertIsNotNone(cut)
                assert_allclose(cut.alpha, [1.0, 1.0])
                self.assertAlmostEqual(cut.beta, 1.0)
                self.assertLessEqual(max_cut_violation(problem, cut.alpha, cut.beta,
                                                       [0.0], [0.4]).value, 1e-9)

    def test_unbounded_or_empty_box_is_refused(self):
        base = hand_example()
        self.assertIsNone(basis_region_cut(base, [0.5, 1.0], [0.9], [0.1]))
        unbounded = replace(base, x_lower=[-np.inf])
        self.assertIsNone(basis_region_cut(unbounded, [0.5, 1.0]))


if __name__ == "__main__":
    unittest.main()
