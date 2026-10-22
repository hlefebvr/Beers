import unittest

import numpy as np
from numpy.testing import assert_allclose

from bilevel_cuts.instances import hand_example, random_instance, small_instances
from bilevel_cuts.model import BilevelProblem
from bilevel_cuts.oracle import enumerate_regions, max_cut_violation, optimize_bilevel
from bilevel_cuts.baselines import solve_kkt_relaxation
from bilevel_cuts.cuts import solve_relaxation


class OracleTests(unittest.TestCase):
    def test_hand_example(self):
        problem = hand_example()
        result = optimize_bilevel(problem)
        self.assertTrue(result.success)
        self.assertAlmostEqual(result.value, 0.5)
        assert_allclose(result.x, [0.5])
        assert_allclose(result.y, [0.5])
        valid = max_cut_violation(problem, [0.0, -1.0], -0.5)
        self.assertLessEqual(valid.value, 1e-8)
        invalid = max_cut_violation(problem, [0.0, 1.0], 0.75)
        self.assertAlmostEqual(invalid.value, 0.25)

    def test_local_bounds_intersect_global_box(self):
        problem = hand_example()
        result = optimize_bilevel(problem, x_lower=[0.8])
        self.assertAlmostEqual(result.value, 0.8)
        assert_allclose(result.x, [0.8])
        empty = max_cut_violation(problem, [1.0, 0.0], 0.0, x_lower=[2.0])
        self.assertEqual(empty.status, "infeasible")
        self.assertEqual(empty.value, -np.inf)

    def test_affine_region_dual_certificates(self):
        problem = hand_example()
        for region in enumerate_regions(problem):
            assert_allclose(problem.B.T @ region.dual, problem.d, atol=1e-10)
            self.assertGreaterEqual(np.min(region.dual), 0.0)
            for x in [np.array([0.1]), np.array([0.5]), np.array([0.9])]:
                if np.all(region.G @ x <= region.h + 1e-9):
                    y = region.y(x)
                    self.assertAlmostEqual(float(problem.d @ y), problem.follower(x).fun)

    def test_tied_follower_upper_constraint_selects_nonvertex(self):
        # Neither follower vertex y=0 nor y=1 satisfies y=0.5.  An oracle
        # that enumerates only affine follower vertices misses this set.
        problem = BilevelProblem(
            A=np.zeros((2, 1)), B=np.array([[1.0], [-1.0]]),
            b=np.array([0.0, -1.0]), d=np.array([0.0]),
            x_lower=np.array([0.0]), x_upper=np.array([1.0]),
            C=np.array([[0.0, 1.0], [0.0, -1.0]]),
            h=np.array([0.5, -0.5]), c=np.array([-1.0, 1.0]))
        result = optimize_bilevel(problem)
        self.assertTrue(result.success)
        self.assertAlmostEqual(result.value, -0.5)
        assert_allclose(result.y, [0.5])
        for strong in (False, True):
            baseline = solve_kkt_relaxation(problem, strong_duality=strong)
            self.assertTrue(baseline.success)
            self.assertAlmostEqual(baseline.fun, result.value)

    def test_partial_tie_uses_only_positive_dual_support(self):
        problem = BilevelProblem(
            A=np.zeros((4, 1)),
            B=np.array([[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]]),
            b=np.array([0.0, -1.0, 0.0, -1.0]), d=np.array([1.0, 0.0]),
            x_lower=np.array([0.0]), x_upper=np.array([1.0]),
            C=np.array([[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]]),
            h=np.array([0.4, -0.4]), c=np.array([0.0, 0.0, -1.0]))
        result = optimize_bilevel(problem)
        assert_allclose(result.y, [0.0, 0.4])
        self.assertAlmostEqual(result.value, -0.4)
        for strong in (False, True):
            baseline = solve_kkt_relaxation(problem, strong_duality=strong)
            self.assertTrue(baseline.success)
            self.assertLessEqual(baseline.fun, result.value + 1e-8)

    def test_random_optima_match_independent_fixed_x_follower(self):
        for problem in small_instances(range(12)):
            with self.subTest(problem=problem.name):
                result = optimize_bilevel(problem)
                self.assertTrue(result.success)
                follower = problem.follower(result.x)
                self.assertTrue(follower.success)
                self.assertAlmostEqual(problem.d @ result.y, follower.fun, places=7)
                self.assertGreaterEqual(np.min(problem.follower_slack(result.x, result.y)), -1e-7)
                if len(problem.h):
                    self.assertLessEqual(np.max(problem.C @ np.r_[result.x, result.y] - problem.h), 1e-7)
                # A true leader optimum is itself a valid lower-bound cut.
                cut = max_cut_violation(problem, -problem.c, -result.value)
                self.assertAlmostEqual(cut.value, 0.0, places=7)

    def test_random_generation_is_deterministic(self):
        one, two = random_instance(7), random_instance(7)
        for field in ("A", "B", "b", "d", "C", "h", "c"):
            assert_allclose(getattr(one, field), getattr(two, field))

    def test_follower_has_free_variables(self):
        problem = BilevelProblem(
            A=np.zeros((2, 1)), B=np.array([[1.0], [-1.0]]),
            b=np.array([-2.0, 1.0]), d=np.array([1.0]),
            x_lower=np.array([0.0]), x_upper=np.array([1.0]),
            C=np.zeros((0, 2)), h=np.zeros(0), c=np.array([0.0, 1.0]))
        self.assertAlmostEqual(problem.follower([0.0]).fun, -2.0)
        self.assertAlmostEqual(optimize_bilevel(problem).value, -2.0)

    def test_shape_validation(self):
        problem = hand_example()
        with self.assertRaises(ValueError):
            problem.follower([0.0, 0.0])
        with self.assertRaises(ValueError):
            max_cut_violation(problem, [1.0], 0.0)

    def test_follower_objective_scaling_preserves_oracle(self):
        from dataclasses import replace
        problem = hand_example()
        # An absolute positivity tolerance on multipliers would mistakenly
        # allow all feasible y when the follower objective uses small units.
        for scale in (1e-12, 1e12):
            scaled = replace(problem, d=scale * problem.d)
            result = optimize_bilevel(scaled)
            self.assertAlmostEqual(result.value, 0.5)
            violation = max_cut_violation(scaled, [0.0, 1.0], 1.0)
            self.assertLessEqual(violation.value, 1e-8)

    def test_input_inequality_row_units_preserve_follower_and_oracle(self):
        from dataclasses import replace
        for seed in range(6):
            problem = random_instance(seed)
            reference = optimize_bilevel(problem)
            scales = np.geomspace(1e-10, 1e10, problem.n_rows)
            upper_scales = np.geomspace(1e10, 1e-10, len(problem.h))
            changed = replace(
                problem, A=problem.A * scales[:, None],
                B=problem.B * scales[:, None], b=problem.b * scales,
                C=problem.C * upper_scales[:, None], h=problem.h * upper_scales)
            result = optimize_bilevel(changed)
            self.assertAlmostEqual(result.value, reference.value, places=7)
            old_follower = problem.follower(np.zeros(problem.n_x))
            new_follower = changed.follower(np.zeros(problem.n_x))
            self.assertAlmostEqual(new_follower.fun, old_follower.fun, places=7)
            self.assertLessEqual(max_cut_violation(changed, -problem.c, -reference.value).value, 1e-7)

    def test_kkt_baselines_bound_true_optimum_and_strengthen(self):
        for problem in small_instances(range(18)):
            with self.subTest(problem=problem.name):
                exact = optimize_bilevel(problem)
                highpoint = solve_relaxation(problem)
                triangle = solve_kkt_relaxation(problem)
                mccormick = solve_kkt_relaxation(problem, strong_duality=True)
                self.assertTrue(triangle.success, triangle.message)
                self.assertTrue(mccormick.success, mccormick.message)
                self.assertLessEqual(highpoint.fun, triangle.fun + 1e-7)
                self.assertLessEqual(triangle.fun, mccormick.fun + 1e-7)
                self.assertLessEqual(mccormick.fun, exact.value + 1e-7)

    def test_kkt_baselines_local_bounds(self):
        problem = random_instance(14)
        lower, upper = [-0.2, -0.4], [0.7, 0.8]
        exact = optimize_bilevel(problem, x_lower=lower, x_upper=upper)
        for strong in (False, True):
            result = solve_kkt_relaxation(problem, x_lower=lower,
                                          x_upper=upper, strong_duality=strong)
            self.assertTrue(result.success)
            self.assertLessEqual(result.fun, exact.value + 1e-7)
            self.assertTrue(np.all(result.x[:2] >= np.array(lower) - 1e-8))
            self.assertTrue(np.all(result.x[:2] <= np.array(upper) + 1e-8))


if __name__ == "__main__":
    unittest.main()
