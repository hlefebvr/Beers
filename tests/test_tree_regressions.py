"""Analytic regressions independent of the exhaustive bilevel oracle."""

import unittest

import numpy as np

from bilevel_cuts.examples import coupled_tent
from bilevel_cuts.model import BilevelProblem
from bilevel_cuts.tree import optimistic_at_x, spatial_branch_and_bound


def diagonal_follower(follower_scale=1.0, leader_scale=1.0):
    # Follower y=x on x in [0,1], while the high-point relaxation allows
    # y=2.  The exact leader optimum is -leader_scale at x=y=1.
    return BilevelProblem(
        A=[[-1.0], [0.0], [0.0]], B=[[1.0], [1.0], [-1.0]],
        b=[0.0, 0.0, -2.0], d=[follower_scale],
        x_lower=[0.0], x_upper=[1.0], C=np.zeros((0, 2)), h=[],
        c=[0.0, -leader_scale], name="tree_diagonal_regression")


class TreeRegressionTests(unittest.TestCase):
    def test_tolerance_pruning_preserves_a_true_lower_bound(self):
        problem = diagonal_follower(leader_scale=1e-7)
        result = spatial_branch_and_bound(problem, tolerance=1e-6)
        exact = -1e-7
        self.assertLessEqual(result.lower_bound, exact + 1e-12)
        self.assertGreaterEqual(result.upper_bound, exact - 1e-12)
        self.assertLessEqual(result.upper_bound - result.lower_bound, 1e-6)
        # The initial midpoint incumbent need not be the exact optimum, so
        # tolerance pruning must retain the root LP bound in the interval.
        self.assertGreater(result.upper_bound - result.lower_bound, 1e-12)

    def test_small_follower_objective_does_not_relax_incumbent_optimality(self):
        for scale in (1e-12, 1.0, 1e12):
            problem = diagonal_follower(follower_scale=scale)
            fixed = optimistic_at_x(problem, np.array([0.0]))
            self.assertIsNotNone(fixed)
            self.assertAlmostEqual(fixed[1], 0.0, places=9)
            result = spatial_branch_and_bound(problem, tolerance=1e-6,
                                               max_nodes=100)
            self.assertGreaterEqual(result.upper_bound, -1.0 - 1e-9)
            self.assertLessEqual(result.lower_bound, -1.0 + 1e-9)
            self.assertAlmostEqual(result.incumbent[0], result.incumbent[1], places=9)

    def test_node_limit_counts_evaluated_relaxations_exactly(self):
        for cap in (1, 2, 3, 4):
            result = spatial_branch_and_bound(coupled_tent(), family="none",
                                               max_nodes=cap, tolerance=1e-12)
            self.assertLessEqual(result.nodes, cap)
            self.assertLessEqual(result.lower_bound, -0.25 + 1e-9)
            self.assertGreaterEqual(result.upper_bound, -0.25 - 1e-9)


if __name__ == "__main__":
    unittest.main()
