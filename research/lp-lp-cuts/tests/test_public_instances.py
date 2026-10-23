"""Reference objective and original-follower checks for the public examples."""

import unittest

import numpy as np

from bilevel_cuts.oracle import optimize_bilevel
from bilevel_cuts.public_instances import REFERENCE_VALUES, public_instances


class PublicInstanceTests(unittest.TestCase):
    def test_public_reference_values_and_follower_optimality(self):
        problems = public_instances()
        self.assertEqual(len(problems), 7)
        for problem in problems:
            with self.subTest(problem=problem.name):
                self.assertTrue(np.all(np.isfinite(problem.x_lower)))
                self.assertTrue(np.all(np.isfinite(problem.x_upper)))
                result = optimize_bilevel(problem)
                self.assertTrue(result.success)
                self.assertAlmostEqual(result.value, REFERENCE_VALUES[problem.name], places=7)
                follower = problem.follower(result.x)
                self.assertTrue(follower.success)
                self.assertAlmostEqual(problem.d @ result.y, follower.fun, places=7)
                self.assertGreaterEqual(float(np.min(problem.follower_slack(result.x, result.y))), -1e-7)
                self.assertTrue(np.all(problem.C @ np.r_[result.x, result.y] <= problem.h + 1e-7))


if __name__ == "__main__":
    unittest.main()
