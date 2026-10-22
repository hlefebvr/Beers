"""Independent formulation-level checks for the lifted LP baselines."""

from dataclasses import replace
import unittest

import numpy as np
from scipy.optimize import linprog

from bilevel_cuts.baselines import solve_kkt_relaxation
from bilevel_cuts.cuts import solve_relaxation
from bilevel_cuts.instances import random_instance
from bilevel_cuts.oracle import optimize_bilevel


class BaselineTests(unittest.TestCase):
    def test_complete_domain_reproduces_each_lp(self):
        for seed in range(6):
            problem = random_instance(seed)
            for strong in (False, True):
                result = solve_kkt_relaxation(problem, strong_duality=strong)
                self.assertTrue(result.success)
                objective = np.r_[problem.c, np.zeros(len(result.x) - len(problem.c))]
                copy = linprog(objective, A_ub=result.domain_G,
                               b_ub=result.domain_h,
                               bounds=[(None, None)] * len(objective), method="highs")
                self.assertTrue(copy.success)
                self.assertAlmostEqual(result.fun, copy.fun, places=7)
                self.assertLessEqual(np.max(result.domain_G @ result.x - result.domain_h), 1e-7)

    def test_objective_units_do_not_change_relaxation(self):
        for seed in range(10):
            problem = random_instance(seed, n_x=1 + seed % 3, n_y=1 + seed // 4)
            exact = optimize_bilevel(problem)
            for strong in (False, True):
                reference = solve_kkt_relaxation(problem, strong_duality=strong)
                for scale in (1e-12, 1e12):
                    result = solve_kkt_relaxation(replace(problem, d=problem.d * scale),
                                                  strong_duality=strong)
                    self.assertTrue(result.success)
                    self.assertAlmostEqual(result.fun, reference.fun, places=7)
                    self.assertLessEqual(result.fun, exact.value + 1e-7)

    def test_one_hundred_random_small_baseline_orderings(self):
        for seed in range(100):
            problem = random_instance(seed, n_x=1 + seed % 3,
                                       n_y=1 + (seed // 3) % 3,
                                       n_extra=2 + seed % 4, n_upper=seed % 3)
            with self.subTest(seed=seed):
                highpoint = solve_relaxation(problem)
                triangle = solve_kkt_relaxation(problem)
                strong = solve_kkt_relaxation(problem, strong_duality=True)
                exact = optimize_bilevel(problem)
                self.assertTrue(triangle.success)
                self.assertTrue(strong.success)
                self.assertTrue(exact.success)
                self.assertLessEqual(highpoint.fun, triangle.fun + 1e-7)
                self.assertLessEqual(triangle.fun, strong.fun + 1e-7)
                self.assertLessEqual(strong.fun, exact.value + 1e-7)


if __name__ == "__main__":
    unittest.main()
