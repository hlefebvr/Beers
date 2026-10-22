import unittest

import numpy as np
from scipy.optimize import linprog

from bilevel_cuts.baselines import solve_kkt_relaxation
from bilevel_cuts.cuts import relaxation, solve_relaxation
from bilevel_cuts.direction_minorant import direction_minorant_cut
from bilevel_cuts.examples import coupled_tent, xor_response
from bilevel_cuts.instances import hand_example, random_instance
from bilevel_cuts.lifted import polytope_vertices
from bilevel_cuts.oracle import max_cut_violation


class DirectionMinorantTests(unittest.TestCase):
    def assert_valid(self, problem, cut, **kwargs):
        self.assertIsNotNone(cut)
        oracle = max_cut_violation(problem, cut.alpha, cut.beta, **kwargs)
        self.assertLessEqual(oracle.value, 2e-7)

    def test_separates_all_suboptimal_vertices_of_original_polytope(self):
        problems = [hand_example(), coupled_tent(), xor_response()]
        problems += [random_instance(seed, n_x=1, n_y=1 + seed % 2) for seed in range(4)]
        count = 0
        for problem in problems:
            G, h = relaxation(problem)
            for z in polytope_vertices(G, h):
                follower = problem.follower(z[:problem.n_x])
                gap = problem.d @ z[problem.n_x:] - follower.fun
                if gap <= 1e-7:
                    continue
                try:
                    cut = direction_minorant_cut(problem, z, G, h)
                except ArithmeticError:
                    # Floating-point random directions may have ambiguous
                    # tangent blockers.  The implementation must reject them;
                    # exact-data structured examples still require separation.
                    if problem.name.startswith("random_"):
                        continue
                    raise
                self.assert_valid(problem, cut)
                self.assertGreater(cut.violation(z), 1e-7)
                count += 1
        self.assertGreater(count, 10)

    def test_global_local_and_lifted_validity(self):
        for seed in range(10):
            problem = random_instance(seed)
            for lo, hi in [(None, None), ([-0.3, -0.2], [0.5, 0.7])]:
                G, h = relaxation(problem, lo, hi)
                root = solve_relaxation(problem, lo, hi)
                if root.success:
                    try:
                        cut = direction_minorant_cut(problem, root.x, G, h)
                    except ArithmeticError:
                        continue
                    if cut is not None:
                        self.assert_valid(problem, cut, x_lower=lo, x_upper=hi)
                for strong in (False, True):
                    base = solve_kkt_relaxation(problem, x_lower=lo, x_upper=hi,
                                                strong_duality=strong)
                    if not base.success:
                        continue
                    try:
                        cut = direction_minorant_cut(problem, base.x[:len(problem.c)],
                                                      base.domain_G, base.domain_h)
                    except ArithmeticError:
                        continue
                    if cut is not None:
                        self.assert_valid(problem, cut, x_lower=lo, x_upper=hi)

    def test_certificate_bounds_every_normalized_slack_and_response(self):
        problem = coupled_tent()
        point = np.array([0.5, 1.0, 0.5])
        G, h = relaxation(problem)
        cut = direction_minorant_cut(problem, point, G, h)
        self.assert_valid(problem, cut)
        self.assertGreater(cut.violation(point), 0.0)
        r = np.asarray(cut.metadata["direction"])
        beta = cut.metadata["beta"]
        M = np.c_[problem.A, problem.B]
        for i, normalizer in zip(cut.metadata["blockers"], cut.metadata["normalizers"]):
            objective = cut.alpha - M[i] / normalizer
            check = linprog(-objective, A_ub=G, b_ub=h,
                            bounds=[(None, None)] * len(point), method="highs")
            self.assertLessEqual(-check.fun + beta + problem.b[i] / normalizer, 1e-7)
        for z in polytope_vertices(G, h):
            step = max(0.0, cut.alpha @ z + beta)
            response = z[problem.n_x:] + r * step
            self.assertGreaterEqual(np.min(problem.follower_slack(z[:problem.n_x], response)), -1e-7)

    def test_xor_interior_can_have_no_positive_minorant(self):
        problem = xor_response()
        point = np.array([0.0, 0.0, 0.0, 1.0])
        cut = direction_minorant_cut(problem, point)
        self.assert_valid(problem, cut)
        self.assertLessEqual(cut.violation(point), 1e-7)

    def test_reuses_fixed_direction(self):
        problem = hand_example()
        first = direction_minorant_cut(problem, [0.5, 1.5])
        second = direction_minorant_cut(problem, [0.2, 1.5],
                                         direction=first.metadata["direction"])
        self.assert_valid(problem, second)
        self.assertGreater(second.violation([0.2, 1.5]), 0.0)
        self.assertIsNone(direction_minorant_cut(problem, [0.5, 0.5]))
        self.assertIsNone(direction_minorant_cut(problem, [0.5, 1.0], direction=[1.0]))


if __name__ == "__main__":
    unittest.main()
