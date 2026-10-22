import unittest
import numpy as np
from scipy.optimize import linprog
from bilevel_cuts.cuts import relaxation, solve_relaxation, affine_response_cut
from bilevel_cuts.lifted import polytope_vertices, lifted_vertex_cut
from bilevel_cuts.examples import coupled_tent, absolute_coupling
from bilevel_cuts.instances import random_instance
from bilevel_cuts.oracle import max_cut_violation, optimize_bilevel


class LiftedTests(unittest.TestCase):
    def test_separates_each_suboptimal_vertex(self):
        for p in [coupled_tent(), absolute_coupling(), random_instance(3, n_x=1, n_y=1)]:
            G, h = relaxation(p)
            vertices = polytope_vertices(G, h)
            for z in vertices:
                phi = p.follower(z[:p.n_x]).fun
                gap = p.d @ z[p.n_x:] - phi
                cut = lifted_vertex_cut(p, z, G, h, vertices=vertices)
                self.assertAlmostEqual(cut.violation(z), gap, places=6)
                self.assertLessEqual(max_cut_violation(p, cut.alpha, cut.beta).value, 1e-7)

    def test_feasible_vertex_hull_optimum_matches_full_face_oracle(self):
        for seed in range(8):
            p = random_instance(seed, n_x=1, n_y=2, n_extra=2)
            G, h = relaxation(p)
            V = polytope_vertices(G, h)
            good = [z for z in V if abs(p.d @ z[p.n_x:]-p.follower(z[:p.n_x]).fun)<1e-7]
            self.assertTrue(good)
            self.assertAlmostEqual(min(p.c @ z for z in good), optimize_bilevel(p).value, places=6)

    def test_rejects_unbounded_polyhedron(self):
        with self.assertRaises(ValueError):
            polytope_vertices(np.array([[-1.]]), np.array([0.]))


if __name__ == '__main__':
    unittest.main()
