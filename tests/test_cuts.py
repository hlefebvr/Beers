import unittest
import numpy as np
from scipy.optimize import linprog
from bilevel_cuts.cuts import (
    affine_response_cut, vertex_envelope_cut, direction_cover_cuts,
    improving_directions, relaxation, solve_relaxation, Cut)
from bilevel_cuts.examples import coupled_tent, absolute_coupling, policy_infeasibility, xor_response
from bilevel_cuts.instances import random_instance, hand_example
from bilevel_cuts.oracle import max_cut_violation, enumerate_regions, optimize_bilevel


class CutTests(unittest.TestCase):
    def assert_valid(self, p, cut, **kwargs):
        result = max_cut_violation(p, cut.alpha, cut.beta, **kwargs)
        self.assertLessEqual(result.value, 2e-7, (cut, result))

    def test_joint_response_stronger_than_box_value_hull(self):
        p = coupled_tent()
        z = np.array([.5, 1, .5])
        envelope = vertex_envelope_cut(p, z)
        self.assertLessEqual(envelope.violation(z), 1e-8)
        joint = affine_response_cut(p, z)
        self.assertGreater(joint.violation(z), 0.12)
        self.assert_valid(p, joint)
        root = solve_relaxation(p)
        strengthened = solve_relaxation(p, cuts=[joint])
        optimum = optimize_bilevel(p)
        self.assertAlmostEqual(root.fun, -.375)
        self.assertAlmostEqual(strengthened.fun, optimum.value)

    def test_analytic_coupled_tent_cut(self):
        p = coupled_tent()
        self.assert_valid(p, Cut(np.array([-.25, 0, 1]), .25, 'analytic'))

    def test_absolute_coupling(self):
        p = absolute_coupling()
        z = np.array([0, .4, 0])
        self.assertLessEqual(vertex_envelope_cut(p, z).violation(z), 1e-8)
        cut = affine_response_cut(p, z)
        self.assertGreater(cut.violation(z), .39)
        self.assert_valid(p, cut)

    def test_x_policy_may_not_exist(self):
        p = policy_infeasibility()
        z = np.array([.5, .5, .5])
        self.assertIsNone(affine_response_cut(p, z, x_only=True))
        self.assertIsNotNone(affine_response_cut(p, z))
        self.assertIsNotNone(vertex_envelope_cut(p, z))

    def test_affine_maps_and_vertex_envelopes_are_incomparable(self):
        p = xor_response()
        z = np.array([0., 0., 0., 1.])
        response = affine_response_cut(p, z)
        self.assertLessEqual(response.violation(z), 1e-7)
        envelope = vertex_envelope_cut(p, z)
        self.assertAlmostEqual(envelope.violation(z), 1.)
        self.assert_valid(p, envelope)

    def test_random_global_and_local_validity(self):
        for seed in range(8):
            p = random_instance(seed)
            regions = enumerate_regions(p)
            for lo, hi in [(None, None), (-.25*np.ones(2), .4*np.ones(2))]:
                res = solve_relaxation(p, lo, hi)
                if not res.success:
                    continue
                G, h = relaxation(p, lo, hi)
                cuts = [vertex_envelope_cut(p, res.x, lo, hi),
                        affine_response_cut(p, res.x, G, h),
                        affine_response_cut(p, res.x, G, h, x_only=True)]
                cuts += direction_cover_cuts(p, G, h)
                for cut in cuts:
                    if cut is not None:
                        self.assert_valid(p, cut, regions=regions,
                                          x_lower=lo, x_upper=hi)

    def test_local_envelope_is_not_globally_valid(self):
        p = hand_example()
        cut = vertex_envelope_cut(p, [.5, 1.5], [.25], [.75])
        self.assert_valid(p, cut, x_lower=[.25], x_upper=[.75])
        self.assertGreater(max_cut_violation(p, cut.alpha, cut.beta).value, .24)

    def test_map_certificate_directly(self):
        p = coupled_tent()
        G, h = relaxation(p)
        cut = affine_response_cut(p, [.5, 1, .5])
        K, k = np.array(cut.metadata['K']), np.array(cut.metadata['k'])
        for i in range(p.n_rows):
            objective = -(p.B[i] @ K + np.r_[p.A[i], np.zeros(p.n_y)])
            result = linprog(-objective, A_ub=G, b_ub=h,
                             bounds=[(None, None)]*3, method='highs')
            self.assertLessEqual(-result.fun, p.B[i] @ k-p.b[i]+1e-7)


if __name__ == '__main__':
    unittest.main()
