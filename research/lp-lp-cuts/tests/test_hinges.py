import unittest
import numpy as np
from bilevel_cuts.cuts import affine_response_cut, relaxation, solve_relaxation
from bilevel_cuts.hinges import hinge_response_cuts, candidate_splits
from bilevel_cuts.examples import xor_response, coupled_tent
from bilevel_cuts.instances import random_instance
from bilevel_cuts.oracle import max_cut_violation
from bilevel_cuts.baselines import solve_kkt_relaxation


class HingeTests(unittest.TestCase):
    def test_strictly_stronger_than_every_single_affine_map(self):
        p = xor_response()
        z = np.array([0., 0., 0., 1.])
        self.assertLessEqual(affine_response_cut(p, z).violation(z), 1e-7)
        cuts = hinge_response_cuts(p, z, [1, 1, 0, 0])
        self.assertEqual(len(cuts), 2)
        self.assertGreater(max(c.violation(z) for c in cuts), 1-1e-7)
        for cut in cuts:
            self.assertLessEqual(max_cut_violation(p, cut.alpha, cut.beta).value, 1e-7)

    def test_contains_single_affine_family(self):
        for seed in range(5):
            p = random_instance(seed)
            z = solve_relaxation(p).x
            affine = affine_response_cut(p, z)
            split = np.r_[1., np.zeros(len(z)-1)]
            cuts = hinge_response_cuts(p, z, split, -float(z[0]))
            self.assertGreaterEqual(max(c.violation(z) for c in cuts)+1e-6,
                                    affine.violation(z))
            for c in cuts:
                self.assertLessEqual(max_cut_violation(p, c.alpha, c.beta).value, 1e-6)

    def test_local_and_lifted_domain(self):
        p = coupled_tent()
        result = solve_kkt_relaxation(p, x_lower=[.2], x_upper=[.8], strong_duality=True)
        z = result.x[:len(p.c)]
        cuts = hinge_response_cuts(p, z, [1, 0, 0], -.5,
                                   G=result.domain_G, h=result.domain_h)
        for c in cuts:
            self.assertLessEqual(max_cut_violation(p, c.alpha, c.beta,
                                                  [.2], [.8]).value, 1e-6)


if __name__ == '__main__':
    unittest.main()
