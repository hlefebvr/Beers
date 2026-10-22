import unittest
import numpy as np
from bilevel_cuts.cuts import affine_response_cut,relaxation,solve_relaxation
from bilevel_cuts.hinges import hinge_response_cuts
from bilevel_cuts.partition import split_response_cut
from bilevel_cuts.examples import xor_response,coupled_tent
from bilevel_cuts.instances import random_instance
from bilevel_cuts.oracle import max_cut_violation
from bilevel_cuts.baselines import solve_kkt_relaxation


class PartitionTests(unittest.TestCase):
    def test_xor(self):
        p = xor_response()
        z = np.array([0.,0.,0.,1.])
        cut = split_response_cut(p,z,[1,1,0,0])
        self.assertAlmostEqual(cut.violation(z),1.)
        self.assertLessEqual(max_cut_violation(p,cut.alpha,cut.beta).value,1e-7)

    def test_dominates_hinge_for_same_split(self):
        for seed in range(8):
            p = random_instance(seed)
            z = solve_relaxation(p).x
            a = np.r_[1.,np.zeros(len(z)-1)]
            beta = -float(z[0])
            hinge = hinge_response_cuts(p,z,a,beta)
            cut = split_response_cut(p,z,a,beta)
            self.assertGreaterEqual(cut.violation(z)+1e-6,max(c.violation(z) for c in hinge))
            self.assertLessEqual(max_cut_violation(p,cut.alpha,cut.beta).value,1e-6)

    def test_lifted_local_domain(self):
        p = coupled_tent()
        result = solve_kkt_relaxation(p,x_lower=[.2],x_upper=[.8],strong_duality=True)
        z = result.x[:len(p.c)]
        cut = split_response_cut(p,z,[1,0,0],-.5,result.domain_G,result.domain_h,norm_limit=1000.)
        self.assertIsNotNone(cut)
        self.assertLessEqual(max_cut_violation(p,cut.alpha,cut.beta,[.2],[.8]).value,1e-6)


if __name__ == '__main__':
    unittest.main()
