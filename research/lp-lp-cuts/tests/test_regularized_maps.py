import unittest
import numpy as np
from bilevel_cuts.cuts import affine_response_cut,solve_relaxation
from bilevel_cuts.partition import split_response_cut
from bilevel_cuts.instances import random_instance
from bilevel_cuts.examples import coupled_tent,xor_response
from bilevel_cuts.oracle import max_cut_violation


class RegularizedMapTests(unittest.TestCase):
    def test_refinement_preserves_cut_certificates_and_improvement(self):
        refined_count=0
        for p in [coupled_tent(),xor_response()]+[random_instance(s) for s in range(8)]:
            z=solve_relaxation(p).x
            split=np.r_[1.,np.zeros(len(p.c)-1)]
            for generate in [lambda reg:affine_response_cut(p,z,norm_limit=1000.,regularize=reg),
                             lambda reg:split_response_cut(p,z,split,-float(z[0]),
                                                            norm_limit=1000.,regularize=reg)]:
                plain,refined=generate(False),generate(True)
                self.assertIsNotNone(plain)
                self.assertIsNotNone(refined)
                self.assertLessEqual(max_cut_violation(p,refined.alpha,refined.beta).value,1e-7)
                plain_norm=np.sum(np.abs(plain.alpha))+abs(plain.beta)
                refined_norm=np.sum(np.abs(refined.alpha))+abs(refined.beta)
                self.assertLessEqual(refined_norm,plain_norm+1e-5)
                allowance=1e-7*max(1.,abs(plain.metadata['primary_optimum']))
                self.assertGreaterEqual(refined.violation(z)+allowance+1e-7,plain.violation(z))
                refined_count+=int(refined.metadata['regularized'])
        self.assertGreater(refined_count,10)


if __name__=='__main__':
    unittest.main()
