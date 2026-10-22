import unittest
from bilevel_cuts.examples import coupled_tent,absolute_coupling
from bilevel_cuts.oracle import optimize_bilevel
from bilevel_cuts.tree import spatial_branch_and_bound


class TreeTests(unittest.TestCase):
    def test_incumbents_bounds_and_locality(self):
        for p in [coupled_tent(),absolute_coupling()]:
            optimum = optimize_bilevel(p).value
            for family in ('none','value','response','minorant','partition'):
                result = spatial_branch_and_bound(p,family,max_nodes=150,
                                                  validate_cuts=True)
                self.assertLessEqual(result.lower_bound,optimum+1e-6)
                self.assertGreaterEqual(result.upper_bound,optimum-1e-6)
                if family in ('response','minorant','partition'):
                    self.assertEqual(result.status,'optimal')


if __name__=='__main__':
    unittest.main()
