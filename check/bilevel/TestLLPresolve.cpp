// -----------------------------------------------------------------------------
/// @file
/// @brief  Unit test pinning the lower-level-presolve duality-fixing sign
///         convention (spec section 6, test 1 -- "pin it with a unit test,
///         do not assume").
///
///         Loads the vendored synth_signs instance (aux objective in the
///         BOBILib MINIMIZE convention) and asserts, in order:
///
///          1. the loader convention: InstanceData.dl stores the follower
///             objective NEGATED, i.e. in MAXIMIZE convention (the fork's
///             internal convention -- ModelBuilder::lower_level() maximizes
///             and the stationarity rhs is -dl);
///          2. the duality-fixing decisions on all five follower variables:
///               YA  aux d=+2, '<='-coeffs >= 0  -> fixed at lb (0)
///               YB  aux d=-2, '<='-coeffs <= 0  -> fixed at ub (5)
///               YC  aux d= 0                    -> NOT fixed (optimism catch)
///               YD  aux d=+2, mixed coeff signs -> NOT fixed
///               YE  aux d=+2, touches an LL '=' row -> NOT fixed
///
///         If the internal convention were MINIMIZE (or the rule's signs were
///         flipped), YA would be fixed at its UB and YB at its LB -- both
///         asserts below would fire.  Usage:  TestLLPresolve <instance-stem>
///         (path without the .mps/.aux extension).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

#include <bilevel/core/ll_presolve.hpp>
#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/instance_loader.hpp>

namespace
{
  int failures = 0;

  void check(bool ok, const char* what)
  {
    if (!ok)
      {
        std::fprintf(stderr, "FAIL: %s\n", what);
        ++failures;
      }
    else
      {
        std::printf("ok:   %s\n", what);
      }
  }

  bool near(double a, double b) { return std::fabs(a - b) <= 1e-12; }
}

int main(int argc, char** argv)
{
  if (argc < 2)
    {
      std::fprintf(stderr, "usage: %s <instance-stem (synth_signs)>\n", argv[0]);
      return 2;
    }
  const std::string stem(argv[1]);

  // This is a unit test of the component itself, not of its env gating:
  // force the gates ON so the test result is independent of the caller's
  // environment (the ctest suite is also run with HBS_LL_PRESOLVE=off).
  setenv("HBS_LL_PRESOLVE", "1", 1);
  setenv("HBS_LL_DUALITY_FIX", "1", 1);

  using InstanceLoader = highs::bilevel::util::InstanceLoader;
  using InstanceData   = highs::bilevel::util::InstanceData<double, int, int>;
  using LLPresolve     = highs::bilevel::core::LLPresolve;

  InstanceLoader loader(stem + ".mps", stem + ".aux");
  InstanceData data = loader.get_instance_data();

  // variable layout: X (leader) first, then YA..YE in MPS column order
  check(data.ul_num_primal_vars == 1, "one leader variable");
  check(data.ll_num_primal_vars == 5, "five follower variables");
  const int YA = 1, YB = 2, YC = 3, YD = 4, YE = 5;

  // 1. loader convention: dl is the NEGATED aux (min-convention) objective,
  //    i.e. internally the follower MAXIMIZES dl.
  double dl[6] = {0, 0, 0, 0, 0, 0};
  for (int p = 0; p < data.dl.num_nonzeros(); ++p)
    dl[data.dl.index(p)] += data.dl.value(p);
  check(near(dl[YA], -2.0), "dl(YA) == -2 (aux +2 negated: MAX convention)");
  check(near(dl[YB], +2.0), "dl(YB) == +2 (aux -2 negated: MAX convention)");
  check(near(dl[YC], 0.0), "dl(YC) == 0");
  check(near(dl[YD], -2.0), "dl(YD) == -2");
  check(near(dl[YE], -2.0), "dl(YE) == -2");

  // 2. duality-fixing decisions (gates default on; run() mutates data)
  LLPresolve pre;
  pre.run(data);

  check(pre.fixed_at_lb(YA) && near(data.primal_vars.lb(YA), 0.0) &&
          near(data.primal_vars.ub(YA), 0.0),
        "YA (d<0 max-conv, coeffs>=0, finite lb) fixed at lb 0");
  check(pre.fixed_at_ub(YB) && near(data.primal_vars.lb(YB), 5.0) &&
          near(data.primal_vars.ub(YB), 5.0),
        "YB (d>0 max-conv, coeffs<=0, finite ub) fixed at ub 5");
  check(!pre.fixed_at_lb(YC) && !pre.fixed_at_ub(YC) &&
          near(data.primal_vars.lb(YC), 0.0) &&
          near(data.primal_vars.ub(YC), 5.0),
        "YC (d == 0) NOT fixed -- the optimism catch");
  check(!pre.fixed_at_lb(YD) && !pre.fixed_at_ub(YD) &&
          near(data.primal_vars.ub(YD), 5.0),
        "YD (mixed coefficient signs) NOT fixed");
  check(!pre.fixed_at_lb(YE) && !pre.fixed_at_ub(YE) &&
          near(data.primal_vars.ub(YE), 5.0),
        "YE (touches LL equality row) NOT fixed");

  check(pre.stats().duality_fix_lb == 1 && pre.stats().duality_fix_ub == 1,
        "exactly one lb fixing and one ub fixing recorded");

  if (failures)
    {
      std::fprintf(stderr, "%d check(s) FAILED\n", failures);
      return 1;
    }
  std::printf("all checks passed\n");
  return 0;
}
