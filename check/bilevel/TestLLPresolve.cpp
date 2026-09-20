// -----------------------------------------------------------------------------
/// @file
/// @brief  Unit tests pinning lower-level-presolve conventions (spec section 6,
///         test 1 -- "pin it with a unit test, do not assume").  Two case
///         tables, selected by argv: the duality-fixing SIGN CONVENTION
///         (default) and the C1.e empty-D rule (--emptyd).
///
///         --- default arm: the sign convention ---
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
///         asserts below would fire.
///
///         --- --emptyd arm: C1.e, LL rows with no follower variable ---
///
///         Loads synth_emptyd (derivation in check/bilevel/CMakeLists.txt),
///         builds the KKT dual block exactly as KktReformulation::build_model
///         does, and asserts that apply_dual_side commits lambda_p := [0, 0]
///         on BOTH empty-D rows.  The equality row is the point of the arm:
///         its dual column is FREE before the pin, so a commit that only
///         touched the UPPER bound would leave [-inf, 0] -- an assertion that
///         lambda_p <= 0, which the C1.e certificate does not make.
///
///         Usage:  TestLLPresolve <instance-stem (synth_signs)>
///                 TestLLPresolve --emptyd <instance-stem (synth_emptyd)>
///         (paths without the .mps/.aux extension).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include <bilevel/core/ll_presolve.hpp>
#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/instance_loader.hpp>
#include <bilevel/data/ll_row_view.hpp>
#include <bilevel/data/model_builder.hpp>

#include "TestUtil.hpp"

namespace
{
  using hbs_test::check;
  using hbs_test::failures;
  // Deliberately NOT hbs_test::near -- exact-arithmetic expectations here
  // (1e-12, no tolerance parameter): these are unit checks on presolve
  // decisions, not solver outputs.
  bool near(double a, double b) { return std::fabs(a - b) <= 1e-12; }

  using InstanceLoader = highs::bilevel::util::InstanceLoader;
  using InstanceData   = highs::bilevel::util::InstanceData<double, int, int>;
  using LLPresolve     = highs::bilevel::core::LLPresolve;
  using ModelBuilder   = highs::bilevel::util::ModelBuilder;
  namespace hgs = highs::bilevel::util;
}

// ---------------------------------------------------------------------------
// C1.e -- LL rows with D_p == 0 (--emptyd arm).
//
// synth_emptyd carries one of EACH shape (RE1 '<=', RE2 '='), which is the
// whole point: the two differ in what the dual column looks like BEFORE the
// pin ([0, inf) vs FREE) and in whether there was a complementarity pair to
// drop at all (there is none for an equality row).
// ---------------------------------------------------------------------------
static void
run_empty_d_checks(const std::string& stem)
{
  InstanceLoader loader(stem + ".mps", stem + ".aux");
  InstanceData data = loader.get_instance_data();

  check(data.ul_num_primal_vars == 2, "two leader variables (X1, X2)");
  check(data.ll_num_primal_vars == 1, "one follower variable (Y)");
  check(data.ll_num_primal_constraints == 3, "three lower-level rows");

  // Ground truth straight from the shared row view -- the same source the
  // rule reads, but recomputed here so the test pins the OUTCOME and not
  // merely the fact that a flag vector was copied.
  const highs::bilevel::util::LLRowView view =
    highs::bilevel::util::build_ll_row_view(data);
  int n_empty_d = 0;
  for (int r = 0; r < data.ll_num_primal_constraints; ++r)
    if (view.D[r].empty()) ++n_empty_d;
  check(n_empty_d == 2, "synth_emptyd has exactly two rows with D_p == 0");

  LLPresolve pre;
  pre.run(data);
  for (int r = 0; r < data.ll_num_primal_constraints; ++r)
    check(pre.row_has_empty_d(r) == view.D[r].empty(),
          "row " + std::to_string(r) + ": detection matches D_p == 0");

  // Build the KKT model the way KktReformulation::build_model does, up to the
  // dual-side commit: hpr, then the dual block, then apply_dual_side.
  Highs model;
  hgs::hgs_init(model);
  ModelBuilder::hpr(model, data);
  const int first_dual = hgs::hgs_num_vars(model);
  ModelBuilder::dual_lower_level(model, data, first_dual);

  // The pre-commit state is what makes the equality case a trap: record it
  // before apply_dual_side runs, so the assertion below is about a column
  // that really was free.
  std::vector<double> lb_before(data.ll_num_primal_constraints);
  for (int r = 0; r < data.ll_num_primal_constraints; ++r)
    lb_before[r] = hgs::hgs_lb(model, first_dual + r);

  pre.apply_dual_side(model, data, first_dual);

  const double inf = hgs::hgs_infinity();
  bool saw_free_dual = false;
  for (int r = 0; r < data.ll_num_primal_constraints; ++r)
    {
      const int col = first_dual + r;
      const std::string tag = "lambda of LL row " + std::to_string(r);
      if (view.D[r].empty())
        {
          check(near(hgs::hgs_lb(model, col), 0.0) &&
                  near(hgs::hgs_ub(model, col), 0.0),
                tag + " (empty D) pinned to [0, 0]");
          // SD coverage side effect: with both corners finite the link can
          // carry a McCormick overestimator at all.  (The classic OE1/OE2
          // ALSO need a finite corner on C_p x, which this instance's leader
          // box supplies -- the pin removes the lambda-side blocker, it does
          // not make coverage unconditional.)
          check(hgs::hgs_lb(model, col) > -inf && hgs::hgs_ub(model, col) < inf,
                tag + " (empty D) has both lambda corners finite");
          if (lb_before[r] <= -inf) saw_free_dual = true;
        }
      else
        {
          check(near(hgs::hgs_lb(model, col), 0.0) &&
                  hgs::hgs_ub(model, col) >= inf,
                tag + " (nonempty D) untouched at [0, inf)");
        }
    }
  // If this ever stops holding, the instance lost its equality row and the
  // arm silently stopped testing the case it exists for.
  check(saw_free_dual,
        "one empty-D row had a FREE dual before the pin (the equality case)");

  check(pre.stats().empty_d_rows == 2, "stats: two empty-D rows committed");
  // Exactly ONE pair to remove: the '=' row never had one (equality LL rows
  // get no row pair, see add_complementarity_pairs), so counting two here
  // would be double-booking a reduction that was never available.
  check(pre.stats().pairs_removed == 1,
        "stats: one pair removed (the '<=' row only)");
  check(pre.stats().dead_rows == 0 && pre.stats().forced_rows == 0 &&
          pre.stats().duality_fix_lb == 0 && pre.stats().duality_fix_ub == 0,
        "no OTHER C1 rule fires on synth_emptyd (the arm is isolated)");

  // The gate, on the same instance: with C1.e off nothing is detected and
  // nothing is committed.
  setenv("HBS_LL_EMPTY_D", "0", 1);
  // A FRESH loader: get_instance_data() re-parses into the loader's own
  // accumulating result_, so calling it twice on one loader would not hand
  // back a pristine instance.
  InstanceLoader loader_off(stem + ".mps", stem + ".aux");
  InstanceData data_off = loader_off.get_instance_data();
  LLPresolve pre_off;
  pre_off.run(data_off);
  check(!pre_off.row_has_empty_d(0) && !pre_off.row_has_empty_d(1) &&
          pre_off.stats().empty_d_rows == 0,
        "HBS_LL_EMPTY_D=0 disables detection and the commit");
  setenv("HBS_LL_EMPTY_D", "1", 1);
}

static void
run_sign_checks(const std::string& stem)
{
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
}

int main(int argc, char** argv)
{
  const bool empty_d = argc > 1 && std::strcmp(argv[1], "--emptyd") == 0;
  const int stem_arg = empty_d ? 2 : 1;
  if (argc <= stem_arg)
    {
      std::fprintf(stderr,
                   "usage: %s <instance-stem (synth_signs)>\n"
                   "       %s --emptyd <instance-stem (synth_emptyd)>\n",
                   argv[0], argv[0]);
      return 2;
    }
  const std::string stem(argv[stem_arg]);

  // This is a unit test of the components themselves, not of their env
  // gating: force the gates ON so the test result is independent of the
  // caller's environment (the ctest suite is also run with
  // HBS_LL_PRESOLVE=off).  The --emptyd arm flips HBS_LL_EMPTY_D itself,
  // for the one check that is about the gate.
  setenv("HBS_LL_PRESOLVE", "1", 1);
  setenv("HBS_LL_DUALITY_FIX", "1", 1);
  setenv("HBS_LL_EMPTY_D", "1", 1);

  if (empty_d) run_empty_d_checks(stem);
  else         run_sign_checks(stem);

  if (failures)
    {
      std::fprintf(stderr, "%d check(s) FAILED\n", failures);
      return 1;
    }
  std::printf("all checks passed\n");
  return 0;
}
