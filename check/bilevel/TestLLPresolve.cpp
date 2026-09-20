// -----------------------------------------------------------------------------
/// @file
/// @brief  Unit tests pinning lower-level-presolve conventions (spec section 6,
///         test 1 -- "pin it with a unit test, do not assume").  Two case
///         tables, selected by argv: the duality-fixing SIGN CONVENTION
///         (default), the C1.e empty-D rule (--emptyd), and four
///         stem-dispatched rule tables (see the bottom of this header):
///          synth_domb   -- C1.d dominated bounds (both sides, controls,
///                          apply_dominated commits, dual-column arithmetic);
///          synth_forced -- C1.b forced-row '=' flip beside a dead row;
///          synth_c3     -- C3 lambda_fbbt_commit + the fixed-side-mu skip
///                          (fast0507 class), elastic gated off inside;
///          synth_ulpre  -- ULPresolve leader FBBT + pure-leader dual fix.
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
#include <bilevel/core/ul_presolve.hpp>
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

namespace
{
  using InstanceLoaderT = highs::bilevel::util::InstanceLoader;
  using InstanceDataT   = highs::bilevel::util::InstanceData<double, int, int>;
  using LLPresolveT     = highs::bilevel::core::LLPresolve;
  using ULPresolveT     = highs::bilevel::core::ULPresolve;
  using ModelBuilderT   = highs::bilevel::util::ModelBuilder;
  namespace hgs         = highs::bilevel::util;

  const double kInf = 1e30;  // compare against hgs_infinity() magnitudes

  // Mirror KktReformulation::build_model's model-side pipeline far enough
  // for the dual-column assertions: HPR + dual block, then the presolve's
  // three model-side passes in their build order.
  int build_kkt(Highs& model, InstanceDataT& data, LLPresolveT& pre,
                bool run_apply_dominated)
  {
    hgs::hgs_init(model);
    ModelBuilderT::hpr(model, data);
    const int first_dual = hgs::hgs_num_vars(model);
    ModelBuilderT::dual_lower_level(model, data, first_dual);
    pre.apply_dual_side(model, data, first_dual);
    pre.lambda_fbbt_commit(model, data, first_dual);
    if (run_apply_dominated)
      pre.apply_dominated(model, data, first_dual,
                          /*witness_ubs_final=*/true,
                          /*closed_form_ub=*/{});
    return first_dual;
  }
}

namespace
{
  // ---- synth_domb: C1.d dominated bounds --------------------------------
  // Layout: X=0 (leader, [0,1]); Y1..Y5 = 1..5, all [0,5]; LL rows W1..W5 =
  // 0..4, all '<='.  Hand derivation against dominated_bounds():
  //   Y1/W1: X + Y1 <= 5.  t_hi = 5 - min(1*X) = 5; a = 1 > 0;
  //          t_hi <= a*ub(Y1) = 5  -> UB-side witness.  (dl(Y1) = +2 in the
  //          internal MAX convention, so duality fixing wants Y1 HIGH
  //          against '<=' rows with +1 coefficients: not fixable.)
  //   Y2/W2: X - Y2 <= 0.  t_hi = 0; a = -1 < 0; t_hi <= a*lb(Y2) = 0
  //          -> LB-side witness.  (dl(Y2) = -2 wants Y2 LOW against a -1
  //          coefficient: not fixable.)
  //   Y3/W3: X + Y3 <= 5.5.  t_hi = 5.5 > a*ub = 5 -> NOT dominated (the
  //          slack control); W3 is not dead (max activity 6 > 5.5).
  //   Y4/W4: Y1 + Y4 <= 9: two follower columns -> not a singleton, both
  //          skipped for W4 (Y1's OWN witness W1 is unaffected).
  //   Y5/W5: X + Y5 <= 5 would be a witness, but Y5 (aux +2, coefficient
  //          +1) is DUALITY-FIXED at its lb first, and fixed_side_ makes
  //          C1.d stand down: the fixing already owns Y5's mu.  (After the
  //          fixing W5's max activity is 1 < 5, so W5 also goes dead --
  //          that is the dead_rows == 1 below.)
  int run_domb(const std::string& stem)
  {
    InstanceLoaderT loader(stem + ".mps", stem + ".aux");
    InstanceDataT data = loader.get_instance_data();
    const int Y1 = 1, Y2 = 2, Y3 = 3, Y4 = 4, Y5 = 5;
    const int W1 = 0, W2 = 1, W5 = 4;

    LLPresolveT pre;
    pre.run(data);

    check(pre.stats().duality_fix_lb == 1 && pre.fixed_at_lb(Y5),
          "domb: exactly Y5 duality-fixed at lb (the fixed-side control)");
    check(pre.stats().dead_rows == 1, "domb: one dead row (W5, post-fixing)");
    check(pre.stats().dominated_ub.found == 1 &&
              pre.dominated_ub_row(Y1) == W1,
          "domb: exactly one UB-side dominated bound, witness W1 for Y1");
    check(pre.stats().dominated_lb.found == 1 &&
              pre.dominated_lb_row(Y2) == W2,
          "domb: exactly one LB-side dominated bound, witness W2 for Y2");
    check(pre.dominated_ub_row(Y3) == -1,
          "domb: Y3 NOT dominated (witness has slack: t_hi 5.5 > 5)");
    check(pre.dominated_ub_row(Y4) == -1 && pre.dominated_lb_row(Y4) == -1,
          "domb: Y4 NOT dominated (W4 is not a singleton in y)");
    check(pre.dominated_ub_row(Y5) == -1,
          "domb: Y5 NOT dominated (duality-fixed side owns its mu)");

    // Model side: apply_dual_side pins, apply_dominated commits, and the
    // dual-column arithmetic that places them ([lambda | mu_lb | mu_ub],
    // positions in ll_var_with_lb/ub_idxs order = Y1..Y5 here).
    Highs model;
    LLPresolveT& p2 = pre;
    const int fd = build_kkt(model, data, p2, /*run_apply_dominated=*/true);

    check(pre.dominated_ub_pinned(Y1) && pre.dominated_lb_pinned(Y2),
          "domb: apply_dominated committed both detections");
    check(!pre.dominated_ub_pinned(Y3) && !pre.dominated_ub_pinned(Y5),
          "domb: no commit on the controls");
    check(near(hgs::hgs_ub(model, fd + W5), 0.0),
          "domb: dead row W5's lambda ub pinned to 0 (apply_dual_side)");
    check(near(hgs::hgs_ub(model, fd + (int)data.ub_dual_pos(0)), 0.0),
          "domb: Y1's mu_ub column (ub_dual_pos(0)) pinned to 0");
    check(near(hgs::hgs_ub(model, fd + (int)data.lb_dual_pos(1)), 0.0),
          "domb: Y2's mu_lb column (lb_dual_pos(1)) pinned to 0");
    check(hgs::hgs_ub(model, fd + (int)data.ub_dual_pos(2)) >= kInf,
          "domb: Y3's mu_ub column stays free (no pin)");
    check(near(hgs::hgs_ub(model, fd + (int)data.ub_dual_pos(4)), 0.0),
          "domb: fixed-at-lb Y5's mu_ub pinned to 0 (apply_dual_side)");
    check(hgs::hgs_ub(model, fd + (int)data.lb_dual_pos(4)) >= kInf,
          "domb: fixed-at-lb Y5's FIXED-side mu_lb stays free-ranged");

    if (failures)
      { std::fprintf(stderr, "%d check(s) FAILED\n", failures); return 1; }
    std::printf("all checks passed (domb)\n");
    return 0;
  }

  // ---- synth_forced: C1.b forced-row flip -------------------------------
  // Layout: X=0 ([0,1]); Y1, Y2 = 1, 2, both fixed boxes [1,1]; no UL rows,
  // so LL row r has sense index r.  RF = 0: Y1 + Y2 <= 2 with min activity
  // 1 + 1 = 2 = rhs -> the row can never be slack -> FORCED, sense flipped
  // to '=' in data (its lambda becomes a free eq dual in the model).
  // RL = 1: X + Y1 <= 6 with max activity 1 + 1 = 2 < 6 -> DEAD, lambda
  // pinned to 0 on the model, sense NOT flipped.
  int run_forced(const std::string& stem)
  {
    InstanceLoaderT loader(stem + ".mps", stem + ".aux");
    InstanceDataT data = loader.get_instance_data();
    const int RF = 0, RL = 1;
    check(data.ul_num_primal_constraints == 0, "forced: no UL rows");

    LLPresolveT pre;
    pre.run(data);

    check(pre.stats().forced_rows == 1, "forced: exactly one forced row");
    check(pre.stats().dead_rows == 1, "forced: exactly one dead row");
    check(pre.stats().duality_fix_lb == 0 && pre.stats().duality_fix_ub == 0,
          "forced: point boxes leave nothing to duality-fix");
    check(data.constraint_sense[RF] == hgs::hgs_equal(),
          "forced: RF's sense flipped to '=' in data");
    check(data.constraint_sense[RL] != hgs::hgs_equal(),
          "forced: dead RL keeps its inequality sense");

    Highs model;
    const int fd = build_kkt(model, data, pre, /*run_apply_dominated=*/true);
    check(near(hgs::hgs_ub(model, fd + RL), 0.0),
          "forced: dead RL's lambda ub pinned to 0");
    check(hgs::hgs_ub(model, fd + RF) >= kInf &&
              hgs::hgs_lb(model, fd + RF) <= -kInf,
          "forced: flipped RF's lambda is FREE (eq dual) on the model");

    if (failures)
      { std::fprintf(stderr, "%d check(s) FAILED\n", failures); return 1; }
    std::printf("all checks passed (forced)\n");
    return 0;
  }

  // ---- synth_c3: lambda_fbbt_commit -------------------------------------
  // Layout: X=0 ([0,1]); YF=1 FREE (no bounds -> owns NO mu columns);
  // YB=2 ([0,5]).  R1 = 0: X + YF <= 3; R2 = 1: YB <= 4.  dl (internal MAX
  // convention) = +2 for YF, -2 for YB.  The elastic chain is gated OFF
  // here so C3's interval commit is isolated from C1.c's pinning.
  //   - YB (aux +2, coefficient +1) duality-fixes at lb 0; R2 then has max
  //     activity 0 < 4 -> dead.
  //   - YF's stationarity is  lambda_R1 = dl(YF) = 2  EXACTLY (a free
  //     column contributes no mu), so C3 commits ub(lambda_R1) =
  //     2 + kSafeMargin*(1+2) = 2 + 3e-9.
  //   - The FIXED-side mu of YB (mu_lb: it fixed at lb) must stay
  //     free-ranged through C3 -- committing it is the fast0507
  //     wrong-infeasible bug class.  Dual layout: [l_R1 l_R2 mu_lb(YB)
  //     mu_ub(YB)] = fd+0..3.
  int run_c3(const std::string& stem)
  {
    setenv("HBS_LL_ELASTIC", "0", 1);
    InstanceLoaderT loader(stem + ".mps", stem + ".aux");
    InstanceDataT data = loader.get_instance_data();
    const int YB = 2, R1 = 0, R2 = 1;

    LLPresolveT pre;
    pre.run(data);
    check(pre.stats().duality_fix_lb == 1 && pre.fixed_at_lb(YB),
          "c3: YB duality-fixed at lb");
    check(pre.stats().dead_rows == 1, "c3: R2 dead after the fixing");
    check(pre.stats().lambda_pinned == 0, "c3: elastic chain gated off");

    Highs model;
    const int fd = build_kkt(model, data, pre, /*run_apply_dominated=*/true);
    const double lamR1_ub = hgs::hgs_ub(model, fd + R1);
    check(std::fabs(lamR1_ub - 2.0) <= 1e-7,
          "c3: lambda_R1 ub committed to 2 (+safety margin) by C3");
    check(near(hgs::hgs_ub(model, fd + R2), 0.0),
          "c3: dead R2's lambda ub pinned to 0");
    check(hgs::hgs_ub(model, fd + (int)data.lb_dual_pos(0)) >= kInf,
          "c3: fixed-side mu_lb(YB) stays free through C3 (fast0507 guard)");
    check(near(hgs::hgs_ub(model, fd + (int)data.ub_dual_pos(0)), 0.0),
          "c3: opposite-side mu_ub(YB) pinned to 0");

    if (failures)
      { std::fprintf(stderr, "%d check(s) FAILED\n", failures); return 1; }
    std::printf("all checks passed (c3)\n");
    return 0;
  }

  // ---- synth_ulpre: ULPresolve ------------------------------------------
  // Layout: XP=0, XC=1 (leaders, [0,5]); Y1=2 (follower).  UL row U1:
  // XP + XC <= 1 -> leader FBBT tightens BOTH ubs 5 -> 1.  XP appears in
  // no LL row and no coupling -> pure leader; objective min XP -> the
  // dominated-column rule fixes it at lb 0.  XC couples into LL row RL ->
  // NOT eligible.
  int run_ulpre(const std::string& stem)
  {
    setenv("HBS_UL_PRESOLVE", "1", 1);
    setenv("HBS_UL_FBBT", "1", 1);
    setenv("HBS_UL_DUALFIX", "1", 1);
    InstanceLoaderT loader(stem + ".mps", stem + ".aux");
    InstanceDataT data = loader.get_instance_data();
    const int XP = 0, XC = 1;

    ULPresolveT pre;
    pre.run(data);

    check(pre.stats().fbbt_tightened == 2,
          "ulpre: leader FBBT tightened both leader ubs (5 -> 1)");
    check(near(data.primal_vars.ub(XC), 1.0),
          "ulpre: XC ub tightened to 1 by U1");
    check(pre.stats().pure_leader == 1,
          "ulpre: exactly one pure-leader column (XP)");
    check(pre.stats().dualfix_lb == 1 &&
              near(data.primal_vars.lb(XP), 0.0) &&
              near(data.primal_vars.ub(XP), 0.0),
          "ulpre: XP dominated-column-fixed at lb 0");
    check(data.primal_vars.lb(XC) < data.primal_vars.ub(XC),
          "ulpre: coupled XC NOT fixed");

    if (failures)
      { std::fprintf(stderr, "%d check(s) FAILED\n", failures); return 1; }
    std::printf("all checks passed (ulpre)\n");
    return 0;
  }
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
  setenv("HBS_LL_DEADROWS", "1", 1);
  setenv("HBS_LL_ELASTIC", "1", 1);
  setenv("HBS_LL_DOMBOUND", "1", 1);
  setenv("HBS_LAMBDA_FBBT", "1", 1);

  // Stem-dispatched rule tables (self-contained: they report and return).
  const std::string base = stem.substr(stem.find_last_of('/') + 1);
  if (base == "synth_domb")   return run_domb(stem);
  if (base == "synth_forced") return run_forced(stem);
  if (base == "synth_c3")     return run_c3(stem);
  if (base == "synth_ulpre")  return run_ulpre(stem);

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
