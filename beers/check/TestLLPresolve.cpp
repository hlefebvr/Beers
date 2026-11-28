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
///          synth_c3     -- the dual block C3 USED to tighten: no front-end
///                          writer clamps lambda_R1 or the fixed-side mu
///                          (fast0507 class) any more; elastic gated off;
///          synth_ulpre  -- ULPresolve leader FBBT + pure-leader dual fix;
///          synth_intbound_fbbt -- ULPresolve rounding of integer leaders.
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
///         Loads synth_emptyd (derivation in beers/check/CMakeLists.txt),
///         builds the KKT dual block exactly as KktReformulation::build_model
///         does (facts table, then the block created from it), and asserts
///         that apply_dual_side commits lambda_p := [0, 0]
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

#include <beers/core/ll_presolve.h>
#include <beers/core/ul_presolve.h>
#include <beers/data/highs_model_ops.h>
#include <beers/data/instance_data.h>
#include <beers/data/instance_loader.h>
#include <beers/data/ll_row_view.hpp>
#include <beers/data/model_builder.h>

#include "TestUtil.hpp"

namespace
{
  using beers_test::check;
  using beers_test::failures;
  // Deliberately NOT beers_test::near -- exact-arithmetic expectations here
  // (1e-12, no tolerance parameter): these are unit checks on presolve
  // decisions, not solver outputs.
  bool near(double a, double b) { return std::fabs(a - b) <= 1e-12; }

  using InstanceLoader = beers::util::InstanceLoader;
  using InstanceData   = beers::util::InstanceData;
  using LLPresolve     = beers::core::LLPresolve;
  using ModelBuilder   = beers::util::ModelBuilder;
  namespace hgs = beers::util;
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
  const beers::util::LLRowView view =
    beers::util::build_ll_row_view(data);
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
  // dual-side commit: apply_dual_side onto the facts table, then hpr and the
  // dual block created from it.
  //
  // The pre-commit state is what makes the equality case a trap: record it
  // before apply_dual_side runs, so the assertion below is about a column
  // that really was free.
  beers::util::DualColumnFacts facts =
    beers::util::DualColumnFacts::sign_constraints(data);
  std::vector<double> lb_before(facts.lb.begin(),
                                facts.lb.begin() + data.ll_num_primal_constraints);

  pre.apply_dual_side(facts, data);

  Highs model;
  hgs::hgs_init(model);
  ModelBuilder::hpr(model, data);
  const int first_dual = hgs::hgs_num_vars(model);
  ModelBuilder::dual_lower_level(model, data, first_dual, facts);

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
  beers::core::LLPresolveOptions empty_d_off;
  empty_d_off.features.bilevel_ll_empty_d_rows = false;
  // A FRESH loader: get_instance_data() re-parses into the loader's own
  // accumulating result_, so calling it twice on one loader would not hand
  // back a pristine instance.
  InstanceLoader loader_off(stem + ".mps", stem + ".aux");
  InstanceData data_off = loader_off.get_instance_data();
  LLPresolve pre_off;
  pre_off.run(data_off, empty_d_off);
  check(!pre_off.row_has_empty_d(0) && !pre_off.row_has_empty_d(1) &&
          pre_off.stats().empty_d_rows == 0,
        "bilevel_ll_empty_d_rows=off disables detection and the commit");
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
  using InstanceLoaderT = beers::util::InstanceLoader;
  using InstanceDataT   = beers::util::InstanceData;
  using LLPresolveT     = beers::core::LLPresolve;
  using ULPresolveT     = beers::core::ULPresolve;
  using ModelBuilderT   = beers::util::ModelBuilder;
  namespace hgs         = beers::util;

  const double kInf = 1e30;  // compare against hgs_infinity() magnitudes

  // Mirror KktReformulation::build_model's pipeline far enough for the
  // dual-column assertions: the presolve's three dual-side passes onto the
  // facts table in their build order (no closed form, so no validity
  // stamp), then HPR + the dual block created from the table.  (C3, the
  // stationarity FBBT that used to sit between the two, is HPresolve's.)
  int build_kkt(Highs& model, InstanceDataT& data, LLPresolveT& pre,
                bool run_apply_dominated)
  {
    beers::util::DualColumnFacts facts =
      beers::util::DualColumnFacts::sign_constraints(data);
    pre.apply_dual_side(facts, data);
    if (run_apply_dominated)
      pre.apply_dominated(facts, data);
    hgs::hgs_init(model);
    ModelBuilderT::hpr(model, data);
    const int first_dual = hgs::hgs_num_vars(model);
    ModelBuilderT::dual_lower_level(model, data, first_dual, facts);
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

  // ---- synth_c3: what the front end no longer commits ---------------------
  // Layout: X=0 ([0,1]); YF=1 FREE (no bounds -> owns NO mu columns);
  // YB=2 ([0,5]).  R1 = 0: X + YF <= 3; R2 = 1: YB <= 4.  dl (internal MAX
  // convention) = +2 for YF, -2 for YB.  The elastic chain is gated OFF
  // here so C3's interval commit is isolated from C1.c's pinning.
  //   - YB (aux +2, coefficient +1) duality-fixes at lb 0; R2 then has max
  //     activity 0 < 4 -> dead.
  //   - YF's stationarity is  lambda_R1 = dl(YF) = 2  EXACTLY (a free
  //     column contributes no mu).  The front end's C3 used to commit
  //     ub(lambda_R1) = 2 + 3e-9; that FBBT now runs inside HPresolve (on
  //     pair members only), so the built model must carry +inf here.
  //   - The FIXED-side mu of YB (mu_lb: it fixed at lb) must stay
  //     free-ranged -- committing it is the fast0507 wrong-infeasible bug
  //     class.  No front-end writer touches it, and in HPresolve it is not
  //     a member (its pair is never registered).  Dual layout:
  //     [l_R1 l_R2 mu_lb(YB) mu_ub(YB)] = fd+0..3.
  int run_c3(const std::string& stem)
  {
    beers::core::LLPresolveOptions elastic_off;
    elastic_off.features.bilevel_ll_elastic_chain = false;
    InstanceLoaderT loader(stem + ".mps", stem + ".aux");
    InstanceDataT data = loader.get_instance_data();
    const int YB = 2, R1 = 0, R2 = 1;

    LLPresolveT pre;
    pre.run(data, elastic_off);
    check(pre.stats().duality_fix_lb == 1 && pre.fixed_at_lb(YB),
          "c3: YB duality-fixed at lb");
    check(pre.stats().dead_rows == 1, "c3: R2 dead after the fixing");
    check(pre.stats().lambda_pinned == 0, "c3: elastic chain gated off");

    Highs model;
    const int fd = build_kkt(model, data, pre, /*run_apply_dominated=*/true);
    check(hgs::hgs_ub(model, fd + R1) >= kInf,
          "c3: lambda_R1 ub left to HPresolve (no front-end C3 commit)");
    check(near(hgs::hgs_ub(model, fd + R2), 0.0),
          "c3: dead R2's lambda ub pinned to 0");
    check(hgs::hgs_ub(model, fd + (int)data.lb_dual_pos(0)) >= kInf,
          "c3: fixed-side mu_lb(YB) stays free (fast0507 guard)");
    check(near(hgs::hgs_ub(model, fd + (int)data.ub_dual_pos(0)), 0.0),
          "c3: opposite-side mu_ub(YB) pinned to 0");

    if (failures)
      { std::fprintf(stderr, "%d check(s) FAILED\n", failures); return 1; }
    std::printf("all checks passed (c3)\n");
    return 0;
  }

  // ---- synth_ulpre: ULPresolve ------------------------------------------
  // Layout: XP=0, XC=1 (leaders, [0,5]); Y1=2 (follower).  UL row U1:
  // XP + XC <= 1 -> leader FBBT tightens BOTH ubs 5 -> 1.  The front end
  // fixes nothing else: XP's dominated-column fixing is HPresolve's
  // (bilevel_presolve_compl_dual_fixing, ctest beers_synth_ulfix_dualfix).
  int run_ulpre(const std::string& stem)
  {
    InstanceLoaderT loader(stem + ".mps", stem + ".aux");
    InstanceDataT data = loader.get_instance_data();
    const int XP = 0, XC = 1;

    ULPresolveT pre;
    pre.run(data);

    check(pre.stats().fbbt_tightened == 2,
          "ulpre: leader FBBT tightened both leader ubs (5 -> 1)");
    check(near(data.primal_vars.ub(XC), 1.0),
          "ulpre: XC ub tightened to 1 by U1");
    check(data.primal_vars.lb(XP) < data.primal_vars.ub(XP) &&
              data.primal_vars.lb(XC) < data.primal_vars.ub(XC),
          "ulpre: the front end fixes no leader column");

    if (failures)
      { std::fprintf(stderr, "%d check(s) FAILED\n", failures); return 1; }
    std::printf("all checks passed (ulpre)\n");
    return 0;
  }

  // ---- synth_intbound_fbbt: ULPresolve on integer leaders ---------------
  // Layout: X1=0 (integer leader, [4,7]), X2=1 (integer leader, [0,1]); Y=2
  // (follower).  UL row X1 + 11 X2 >= 9 -> X2 >= (9 - 7)/11 = 2/11.  With
  // the leader integrality kept (mip-lp) the bound is rounded to 1 and X2
  // counts as fixed; under lp-lp the leader is continuous and keeps 2/11.
  int run_ulpre_integer(const std::string& stem)
  {
    const int X1 = 0, X2 = 1;
    {
      InstanceLoaderT loader(stem + ".mps", stem + ".aux");
      InstanceDataT data = loader.get_instance_data();
      ULPresolveT pre;
      pre.run(data, {}, /*integer_leaders=*/true);
      check(data.primal_vars.lb(X2) == 1.0 && data.primal_vars.ub(X2) == 1.0,
            "ulpre-int: X2's FBBT bound 2/11 rounded up to 1");
      check(pre.stats().fbbt_tightened == 1 && pre.stats().fbbt_fixed == 1,
            "ulpre-int: one bound tightened, X2 counted as fixed");
      check(data.primal_vars.lb(X1) == 4.0 && data.primal_vars.ub(X1) == 7.0,
            "ulpre-int: X1 untouched");
    }
    {
      InstanceLoaderT loader(stem + ".mps", stem + ".aux");
      InstanceDataT data = loader.get_instance_data();
      ULPresolveT pre;
      pre.run(data, {}, /*integer_leaders=*/false);
      check(near(data.primal_vars.lb(X2), 2.0 / 11.0),
            "ulpre-int: lp-lp keeps the continuous bound 2/11");
      check(pre.stats().fbbt_tightened == 1 && pre.stats().fbbt_fixed == 0,
            "ulpre-int: lp-lp tightens one bound and fixes none");
    }

    if (failures)
      { std::fprintf(stderr, "%d check(s) FAILED\n", failures); return 1; }
    std::printf("all checks passed (ulpre-int)\n");
    return 0;
  }

  // ---- synth_release: C1.b ub-side bound RELEASE -------------------------
  // Layout: X=0 (leader, [0,1]); Y1=1, Y2=2 (followers, both [0,5]); one LL
  // row RA=0, '<='.  dl (internal MAX convention) = 0 for Y1, +1 for Y2.
  //   Y1's dl is 0 (the optimism catch), so it is NOT duality-fixed -- which
  //   the release path needs (the release loop skips a fixed var).  Y1 being
  //   objective-INDIFFERENT is also why RA does not force-bind: with a
  //   positive dl the follower would push RA tight and the elastic chain
  //   would (correctly) flip it, an incidental reduction that would muddy
  //   this test.  The release is a FEASIBILITY fact, independent of dl.
  //   Y2's dl is +1 with a positive coefficient, so d>0 (needs all-nonpos)
  //   does not fix it either.
  // Hand derivation against fbbt_rows_and_bounds():
  //   RA: X + 3*Y1 + Y2 <= 8.  FBBT tightens Y1's upper interval to
  //       (8 - lb(X) - lb(Y2))/3 = 8/3 < 5 -> released_ub_[Y1] set
  //       (8/3 < 5 - kCertEps).  Its mu_ub column is then pinned to 0 in
  //       apply_dual_side, dropping the ub complementarity pair.  Y2's upper
  //       interval is 8 - lb(X) - 3*lb(Y1) = 8, capped by the declared ub 5,
  //       so scratch_hi[Y2] == 5 == ub -> NO release: Y2 is the negative
  //       control, its mu_ub column stays free-ranged.
  //   RA carries TWO follower columns, so dominated_bounds() bails on it
  //   (not a singleton) and cannot pin either mu_ub by the C1.d certificate.
  //   The release is therefore the SOLE mechanism touching Y1's mu_ub, which
  //   is what makes the bilevel_ll_dead_rows=off mutation below a clean isolation.
  // Follower response (max Y2, Y1 indifferent): Y2 = 5, and the optimistic
  // leader picks Y1 = (3-X)/3 = 1 at X = 0; leader min X - Y1 - Y2 =
  // (4/3)*X - 6 is minimized at X = 0, optimum -6.
  int run_release(const std::string& stem)
  {
    InstanceLoaderT loader(stem + ".mps", stem + ".aux");
    InstanceDataT data = loader.get_instance_data();
    const int Y1 = 1, Y2 = 2;
    check(data.ul_num_primal_vars == 1, "release: one leader variable");
    check(data.ll_num_primal_vars == 2, "release: two follower variables");
    check(data.ul_num_primal_constraints == 0, "release: no UL rows");

    LLPresolveT pre;
    pre.run(data);

    check(pre.stats().bound_releases_ub == 1 &&
              pre.stats().bound_releases_lb == 0,
          "release: exactly one ub-side release (Y1), no lb release");
    check(pre.stats().duality_fix_lb == 0 && pre.stats().duality_fix_ub == 0,
          "release: neither follower duality-fixed (Y1 dl==0, Y2 coeff>0)");
    check(pre.stats().dead_rows == 0 && pre.stats().forced_rows == 0 &&
              pre.stats().lambda_pinned == 0,
          "release: no dead/forced row and no elastic pin");
    check(pre.stats().dominated_ub.found == 0 &&
              pre.stats().dominated_lb.found == 0,
          "release: no C1.d dominated bound (Y1 taken by the release first)");

    Highs model;
    const int fd = build_kkt(model, data, pre, /*run_apply_dominated=*/true);
    check(near(hgs::hgs_ub(model, fd + (int)data.ub_dual_pos(0)), 0.0),
          "release: Y1's mu_ub column (ub_dual_pos(0)) pinned to 0");
    check(hgs::hgs_ub(model, fd + (int)data.ub_dual_pos(1)) >= kInf,
          "release: Y2's mu_ub column stays free (ub attainable, no release)");
    check(pre.stats().pairs_removed == 1,
          "release: exactly one pair removed (Y1's ub pair)");

    // Gate, same instance: with C1.b/FBBT off nothing is released and the
    // mu_ub column is left free.
    beers::core::LLPresolveOptions dead_rows_off;
    dead_rows_off.features.bilevel_ll_dead_rows = false;
    InstanceLoaderT loader_off(stem + ".mps", stem + ".aux");
    InstanceDataT data_off = loader_off.get_instance_data();
    LLPresolveT pre_off;
    pre_off.run(data_off, dead_rows_off);
    check(pre_off.stats().bound_releases_ub == 0,
          "release: bilevel_ll_dead_rows=off disables the release");
    Highs model_off;
    const int fd_off =
      build_kkt(model_off, data_off, pre_off, /*run_apply_dominated=*/true);
    check(hgs::hgs_ub(model_off, fd_off + (int)data_off.ub_dual_pos(0)) >= kInf,
          "release: with the gate off Y1's mu_ub is NOT pinned");

    if (failures)
      { std::fprintf(stderr, "%d check(s) FAILED\n", failures); return 1; }
    std::printf("all checks passed (release)\n");
    return 0;
  }

  // ---- synth_c1c: C1.c elastic-chain flip + its verification loop --------
  // Layout: X=0 (leader, [0,1]); Y=1 ([1,10]); S=2 ([0,+inf)); Z=3 ([0,5]).
  // LL rows RF1=0, RC=1, both '<='.  dl (internal MAX convention) = 0 (Y),
  // -10 (S), +1 (Z).
  //   RF1: -X + 5*Y - S <= 2.  FBBT floors S at 5*lb(Y) - ub(X) - 2 =
  //        5 - 1 - 2 = 2 > 0, so S's lb is never active: released_lb_[S] pins
  //        mu_lb_S := 0.  S's stationarity row (max convention, dl_S = -10)
  //        is  lambda_RF1 + mu_lb_S = 10, so lambda_RF1 pins to 10 > kPosTol.
  //        The verification loop then re-runs FBBT with the candidate lambda's
  //        lb relaxed to -inf; lambda_RF1 = 10 - mu_lb_S is RE-DERIVED from
  //        the SAME released-mu equation (mu_lb_S is still 0), so the pin
  //        survives and RF1 flips to '=' (flipped_row_, lambda_pinned).
  //   RC: X + Z <= 6.  Z is not duality-fixed (d>0, coeff +1) and its box is
  //        untouched by FBBT (Z <= 6 - lb(X) = 6, capped at 5 = ub), so no
  //        mu of Z is pinned and Z's stationarity row leaves lambda_RC free:
  //        RC is never a candidate.  This is the negative control -- a live
  //        row that the flip loop must NOT touch.
  //
  // A DYING candidate (pinned on the fully-signed pass, dropped once the
  // candidate set's lb is relaxed) is deliberately NOT attempted here because
  // it is not constructible through this loader: every positive lambda pin is
  // rooted in a released-mu (or fixed-side) stationarity EQUALITY, and
  // fbbt_fixpoint re-derives that same equality identically after the lb
  // relaxation -- so a candidate can only ever be confirmed, never dropped.
  // The drop branch fires only for a pin propped up by a bare sign bound with
  // no equality root, which the stationarity structure cannot produce.  The
  // gate-off mutation below therefore carries the mutation burden.
  //
  // Follower (max -10*S + Z): Y = 1, S = 3-X, Z = 5; leader min
  // -X + Y + 2*S + Z = 12 - 3*X gives X = 1, optimum 9.
  int run_c1c(const std::string& stem)
  {
    InstanceLoaderT loader(stem + ".mps", stem + ".aux");
    InstanceDataT data = loader.get_instance_data();
    const int RF1 = 0, RC = 1, S = 2;
    check(data.ul_num_primal_vars == 1, "c1c: one leader variable");
    check(data.ll_num_primal_vars == 3, "c1c: three follower variables");
    check(data.ul_num_primal_constraints == 0, "c1c: no UL rows");

    LLPresolveT pre;
    pre.run(data);

    check(pre.stats().bound_releases_lb == 1,
          "c1c: S's lb released (the pin source)");
    check(pre.stats().lambda_pinned == 1,
          "c1c: exactly one elastic pin (RF1)");
    check(pre.stats().duality_fix_lb == 0 && pre.stats().duality_fix_ub == 0,
          "c1c: no follower duality-fixed");
    check(pre.row_sense_flipped(RF1) && !pre.row_sense_flipped(RC),
          "c1c: RF1 flipped to '=', RC (control) not flipped");
    check(data.constraint_sense[RF1] == hgs::hgs_equal() &&
              data.constraint_sense[RC] != hgs::hgs_equal(),
          "c1c: the flip is reflected in data.constraint_sense");

    Highs model;
    const int fd = build_kkt(model, data, pre, /*run_apply_dominated=*/true);
    check(hgs::hgs_lb(model, fd + RF1) <= -kInf,
          "c1c: flipped RF1's lambda is a FREE (eq) dual, free below");
    check(near(hgs::hgs_lb(model, fd + RC), 0.0) &&
              hgs::hgs_ub(model, fd + RC) >= kInf,
          "c1c: control RC's lambda stays sign-constrained [0, inf)");

    // Gate, same instance: with the elastic chain off RF1 is not flipped and
    // no pin is recorded.
    beers::core::LLPresolveOptions elastic_off;
    elastic_off.features.bilevel_ll_elastic_chain = false;
    InstanceLoaderT loader_off(stem + ".mps", stem + ".aux");
    InstanceDataT data_off = loader_off.get_instance_data();
    LLPresolveT pre_off;
    pre_off.run(data_off, elastic_off);
    check(pre_off.stats().lambda_pinned == 0 &&
              !pre_off.row_sense_flipped(RF1) &&
              data_off.constraint_sense[RF1] != hgs::hgs_equal(),
          "c1c: bilevel_ll_elastic_chain=off disables the flip");
    (void)S;

    if (failures)
      { std::fprintf(stderr, "%d check(s) FAILED\n", failures); return 1; }
    std::printf("all checks passed (c1c)\n");
    return 0;
  }

  // ---- synth_glstand: the Gl/Hl (quadratic follower) stand-down ----------
  // The .aux/loader path cannot express a nonzero Gl/Hl (the loader asserts
  // Hl empty and reads no quadratic follower data), so the stand-down is
  // tested at unit level: load a normal instance that fires a reduction, then
  // inject a nonzero into data.Gl (and, separately, data.Hl) before run().
  //
  // synth_glstand: X=0 (leader, [0,4]); Y=1 (follower, [0,5]); LL row RF=0:
  // -X + Y <= 0.  dl(Y) = -3 (max convention), coeff of Y in RF is +1 and
  // finite lb -> duality fixing pins Y at lb 0 (duality_fix_lb == 1), and
  // apply_dual_side pins Y's OPPOSITE-side mu (mu_ub) to 0.  Follower min 3*Y
  // gives Y = 0; leader min -X + Y = -X gives X = 4, optimum -4.
  //
  // With a nonzero Gl (or Hl) run() sets enabled_ = false and returns before
  // any rule: no stat fires, no primal bound is pinned, and apply_dual_side /
  // no-ops, so the model's dual columns are untouched.  The
  // SAME instance without the injection is the mutation contrast (rules fire).
  int run_glstand(const std::string& stem)
  {
    // Baseline (no Gl): the reduction fires.
    InstanceLoaderT loader_b(stem + ".mps", stem + ".aux");
    InstanceDataT data_b = loader_b.get_instance_data();
    check(data_b.ul_num_primal_vars == 1 && data_b.ll_num_primal_vars == 1,
          "glstand: one leader and one follower variable");
    LLPresolveT pre_b;
    pre_b.run(data_b);
    check(pre_b.enabled(), "glstand: baseline is enabled");
    check(pre_b.stats().fired() && pre_b.stats().duality_fix_lb == 1,
          "glstand: baseline fires the duality fix (Y -> lb)");
    check(near(data_b.primal_vars.lb(1), 0.0) &&
              near(data_b.primal_vars.ub(1), 0.0),
          "glstand: baseline pins Y to [0, 0]");
    Highs model_b;
    const int fd_b = build_kkt(model_b, data_b, pre_b,
                               /*run_apply_dominated=*/true);
    check(near(hgs::hgs_ub(model_b, fd_b + (int)data_b.ub_dual_pos(0)), 0.0),
          "glstand: baseline pins the fixed var's opposite-side mu_ub to 0");

    // Stand-down (nonzero Gl): nothing fires, model untouched.
    InstanceLoaderT loader_g(stem + ".mps", stem + ".aux");
    InstanceDataT data_g = loader_g.get_instance_data();
    data_g.Gl.add_entry(0, 0, 1.0);  // inject a quadratic follower term
    LLPresolveT pre_g;
    pre_g.run(data_g);
    check(!pre_g.enabled(), "glstand: nonzero Gl disables the component");
    check(!pre_g.stats().fired() && pre_g.stats().duality_fix_lb == 0,
          "glstand: no rule fired under the stand-down");
    check(near(data_g.primal_vars.lb(1), 0.0) &&
              near(data_g.primal_vars.ub(1), 5.0),
          "glstand: Y's box is UNTOUCHED (not fixed) under Gl");
    check(pre_g.pinned_dual_ids().empty(),
          "glstand: no dual pin was recorded");

    // Model side: apply_dual_side is inert.  The model
    // is built from CLEAN data (hpr cannot be handed a quadratic follower),
    // and the appliers are driven with the stand-down presolve; the "before"
    // state is the sign-constraint block built without any facts.
    InstanceDataT data_c = InstanceLoaderT(stem + ".mps",
                                           stem + ".aux").get_instance_data();
    beers::util::DualColumnFacts facts_c =
      beers::util::DualColumnFacts::sign_constraints(data_c);
    pre_g.apply_dual_side(facts_c, data_c);   // !enabled_ -> no-op
    Highs model_c;
    hgs::hgs_init(model_c);
    ModelBuilderT::hpr(model_c, data_c);
    const int fd_c = hgs::hgs_num_vars(model_c);
    ModelBuilderT::dual_lower_level(model_c, data_c, fd_c, facts_c);
    Highs model_ref;
    hgs::hgs_init(model_ref);
    ModelBuilderT::hpr(model_ref, data_c);
    ModelBuilderT::dual_lower_level(model_ref, data_c, fd_c);
    const int n_dual = (int)data_c.num_ll_duals();
    std::vector<double> lb_before(n_dual), ub_before(n_dual);
    for (int k = 0; k < n_dual; ++k)
      {
        lb_before[k] = hgs::hgs_lb(model_ref, fd_c + k);
        ub_before[k] = hgs::hgs_ub(model_ref, fd_c + k);
      }
    bool untouched = true;
    for (int k = 0; k < n_dual; ++k)
      // exact equality: "untouched" means byte-identical, and near() would
      // report inf != inf (inf - inf is NaN) on the free dual columns.
      if (hgs::hgs_lb(model_c, fd_c + k) != lb_before[k] ||
          hgs::hgs_ub(model_c, fd_c + k) != ub_before[k])
        untouched = false;
    check(untouched, "glstand: the appliers left every dual column untouched");

    // The Hl leg of the same guard.
    InstanceDataT data_h = InstanceLoaderT(stem + ".mps",
                                           stem + ".aux").get_instance_data();
    data_h.Hl.add_entry(0, 0, 1.0);
    LLPresolveT pre_h;
    pre_h.run(data_h);
    check(!pre_h.enabled() && !pre_h.stats().fired(),
          "glstand: nonzero Hl also disables the component");

    if (failures)
      { std::fprintf(stderr, "%d check(s) FAILED\n", failures); return 1; }
    std::printf("all checks passed (glstand)\n");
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

  // This is a unit test of the components themselves: every rule runs at
  // its default (on) unless a case passes LLPresolveOptions that switch one
  // off, for the checks that are about that switch.

  // Stem-dispatched rule tables (self-contained: they report and return).
  const std::string base = stem.substr(stem.find_last_of('/') + 1);
  if (base == "synth_domb")    return run_domb(stem);
  if (base == "synth_forced")  return run_forced(stem);
  if (base == "synth_c3")      return run_c3(stem);
  if (base == "synth_ulpre")   return run_ulpre(stem);
  if (base == "synth_intbound_fbbt") return run_ulpre_integer(stem);
  if (base == "synth_release") return run_release(stem);
  if (base == "synth_c1c")     return run_c1c(stem);
  if (base == "synth_glstand") return run_glstand(stem);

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
