// -----------------------------------------------------------------------------
/// @file
/// @brief  Search mechanisms on small constructed pair models, through the
///         public Highs API, at every random seed of a range.
///
///         A mechanism test on a benchmark instance needs a seed whose tree
///         reaches the state the mechanism reacts to, and a change that
///         moves trees can take that state away.  The models here put the
///         solver into that state before any search, so the outcome does not
///         depend on the seed; each case still runs seeds 0 to 39.
///
///          - candidate-one-opt: a user point (kCallbackMipUserSolution at
///            the query after setup, before any incumbent) holds a costed
///            relaxing integer column at 1 that its row does not need.  The
///            one-opt (HighsMipSolverData::candidateOneOpt) offers the point
///            with it at 0 first, so the incumbent at the next query is the
///            moved point; with bilevel_candidate_one_opt off it is the
///            point as given.
///          - singleton-compl-equation: the row of a row pair is an integer
///            equation with one column, which the singleton-row rule keeps
///            for the pair.  It reaches the gcd substitution of all-integer
///            equations in rowPresolve (HPresolve.cpp) with no other integer
///            entry (gcd 0); without the skip there the run stops on SIGFPE
///            (issue #279).
// -----------------------------------------------------------------------------

#define CATCH_CONFIG_MAIN
#include <cmath>
#include <string>
#include <vector>

#include "ComplTestModels.hpp"
#include "Highs.h"
#include "catch.hpp"

using namespace compl_test_models;

namespace {

constexpr int kNumSeeds = 40;

// buildModel(4) with a leader block appended: integer columns r (cost 3),
// x1 and x2 (cost -1) in the row x1 + x2 - r <= 1.  r relaxes the row the
// way a relaxing binary of the generalized-interdiction family does: it is
// needed only when x1 and x2 are both 1.  r comes first, so the one-opt
// reaches it before x2.
struct OneOptModel {
  ComplModel m;
  HighsInt r = -1;
  HighsInt x1 = -1;
};

OneOptModel buildOneOptModel() {
  OneOptModel o;
  o.m = buildModel(4);
  HighsLp& lp = o.m.lp;
  const HighsInt base = lp.num_col_;
  o.r = base;
  o.x1 = base + 1;
  const std::vector<double> cost = {3.0, -1.0, -1.0};
  const std::vector<double> coef = {-1.0, 1.0, 1.0};
  const HighsInt row = lp.num_row_;
  lp.num_row_ += 1;
  lp.row_lower_.push_back(-kHighsInf);
  lp.row_upper_.push_back(1.0);
  lp.integrality_.assign(base, HighsVarType::kContinuous);
  for (HighsInt k = 0; k < 3; ++k) {
    lp.col_cost_.push_back(cost[k]);
    lp.col_lower_.push_back(0.0);
    lp.col_upper_.push_back(1.0);
    lp.integrality_.push_back(HighsVarType::kInteger);
    lp.a_matrix_.index_.push_back(row);
    lp.a_matrix_.value_.push_back(coef[k]);
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
  }
  lp.num_col_ += 3;
  return o;
}

struct OneOptRun {
  std::vector<double> point;
  int offers = 0;
  // The incumbent at the first query after the offer.
  double bound_after_offer = kHighsInf;
  bool seen_after_offer = false;
};

// The incumbent the solver holds right after taking the user point.
OneOptRun runOneOpt(const OneOptModel& o, bool one_opt, HighsInt seed) {
  Highs h;
  h.setOptionValue("output_flag", false);
  REQUIRE(h.setOptionValue("random_seed", seed) == HighsStatus::kOk);
  REQUIRE(h.setOptionValue("bilevel_candidate_one_opt", one_opt) ==
          HighsStatus::kOk);
  REQUIRE(h.passModel(o.m.lp) == HighsStatus::kOk);
  for (const PairSpec& p : o.m.pairs)
    REQUIRE(h.addComplementarityPair(p.s, p.lam, p.at_upper) ==
            HighsStatus::kOk);
  for (const RowPairSpec& rp : o.m.row_pairs)
    REQUIRE(h.addComplementarityRowPair(rp.row, rp.lam, 1) ==
            HighsStatus::kOk);
  OneOptRun run;
  // The pair block at 0 satisfies every pair and row; x1 = 1 and r = 1,
  // which the row does not need: objective -1 + 3 = 2.
  run.point.assign(o.m.lp.num_col_, 0.0);
  run.point[o.x1] = 1.0;
  run.point[o.r] = 1.0;
  auto callback = [](int type, const std::string&,
                     const HighsCallbackOutput* out, HighsCallbackInput* in,
                     void* data) {
    OneOptRun& run = *static_cast<OneOptRun*>(data);
    if (type != kCallbackMipUserSolution) return;
    if (run.offers > 0) {
      if (!run.seen_after_offer) {
        run.bound_after_offer = out->mip_primal_bound;
        run.seen_after_offer = true;
      }
      return;
    }
    if (out->external_solution_query_origin !=
        kExternalMipSolutionQueryOriginAfterSetup)
      return;
    ++run.offers;
    in->user_has_solution = true;
    in->user_solution = run.point;
  };
  REQUIRE(h.setCallback(callback, &run) == HighsStatus::kOk);
  REQUIRE(h.startCallback(kCallbackMipUserSolution) == HighsStatus::kOk);
  h.run();
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  return run;
}

// Integer column x in [0, 10] in the row pair's row 3 x = 6 and in
// x + lam + z <= 12; lam (the pair's dual) and z have objective -1 and
// -1/2.  Optimum x = 2, lam = 10, z = 0: -12.
HighsLp buildSingletonEquationModel() {
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 2;
  lp.col_cost_ = {-1.0, -1.0, -0.5};
  lp.col_lower_ = {0.0, 0.0, 0.0};
  lp.col_upper_ = {10.0, 10.0, 10.0};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous,
                     HighsVarType::kInteger};
  lp.row_lower_ = {6.0, -kHighsInf};
  lp.row_upper_ = {6.0, 12.0};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 2, 3, 4};
  lp.a_matrix_.index_ = {0, 1, 1, 1};
  lp.a_matrix_.value_ = {3.0, 1.0, 1.0, 1.0};
  // Set on the model: addComplementarityRowPair refuses an equation row
  // (its pair is resolved); presolve reaches the row before it releases
  // the pair.
  lp.bilevel_.row_pairs.push_back({0, 1, /*at_upper=*/true, 6.0});
  return lp;
}

}  // namespace

TEST_CASE("candidate-one-opt-moves-a-user-point", "[mechanism_models]") {
  const OneOptModel o = buildOneOptModel();
  for (HighsInt seed = 0; seed < kNumSeeds; ++seed) {
    CAPTURE(seed);
    // On: the point with r at 0 is taken, objective -1.
    const OneOptRun on = runOneOpt(o, true, seed);
    REQUIRE(on.offers == 1);
    REQUIRE(on.seen_after_offer);
    REQUIRE(std::fabs(on.bound_after_offer - (-1.0)) <= 1e-9);
    // Off: the point as given, objective 2.
    const OneOptRun off = runOneOpt(o, false, seed);
    REQUIRE(off.offers == 1);
    REQUIRE(off.seen_after_offer);
    REQUIRE(std::fabs(off.bound_after_offer - 2.0) <= 1e-9);
  }
}

TEST_CASE("singleton-compl-equation-presolve", "[mechanism_models]") {
  const HighsLp lp = buildSingletonEquationModel();
  for (HighsInt seed = 0; seed < kNumSeeds; ++seed) {
    CAPTURE(seed);
    Highs h;
    h.setOptionValue("output_flag", false);
    REQUIRE(h.setOptionValue("random_seed", seed) == HighsStatus::kOk);
    REQUIRE(h.passModel(lp) == HighsStatus::kOk);
    h.run();
    REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(std::fabs(h.getInfo().objective_function_value - (-12.0)) <=
            1e-9);
  }
}
