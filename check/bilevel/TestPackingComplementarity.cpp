#define CATCH_CONFIG_MAIN
#include "catch.hpp"

#include "Highs.h"
#include "bilevel/core/kkt_reformulation.h"
#include "bilevel/core/solver.h"
#include "mip/HighsPackingPriceCuts.h"
#include "mip/HighsComplementarityBranching.h"
#include "mip/HighsMipSolver.h"
#include "bilevel/core/dual_vertex_search.h"

namespace hb = highs::bilevel::core;
namespace {
std::string stem(const char* name) {
  return std::string(HBS_PACKING_INSTANCE_ROOT) + "/" + name;
}
}

TEST_CASE("Packing KKT publishes original column metadata and finite price caps",
          "[packing_compl]") {
  const auto path = stem("synth_packing_price");
  bool bounds = true;
  SECTION("default bounds") {}
  SECTION("raw option disables initial and adaptive price bounds") { bounds = false; }
  hb::KktReformulation problem(path + ".mps", path + ".aux");
  if (!bounds) problem.configure_packing_price_support(
      {{"mip_packing_price_bounds", "false"}});
  problem.build_model();
  const auto& lp = problem.kkt_model().getLp();
  const auto& packing = lp.bilevel_.packing_price;
  REQUIRE(packing.resources.size() == 1);
  REQUIRE(packing.items.size() == 2);
  REQUIRE(packing.published_num_col == lp.num_col_);
  const auto& resource = packing.resources[0];
  CHECK(resource.capacity == 1.0);
  CHECK(resource.initial_cap >= 2.0);
  CHECK(resource.initial_cap < 2.0 + 1e-12);
  CHECK(lp.col_lower_[resource.dual_col] >= 0.0);
  if (bounds) {
    CHECK(lp.col_upper_[resource.dual_col] == resource.initial_cap);
    CHECK(problem.derived_lambda_ub(0) == resource.initial_cap);
  } else {
    CHECK(lp.col_upper_[resource.dual_col] == kHighsInf);
    CHECK(problem.derived_lambda_ub(0) == -1.0);
  }
  CHECK_FALSE(lp.bilevel_.row_pairs.empty());
  for (int j = 0; j < 2; ++j) {
    CHECK(packing.items[j].leader_col == j);
    CHECK(packing.items[j].follower_col == j + 2);
    CHECK(packing.items[j].profit == 1.0);
    REQUIRE(packing.items[j].coefficients.size() == 1);
    CHECK(packing.items[j].coefficients[0].resource == 0);
  }

  // Public structural edits must invalidate this certificate even when
  // the model width stays unchanged. This is a live, failing-control check.
  Highs edited;
  REQUIRE(edited.passModel(lp) == HighsStatus::kOk);
  REQUIRE_FALSE(edited.getLp().bilevel_.packing_price.empty());
  const HighsInt index = 0;
  const double coefficient = 1.0;
  REQUIRE(edited.addRow(-kHighsInf, 1.0, 1, &index, &coefficient) == HighsStatus::kOk);
  CHECK_FALSE(edited.getLp().bilevel_.packing_price.empty());
  REQUIRE(edited.changeColCost(2, 2.0) == HighsStatus::kOk);
  CHECK(edited.getLp().bilevel_.packing_price.empty());
}

TEST_CASE("Packing KKT detector refuses original ranged rows", "[packing_compl]") {
  const auto path = stem("synth_packing_price_ranged");
  hb::KktReformulation problem(path + ".mps", path + ".aux");
  problem.build_model();
  CHECK(problem.kkt_model().getLp().bilevel_.packing_price.empty());
}

TEST_CASE("Packing complementarity and baseline preserve known LP and MIP optima",
          "[packing_compl]") {
  auto mode = hb::RelaxationMode::LP_LP;
  double optimum = 0.5;
  std::string policy;
  bool bounds = true;
  std::string presolve = "on";
  bool scaled = false;
  bool response = true;
  const char* instance = "synth_packing_price";
  SECTION("automatic KKT rule with presolve") {}
  SECTION("automatic KKT rule without presolve") { presolve = "off"; }
  SECTION("named resource rule") { policy = "packing-resource"; }
  SECTION("explicit max product with price bounds") { policy = "max-product"; }
  SECTION("explicit max product without price bounds") {
    policy = "max-product"; bounds = false;
  }
  SECTION("resource rule without price bounds") {
    policy = "packing-resource"; bounds = false;
  }
  SECTION("ordinary pairs without the representative response restriction") { response = false; }
  SECTION("leader integrality remains active") {
    mode = hb::RelaxationMode::MIP_LP; optimum = 1.0;
  }
  SECTION("user objective scaling conservatively clears metadata") { scaled = true; }
  SECTION("two resource prices with independently proved optimum") {
    instance = "synth_packing_price_two"; optimum = 3.0;
  }
  const auto path = stem(instance);
  hb::KktReformulation problem(path + ".mps", path + ".aux", mode);
  hb::HiGHSBilevelSolver solver(problem);
  hb::Options options;
  options.packing_price_search(false);
  options.time_limit(10);
  options.presolve(presolve);
  if (!policy.empty()) options.add_highs_option(
      "mip_complementarity_branching_policy", policy);
  if (!bounds) options.add_highs_option("mip_packing_price_bounds", "false");
  if (!response) options.add_highs_option("mip_packing_response_pairs", "false");
  if (scaled) options.add_highs_option("user_objective_scale", "-1");
  solver.solve(options);
  REQUIRE(solver.status() == hb::StatusCode::OPTIMAL);
  CHECK(solver.incumbent() == Approx(optimum).margin(1e-6));
  CHECK(solver.best_bound() <= optimum + 1e-6);
  CHECK(solver.packing_price_result() == nullptr);
  const auto& lp = problem.kkt_model().getLp();
  CHECK(lp.bilevel_.packing_price.empty() == scaled);
  for (int j = 0; j < 2; ++j) {
    const bool integer = !lp.integrality_.empty() &&
        lp.integrality_[j] == HighsVarType::kInteger;
    CHECK(integer == (mode == hb::RelaxationMode::MIP_LP));
  }
}

TEST_CASE("Response pairs preserve a noncanonical optimal full KKT witness",
          "[packing_compl]") {
  const auto path = stem("synth_packing_response");
  bool response = true;
  SECTION("canonical response pairs") {}
  SECTION("ordinary-pair control") { response = false; }
  hb::KktReformulation problem(path + ".mps", path + ".aux");
  if (!response) problem.configure_packing_price_support(
      {{"mip_packing_response_pairs", "false"}});
  problem.build_model();
  HighsLp lp = problem.kkt_model().getLp();
  lp.ensureColwise();
  REQUIRE(problem.packing_response_mode() == response);
  REQUIRE(lp.bilevel_.packing_price.items.size() == 2);
  const auto& item = lp.bilevel_.packing_price.items[1];
  std::vector<double> full(lp.num_col_, 0.0);
  // x=(0,1), y=(.5,0), pi=1, q=(0,1.5), muLB=(0,.5).
  // Original feasible primal has objective .5. Its stationarity uses
  // q2-muLB2=1; canonicalization must preserve that difference and primal.
  full[1] = 1.0; full[2] = 0.5;
  full[lp.bilevel_.packing_price.resources[0].dual_col] = 1.0;
  full[item.cap_dual_col] = 1.5; full[item.lower_dual_col] = 0.5;
  problem.normalize_packing_response_duals(full);
  if (response) {
    CHECK(full[item.cap_dual_col] == 1.0);
    CHECK(full[item.lower_dual_col] == 0.0);
  } else {
    CHECK(full[item.cap_dual_col] == 1.5);
    CHECK(full[item.lower_dual_col] == 0.5);
  }
  CHECK(full[1] == 1.0); CHECK(full[2] == 0.5);
  CHECK(full[item.cap_dual_col] - full[item.lower_dual_col] == 1.0);
  std::vector<double> activity(lp.num_row_, 0.0);
  double objective = lp.offset_;
  for (HighsInt j = 0; j < lp.num_col_; ++j) {
    CHECK(full[j] >= lp.col_lower_[j] - 1e-9);
    CHECK(full[j] <= lp.col_upper_[j] + 1e-9);
    objective += lp.col_cost_[j] * full[j];
    for (HighsInt k = lp.a_matrix_.start_[j]; k < lp.a_matrix_.start_[j+1]; ++k)
      activity[lp.a_matrix_.index_[k]] += lp.a_matrix_.value_[k] * full[j];
  }
  CHECK(objective == 0.5);
  for (HighsInt i = 0; i < lp.num_row_; ++i) {
    CHECK(activity[i] >= lp.row_lower_[i] - 1e-9);
    CHECK(activity[i] <= lp.row_upper_[i] + 1e-9);
  }
  for (const auto& pair : lp.bilevel_.pairs) {
    const double residual = pair.at_upper ? pair.bound_val - full[pair.first]
                                         : full[pair.first] - pair.bound_val;
    CHECK(std::min(std::abs(residual), std::abs(full[pair.second])) <= 1e-9);
  }
  hb::DualVertexSearch dvs(problem.kkt_model(), 4, problem.instance_data().num_ll_duals());
  CHECK(dvs.ok() == !response);
}

TEST_CASE("Quadratic objective installation invalidates packing budget metadata",
          "[packing_compl]") {
  const auto path = stem("synth_packing_price");
  hb::KktReformulation problem(path + ".mps", path + ".aux");
  problem.build_model();
  Highs model;
  REQUIRE(model.passModel(problem.kkt_model().getLp()) == HighsStatus::kOk);
  REQUIRE_FALSE(model.getLp().bilevel_.packing_price.empty());
  REQUIRE(model.passHessian(HighsHessian()) == HighsStatus::kOk);
  REQUIRE_FALSE(model.getLp().bilevel_.packing_price.empty());
  HighsHessian hessian;
  hessian.dim_ = model.getNumCol();
  hessian.start_.assign(hessian.dim_ + 1, 1);
  hessian.start_[0] = 0;
  hessian.index_ = {0}; hessian.value_ = {1.0};
  REQUIRE(model.passHessian(std::move(hessian)) == HighsStatus::kOk);
  CHECK(model.getLp().bilevel_.packing_price.empty());
}

TEST_CASE("Packing cleanup floats cap duals and repairs without input-dual fixings",
          "[packing_compl]") {
  const auto path = stem("synth_packing_response");
  hb::KktReformulation problem(path + ".mps", path + ".aux");
  problem.build_model();
  HighsLp lp = problem.kkt_model().getLp();
  lp.ensureColwise();
  auto& packing = lp.bilevel_.packing_price;
  packing.mapped_generation = 1;  // Current root model for this direct fixture.
  REQUIRE(packing.items.size() == 2);
  const auto item1 = packing.items[0], item2 = packing.items[1];
  const auto pi = packing.resources[0].dual_col;
  bool refuse = false;
  double q_scale = 1, mu_scale = 1;
  SECTION("repair a canonical input whose dual values are wrong") {}
  SECTION("unequal pure scales preserve original multiplier differences") {
    q_scale = 2; mu_scale = 0.5;
    const auto certificate = packing;
    Highs scaled; REQUIRE(scaled.passModel(lp) == HighsStatus::kOk);
    REQUIRE(scaled.scaleCol(item1.cap_dual_col, q_scale) == HighsStatus::kOk);
    REQUIRE(scaled.scaleCol(item1.lower_dual_col, mu_scale) == HighsStatus::kOk);
    lp = scaled.getLp(); lp.ensureColwise();
    lp.bilevel_.packing_price = certificate;
    lp.bilevel_.packing_price.items[0].cap_dual_scale = q_scale;
    lp.bilevel_.packing_price.items[0].lower_dual_scale = mu_scale;
  }
  SECTION("missing metadata keeps first members fixed") {
    packing.clear(); refuse = true;
  }
  SECTION("stale generation keeps first members fixed") {
    packing.mapped_generation = 0; refuse = true;
  }
  SECTION("nonzero cap-dual cost refuses the float exception") {
    lp.col_cost_[item1.cap_dual_col] = 1.0; refuse = true;
  }
  HighsOptions options; options.output_flag = false;
  HighsCallback callback(nullptr); HighsSolution solution;
  HighsMipSolver solver(callback, options, lp, solution);
  solver.mipdata_ = std::make_unique<HighsMipSolverData>(solver);
  auto& mip = *solver.mipdata_;
  mip.feastol = options.mip_feasibility_tolerance;
  HighsSparseMatrix row = lp.a_matrix_;
  row.ensureRowwise();
  mip.ARstart_ = row.start_; mip.ARindex_ = row.index_; mip.ARvalue_ = row.value_;
  auto& cleanup = mip.lambda_cleanup_;
  cleanup.build(mip);
  REQUIRE(cleanup.built);
  if (refuse) {
    CHECK(cleanup.cleanup_col_of[item1.cap_dual_col] == -1);
    return;
  }
  REQUIRE(cleanup.cleanup_col_of[item1.cap_dual_col] >= 0);
  REQUIRE(cleanup.cleanup_col_of[item2.cap_dual_col] >= 0);
  CHECK(cleanup.cleanup_col_of[item1.leader_col] == -1);
  CHECK(cleanup.cleanup_col_of[item1.follower_col] == -1);
  REQUIRE(cleanup.packing_response_pairs.size() == 2);

  // x=(1,0), y=(0,.5) has a KKT completion pi=2, q=(0,0),
  // muLB=(1,0). The INPUT q=(.5,1.5), pi=.5 is canonical but
  // invalid. Pinning muLB1=0 from its input q1 would falsely reject it.
  std::vector<double> input(lp.num_col_, 0.0);
  input[item1.leader_col] = 1.0; input[item2.follower_col] = 0.5;
  input[pi] = 0.5;
  input[item1.cap_dual_col] = 0.5 / q_scale; input[item2.cap_dual_col] = 1.5;
  std::vector<double> repaired = input;
  HighsLambdaCleanupWorker worker;
  double residual = kHighsInf;
  REQUIRE(cleanup.repairAtFixedPrimal(mip, input, worker, repaired, residual));
  CHECK(residual <= options.mip_feasibility_tolerance);
  CHECK(repaired[pi] == Approx(2.0).margin(1e-6));
  CHECK(repaired[item1.cap_dual_col] == Approx(0.0).margin(1e-6));
  CHECK(repaired[item1.lower_dual_col] == Approx(1.0 / mu_scale).margin(1e-6));
  CHECK(repaired[item1.leader_col] == input[item1.leader_col]);
  CHECK(repaired[item2.follower_col] == input[item2.follower_col]);
  double bound_miss, row_miss, int_miss, compl_miss;
  HighsCDouble objective;
  CHECK(solver.solutionFeasible(&lp, repaired, nullptr, bound_miss, row_miss,
                               int_miss, compl_miss, objective));
  // A valid original noncanonical dual: q1=.5, mu1=1.5, pi=2.
  // Under unequal scales current (.25,3) must become (0,2), not (0,2.75).
  repaired[item1.cap_dual_col] = 0.5 / q_scale;
  repaired[item1.lower_dual_col] = 1.5 / mu_scale;
  cleanup.normalizePackingResponseDuals(repaired);
  CHECK(repaired[item1.cap_dual_col] == 0.0);
  CHECK(repaired[item1.lower_dual_col] == Approx(1.0 / mu_scale).margin(1e-6));
  CHECK(solver.solutionFeasible(&lp, repaired, nullptr, bound_miss, row_miss,
                               int_miss, compl_miss, objective));
}

TEST_CASE("Packing response promotion offers a satisfied pair and refuses resolved pins",
          "[packing_compl]") {
  HighsLp lp; lp.num_col_ = 9; lp.num_row_ = 0;
  lp.col_cost_.assign(9, 0); lp.col_lower_.assign(9, 0);
  lp.col_upper_.assign(9, 2); lp.a_matrix_.start_.assign(10, 0);
  lp.bilevel_.pairs = {{5,7,false,0}, {6,8,false,0}};
  auto& data = lp.bilevel_.packing_price;
  data.published_num_col = 9;
  data.resources.push_back({4,1,2,2});
  for (int j = 0; j < 2; ++j) {
    HighsLp::HighsPackingPriceData::Item item;
    item.cap_dual_col = 5+j; item.lower_dual_col = 7+j;
    item.response_pair_index = j; item.profit = 1;
    item.coefficients.push_back({0,1}); data.items.push_back(item);
  }
  std::vector<double> point(9, 0); point[4] = 1;
  std::vector<HighsComplBranchCandidate> candidates(1), promoted;
  candidates[0].value.primal = 1; candidates[0].value.dual = 1;
  HighsComplBranchContext ctx(candidates, promoted, 1e-6);
  ctx.packing_price = &data; ctx.lp_solution = &point;
  REQUIRE(complBranchPackingResponsePair(ctx, lp) == 0);
  HighsComplBranchCandidate offer; offer.pair_index = 0;
  offer.value.primal_col = 5; offer.value.dual_col = 7;
  offer.value.primal = 0; offer.value.dual = 0; offer.value.violation = 0;
  promoted.push_back(offer);
  auto policy = ComplementarityBranchingPolicyRegistry::create("packing-resource");
  const auto selected = policy->select(ctx);
  CHECK(selected.source == HighsComplBranchSelection::Source::kPromoted);
  CHECK(selected.index == 0);
  SECTION("zero pin on one first member removes that offer") {
    lp.col_upper_[5] = 0;
    CHECK(complBranchPackingResponsePair(ctx, lp) == 1);
  }
  SECTION("both response pairs already resolved") {
    lp.col_upper_[7] = 0; lp.col_upper_[8] = 0;
    CHECK(complBranchPackingResponsePair(ctx, lp) == -1);
  }
  SECTION("stale native pair reference is refused") {
    lp.bilevel_.pairs[0].bound_val = 1; lp.bilevel_.pairs[1].first = 0;
    CHECK(complBranchPackingResponsePair(ctx, lp) == -1);
  }
  SECTION("no ordinary violated decision means no promotion") {
    candidates.clear(); CHECK(complBranchPackingResponsePair(ctx, lp) == -1);
  }
  SECTION("price row units leave the promotion unchanged") {
    data.resources[0].initial_cap /= 10;
    data.resources[0].capacity *= 10;
    for (auto& item : data.items) item.coefficients[0].value *= 10;
    point[4] /= 10; lp.col_upper_[4] /= 10;
    CHECK(complBranchPackingResponsePair(ctx, lp) == 0);
  }
}

TEST_CASE("Packing incumbent caps require a finite certified value and restore offset",
          "[packing_compl]") {
  CHECK(packingPriceIncumbentUpperBound(kHighsInf, -1e20, 10.0, 1e-6) == kHighsInf);
  CHECK(packingPriceIncumbentUpperBound(
      std::numeric_limits<double>::quiet_NaN(), 0.0, 10.0, 1e-6) == kHighsInf);
  CHECK(packingPriceIncumbentUpperBound(1.0, -2.0, 10.0, 1e-6) == kHighsInf);
  const double cap_budget = packingPriceIncumbentUpperBound(2.0, 3.0, 10.0, 1e-6);
  CHECK(cap_budget >= 5.0);
  CHECK(cap_budget < 5.001);
  // A large profit sum must increase padding even when the incumbent is small.
  CHECK(packingPriceIncumbentUpperBound(2.0, 3.0, 1e6, 1e-6) > cap_budget);
}

TEST_CASE("Packing price build option rejects malformed values", "[packing_compl]") {
  const auto path = stem("synth_packing_price");
  hb::KktReformulation problem(path + ".mps", path + ".aux");
  CHECK_THROWS_AS(problem.configure_packing_price_support(
      {{"mip_packing_price_bounds", "maybe"}}), std::invalid_argument);
}

TEST_CASE("Packing resource policy changes a controlled pick and preserves fallback",
          "[packing_compl]") {
  HighsLp::HighsPackingPriceData data;
  data.resources.push_back({4, 1.0, 2.0, 2.0});
  data.published_num_col = 9;
  for (int j = 0; j < 2; ++j) {
    HighsLp::HighsPackingPriceData::Item item;
    item.leader_col = j; item.follower_col = j + 2;
    item.cap_dual_col = j + 5; item.lower_dual_col = j + 7;
    item.profit = 1.0; item.coefficients.push_back({0, 1.0});
    data.items.push_back(item);
  }
  std::vector<double> point(9, 0.5);
  std::vector<HighsComplBranchCandidate> candidates(2), promoted;
  candidates[0].pair_index = 0;
  candidates[0].value.dual_col = 4;
  candidates[0].value.primal = 2.0;
  candidates[0].value.dual = 0.5;
  candidates[0].value.is_row = true;
  candidates[1].pair_index = 1;
  candidates[1].value.dual_col = 8;
  candidates[1].value.primal = 0.5;
  candidates[1].value.dual = 3.0;
  HighsComplBranchContext ctx(candidates, promoted, 1e-6);
  ctx.packing_price = &data; ctx.lp_solution = &point;
  auto baseline = ComplementarityBranchingPolicyRegistry::create("max-product");
  auto policy = ComplementarityBranchingPolicyRegistry::create("packing-resource");
  REQUIRE(policy != nullptr);
  REQUIRE(baseline != nullptr);
  CHECK(baseline->select(ctx).index == 1);
  REQUIRE(policy->select(ctx).index == 0);
  const double original_score = policy->select(ctx).score;

  SECTION("stale column stamp falls back to max product") {
    data.published_num_col = 8;
    CHECK(policy->select(ctx).index == 1);
  }
  SECTION("missing metadata falls back to max product") {
    ctx.packing_price = nullptr;
    CHECK(policy->select(ctx).index == 1);
  }
  SECTION("resource row units do not alter the preference") {
    data.resources[0].capacity *= 10;
    data.resources[0].initial_cap /= 10;
    for (auto& item : data.items) item.coefficients[0].value *= 10;
    point[4] /= 10;
    candidates[0].value.primal *= 10;
    candidates[0].value.dual /= 10;
    CHECK(policy->select(ctx).index == 0);
    CHECK(policy->select(ctx).score == Approx(original_score).margin(1e-12));
  }
  SECTION("cleanup signal is retained with weighted ranking") {
    std::vector<double> cleaned = {0.0, 3.0};
    ctx.cleaned_dual = &cleaned;
    CHECK(policy->select(ctx).index == 1);
    CHECK(policy->select(ctx).cleanup_changed_pick);
  }
}

TEST_CASE("Packing policy selects automatically while explicit rules take precedence",
          "[packing_compl]") {
  HighsOptions options;
  HighsLp::HighsPackingPriceData data;
  data.resources.push_back({4, 1.0, 2.0, 2.0});
  REQUIRE(complementarityBranchingPolicyName(options, data) == "packing-resource");
  CHECK(complementarityBranchingPolicyName(options) == "max-product");
  options.mip_complementarity_branching_policy = "max-product";
  CHECK(complementarityBranchingPolicyName(options, data) == "max-product");
  options.mip_complementarity_branching_policy = "misspelled";
  bool unknown = false;
  CHECK(complementarityBranchingPolicyName(options, data, &unknown) == "max-product");
  CHECK(unknown);
  options.mip_complementarity_branching_policy.clear();
  options.mip_complementarity_branching_rule = 1;
  CHECK(complementarityBranchingPolicyName(options, data) == "pseudocost");
}

TEST_CASE("Packing metadata remaps from immutable originals across restarts",
          "[packing_compl]") {
  HighsLp original;
  original.num_col_ = 9; original.num_row_ = 0;
  original.col_cost_.assign(9, 0.0);
  original.col_lower_.assign(9, 0.0);
  original.col_upper_.assign(9, 2.0);
  original.a_matrix_.start_.assign(10, 0);
  original.bilevel_.pairs = {{5,7,false,0}, {6,8,false,0}};
  auto& certificate = original.bilevel_.packing_price;
  certificate.resources.push_back({4, 1.0, 2.0, 2.0});
  certificate.total_profit = 2.0;
  certificate.published_num_col = 9;
  certificate.mapped_generation = 0;
  for (int j = 0; j < 2; ++j) {
    HighsLp::HighsPackingPriceData::Item item;
    item.leader_col = j; item.follower_col = j + 2;
    item.cap_dual_col = j + 5; item.lower_dual_col = j + 7;
    item.profit = 1.0; item.coefficients.push_back({0, 1.0});
    certificate.items.push_back(item);
  }
  HighsOptions options; options.output_flag = false;
  HighsCallback callback(nullptr); HighsSolution solution;
  HighsMipSolver solver(callback, options, original, solution);
  solver.mipdata_ = std::make_unique<HighsMipSolverData>(solver);
  auto& mip = *solver.mipdata_;
  mip.postSolveStack.initializeIndexMaps(0, 9);
  mip.presolvedModel = original;

  SECTION("identity mapping and transformed-column refusal") {
    mip.remapPackingPriceData();
    REQUIRE(mip.presolvedModel.bilevel_.packing_price.resources.size() == 1);
    CHECK(mip.presolvedModel.bilevel_.packing_price.resources[0].dual_col == 4);
    CHECK(mip.presolvedModel.bilevel_.packing_price.items[0].response_pair_index == 0);
    // Calibration: mark a pure scale (same width, in-range indices). The
    // exact production identity gate must now drop the resource certificate.
    mip.postSolveStack.linearTransform(4, 2.0, 0.0);
    mip.remapPackingPriceData();
    CHECK(mip.presolvedModel.bilevel_.packing_price.resources.empty());
  }
  SECTION("positive dual scales compose across restarts; shifts are refused") {
    mip.postSolveStack.linearTransform(5, 2.0, 0.0);
    mip.postSolveStack.linearTransform(7, 0.5, 0.0);
    mip.remapPackingPriceData();
    auto item = mip.presolvedModel.bilevel_.packing_price.items[0];
    REQUIRE(item.cap_dual_col == 5); REQUIRE(item.lower_dual_col == 7);
    CHECK(item.cap_dual_scale == 2); CHECK(item.lower_dual_scale == 0.5);
    CHECK(item.response_pair_index == 0);
    mip.postSolveStack.compressIndexMaps({}, {-1,0,1,2,3,4,5,6,7});
    mip.presolvedModel.num_col_ = 8; mip.presolvedModel.col_lower_.resize(8);
    mip.presolvedModel.bilevel_.pairs = {{4,6,false,0}, {5,7,false,0}};
    mip.postSolveStack.linearTransform(4, 4.0, 0.0);
    mip.postSolveStack.linearTransform(6, 2.0, 0.0);
    mip.numRestarts = 1; mip.remapPackingPriceData();
    item = mip.presolvedModel.bilevel_.packing_price.items[0];
    CHECK(item.cap_dual_col == 4); CHECK(item.lower_dual_col == 6);
    CHECK(item.cap_dual_scale == 8); CHECK(item.lower_dual_scale == 1);
    CHECK(item.response_pair_index == 0);
    mip.postSolveStack.linearTransform(4, 1.0, 0.25);
    mip.remapPackingPriceData();
    item = mip.presolvedModel.bilevel_.packing_price.items[0];
    CHECK(item.cap_dual_col == -1); CHECK(item.response_pair_index == -1);
  }
  SECTION("negative dual scales are refused") {
    mip.postSolveStack.linearTransform(5, -2.0, 0.0);
    mip.remapPackingPriceData();
    CHECK(mip.presolvedModel.bilevel_.packing_price.items[0].cap_dual_col == -1);
  }
  SECTION("copied scale metadata composes with a new solve's map") {
    certificate.items[0].cap_dual_scale = 2;
    certificate.items[0].lower_dual_scale = 0.5;
    mip.postSolveStack.linearTransform(5, 4.0, 0.0);
    mip.postSolveStack.linearTransform(7, 2.0, 0.0);
    mip.remapPackingPriceData();
    const auto& item = mip.presolvedModel.bilevel_.packing_price.items[0];
    CHECK(item.cap_dual_scale == 8); CHECK(item.lower_dual_scale == 1);
  }
  SECTION("removed optional dual associations do not erase items") {
    mip.postSolveStack.compressIndexMaps({}, {0,1,2,3,4,5,6,-1,7});
    mip.presolvedModel.num_col_ = 8;
    mip.presolvedModel.col_lower_.resize(8);
    mip.remapPackingPriceData();
    REQUIRE(mip.presolvedModel.bilevel_.packing_price.items.size() == 2);
    CHECK(mip.presolvedModel.bilevel_.packing_price.items[0].lower_dual_col == -1);
    CHECK(mip.presolvedModel.bilevel_.packing_price.items[1].lower_dual_col == 7);
  }
  SECTION("cumulative restart maps original columns exactly once") {
    mip.postSolveStack.compressIndexMaps({}, {-1,0,1,2,3,4,5,-1,6});
    mip.presolvedModel.num_col_ = 7;
    mip.presolvedModel.col_lower_.resize(7);
    mip.remapPackingPriceData();
    REQUIRE(mip.presolvedModel.bilevel_.packing_price.resources.size() == 1);
    REQUIRE(mip.presolvedModel.bilevel_.packing_price.items.size() == 2);
    CHECK(mip.presolvedModel.bilevel_.packing_price.resources[0].dual_col == 3);
    CHECK(mip.presolvedModel.bilevel_.packing_price.items[0].leader_col == -1);
    CHECK(mip.presolvedModel.bilevel_.packing_price.items[1].leader_col == 0);
    mip.numRestarts = 1;
    mip.postSolveStack.compressIndexMaps({}, {-1,0,1,2,3,4,5});
    mip.presolvedModel.num_col_ = 6;
    mip.presolvedModel.col_lower_.resize(6);
    mip.remapPackingPriceData();
    REQUIRE(mip.presolvedModel.bilevel_.packing_price.resources.size() == 1);
    CHECK(mip.presolvedModel.bilevel_.packing_price.resources[0].dual_col == 2);
    REQUIRE(mip.presolvedModel.bilevel_.packing_price.items.size() == 2);
    CHECK(mip.presolvedModel.bilevel_.packing_price.items[1].leader_col == -1);
    CHECK(mip.presolvedModel.bilevel_.packing_price.total_profit == 2.0);
    CHECK(mip.presolvedModel.bilevel_.packing_price.mapped_generation == 2);
  }
  SECTION("stale original width is refused") {
    certificate.published_num_col = 8;
    mip.remapPackingPriceData();
    CHECK(mip.presolvedModel.bilevel_.packing_price.empty());
  }
  SECTION("sub-MIP refuses global incumbent support") {
    solver.submip = true;
    mip.remapPackingPriceData();
    CHECK(mip.presolvedModel.bilevel_.packing_price.empty());
  }
}
