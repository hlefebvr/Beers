#define CATCH_CONFIG_MAIN
#include "catch.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

#include "bilevel/core/packing_price_search.h"
#include "bilevel/core/solver.h"
#include "bilevel/data/instance_loader.h"

namespace pp = highs::bilevel::core::packing_price;
namespace hb = highs::bilevel;
using Instance = highs::bilevel::util::InstanceData;

namespace {
Instance load(const char* name) {
  const std::string stem = std::string(HBS_PRICE_INSTANCE_ROOT) + "/" + name;
  return highs::bilevel::util::InstanceLoader(stem + ".mps", stem + ".aux").get_instance_data();
}

pp::Data one_price() {
  pp::Data data;
  data.item_count = 2;
  data.leader_rows = {{{0, 1}, {1, 1}}};
  data.follower_rows = {{{0, 1}, {1, 1}}};
  data.d = {1.5}; data.b = {1}; data.p = {1, 1};
  return data;
}

pp::Data two_prices() {
  pp::Data data;
  data.item_count = 3;
  data.leader_rows = {{{0, 2}, {1, 3}, {2, 1}}};
  data.follower_rows = {{{0, 2}, {1, 1}, {2, 3}}, {{0, 1}, {1, 4}, {2, 2}}};
  data.d = {2.5}; data.b = {2, 3}; data.p = {3, 4, 2};
  return data;
}

double activity(const pp::Row& row, const std::vector<double>& point) {
  long double sum = 0;
  for (const auto& entry : row) sum += (long double)entry.value * point[entry.column];
  return (double)sum;
}

void check_witness(const pp::Data& data, const pp::Result& result) {
  REQUIRE(result.has_incumbent);
  REQUIRE(result.x.size() == data.p.size());
  REQUIRE(result.y.size() == data.p.size());
  REQUIRE(result.q.size() == data.p.size());
  REQUIRE(result.pi.size() == data.b.size());
  std::vector<double> x(data.item_count);
  for (int j = 0; j < data.item_count; ++j) {
    x[j] = result.x[data.leader_column.empty() ? j : data.leader_column[j]];
    CHECK(x[j] >= 0); CHECK(x[j] <= 1);
    CHECK(result.y[j] >= 0); CHECK(result.y[j] <= 1 - x[j] + 1e-10);
    long double price = result.q[j];
    for (size_t i = 0; i < data.follower_rows.size(); ++i) {
      CHECK(result.pi[i] >= 0);
      for (const auto& entry : data.follower_rows[i])
        if (entry.column == j) price += (long double)entry.value * result.pi[i];
    }
    CHECK(price >= data.p[j] - 1e-10);
  }
  for (size_t i = 0; i < data.d.size(); ++i)
    CHECK(activity(data.leader_rows[i], x) <= data.d[i] + 1e-10);
  for (size_t i = 0; i < data.b.size(); ++i)
    CHECK(activity(data.follower_rows[i], result.y) <= data.b[i] + 1e-10);
  long double primal = 0, dual = 0;
  for (int j = 0; j < data.item_count; ++j) {
    primal += (long double)data.p[j] * result.y[j];
    dual += (1 - (long double)x[j]) * result.q[j];
  }
  for (size_t i = 0; i < data.b.size(); ++i) dual += (long double)data.b[i] * result.pi[i];
  CHECK(primal <= dual + 1e-9);
  CHECK((double)dual == Approx(result.upper_bound).margin(1e-9));
  CHECK((double)primal == Approx(result.primal_objective).margin(1e-9));
  CHECK(dual - primal <= 1e-7 * std::max(1.0, result.upper_bound));
}
}

TEST_CASE("Packing price search closes independently known continuous optima", "[packing_price]") {
  pp::Options options; options.time_limit = 10; options.relative_gap = 1e-6;
  SECTION("one resource price: min max y1+y2 is one half") {
    const auto data = one_price();
    const auto result = pp::solve(data, options);
    REQUIRE(result.status == pp::Status::kOptimal);
    CHECK(result.lower_bound <= 0.5 + 1e-8);
    CHECK(result.upper_bound >= 0.5 - 1e-8);
    CHECK(result.upper_bound - result.lower_bound <= 1e-6);
    CHECK(result.splits > 0);
    check_witness(data, result);
  }
  SECTION("two prices: independent rational concavity proof gives three") {
    const auto data = two_prices();
    const auto result = pp::solve(data, options);
    REQUIRE(result.status == pp::Status::kOptimal);
    CHECK(result.lower_bound <= 3 + 1e-8);
    CHECK(result.upper_bound >= 3 - 1e-8);
    CHECK(result.upper_bound - result.lower_bound <= 3e-6);
    CHECK(result.price_dimensions == 2);
    check_witness(data, result);
  }
  SECTION("zero optimum retains nonnegative bounds") {
    auto data = one_price(); data.d[0] = 2;
    const auto result = pp::solve(data, options);
    REQUIRE(result.status == pp::Status::kOptimal);
    CHECK(result.lower_bound == 0);
    CHECK(result.upper_bound <= 1e-10);
    check_witness(data, result);
  }
  SECTION("asymmetric analytic optimum checks original leader ordering") {
    auto data = one_price(); data.p = {2, 1};
    data.leader_rows = {{{0, 1}, {1, 2}}};
    data.leader_column = {1, 0};
    const auto result = pp::solve(data, options);
    REQUIRE(result.status == pp::Status::kOptimal);
    CHECK(result.lower_bound <= 0.75 + 1e-8);
    CHECK(result.upper_bound >= 0.75 - 1e-8);
    CHECK(result.x[0] == Approx(0.25).margin(1e-5));
    CHECK(result.x[1] == Approx(1).margin(1e-5));
    check_witness(data, result);
  }
  SECTION("returned leader respects the original column permutation") {
    auto data = two_prices(); data.leader_column = {2, 0, 1};
    const auto result = pp::solve(data, options);
    REQUIRE(result.status == pp::Status::kOptimal);
    check_witness(data, result);
  }
}

TEST_CASE("Packing certificates close a long-row strict known optimum", "[packing_price]") {
  pp::Data data; data.item_count = 500;
  data.p.assign(500, 100); data.d = {62.4375}; data.b = {1};
  data.leader_rows.resize(1); data.follower_rows.resize(1);
  for (int j = 0; j < 500; ++j) {
    data.leader_rows[0].push_back({j, 0.125});
    data.follower_rows[0].push_back({j, 1});
  }
  // Budget implies sum(x)<=499.5; sum availability>=.5. The follower
  // therefore attains at least50, attained by any maximal leader packing.
  pp::Options options; options.time_limit = 10; options.relative_gap = 1e-8;
  const auto result = pp::solve(data, options);
  REQUIRE(result.status == pp::Status::kOptimal);
  CHECK(result.lower_bound <= 50 + 1e-8);
  CHECK(result.upper_bound >= 50 - 1e-8);
  CHECK(result.upper_bound - result.lower_bound <= 5.01e-7);
  check_witness(data, result);
}

TEST_CASE("Packing extraction uses effective integrality and exact model structure", "[packing_price]") {
  const Instance base = load("synth_packing_price");
  pp::Data data; std::string refusal;
  REQUIRE(pp::detect(base, true, true, data, refusal));
  CHECK(data.item_count == 2);
  CHECK(data.follower_rows.size() == 1);
  CHECK_FALSE(pp::detect(base, false, true, data, refusal));

  SECTION("original ranged row provenance survives the loader") {
    const auto instance = load("synth_packing_price_ranged");
    REQUIRE(instance.has_ranged_rows);
    CHECK_FALSE(pp::detect(instance, true, true, data, refusal));
    CHECK(refusal.find("ranged") != std::string::npos);
  }
  SECTION("detector maps a permuted cap bijection and asymmetric budget") {
    auto instance = base; instance.C = {}; instance.A = {};
    for (int i = 0; i < base.C.num_nonzeros(); ++i)
      instance.C.add_entry(1 - base.C.col(i), base.C.row(i), base.C.value(i));
    instance.A.add_entry(0, 0, -2); instance.A.add_entry(1, 0, -1);
    instance.du.clear(); instance.dl.clear();
    instance.du.add_entry(2, 2); instance.du.add_entry(3, 1);
    instance.dl.add_entry(2, 2); instance.dl.add_entry(3, 1);
    REQUIRE(pp::detect(instance, true, true, data, refusal));
    REQUIRE((data.leader_column == std::vector<int>{1, 0}));
    pp::Options options; options.time_limit = 10; options.relative_gap = 1e-6;
    const auto result = pp::solve(data, options);
    REQUIRE(result.status == pp::Status::kOptimal);
    CHECK(result.upper_bound == Approx(0.75).margin(1e-6));
    check_witness(data, result);
  }
  SECTION("leader-dependent objective") {
    auto instance = base; instance.cu.add_entry(0, 1);
    CHECK_FALSE(pp::detect(instance, true, true, data, refusal));
  }
  SECTION("objective constant") {
    auto instance = base; instance.ul_obj_const = 7;
    CHECK_FALSE(pp::detect(instance, true, true, data, refusal));
  }
  SECTION("follower objective mismatch") {
    auto instance = base; instance.du.add_entry(2, 0.5);
    CHECK_FALSE(pp::detect(instance, true, true, data, refusal));
  }
  SECTION("follower variables in leader resource rows") {
    auto instance = base; instance.B.add_entry(2, 0, 1);
    CHECK_FALSE(pp::detect(instance, true, true, data, refusal));
  }
  SECTION("equality follower row") {
    auto instance = base; instance.constraint_sense[instance.ul_num_primal_constraints] = '=';
    CHECK_FALSE(pp::detect(instance, true, true, data, refusal));
  }
  SECTION("negative follower resource coefficient") {
    auto instance = base; instance.D.add_entry(2, instance.ul_num_primal_constraints, -2);
    CHECK_FALSE(pp::detect(instance, true, true, data, refusal));
  }
  SECTION("non-unit follower bounds") {
    auto instance = base; instance.primal_vars.add_entry(2, 0, 2, 'C');
    CHECK_FALSE(pp::detect(instance, true, true, data, refusal));
  }
  SECTION("missing interdiction link") {
    auto instance = base; instance.C = {};
    CHECK_FALSE(pp::detect(instance, true, true, data, refusal));
  }
}

TEST_CASE("Packing search limits retain a valid unresolved lower bound", "[packing_price]") {
  pp::Options options; options.time_limit = 10;
  options.max_splits = 1;
  const auto result = pp::solve(one_price(), options);
  REQUIRE(result.status == pp::Status::kSearchLimit);
  CHECK(result.lower_bound <= 0.5 + 1e-8);
  CHECK(result.upper_bound >= 0.5 - 1e-8);
  CHECK(result.active_boxes > 0);
  check_witness(one_price(), result);
}

TEST_CASE("Packing search refuses invalid data and handles exhausted deadlines", "[packing_price]") {
  auto data = one_price();
  SECTION("zero wall budget") {
    pp::Options options; options.time_limit = 0;
    const auto result = pp::solve(data, options);
    CHECK(result.status == pp::Status::kTimeLimit);
    CHECK(result.lower_bound <= 0.5);
    CHECK(result.lp_solves == 0);
  }
  SECTION("nonpositive resource capacity") {
    data.b[0] = 0;
    const auto result = pp::solve(data);
    CHECK(result.status == pp::Status::kUnsupported);
    CHECK(result.lp_solves == 0);
  }
  SECTION("invalid sparse column") {
    data.follower_rows[0][0].column = 2;
    const auto result = pp::solve(data);
    CHECK(result.status == pp::Status::kUnsupported);
    CHECK(result.lp_solves == 0);
  }
  SECTION("nonfinite profit") {
    data.p[0] = std::numeric_limits<double>::quiet_NaN();
    CHECK(pp::solve(data).status == pp::Status::kUnsupported);
  }
}


namespace {
class ObserveStart final : public hb::BilevelHeuristic {
 public:
  std::string name() const override { return "observe-packing-fallback"; }
  void on_solve_start(const hb::BilevelHeuristicContext&) override { ++starts; }
  void run(const hb::BilevelHeuristicContext&, hb::BilevelCandidateSink&) override {}
  int starts = 0;
};
}

TEST_CASE("Generic solver selects packing structure without backend options", "[packing_price]") {
  const std::string stem = std::string(HBS_PRICE_INSTANCE_ROOT) + "/synth_packing_price";
  auto mode = hb::core::RelaxationMode::LP_LP;
  hb::core::Options options; options.time_limit(10);
  bool expect_packing = true;
  double optimum = 0.5;
  std::shared_ptr<ObserveStart> observer;
  SECTION("default API selection") {}
  SECTION("larger thread budget permits a serial specialized backend") { options.threads(4); }
  SECTION("explicit KKT comparison control") { options.packing_price_search(false); expect_packing = false; }
  SECTION("effective leader integrality is preserved") {
    mode = hb::core::RelaxationMode::MIP_LP; expect_packing = false; optimum = 1;
  }
  SECTION("raw KKT options remain effective") {
    options.add_highs_option("mip_rel_gap", "0.1"); expect_packing = false;
  }
  SECTION("registered user heuristic runs through the KKT solver") {
    observer = std::make_shared<ObserveStart>(); expect_packing = false;
  }
  hb::core::KktReformulation problem(stem + ".mps", stem + ".aux", mode);
  hb::core::HiGHSBilevelSolver solver(problem);
  if (observer) solver.add_heuristic(observer);
  solver.solve(options);
  REQUIRE(solver.status() == hb::core::StatusCode::OPTIMAL);
  CHECK(solver.incumbent() == Approx(optimum).margin(1e-5));
  CHECK(solver.best_bound() <= optimum + 1e-7);
  REQUIRE((solver.packing_price_result() != nullptr) == expect_packing);
  if (expect_packing) {
    CHECK(problem.kkt_model().getNumCol() == 0);
    CHECK(solver.nodes_explored() == solver.packing_price_result()->splits);
    CHECK(solver.best_bound() == solver.packing_price_result()->lower_bound);
    CHECK(solver.incumbent() == solver.packing_price_result()->upper_bound);
    check_witness(one_price(), *solver.packing_price_result());
  } else {
    CHECK(problem.kkt_model().getNumCol() > 0);
  }
  if (observer) CHECK(observer->starts > 0);
}

TEST_CASE("Automatic packing status and gap options retain public API contracts", "[packing_price]") {
  hb::core::Options options;
  CHECK(options.packing_price_search());
  CHECK(options.packing_price_gap() == 1e-4);
  CHECK_THROWS_AS(options.packing_price_gap(0), std::invalid_argument);
  CHECK_THROWS_AS(options.packing_price_gap(1), std::invalid_argument);
  CHECK_THROWS_AS(options.packing_price_gap(std::numeric_limits<double>::quiet_NaN()), std::invalid_argument);
  options.time_limit(0);
  const std::string stem = std::string(HBS_PRICE_INSTANCE_ROOT) + "/synth_packing_price";
  hb::core::KktReformulation problem(stem + ".mps", stem + ".aux");
  hb::core::HiGHSBilevelSolver solver(problem);
  solver.solve(options);
  REQUIRE(solver.packing_price_result() != nullptr);
  CHECK(solver.status() == hb::core::StatusCode::TIME_LIMIT);
  CHECK(solver.best_bound() <= 0.5);
  CHECK(problem.kkt_model().getNumCol() == 0);
}
