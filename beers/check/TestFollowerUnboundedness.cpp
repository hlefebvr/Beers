#include "beers/core/follower_unboundedness.h"
#include "beers/core/ll_presolve.h"
#include "beers/core/ul_presolve.h"
#include "beers/core/solver.h"
#include "Highs.h"
#include "TestUtil.hpp"
#include "beers/lp_iface/LpSolverTypes.h"
#include "beers/lp_iface/LpRouteTally.h"

#include <cfenv>
#include <chrono>
#include <limits>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace {
using Data = beers::util::InstanceData;
using Outcome = beers::core::FollowerUnboundednessOutcome;
using Result = beers::core::FollowerUnboundednessResult;
using Clock = std::chrono::steady_clock;
using beers_test::check;

Data instance(const std::vector<double>& lower,
              const std::vector<double>& upper,
              const std::vector<double>& costs,
              const std::vector<char>& senses = {}) {
  Data d;
  // Nonzero leader offsets catch accidental use of local indices in D/dl.
  d.ul_num_primal_vars = 2;
  d.ll_num_primal_vars = int(lower.size());
  d.num_primal_vars = 2 + d.ll_num_primal_vars;
  d.ul_num_primal_constraints = 1;
  d.ll_num_primal_constraints = int(senses.size());
  d.num_primal_constraints = 1 + d.ll_num_primal_constraints;
  d.primal_vars.resize(d.num_primal_vars);
  d.primal_vars.add_entry(0, 0, 1, 'B');
  d.primal_vars.add_entry(1, 0, 1, 'C');
  for (int j = 0; j < d.ll_num_primal_vars; ++j) {
    d.primal_vars.add_entry(j + 2, lower[j], upper[j], 'C');
    d.dl.add_entry(j + 2, costs[j]);
  }
  d.constraint_sense = {'<'};
  d.constraint_sense.insert(d.constraint_sense.end(), senses.begin(), senses.end());
  return d;
}

void entry(Data& d, int row, int col, double value) {
  d.D.add_entry(col + d.ul_num_primal_vars,
                row + d.ul_num_primal_constraints, value);
}

// Every check runs twice: with the run's default controls (the node-LP
// engine answers the direction LP) and with bilevel_node_lp_follower_check
// off (the object's own solve); both must reach the same verdict.
Result run(const Data& d) {
  beers::core::FeatureControlFields standard;
  standard.bilevel_node_lp_follower_check = false;
  const Result plain = beers::core::check_follower_unboundedness(
      d, 1, Clock::now() + std::chrono::seconds(5), kLpInf, standard);
  const Result routed = beers::core::check_follower_unboundedness(
      d, 1, Clock::now() + std::chrono::seconds(5));
  check(routed.outcome == plain.outcome && routed.lp_solved == plain.lp_solved,
        "engine and object's own solve reach the same verdict (" +
            routed.reason + " / " + plain.reason + ")");
  return routed;
}

LpRouteClassCounts follower_row() {
  LpRouteCounts counts;
  lpRouteTallyRead(counts);
  return counts.cls[int(LpRouteClass::kFollowerCheck)];
}

void expect(const Data& d, Outcome outcome, bool solved, const char* message) {
  const auto result = run(d);
  check(result.outcome == outcome, message);
  check(result.lp_solved == solved, std::string(message) + ": LP bypass/solve");
  if (outcome == Outcome::kImprovingDirection)
    check(result.improvement > 0, std::string(message) + ": positive objective");
}

void unlimited_api_budget() {
  const auto directory = std::filesystem::temp_directory_path() /
      ("beers-recession-api-" + std::to_string(Clock::now().time_since_epoch().count()));
  std::filesystem::create_directory(directory);
  struct Cleanup {
    std::filesystem::path directory;
    ~Cleanup() { std::error_code error; std::filesystem::remove_all(directory, error); }
  } cleanup{directory};
  const auto stem = directory / "unbounded";
  std::ofstream(stem.string() + ".mps") <<
      "NAME GLOBAL\nROWS\n N OBJ\n G RF\nCOLUMNS\n"
      "    X OBJ 1\n    X RF -1\n    Y OBJ 1\n    Y RF 1\n"
      "RHS\n    RHS RF 0\nBOUNDS\n UP BND X 1\n LO BND Y 0\nENDATA\n";
  for (const bool unbounded : {true, false}) {
    std::ofstream(stem.string() + ".aux") <<
        "@NUMVARS\n1\n@NUMCONSTRS\n1\n" << (unbounded ? "@MAXIMIZE\n" : "@MINIMIZE\n") <<
        "@VARSBEGIN\nY 1\n@VARSEND\n@CONSTRSBEGIN\nRF\n@CONSTRSEND\n";
    for (const double limit : {1e30, std::numeric_limits<double>::infinity()}) {
      for (const bool enabled : {true, false}) {
        beers::core::KktReformulation problem(stem.string() + ".mps", stem.string() + ".aux");
        beers::core::Solver solver(problem);
        beers::core::Options options;
        check(HighsOptions().bilevel_follower_unboundedness_check &&
              options.follower_unboundedness_time_limit() == 1.0,
              "API defaults enable the check with a one-second cap");
        options.time_limit(limit);
        if (!enabled) options.check_follower_unboundedness(false);
        solver.solve(options);
        check(solver.status() == (unbounded ? beers::core::StatusCode::INFEASIBLE
                                           : beers::core::StatusCode::OPTIMAL),
              std::string(std::isfinite(limit) ? "large finite" : "unlimited") +
                  " API budget supports " + (unbounded ? "infeasibility detection" : "ordinary continuation"));
        check(problem.ll_presolve().stats().recession_checked == enabled,
              "API default runs the check and explicit false disables it");
        if (unbounded && enabled)
          check(problem.ll_presolve().stats().recession.outcome == Outcome::kImprovingDirection,
                "default API check proves infeasibility before KKT construction");
      }
    }
  }
}
}  // namespace

int main() {
  const double inf = kHighsInf;
  const LpRouteClassCounts routed_before = follower_row();
  expect(instance({-5}, {7}, {1}), Outcome::kBoxed, false,
         "two finite original bounds force a zero direction");
  expect(instance({0}, {inf}, {1}), Outcome::kImprovingDirection, true,
         "lower-only bound permits a positive improving direction");
  expect(instance({0}, {inf}, {-1}), Outcome::kZeroBoxObjective, false,
         "lower-only bound excludes negative improvement");
  expect(instance({-inf}, {7}, {-1}), Outcome::kImprovingDirection, true,
         "upper-only bound permits a negative improving direction");
  expect(instance({-inf}, {7}, {1}), Outcome::kZeroBoxObjective, false,
         "upper-only bound excludes positive improvement");
  expect(instance({-inf}, {inf}, {1}), Outcome::kImprovingDirection, true,
         "free follower can improve positively");
  expect(instance({-inf}, {inf}, {-1}), Outcome::kImprovingDirection, true,
         "free follower can improve negatively");
  expect(instance({-inf}, {inf}, {0}), Outcome::kZeroBoxObjective, false,
         "unbounded feasible set with zero objective needs no LP");
  expect(instance({0, -inf}, {5, inf}, {3, 0}), Outcome::kZeroBoxObjective, false,
         "boxed objective variables plus a free zero-cost variable bypass");

  auto bounded_by_row = instance({0}, {inf}, {1}, {'<'});
  entry(bounded_by_row, 0, 0, 1);
  expect(bounded_by_row, Outcome::kNoImprovingDirection, true,
         "a follower upper row blocks improvement although bounds do not");
  auto lower_row = instance({0}, {inf}, {1}, {'<'});
  entry(lower_row, 0, 0, -1);
  expect(lower_row, Outcome::kImprovingDirection, true,
         "normalized <= follower inequality has the correct recession sign");
  auto coupled_equalities = instance({0, 0}, {inf, inf}, {0, 1}, {'='});
  entry(coupled_equalities, 0, 0, 1);
  entry(coupled_equalities, 0, 1, -1);
  expect(coupled_equalities, Outcome::kImprovingDirection, true,
         "a nonzero direction can satisfy a follower equality exactly");
  auto fractional = instance({0, 0}, {inf, inf}, {0, 1}, {'='});
  entry(fractional, 0, 0, 9);
  entry(fractional, 0, 1, -1);
  expect(fractional, Outcome::kImprovingDirection, true,
         "a 1/9 simplex coordinate is reconstructed into an exact dyadic ray");
  auto pinned = instance({-inf}, {inf}, {1}, {'='});
  entry(pinned, 0, 0, 1);
  expect(pinned, Outcome::kNoImprovingDirection, true,
         "a follower equality must not be treated as a one-sided row");

  auto shared = lower_row;
  shared.B.add_entry(shared.ul_num_primal_vars, 0, 1);
  shared.a.add_entry(0, 1);  // UL y <= 1 boxes the shared feasible set.
  shared.C.add_entry(0, shared.ul_num_primal_constraints, -100);
  shared.b.add_entry(shared.ul_num_primal_constraints, 3);
  expect(shared, Outcome::kImprovingDirection, true,
         "upper rows and leader-dependent follower RHS cannot restrict the cone");
  auto integrated = shared;
  beers::core::ULPresolve upper_presolve;
  upper_presolve.run(integrated);
  check(integrated.primal_vars.lb(2) == shared.primal_vars.lb(2) &&
        integrated.primal_vars.ub(2) == shared.primal_vars.ub(2),
        "upper presolve preserves original follower bound finiteness");
  beers::core::LLPresolve lower_presolve;
  beers::core::LLPresolveOptions presolve_options;
  presolve_options.check_follower_unboundedness = true;
  presolve_options.deadline = Clock::now() + std::chrono::seconds(5);
  const auto presolve_outcome = lower_presolve.run(integrated, presolve_options);
  check(presolve_outcome == beers::core::BilevelPresolveOutcome::kInfeasible,
        "follower presolve owns the recession infeasibility outcome");
  check(lower_presolve.stats().recession_checked &&
        lower_presolve.stats().recession.outcome == Outcome::kImprovingDirection &&
        lower_presolve.stats().secs >= lower_presolve.stats().recession_secs,
        "follower statistics report the recession result and include its time");
  auto boxed_before_fixing = instance({0}, {7}, {1});
  beers::core::LLPresolve fixing_presolve;
  presolve_options.deadline = Clock::now() + std::chrono::seconds(5);
  check(fixing_presolve.run(boxed_before_fixing, presolve_options) ==
            beers::core::BilevelPresolveOutcome::kReady &&
        fixing_presolve.stats().recession.outcome == Outcome::kBoxed,
        "cheap bypass sees original bounds before follower duality fixing");
  check(boxed_before_fixing.primal_vars.lb(2) == 7 &&
        boxed_before_fixing.primal_vars.ub(2) == 7,
        "ordinary follower presolve continues after the recession bypass");
  auto large_budget_data = shared;
  beers::core::LLPresolve large_budget_presolve;
  auto large_budget_options = presolve_options;
  large_budget_options.deadline = Clock::time_point::max();
  large_budget_options.follower_unboundedness_time_limit = 1e30;
  check(large_budget_presolve.run(large_budget_data, large_budget_options) ==
            beers::core::BilevelPresolveOutcome::kInfeasible,
        "a large finite presolve cap cannot overflow the absolute deadline");
  auto empty_d = instance({0}, {inf}, {1}, {'=', '<'});
  empty_d.C.add_entry(0, empty_d.ul_num_primal_constraints, 1);
  expect(empty_d, Outcome::kImprovingDirection, true,
         "leader-only follower rows impose zero homogeneous direction rows");
  expect(instance({-inf * 2}, {inf * 2}, {1}), Outcome::kImprovingDirection, true,
         "HiGHS infinity threshold rather than IEEE finiteness defines free bounds");

  auto tiny_objective = run(instance({0}, {inf}, {1e-12}));
  check(tiny_objective.lp_solved && tiny_objective.outcome != Outcome::kZeroBoxObjective,
        "tiny improving cost must not trigger an approximate-zero bypass");
  auto tiny_row = instance({0}, {inf}, {1}, {'<'});
  entry(tiny_row, 0, 0, 1e-12);
  check(run(tiny_row).outcome != Outcome::kImprovingDirection,
        "a dropped small matrix coefficient must not certify a false ray");
  auto underflow = instance({0}, {inf}, {1}, {'<'});
  entry(underflow, 0, 0, 1e-300);
  check(run(underflow).outcome != Outcome::kImprovingDirection,
        "extreme product underflow must not certify a false ray");
  auto nearly_dependent = instance({-inf, -inf}, {inf, inf}, {0, 1}, {'=', '='});
  entry(nearly_dependent, 0, 0, 1);
  entry(nearly_dependent, 0, 1, 1);
  entry(nearly_dependent, 1, 0, 1);
  entry(nearly_dependent, 1, 1, 1 + 1e-10);
  check(run(nearly_dependent).outcome != Outcome::kImprovingDirection,
        "near-dependent equalities have only a zero exact direction");
  auto quadratic = instance({0}, {inf}, {1});
  quadratic.Gl.add_entry(2, 2, 1);
  expect(quadratic, Outcome::kInconclusive, false,
         "nonlinear follower objectives conservatively stand down");
  auto invalid = instance({0}, {inf}, {1}, {'<'});
  entry(invalid, 0, 0, std::numeric_limits<double>::quiet_NaN());
  expect(invalid, Outcome::kInconclusive, false,
         "nonfinite original matrix entries are inconclusive");

  const auto expired = beers::core::check_follower_unboundedness(
      lower_row, 1, Clock::now() - std::chrono::seconds(1));
  check(expired.outcome == Outcome::kInconclusive && !expired.lp_solved,
        "expired check budget never starts an unlimited auxiliary solve");
  const auto bad_threads = beers::core::check_follower_unboundedness(
      lower_row, -1, Clock::now() + std::chrono::seconds(5));
  check(bad_threads.outcome == Outcome::kInconclusive && !bad_threads.lp_solved,
        "invalid auxiliary thread settings cannot silently use defaults");

  if (std::fesetround(FE_UPWARD) == 0) {
    const auto rounded = run(lower_row);
    std::fesetround(FE_TONEAREST);
    check(rounded.outcome != Outcome::kImprovingDirection,
          "unsupported rounding modes cannot certify a direction");
  }
  // Deterministic structural admission and LP allowance, independent of wall
  // phase caps. Exhaustion stays inconclusive; a generous cap keeps the exact
  // known recession certificate.
  const auto ray_data = instance({0}, {inf}, {1});
  {
    const auto deadline = Clock::now() + std::chrono::seconds(10);
    const auto tiny = beers::core::check_follower_unboundedness(
        ray_data, 1, deadline, .5);
    check(tiny.outcome == Outcome::kInconclusive && !tiny.lp_solved && tiny.work == .5,
          "tiny deterministic structural budget cannot certify a ray");
    const auto generous = beers::core::check_follower_unboundedness(
        ray_data, 1, deadline, 1e10);
    check(generous.outcome == Outcome::kImprovingDirection && generous.lp_solved,
          "generous deterministic budget preserves exact recession certificate");
  }
  // Every direction LP of the routed runs above was offered to the engine
  // and answered by it.
  const LpRouteClassCounts routed_after = follower_row();
  check(routed_after.offered > routed_before.offered &&
            routed_after.answered - routed_before.answered ==
                routed_after.offered - routed_before.offered,
        "the engine answers every direction LP (" +
            std::to_string(routed_after.answered - routed_before.answered) +
            " of " +
            std::to_string(routed_after.offered - routed_before.offered) + ")");
  unlimited_api_budget();
  return beers_test::failures ? 1 : 0;
}
