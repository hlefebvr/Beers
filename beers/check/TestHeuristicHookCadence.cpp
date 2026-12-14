// A heuristic hook installed in place of the bilevel adapter, written
// against MipHeuristicHook with runHeuristics only, receives the kNode call
// at the node query frequency the solve set on the KKT model: node PADM's
// frequency, or the cadence of the registered kNode user heuristics.
// Available under the MIT License; see LICENSE.
#include <cstdlib>
#include <memory>
#include <string>
#include <utility>

#include "Highs.h"
#include "beers/core/kkt_reformulation.h"
#include "beers/core/solver.h"
#include "beers/core/solver_heuristics.h"
#include "beers/data/file_handling.hpp"
#include "beers/mip/MipHeuristicHook.h"
#include "beers/util/det_effort.hpp"
#include "catch.hpp"

namespace {
class NodeCallCounter : public MipHeuristicHook {
 public:
  long long calls = 0;
  long long node_calls = 0;
  void runHeuristics(MipHeuristicCallPoint call_point,
                     const HighsCallbackOutput&, HighsCallbackInput&) override {
    ++calls;
    if (call_point == MipHeuristicCallPoint::kNode) ++node_calls;
  }
};

// Installs `hook` on the KKT model at the solve's first heuristic call
// point, in place of the bilevel adapter; with `node_freq` > 0 it also
// registers for kNode, which makes its node_freq the user-owned cadence
// when node PADM is off.
class ReplaceHook final : public beers::BilevelHeuristic {
 public:
  ReplaceHook(beers::core::KktReformulation& problem, MipHeuristicHook& hook,
              int node_freq)
      : problem_(problem), hook_(hook), node_freq_(node_freq) {}
  std::string name() const override { return "replace-hook"; }
  beers::HeuristicSchedule schedule() const override {
    beers::HeuristicSchedule s;
    if (node_freq_ > 0) {
      s.call_points = beers::HeuristicCallPoint::kRoot |
                      beers::HeuristicCallPoint::kNode;
      s.node_freq = node_freq_;
    }
    return s;
  }
  void on_solve_start(const beers::BilevelHeuristicContext&) override {
    const_cast<Highs&>(problem_.kkt_model()).setMipHeuristicHook(&hook_);
  }
  void run(const beers::BilevelHeuristicContext&,
           beers::BilevelCandidateSink&) override {}

 private:
  beers::core::KktReformulation& problem_;
  MipHeuristicHook& hook_;
  int node_freq_;
};

// The four solves of the cadence case build the same tree only when the
// heuristic budgets are counted in work (BEERS_DETERMINISTIC, on unless the
// environment switches it off): the replacement offers nothing, and the
// bilevel adapter's root call before the replacement then does the same
// work in every solve.  det_effort() is fixed at its first read in the
// process, so the variable is set before any solve of this binary reads it
// and the exact counts are checked only when it is on.
bool deterministicBudgets() {
#if defined(_WIN32)
  if (!std::getenv("BEERS_DETERMINISTIC")) _putenv_s("BEERS_DETERMINISTIC", "1");
#else
  setenv("BEERS_DETERMINISTIC", "1", 0);
#endif
  return beers::core::det_effort();
}

beers::core::Options cadenceOptions(int padm_freq) {
  beers::core::Options options;
  options.time_limit(60).threads(1);
  if (padm_freq > 0)
    options.padm_node_freq(padm_freq);
  else
    options.add_highs_option("bilevel_padm_node", "off");
  return options;
}

// kNode calls of the replacement hook: node PADM every `padm_freq`-th
// evaluated open node (0: node PADM off), user kNode cadence `user_freq`
// (0: the replacing heuristic does not register for kNode).
long long replacementNodeCalls(int padm_freq, int user_freq) {
  const std::string instance =
      std::string(BEERS_INSTANCE_ROOT) +
      "/benchmark-interdiction/general20-20-10-20-20-4";
  beers::core::KktReformulation problem(
      beers::util::FileHandling::get_mps_filename(instance),
      beers::util::FileHandling::get_aux_filename(instance),
      beers::core::RelaxationMode::LP_LP);
  NodeCallCounter hook;
  beers::core::Solver solver(problem);
  solver.add_heuristic(std::make_shared<ReplaceHook>(problem, hook, user_freq));
  solver.solve(cadenceOptions(padm_freq));
  REQUIRE(solver.status() == beers::core::StatusCode::OPTIMAL);
  return hook.node_calls;
}
}  // namespace

TEST_CASE("replacement-hook-node-cadence", "[heuristic_hook]") {
  const bool exact = deterministicBudgets();
  // node PADM's cadence: every node, then every 4th of the same nodes
  const long long every_node = replacementNodeCalls(1, 0);
  REQUIRE(every_node > 0);
  const long long every_fourth = replacementNodeCalls(4, 0);
  // the user-owned cadence, with node PADM off
  const long long every_third = replacementNodeCalls(0, 3);
  if (exact) {
    REQUIRE(every_fourth == every_node / 4);
    REQUIRE(every_third == every_node / 3);
  } else {
    WARN("BEERS_DETERMINISTIC is off: the trees may differ, counts unchecked");
    REQUIRE(every_fourth > 0);
    REQUIRE(every_third > 0);
  }
  // no node engine and no kNode heuristic: no node calls
  REQUIRE(replacementNodeCalls(0, 0) == 0);
}

// The reformulation set up again after a solve with node PADM: without a
// node engine the MIP run makes no node calls, with one it makes them.
// setup_root_heuristics resets the frequency on the KKT model, which the
// replacement hook neither knows nor sets.
long long rerunNodeCalls(beers::core::KktReformulation& problem,
                         int node_freq) {
  beers::core::SolverHeuristics heuristics(problem);
  beers::core::SolverHeuristics::PadmRootOptions opts;
  opts.root = false;
  opts.node_freq = node_freq;
  heuristics.setup_root_heuristics(opts);
  NodeCallCounter hook;
  const_cast<Highs&>(problem.kkt_model()).setMipHeuristicHook(&hook);
  problem.run_mip(60.0);
  const_cast<Highs&>(problem.kkt_model()).setMipHeuristicHook(nullptr);
  return hook.node_calls;
}

TEST_CASE("node-query-frequency-reset", "[heuristic_hook]") {
  const std::string instance =
      std::string(BEERS_INSTANCE_ROOT) +
      "/benchmark-interdiction/general20-20-10-20-20-4";
  beers::core::KktReformulation problem(
      beers::util::FileHandling::get_mps_filename(instance),
      beers::util::FileHandling::get_aux_filename(instance),
      beers::core::RelaxationMode::LP_LP);
  NodeCallCounter hook;
  beers::core::Solver solver(problem);
  solver.add_heuristic(std::make_shared<ReplaceHook>(problem, hook, 0));
  solver.solve(cadenceOptions(1));
  REQUIRE(solver.status() == beers::core::StatusCode::OPTIMAL);
  REQUIRE(hook.node_calls > 0);
  REQUIRE(rerunNodeCalls(problem, 0) == 0);
  REQUIRE(rerunNodeCalls(problem, 1) > 0);
  REQUIRE(rerunNodeCalls(problem, 0) == 0);
}

namespace {
// Counts the solve starts and root runs it sees; offers nothing.
class CountingHeuristic final : public beers::BilevelHeuristic {
 public:
  explicit CountingHeuristic(std::string name) : name_(std::move(name)) {}
  std::string name() const override { return name_; }
  void on_solve_start(const beers::BilevelHeuristicContext&) override {
    ++starts;
  }
  void run(const beers::BilevelHeuristicContext&,
           beers::BilevelCandidateSink&) override {
    ++runs;
  }
  int starts = 0;
  int runs = 0;

 private:
  std::string name_;
};
}  // namespace

// The heuristic state belongs to the heuristics object of one solve, not to
// the reformulation: a second one on the same reformulation starts without
// the first one's registrations and latches.
TEST_CASE("heuristic-state-per-solver", "[heuristic_hook]") {
  const std::string instance =
      std::string(BEERS_INSTANCE_ROOT) +
      "/benchmark-interdiction/general20-20-10-20-20-4";
  beers::core::KktReformulation problem(
      beers::util::FileHandling::get_mps_filename(instance),
      beers::util::FileHandling::get_aux_filename(instance),
      beers::core::RelaxationMode::LP_LP);
  auto first = std::make_shared<CountingHeuristic>("first");
  {
    beers::core::Solver solver(problem);
    solver.add_heuristic(first);
    solver.solve(cadenceOptions(0));
    REQUIRE(solver.status() == beers::core::StatusCode::OPTIMAL);
  }
  REQUIRE(first->starts == 1);
  REQUIRE(first->runs > 0);
  const int first_runs = first->runs;

  auto second = std::make_shared<CountingHeuristic>("second");
  beers::core::SolverHeuristics heuristics(problem);
  REQUIRE(heuristics.num_user_heuristics() == 0);
  heuristics.add_user_heuristic(second);
  beers::core::SolverHeuristics::PadmRootOptions opts;
  opts.root = false;
  opts.node_freq = 0;
  heuristics.setup_root_heuristics(opts);
  problem.run_mip(60.0);
  // the second registration starts and runs; the first one is not called
  REQUIRE(second->starts == 1);
  REQUIRE(second->runs > 0);
  REQUIRE(first->starts == 1);
  REQUIRE(first->runs == first_runs);
}
