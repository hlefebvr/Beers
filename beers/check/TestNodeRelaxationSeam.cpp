// -----------------------------------------------------------------------------
/// @file
/// @brief  The node-relaxation seam (beers/node/node_relaxation.h) with a
///         relaxation that offers less than the default.
///
///         The product registers one implementation; the search rules for
///         any other one (lambda completion before a leaf claim, no closure
///         without attainment, recovery with a temporary default relaxation,
///         node separation through the pools alone, pseudocost branching
///         without trial solves) never run under it.  This binary registers
///         `test-handicapped`: the default relaxation with the handicaps of
///         a bit mask taken away, and solves with it.
///
///         Every solve runs in a CHILD process (this binary, `child ...`):
///         the HiGHS thread scheduler is per process, and the parent reads
///         the solving report and the child's RESULT lines.
///
///         Cases (ctest beers_node_relaxation_seam_<case>):
///           transparency  mask 0 gives the default's tree: status,
///                         objective, nodes and LP iterations, on a small
///                         pair model and on a KKT instance
///           correctness   every handicap alone and all together reach the
///                         enumerated optimum of the pair model and the
///                         reference optimum of a KKT instance, and each
///                         handicap's search rule fired
///           parallel      all handicaps under the parallel tree (four
///                         threads): the default's objective, and the
///                         workers' relaxations are clones
///           restart       all handicaps through tree restarts: the
///                         default's objective, instances built from every
///                         root generation, none called after its
///                         generation ended
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <atomic>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <regex>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include <beers/core/kkt_reformulation.h>
#include <beers/core/solver.h>
#include <beers/data/file_handling.hpp>

#include "ComplTestModels.hpp"
#include "Highs.h"
#include "TestUtil.hpp"
#include "beers/node/default_node_relaxation.h"
#include "beers/node/node_relaxation_registry.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"

namespace {

using beers::NodeRelaxation;
using beers::NodeSolveOutcome;

// ---- the handicapped relaxation ---------------------------------------------

enum Handicap : unsigned {
  // bound = objective - 1e-3 (1 + |objective|), not attained by the point
  kWeakBound = 1,
  // no joint LP, no dual reductions, proofs, reduced costs, trial solves
  kHideJoint = 2,
  // every pair's lambda set to 0 in a private copy of the point (kPartial)
  kScrambleDuals = 4,
  // cut rows without an entry on a dual column only (needs kHideJoint to
  // reach acceptCuts: with a joint LP the driver separates the joint LP)
  kPrimalCutsOnly = 8,
  // no ranking lambda for the pair branching
  kNoBranchingDuals = 16,
  // empty start handles
  kNoStarts = 32,
  kAllHandicaps = 63,
};

unsigned g_handicaps = 0;

struct Counters {
  std::atomic<long long> evaluations{0};
  std::atomic<long long> creates{0};
  std::atomic<long long> clones{0};
  std::atomic<long long> stale_calls{0};
  std::atomic<long long> rows_kept{0};
  std::mutex mutex;
  std::set<long long> generations;
};
Counters g_counters;

class HandicappedNodeRelaxation : public NodeRelaxation {
 public:
  HandicappedNodeRelaxation(const beers::NodeRelaxationSetup& setup,
                            std::unique_ptr<NodeRelaxation> inner)
      : worker_(&setup.worker),
        generation_(setup.root_generation),
        inner_(std::move(inner)) {
    std::lock_guard<std::mutex> lock(g_counters.mutex);
    g_counters.generations.insert(generation_);
  }

  const char* name() const override { return "test-handicapped"; }

  void syncDomain(HighsDomain& localdom) override {
    noteCall();
    inner_->syncDomain(localdom);
  }
  void resetToGlobalDomain(const HighsDomain& globaldom) override {
    noteCall();
    inner_->resetToGlobalDomain(globaldom);
  }
  void setCutoff(double cutoff) override { inner_->setCutoff(cutoff); }

  const NodeSolveOutcome& evaluate(
      const beers::NodeSolveRequest& request) override {
    noteCall();
    ++g_counters.evaluations;
    outcome_ = inner_->evaluate(request);
    const HighsMipSolver& mipsolver = worker_->getMipSolver();
    if ((g_handicaps & kScrambleDuals) && outcome_.point) {
      scrambled_ = *outcome_.point;
      const HighsLp& model = *mipsolver.model_;
      for (const auto& p : model.bilevel_.pairs)
        if (p.second >= 0 && p.second < (HighsInt)scrambled_.size())
          scrambled_[p.second] = 0.0;
      for (const auto& p : model.bilevel_.row_pairs)
        if (p.second >= 0 && p.second < (HighsInt)scrambled_.size())
          scrambled_[p.second] = 0.0;
      const double before = outcome_.objective;
      double objective = 0.0;
      for (HighsInt i = 0; i < mipsolver.numCol(); ++i)
        objective += mipsolver.colCost(i) * scrambled_[i];
      outcome_.point = &scrambled_;
      outcome_.objective = objective;
      outcome_.duals = beers::DualMeaning::kPartial;
      outcome_.point_attains_bound =
          outcome_.point_attains_bound &&
          std::fabs(objective - before) <= 1e-9 * (1.0 + std::fabs(before));
    }
    if ((g_handicaps & kWeakBound) && outcome_.bound_valid) {
      outcome_.bound -= 1e-3 * (1.0 + std::fabs(outcome_.bound));
      outcome_.point_attains_bound = false;
    }
    return outcome_;
  }
  const NodeSolveOutcome& lastOutcome() const override { return outcome_; }
  beers::NodeStartHandle commitSolve() override {
    beers::NodeStartHandle start = inner_->commitSolve();
    if (g_handicaps & kNoStarts) return beers::NodeStartHandle();
    return start;
  }

  void setStart(const beers::NodeStartHandle& start,
                bool only_if_consistent) override {
    if (!(g_handicaps & kNoStarts)) inner_->setStart(start, only_if_consistent);
  }
  void restoreStart() override {
    if (!(g_handicaps & kNoStarts)) inner_->restoreStart();
  }
  void refreshStartAfterSeparation() override {
    inner_->refreshStartAfterSeparation();
  }

  beers::CutRowSupport cutRowSupport() const override {
    return (g_handicaps & kPrimalCutsOnly)
               ? beers::CutRowSupport::kWithoutDualColumns
               : beers::CutRowSupport::kAll;
  }
  void acceptCuts(HighsCutSet& cuts) override {
    g_counters.rows_kept += cuts.numCuts();
    // The inner joint LP keeps the rows and releases their references when
    // its aging drops them.
    inner_->acceptCuts(cuts);
  }

  void setIterationLimit(HighsInt limit) override {
    inner_->setIterationLimit(limit);
  }
  const std::vector<double>* reducedCosts() const override {
    return hidden() ? nullptr : inner_->reducedCosts();
  }
  double degeneracyFactor(const HighsDomain& localdom) const override {
    return hidden() ? 1.0 : inner_->degeneracyFactor(localdom);
  }
  void reduceDomainWithDuals(
      const beers::DualReductionContext& context) override {
    if (!hidden()) inner_->reduceDomainWithDuals(context);
  }
  void boundConflict(const beers::ConflictContext& context) override {
    if (!hidden()) inner_->boundConflict(context);
  }
  void infeasibilityConflict(const beers::ConflictContext& context) override {
    if (!hidden()) inner_->infeasibilityConflict(context);
  }
  std::unique_ptr<beers::TrialSession> openTrials() override {
    return hidden() ? nullptr : inner_->openTrials();
  }
  HighsLpRelaxation* jointLp() override {
    return hidden() ? nullptr : inner_->jointLp();
  }

  beers::BranchingDuals branchingDuals(
      const beers::BranchingDualRequest& request) override {
    if (g_handicaps & kNoBranchingDuals) return {};
    return inner_->branchingDuals(request);
  }
  bool overlayBranchingDuals(std::vector<double>& point) override {
    if (g_handicaps & kNoBranchingDuals) return false;
    return inner_->overlayBranchingDuals(point);
  }
  void noteBranchingSelection(bool ranking_changed_pick) override {
    inner_->noteBranchingSelection(ranking_changed_pick);
  }

  double cumulativeWork() const override { return inner_->cumulativeWork(); }
  double averageSolveIterations() const override {
    return inner_->averageSolveIterations();
  }

  std::unique_ptr<NodeRelaxation> clone(
      const beers::NodeRelaxationSetup& setup) const override {
    ++g_counters.clones;
    return std::unique_ptr<NodeRelaxation>(
        new HandicappedNodeRelaxation(setup, inner_->clone(setup)));
  }

 private:
  bool hidden() const { return (g_handicaps & kHideJoint) != 0; }
  // An instance is never called once its root generation has ended.
  void noteCall() {
    if (worker_->getMipSolver().mipdata_->numRestarts != generation_)
      ++g_counters.stale_calls;
  }

  HighsMipWorker* worker_;
  long long generation_;
  std::unique_ptr<NodeRelaxation> inner_;
  NodeSolveOutcome outcome_;
  std::vector<double> scrambled_;
};

std::unique_ptr<NodeRelaxation> createHandicapped(
    const beers::NodeRelaxationSetup& setup) {
  ++g_counters.creates;
  return std::unique_ptr<NodeRelaxation>(new HandicappedNodeRelaxation(
      setup, std::unique_ptr<NodeRelaxation>(
                 new beers::DefaultNodeRelaxation(*setup.joint_lp))));
}

void printCounters() {
  std::cout << "RESULT evaluations=" << g_counters.evaluations << "\n"
            << "RESULT creates=" << g_counters.creates << "\n"
            << "RESULT clones=" << g_counters.clones << "\n"
            << "RESULT stale_calls=" << g_counters.stale_calls << "\n"
            << "RESULT rows_kept=" << g_counters.rows_kept << "\n"
            << "RESULT generations=" << g_counters.generations.size() << "\n";
}

// ---- the children ---------------------------------------------------------

// `child api <mask|default> <n>`: buildModel(n) through the Highs API.
int childApi(const std::string& mask, int n) {
  using namespace compl_test_models;
  const ComplModel m = buildModel(n);
  Highs h;
  // These solves must branch: node cuts only, as the pair-branching tests
  // run them (the root cuts close these small models at the root).
  h.setOptionValue("bilevel_compl_root_cuts", false);
  h.setOptionValue("bilevel_compl_node_cuts", true);
  h.setOptionValue("presolve", "off");
  h.setOptionValue("threads", 1);
  if (mask != "default") {
    g_handicaps = (unsigned)std::stoul(mask);
    h.setOptionValue("bilevel_node_relaxation", "test-handicapped");
  }
  h.passModel(m.lp);
  for (const PairSpec& p : m.pairs)
    h.addComplementarityPair(p.s, p.lam, p.at_upper);
  for (const RowPairSpec& r : m.row_pairs)
    h.addComplementarityRowPair(r.row, r.lam, 1);
  h.run();
  std::cout << "RESULT status=" << h.modelStatusToString(h.getModelStatus())
            << "\n";
  std::cout.precision(12);
  std::cout << "RESULT objective=" << h.getInfo().objective_function_value
            << "\n";
  std::cout << "RESULT nodes=" << h.getInfo().mip_node_count << "\n";
  std::cout << "RESULT enumerated=" << enumerateOptimum(m) << "\n";
  printCounters();
  return 0;
}

// `child kkt <mask|default> <instance> <lp-lp|mip-lp> <threads>`: a bilevel
// instance through the Beers solver.
int childKkt(const std::string& mask, const std::string& path,
             const std::string& mode, int threads) {
  using Problem = beers::core::KktReformulation;
  using Solver = beers::core::Solver;
  Solver::Options options;
  options.time_limit(300);
  options.threads(threads);
  if (mask != "default") {
    g_handicaps = (unsigned)std::stoul(mask);
    options.add_highs_option("bilevel_node_relaxation", "test-handicapped");
  }
  Problem problem(beers::util::FileHandling::get_mps_filename(path),
                  beers::util::FileHandling::get_aux_filename(path),
                  mode == "mip-lp" ? beers::core::RelaxationMode::MIP_LP
                                   : beers::core::RelaxationMode::LP_LP);
  Solver solver(problem);
  solver.solve(options);
  std::cout.precision(12);
  std::cout << "RESULT status=" << Solver::exit_msg(solver.status()) << "\n"
            << "RESULT objective=" << solver.incumbent() << "\n"
            << "RESULT nodes=" << solver.nodes_explored() << "\n";
  printCounters();
  return 0;
}

// ---- the parent -------------------------------------------------------------

std::string self;

struct Run {
  std::string out;
  mutable std::map<std::string, std::string> result;
  long long count(const std::string& key) const {
    auto it = result.find(key);
    return it == result.end() ? -1 : std::stoll(it->second);
  }
  double value(const std::string& key) const {
    auto it = result.find(key);
    return it == result.end() ? NAN : std::stod(it->second);
  }
  // A number of the report's "Node relaxation" row (0 without the row).
  long long nodeRelaxation(const std::string& what) const {
    const std::regex re("Node relaxation +.*?(\\d+) " + what);
    std::smatch m;
    if (!std::regex_search(out, m, re)) return 0;
    return std::stoll(m[1]);
  }
  // The value of a report row.
  std::string row(const std::string& label) const {
    const std::regex re("\\n +" + label + " +(\\S+)");
    std::smatch m;
    if (!std::regex_search(out, m, re)) return "-";
    return m[1];
  }
};

Run runChild(const std::string& args, const std::string& env = "") {
  Run r;
  r.out = beers_test::run_capture(env + " \"" + self + "\" child " + args +
                                  " 2>&1");
  std::istringstream in(r.out);
  std::string line;
  while (std::getline(in, line)) {
    if (line.rfind("RESULT ", 0) != 0) continue;
    const size_t eq = line.find('=');
    if (eq == std::string::npos) continue;
    r.result[line.substr(7, eq - 7)] = line.substr(eq + 1);
  }
  return r;
}

bool sameObjective(double a, double b) {
  return std::fabs(a - b) <= 1e-6 * (1.0 + std::fabs(b));
}

void dumpOnFailure(const Run& r) {
  if (beers_test::failures)
    std::fprintf(stderr, "---- child output ----\n%s\n", r.out.c_str());
}

// The instances: a KKT instance with a reference optimum
// (reference_optima.txt) for the serial cases, one whose asynchronous tree
// arms at four threads, and one whose tree restarts (both mip-lp).
std::string kktSerial, kktParallel, kktRestart;
const double kKktSerialOptimum = -201.513514;  // general20-20-10-20-20-4

void caseTransparency() {
  for (int n : {4, 5}) {
    const Run d = runChild("api default " + std::to_string(n));
    const Run h = runChild("api 0 " + std::to_string(n));
    const std::string what = "pair model n=" + std::to_string(n);
    beers_test::check(d.result["status"] == "Optimal" &&
                          h.result["status"] == "Optimal",
                      what + ": both Optimal");
    beers_test::check(
        sameObjective(h.value("objective"), d.value("objective")) &&
            sameObjective(h.value("objective"), h.value("enumerated")),
        what + ": objective = default's = enumerated");
    beers_test::check(h.count("nodes") == d.count("nodes"),
                      what + ": nodes " + h.result["nodes"] +
                          " = default's " + d.result["nodes"]);
    beers_test::check(h.row("LP iterations") == d.row("LP iterations"),
                      what + ": LP iterations " + h.row("LP iterations") +
                          " = default's " + d.row("LP iterations"));
    beers_test::check(h.count("evaluations") > 0 && h.count("creates") > 0,
                      what + ": the handicapped relaxation solved the nodes");
    dumpOnFailure(h);
  }
  const Run d = runChild("kkt default \"" + kktSerial + "\" lp-lp 1");
  const Run h = runChild("kkt 0 \"" + kktSerial + "\" lp-lp 1");
  beers_test::check(h.result["status"] == d.result["status"] &&
                        h.result["objective"] == d.result["objective"] &&
                        h.result["nodes"] == d.result["nodes"] &&
                        h.row("LP iterations") == d.row("LP iterations") &&
                        h.row("Synthetic ticks") == d.row("Synthetic ticks"),
                    "KKT instance: status, objective, nodes, LP iterations "
                    "and ticks equal the default's (" +
                        h.result["nodes"] + " nodes, " +
                        h.row("LP iterations") + " LP iterations)");
  beers_test::check(h.count("evaluations") > 0,
                    "KKT instance: the handicapped relaxation solved nodes");
  dumpOnFailure(h);
}

void caseCorrectness() {
  struct Case {
    unsigned mask;
    const char* name;
  };
  const Case cases[] = {{kWeakBound, "weak bound"},
                        {kHideJoint, "hidden joint LP"},
                        {kScrambleDuals, "scrambled lambda"},
                        {kHideJoint | kPrimalCutsOnly, "primal cut rows only"},
                        {kNoBranchingDuals, "no branching lambda"},
                        {kNoStarts, "no starts"},
                        {kAllHandicaps, "all handicaps"}};
  for (const Case& c : cases) {
    const std::string mask = std::to_string(c.mask);
    for (int n : {4, 5}) {
      const Run r = runChild("api " + mask + " " + std::to_string(n));
      const std::string what =
          std::string(c.name) + ", pair model n=" + std::to_string(n);
      beers_test::check(
          r.result["status"] == "Optimal" &&
              sameObjective(r.value("objective"), r.value("enumerated")),
          what + ": the enumerated optimum (" + r.result["enumerated"] +
              "), got " + r.result["objective"]);
      dumpOnFailure(r);
    }
    const Run k = runChild("kkt " + mask + " \"" + kktSerial + "\" lp-lp 1");
    const std::string what = std::string(c.name) + ", KKT instance";
    beers_test::check(k.result["status"] == "Optimal" &&
                          sameObjective(k.value("objective"), kKktSerialOptimum),
                      what + ": the reference optimum, got " +
                          k.result["status"] + " " + k.result["objective"]);
    // The rule each handicap stands for must have run.
    if (c.mask & kWeakBound)
      beers_test::check(k.nodeRelaxation("recoveries") > 0,
                        what + ": recoveries with the joint LP ran (" +
                            std::to_string(k.nodeRelaxation("recoveries")) +
                            ")");
    if (c.mask & kScrambleDuals)
      beers_test::check(k.nodeRelaxation("lambda completions") > 0,
                        what + ": lambda completions ran (" +
                            std::to_string(k.nodeRelaxation(
                                "lambda completions")) +
                            ")");
    if (c.mask & kHideJoint)
      beers_test::check(k.nodeRelaxation("pool separations") > 0,
                        what + ": pool-only separations ran (" +
                            std::to_string(
                                k.nodeRelaxation("pool separations")) +
                            ")");
    if (c.mask == (kHideJoint | kPrimalCutsOnly)) {
      const std::regex re("\\((\\d+) rows refused\\)");
      std::smatch m;
      const long long refused =
          std::regex_search(k.out, m, re) ? std::stoll(m[1]) : 0;
      beers_test::check(refused > 0 && k.count("rows_kept") >= 0,
                        what + ": rows with a dual entry were refused (" +
                            std::to_string(refused) + ", " +
                            k.result["rows_kept"] + " kept)");
    }
    dumpOnFailure(k);
  }
}

void caseParallel() {
  const std::string env = "BEERS_DETERMINISTIC=0";
  const Run d = runChild("kkt default \"" + kktParallel + "\" mip-lp 4", env);
  const Run h = runChild("kkt " + std::to_string(kAllHandicaps) + " \"" +
                             kktParallel + "\" mip-lp 4",
                         env);
  beers_test::check(d.result["status"] == "Optimal" &&
                        h.result["status"] == "Optimal" &&
                        sameObjective(h.value("objective"),
                                      d.value("objective")),
                    "parallel tree: the default's optimum " +
                        d.result["objective"] + ", got " +
                        h.result["status"] + " " + h.result["objective"]);
  // Clones are made only when the tree goes parallel: for the new workers
  // and for the master's recreated search.
  beers_test::check(h.count("clones") > 0,
                    "parallel tree: the tree went parallel and the workers' "
                    "relaxations are clones (" +
                        h.result["clones"] + ")");
  beers_test::check(h.count("stale_calls") == 0,
                    "parallel tree: no call after a generation ended");
  dumpOnFailure(h);
}

void caseRestart() {
  const Run d = runChild("kkt default \"" + kktRestart + "\" mip-lp 1");
  const Run h = runChild("kkt " + std::to_string(kAllHandicaps) + " \"" +
                         kktRestart + "\" mip-lp 1");
  beers_test::check(d.result["status"] == "Optimal" &&
                        h.result["status"] == "Optimal" &&
                        sameObjective(h.value("objective"),
                                      d.value("objective")),
                    "restart: the default's optimum " + d.result["objective"] +
                        ", got " + h.result["status"] + " " +
                        h.result["objective"]);
  const bool restarted =
      h.out.find("Restarting search from the root node") != std::string::npos;
  beers_test::check(restarted, "restart: the tree restarted");
  beers_test::check(h.count("generations") >= 2,
                    "restart: instances built from " + h.result["generations"] +
                        " root generations");
  beers_test::check(h.count("stale_calls") == 0,
                    "restart: no instance called after its generation ended (" +
                        h.result["stale_calls"] + ")");
  dumpOnFailure(h);
}

}  // namespace

int main(int argc, char** argv) {
  self = argv[0];
  beers::registerNodeRelaxation("test-handicapped",
                                "the default with handicaps (test only)",
                                &createHandicapped);
  if (argc >= 4 && std::string(argv[1]) == "child") {
    if (std::string(argv[2]) == "api")
      return childApi(argv[3], argc > 4 ? std::atoi(argv[4]) : 4);
    if (std::string(argv[2]) == "kkt" && argc >= 7)
      return childKkt(argv[3], argv[4], argv[5], std::atoi(argv[6]));
    return 2;
  }
  if (argc < 5) {
    std::cerr << "usage: " << argv[0]
              << " transparency|correctness|parallel|restart <serial> "
                 "<parallel> <restart>\n";
    return 2;
  }
  kktSerial = argv[2];
  kktParallel = argv[3];
  kktRestart = argv[4];
  const std::string which = argv[1];
  if (which == "transparency")
    caseTransparency();
  else if (which == "correctness")
    caseCorrectness();
  else if (which == "parallel")
    caseParallel();
  else if (which == "restart")
    caseRestart();
  else
    return 2;
  return beers_test::failures ? 1 : 0;
}
