// -----------------------------------------------------------------------------
/// @file
/// @brief  The node-relaxation seam (beers/node/node_relaxation.h) with a
///         relaxation that offers less than the default.
///
///         The product registers one implementation; the search rules for
///         any other one (lambda completion before a leaf claim, no closure
///         without attainment, recovery with a temporary default relaxation,
///         child bounds from a trial's certified bound only, node separation
///         through the pools alone, pseudocost branching without trial
///         solves) never run under it.  This binary registers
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
///                         handicap's search rule fired; trials with
///                         unattained bounds and a very weak bound reach the
///                         default's optimum under -r mip-lp, and an
///                         accepted leaf with an unattained bound is
///                         recovered, never branched on an integer column
///                         (a knapsack model and a mip-lp instance)
///           parallel      all handicaps, with and without trial solves,
///                         under the parallel tree (four threads): the
///                         default's objective, and the workers' relaxations
///                         are clones
///           restart       the same two handicap sets through tree
///                         restarts: the default's objective, the factory
///                         called only from a solved root, instances built
///                         from every root generation, none called after
///                         its generation ended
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
  // strong-branching trials report their true bound (kDualFeasible,
  // bound_valid) with a point that does not attain it: the point's costed
  // columns pushed to their worse local bound
  kWorseTrialPoint = 64,
  // bound = objective - (1 + |objective| / 2), not attained by the point
  kVeryWeakBound = 128,
  // evaluate leaves every column and row on the domain's changed lists
  // (a relaxation that reads the full bounds and never clears them)
  kKeepChangedLists = 256,
  // every handicap that keeps the trial solves (without kHideJoint, which
  // turns them off, and kPrimalCutsOnly, which needs it)
  kAllWithTrials = (kAllHandicaps & ~(kHideJoint | kPrimalCutsOnly)) |
                   kWorseTrialPoint | kVeryWeakBound,
};

unsigned g_handicaps = 0;

struct Counters {
  std::atomic<long long> evaluations{0};
  std::atomic<long long> creates{0};
  // Factory calls before the root LP was solved.
  std::atomic<long long> creates_before_root{0};
  std::atomic<long long> clones{0};
  std::atomic<long long> stale_calls{0};
  std::atomic<long long> rows_kept{0};
  // Trials whose point was made worse than their bound.
  std::atomic<long long> worse_trials{0};
  // Accepted leaves with a valid, unattained bound and an unfixed integer
  // column, and how often the search then branched such a leaf on an
  // integer column instead of recovering it.
  std::atomic<long long> open_leaves{0};
  std::atomic<long long> leaf_integer_branches{0};
  std::mutex mutex;
  std::set<long long> generations;
};
Counters g_counters;

// Trial solves of the inner session; under kWorseTrialPoint a dual feasible
// trial reports its LP objective as a valid bound together with a worse
// point that does not attain it.
class WorseTrialSession : public beers::TrialSession {
 public:
  WorseTrialSession(std::unique_ptr<beers::TrialSession> inner,
                    const HighsMipSolver& mipsolver)
      : inner_(std::move(inner)), mipsolver_(mipsolver) {}
  const NodeSolveOutcome& solve(HighsDomain& localdom) override {
    outcome_ = inner_->solve(localdom);
    if (!beers::dualFeasible(outcome_.status) || !outcome_.point)
      return outcome_;
    const std::vector<double>& x = *outcome_.point;
    double bound = 0.0;
    for (HighsInt i = 0; i < mipsolver_.numCol(); ++i)
      bound += mipsolver_.colCost(i) * x[i];
    worse_ = x;
    for (HighsInt i = 0; i < mipsolver_.numCol(); ++i) {
      const double c = mipsolver_.colCost(i);
      if (c > 0 && localdom.col_upper_[i] < kHighsInf)
        worse_[i] = localdom.col_upper_[i];
      if (c < 0 && localdom.col_lower_[i] > -kHighsInf)
        worse_[i] = localdom.col_lower_[i];
    }
    outcome_.status = beers::NodeSolveStatus::kDualFeasible;
    outcome_.bound_valid = true;
    outcome_.bound = bound;
    outcome_.point_attains_bound = false;
    outcome_.point = &worse_;
    ++g_counters.worse_trials;
    return outcome_;
  }

 private:
  std::unique_ptr<beers::TrialSession> inner_;
  const HighsMipSolver& mipsolver_;
  NodeSolveOutcome outcome_;
  std::vector<double> worse_;
};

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
    noteLeafBranching(request.localdom);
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
    if ((g_handicaps & kVeryWeakBound) && outcome_.bound_valid) {
      outcome_.bound -= 1.0 + 0.5 * std::fabs(outcome_.bound);
      outcome_.point_attains_bound = false;
    }
    noteOpenLeaf(request.localdom);
    if (g_handicaps & kKeepChangedLists) request.localdom.markAllChanged();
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
    if (hidden()) return nullptr;
    std::unique_ptr<beers::TrialSession> trials = inner_->openTrials();
    if (trials && (g_handicaps & kWorseTrialPoint))
      trials.reset(
          new WorseTrialSession(std::move(trials), worker_->getMipSolver()));
    return trials;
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

  static std::vector<HighsDomainChange> branchings(const HighsDomain& dom) {
    std::vector<HighsDomainChange> b;
    for (HighsInt pos : dom.getBranchingPositions())
      b.push_back(dom.getDomainChangeStack()[pos]);
    return b;
  }
  // An accepted leaf (primal feasible, integral, every pair satisfied, a
  // joint-feasible lambda) whose valid bound its point does not attain,
  // with an integer column left unfixed.
  void noteOpenLeaf(const HighsDomain& localdom) {
    open_leaf_ = false;
    const HighsMipSolver& mipsolver = worker_->getMipSolver();
    if (!beers::primalFeasible(outcome_.status) || !outcome_.bound_valid ||
        outcome_.point_attains_bound || !outcome_.fractional ||
        !outcome_.fractional->empty() ||
        outcome_.duals != beers::DualMeaning::kJointFeasible ||
        !mipsolver.mipdata_->complementarityFeasible(*outcome_.point))
      return;
    bool unfixed = false;
    for (HighsInt i = 0; i < mipsolver.numCol() && !unfixed; ++i)
      unfixed = mipsolver.isColIntegral(i) &&
                localdom.col_upper_[i] - localdom.col_lower_[i] >= 0.5;
    if (!unfixed) return;
    ++g_counters.open_leaves;
    open_leaf_ = true;
    open_leaf_branchings_ = branchings(localdom);
  }
  // The node after such a leaf is its child by one integer-column
  // branching: the search branched the leaf instead of recovering it.
  void noteLeafBranching(const HighsDomain& localdom) {
    if (!open_leaf_) return;
    open_leaf_ = false;
    const std::vector<HighsDomainChange> b = branchings(localdom);
    if (b.size() != open_leaf_branchings_.size() + 1) return;
    for (size_t i = 0; i < open_leaf_branchings_.size(); ++i)
      if (!(b[i] == open_leaf_branchings_[i])) return;
    const HighsDomainChange& last = b.back();
    if (!last.isRow && worker_->getMipSolver().isColIntegral(last.column))
      ++g_counters.leaf_integer_branches;
  }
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
  bool open_leaf_ = false;
  std::vector<HighsDomainChange> open_leaf_branchings_;
};

std::unique_ptr<NodeRelaxation> createHandicapped(
    const beers::NodeRelaxationSetup& setup) {
  ++g_counters.creates;
  if (setup.worker.getMipSolver().mipdata_->rootlpsol.empty())
    ++g_counters.creates_before_root;
  return std::unique_ptr<NodeRelaxation>(new HandicappedNodeRelaxation(
      setup, std::unique_ptr<NodeRelaxation>(
                 new beers::DefaultNodeRelaxation(*setup.joint_lp))));
}

void printCounters() {
  std::cout << "RESULT evaluations=" << g_counters.evaluations << "\n"
            << "RESULT creates=" << g_counters.creates << "\n"
            << "RESULT clones=" << g_counters.clones << "\n"
            << "RESULT creates_before_root="
            << g_counters.creates_before_root << "\n"
            << "RESULT stale_calls=" << g_counters.stale_calls << "\n"
            << "RESULT rows_kept=" << g_counters.rows_kept << "\n"
            << "RESULT generations=" << g_counters.generations.size() << "\n"
            << "RESULT worse_trials=" << g_counters.worse_trials << "\n"
            << "RESULT open_leaves=" << g_counters.open_leaves << "\n"
            << "RESULT leaf_integer_branches="
            << g_counters.leaf_integer_branches << "\n";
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

// `child leaf <mask|default> <items>`: a knapsack over binaries with one
// complementarity pair and an integer column z in [0, 10] that no row and
// no cost touches.  The node LPs are pair feasible, so every integral node
// point is a leaf, and z is never fixed by branching on the knapsack.
int childLeaf(const std::string& mask, int items) {
  HighsLp lp;
  const HighsInt n = items;
  // columns: x (n binaries), s, lam (the pair), z
  const HighsInt s_col = n, lam_col = n + 1, z_col = n + 2;
  lp.num_col_ = n + 3;
  lp.sense_ = ObjSense::kMinimize;
  lp.col_cost_.assign(lp.num_col_, 0.0);
  lp.col_lower_.assign(lp.num_col_, 0.0);
  lp.col_upper_.assign(lp.num_col_, 1.0);
  lp.col_upper_[z_col] = 10.0;
  lp.integrality_.assign(lp.num_col_, HighsVarType::kContinuous);
  // rows: 0: knapsack sum w_i x_i <= cap; 1: s + lam <= 1
  std::vector<double> w(n);
  double total = 0.0;
  for (HighsInt i = 0; i < n; ++i) {
    w[i] = 3.0 + (7 * i % 11) + 0.5 * (i % 3);
    lp.col_cost_[i] = -(w[i] + 1.0 + (5 * i % 7));
    lp.integrality_[i] = HighsVarType::kInteger;
    total += w[i];
  }
  lp.col_cost_[s_col] = -0.25;
  lp.col_cost_[lam_col] = -0.5;
  lp.integrality_[z_col] = HighsVarType::kInteger;
  lp.num_row_ = 3;
  lp.row_lower_ = {-kHighsInf, -kHighsInf, 2.0};
  lp.row_upper_ = {0.45 * total, 1.0, kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_.assign(1, 0);
  for (HighsInt c = 0; c < lp.num_col_; ++c) {
    if (c < n) {
      lp.a_matrix_.index_.push_back(0);
      lp.a_matrix_.value_.push_back(w[c]);
      lp.a_matrix_.index_.push_back(2);
      lp.a_matrix_.value_.push_back(1.0);
    } else if (c == s_col || c == lam_col) {
      lp.a_matrix_.index_.push_back(1);
      lp.a_matrix_.value_.push_back(1.0);
    }
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
  }
  Highs h;
  h.setOptionValue("bilevel_compl_root_cuts", false);
  h.setOptionValue("presolve", "off");
  h.setOptionValue("threads", 1);
  // Incumbents come from tree leaves only.
  h.setOptionValue("mip_heuristic_effort", 0.0);
  for (const char* o :
       {"mip_heuristic_run_feasibility_jump", "mip_heuristic_run_rens",
        "mip_heuristic_run_rins", "mip_heuristic_run_root_reduced_cost",
        "mip_heuristic_run_shifting", "mip_heuristic_run_zi_round",
        "bilevel_root_heuristics", "bilevel_clns", "bilevel_padm_node"})
    h.setOptionValue(o, false);
  if (mask != "default") {
    g_handicaps = (unsigned)std::stoul(mask);
    h.setOptionValue("bilevel_node_relaxation", "test-handicapped");
  }
  h.passModel(lp);
  h.addComplementarityPair(s_col, lam_col, false);
  h.run();
  std::cout << "RESULT status=" << h.modelStatusToString(h.getModelStatus())
            << "\n";
  std::cout.precision(12);
  std::cout << "RESULT objective=" << h.getInfo().objective_function_value
            << "\n";
  std::cout << "RESULT nodes=" << h.getInfo().mip_node_count << "\n";
  printCounters();
  return 0;
}

// `child kkt <mask|default> <instance> <lp-lp|mip-lp> <threads>`: a bilevel
// instance through the Beers solver.
int childKkt(const std::string& mask, const std::string& path,
             const std::string& mode, int threads, bool standardRoot) {
  using Problem = beers::core::KktReformulation;
  using Solver = beers::core::Solver;
  Solver::Options options;
  options.time_limit(300);
  options.threads(threads);
  // The leaf-recovery scenario is pinned on the tree that follows the
  // solver object's root vertex.
  if (standardRoot) options.add_highs_option("bilevel_node_lp_cold_solves", "off");
  // The parallel case's mip-lp model has pairs and integer columns, which
  // keep the serial tree unless the run asks for the parallel one by name.
  if (threads > 1) options.add_highs_option("bilevel_parallel_tree", "on");
  if (mask != "default") {
    g_handicaps = (unsigned)std::stoul(mask);
    options.add_highs_option("bilevel_node_relaxation", "test-handicapped");
  }
  // mip-lp is internal: KktReformulation refuses it without the switch.
  if (mode == "mip-lp") setenv("BEERS_ALLOW_MIP_LP", "1", 1);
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
// arms at four threads, one whose tree restarts (both mip-lp), and one
// whose mip-lp tree under a very weak bound accepts leaves with an unfixed
// integer column.
std::string kktSerial, kktParallel, kktRestart, kktLeaves;
// " standard-root" when the leaf scenario runs with the cold route off.
std::string kktLeavesRoot;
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
  const Run d = runChild("kkt default \"" + kktSerial + "\" lp-lp 1", "BEERS_VERBOSE=1");
  const Run h = runChild("kkt 0 \"" + kktSerial + "\" lp-lp 1", "BEERS_VERBOSE=1");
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

// Accepted leaves with a valid, unattained bound and an unfixed integer
// column occurred, were recovered, and none was branched on an integer
// column.
void checkLeafRecovery(const Run& r, const std::string& what) {
  beers_test::check(r.count("open_leaves") > 0 &&
                        r.nodeRelaxation("recoveries") > 0,
                    what + ": unattained leaves with an unfixed integer (" +
                        r.result["open_leaves"] + ") and recoveries (" +
                        std::to_string(r.nodeRelaxation("recoveries")) +
                        ") occurred");
  beers_test::check(r.count("leaf_integer_branches") == 0,
                    what + ": no such leaf was branched on an integer "
                           "column (" +
                        r.result["leaf_integer_branches"] + ")");
}

void caseCorrectness() {
  struct Case {
    unsigned mask;
    const char* name;
  };
  const Case cases[] = {{kWeakBound, "weak bound"},
                        {kVeryWeakBound, "very weak bound"},
                        {kHideJoint, "hidden joint LP"},
                        {kScrambleDuals, "scrambled lambda"},
                        {kHideJoint | kPrimalCutsOnly, "primal cut rows only"},
                        {kNoBranchingDuals, "no branching lambda"},
                        {kNoStarts, "no starts"},
                        {kWorseTrialPoint, "unattained trial bounds"},
                        {kKeepChangedLists, "changed lists left set"},
                        {kAllHandicaps, "all handicaps"},
                        {kAllWithTrials, "all handicaps with trial solves"}};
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
    const Run k = runChild("kkt " + mask + " \"" + kktSerial + "\" lp-lp 1", "BEERS_VERBOSE=1");
    const std::string what = std::string(c.name) + ", KKT instance";
    beers_test::check(k.result["status"] == "Optimal" &&
                          sameObjective(k.value("objective"), kKktSerialOptimum),
                      what + ": the reference optimum, got " +
                          k.result["status"] + " " + k.result["objective"]);
    // The rule each handicap stands for must have run.
    if (c.mask & (kWeakBound | kVeryWeakBound))
      beers_test::check(k.nodeRelaxation("recoveries") > 0,
                        what + ": recoveries with the joint LP ran (" +
                            std::to_string(k.nodeRelaxation("recoveries")) +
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
      beers_test::check(refused > 0,
                        what + ": rows with a dual entry were refused (" +
                            std::to_string(refused) + " refused, " +
                            k.result["rows_kept"] + " kept)");
    }
    dumpOnFailure(k);
  }

  // An accepted leaf whose valid bound its point does not attain is
  // recovered at once, never branched on an unfixed integer column: the
  // knapsack model, whose integral node points are leaves with z unfixed.
  {
    const Run d = runChild("leaf default 12");
    const Run h = runChild("leaf " + std::to_string(kVeryWeakBound) + " 12");
    const std::string what = "very weak bound, leaf model";
    beers_test::check(d.result["status"] == "Optimal" &&
                          h.result["status"] == "Optimal" &&
                          sameObjective(h.value("objective"),
                                        d.value("objective")),
                      what + ": the default's optimum " +
                          d.result["objective"] + ", got " +
                          h.result["status"] + " " + h.result["objective"]);
    checkLeafRecovery(h, what);
    dumpOnFailure(h);
  }

  // Scrambled lambda: the lambda completion runs before a leaf claim.  On
  // the serial KKT instance under -r lp-lp a completion succeeds on about one
  // leaf in 400 (the scrambled points rarely admit a KKT completion), so the
  // rule is checked on bmilplib_110_10 under -r mip-lp: 10 completions of
  // about 2550 attempts there, the default's optimum.
  {
    const Run d = runChild("kkt default \"" + kktRestart + "\" mip-lp 1");
    const Run h = runChild("kkt " + std::to_string(kScrambleDuals) + " \"" +
                           kktRestart + "\" mip-lp 1", "BEERS_VERBOSE=1");
    const std::string what = "scrambled lambda, mip-lp";
    beers_test::check(d.result["status"] == "Optimal" &&
                          h.result["status"] == "Optimal" &&
                          sameObjective(h.value("objective"),
                                        d.value("objective")),
                      what + ": the default's optimum " +
                          d.result["objective"] + ", got " +
                          h.result["status"] + " " + h.result["objective"]);
    beers_test::check(h.nodeRelaxation("lambda completions") > 0,
                      what + ": lambda completions ran (" +
                          std::to_string(h.nodeRelaxation(
                              "lambda completions")) +
                          ")");
    dumpOnFailure(h);
  }
  // -r mip-lp, integer leader columns: the default's optimum in this run.
  {
    const Run d = runChild("kkt default \"" + kktRestart + "\" mip-lp 1");
    const Run h = runChild("kkt " + std::to_string(kWorseTrialPoint) + " \"" +
                           kktRestart + "\" mip-lp 1");
    const std::string what = "unattained trial bounds, mip-lp";
    beers_test::check(d.result["status"] == "Optimal" &&
                          h.result["status"] == "Optimal" &&
                          sameObjective(h.value("objective"),
                                        d.value("objective")),
                      what + ": the default's optimum " +
                          d.result["objective"] + ", got " +
                          h.result["status"] + " " + h.result["objective"]);
    beers_test::check(h.count("worse_trials") > 0,
                      what + ": trials with an unattained bound ran (" +
                          h.result["worse_trials"] + ")");
    dumpOnFailure(h);
  }
  {
    const unsigned mask = kVeryWeakBound | kHideJoint | kNoBranchingDuals |
                          kNoStarts;
    const Run d = runChild("kkt default \"" + kktLeaves + "\" mip-lp 1" +
                           kktLeavesRoot);
    const Run h = runChild("kkt " + std::to_string(mask) + " \"" +
                           kktLeaves + "\" mip-lp 1" + kktLeavesRoot);
    const std::string what = "very weak bound without a joint LP, mip-lp";
    beers_test::check(d.result["status"] == "Optimal" &&
                          h.result["status"] == "Optimal" &&
                          sameObjective(h.value("objective"),
                                        d.value("objective")),
                      what + ": the default's optimum " +
                          d.result["objective"] + ", got " +
                          h.result["status"] + " " + h.result["objective"]);
    checkLeafRecovery(h, what);
    dumpOnFailure(h);
  }
}

void caseParallel() {
  // Both budget policies must actually enter the parallel tree. In work mode,
  // worker clones prove that tick budgets no longer force serial scheduling.
  for (const char* env : {"BEERS_DETERMINISTIC=0", "BEERS_DETERMINISTIC=1"}) {
    const Run d = runChild("kkt default \"" + kktParallel + "\" mip-lp 4", env);
    for (unsigned mask : {(unsigned)kAllHandicaps, (unsigned)kAllWithTrials}) {
      const std::string what =
          "parallel tree (" + std::string(env) + "), handicaps " + std::to_string(mask);
      const Run h = runChild("kkt " + std::to_string(mask) + " \"" +
                                 kktParallel + "\" mip-lp 4",
                             env);
      beers_test::check(d.result["status"] == "Optimal" &&
                            h.result["status"] == "Optimal" &&
                            sameObjective(h.value("objective"),
                                          d.value("objective")),
                        what + ": the default's optimum " +
                            d.result["objective"] + ", got " +
                            h.result["status"] + " " + h.result["objective"]);
      // Clones are made only when the tree goes parallel: for the new workers
      // and for the master's recreated search.  The asynchronous tree arms on
      // its frontier (eight open nodes per thread), not on the clock.
      beers_test::check(h.count("clones") > 0,
                        what + ": the tree went parallel and the workers' "
                               "relaxations are clones (" +
                            h.result["clones"] + ")");
      beers_test::check(h.count("stale_calls") == 0,
                        what + ": no call after a generation ended");
      dumpOnFailure(h);
    }
  }
}

void caseRestart() {
  const Run d = runChild("kkt default \"" + kktRestart + "\" mip-lp 1");
  for (unsigned mask : {(unsigned)kAllHandicaps, (unsigned)kAllWithTrials}) {
    const std::string what = "restart, handicaps " + std::to_string(mask);
    const Run h = runChild("kkt " + std::to_string(mask) + " \"" +
                           kktRestart + "\" mip-lp 1");
    beers_test::check(d.result["status"] == "Optimal" &&
                          h.result["status"] == "Optimal" &&
                          sameObjective(h.value("objective"),
                                        d.value("objective")),
                      what + ": the default's optimum " +
                          d.result["objective"] + ", got " +
                          h.result["status"] + " " + h.result["objective"]);
    const bool restarted =
        h.out.find("Restarting search from the root node") !=
        std::string::npos;
    beers_test::check(restarted, what + ": the tree restarted");
    beers_test::check(h.count("creates_before_root") == 0 &&
                          h.count("creates") >= 2,
                      what + ": the factory ran only from a solved root (" +
                          h.result["creates"] + " calls, " +
                          h.result["creates_before_root"] + " before it)");
    beers_test::check(h.count("generations") >= 2,
                      what + ": instances built from " +
                          h.result["generations"] + " root generations");
    beers_test::check(h.count("stale_calls") == 0,
                      what + ": no instance called after its generation "
                             "ended (" +
                          h.result["stale_calls"] + ")");
    dumpOnFailure(h);
  }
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
    if (std::string(argv[2]) == "leaf")
      return childLeaf(argv[3], argc > 4 ? std::atoi(argv[4]) : 12);
    if (std::string(argv[2]) == "kkt" && argc >= 7)
      return childKkt(argv[3], argv[4], argv[5], std::atoi(argv[6]),
                      argc > 7 && std::string(argv[7]) == "standard-root");
    return 2;
  }
  if (argc < 6) {
    std::cerr << "usage: " << argv[0]
              << " transparency|correctness|parallel|restart <serial> "
                 "<parallel> <restart> <leaves> [standard-root]\n";
    return 2;
  }
  kktSerial = argv[2];
  kktParallel = argv[3];
  kktRestart = argv[4];
  kktLeaves = argv[5];
  if (argc > 6 && std::string(argv[6]) == "standard-root")
    kktLeavesRoot = " standard-root";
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
