// -----------------------------------------------------------------------------
/// @file
/// @brief  Tree nodes without an LP verdict (NodeSolveStatus::kNotSolved).
///
///         The binary registers the node relaxation `test-unresolved`: the
///         default joint LP, except that chosen nodes are reported unsolved
///         (kNotSolved, no valid bound) with the lambda of every pair set to
///         0 in the reported point, so that no pair is violated at the
///         iterate.  The model is the small pair model of ComplTestModels,
///         solved through the Highs API with its optimum enumerated by plain
///         LPs.
///
///         Cases (ctest beers_unresolved_node_<case>):
///           branch  every node with an open pair is reported unsolved, with
///                   the built-in simplex and with the Beers LP engine.  The
///                   search must branch each of them on an open pair and
///                   never close one: the node after an unsolved node is its
///                   child by one branching on a pair member, no node is
///                   closed by the re-solve fallback, and the tree reaches
///                   the enumerated optimum.
///           leaf    every node is reported unsolved, so the search branches
///                   down to nodes with every pair fixed; those are reported
///                   unsolved too, and the re-solves that follow get no
///                   answer either: the
///                   simplex factory is unregistered while they run (the
///                   solver objects built then answer nothing), under
///                   bilevel_simplex_solver=beers-lp, the only simplex
///                   selection whose answers a test can withhold.  The
///                   closed nodes keep their bounds, so the exhausted tree
///                   ends Unknown, not Optimal.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "ComplTestModels.hpp"
#include "Highs.h"
#include "TestUtil.hpp"
#include "beers/node/default_node_relaxation.h"
#include "beers/node/node_relaxation_registry.h"
#include "lp_data/BeersSimplexSolver.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"

namespace {

using beers::NodeRelaxation;
using beers::NodeSolveOutcome;

enum class Mode { kOpenPairs, kLeaves };
Mode g_mode = Mode::kOpenPairs;

struct Counters {
  long long evaluations = 0;
  // Nodes reported unsolved, and those among them whose next evaluation
  // was a child by one branching on a member of a pair.
  long long unsolved = 0;
  long long unsolved_branched = 0;
  // Nodes with every pair fixed reported unsolved (leaf case).
  long long unsolved_leaves = 0;
};
Counters g_counters;

// The simplex factory while the leaf case withholds the answers.
BeersSimplexFactory g_saved_factory = nullptr;
bool g_withholding = false;

void stopWithholding() {
  if (!g_withholding) return;
  setBeersSimplexFactory(g_saved_factory);
  g_withholding = false;
}

class UnresolvedNodeRelaxation : public NodeRelaxation {
 public:
  UnresolvedNodeRelaxation(const beers::NodeRelaxationSetup& setup,
                           std::unique_ptr<NodeRelaxation> inner)
      : worker_(&setup.worker), inner_(std::move(inner)) {}

  const char* name() const override { return "test-unresolved"; }

  void syncDomain(HighsDomain& localdom) override {
    inner_->syncDomain(localdom);
  }
  void resetToGlobalDomain(const HighsDomain& globaldom) override {
    stopWithholding();
    inner_->resetToGlobalDomain(globaldom);
  }
  void setCutoff(double cutoff) override { inner_->setCutoff(cutoff); }

  const NodeSolveOutcome& evaluate(
      const beers::NodeSolveRequest& request) override {
    stopWithholding();
    ++g_counters.evaluations;
    noteBranching(request.localdom);
    outcome_ = inner_->evaluate(request);
    unsolved_ = false;
    if (outcome_.status == beers::NodeSolveStatus::kInfeasible ||
        !outcome_.point)
      return outcome_;
    // No verdict and no violated pair at the reported iterate.
    const bool open = hasOpenPair(request.localdom);
    if (!open && g_mode == Mode::kOpenPairs) return outcome_;
    unsolved_ = true;
    ++(open ? g_counters.unsolved : g_counters.unsolved_leaves);
    point_ = *outcome_.point;
    const HighsLp& model = *worker_->getMipSolver().model_;
    for (const auto& p : model.bilevel_.pairs)
      if (p.second >= 0 && p.second < (HighsInt)point_.size())
        point_[p.second] = 0.0;
    for (const auto& p : model.bilevel_.row_pairs)
      if (p.second >= 0 && p.second < (HighsInt)point_.size())
        point_[p.second] = 0.0;
    outcome_.status = beers::NodeSolveStatus::kNotSolved;
    outcome_.bound_valid = false;
    outcome_.point = &point_;
    outcome_.fractional = &no_fractional_;
    branchings_ = branchings(request.localdom);
    if (!open) {
      // The re-solves of this node build fresh solver objects: built while
      // no simplex factory is registered, they answer nothing.  The next
      // call of this relaxation registers the factory again.
      g_saved_factory = beersSimplexFactory();
      setBeersSimplexFactory(nullptr);
      g_withholding = true;
    }
    return outcome_;
  }
  const NodeSolveOutcome& lastOutcome() const override { return outcome_; }
  beers::NodeStartHandle commitSolve() override {
    return inner_->commitSolve();
  }
  void setStart(const beers::NodeStartHandle& start,
                bool only_if_consistent) override {
    inner_->setStart(start, only_if_consistent);
  }
  void restoreStart() override { inner_->restoreStart(); }
  void refreshStartAfterSeparation() override {
    inner_->refreshStartAfterSeparation();
  }
  beers::CutRowSupport cutRowSupport() const override {
    return inner_->cutRowSupport();
  }
  void acceptCuts(HighsCutSet& cuts) override { inner_->acceptCuts(cuts); }
  void setIterationLimit(HighsInt limit) override {
    inner_->setIterationLimit(limit);
  }
  const std::vector<double>* reducedCosts() const override {
    return unsolved_ ? nullptr : inner_->reducedCosts();
  }
  double degeneracyFactor(const HighsDomain& localdom) const override {
    return inner_->degeneracyFactor(localdom);
  }
  void reduceDomainWithDuals(
      const beers::DualReductionContext& context) override {
    if (!unsolved_) inner_->reduceDomainWithDuals(context);
  }
  void boundConflict(const beers::ConflictContext& context) override {
    if (!unsolved_) inner_->boundConflict(context);
  }
  void infeasibilityConflict(const beers::ConflictContext& context) override {
    if (!unsolved_) inner_->infeasibilityConflict(context);
  }
  std::unique_ptr<beers::TrialSession> openTrials() override {
    return unsolved_ ? nullptr : inner_->openTrials();
  }
  HighsLpRelaxation* jointLp() override {
    return unsolved_ ? nullptr : inner_->jointLp();
  }
  // An unsolved node has no duals to rank its pairs with.
  beers::BranchingDuals branchingDuals(
      const beers::BranchingDualRequest& request) override {
    if (unsolved_) return {};
    return inner_->branchingDuals(request);
  }
  bool overlayBranchingDuals(std::vector<double>& point) override {
    return unsolved_ ? false : inner_->overlayBranchingDuals(point);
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
    return std::unique_ptr<NodeRelaxation>(
        new UnresolvedNodeRelaxation(setup, inner_->clone(setup)));
  }

 private:
  // A pair whose dual column can still be positive and whose primal side is
  // not fixed at its reference bound (presolve is off: the model's pair
  // indices are the solver's).
  bool hasOpenPair(const HighsDomain& localdom) const {
    const HighsLp& model = *worker_->getMipSolver().model_;
    for (const auto& p : model.bilevel_.pairs) {
      if (!(localdom.col_upper_[p.second] > 0.0)) continue;
      if (p.at_upper ? localdom.col_lower_[p.first] < p.bound_val
                     : localdom.col_upper_[p.first] > p.bound_val)
        return true;
    }
    for (const auto& p : model.bilevel_.row_pairs) {
      if (!(localdom.col_upper_[p.second] > 0.0)) continue;
      if (p.at_upper ? localdom.row_lower_[p.first] < p.bound_val
                     : localdom.row_upper_[p.first] > p.bound_val)
        return true;
    }
    return false;
  }
  static std::vector<HighsDomainChange> branchings(const HighsDomain& dom) {
    std::vector<HighsDomainChange> b;
    for (HighsInt pos : dom.getBranchingPositions())
      b.push_back(dom.getDomainChangeStack()[pos]);
    return b;
  }
  bool pairMember(const HighsDomainChange& c) const {
    const HighsLp& model = *worker_->getMipSolver().model_;
    for (const auto& p : model.bilevel_.pairs)
      if (!c.isRow && (c.column == p.first || c.column == p.second))
        return true;
    for (const auto& p : model.bilevel_.row_pairs)
      if (c.isRow ? c.column == p.first : c.column == p.second) return true;
    return false;
  }
  // The evaluation after an unsolved node: is it that node's child by one
  // branching on a pair member?
  void noteBranching(const HighsDomain& localdom) {
    if (!unsolved_) return;
    const std::vector<HighsDomainChange> b = branchings(localdom);
    if (b.size() != branchings_.size() + 1) return;
    for (size_t i = 0; i < branchings_.size(); ++i)
      if (!(b[i] == branchings_[i])) return;
    if (pairMember(b.back())) ++g_counters.unsolved_branched;
  }

  HighsMipWorker* worker_;
  std::unique_ptr<NodeRelaxation> inner_;
  NodeSolveOutcome outcome_;
  bool unsolved_ = false;
  std::vector<double> point_;
  std::vector<std::pair<HighsInt, double>> no_fractional_;
  std::vector<HighsDomainChange> branchings_;
};

std::unique_ptr<NodeRelaxation> createUnresolved(
    const beers::NodeRelaxationSetup& setup) {
  return std::unique_ptr<NodeRelaxation>(new UnresolvedNodeRelaxation(
      setup, std::unique_ptr<NodeRelaxation>(
                 new beers::DefaultNodeRelaxation(*setup.joint_lp))));
}

struct Log {
  long long fallback_closures = 0;  // "Failed to solve node ..."
  long long incomplete = 0;         // "... closed without an LP answer"
};

void logCallback(int type, const std::string& message,
                 const HighsCallbackOutput*, HighsCallbackInput*, void* data) {
  if (type != kCallbackLogging) return;
  Log& log = *static_cast<Log*>(data);
  if (message.find("Failed to solve node") != std::string::npos)
    ++log.fallback_closures;
  if (message.find("closed without an LP answer") != std::string::npos)
    ++log.incomplete;
}

struct Result {
  HighsModelStatus status = HighsModelStatus::kNotset;
  double objective = 0.0;
  double enumerated = 0.0;
  Log log;
};

Result solve(Mode mode, const std::string& simplex) {
  using namespace compl_test_models;
  g_mode = mode;
  g_counters = Counters();
  const ComplModel m = buildModel(3);
  Result r;
  Highs h;
  // The log reaches the callback only (the checks read its warnings).
  h.setOptionValue("log_to_console", false);
  // The model must branch: node cuts only, as the pair-branching tests run
  // it (the root cuts close it at the root), no presolve, no restart.
  h.setOptionValue("bilevel_compl_root_cuts", false);
  h.setOptionValue("bilevel_compl_node_cuts", true);
  h.setOptionValue("presolve", "off");
  h.setOptionValue("mip_allow_restart", false);
  h.setOptionValue("threads", 1);
  // The node's own point is the branching point.
  h.setOptionValue("bilevel_complementarity_branching_point", "node");
  h.setOptionValue("bilevel_simplex_solver", simplex);
  h.setOptionValue("bilevel_node_relaxation", "test-unresolved");
  h.setCallback(logCallback, &r.log);
  h.startCallback(kCallbackLogging);
  h.passModel(m.lp);
  for (const PairSpec& p : m.pairs)
    h.addComplementarityPair(p.s, p.lam, p.at_upper);
  for (const RowPairSpec& rp : m.row_pairs)
    h.addComplementarityRowPair(rp.row, rp.lam, 1);
  h.run();
  stopWithholding();
  r.status = h.getModelStatus();
  r.objective = h.getInfo().objective_function_value;
  r.enumerated = enumerateOptimum(m);
  std::printf(
      "%s: %s, objective %.9g (enumerated %.9g), %lld evaluations, %lld "
      "unsolved, %lld branched, %lld unsolved leaves, %lld fallback "
      "closures, %lld incomplete\n",
      simplex.c_str(), h.modelStatusToString(r.status).c_str(), r.objective,
      r.enumerated, g_counters.evaluations, g_counters.unsolved,
      g_counters.unsolved_branched, g_counters.unsolved_leaves,
      r.log.fallback_closures,
      r.log.incomplete);
  return r;
}

void caseBranch() {
  for (const std::string simplex : {"highs", "beers-lp"}) {
    const Result r = solve(Mode::kOpenPairs, simplex);
    const std::string what = "open pairs unsolved, " + simplex + ": ";
    beers_test::check(g_counters.unsolved > 0,
                      what + "nodes with an open pair were reported unsolved");
    // A child the cutoff propagation empties is never evaluated, so not
    // every unsolved node is followed by its child.
    beers_test::check(
        g_counters.unsolved_branched > 0,
        what + "the node after an unsolved node is its child by a pair "
               "branching (" +
            std::to_string(g_counters.unsolved_branched) + " of " +
            std::to_string(g_counters.unsolved) + ")");
    beers_test::check(r.log.fallback_closures == 0,
                      what + "no node closed by the re-solve fallback (" +
                          std::to_string(r.log.fallback_closures) + ")");
    beers_test::check(r.status == HighsModelStatus::kOptimal &&
                          beers_test::near(r.objective, r.enumerated,
                                           1e-6 * (1 + std::fabs(r.enumerated))),
                      what + "Optimal at the enumerated optimum");
  }
}

void caseLeaf() {
  const Result r = solve(Mode::kLeaves, "beers-lp");
  const std::string what = "leaves unsolved, beers-lp: ";
  beers_test::check(g_counters.unsolved_leaves > 0,
                    what + "nodes with every pair fixed were reported "
                           "unsolved");
  beers_test::check(r.log.fallback_closures > 0,
                    what + "leaves were closed after the re-solves failed (" +
                        std::to_string(r.log.fallback_closures) + ")");
  beers_test::check(r.status == HighsModelStatus::kUnknown &&
                        r.log.incomplete > 0,
                    what + "the exhausted tree ends Unknown (" +
                        Highs().modelStatusToString(r.status) + ")");
}

}  // namespace

int main(int argc, char** argv) {
  beers::registerNodeRelaxation("test-unresolved",
                                "the default with unsolved nodes (test only)",
                                &createUnresolved);
  const std::string which = argc > 1 ? argv[1] : "";
  if (which == "branch")
    caseBranch();
  else if (which == "leaf")
    caseLeaf();
  else {
    std::fprintf(stderr, "usage: %s branch|leaf\n", argv[0]);
    return 2;
  }
  return beers_test::failures ? 1 : 0;
}
