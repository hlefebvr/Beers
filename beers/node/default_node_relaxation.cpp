/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Node-relaxation interface of the Beers solver                      */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "beers/node/default_node_relaxation.h"

#include <cassert>
#include <memory>

#include "beers/util/feature_controls.h"
#include "mip/HighsCutGeneration.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsDomain.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsRedcostFixing.h"
#include "util/HighsCDouble.h"

using namespace beers::mip;

namespace beers {

namespace {

// The kind tag of the default's start handles (an LpBasis).
const char kStartKind = 0;

NodeSolveStatus nodeSolveStatus(HighsLpRelaxation::Status status) {
  switch (status) {
    case HighsLpRelaxation::Status::kOptimal:
      return NodeSolveStatus::kOptimal;
    case HighsLpRelaxation::Status::kUnscaledPrimalFeasible:
      return NodeSolveStatus::kPrimalFeasible;
    case HighsLpRelaxation::Status::kUnscaledDualFeasible:
      return NodeSolveStatus::kDualFeasible;
    case HighsLpRelaxation::Status::kUnscaledInfeasible:
      return NodeSolveStatus::kNeither;
    case HighsLpRelaxation::Status::kInfeasible:
      return NodeSolveStatus::kInfeasible;
    case HighsLpRelaxation::Status::kUnbounded:
      return NodeSolveStatus::kUnbounded;
    case HighsLpRelaxation::Status::kNotSet:
    case HighsLpRelaxation::Status::kError:
      break;
  }
  return NodeSolveStatus::kNotSolved;
}

}  // namespace

// Strong branching on the joint LP: a Playground keeps the node's iterate,
// which the destructor restores (and re-solves).  The node's point is
// copied at the start: when the LP does not hold it at the end (the
// restoring re-solve declined, or the vector behind the point was released
// with the engine state), the outcome's point shows the copy.
class DefaultTrialSession : public TrialSession {
 public:
  explicit DefaultTrialSession(DefaultNodeRelaxation& owner)
      : owner_(owner),
        lp_(*owner.lp_),
        playground_(new HighsLpRelaxation::Playground(lp_.playground())) {
    engine_lp_ =
        ::beers::core::beers_lp_selected(*lp_.getMipSolver().options_mip_);
    point_ = owner_.outcome_.point;
    // The LP's vector is current only as of its getter call (a solver
    // object may hold its answer back until it is read): the copy is taken
    // through the getter when the point is that vector.
    if (engine_lp_ && point_)
      owner_.trial_point_ =
          point_ == &lp_.colValues() ? lp_.colValues() : *point_;
  }
  ~DefaultTrialSession() override {
    playground_.reset();  // restores the node's iterate and re-solves
    if (engine_lp_ && point_ && owner_.outcome_.point == point_ &&
        (&lp_.colValues() != point_ || !lp_.getSolution().value_valid))
      owner_.outcome_.point = &owner_.trial_point_;
  }

  const NodeSolveOutcome& solve(HighsDomain& localdom) override {
    const int64_t iterations0 = lp_.getNumLpIterations();
    const double work0 = lp_.effort();
    const HighsLpRelaxation::Status status = playground_->solveLp(localdom);
    outcome_.iterations = lp_.getNumLpIterations() - iterations0;
    if (HighsLpRelaxation::scaledOptimal(status)) lp_.performAging();
    outcome_.work = lp_.effort() - work0;
    outcome_.status = nodeSolveStatus(status);
    // As for a node: the trial LP's point attains its objective, which
    // bounds the child exactly when the LP is dual feasible.
    const HighsMipSolver& mipsolver = lp_.getMipSolver();
    const std::vector<double>& x = lp_.colValues();
    HighsCDouble objective = -kHighsInf;
    if (solved(outcome_.status) && (HighsInt)x.size() >= mipsolver.numCol()) {
      objective = 0.0;
      for (HighsInt i = 0; i != mipsolver.numCol(); ++i)
        objective += x[i] * mipsolver.colCost(i);
    }
    outcome_.objective = double(objective);
    outcome_.bound_valid = dualFeasible(outcome_.status);
    outcome_.bound = outcome_.objective;
    outcome_.point_attains_bound = true;
    outcome_.duals = DualMeaning::kJointFeasible;
    outcome_.point = &lp_.colValues();
    // A trial solve does not rebuild the LP's fractional list.
    outcome_.fractional = nullptr;
    return outcome_;
  }

 private:
  DefaultNodeRelaxation& owner_;
  HighsLpRelaxation& lp_;
  std::unique_ptr<HighsLpRelaxation::Playground> playground_;
  bool engine_lp_ = false;
  const std::vector<double>* point_ = nullptr;
  NodeSolveOutcome outcome_;
};


DefaultNodeRelaxation::DefaultNodeRelaxation(HighsLpRelaxation& lp)
    : lp_(&lp) {}

const char* DefaultNodeRelaxation::name() const { return "default"; }

void DefaultNodeRelaxation::syncDomain(HighsDomain& localdom) {
  lp_->flushDomain(localdom);
}

void DefaultNodeRelaxation::resetToGlobalDomain(const HighsDomain& globaldom) {
  lp_->resetToGlobalDomain(globaldom);
#ifndef NDEBUG
  const HighsMipSolver& mipsolver = lp_->getMipSolver();
  for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
    assert(lp_->getModelView().col_lower[i] == globaldom.col_lower_[i] ||
           mipsolver.isColContinuous(i));
    assert(lp_->getModelView().col_upper[i] == globaldom.col_upper_[i] ||
           mipsolver.isColContinuous(i));
  }
#endif
}

void DefaultNodeRelaxation::setCutoff(double cutoff) {
  lp_->setObjectiveLimit(cutoff);
}

const NodeSolveOutcome& DefaultNodeRelaxation::evaluate(
    const NodeSolveRequest& request) {
  HighsDomain& localdom = request.localdom;
  lp_->flushDomain(localdom);
  lp_->setObjectiveLimit(request.cutoff);

#ifndef NDEBUG
  const HighsMipSolver& mipsolver = lp_->getMipSolver();
  for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
    assert(lp_->getModelView().col_lower[i] == localdom.col_lower_[i] ||
           mipsolver.isColContinuous(i));
    assert(lp_->getModelView().col_upper[i] == localdom.col_upper_[i] ||
           mipsolver.isColContinuous(i));
  }
#endif
  const int64_t iterations0 = lp_->getNumLpIterations();
  const double work0 = lp_->effort();
  // The tolerance is restored straight after the solve.
  double saved_primal_tolerance = 0.0;
  if (request.primal_tolerance > 0.0) {
    saved_primal_tolerance = lp_->primalFeasibilityTolerance();
    lp_->setPrimalFeasibilityTolerance(request.primal_tolerance);
  }
  HighsLpRelaxation::Status status;
  {
    struct TreeTraceScope {
      HighsLpRelaxation& lp;
      TreeTraceScope(HighsLpRelaxation& l, bool tree) : lp(l) {
        lp.setTreeLpTraceContext(tree);
      }
      ~TreeTraceScope() { lp.setTreeLpTraceContext(false); }
    } trace_scope(*lp_, request.tree_trace);
    status = lp_->resolveLp(&localdom);
  }
  if (request.primal_tolerance > 0.0)
    lp_->setPrimalFeasibilityTolerance(saved_primal_tolerance);

  outcome_.status = nodeSolveStatus(status);
  outcome_.cutoff_reached = status == HighsLpRelaxation::Status::kInfeasible &&
                            lp_->currentLpStatus() == LpStatus::kObjectiveCutoff;
  outcome_.interrupted = lp_->lastSolveInterrupted();
  outcome_.objective = lp_->getObjective();
  // The joint LP's point attains its own objective; the objective bounds
  // the node exactly when the LP is dual feasible.
  outcome_.bound_valid = dualFeasible(outcome_.status);
  outcome_.bound = outcome_.objective;
  outcome_.point_attains_bound = true;
  outcome_.duals = DualMeaning::kJointFeasible;
  outcome_.point = &lp_->colValues();
  outcome_.fractional = &lp_->getFractionalIntegers();
  outcome_.iterations = lp_->getNumLpIterations() - iterations0;
  outcome_.work = lp_->effort() - work0;
  return outcome_;
}

NodeStartHandle DefaultNodeRelaxation::commitSolve() {
  lp_->storeBasis();
  lp_->performAging();
  NodeStartHandle start;
  start.state = lp_->getStoredBasis();
  start.kind = &kStartKind;
  return start;
}

void DefaultNodeRelaxation::setStart(const NodeStartHandle& start,
                                     bool only_if_consistent) {
  if (start.kind != &kStartKind || !start.state) return;
  std::shared_ptr<const LpBasis> basis =
      std::static_pointer_cast<const LpBasis>(start.state);
  if (only_if_consistent &&
      (HighsInt)basis->row_status.size() != lp_->numRows())
    return;
  lp_->setStoredBasis(std::move(basis));
}

const LpBasis* DefaultNodeRelaxation::startBasis(
    const NodeStartHandle& start) {
  if (start.kind != &kStartKind || !start.state) return nullptr;
  return static_cast<const LpBasis*>(start.state.get());
}

void DefaultNodeRelaxation::restoreStart() { lp_->recoverBasis(); }

void DefaultNodeRelaxation::refreshStartAfterSeparation() {
  if (lp_->getStatus() != HighsLpRelaxation::Status::kError &&
      lp_->getStatus() != HighsLpRelaxation::Status::kNotSet)
    lp_->storeBasis();

  std::shared_ptr<const LpBasis> basis = lp_->getStoredBasis();
  if (!basis || !lp_->basisConsistent(*basis)) {
    std::shared_ptr<LpBasis> b = std::make_shared<LpBasis>();
    HighsLpRelaxation::toLpBasis(lp_->getMipSolver().mipdata_->firstrootbasis,
                                 *b);
    b->row_status.resize(lp_->numRows(), LpBasisStatus::kBasic);
    basis = std::move(b);
    lp_->setStoredBasis(basis);
  }
}

void DefaultNodeRelaxation::setIterationLimit(HighsInt limit) {
  lp_->setIterationLimit(limit);
}

const std::vector<double>* DefaultNodeRelaxation::reducedCosts() const {
  if (!HighsLpRelaxation::unscaledDualFeasible(lp_->getStatus()))
    return nullptr;
  return &lp_->colDuals();
}

double DefaultNodeRelaxation::degeneracyFactor(
    const HighsDomain& localdom) const {
  return lp_->computeLPDegneracy(localdom);
}

void DefaultNodeRelaxation::reduceDomainWithDuals(
    const DualReductionContext& context) {
  const HighsMipSolver& mipsolver = lp_->getMipSolver();
  const HighsMipSolverData& mipdata = *mipsolver.mipdata_;
  if (context.upper_limit == kHighsInf) {
    lp_->computeBasicDegenerateDuals(kHighsInf, context.localdom,
                                     context.globaldom, context.conflictpool,
                                     context.pseudocost, true);
    return;
  }
  // Reduced-cost fixing needs gap = upper limit - LP objective >= 0.  The
  // search prunes on the reported bound and runs this only after the prune
  // lower_bound > cutoff bound, as stock HiGHS does before propagateRedCost.
  // A node can still arrive here with its LP objective past the limit, and
  // so with a negative gap, which the fixing formulas are not written for,
  // when a wrapper reports a bound weaker than the LP objective (issue
  // #128).  With this relaxation's own bound (= LP objective) it cannot:
  // the prune and this context read one limit per evaluation, also in the
  // asynchronous tree (issue #155; HighsSearch::evaluateNode asserts it).
  // The guard stays for relaxations that wrap this one.
  // A dual feasible LP's objective bounds every point of the node, so an
  // objective past the limit proves that no point better than the limit is
  // left: mark the domain infeasible, and the search closes the node at once
  // (kDomainInfeasible: tree weight credited, a cutoff observation on the
  // parent's branching, no conflict, since the infeasibility has no reason).
  // Skipping the fixing instead keeps such nodes open, and their children
  // inherit the weak bound: mask 245 of the seam test then asked for 23 times
  // as many reductions past the limit.  Without dual feasibility the
  // objective proves nothing, and no reduction is the valid answer.
  if (lp_->getObjective() > context.upper_limit) {
    if (HighsLpRelaxation::unscaledDualFeasible(lp_->getStatus()))
      context.localdom.markInfeasible();
    return;
  }
  if (!context.in_heuristic) {
    double gap = context.upper_limit - lp_->getObjective();
    lp_->computeBasicDegenerateDuals(
        gap + std::max(10 * mipdata.feastol, mipdata.epsilon * gap),
        context.localdom, context.globaldom, context.conflictpool,
        context.pseudocost, true);
  }
  HighsRedcostFixing::propagateRedCost(
      mipsolver, context.localdom, context.globaldom, *lp_,
      context.conflictpool, context.pseudocost, context.upper_limit);
  mipsolver.mipdata_->complementarityRedcostTighten(*lp_, context.localdom);
}

void DefaultNodeRelaxation::boundConflict(const ConflictContext& context) {
  if (context.upper_limit != kHighsInf) {
    double rhs;
    if (lp_->computeDualProof(context.globaldom, context.upper_limit, inds_,
                              vals_, rhs)) {
      if (context.globaldom.infeasible()) return;
      context.localdom.conflictAnalysis(inds_.data(), vals_.data(),
                                        inds_.size(), rhs, context.conflictpool,
                                        context.globaldom, context.pseudocost);

      HighsCutGeneration cutGen(*lp_, context.cutpool);
      lp_->getMipSolver().mipdata_->debugSolution.checkCut(
          inds_.data(), vals_.data(), inds_.size(), rhs);
      cutGen.generateConflict(context.localdom, context.globaldom, inds_, vals_,
                              rhs);
    }
  }
}

void DefaultNodeRelaxation::infeasibilityConflict(
    const ConflictContext& context) {
  double rhs;
  if (lp_->currentLpStatus() == LpStatus::kObjectiveCutoff)
    lp_->performAging();

  if (lp_->computeDualInfProof(context.globaldom, inds_, vals_, rhs)) {
    if (context.globaldom.infeasible()) return;
    context.localdom.conflictAnalysis(inds_.data(), vals_.data(), inds_.size(),
                                      rhs, context.conflictpool,
                                      context.globaldom, context.pseudocost);

    HighsCutGeneration cutGen(*lp_, context.cutpool);
    lp_->getMipSolver().mipdata_->debugSolution.checkCut(
        inds_.data(), vals_.data(), inds_.size(), rhs);
    cutGen.generateConflict(context.localdom, context.globaldom, inds_, vals_,
                            rhs);
  }
}

void DefaultNodeRelaxation::acceptCuts(HighsCutSet& cuts) {
  lp_->addCuts(cuts);
}

std::unique_ptr<TrialSession> DefaultNodeRelaxation::openTrials() {
  return std::unique_ptr<TrialSession>(new DefaultTrialSession(*this));
}

BranchingDuals DefaultNodeRelaxation::branchingDuals(
    const BranchingDualRequest& request) {
  BranchingDuals duals;
  HighsMipSolverData& mipdata = *lp_->getMipSolver().mipdata_;
  LambdaCleanup& lc = mipdata.lambda_cleanup_;
  if (!mipdata.mipsolver.options_mip_->bilevel_dual_cleanup || !lc.built)
    return duals;
  // Its LPs are the solve's own work when the joint LP's are.
  beers::mip::LpWorkTally* tally = lp_->workTally();
  cleanup_.attachWork(tally ? &tally->cleanup : nullptr);
  const LambdaCleanup::Result result =
      lc.run(mipdata, request.localdom, request.point, cleanup_, cleaned_dual_,
             nullptr);
  if (result == LambdaCleanup::Result::kInfeasiblePrune) {
    // The subtree's dual-completion system is empty under the current
    // local bounds (see LambdaCleanup::run).  Those bounds include
    // cutoff-conditional tightenings, so the exact claim is "no KKT point
    // BETTER THAN THE CUTOFF below this node".
    duals.verdict = BranchingDuals::Verdict::kPruneBoundExceeding;
    return duals;
  }
  if (result == LambdaCleanup::Result::kCleaned) {
    duals.verdict = BranchingDuals::Verdict::kRanked;
    duals.per_pair = &cleaned_dual_;
  }
  // The pair values run() computed at the same point and domain (bitwise
  // the same values the candidate loop would compute).
  duals.pair_values = lambdaCleanupPairValues(cleanup_, request.point);
  if (duals.pair_values)
    duals.candidate_flags =
        lambdaCleanupCandidateFlags(cleanup_, request.point);
  return duals;
}

bool DefaultNodeRelaxation::overlayBranchingDuals(std::vector<double>& point) {
  const LambdaCleanup& lc = lp_->getMipSolver().mipdata_->lambda_cleanup_;
  // The cleaned float values of the last branchingDuals call, read in place
  // from the clean-up worker's LP (no LP call in between).
  const std::vector<double>* cleaned_float =
      LambdaCleanup::cleanedFloat(cleanup_);
  if (!cleaned_float) return true;
  for (size_t c = 0; c < lc.float_cols.size(); ++c) {
    const HighsInt mc = lc.float_cols[c];
    if (mc >= 0 && mc < (HighsInt)point.size() && c < cleaned_float->size())
      point[mc] = (*cleaned_float)[c];
  }
  return true;
}

void DefaultNodeRelaxation::noteBranchingSelection(bool ranking_changed_pick) {
  if (ranking_changed_pick)
    ++lp_->getMipSolver().mipdata_->lambda_cleanup_.picks_changed_;
}

double DefaultNodeRelaxation::cumulativeWork() const { return lp_->effort(); }

double DefaultNodeRelaxation::averageSolveIterations() const {
  return lp_->getAvgSolveIters();
}

std::unique_ptr<NodeRelaxation> DefaultNodeRelaxation::clone(
    const NodeRelaxationSetup& setup) const {
  // A fresh wrap of the worker's LP with a fresh clean-up worker: what a new
  // search always had.
  return std::unique_ptr<NodeRelaxation>(
      new DefaultNodeRelaxation(*setup.joint_lp));
}

}  // namespace beers
