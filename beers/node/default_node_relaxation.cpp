/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Node-relaxation interface of the Beers solver                      */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "beers/node/default_node_relaxation.h"

#include <cassert>

#include "mip/HighsDomain.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"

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

double DefaultNodeRelaxation::cumulativeWork() const { return lp_->effort(); }

}  // namespace beers
