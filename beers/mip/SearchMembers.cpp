/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsSearch written for Beers: the node relaxation it solves
// through, the node LP load and the leaf completion, the conflict context,
// and the local queue of open nodes.  The forked
// beers/forked/mip/HighsSearch.cpp keeps the upstream members.
#include <chrono>
#include <cstring>
#include <numeric>

#include "beers/util/feature_controls.h"
#include "beers/node/default_node_relaxation.h"
#include "lp_data/HConst.h"
#include "mip/HighsCutGeneration.h"
#include "mip/HighsDomainChange.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsSearch.h"

using namespace beers::mip;

void HighsSearch::setRelaxation(
    std::unique_ptr<beers::NodeRelaxation> relaxation) {
  relaxation_ = std::move(relaxation);
  lp = relaxation_ ? relaxation_->jointLp() : nullptr;
}

void HighsSearch::syncRelaxation() {
  relaxation_->syncDomain(localdom);
  localdom.clearChangedCols();
  localdom.clearChangedRows();
}

void HighsSearch::setLpRelaxation(HighsLpRelaxation* lp) {
  setRelaxation(std::unique_ptr<beers::NodeRelaxation>(
      new beers::DefaultNodeRelaxation(*lp)));
}

beers::ConflictContext HighsSearch::conflictContext() {
  return beers::ConflictContext{localdom,          mipworker.getGlobalDomain(),
                                getConflictPool(), pseudocost,
                                getCutPool(),      getUpperLimit()};
}

double HighsSearch::queueLocalNode(HighsNodeQueue& nodequeue,
                                   double lower_bound, double estimate,
                                   HighsInt depth, const LpStartTag& start) {
  return nodequeue.emplaceLocalNode(localdom, queuePathCache_,
                                    queueFrozenBranchings_, lower_bound,
                                    estimate, depth, start);
}

// openNodesToQueue costs O(depth) per open node -- a re-propagation on every
// backtrack plus a reduced domain-change stack per queued node -- so a stack
// of depth d costs O(d^2) time and memory.  Pair models dive that deep: on
// nexp-150-20-8-5_0_100 (pure LP-LP, 21k pairs) each pair branch costs one
// degenerate pivot on a flat bound, so a dive runs ~1000 levels before the
// bound reaches the cutoff, every level leaving an open sibling; queueing
// such a stack re-propagates all 21k pairs per level and took 10+ s past -t
// on a development machine (40 s on the reference machine at -t 300).  On a limit stop those
// nodes are never processed, so only their bound matters: every open subtree
// hangs below a stack entry whose lower bound it inherits, and the minimum
// over those entries is a valid (if slightly weaker) dual bound.
double HighsSearch::abandonOpenNodes(int64_t& num_open) {
  double lb = kHighsInf;
  num_open = 0;
  for (const NodeData& nodeData : nodestack) {
    if (nodeData.opensubtrees == 0) continue;
    lb = std::min(lb, nodeData.lower_bound);
    ++num_open;  // one queued node per entry, as openNodesToQueue makes
  }
  if (nodestack.empty()) return lb;
  for (NodeData& nodeData : nodestack) releaseKept(nodeData);
  nodestack.clear();
  localdom.backtrackToGlobal();
  syncRelaxation();
  return lb;
}

LpStartTag HighsSearch::queuedStart(const LpBasis* basis, NodeData* parent) {
  if (parent && parent->opensubtrees == 0 &&
      parent->kept.source != BeersLpSource::kNone) {
    LpStartTag start = parent->kept;
    parent->kept = LpStartTag();
    return start;
  }
  if (!basis || !lp) return LpStartTag();
  LpStartTag start(*basis);
  lp->keepStart(start);
  return start;
}

void HighsSearch::releaseKept(NodeData& node) {
  if (node.kept.source == BeersLpSource::kNone) return;
  if (lp) lp->releaseStart(node.kept);
  node.kept = LpStartTag();
}

void HighsSearch::loadNodeLp(HighsLpRelaxation& lpCopy) const {
  lpCopy.setProfiling(mipsolver.profiling_);
  lpCopy.loadModel();
  lpCopy.changeColBoundsRange(0, mipsolver.numCol() - 1,
                              localdom.col_lower_.data(),
                              localdom.col_upper_.data());
  // ... and the node's ROW bounds.  A row-active complementarity branching
  // pins a model row, and loadModel() copies the model's bounds, so without
  // this the fresh LP is a RELAXATION of the node being re-evaluated:
  // evaluateNode() calls flushDomain(localdom), but changedrows_ was already
  // consumed by the earlier flush, so nothing replays the pin.  The bound
  // direction is safe, but currnode.lower_bound, the estimate and any
  // pseudocost observation would then describe a different node.
  // Same NOT OBSERVED caveat as the all-fixed prune in branch() -- this
  // block was reached zero times on 45 curated instances.
  if (mipsolver.numRow() > 0 &&
      (HighsInt)localdom.row_lower_.size() >= mipsolver.numRow())
    lpCopy.changeRowBoundsRange(0, mipsolver.numRow() - 1,
                                localdom.row_lower_.data(),
                                localdom.row_upper_.data());
}

const std::vector<double>* HighsSearch::completeLeafLambda(
    const beers::NodeSolveOutcome& outcome, double& objective) {
  objective = outcome.objective;
  if (outcome.duals == beers::DualMeaning::kJointFeasible) return outcome.point;
  // Lambda completion before a leaf claim: the point's lambda says nothing
  // about joint feasibility, so it is re-derived at the point's fixed
  // primal part (model bounds, minimal violation) before the point may be
  // claimed as a leaf.
  HighsMipSolverData& mipdata = *mipsolver.mipdata_;
  LambdaCleanup& lc = mipdata.lambda_cleanup_;
  if (lc.built) {
    if (!completionWorker_)
      completionWorker_.reset(new LambdaCleanupWorker());
    // A tree worker's completions are the solve's own work; a heuristic
    // search's LP books nothing.
    LpWorkTally* tally = lp ? lp->workTally() : nullptr;
    completionWorker_->attachWork(tally ? &tally->completion : nullptr);
    completedLeaf_ = *outcome.point;
    double residual;
    if (lc.repairAtFixedPrimal(mipdata, *outcome.point, *completionWorker_,
                               completedLeaf_, residual)) {
      ++mipdata.counters_.node_lambda_completions_;
      bool integerfeasible;
      objective = checkSol(completedLeaf_, integerfeasible);
      return &completedLeaf_;
    }
  }
  ++mipdata.counters_.node_lambda_completion_failures_;
  return nullptr;
}

HighsSearch::NodeResult HighsSearch::recoverWithJointRelaxation() {
  ++mipsolver.mipdata_->counters_.node_recoveries_;
  HighsLpRelaxation lpCopy(mipsolver);
  // The temporary LP belongs to this search's worker, as every other
  // worker LP: under the parallel lock a candidate it finds goes to the
  // worker's buffer and a dual proof uses the worker's global domain.
  // Without a worker, the LP would call the serial addIncumbent from a
  // worker thread, which writes the master domain while the other
  // workers run.  Set before loadNodeLp, so that loadModel takes the
  // worker's global bounds (the master's at -j 1, where they agree).
  lpCopy.setMipWorker(mipworker);
  // It books where the search's LP books (SolveWork.h).
  lpCopy.setWorkTally(lp ? lp->workTally() : nullptr);
  loadNodeLp(lpCopy);
  const size_t stack_size = nodestack.size();
  std::unique_ptr<beers::NodeRelaxation> outerRelaxation =
      std::move(relaxation_);
  setLpRelaxation(&lpCopy);
  recoveryEvaluation_ = true;
  NodeResult result = evaluateNode();
  if (result == NodeResult::kOpen) result = branch();
  recoveryEvaluation_ = false;
  setRelaxation(std::move(outerRelaxation));
  // The temporary relaxation consumed the changed lists of everything the
  // evaluation and the branching did to the domain (propagation, reduced-
  // cost fixing, the branching itself), so the search's relaxation is
  // handed the whole domain again.
  localdom.markAllChanged();
  syncRelaxation();
  // The starts the temporary relaxation left on the stack describe its LP,
  // not the search's relaxation.
  for (size_t i = stack_size - 1; i < nodestack.size(); ++i)
    nodestack[i].nodeStart = beers::NodeStartHandle();
  return result;
}
