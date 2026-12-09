/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsSearch.h"

#include <chrono>
#include <cstring>
#include <numeric>

#include "beers/core/feature_controls.h"
#include "beers/node/default_node_relaxation.h"
#include "lp_data/HConst.h"
#include "mip/HighsCutGeneration.h"
#include "mip/HighsDomainChange.h"
#include "mip/HighsMipSolverData.h"

static bool beersBnbTrace() {
  static const bool on = std::getenv("BEERS_BNB_TRACE") != nullptr;
  return on;
}

HighsSearch::HighsSearch(HighsMipWorker& mipworker, HighsPseudocost& pseudocost)
    : mipworker(mipworker),
      mipsolver(mipworker.getMipSolver()),
      lp(nullptr),
      localdom(mipworker.getGlobalDomain()),
      pseudocost(pseudocost) {
  nnodes = 0;
  nleaves = 0;
  treeweight = 0.0;
  depthoffset = 0;
  lpiterations = 0;
  heurlpiterations = 0;
  sblpiterations = 0;
  upper_limit = kHighsInf;
  inheuristic = false;
  heuristic_source = kSolutionSourceHeuristic;
  inbranching = false;
  countTreeWeight = true;
  childselrule = mipsolver.submip ? ChildSelectionRule::kHybridInferenceCost
                                  : ChildSelectionRule::kRootSol;
  // setDomainChangeStack overwrites the infeasibility flag, so a global domain
  // that is ALREADY infeasible would silently become feasible here.  Upstream
  // guarded that with `assert(!localdom.infeasible())`, i.e. it assumed the
  // case never arises -- but it does: HighsMipSolver::run calls resetSearch()
  // on the master worker after the root phase, and root propagation against
  // the objective cutoff can prove that nothing better than the incumbent
  // exists, which IS an infeasible global domain.  (hp1.dat-100 reaches here
  // with lower_bound 1263.718 < upper_limit 1268.225, so it is not the
  // gap-closed case either -- the infeasibility is the optimality proof, and
  // lower_bound has simply not caught up yet.)  A debug build aborted on
  // exactly those instances.
  //
  // Preserve the flag across the reset rather than assert it away: nothing is
  // lost, and a search that must not dive still knows it.
  const bool global_domain_infeasible = this->localdom.infeasible();
  this->localdom.setDomainChangeStack(std::vector<HighsDomainChange>());
  if (global_domain_infeasible) this->localdom.markInfeasible();
}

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

double HighsSearch::checkSol(const std::vector<double>& sol,
                             bool& integerfeasible) const {
  HighsCDouble objval = 0.0;
  integerfeasible = true;
  for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
    objval += sol[i] * mipsolver.colCost(i);
    assert(std::isfinite(sol[i]));

    if (!integerfeasible || !mipsolver.isColInteger(i)) continue;

    if (fractionality(sol[i]) > getFeasTol()) {
      integerfeasible = false;
    }
  }

  return double(objval);
}

bool HighsSearch::orbitsValidInChildNode(
    const HighsDomainChange& branchChg) const {
  // Row-active branching stores a ROW index in .column (see
  // HighsDomainChange::column); orbits are column-permutation symmetries
  // with no row-symmetry equivalent, so a row-active branch simply can't
  // keep a stabilizer valid -- treat it the same as an unstabilized column.
  if (branchChg.isRow) return false;
  HighsInt branchCol = branchChg.column;
  // if the variable is integral or we are in an up branch the stabilizer only
  // stays valid if the column has been stabilized
  const NodeData& currNode = nodestack.back();
  if (!currNode.stabilizerOrbits ||
      currNode.stabilizerOrbits->orbitCols.empty() ||
      currNode.stabilizerOrbits->isStabilized(branchCol))
    return true;

  // a down branch stays valid if the variable is binary
  if (branchChg.boundtype == HighsBoundType::kUpper &&
      localdom.isGlobalBinary(branchChg.column))
    return true;

  return false;
}

double HighsSearch::getCutoffBound() const {
  return std::min(getUpperLimit(), upper_limit);
}

void HighsSearch::setRINSNeighbourhood(const std::vector<double>& basesol,
                                       const std::vector<double>& relaxsol) {
  for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
    if (!mipsolver.isColInteger(i)) continue;
    if (localdom.col_lower_[i] == localdom.col_upper_[i]) continue;

    double intval = std::floor(basesol[i] + 0.5);
    if (std::abs(relaxsol[i] - intval) < getFeasTol()) {
      if (localdom.col_lower_[i] < intval)
        localdom.changeBound(HighsBoundType::kLower, i,
                             std::min(intval, localdom.col_upper_[i]),
                             HighsDomain::Reason::unspecified());
      if (localdom.col_upper_[i] > intval)
        localdom.changeBound(HighsBoundType::kUpper, i,
                             std::max(intval, localdom.col_lower_[i]),
                             HighsDomain::Reason::unspecified());
    }
  }
}

void HighsSearch::setRENSNeighbourhood(const std::vector<double>& lpsol) {
  for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
    if (!mipsolver.isColInteger(i)) continue;
    if (localdom.col_lower_[i] == localdom.col_upper_[i]) continue;

    double downval = std::floor(lpsol[i] + getFeasTol());
    double upval = std::ceil(lpsol[i] - getFeasTol());

    if (localdom.col_lower_[i] < downval) {
      localdom.changeBound(HighsBoundType::kLower, i,
                           std::min(downval, localdom.col_upper_[i]),
                           HighsDomain::Reason::unspecified());
      if (localdom.infeasible()) return;
    }
    if (localdom.col_upper_[i] > upval) {
      localdom.changeBound(HighsBoundType::kUpper, i,
                           std::max(upval, localdom.col_lower_[i]),
                           HighsDomain::Reason::unspecified());
      if (localdom.infeasible()) return;
    }
  }
}

void HighsSearch::createNewNode() {
  nodestack.emplace_back();
  nodestack.back().domgchgStackPos = localdom.getDomainChangeStack().size();
}

void HighsSearch::cutoffNode() { nodestack.back().opensubtrees = 0; }

void HighsSearch::setMinReliable(HighsInt minreliable) {
  pseudocost.setMinReliable(minreliable);
}

void HighsSearch::branchDownwards(HighsInt col, double newub,
                                  double branchpoint) {
  NodeData& currnode = nodestack.back();

  assert(currnode.opensubtrees == 2);
  assert(mipsolver.isColIntegral(col));

  currnode.opensubtrees = 1;
  currnode.branching_point = branchpoint;
  currnode.branchingdecision.column = col;
  currnode.branchingdecision.boundval = newub;
  currnode.branchingdecision.boundtype = HighsBoundType::kUpper;

  HighsInt domchgPos = localdom.getDomainChangeStack().size();
  bool passStabilizerToChildNode =
      orbitsValidInChildNode(currnode.branchingdecision);
  localdom.changeBound(currnode.branchingdecision);
  nodestack.emplace_back(
      currnode.lower_bound, currnode.estimate, currnode.nodeStart,
      passStabilizerToChildNode ? currnode.stabilizerOrbits : nullptr);
  nodestack.back().domgchgStackPos = domchgPos;
}

void HighsSearch::branchUpwards(HighsInt col, double newlb,
                                double branchpoint) {
  NodeData& currnode = nodestack.back();

  assert(currnode.opensubtrees == 2);
  assert(mipsolver.isColIntegral(col));

  currnode.opensubtrees = 1;
  currnode.branching_point = branchpoint;
  currnode.branchingdecision.column = col;
  currnode.branchingdecision.boundval = newlb;
  currnode.branchingdecision.boundtype = HighsBoundType::kLower;

  HighsInt domchgPos = localdom.getDomainChangeStack().size();
  bool passStabilizerToChildNode =
      orbitsValidInChildNode(currnode.branchingdecision);
  localdom.changeBound(currnode.branchingdecision);
  nodestack.emplace_back(
      currnode.lower_bound, currnode.estimate, currnode.nodeStart,
      passStabilizerToChildNode ? currnode.stabilizerOrbits : nullptr);
  nodestack.back().domgchgStackPos = domchgPos;
}

void HighsSearch::addBoundExceedingConflict() {
  relaxation_->boundConflict(conflictContext());
}

void HighsSearch::addInfeasibleConflict() {
  // The aging re-solve inside the conflict (a node LP at the cutoff) runs
  // under the engine's tree route, as the node's other re-solves do.
  const bool route =
      lp && !inheuristic && !mipsolver.mipdata_->root_eval_active_;
  // ... and under the dive route on a heuristic search's LP copy.
  const bool dive = lp && inheuristic;
  if (route) lp->setBeersLpSepaContext(true);
  if (dive) lp->setBeersLpDiveContext(true);
  relaxation_->infeasibilityConflict(conflictContext());
  if (dive) lp->setBeersLpDiveContext(false);
  if (route) lp->setBeersLpSepaContext(false);
}

beers::ConflictContext HighsSearch::conflictContext() {
  return beers::ConflictContext{localdom,          mipworker.getGlobalDomain(),
                                getConflictPool(), pseudocost,
                                getCutPool(),      getUpperLimit()};
}

HighsInt HighsSearch::selectBranchingCandidate(int64_t maxSbIters,
                                               double& downNodeLb,
                                               double& upNodeLb) {
  const auto& fracints = *relaxation_->lastOutcome().fractional;
  assert(!fracints.empty());

  std::vector<double> upscore;
  std::vector<double> downscore;
  std::vector<uint8_t> upscorereliable;
  std::vector<uint8_t> downscorereliable;
  std::vector<double> upbound;
  std::vector<double> downbound;

  HighsInt numfrac = fracints.size();

  upscore.resize(numfrac, kHighsInf);
  downscore.resize(numfrac, kHighsInf);
  upbound.resize(numfrac, getCurrentLowerBound());
  downbound.resize(numfrac, getCurrentLowerBound());

  upscorereliable.resize(numfrac, 0);
  downscorereliable.resize(numfrac, 0);

  // initialize up and down scores of variables that have a
  // reliable pseudocost so that they do not get evaluated
  for (HighsInt k = 0; k != numfrac; ++k) {
    HighsInt col = fracints[k].first;
    double fracval = fracints[k].second;

    const double lower_residual =
        (fracval - localdom.col_lower_[col]) - getFeasTol();
    const bool lower_ok = lower_residual > 0;
    if (!lower_ok)
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kError,
                   "HighsSearch::selectBranchingCandidate Error fracval = %g "
                   "<= %g = %g + %g = "
                   "localdom.col_lower_[col] + getFeasTol(): "
                   "Residual %g\n",
                   fracval, localdom.col_lower_[col] + getFeasTol(),
                   localdom.col_lower_[col], getFeasTol(), lower_residual);

    const double upper_residual =
        (localdom.col_upper_[col] - fracval) - getFeasTol();
    const bool upper_ok = upper_residual > 0;
    if (!upper_ok)
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kError,
                   "HighsSearch::selectBranchingCandidate Error fracval = %g "
                   ">= %g = %g - %g = "
                   "localdom.col_upper_[col] - getFeasTol(): "
                   "Residual %g\n",
                   fracval, localdom.col_upper_[col] - getFeasTol(),
                   localdom.col_upper_[col], getFeasTol(), upper_residual);

    assert(lower_residual > -1e-12 && upper_residual > -1e-12);

    //    assert(fracval > localdom.col_lower_[col] +
    //    getFeasTol()); assert(fracval <
    //    localdom.col_upper_[col] - getFeasTol());

    if (pseudocost.isReliable(col)) {
      upscore[k] = pseudocost.getPseudocostUp(col, fracval);
      downscore[k] = pseudocost.getPseudocostDown(col, fracval);
      upscorereliable[k] = true;
      downscorereliable[k] = true;
    } else {
      int flags = branchingVarReliableAtNodeFlags(col);
      if (flags & kUpReliable) {
        upscore[k] = pseudocost.getPseudocostUp(col, fracval);
        upscorereliable[k] = true;
      }

      if (flags & kDownReliable) {
        downscore[k] = pseudocost.getPseudocostDown(col, fracval);
        downscorereliable[k] = true;
      }
    }
  }

  std::vector<HighsInt> evalqueue;
  evalqueue.resize(numfrac);
  std::iota(evalqueue.begin(), evalqueue.end(), 0);

  auto numNodesUp = [&](HighsInt k) {
    return getNodeQueue().numNodesUp(fracints[k].first);
  };

  auto numNodesDown = [&](HighsInt k) {
    return getNodeQueue().numNodesDown(fracints[k].first);
  };

  double minScore = getFeasTol();

  auto selectBestScore = [&](bool finalSelection) {
    HighsInt best = -1;
    double bestscore = -1.0;
    double bestnodes = -1.0;
    int64_t bestnumnodes = 0;

    double oldminscore = minScore;
    for (HighsInt k : evalqueue) {
      double score;

      if (upscore[k] <= oldminscore) upscorereliable[k] = true;
      if (downscore[k] <= oldminscore) downscorereliable[k] = true;

      double s = 1e-3 * std::min(upscorereliable[k] ? upscore[k] : 0,
                                 downscorereliable[k] ? downscore[k] : 0);
      minScore = std::max(s, minScore);

      if (upscore[k] <= oldminscore || downscore[k] <= oldminscore)
        score = pseudocost.getScore(fracints[k].first,
                                    std::min(upscore[k], oldminscore),
                                    std::min(downscore[k], oldminscore));
      else {
        score = upscore[k] == kHighsInf || downscore[k] == kHighsInf
                    ? finalSelection ? pseudocost.getScore(fracints[k].first,
                                                           fracints[k].second)
                                     : kHighsInf
                    : pseudocost.getScore(fracints[k].first, upscore[k],
                                          downscore[k]);
      }

      assert(score >= 0.0);
      int64_t upnodes = numNodesUp(k);
      int64_t downnodes = numNodesDown(k);
      double nodes = 0;
      int64_t numnodes = upnodes + downnodes;
      if (upnodes != 0 || downnodes != 0)
        nodes =
            (downnodes / (double)(numnodes)) * (upnodes / (double)(numnodes));
      if (score > bestscore || (score > bestscore - getFeasTol() &&
                                std::make_pair(nodes, numnodes) >
                                    std::make_pair(bestnodes, bestnumnodes))) {
        bestscore = score;
        best = k;
        bestnodes = nodes;
        bestnumnodes = numnodes;
      }
    }

    return best;
  };

  // The trials and the session's closing re-solve of a tree node (any MIP
  // level) may take the integer-tree route; the scope ends after the
  // session (declared first, destroyed last).
  struct TrialScope {
    HighsLpRelaxation* lp;
    explicit TrialScope(HighsLpRelaxation* l) : lp(l) {
      if (lp) lp->setBeersLpTrialContext(true);
    }
    ~TrialScope() {
      if (lp) lp->setBeersLpTrialContext(false);
    }
  } trial_scope(lp && !inheuristic && !mipsolver.mipdata_->root_eval_active_
                    ? lp
                    : nullptr);
  std::unique_ptr<beers::TrialSession> trials = relaxation_->openTrials();

  while (true) {
    // Without trial solves the node branches on pseudocosts alone.
    bool mustStop = !trials ||
                    getStrongBranchingLpIterations() >= maxSbIters ||
                    checkLimits();

    HighsInt candidate = selectBestScore(mustStop);

    if ((upscorereliable[candidate] && downscorereliable[candidate]) ||
        mustStop) {
      downNodeLb = downbound[candidate];
      upNodeLb = upbound[candidate];
      return candidate;
    }

    relaxation_->setCutoff(getUpperLimit());

    HighsInt col = fracints[candidate].first;
    double fracval = fracints[candidate].second;
    double upval = std::ceil(fracval);
    double downval = std::floor(fracval);

    auto analyzeSolution = [&](double objdelta,
                               const std::vector<double>& sol) {
      size_t numChangedCols = localdom.getChangedCols().size();
      HighsInt domchgStackSize = localdom.getDomainChangeStack().size();
      const auto& domchgstack = localdom.getDomainChangeStack();

      for (HighsInt k = 0; k != numfrac; ++k) {
        if (fracints[k].first == col) continue;
        double otherfracval = fracints[k].second;
        double otherdownval = std::floor(fracints[k].second);
        double otherupval = std::ceil(fracints[k].second);
        if (sol[fracints[k].first] <= otherdownval + getFeasTol()) {
          if (localdom.col_upper_[fracints[k].first] >
              otherdownval + getFeasTol()) {
            localdom.changeBound(HighsBoundType::kUpper, fracints[k].first,
                                 otherdownval);
            if (localdom.infeasible()) {
              localdom.conflictAnalysis(
                  getConflictPool(), mipworker.getGlobalDomain(), pseudocost);
              localdom.backtrack();
              localdom.clearChangedCols(numChangedCols);
              continue;
            }
            localdom.propagate();
            if (localdom.infeasible()) {
              localdom.conflictAnalysis(
                  getConflictPool(), mipworker.getGlobalDomain(), pseudocost);
              localdom.backtrack();
              localdom.clearChangedCols(numChangedCols);
              continue;
            }

            HighsInt newStackSize = localdom.getDomainChangeStack().size();

            bool solutionValid = true;
            for (HighsInt j = domchgStackSize + 1; j < newStackSize; ++j) {
              // Row-bound entries (complementarity propagation) store a ROW
              // index in .column; sol[] is indexed by column, so skip them.
              if (domchgstack[j].isRow) continue;
              if (domchgstack[j].boundtype == HighsBoundType::kLower) {
                if (domchgstack[j].boundval >
                    sol[domchgstack[j].column] + getFeasTol()) {
                  solutionValid = false;
                  break;
                }
              } else {
                if (domchgstack[j].boundval <
                    sol[domchgstack[j].column] - getFeasTol()) {
                  solutionValid = false;
                  break;
                }
              }
            }

            localdom.backtrack();
            localdom.clearChangedCols(numChangedCols);
            if (!solutionValid) continue;
          }

          if (objdelta <= getFeasTol()) {
            pseudocost.addObservation(fracints[k].first,
                                      otherdownval - otherfracval, objdelta);
            markBranchingVarDownReliableAtNode(fracints[k].first);
          }

          downscore[k] = std::min(downscore[k], objdelta);
        } else if (sol[fracints[k].first] >= otherupval - getFeasTol()) {
          if (localdom.col_lower_[fracints[k].first] <
              otherupval - getFeasTol()) {
            localdom.changeBound(HighsBoundType::kLower, fracints[k].first,
                                 otherupval);

            if (localdom.infeasible()) {
              localdom.conflictAnalysis(
                  getConflictPool(), mipworker.getGlobalDomain(), pseudocost);
              localdom.backtrack();
              localdom.clearChangedCols(numChangedCols);
              continue;
            }
            localdom.propagate();
            if (localdom.infeasible()) {
              localdom.conflictAnalysis(
                  getConflictPool(), mipworker.getGlobalDomain(), pseudocost);
              localdom.backtrack();
              localdom.clearChangedCols(numChangedCols);
              continue;
            }

            HighsInt newStackSize = localdom.getDomainChangeStack().size();

            bool solutionValid = true;
            for (HighsInt j = domchgStackSize + 1; j < newStackSize; ++j) {
              // Row-bound entries (complementarity propagation) store a ROW
              // index in .column; sol[] is indexed by column, so skip them.
              if (domchgstack[j].isRow) continue;
              if (domchgstack[j].boundtype == HighsBoundType::kLower) {
                if (domchgstack[j].boundval >
                    sol[domchgstack[j].column] + getFeasTol()) {
                  solutionValid = false;
                  break;
                }
              } else {
                if (domchgstack[j].boundval <
                    sol[domchgstack[j].column] - getFeasTol()) {
                  solutionValid = false;
                  break;
                }
              }
            }

            localdom.backtrack();
            localdom.clearChangedCols(numChangedCols);

            if (!solutionValid) continue;
          }

          if (objdelta <= getFeasTol()) {
            pseudocost.addObservation(fracints[k].first,
                                      otherupval - otherfracval, objdelta);
            markBranchingVarUpReliableAtNode(fracints[k].first);
          }

          upscore[k] = std::min(upscore[k], objdelta);
        }
      }
    };

    auto strongBranch = [&](bool upbranch) -> bool {
      int64_t inferences = -(int64_t)localdom.getDomainChangeStack().size() - 1;
      HighsBoundType boundtype =
          upbranch ? HighsBoundType::kLower : HighsBoundType::kUpper;
      double boundval = upbranch ? upval : downval;
      HighsDomainChange domchg{boundval, col, boundtype};

      bool orbitalFixing =
          nodestack.back().stabilizerOrbits && orbitsValidInChildNode(domchg);
      localdom.changeBound(domchg);
      localdom.propagate();

      if (!localdom.infeasible()) {
        if (orbitalFixing)
          nodestack.back().stabilizerOrbits->orbitalFixing(localdom);
        else
          getSymmetries().propagateOrbitopes(localdom);
      }

      inferences += localdom.getDomainChangeStack().size();
      if (localdom.infeasible()) {
        localdom.conflictAnalysis(getConflictPool(),
                                  mipworker.getGlobalDomain(), pseudocost);
        pseudocost.addCutoffObservation(col, upbranch);
        localdom.backtrack();
        localdom.clearChangedCols();

        if (upbranch) {
          branchDownwards(col, downval, fracval);
        } else {
          branchUpwards(col, upval, fracval);
        }
        nodestack[nodestack.size() - 2].opensubtrees = 0;
        nodestack[nodestack.size() - 2].skipDepthCount = 1;
        depthoffset -= 1;

        return true;
      }

      pseudocost.addInferenceObservation(col, inferences, upbranch);

      const beers::NodeSolveOutcome& trial = trials->solve(localdom);
      const beers::NodeSolveStatus status = trial.status;
      lpiterations += trial.iterations;
      sblpiterations += trial.iterations;

      if (beers::solved(status)) {
        double delta = upbranch ? upval - fracval : downval - fracval;
        bool integerfeasible;
        const std::vector<double>& sol = *trial.point;
        double solobj = checkSol(sol, integerfeasible);

        double objdelta =
            std::max(solobj - relaxation_->lastOutcome().objective, 0.0);
        if (objdelta <= getEpsilon()) objdelta = 0.0;

        if (upbranch) {
          upscore[candidate] = objdelta;
          upscorereliable[candidate] = true;
          markBranchingVarUpReliableAtNode(col);
        } else {
          downscore[candidate] = objdelta;
          downscorereliable[candidate] = true;
          markBranchingVarDownReliableAtNode(col);
        }
        pseudocost.addObservation(col, delta, objdelta);
        analyzeSolution(objdelta, sol);

        if (beers::primalFeasible(status) && integerfeasible) {
          double cutoffbnd = getCutoffBound();
          addIncumbent(sol, solobj,
                       inheuristic ? heuristic_source
                                   : kSolutionSourceBranching);

          if (getUpperLimit() < cutoffbnd)
            relaxation_->setCutoff(getUpperLimit());
        }

        // The child's bound is the trial's certified bound.  The point's
        // objective stands for it only where the trial says the point
        // attains it; otherwise the point feeds the scores alone.
        if (trial.bound_valid) {
          const double childbound =
              trial.point_attains_bound ? solobj : trial.bound;
          if (upbranch) {
            upbound[candidate] = childbound;
          } else {
            downbound[candidate] = childbound;
          }
          if (childbound > getOptimalityLimit()) {
            addBoundExceedingConflict();

            bool pruned = childbound > getCutoffBound();
            if (pruned) mipsolver.mipdata_->debugSolution.nodePruned(localdom);

            localdom.backtrack();
            syncRelaxation();

            if (upbranch) {
              branchDownwards(col, downval, fracval);
            } else {
              branchUpwards(col, upval, fracval);
            }
            nodestack[nodestack.size() - 2].opensubtrees = pruned ? 0 : 1;
            nodestack[nodestack.size() - 2].other_child_lb = childbound;
            nodestack[nodestack.size() - 2].skipDepthCount = 1;
            depthoffset -= 1;

            return true;
          }
        } else if (solobj > getCutoffBound()) {
          addBoundExceedingConflict();
          localdom.propagate();
          bool infeas = localdom.infeasible();
          if (infeas) {
            localdom.backtrack();
            syncRelaxation();

            if (upbranch) {
              branchDownwards(col, downval, fracval);
            } else {
              branchUpwards(col, upval, fracval);
            }
            nodestack[nodestack.size() - 2].opensubtrees = 0;
            nodestack[nodestack.size() - 2].skipDepthCount = 1;
            depthoffset -= 1;

            return true;
          }
        }
      } else if (status == beers::NodeSolveStatus::kInfeasible) {
        mipsolver.mipdata_->debugSolution.nodePruned(localdom);
        addInfeasibleConflict();
        pseudocost.addCutoffObservation(col, upbranch);
        localdom.backtrack();
        syncRelaxation();

        if (upbranch) {
          branchDownwards(col, downval, fracval);
        } else {
          branchUpwards(col, upval, fracval);
        }
        nodestack[nodestack.size() - 2].opensubtrees = 0;
        nodestack[nodestack.size() - 2].skipDepthCount = 1;
        depthoffset -= 1;

        return true;
      } else {
        // printf("todo2\n");
        // in case of an LP error we set the score of this variable to zero to
        // avoid choosing it as branching candidate if possible
        downscore[candidate] = 0.0;
        upscore[candidate] = 0.0;
        downscorereliable[candidate] = 1;
        upscorereliable[candidate] = 1;
        markBranchingVarUpReliableAtNode(col);
        markBranchingVarDownReliableAtNode(col);
      }

      localdom.backtrack();
      syncRelaxation();
      return false;
    };

    if (!downscorereliable[candidate] &&
        (upscorereliable[candidate] ||
         std::make_pair(downscore[candidate],
                        pseudocost.getAvgInferencesDown(col)) >=
             std::make_pair(upscore[candidate],
                            pseudocost.getAvgInferencesUp(col)))) {
      // evaluate down branch
      // if (!mipsolver.submip)
      //   printf("down eval col=%d fracval=%g\n", col, fracval);
      if (strongBranch(false)) return -1;
    } else {
      // if (!mipsolver.submip)
      //  printf("up eval col=%d fracval=%g\n", col, fracval);
      // evaluate up branch
      if (strongBranch(true)) return -1;
    }
  }
}

const HighsSearch::NodeData* HighsSearch::getParentNodeData() const {
  if (nodestack.size() <= 1) return nullptr;

  return &nodestack[nodestack.size() - 2];
}

void HighsSearch::currentNodeToQueue(HighsNodeQueue& nodequeue) {
  auto oldchangedcols = localdom.getChangedCols().size();
  bool prune = nodestack.back().lower_bound > getCutoffBound();
  if (!prune) {
    localdom.propagate();
    localdom.clearChangedCols(oldchangedcols);
    prune = localdom.infeasible();
    if (prune)
      localdom.conflictAnalysis(getConflictPool(), mipworker.getGlobalDomain(),
                                pseudocost);
  }
  if (!prune) {
    const LpStartTag start = queuedStart(
        beers::DefaultNodeRelaxation::startBasis(nodestack.back().nodeStart),
        nodestack.size() >= 2 ? &nodestack[nodestack.size() - 2] : nullptr);
    double tmpTreeWeight = queueLocalNode(
        nodequeue,
        std::max(nodestack.back().lower_bound,
                 localdom.getObjectiveLowerBound()),
        nodestack.back().estimate, getCurrentDepth(), start);
    if (countTreeWeight) treeweight += tmpTreeWeight;
  } else {
    mipsolver.mipdata_->debugSolution.nodePruned(localdom);
    if (countTreeWeight) treeweight += std::ldexp(1.0, 1 - getCurrentDepth());
  }
  nodestack.back().opensubtrees = 0;
}

double HighsSearch::queueLocalNode(HighsNodeQueue& nodequeue,
                                   double lower_bound, double estimate,
                                   HighsInt depth, const LpStartTag& start) {
  return nodequeue.emplaceLocalNode(localdom, queuePathCache_,
                                    queueFrozenBranchings_, lower_bound,
                                    estimate, depth, start);
}

double HighsSearch::openNodesToQueue(HighsNodeQueue& nodequeue,
                                     int64_t* abandoned) {
  if (abandoned) *abandoned = 0;
  if (nodestack.empty()) return kHighsInf;

  // get the start of the node highest up in the tree
  beers::NodeStartHandle start;
  for (NodeData& nodeData : nodestack) {
    if (nodeData.nodeStart) {
      start = std::move(nodeData.nodeStart);
      break;
    }
  }

  if (nodestack.back().opensubtrees == 0) backtrack(false);

  double abandoned_lb = kHighsInf;
  int64_t num_queued = 0;
  while (!nodestack.empty()) {
    // Checked before the node on top is queued, so it is among the dropped.
    if (abandoned && num_queued++ % 32 == 0 && checkLimits()) {
      abandoned_lb = abandonOpenNodes(*abandoned);
      break;
    }
    auto oldchangedcols = localdom.getChangedCols().size();
    bool prune = nodestack.back().lower_bound > getCutoffBound();
    if (!prune) {
      localdom.propagate();
      localdom.clearChangedCols(oldchangedcols);
      prune = localdom.infeasible();
      if (prune)
        localdom.conflictAnalysis(getConflictPool(),
                                  mipworker.getGlobalDomain(), pseudocost);
    }
    if (!prune) {
      // The node's basis is its parent's (the stack bottom's was taken
      // above: it is the start the loop below reinstalls).
      const LpStartTag tag = queuedStart(
          beers::DefaultNodeRelaxation::startBasis(
              nodestack.back().nodeStart ? nodestack.back().nodeStart : start),
          nodestack.size() >= 2 ? &nodestack[nodestack.size() - 2] : nullptr);
      double tmpTreeWeight = queueLocalNode(
          nodequeue,
          std::max(nodestack.back().lower_bound,
                   localdom.getObjectiveLowerBound()),
          nodestack.back().estimate, getCurrentDepth(), tag);
      if (countTreeWeight) treeweight += tmpTreeWeight;
    } else {
      mipsolver.mipdata_->debugSolution.nodePruned(localdom);
      if (countTreeWeight) treeweight += std::ldexp(1.0, 1 - getCurrentDepth());
    }
    nodestack.back().opensubtrees = 0;
    backtrack(false);
  }

  syncRelaxation();
  if (start) {
    relaxation_->setStart(start, true);
    relaxation_->restoreStart();
  }
  return abandoned_lb;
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

void HighsSearch::flushStatistics(HighsMipSolver& mipsolver) {
  mipsolver.mipdata_->num_nodes += nnodes;
  nnodes = 0;

  mipsolver.mipdata_->num_leaves += nleaves;
  nleaves = 0;

  mipsolver.mipdata_->pruned_treeweight += treeweight;
  treeweight = 0;

  mipsolver.mipdata_->total_lp_iterations += lpiterations;
  lpiterations = 0;

  mipsolver.mipdata_->heuristic_lp_iterations += heurlpiterations;
  heurlpiterations = 0;

  mipsolver.mipdata_->sb_lp_iterations += sblpiterations;
  sblpiterations = 0;
}

int64_t HighsSearch::getHeuristicLpIterations() const {
  return heurlpiterations + mipsolver.mipdata_->heuristic_lp_iterations;
}

int64_t HighsSearch::getTotalLpIterations() const {
  return lpiterations + mipsolver.mipdata_->total_lp_iterations;
}

int64_t HighsSearch::getLocalLpIterations() const { return lpiterations; }

int64_t& HighsSearch::getLocalNodes() { return nnodes; }

int64_t& HighsSearch::getLocalLeaves() { return nleaves; }

int64_t HighsSearch::getStrongBranchingLpIterations() const {
  return sblpiterations + mipsolver.mipdata_->sb_lp_iterations;
}

void HighsSearch::resetLocalDomain() {
  relaxation_->resetToGlobalDomain(getDomain());
  localdom = getDomain();
  queueFrozenBranchings_ = 0;
}

void HighsSearch::installNode(HighsNodeQueue::OpenNode&& node) {
  localdom.setDomainChangeStack(node.domchgstack, node.branchings);
  queueFrozenBranchings_ = localdom.getBranchingPositions().size();
  bool globalSymmetriesValid = true;
  if (mipsolver.mipdata_->globalOrbits) {
    // if global orbits have been computed we check whether they are still valid
    // in this node
    const auto& domchgstack = localdom.getDomainChangeStack();
    for (HighsInt i : localdom.getBranchingPositions()) {
      // Row-active branchings store a ROW index in .column; they have no
      // symmetry information and must not index columnPosition.
      if (domchgstack[i].isRow) continue;
      HighsInt col = domchgstack[i].column;
      if (getSymmetries().columnPosition[col] == -1) continue;

      if (!getDomain().isBinary(col) ||
          (domchgstack[i].boundtype == HighsBoundType::kLower &&
           domchgstack[i].boundval == 1.0)) {
        globalSymmetriesValid = false;
        break;
      }
    }
  }
  nodestack.emplace_back(
      node.lower_bound, node.estimate, beers::NodeStartHandle(),
      globalSymmetriesValid ? mipsolver.mipdata_->globalOrbits : nullptr);
  subrootsol.clear();
  depthoffset = node.depth - 1;
  // Offer the parent's state as the start of the node's first
  // solve (the Beers solver object takes it when the start the tree reinstalled
  // would leave a dual phase 1).  The node is taken up: its start tag goes
  // with this call (the queue slot `node` refers to outlives it), so a
  // state kept for the node is held by no copy once the solve takes it.
  const LpStartTag start = std::move(node.start);
  if (lp) lp->preferStart(start);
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

HighsSearch::NodeResult HighsSearch::evaluateNode() {
  assert(!nodestack.empty());
  NodeData& currnode = nodestack.back();
  const NodeData* parent = getParentNodeData();
  // The observations of the parent's branching (inferences, objective
  // gain, cutoff) were made by the evaluation that sent the node to a
  // recovery; the recovery's evaluation does not make them again.
  const bool observe_parent = parent != nullptr && !recoveryEvaluation_;

  const auto& domchgstack = localdom.getDomainChangeStack();

  rejectedLeafPairs_.clear();
  leafNeedsRecovery_ = false;
  // A re-evaluation requested by a rejected leaf (see below); consumed here
  // so that any further recursion solves at the ordinary tolerance.
  const bool tight_retry = tightLeafRetry_;
  tightLeafRetry_ = false;
  // One upper limit per node evaluation (issue #155): in the asynchronous
  // tree, read the limits other workers publish once, here, and use that
  // value until this call returns -- for the solve's cutoff, the prunes,
  // the reduced-cost step and the conflicts.  A limit another worker
  // publishes meanwhile is looser than the live one at worst, which only
  // prunes less; this worker's own incumbents still tighten at once (its
  // copy stays live in getUpperLimit).  A re-evaluation (the recursive
  // calls below) reads the limits again; the guard gives the caller's
  // copies back on return.  -j 1 and the barrier loop never read the
  // copies (getUpperLimit returns before).
  struct EvalLimitPin {
    HighsSearch& search;
    const bool pinned;
    const double upper, optimality;
    ~EvalLimitPin() {
      search.evalLimitsPinned_ = pinned;
      search.evalSharedUpperLimit_ = upper;
      search.evalSharedOptimalityLimit_ = optimality;
    }
  } eval_limit_pin{*this, evalLimitsPinned_, evalSharedUpperLimit_,
                   evalSharedOptimalityLimit_};
  if (mipsolver.mipdata_->parallelLockActive() &&
      mipsolver.mipdata_->async_limits_live_) {
    evalSharedOptimalityLimit_ =
        mipsolver.mipdata_->async_optimality_limit_.load(
            std::memory_order_relaxed);
    evalSharedUpperLimit_ = mipsolver.mipdata_->async_upper_limit_.load(
        std::memory_order_relaxed);
    evalLimitsPinned_ = true;
  }
  if (!inheuristic && currnode.lower_bound > getOptimalityLimit())
    return NodeResult::kSubOptimal;

  // BEERS_NODE_PROFILE: time the entry FBBT propagation vs the node LP resolve.
  static const bool node_profile = std::getenv("BEERS_NODE_PROFILE") != nullptr;
  // Whole-evaluateNode() wall (residual decomposition): covers the full call
  // from here (matching node_eval_count_ gating) through every return path.
  const bool _prof_eval = node_profile && !inheuristic;
  const double _eval_t0 = _prof_eval ? mipsolver.timer_.read() : 0.0;
  struct EvalTotalTimer {
    bool on;
    double t0;
    HighsTimer* tmr;
    double* acc;
    ~EvalTotalTimer() {
      if (on) *acc += tmr->read() - t0;
    }
  } _eval_total_timer{_prof_eval, _eval_t0, &mipsolver.timer_,
                      &mipsolver.mipdata_->node_eval_total_time_};
  if (node_profile && !inheuristic) {
    ++mipsolver.mipdata_->node_eval_count_;
    const size_t _nchg0 = domchgstack.size();
    const double _t0 = mipsolver.timer_.read();
    localdom.propagate();
    mipsolver.mipdata_->node_prop_time_ += mipsolver.timer_.read() - _t0;
    mipsolver.mipdata_->node_prop_boundchg_ +=
        (int64_t)(domchgstack.size() - _nchg0);
    if (localdom.infeasible()) ++mipsolver.mipdata_->node_prop_infeas_;
  } else {
    localdom.propagate();
  }

  const double _prelp_t0 = _prof_eval ? mipsolver.timer_.read() : 0.0;
  if (!inheuristic && !localdom.infeasible()) {
    if (getSymmetries().numPerms > 0 && !currnode.stabilizerOrbits &&
        (parent == nullptr || !parent->stabilizerOrbits ||
         !parent->stabilizerOrbits->orbitCols.empty())) {
      currnode.stabilizerOrbits = getSymmetries().computeStabilizerOrbits(
          localdom, stabilizerOrbitWorkspace);
    }

    if (currnode.stabilizerOrbits)
      currnode.stabilizerOrbits->orbitalFixing(localdom);
    else
      getSymmetries().propagateOrbitopes(localdom);
  }
  // bilevel_lambda_probing: a pin round re-evaluates the node.  That pass must not
  // observe the parent's branching inferences a second time, now including
  // the pins and what they propagated.  Read and cleared here so a pass that
  // never reaches its LP does not leak the flag into the next node.
  const bool lprobe = mipsolver.options_mip_->bilevel_lambda_probing &&
                      !inheuristic &&
                      !mipsolver.submip &&
                      mipsolver.mipdata_->numComplementarityPairs() > 0;
  const bool lprobe_reeval = lprobe && lambdaProbeWorker_.reeval_pending;
  lambdaProbeWorker_.reeval_pending = false;
  lambdaProbeWorker_.in_reeval = lprobe_reeval;
  if (observe_parent && !parent->branchingdecision.isRow && !lprobe_reeval &&
      !tight_retry) {
    int64_t inferences = domchgstack.size() - (currnode.domgchgStackPos + 1);

    pseudocost.addInferenceObservation(
        parent->branchingdecision.column, inferences,
        parent->branchingdecision.boundtype == HighsBoundType::kLower);
  }

  NodeResult result = NodeResult::kOpen;

  if (localdom.infeasible()) {
    result = NodeResult::kDomainInfeasible;
    localdom.clearChangedCols();
    if (observe_parent && !parent->branchingdecision.isRow &&
        parent->lp_objective != -kHighsInf &&
        parent->branching_point != parent->branchingdecision.boundval) {
      bool upbranch =
          parent->branchingdecision.boundtype == HighsBoundType::kLower;
      pseudocost.addCutoffObservation(parent->branchingdecision.column,
                                      upbranch);
    }

    localdom.conflictAnalysis(getConflictPool(), mipworker.getGlobalDomain(),
                              pseudocost);
  } else {
    if (_prof_eval) {
      mipsolver.mipdata_->node_prelp_other_time_ +=
          mipsolver.timer_.read() - _prelp_t0;
    }
    const double _flush_t0 = _prof_eval ? mipsolver.timer_.read() : 0.0;
    syncRelaxation();
    relaxation_->setCutoff(getUpperLimit());
    if (_prof_eval) {
      mipsolver.mipdata_->node_flush_time_ +=
          mipsolver.timer_.read() - _flush_t0;
    }

    if (!lprobe_reeval && lp) nodeEvalIters0_ = lp->getNumLpIterations();
    const double _lp_t0 =
        node_profile && !inheuristic ? mipsolver.timer_.read() : 0.0;
    const bool _lpp_stats = lprobe && lambdaProbeStatsOn();
    const auto _lpp_c0 = _lpp_stats ? std::chrono::steady_clock::now()
                                    : std::chrono::steady_clock::time_point();
    // Rejected-leaf retry: the node LP's primal feasibility tolerance is the
    // absolute mip_feasibility_tolerance in presolved (scaleMIP) units,
    // which can be far looser in original units (issue #36).  Re-solve once
    // at a 1000x tighter tolerance.
    const beers::NodeSolveRequest request{
        localdom, getUpperLimit(),
        tight_retry ? std::max(
                          1e-10,
                          1e-3 * mipsolver.options_mip_->mip_feasibility_tolerance)
                    : 0.0,
        !inheuristic && !mipsolver.submip &&
            !mipsolver.mipdata_->root_eval_active_};
    // A tree node of any MIP level (main or sub-MIP tree): the LP may take
    // the integer-tree route (HighsLpRelaxation::solveLpWith).
    const bool tree_node =
        lp && !inheuristic && !mipsolver.mipdata_->root_eval_active_;
    // A node of a heuristic search (a dive on the search's own LP copy,
    // also during the root evaluation): the LP may take the dive route.
    const bool dive_node = lp && inheuristic;
    if (tree_node) lp->setBeersLpMipTreeContext(true);
    if (dive_node) lp->setBeersLpDiveContext(true);
    const beers::NodeSolveOutcome& outcome = relaxation_->evaluate(request);
    if (dive_node) lp->setBeersLpDiveContext(false);
    if (tree_node) lp->setBeersLpMipTreeContext(false);
    // The relaxation has seen every bound on the changed lists; from here
    // on a non-empty list means "changed since the solve, evaluate again".
    localdom.clearChangedCols();
    localdom.clearChangedRows();
    const beers::NodeSolveStatus status = outcome.status;
    // bilevel_lambda_probing: the node solves' work is the probe gates'
    // yardstick; the first solve of each evaluation is kept apart from the
    // re-solves after a pin round.
    if (lprobe) {
      lambdaProbeWorker_.lp_ticks_all += outcome.work;
      if (_lpp_stats) {
        const LpSolveRoute r =
            lp ? lp->lastSolveRoute() : LpSolveRoute::kObject;
        lambdaProbeStatsLp(
            r == LpSolveRoute::kSpecialised            ? 1
            : r == LpSolveRoute::kUnanswered ? 2
                                                       : 0,
            !lprobe_reeval, outcome.work,
            std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                          _lpp_c0)
                .count());
      }
      if (!lprobe_reeval) {
        lambdaProbeWorker_.lp_ticks += outcome.work;
        ++lambdaProbeWorker_.lp_calls;
      }
    }
    if (node_profile && !inheuristic) {
      mipsolver.mipdata_->node_lp_time_ += mipsolver.timer_.read() - _lp_t0;
      mipsolver.mipdata_->node_lp_calls_ += 1;
      const int64_t _it = outcome.iterations;
      mipsolver.mipdata_->node_lp_iters_ += _it;
      int _b = _it <= 0 ? 0 : _it == 1 ? 1 : _it == 2 ? 2 : _it == 3 ? 3
               : _it <= 7 ? 4 : _it <= 15 ? 5 : _it <= 31 ? 6 : 7;
      mipsolver.mipdata_->node_lp_iter_hist_[_b] += 1;
    }
    lpiterations += outcome.iterations;

    currnode.lower_bound =
        std::max(localdom.getObjectiveLowerBound(), currnode.lower_bound);

    // bilevel_lambda_probing: probe the dual-side child of every open
    // dichotomy by propagation (beers/mip/HighsLambdaProbe.h); an infeasible
    // one pins the pair's primal side node-locally and the node is
    // re-evaluated.  A domain left infeasible by the pins is pruned as
    // bound-exceeding: the pins are cutoff-conditional like the bounds they
    // were derived from.
    // The probe reads the point's lambda only as a witness that saves
    // probes; without any lambda information it is not run.
    if (lprobe && beers::solved(status) &&
        outcome.duals != beers::DualMeaning::kAbsent &&
        !localdom.infeasible()) {
      const bool clean_before = localdom.getChangedCols().empty();
      const HighsInt npin = lambdaProbeNode(
          *mipsolver.mipdata_, lambdaProbeWorker_, localdom, *outcome.point,
          currnode.domgchgStackPos);
      // The probes' bound changes are undone, but their columns stay on the
      // changed list, which the redcost section below reads as "re-evaluate"
      // -- an endless loop.  Nothing is pending unless a pin was applied.
      if (npin == 0 && clean_before && !localdom.infeasible())
        localdom.clearChangedCols();
      if (localdom.infeasible()) {
        mipsolver.mipdata_->debugSolution.nodePruned(localdom);
        localdom.clearChangedCols();
        treeweight += std::ldexp(1.0, 1 - getCurrentDepth());
        currnode.opensubtrees = 0;
        return NodeResult::kBoundExceeding;
      }
      if (npin > 0) {
        lambdaProbeWorker_.reeval_pending = true;
        return evaluateNode();
      }
    }

    if (localdom.infeasible()) {
      result = NodeResult::kDomainInfeasible;
      localdom.clearChangedCols();
      if (observe_parent && !parent->branchingdecision.isRow &&
          parent->lp_objective != -kHighsInf &&
          parent->branching_point != parent->branchingdecision.boundval) {
        bool upbranch =
            parent->branchingdecision.boundtype == HighsBoundType::kLower;
        pseudocost.addCutoffObservation(parent->branchingdecision.column,
                                        upbranch);
      }

      localdom.conflictAnalysis(getConflictPool(), mipworker.getGlobalDomain(),
                                pseudocost);
    } else if (beers::solved(status)) {
      const double _sb_t0 = _prof_eval ? mipsolver.timer_.read() : 0.0;
      currnode.nodeStart = relaxation_->commitSolve();
      const double _sb_t1 = _prof_eval ? mipsolver.timer_.read() : 0.0;

      currnode.estimate = HighsLpRelaxation::bestEstimate(
          mipsolver, pseudocost, outcome.objective, *outcome.fractional);
      currnode.lp_objective = outcome.objective;
      if (_prof_eval) {
        mipsolver.mipdata_->node_commit_time_ += _sb_t1 - _sb_t0;
        mipsolver.mipdata_->node_estimate_time_ +=
            mipsolver.timer_.read() - _sb_t1;
      }

      // A tight retry re-evaluates the same node: its branching was already
      // observed by the first evaluation.
      if (!tight_retry && observe_parent &&
          parent->lp_objective != -kHighsInf &&
          !parent->branchingdecision.isRow &&
          parent->branching_point != parent->branchingdecision.boundval) {
        double delta =
            parent->branchingdecision.boundval - parent->branching_point;
        double objdelta =
            std::max(0.0, currnode.lp_objective - parent->lp_objective);

        pseudocost.addObservation(parent->branchingdecision.column, delta,
                                  objdelta);
      }

      if (beers::primalFeasible(status)) {
        if (outcome.fractional->empty()) {
          // For complementarity branching: verify all pairs (column and
          // row-based) before accepting the point as an incumbent.  Same test
          // as the branching candidate selection in branch() below.
          // A leaf claim needs a joint-feasible lambda (completeLeafLambda).
          double leafobj;
          const std::vector<double>* leaf = completeLeafLambda(outcome, leafobj);
          const bool compl_feasible =
              leaf != nullptr &&
              mipsolver.mipdata_->complementarityFeasible(*leaf);
          if (compl_feasible) {
            const auto& sol = *leaf;
            double cutoffbnd = getCutoffBound();
            bool rejected = false;
            addIncumbent(sol, leafobj,
                         inheuristic ? heuristic_source
                                     : kSolutionSourceEvaluateNode,
                         true, &rejected);
            if (getUpperLimit() < cutoffbnd)
              relaxation_->setCutoff(getUpperLimit());

            // A point rejected by the original-space check does not bound
            // this subtree: closing the node would discard it together with
            // every feasible point below it.  The presolved test passed only
            // because presolve scaling amplifies the tolerance (issue #36),
            // so keep the node open and let complementarityBranch branch on
            // the pairs the point violates in the original space; a branch
            // pins a member exactly, which no tolerance can undo.  With no
            // such pair (the violation is elsewhere) nothing can be branched
            // on, and the node is closed as before.
            // Pair models only: without pairs a rejected leaf is closed as in
            // stock HiGHS, with no retry and no extra work.
            if (mipsolver.mipdata_->numComplementarityPairs() == 0)
              rejected = false;
            if (tight_retry && !rejected)
              ++mipsolver.mipdata_->rejected_leaves_rescued_;
            if (rejected && !tight_retry) {
              // First rejection at this node: re-solve its LP once at a
              // tighter tolerance.  It either yields a point the
              // original-space check accepts, proves the node infeasible, or
              // is rejected again and branched on below.
              ++mipsolver.mipdata_->rejected_leaves_retried_;
              tightLeafRetry_ = true;
              return evaluateNode();
            }
            if (rejected) {
              mipsolver.mipdata_->originalSpaceViolatedPairs(sol,
                                                             rejectedLeafPairs_);
              // Decide branchability HERE, so that a leaf with nothing to
              // branch on is closed by this function's own prune (treeweight
              // credit, debug-solution check) as before, not by branch().
              filterBranchableRejectedPairs(sol);
            }
            // No closure without attainment: the leaf closes its node only
            // if no point of the relaxation is better than the one just
            // offered as incumbent.  Otherwise the subtree may still hold a
            // better one: with a valid bound that the point does not
            // attain, branch() recovers the node with the joint LP
            // (recoverWithJointRelaxation) instead of branching on its
            // integer columns.
            const bool closable =
                rejectedLeafPairs_.empty() && outcome.bound_valid &&
                outcome.point_attains_bound &&
                (leaf == outcome.point ||
                 leafobj <= outcome.objective +
                                getFeasTol() *
                                    std::max(1.0, std::fabs(outcome.objective)));
            if (rejected && closable)
              ++mipsolver.mipdata_->rejected_leaves_pruned_;
            if (closable) {
              addBoundExceedingConflict();
              result = NodeResult::kBoundExceeding;
            } else if (rejectedLeafPairs_.empty() && outcome.bound_valid) {
              leafNeedsRecovery_ = true;
            }
          }
          // If !compl_feasible: result stays kOpen so branch() handles it.
        }
      }

      if (result == NodeResult::kOpen) {
        if (outcome.bound_valid) {
          currnode.lower_bound =
              std::max(outcome.bound, currnode.lower_bound);

          if (currnode.lower_bound > getCutoffBound()) {
            result = NodeResult::kBoundExceeding;
            addBoundExceedingConflict();
          } else if (getUpperLimit() != kHighsInf) {
            // The prune above and the context below read one limit, and a
            // relaxation's bound never exceeds the node's lower bound: a
            // node whose bound is its objective cannot reach the reductions
            // past the limit (issue #155).  Only a bound weaker than the
            // objective lets one through (issue #128).
            assert(!(outcome.bound >= outcome.objective) ||
                   outcome.objective <= getUpperLimit());
            const double _rc_t0 = _prof_eval ? mipsolver.timer_.read() : 0.0;
            const size_t _rc_nchg0 = domchgstack.size();
            relaxation_->reduceDomainWithDuals(beers::DualReductionContext{
                localdom, getDomain(), getConflictPool(),
                mipworker.getPseudocost(), getUpperLimit(), inheuristic});
            localdom.propagate();
            if (_prof_eval) {
              mipsolver.mipdata_->node_redcost_time_ +=
                  mipsolver.timer_.read() - _rc_t0;
              mipsolver.mipdata_->node_redcost_boundchg_ +=
                  (int64_t)(domchgstack.size() - _rc_nchg0);
              if (localdom.infeasible())
                ++mipsolver.mipdata_->node_redcost_infeas_;
            }
            if (localdom.infeasible()) {
              result = NodeResult::kDomainInfeasible;
              localdom.clearChangedCols();
              if (observe_parent && !parent->branchingdecision.isRow &&
                  parent->lp_objective != -kHighsInf &&
                  parent->branching_point !=
                      parent->branchingdecision.boundval) {
                bool upbranch = parent->branchingdecision.boundtype ==
                                HighsBoundType::kLower;
                pseudocost.addCutoffObservation(
                    parent->branchingdecision.column, upbranch);
              }

              localdom.conflictAnalysis(
                  getConflictPool(), mipworker.getGlobalDomain(), pseudocost);
            } else if (!localdom.getChangedCols().empty()) {
              return evaluateNode();
            }
          } else {
            if (!inheuristic) {
              relaxation_->reduceDomainWithDuals(beers::DualReductionContext{
                  localdom, getDomain(), getConflictPool(),
                  mipworker.getPseudocost(), kHighsInf, inheuristic});
              localdom.propagate();
              if (localdom.infeasible()) {
                result = NodeResult::kDomainInfeasible;
                localdom.clearChangedCols();
                if (observe_parent && !parent->branchingdecision.isRow &&
                    parent->lp_objective != -kHighsInf &&
                    parent->branching_point !=
                        parent->branchingdecision.boundval) {
                  bool upbranch = parent->branchingdecision.boundtype ==
                                  HighsBoundType::kLower;
                  pseudocost.addCutoffObservation(
                      parent->branchingdecision.column, upbranch);
                }

                localdom.conflictAnalysis(
                    getConflictPool(), mipworker.getGlobalDomain(), pseudocost);
              } else if (!localdom.getChangedCols().empty()) {
                return evaluateNode();
              }
            }
          }
        } else if (outcome.objective > getCutoffBound()) {
          // the LP is not solved to dual feasibility due to scaling/numerics
          // therefore we compute a conflict constraint as if the LP was bound
          // exceeding and propagate the local domain again. The lp relaxation
          // class will take care to consider the dual multipliers with an
          // increased zero tolerance due to the dual infeasibility when
          // computing the proof conBoundExceedingstraint.
          addBoundExceedingConflict();
          localdom.propagate();
          if (localdom.infeasible()) {
            result = NodeResult::kBoundExceeding;
          }
        }
      }
    } else if (status == beers::NodeSolveStatus::kInfeasible) {
      if (outcome.cutoff_reached)
        result = NodeResult::kBoundExceeding;
      else
        result = NodeResult::kLpInfeasible;
      addInfeasibleConflict();
      if (observe_parent && !parent->branchingdecision.isRow &&
          parent->lp_objective != -kHighsInf &&
          parent->branching_point != parent->branchingdecision.boundval) {
        bool upbranch =
            parent->branchingdecision.boundtype == HighsBoundType::kLower;
        pseudocost.addCutoffObservation(parent->branchingdecision.column,
                                        upbranch);
      }
    }
  }

  if (result != NodeResult::kOpen) {
    mipsolver.mipdata_->debugSolution.nodePruned(localdom);
    treeweight += std::ldexp(1.0, 1 - getCurrentDepth());
    currnode.opensubtrees = 0;
  } else if (!inheuristic) {
    if (currnode.lower_bound > getOptimalityLimit()) {
      result = NodeResult::kSubOptimal;
      addBoundExceedingConflict();
    }
  }

  return result;
}

HighsSearch::NodeResult HighsSearch::branch() {
  assert(localdom.getChangedCols().empty());

  // Whole-branch() wall (residual decomposition): branching-candidate
  // selection (incl. any strong-branching LPs) + child-node open. Note it also
  // covers the rare all-integer-fixed fresh-LP re-eval path.
  static const bool _branch_prof = std::getenv("BEERS_NODE_PROFILE") != nullptr;
  const bool _prof_branch = _branch_prof && !inheuristic;
  const double _branch_t0 = _prof_branch ? mipsolver.timer_.read() : 0.0;
  struct BranchTimer {
    bool on;
    double t0;
    HighsTimer* tmr;
    double* acc;
    ~BranchTimer() {
      if (on) *acc += tmr->read() - t0;
    }
  } _branch_timer{_prof_branch, _branch_t0, &mipsolver.timer_,
                  &mipsolver.mipdata_->node_branch_time_};

  assert(nodestack.back().opensubtrees == 2);
  nodestack.back().branchingdecision.column = -1;
  inbranching = true;

  HighsInt minrel = pseudocost.getMinReliable();
  double childLb = getCurrentLowerBound();
  NodeResult result = NodeResult::kOpen;
  while (nodestack.back().opensubtrees == 2 &&
         beers::solved(relaxation_->lastOutcome().status) &&
         !relaxation_->lastOutcome().fractional->empty()) {
    int64_t sbmaxiters = 0;
    if (minrel > 0) {
      int64_t sbiters = getStrongBranchingLpIterations();
      sbmaxiters =
          100000 + ((getTotalLpIterations() - getHeuristicLpIterations() -
                     getStrongBranchingLpIterations()) >>
                    1);
      if (sbiters > sbmaxiters) {
        pseudocost.setMinReliable(0);
      } else if (sbiters > (sbmaxiters >> 1)) {
        double reductionratio = (sbiters - (sbmaxiters >> 1)) /
                                (double)(sbmaxiters - (sbmaxiters >> 1));

        HighsInt minrelreduced = int(minrel - reductionratio * (minrel - 1));
        pseudocost.setMinReliable(std::min(minrel, minrelreduced));
      }
    }

    double degeneracyFac = relaxation_->degeneracyFactor(localdom);
    pseudocost.setDegeneracyFactor(degeneracyFac);
    if (degeneracyFac >= 10.0) pseudocost.setMinReliable(0);
    // if (!mipsolver.submip)
    //  printf("selecting branching cand with minrel=%d\n",
    //         pseudocost.getMinReliable());
    double downNodeLb = getCurrentLowerBound();
    double upNodeLb = getCurrentLowerBound();
    HighsInt branchcand =
        selectBranchingCandidate(sbmaxiters, downNodeLb, upNodeLb);
    // if (!mipsolver.submip)
    //   printf("branching cand returned as %d\n", branchcand);
    NodeData& currnode = nodestack.back();
    childLb = currnode.lower_bound;
    if (branchcand != -1) {
      auto branching = (*relaxation_->lastOutcome().fractional)[branchcand];
      currnode.branchingdecision.column = branching.first;
      currnode.branching_point = branching.second;

      HighsInt col = branching.first;

      switch (childselrule) {
        case ChildSelectionRule::kUp:
          currnode.branchingdecision.boundtype = HighsBoundType::kLower;
          currnode.branchingdecision.boundval =
              std::ceil(currnode.branching_point);
          currnode.other_child_lb = downNodeLb;
          childLb = upNodeLb;
          break;
        case ChildSelectionRule::kDown:
          currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
          currnode.branchingdecision.boundval =
              std::floor(currnode.branching_point);
          currnode.other_child_lb = upNodeLb;
          childLb = downNodeLb;
          break;
        case ChildSelectionRule::kRootSol: {
          double downPrio = pseudocost.getAvgInferencesDown(col) + getEpsilon();
          double upPrio = pseudocost.getAvgInferencesUp(col) + getEpsilon();
          double downVal = std::floor(currnode.branching_point);
          double upVal = std::ceil(currnode.branching_point);
          if (!subrootsol.empty()) {
            double rootsol = subrootsol[col];
            if (rootsol < downVal)
              rootsol = downVal;
            else if (rootsol > upVal)
              rootsol = upVal;

            upPrio *= (1.0 + (currnode.branching_point - rootsol));
            downPrio *= (1.0 + (rootsol - currnode.branching_point));

          } else {
            if (currnode.lp_objective != -kHighsInf)
              subrootsol = *relaxation_->lastOutcome().point;
            if (!getRootLpSol().empty()) {
              double rootsol = getRootLpSol()[col];
              if (rootsol < downVal)
                rootsol = downVal;
              else if (rootsol > upVal)
                rootsol = upVal;

              upPrio *= (1.0 + (currnode.branching_point - rootsol));
              downPrio *= (1.0 + (rootsol - currnode.branching_point));
            }
          }
          if (upPrio + getEpsilon() >= downPrio) {
            currnode.branchingdecision.boundtype = HighsBoundType::kLower;
            currnode.branchingdecision.boundval = upVal;
            currnode.other_child_lb = downNodeLb;
            childLb = upNodeLb;
          } else {
            currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
            currnode.branchingdecision.boundval = downVal;
            currnode.other_child_lb = upNodeLb;
            childLb = downNodeLb;
          }
          break;
        }
        case ChildSelectionRule::kObj:
          if (mipsolver.colCost(col) >= 0) {
            currnode.branchingdecision.boundtype = HighsBoundType::kLower;
            currnode.branchingdecision.boundval =
                std::ceil(currnode.branching_point);
            currnode.other_child_lb = downNodeLb;
            childLb = upNodeLb;
          } else {
            currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
            currnode.branchingdecision.boundval =
                std::floor(currnode.branching_point);
            currnode.other_child_lb = upNodeLb;
            childLb = downNodeLb;
          }
          break;
        case ChildSelectionRule::kRandom:
          if (random.bit()) {
            currnode.branchingdecision.boundtype = HighsBoundType::kLower;
            currnode.branchingdecision.boundval =
                std::ceil(currnode.branching_point);
            currnode.other_child_lb = downNodeLb;
            childLb = upNodeLb;
          } else {
            currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
            currnode.branchingdecision.boundval =
                std::floor(currnode.branching_point);
            currnode.other_child_lb = upNodeLb;
            childLb = downNodeLb;
          }
          break;
        case ChildSelectionRule::kBestCost: {
          if (pseudocost.getPseudocostUp(col, currnode.branching_point,
                                         getFeasTol()) >
              pseudocost.getPseudocostDown(col, currnode.branching_point,
                                           getFeasTol())) {
            currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
            currnode.branchingdecision.boundval =
                std::floor(currnode.branching_point);
            currnode.other_child_lb = upNodeLb;
            childLb = downNodeLb;
          } else {
            currnode.branchingdecision.boundtype = HighsBoundType::kLower;
            currnode.branchingdecision.boundval =
                std::ceil(currnode.branching_point);
            currnode.other_child_lb = downNodeLb;
            childLb = upNodeLb;
          }
          break;
        }
        case ChildSelectionRule::kWorstCost:
          if (pseudocost.getPseudocostUp(col, currnode.branching_point) >=
              pseudocost.getPseudocostDown(col, currnode.branching_point)) {
            currnode.branchingdecision.boundtype = HighsBoundType::kLower;
            currnode.branchingdecision.boundval =
                std::ceil(currnode.branching_point);
            currnode.other_child_lb = downNodeLb;
            childLb = upNodeLb;
          } else {
            currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
            currnode.branchingdecision.boundval =
                std::floor(currnode.branching_point);
            currnode.other_child_lb = upNodeLb;
            childLb = downNodeLb;
          }
          break;
        case ChildSelectionRule::kDisjunction: {
          int64_t numnodesup;
          int64_t numnodesdown;
          numnodesup = getNodeQueue().numNodesUp(col);
          numnodesdown = getNodeQueue().numNodesDown(col);
          if (numnodesup > numnodesdown) {
            currnode.branchingdecision.boundtype = HighsBoundType::kLower;
            currnode.branchingdecision.boundval =
                std::ceil(currnode.branching_point);
            currnode.other_child_lb = downNodeLb;
            childLb = upNodeLb;
          } else if (numnodesdown > numnodesup) {
            currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
            currnode.branchingdecision.boundval =
                std::floor(currnode.branching_point);
            currnode.other_child_lb = upNodeLb;
            childLb = downNodeLb;
          } else {
            if (mipsolver.colCost(col) >= 0) {
              currnode.branchingdecision.boundtype = HighsBoundType::kLower;
              currnode.branchingdecision.boundval =
                  std::ceil(currnode.branching_point);
              currnode.other_child_lb = downNodeLb;
              childLb = upNodeLb;
            } else {
              currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
              currnode.branchingdecision.boundval =
                  std::floor(currnode.branching_point);
              currnode.other_child_lb = upNodeLb;
              childLb = downNodeLb;
            }
          }
          break;
        }
        case ChildSelectionRule::kHybridInferenceCost: {
          double upVal = std::ceil(currnode.branching_point);
          double downVal = std::floor(currnode.branching_point);
          double upScore = (1 + pseudocost.getAvgInferencesUp(col)) /
                           pseudocost.getPseudocostUp(
                               col, currnode.branching_point, getFeasTol());
          double downScore = (1 + pseudocost.getAvgInferencesDown(col)) /
                             pseudocost.getPseudocostDown(
                                 col, currnode.branching_point, getFeasTol());

          if (upScore >= downScore) {
            currnode.branchingdecision.boundtype = HighsBoundType::kLower;
            currnode.branchingdecision.boundval = upVal;
            currnode.other_child_lb = downNodeLb;
            childLb = upNodeLb;
          } else {
            currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
            currnode.branchingdecision.boundval = downVal;
            currnode.other_child_lb = upNodeLb;
            childLb = downNodeLb;
          }
        }
      }
      result = NodeResult::kBranched;
      break;
    }

    assert(!localdom.getChangedCols().empty());
    result = evaluateNode();
    if (result == NodeResult::kSubOptimal) break;
  }
  inbranching = false;
  NodeData& currnode = nodestack.back();
  pseudocost.setMinReliable(minrel);
  pseudocost.setDegeneracyFactor(1.0);

  assert(currnode.opensubtrees == 2 || currnode.opensubtrees == 0);

  if (currnode.opensubtrees != 2 || result == NodeResult::kSubOptimal)
    return result;

  // An accepted leaf whose point does not attain the node's bound: nothing
  // is left to branch on at the point, so the joint LP decides the node.
  if (currnode.branchingdecision.column == -1 && leafNeedsRecovery_)
    return recoverWithJointRelaxation();

  if (currnode.branchingdecision.column == -1) {
    double bestscore = -1.0;
    // solution branching failed, so choose any integer variable to branch
    // on in case we have a different solution status could happen due to a
    // fail in the LP solution process
    pseudocost.setDegeneracyFactor(1e6);
    const std::vector<double>* reducedCosts = relaxation_->reducedCosts();

    for (HighsInt i : getIntegralCols()) {
      if (localdom.col_upper_[i] - localdom.col_lower_[i] < 0.5) continue;

      double fracval;
      if (localdom.col_lower_[i] != -kHighsInf &&
          localdom.col_upper_[i] != kHighsInf)
        fracval = std::floor(0.5 * (localdom.col_lower_[i] +
                                    localdom.col_upper_[i] + 0.5)) +
                  0.5;
      else if (localdom.col_lower_[i] != -kHighsInf)
        fracval = localdom.col_lower_[i] + 0.5;
      else if (localdom.col_upper_[i] != kHighsInf)
        fracval = localdom.col_upper_[i] - 0.5;
      else
        fracval = 0.5;

      double score = pseudocost.getScore(i, fracval);
      assert(score >= 0.0);

      if (score > bestscore) {
        bestscore = score;
        bool branchUpwards;
        double cost =
            reducedCosts ? (*reducedCosts)[i] : mipsolver.colCost(i);
        if (std::fabs(cost) > getFeasTol() && getCutoffBound() < kHighsInf) {
          // branch in direction of worsening cost first in case the column has
          // cost and we do have an upper bound
          branchUpwards = cost > 0;
        } else if (pseudocost.getAvgInferencesUp(i) >
                   pseudocost.getAvgInferencesDown(i) + getFeasTol()) {
          // column does not have (reduced) cost above tolerance so branch in
          // direction of more inferences
          branchUpwards = true;
        } else if (pseudocost.getAvgInferencesUp(i) <
                   pseudocost.getAvgInferencesDown(i) - getFeasTol()) {
          branchUpwards = false;
        } else {
          // number of inferences give a tie, so we branch in the direction that
          // does have a less recent domain change to avoid branching the same
          // integer column into the same direction over and over
          HighsInt colLowerPos;
          HighsInt colUpperPos;
          localdom.getColLowerPos(i, localdom.getNumDomainChanges(),
                                  colLowerPos);
          localdom.getColUpperPos(i, localdom.getNumDomainChanges(),
                                  colUpperPos);
          branchUpwards = colLowerPos <= colUpperPos;
        }
        if (branchUpwards) {
          double upval = std::ceil(fracval);
          currnode.branching_point = upval;
          currnode.branchingdecision.boundtype = HighsBoundType::kLower;
          currnode.branchingdecision.column = i;
          currnode.branchingdecision.boundval = upval;
        } else {
          double downval = std::floor(fracval);
          currnode.branching_point = downval;
          currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
          currnode.branchingdecision.column = i;
          currnode.branchingdecision.boundval = downval;
        }
      }
    }

    pseudocost.setDegeneracyFactor(1);
  }

  // A node LP the engine left unanswered (bilevel_simplex_solver=beers-lp)
  // has no point to select a pair from: every branchable pair is offered
  // as a rejected-leaf pair, so the node is branched on one of them, which
  // loses no solution, instead of being closed.
  const bool engine_lp =
      ::beers::core::beers_lp_selected(*mipsolver.options_mip_);
  if (engine_lp && currnode.branchingdecision.column == -1 &&
      relaxation_->lastOutcome().status == beers::NodeSolveStatus::kNotSolved &&
      relaxation_->lastOutcome().point) {
    const HighsInt numpairs =
        mipsolver.mipdata_->numComplementarityPairs();
    rejectedLeafPairs_.resize(size_t(numpairs));
    std::iota(rejectedLeafPairs_.begin(), rejectedLeafPairs_.end(), 0);
    filterBranchableRejectedPairs(*relaxation_->lastOutcome().point);
  }

  // Complementarity branching: if no integer column was selected but
  // complementarity pairs are present, branch on the pair the configured
  // policy picks (beers/mip/HighsComplementarityBranching.h).
  if (currnode.branchingdecision.column == -1 &&
      complementarityBranch(currnode, childLb, result))
    return result;

  // A node of the tree search without an optimality verdict (its LP ended
  // unsolved, or solved without a certified optimum) and without a violated
  // pair at its iterate is not closed while a pair is open: it is branched
  // on an open pair, and both children keep the node's bound.  Each such
  // branching moves a bound of the pair to its reference value, or the dual
  // column's upper bound to 0, so a path branches on each pair a bounded
  // number of times and the tree stays finite.  An unfixed integer column
  // was taken above, so only a node with every pair and every integer
  // column fixed reaches the re-solves below.  A relaxation whose point
  // does not attain its bound or whose lambda is not joint feasible is
  // recovered with the joint LP first, and an optimal LP keeps its prune.
  if (currnode.branchingdecision.column == -1 && !inheuristic) {
    const beers::NodeSolveOutcome& outcome = relaxation_->lastOutcome();
    if (outcome.status != beers::NodeSolveStatus::kOptimal &&
        outcome.duals == beers::DualMeaning::kJointFeasible &&
        outcome.point_attains_bound)
      branchOnOpenPair(currnode, childLb);
  }

  if (currnode.branchingdecision.column == -1) {
    // Gated on inheuristic: only CLNS's effort clamp is meant to produce
    // this, but nothing STRUCTURALLY stops a kInterrupt reaching the tree's
    // own lpsolver -- root-LP racing installs a kCallbackSimplexInterrupt on
    // it (HighsLpRelaxation.cpp:2349) and a lane win leaves that status
    // behind.  Closing a node as infeasible on a stale interrupt would
    // discard a subtree, so the tree search must never take this path.
    if (inheuristic && relaxation_->lastOutcome().interrupted) {
      // The node LP was stopped on purpose by a heuristic search's effort
      // clamp (complementarityLns): its budget is spent, so close this node
      // cheaply instead of re-solving it from scratch below (fresh LP with
      // presolve, then primal simplex, then IPM -- 100 s on sing326_50_50).
      // Only an interrupt callback produces this status; the tree search
      // installs none.
      currnode.opensubtrees = 0;
      result = NodeResult::kLpInfeasible;
      return result;
    }
    // Recovery with a temporary default relaxation: a point whose lambda is
    // not joint feasible, or that does not attain the node's bound, does not
    // show that nothing is left to branch on in the node, so the node is
    // evaluated and branched with the joint LP instead of being closed.
    const beers::NodeSolveOutcome& outcome = relaxation_->lastOutcome();
    if (outcome.duals != beers::DualMeaning::kJointFeasible ||
        !outcome.point_attains_bound)
      return recoverWithJointRelaxation();
    if (outcome.status == beers::NodeSolveStatus::kOptimal) {
      // if the LP was solved to optimality and all columns are fixed, then this
      // particular assignment is not feasible or has a worse objective in the
      // original space, otherwise the node would not be open. Hence we prune
      // this particular assignment
      //
      // NOTE (backlog 2.4, FIXED upstream of here): the candidate loop now
      // flips the pin side when the standard primal-tight child is a no-op,
      // so a violated pair always yields a branchable disjunction and this
      // prune can no longer swallow one.  (The earlier attempt to repair it
      // HERE by returning kOpen was reverted -- it left opensubtrees == 2
      // with column == -1 and corrupted the backtrack; the loop-side fix
      // supplies a real disjunction instead.)
      currnode.opensubtrees = 0;
      result = NodeResult::kLpInfeasible;
      return result;
    }
    relaxation_->setIterationLimit(kHighsIInf);

    // create a fresh LP only with model rows since all integer columns are
    // fixed, the cutting planes are not required and the LP could not be solved
    // so we want to make it as easy as possible
    //
    // LP relaxation instantiation
    HighsLpRelaxation lpCopy(mipsolver);
    loadNodeLp(lpCopy);
    // temporarily use the fresh LP for the HighsSearch class
    std::unique_ptr<beers::NodeRelaxation> outerRelaxation =
        std::move(relaxation_);
    setLpRelaxation(&lpCopy);

    // reevaluate the node with LP presolve enabled
    lp->setPresolve(true);
    result = evaluateNode();

    if (result == NodeResult::kOpen) {
      // LP still not solved, reevaluate with primal simplex
      lp->clearSolverState();
      lp->setSimplexMethod(LpMethod::kPrimalSimplex);
      result = evaluateNode();
      lp->setSimplexMethod(LpMethod::kDualSimplex);
      if (result == NodeResult::kOpen) {
        // LP still not solved, reevaluate with IPM instead of simplex.
        // (run() picks the method of every solve itself -- simplex, or
        // IPM for a basis-less root when mip_lp_solver asks for it -- so
        // this request has never decided anything.)
        lp->clearSolverState();
        lp->setDefaultMethod(LpMethod::kBarrier);
        result = evaluateNode();

        if (result == NodeResult::kOpen) {
          // LP still not solved, with every pair and integer column fixed.
          // The node is closed without a proof, so in the tree search its
          // bound stays in the global lower bound (noteUnsolvedNode): the
          // tree cannot end Optimal or Infeasible above it.  A heuristic
          // search closes it without keeping the bound.
          if (!inheuristic) {
            highsLogUser(mipsolver.options_mip_->log_options,
                         HighsLogType::kWarning,
                         "Failed to solve node with all integer columns "
                         "fixed. Closing it with its bound %g kept.\n",
                         currnode.lower_bound);
            mipsolver.mipdata_->noteUnsolvedNode(currnode.lower_bound);
          } else {
            highsLogUser(mipsolver.options_mip_->log_options,
                         HighsLogType::kWarning,
                         "Failed to solve node with all integer columns "
                         "fixed. Declaring node infeasible.\n");
          }
          // give up and close the node
          currnode.opensubtrees = 0;
          result = NodeResult::kLpInfeasible;
        }
      }
    }

    // restore old lp relaxation.  Unlike the recovery, this path never
    // branches: the node is closed or put back in the node queue, and the
    // backtrack that follows hands the relaxation every bound the fresh LP
    // consumed from the changed lists.
    setRelaxation(std::move(outerRelaxation));

    return result;
  }

  // finally open a new node with the branching decision added
  // and remember that we have one open subtree left
  HighsInt domchgPos = localdom.getDomainChangeStack().size();

  bool passStabilizerToChildNode =
      orbitsValidInChildNode(currnode.branchingdecision);
  localdom.changeBound(currnode.branchingdecision);
  currnode.opensubtrees = 1;
  const LpBasis* node_basis =
      beers::DefaultNodeRelaxation::startBasis(currnode.nodeStart);
  if (!inheuristic && node_basis && lp) {
    releaseKept(currnode);
    currnode.kept = LpStartTag(*node_basis);
    lp->keepStart(currnode.kept);
  }
  nodestack.emplace_back(
      std::max(childLb, currnode.lower_bound), currnode.estimate,
      currnode.nodeStart,
      passStabilizerToChildNode ? currnode.stabilizerOrbits : nullptr);
  nodestack.back().domgchgStackPos = domchgPos;

  return NodeResult::kBranched;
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
  HighsLambdaCleanup& lc = mipdata.lambda_cleanup_;
  if (lc.built) {
    if (!completionWorker_)
      completionWorker_.reset(new HighsLambdaCleanupWorker());
    completedLeaf_ = *outcome.point;
    double residual;
    if (lc.repairAtFixedPrimal(mipdata, *outcome.point, *completionWorker_,
                               completedLeaf_, residual)) {
      ++mipdata.node_lambda_completions_;
      bool integerfeasible;
      objective = checkSol(completedLeaf_, integerfeasible);
      return &completedLeaf_;
    }
  }
  ++mipdata.node_lambda_completion_failures_;
  return nullptr;
}

HighsSearch::NodeResult HighsSearch::recoverWithJointRelaxation() {
  ++mipsolver.mipdata_->node_recoveries_;
  HighsLpRelaxation lpCopy(mipsolver);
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

bool HighsSearch::backtrack(bool recoverBasis) {
  if (nodestack.empty()) return false;
  assert(!nodestack.empty());
  assert(nodestack.back().opensubtrees == 0);
  while (true) {
    while (nodestack.back().opensubtrees == 0) {
      countTreeWeight = true;
      depthoffset += nodestack.back().skipDepthCount;
      if (nodestack.size() == 1) {
        if (recoverBasis && nodestack.back().nodeStart)
          relaxation_->setStart(nodestack.back().nodeStart, false);
        releaseKept(nodestack.back());
        nodestack.pop_back();
        localdom.backtrackToGlobal();
        syncRelaxation();
        if (recoverBasis) relaxation_->restoreStart();
        return false;
      }

      releaseKept(nodestack.back());
      nodestack.pop_back();
#ifndef NDEBUG
      HighsDomainChange branchchg =
#endif
          localdom.backtrack();

      if (nodestack.back().opensubtrees != 0) {
        countTreeWeight = nodestack.back().skipDepthCount == 0;
        // repropagate the node, as it may have become infeasible due to
        // conflicts
        HighsInt oldNumDomchgs = localdom.getNumDomainChanges();
        size_t oldNumChangedCols = localdom.getChangedCols().size();
        localdom.propagate();
        if (!localdom.infeasible() &&
            oldNumDomchgs != localdom.getNumDomainChanges()) {
          if (nodestack.back().stabilizerOrbits)
            nodestack.back().stabilizerOrbits->orbitalFixing(localdom);
          else
            getSymmetries().propagateOrbitopes(localdom);
        }
        if (localdom.infeasible()) {
          localdom.clearChangedCols(oldNumChangedCols);
          if (countTreeWeight)
            treeweight += std::ldexp(1.0, -getCurrentDepth());
          nodestack.back().opensubtrees = 0;
        }
      }

      assert(
          (branchchg.boundtype == HighsBoundType::kLower &&
           branchchg.boundval >= nodestack.back().branchingdecision.boundval) ||
          (branchchg.boundtype == HighsBoundType::kUpper &&
           branchchg.boundval <= nodestack.back().branchingdecision.boundval));
      assert(branchchg.boundtype ==
             nodestack.back().branchingdecision.boundtype);
      assert(branchchg.column == nodestack.back().branchingdecision.column);
    }

    NodeData& currnode = nodestack.back();

    assert(currnode.opensubtrees == 1);
    currnode.opensubtrees = 0;
    bool fallbackbranch =
        currnode.branchingdecision.boundval == currnode.branching_point;
    HighsInt domchgPos = localdom.getDomainChangeStack().size();
    // Complementarity branch: the second child fixes the sibling (dual)
    // column, never the integer flip below (openComplementaritySibling).
    const bool complFlip = openComplementaritySibling(currnode);
    if (complFlip) {
      // sibling child already set up
    } else if (currnode.branchingdecision.boundtype == HighsBoundType::kLower) {
      currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
      currnode.branchingdecision.boundval =
          std::floor(currnode.branchingdecision.boundval - 0.5);
    } else {
      currnode.branchingdecision.boundtype = HighsBoundType::kLower;
      currnode.branchingdecision.boundval =
          std::ceil(currnode.branchingdecision.boundval + 0.5);
    }
    // A genuine integer-complement flip on a continuous column corrupts a
    // complementarity disjunction (see backtrackUntilDepth); the correct
    // sibling flip above is exempt.
    if (beersBnbTrace() && !complFlip &&
        !mipsolver.isColIntegral(currnode.branchingdecision.column))
      fprintf(stderr, "[bnb] !!! int-flip cont col %d bt=%d bv=%g bp=%g in %s\n",
              (int)currnode.branchingdecision.column,
              (int)currnode.branchingdecision.boundtype,
              currnode.branchingdecision.boundval, currnode.branching_point,
              __FUNCTION__);

    if (fallbackbranch)
      currnode.branching_point = currnode.branchingdecision.boundval;

    size_t numChangedCols = localdom.getChangedCols().size();
    bool passStabilizerToChildNode =
        orbitsValidInChildNode(currnode.branchingdecision);
    localdom.changeBound(currnode.branchingdecision);
    double nodelb = std::max(currnode.lower_bound, currnode.other_child_lb);
    bool prune = nodelb > getCutoffBound() || localdom.infeasible();
    if (!prune) {
      localdom.propagate();
      prune = localdom.infeasible();
      if (prune)
        localdom.conflictAnalysis(getConflictPool(),
                                  mipworker.getGlobalDomain(), pseudocost);
    }
    if (!prune) {
      getSymmetries().propagateOrbitopes(localdom);
      prune = localdom.infeasible();
    }
    if (!prune && passStabilizerToChildNode && currnode.stabilizerOrbits) {
      currnode.stabilizerOrbits->orbitalFixing(localdom);
      prune = localdom.infeasible();
    }
    if (prune) {
      localdom.backtrack();
      localdom.clearChangedCols(numChangedCols);
      if (countTreeWeight) treeweight += std::ldexp(1.0, -getCurrentDepth());
      continue;
    }
    nodestack.emplace_back(
        nodelb, currnode.estimate, currnode.nodeStart,
        passStabilizerToChildNode ? currnode.stabilizerOrbits : nullptr);

    syncRelaxation();
    nodestack.back().domgchgStackPos = domchgPos;
    break;
  }

  if (recoverBasis && nodestack.back().nodeStart) {
    relaxation_->setStart(nodestack.back().nodeStart, false);
    relaxation_->restoreStart();
  }

  return true;
}

bool HighsSearch::backtrackPlunge(HighsNodeQueue& nodequeue) {
  const std::vector<HighsDomainChange>& domchgstack =
      localdom.getDomainChangeStack();

  if (nodestack.empty()) return false;
  assert(!nodestack.empty());
  assert(nodestack.back().opensubtrees == 0);

  while (true) {
    while (nodestack.back().opensubtrees == 0) {
      countTreeWeight = true;
      depthoffset += nodestack.back().skipDepthCount;

      if (nodestack.size() == 1) {
        if (nodestack.back().nodeStart)
          relaxation_->setStart(nodestack.back().nodeStart, false);
        releaseKept(nodestack.back());
        nodestack.pop_back();
        localdom.backtrackToGlobal();
        syncRelaxation();
        relaxation_->restoreStart();
        return false;
      }

      releaseKept(nodestack.back());
      nodestack.pop_back();
#ifndef NDEBUG
      HighsDomainChange branchchg =
#endif
          localdom.backtrack();

      if (nodestack.back().opensubtrees != 0) {
        countTreeWeight = nodestack.back().skipDepthCount == 0;
        // repropagate the node, as it may have become infeasible due to
        // conflicts
        HighsInt oldNumDomchgs = localdom.getNumDomainChanges();
        HighsInt oldNumChangedCols = localdom.getChangedCols().size();
        localdom.propagate();
        if (!localdom.infeasible() &&
            oldNumDomchgs != localdom.getNumDomainChanges()) {
          if (nodestack.back().stabilizerOrbits)
            nodestack.back().stabilizerOrbits->orbitalFixing(localdom);
          else
            getSymmetries().propagateOrbitopes(localdom);
        }
        if (localdom.infeasible()) {
          localdom.clearChangedCols(oldNumChangedCols);
          if (countTreeWeight)
            treeweight += std::ldexp(1.0, -getCurrentDepth());
          nodestack.back().opensubtrees = 0;
        }
      }

      assert(
          (branchchg.boundtype == HighsBoundType::kLower &&
           branchchg.boundval >= nodestack.back().branchingdecision.boundval) ||
          (branchchg.boundtype == HighsBoundType::kUpper &&
           branchchg.boundval <= nodestack.back().branchingdecision.boundval));
      assert(branchchg.boundtype ==
             nodestack.back().branchingdecision.boundtype);
      assert(branchchg.column == nodestack.back().branchingdecision.column);
    }

    NodeData& currnode = nodestack.back();

    assert(currnode.opensubtrees == 1);
    currnode.opensubtrees = 0;
    bool fallbackbranch =
        currnode.branchingdecision.boundval == currnode.branching_point;
    double nodeScore;
    // Complementarity branch: the second child fixes the sibling (dual)
    // column, never the integer flip below (openComplementaritySibling).
    const bool complFlip = openComplementaritySibling(currnode);
    if (complFlip) {
      nodeScore = 0.0;
    } else if (currnode.branchingdecision.boundtype == HighsBoundType::kLower) {
      currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
      currnode.branchingdecision.boundval =
          std::floor(currnode.branchingdecision.boundval - 0.5);
      nodeScore = pseudocost.getScoreDown(
          currnode.branchingdecision.column,
          fallbackbranch ? 0.5 : currnode.branching_point);
    } else {
      currnode.branchingdecision.boundtype = HighsBoundType::kLower;
      currnode.branchingdecision.boundval =
          std::ceil(currnode.branchingdecision.boundval + 0.5);
      nodeScore = pseudocost.getScoreUp(
          currnode.branchingdecision.column,
          fallbackbranch ? 0.5 : currnode.branching_point);
    }
    // The correct sibling flip above is exempt; see backtrack().
    if (beersBnbTrace() && !complFlip &&
        !mipsolver.isColIntegral(currnode.branchingdecision.column))
      fprintf(stderr, "[bnb] !!! int-flip cont col %d bt=%d bv=%g bp=%g in %s\n",
              (int)currnode.branchingdecision.column,
              (int)currnode.branchingdecision.boundtype,
              currnode.branchingdecision.boundval, currnode.branching_point,
              __FUNCTION__);

    if (fallbackbranch)
      currnode.branching_point = currnode.branchingdecision.boundval;

    HighsInt domchgPos = domchgstack.size();
    size_t numChangedCols = localdom.getChangedCols().size();
    bool passStabilizerToChildNode =
        orbitsValidInChildNode(currnode.branchingdecision);
    localdom.changeBound(currnode.branchingdecision);
    double nodelb = std::max(currnode.lower_bound, currnode.other_child_lb);
    bool prune = nodelb > getCutoffBound() || localdom.infeasible();
    if (!prune) {
      localdom.propagate();
      prune = localdom.infeasible();
      if (prune)
        localdom.conflictAnalysis(getConflictPool(),
                                  mipworker.getGlobalDomain(), pseudocost);
    }
    if (!prune) {
      getSymmetries().propagateOrbitopes(localdom);
      prune = localdom.infeasible();
    }
    if (!prune && passStabilizerToChildNode && currnode.stabilizerOrbits) {
      currnode.stabilizerOrbits->orbitalFixing(localdom);
      prune = localdom.infeasible();
    }
    if (prune) {
      localdom.backtrack();
      localdom.clearChangedCols(numChangedCols);
      if (countTreeWeight) treeweight += std::ldexp(1.0, -getCurrentDepth());
      continue;
    }

    nodelb = std::max(nodelb, localdom.getObjectiveLowerBound());
    bool nodeToQueue = nodelb > getOptimalityLimit();
    // we check if switching to the other branch of an ancestor yields a higher
    // additive branch score than staying in this node and if so we postpone the
    // node and put it to the queue to backtrack further.
    if (!nodeToQueue) {
      for (HighsInt i = nodestack.size() - 2; i >= 0; --i) {
        if (nodestack[i].opensubtrees == 0) continue;
        // Row-active branching stores a ROW index in .column (see
        // HighsDomainChange::column); pseudocost's getScoreDown/Up are
        // keyed by COLUMN, so this ancestor can't be scored -- skip it
        // and keep looking further up the stack, matching the isRow
        // guards elsewhere in this file.
        if (nodestack[i].branchingdecision.isRow) continue;

        bool fallbackbranch = nodestack[i].branchingdecision.boundval ==
                              nodestack[i].branching_point;
        double branchpoint =
            fallbackbranch ? 0.5 : nodestack[i].branching_point;
        double ancestorScoreActive;
        double ancestorScoreInactive;
        if (nodestack[i].branchingdecision.boundtype ==
            HighsBoundType::kLower) {
          ancestorScoreInactive = pseudocost.getScoreDown(
              nodestack[i].branchingdecision.column, branchpoint);
          ancestorScoreActive = pseudocost.getScoreUp(
              nodestack[i].branchingdecision.column, branchpoint);
        } else {
          ancestorScoreActive = pseudocost.getScoreDown(
              nodestack[i].branchingdecision.column, branchpoint);
          ancestorScoreInactive = pseudocost.getScoreUp(
              nodestack[i].branchingdecision.column, branchpoint);
        }

        // if (!mipsolver.submip)
        //   printf("nodeScore: %g, ancestorScore: %g\n", nodeScore,
        //   ancestorScore);
        nodeToQueue = ancestorScoreInactive - ancestorScoreActive >
                      nodeScore + getFeasTol();
        break;
      }
    }

    if (nodeToQueue) {
      // if (!mipsolver.submip) printf("node goes to queue\n");
      const LpStartTag start = queuedStart(
          beers::DefaultNodeRelaxation::startBasis(currnode.nodeStart),
          &currnode);
      double tmpTreeWeight =
          queueLocalNode(nodequeue, nodelb, nodestack.back().estimate,
                         getCurrentDepth() + 1, start);
      if (countTreeWeight) treeweight += tmpTreeWeight;
      localdom.backtrack();
      localdom.clearChangedCols(numChangedCols);
      continue;
    }
    nodestack.emplace_back(
        nodelb, currnode.estimate, currnode.nodeStart,
        passStabilizerToChildNode ? currnode.stabilizerOrbits : nullptr);

    syncRelaxation();
    nodestack.back().domgchgStackPos = domchgPos;
    break;
  }

  if (nodestack.back().nodeStart) {
    relaxation_->setStart(nodestack.back().nodeStart, false);
    relaxation_->restoreStart();
  }

  return true;
}

bool HighsSearch::backtrackUntilDepth(HighsInt targetDepth) {
  if (nodestack.empty()) return false;
  assert(!nodestack.empty());
  if (getCurrentDepth() >= targetDepth) nodestack.back().opensubtrees = 0;

  while (nodestack.back().opensubtrees == 0) {
    depthoffset += nodestack.back().skipDepthCount;
    releaseKept(nodestack.back());
    nodestack.pop_back();

#ifndef NDEBUG
    HighsDomainChange branchchg =
#endif
        localdom.backtrack();
    if (nodestack.empty()) {
      syncRelaxation();
      return false;
    }
    assert(
        (branchchg.boundtype == HighsBoundType::kLower &&
         branchchg.boundval >= nodestack.back().branchingdecision.boundval) ||
        (branchchg.boundtype == HighsBoundType::kUpper &&
         branchchg.boundval <= nodestack.back().branchingdecision.boundval));
    assert(branchchg.boundtype == nodestack.back().branchingdecision.boundtype);
    assert(branchchg.column == nodestack.back().branchingdecision.column);

    if (getCurrentDepth() >= targetDepth) nodestack.back().opensubtrees = 0;
  }

  NodeData& currnode = nodestack.back();
  assert(currnode.opensubtrees == 1);
  currnode.opensubtrees = 0;
  bool fallbackbranch =
      currnode.branchingdecision.boundval == currnode.branching_point;
  // Complementarity branch: the second child fixes the sibling (dual)
  // column, never the integer flip below (openComplementaritySibling).
  const bool complFlip = openComplementaritySibling(currnode);
  if (complFlip) {
    // sibling child already set up
  } else if (currnode.branchingdecision.boundtype == HighsBoundType::kLower) {
    currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
    currnode.branchingdecision.boundval =
        std::floor(currnode.branchingdecision.boundval - 0.5);
  } else {
    currnode.branchingdecision.boundtype = HighsBoundType::kLower;
    currnode.branchingdecision.boundval =
        std::ceil(currnode.branchingdecision.boundval + 0.5);
  }
  // The correct sibling flip above is exempt; see backtrack().
  if (beersBnbTrace() && !complFlip &&
      !mipsolver.isColIntegral(currnode.branchingdecision.column))
    fprintf(stderr, "[bnb] !!! int-flip cont col %d bt=%d bv=%g bp=%g in %s\n",
            (int)currnode.branchingdecision.column,
            (int)currnode.branchingdecision.boundtype,
            currnode.branchingdecision.boundval, currnode.branching_point,
            __FUNCTION__);

  if (fallbackbranch)
    currnode.branching_point = currnode.branchingdecision.boundval;

  HighsInt domchgPos = localdom.getDomainChangeStack().size();
  bool passStabilizerToChildNode =
      orbitsValidInChildNode(currnode.branchingdecision);
  localdom.changeBound(currnode.branchingdecision);
  nodestack.emplace_back(
      currnode.lower_bound, currnode.estimate, currnode.nodeStart,
      passStabilizerToChildNode ? currnode.stabilizerOrbits : nullptr);

  syncRelaxation();
  nodestack.back().domgchgStackPos = domchgPos;
  if (nodestack.back().nodeStart)
    relaxation_->setStart(nodestack.back().nodeStart, true);
  relaxation_->restoreStart();

  return true;
}

HighsSearch::NodeResult HighsSearch::dive(int64_t nodeLim) {
  reliableatnode.clear();

  do {
    ++nnodes;
    NodeResult result = evaluateNode();
    // The terminal footer / tree chart would otherwise wait for the dive to
    // end (printDisplayLine runs between dives): one dive on
    // rndgraph-80_3-3-3_002 took 15 s.  Serial search only -- under the
    // parallel tree only the main thread may read the global state.
    if (!mipsolver.submip && !mipsolver.mipdata_->parallelLockActive())
      mipsolver.mipdata_->publishTreeSnapshot(kSolutionSourceNone, nnodes);

    if (checkLimits(nnodes)) return result;

    if (result != NodeResult::kOpen) return result;

    // Possibly publish this node's LP point to the user-solution callback
    // (external heuristic re-seeding, BEERS_USERSOL_NODE_FREQ cadence)
    if (!mipsolver.submip) {
      mipsolver.mipdata_->possiblyQueryExternalSolutionAtNode(
          getCurrentDepth(),
          inheuristic ? nullptr : relaxation_->lastOutcome().point,
          lp ? &lp->colValues() : nullptr);
    }

    result = branch();
    if (result != NodeResult::kBranched) return result;
    if (nnodes >= nodeLim) return result;
  } while (true);
}

void HighsSearch::solveDepthFirst(int64_t maxbacktracks) {
  do {
    if (maxbacktracks == 0) break;

    NodeResult result = dive();
    // if a limit was reached the result might be open
    if (result == NodeResult::kOpen) break;

    --maxbacktracks;

  } while (backtrack());
}

double HighsSearch::getFeasTol() const { return mipsolver.mipdata_->feastol; }

double HighsSearch::getUpperLimit() const {
  if (!mipsolver.mipdata_->parallelLockActive()) {
    return mipsolver.mipdata_->upper_limit;
  } else {
    // The worker's own copy, tightened by whatever another worker has
    // published since the last pause -- asynchronous tree search only; the
    // barrier loop prunes against its own copy (async_limits_live_).
    if (!mipsolver.mipdata_->async_limits_live_) return mipworker.upper_limit;
    // Inside evaluateNode: the shared limit as read at its start (see
    // evalLimitsPinned_); the worker's own copy stays live.
    return std::min(mipworker.upper_limit,
                    evalLimitsPinned_
                        ? evalSharedUpperLimit_
                        : mipsolver.mipdata_->async_upper_limit_.load(
                              std::memory_order_relaxed));
  }
}

double HighsSearch::getEpsilon() const { return mipsolver.mipdata_->epsilon; }

double HighsSearch::getOptimalityLimit() const {
  if (!mipsolver.mipdata_->parallelLockActive()) {
    return mipsolver.mipdata_->optimality_limit;
  } else {
    if (!mipsolver.mipdata_->async_limits_live_)
      return mipworker.optimality_limit;
    return std::min(mipworker.optimality_limit,
                    evalLimitsPinned_
                        ? evalSharedOptimalityLimit_
                        : mipsolver.mipdata_->async_optimality_limit_.load(
                              std::memory_order_relaxed));
  }
}

const std::vector<double>& HighsSearch::getRootLpSol() const {
  return mipsolver.mipdata_->rootlpsol;
}

const std::vector<HighsInt>& HighsSearch::getIntegralCols() const {
  return mipsolver.mipdata_->integral_cols;
}

HighsDomain& HighsSearch::getDomain() const {
  return mipworker.getGlobalDomain();
}

HighsConflictPool& HighsSearch::getConflictPool() const {
  return mipworker.getConflictPool();
}

HighsCutPool& HighsSearch::getCutPool() const { return mipworker.getCutPool(); }

const HighsNodeQueue& HighsSearch::getNodeQueue() const {
  return mipsolver.mipdata_->nodequeue;
}

bool HighsSearch::checkLimits(int64_t nodeOffset) const {
  if (mipsolver.mipdata_->parallelLockActive()) {
    return checkLocalLimits();
  };
  return mipsolver.mipdata_->checkLimits(nodeOffset);
}

bool HighsSearch::checkLocalLimits() const {
  if (mipsolver.mipdata_->terminatorActive())
    if (mipsolver.mipdata_->terminatorTerminated()) return true;

  if (!mipsolver.submip && mipsolver.mipdata_->asyncTreeMemoryReached())
    return true;

  if (!mipsolver.submip && mipworker.upper_bound < kHighsInf &&
      mipsolver.options_mip_->objective_target > -kHighsInf) {
    const double internal_target =
        static_cast<HighsInt>(mipsolver.orig_model_->sense_) *
            mipsolver.options_mip_->objective_target -
        mipsolver.model_->offset_;
    if (mipworker.upper_bound < internal_target) {
      return true;
    }
  }

  if (mipsolver.options_mip_->mip_max_nodes != kHighsIInf &&
      mipsolver.mipdata_->num_nodes + nnodes >=
          mipsolver.options_mip_->mip_max_nodes) {
    return true;
  }

  if (mipsolver.options_mip_->mip_max_leaves != kHighsIInf &&
      mipsolver.mipdata_->num_leaves + nleaves >=
          mipsolver.options_mip_->mip_max_leaves) {
    return true;
  }

  if (mipsolver.options_mip_->time_limit < kHighsInf &&
      mipsolver.timer_.read() >= mipsolver.options_mip_->time_limit) {
    return true;
  }

  return false;
}

HighsSymmetries& HighsSearch::getSymmetries() const {
  return mipsolver.mipdata_->symmetries;
}

bool HighsSearch::addIncumbent(const std::vector<double>& sol, double solobj,
                               const int solution_source,
                               const bool print_display_line, bool* rejected) {
  if (mipsolver.mipdata_->parallelLockActive()) {
    return mipworker.addIncumbent(sol, solobj, solution_source, rejected);
  } else {
    return mipsolver.mipdata_->addIncumbent(sol, solobj, solution_source,
                                            print_display_line, false,
                                            rejected);
  }
}
