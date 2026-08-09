/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsSearch.h"

#include <numeric>

#include "lp_data/HConst.h"
#include "mip/HighsCutGeneration.h"
#include "mip/HighsDomainChange.h"
#include "mip/HighsMipSolverData.h"

static bool hbsBnbTrace() {
  static const bool on = std::getenv("HBS_BNB_TRACE") != nullptr;
  return on;
}

// Genuine 3-way complementarity branching on a lower-level variable's PAIR OF
// PAIRS.  0 = off (default; the search is then byte-identical to base).
//   1 = fire whenever the winning pair's partner is registered and BOTH sides
//       of the partner disjunction still strictly tighten the local domain
//       ("both pairs live" in the unresolved sense).
//   2 = additionally require the partner pair to be violated at the node LP
//       point (the strict "both pairs violated" reading).
static int hbs3WayBranch() {
  static const int mode = [] {
    const char* p = std::getenv("HBS_3WAY_BRANCH");
    return p ? std::atoi(p) : 0;
  }();
  return mode;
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
  inbranching = false;
  countTreeWeight = true;
  childselrule = mipsolver.submip ? ChildSelectionRule::kHybridInferenceCost
                                  : ChildSelectionRule::kRootSol;
  // the infeasibility flag is overwritten and lost when setDomainChangeStack is
  // called. therefore, assert that localdom is not infeasible here.
  assert(!this->localdom.infeasible());
  this->localdom.setDomainChangeStack(std::vector<HighsDomainChange>());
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
  nodestack.back().localCutStart = lp ? lp->numLocalCutRows() : 0;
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
      currnode.lower_bound, currnode.estimate, currnode.nodeBasis,
      passStabilizerToChildNode ? currnode.stabilizerOrbits : nullptr);
  nodestack.back().domgchgStackPos = domchgPos;
  nodestack.back().localCutStart = lp ? lp->numLocalCutRows() : 0;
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
      currnode.lower_bound, currnode.estimate, currnode.nodeBasis,
      passStabilizerToChildNode ? currnode.stabilizerOrbits : nullptr);
  nodestack.back().domgchgStackPos = domchgPos;
  nodestack.back().localCutStart = lp ? lp->numLocalCutRows() : 0;
}

void HighsSearch::addBoundExceedingConflict() {
  if (getUpperLimit() != kHighsInf) {
    double rhs;
    if (lp->computeDualProof(getDomain(), getUpperLimit(), inds, vals, rhs)) {
      if (getDomain().infeasible()) return;
      localdom.conflictAnalysis(inds.data(), vals.data(), inds.size(), rhs,
                                getConflictPool(), mipworker.getGlobalDomain(),
                                pseudocost);

      HighsCutGeneration cutGen(*lp, getCutPool());
      mipsolver.mipdata_->debugSolution.checkCut(inds.data(), vals.data(),
                                                 inds.size(), rhs);
      cutGen.generateConflict(localdom, mipworker.getGlobalDomain(), inds, vals,
                              rhs);
    }
  }
}

void HighsSearch::addInfeasibleConflict() {
  double rhs;
  if (lp->getLpSolver().getModelStatus() == HighsModelStatus::kObjectiveBound)
    lp->performAging();

  if (lp->computeDualInfProof(getDomain(), inds, vals, rhs)) {
    if (getDomain().infeasible()) return;
    // double minactlocal = 0.0;
    // double minactglobal = 0.0;
    // for (HighsInt i = 0; i < int(inds.size()); ++i) {
    //  if (vals[i] > 0.0) {
    //    minactlocal += localdom.col_lower_[inds[i]] * vals[i];
    //    minactglobal += globaldom.col_lower_[inds[i]] * vals[i];
    //  } else {
    //    minactlocal += localdom.col_upper_[inds[i]] * vals[i];
    //    minactglobal += globaldom.col_upper_[inds[i]] * vals[i];
    //  }
    //}
    // HighsInt oldnumcuts = cutpool.getNumCuts();
    localdom.conflictAnalysis(inds.data(), vals.data(), inds.size(), rhs,
                              getConflictPool(), mipworker.getGlobalDomain(),
                              pseudocost);

    HighsCutGeneration cutGen(*lp, getCutPool());
    mipsolver.mipdata_->debugSolution.checkCut(inds.data(), vals.data(),
                                               inds.size(), rhs);
    cutGen.generateConflict(localdom, mipworker.getGlobalDomain(), inds, vals,
                            rhs);

    // if (cutpool.getNumCuts() > oldnumcuts) {
    //  printf(
    //      "added cut from infeasibility proof with local min activity %g, "
    //      "global min activity %g, and rhs %g\n",
    //      minactlocal, minactglobal, rhs);
    //} else {
    //  printf(
    //      "no cut found for infeasibility proof with local min activity %g, "
    //      "global min "
    //      " activity %g, and rhs % g\n ",
    //      minactlocal, minactglobal, rhs);
    //}
    // HighsInt cutind = cutpool.addCut(inds.data(), vals.data(), inds.size(),
    // rhs); localdom.cutAdded(cutind);
  }
}

HighsInt HighsSearch::selectBranchingCandidate(int64_t maxSbIters,
                                               double& downNodeLb,
                                               double& upNodeLb) {
  assert(!lp->getFractionalIntegers().empty());

  std::vector<double> upscore;
  std::vector<double> downscore;
  std::vector<uint8_t> upscorereliable;
  std::vector<uint8_t> downscorereliable;
  std::vector<double> upbound;
  std::vector<double> downbound;

  HighsInt numfrac = lp->getFractionalIntegers().size();
  const auto& fracints = lp->getFractionalIntegers();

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

  HighsLpRelaxation::Playground playground = lp->playground();

  while (true) {
    bool mustStop =
        getStrongBranchingLpIterations() >= maxSbIters || checkLimits();

    HighsInt candidate = selectBestScore(mustStop);

    if ((upscorereliable[candidate] && downscorereliable[candidate]) ||
        mustStop) {
      downNodeLb = downbound[candidate];
      upNodeLb = upbound[candidate];
      return candidate;
    }

    lp->setObjectiveLimit(getUpperLimit());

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

      int64_t numiters = lp->getNumLpIterations();
      HighsLpRelaxation::Status status = playground.solveLp(localdom);
      numiters = lp->getNumLpIterations() - numiters;
      lpiterations += numiters;
      sblpiterations += numiters;

      if (lp->scaledOptimal(status)) {
        lp->performAging();

        double delta = upbranch ? upval - fracval : downval - fracval;
        bool integerfeasible;
        const std::vector<double>& sol = lp->getSolution().col_value;
        double solobj = checkSol(sol, integerfeasible);

        double objdelta = std::max(solobj - lp->getObjective(), 0.0);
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

        if (lp->unscaledPrimalFeasible(status) && integerfeasible) {
          double cutoffbnd = getCutoffBound();
          addIncumbent(lp->getLpSolver().getSolution().col_value, solobj,
                       inheuristic ? kSolutionSourceHeuristic
                                   : kSolutionSourceBranching);

          if (getUpperLimit() < cutoffbnd)
            lp->setObjectiveLimit(getUpperLimit());
        }

        if (lp->unscaledDualFeasible(status)) {
          if (upbranch) {
            upbound[candidate] = solobj;
          } else {
            downbound[candidate] = solobj;
          }
          if (solobj > getOptimalityLimit()) {
            addBoundExceedingConflict();

            bool pruned = solobj > getCutoffBound();
            if (pruned) mipsolver.mipdata_->debugSolution.nodePruned(localdom);

            localdom.backtrack();
            lp->flushDomain(localdom);

            if (upbranch) {
              branchDownwards(col, downval, fracval);
            } else {
              branchUpwards(col, upval, fracval);
            }
            nodestack[nodestack.size() - 2].opensubtrees = pruned ? 0 : 1;
            nodestack[nodestack.size() - 2].other_child_lb = solobj;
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
            lp->flushDomain(localdom);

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
      } else if (status == HighsLpRelaxation::Status::kInfeasible) {
        mipsolver.mipdata_->debugSolution.nodePruned(localdom);
        addInfeasibleConflict();
        pseudocost.addCutoffObservation(col, upbranch);
        localdom.backtrack();
        lp->flushDomain(localdom);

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
      lp->flushDomain(localdom);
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
    std::vector<HighsInt> branchPositions;
    auto domchgStack = localdom.getReducedDomainChangeStack(branchPositions);
    double tmpTreeWeight = nodequeue.emplaceNode(
        std::move(domchgStack), std::move(branchPositions),
        std::max(nodestack.back().lower_bound,
                 localdom.getObjectiveLowerBound()),
        nodestack.back().estimate, getCurrentDepth());
    if (countTreeWeight) treeweight += tmpTreeWeight;
  } else {
    mipsolver.mipdata_->debugSolution.nodePruned(localdom);
    if (countTreeWeight) treeweight += std::ldexp(1.0, 1 - getCurrentDepth());
  }
  nodestack.back().opensubtrees = 0;
}

void HighsSearch::openNodesToQueue(HighsNodeQueue& nodequeue) {
  if (nodestack.empty()) return;

  // get the basis of the node highest up in the tree
  std::shared_ptr<const HighsBasis> basis;
  for (NodeData& nodeData : nodestack) {
    if (nodeData.nodeBasis) {
      basis = std::move(nodeData.nodeBasis);
      break;
    }
  }

  if (nodestack.back().opensubtrees == 0) backtrack(false);

  while (!nodestack.empty()) {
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
      std::vector<HighsInt> branchPositions;
      auto domchgStack = localdom.getReducedDomainChangeStack(branchPositions);
      double tmpTreeWeight = nodequeue.emplaceNode(
          std::move(domchgStack), std::move(branchPositions),
          std::max(nodestack.back().lower_bound,
                   localdom.getObjectiveLowerBound()),
          nodestack.back().estimate, getCurrentDepth());
      if (countTreeWeight) treeweight += tmpTreeWeight;
    } else {
      mipsolver.mipdata_->debugSolution.nodePruned(localdom);
      if (countTreeWeight) treeweight += std::ldexp(1.0, 1 - getCurrentDepth());
    }
    nodestack.back().opensubtrees = 0;
    backtrack(false);
  }

  lp->flushDomain(localdom);
  if (basis) {
    if ((HighsInt)basis->row_status.size() == lp->numRows())
      lp->setStoredBasis(std::move(basis));
    lp->recoverBasis();
  }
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
  this->lp->resetToGlobalDomain(getDomain());
  localdom = getDomain();

#ifndef NDEBUG
  for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
    assert(lp->getLpSolver().getLp().col_lower_[i] == localdom.col_lower_[i] ||
           mipsolver.isColContinuous(i));
    assert(lp->getLpSolver().getLp().col_upper_[i] == localdom.col_upper_[i] ||
           mipsolver.isColContinuous(i));
  }
#endif
}

void HighsSearch::installNode(HighsNodeQueue::OpenNode&& node) {
  if (lp) lp->removeLocalCutsAfter(0);
  localdom.setDomainChangeStack(node.domchgstack, node.branchings);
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
      node.lower_bound, node.estimate, nullptr,
      globalSymmetriesValid ? mipsolver.mipdata_->globalOrbits : nullptr);
  nodestack.back().localCutStart = 0;
  subrootsol.clear();
  depthoffset = node.depth - 1;
}

HighsSearch::NodeResult HighsSearch::evaluateNode() {
  assert(!nodestack.empty());
  NodeData& currnode = nodestack.back();
  const NodeData* parent = getParentNodeData();

  const auto& domchgstack = localdom.getDomainChangeStack();

  if (!inheuristic && currnode.lower_bound > getOptimalityLimit())
    return NodeResult::kSubOptimal;

  // HBS_NODE_PROFILE: time the entry FBBT propagation vs the node LP resolve.
  static const bool node_profile = std::getenv("HBS_NODE_PROFILE") != nullptr;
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
  if (parent != nullptr && !parent->branchingdecision.isRow) {
    int64_t inferences = domchgstack.size() - (currnode.domgchgStackPos + 1);

    pseudocost.addInferenceObservation(
        parent->branchingdecision.column, inferences,
        parent->branchingdecision.boundtype == HighsBoundType::kLower);
  }

  NodeResult result = NodeResult::kOpen;

  if (localdom.infeasible()) {
    result = NodeResult::kDomainInfeasible;
    localdom.clearChangedCols();
    if (parent != nullptr && !parent->branchingdecision.isRow &&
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
    lp->flushDomain(localdom);
    lp->setObjectiveLimit(getUpperLimit());
    if (_prof_eval) {
      mipsolver.mipdata_->node_flush_time_ +=
          mipsolver.timer_.read() - _flush_t0;
    }

#ifndef NDEBUG
    for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
      assert(lp->getLpSolver().getLp().col_lower_[i] ==
                 localdom.col_lower_[i] ||
             mipsolver.isColContinuous(i));
      assert(lp->getLpSolver().getLp().col_upper_[i] ==
                 localdom.col_upper_[i] ||
             mipsolver.isColContinuous(i));
    }
#endif
    int64_t oldnumiters = lp->getNumLpIterations();
    const double _lp_t0 =
        node_profile && !inheuristic ? mipsolver.timer_.read() : 0.0;
    HighsLpRelaxation::Status status = lp->resolveLp(&localdom);
    if (node_profile && !inheuristic) {
      mipsolver.mipdata_->node_lp_time_ += mipsolver.timer_.read() - _lp_t0;
      mipsolver.mipdata_->node_lp_calls_ += 1;
      const int64_t _it = lp->getNumLpIterations() - oldnumiters;
      mipsolver.mipdata_->node_lp_iters_ += _it;
      int _b = _it <= 0 ? 0 : _it == 1 ? 1 : _it == 2 ? 2 : _it == 3 ? 3
               : _it <= 7 ? 4 : _it <= 15 ? 5 : _it <= 31 ? 6 : 7;
      mipsolver.mipdata_->node_lp_iter_hist_[_b] += 1;
    }
    lpiterations += lp->getNumLpIterations() - oldnumiters;

    currnode.lower_bound =
        std::max(localdom.getObjectiveLowerBound(), currnode.lower_bound);

    if (localdom.infeasible()) {
      result = NodeResult::kDomainInfeasible;
      localdom.clearChangedCols();
      if (parent != nullptr && !parent->branchingdecision.isRow &&
          parent->lp_objective != -kHighsInf &&
          parent->branching_point != parent->branchingdecision.boundval) {
        bool upbranch =
            parent->branchingdecision.boundtype == HighsBoundType::kLower;
        pseudocost.addCutoffObservation(parent->branchingdecision.column,
                                        upbranch);
      }

      localdom.conflictAnalysis(getConflictPool(), mipworker.getGlobalDomain(),
                                pseudocost);
    } else if (lp->scaledOptimal(status)) {
      const double _sb_t0 = _prof_eval ? mipsolver.timer_.read() : 0.0;
      lp->storeBasis();
      const double _sb_t1 = _prof_eval ? mipsolver.timer_.read() : 0.0;
      lp->performAging();
      const double _sb_t2 = _prof_eval ? mipsolver.timer_.read() : 0.0;

      currnode.nodeBasis = lp->getStoredBasis();
      currnode.estimate = lp->computeBestEstimate(pseudocost);
      currnode.lp_objective = lp->getObjective();
      if (_prof_eval) {
        mipsolver.mipdata_->node_storebasis_time_ += _sb_t1 - _sb_t0;
        mipsolver.mipdata_->node_aging_time_ += _sb_t2 - _sb_t1;
        mipsolver.mipdata_->node_estimate_time_ +=
            mipsolver.timer_.read() - _sb_t2;
      }

      if (parent != nullptr && parent->lp_objective != -kHighsInf &&
          !parent->branchingdecision.isRow &&
          parent->branching_point != parent->branchingdecision.boundval) {
        double delta =
            parent->branchingdecision.boundval - parent->branching_point;
        double objdelta =
            std::max(0.0, currnode.lp_objective - parent->lp_objective);

        pseudocost.addObservation(parent->branchingdecision.column, delta,
                                  objdelta);
      }

      if (lp->unscaledPrimalFeasible(status)) {
        if (lp->getFractionalIntegers().empty()) {
          // For complementarity branching: verify all pairs (column and
          // row-based) before accepting the point as an incumbent.  Same test
          // as the branching candidate selection in branch() below.
          const auto& sol = lp->getLpSolver().getSolution().col_value;
          const bool compl_feasible =
              mipsolver.mipdata_->complementarityFeasible(sol);
          if (compl_feasible) {
            double cutoffbnd = getCutoffBound();
            addIncumbent(lp->getLpSolver().getSolution().col_value,
                         lp->getObjective(),
                         inheuristic ? kSolutionSourceHeuristic
                                     : kSolutionSourceEvaluateNode);
            if (getUpperLimit() < cutoffbnd)
              lp->setObjectiveLimit(getUpperLimit());

            if (lp->unscaledDualFeasible(status)) {
              addBoundExceedingConflict();
              result = NodeResult::kBoundExceeding;
            }
          }
          // If !compl_feasible: result stays kOpen so branch() handles it.
        }
      }

      if (result == NodeResult::kOpen) {
        if (lp->unscaledDualFeasible(status)) {
          currnode.lower_bound =
              std::max(currnode.lp_objective, currnode.lower_bound);

          if (currnode.lower_bound > getCutoffBound()) {
            result = NodeResult::kBoundExceeding;
            addBoundExceedingConflict();
          } else if (getUpperLimit() != kHighsInf) {
            const double _rc_t0 = _prof_eval ? mipsolver.timer_.read() : 0.0;
            const size_t _rc_nchg0 = domchgstack.size();
            if (!inheuristic) {
              double gap = getUpperLimit() - lp->getObjective();
              lp->computeBasicDegenerateDuals(
                  gap + std::max(10 * getFeasTol(), getEpsilon() * gap),
                  localdom, getDomain(), getConflictPool(),
                  mipworker.getPseudocost(), true);
            }
            HighsRedcostFixing::propagateRedCost(
                mipsolver, localdom, mipworker.getGlobalDomain(), *lp,
                getConflictPool(), mipworker.getPseudocost(), getUpperLimit());
            mipsolver.mipdata_->complementarityRedcostTighten(*lp, localdom);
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
              if (parent != nullptr && !parent->branchingdecision.isRow &&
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
              lp->computeBasicDegenerateDuals(kHighsInf, localdom, getDomain(),
                                              getConflictPool(),
                                              mipworker.getPseudocost(), true);
              localdom.propagate();
              if (localdom.infeasible()) {
                result = NodeResult::kDomainInfeasible;
                localdom.clearChangedCols();
                if (parent != nullptr && !parent->branchingdecision.isRow &&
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
        } else if (lp->getObjective() > getCutoffBound()) {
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
    } else if (status == HighsLpRelaxation::Status::kInfeasible) {
      if (lp->getLpSolver().getModelStatus() ==
          HighsModelStatus::kObjectiveBound)
        result = NodeResult::kBoundExceeding;
      else
        result = NodeResult::kLpInfeasible;
      addInfeasibleConflict();
      if (parent != nullptr && !parent->branchingdecision.isRow &&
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
  static const bool _branch_prof = std::getenv("HBS_NODE_PROFILE") != nullptr;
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
  nodestack.back().compl_branched_pair = -1;
  inbranching = true;

  HighsInt minrel = pseudocost.getMinReliable();
  double childLb = getCurrentLowerBound();
  NodeResult result = NodeResult::kOpen;
  while (nodestack.back().opensubtrees == 2 &&
         lp->scaledOptimal(lp->getStatus()) &&
         !lp->getFractionalIntegers().empty()) {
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

    double degeneracyFac = lp->computeLPDegneracy(localdom);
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
      auto branching = lp->getFractionalIntegers()[branchcand];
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
              subrootsol = lp->getSolution().col_value;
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

  if (currnode.branchingdecision.column == -1) {
    double bestscore = -1.0;
    // solution branching failed, so choose any integer variable to branch
    // on in case we have a different solution status could happen due to a
    // fail in the LP solution process
    pseudocost.setDegeneracyFactor(1e6);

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
        double cost = lp->unscaledDualFeasible(lp->getStatus())
                          ? lp->getSolution().col_dual[i]
                          : mipsolver.colCost(i);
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

  // Complementarity branching: if no integer column was selected but
  // complementarity pairs are present, branch on the best pair according to
  // the configured rule (max-product or pseudocost scoring).
  if (currnode.branchingdecision.column == -1 &&
      (!mipsolver.model_->bilevel_.pairs.empty() ||
       !mipsolver.model_->bilevel_.row_pairs.empty())) {
    const auto& sol = lp->getLpSolver().getSolution().col_value;
    if (!sol.empty()) {
      HighsInt best_s = -1, best_lam = -1;
      // Flat pair index of the winning candidate when it is a COLUMN pair
      // (-1 for row pairs): recorded on the node so the child's branching
      // call can identify the parent's pair for the partner priority below.
      HighsInt best_pair = -1;
      // Partner-pair priority (HBS_PARTNER_PRIORITY, default off): the
      // cheap approximation of 3-way complementarity branching.  Every
      // bounded lower-level variable y carries an lb-pair and a ub-pair;
      // the leaves of the sound 3-way disjunction {y=lb} u {y=ub} u {both
      // lambdas 0} are reachable by branching one pair and then IMMEDIATELY
      // branching its partner (same y, other side) in the child.  Mode 1
      // boosts the partner's score by 4x; mode 2 picks it outright when it
      // is a violated candidate.  Plunge-local: the parent nodestack entry
      // carries which pair it branched on; nothing survives the plunge.
      static const int partner_mode = [] {
        const char* p = std::getenv("HBS_PARTNER_PRIORITY");
        return p ? std::atoi(p) : 0;
      }();
      HighsInt partner_pair = -1;
      if (partner_mode > 0) {
        const NodeData* parent = getParentNodeData();
        if (parent && parent->compl_branched_pair >= 0)
          partner_pair = mipsolver.mipdata_->complPairPartner(
              parent->compl_branched_pair);
      }
      // Any pair that fails the leaf feasibility test (min(|s|,|lam|) >
      // feastol, see evaluateNode) MUST become a branching candidate, else
      // the node falls through to the all-columns-fixed pruning path below
      // and a feasible subtree is lost.  The score is only a preference: a
      // violated pair with a sub-feastol *product* (e.g. s ~ 2e-6,
      // lambda ~ 1e-2 on badly scaled instances) must still be branched on.
      double best_score = -kHighsInf;
      // Clamped values of the winning pair (see the branching points below).
      double best_primal_point = 0.0;
      double best_dual_point = 0.0;
      // Pin of the winning column pair's primal-tight child (side-aware).
      double best_col_boundval = 0.0;
      HighsBoundType best_col_boundtype = HighsBoundType::kUpper;
      // Winning row pair (if a row-active branch scores highest).
      bool best_is_row = false;
      HighsInt best_row = -1;
      double best_row_boundval = 0.0;
      double best_row_point = 0.0;
      HighsBoundType best_row_boundtype = HighsBoundType::kLower;
      const HighsInt branch_rule =
          mipsolver.options_mip_->mip_complementarity_branching_rule;
      // Rules 1 and 2 both branch by pseudocost; rule 2 additionally seeds the
      // pseudocosts from LP-backed probing at the root (done in
      // complementarityRootProbe), so the estimates are warm from node 1 and
      // then update dynamically like any pseudocost.
      const bool use_pseudocost =
          (branch_rule == 1 || branch_rule == 2) &&
          pseudocost.getAvgPseudocost() > 0.0;
      // Rule 3 (maxminviolation): score each pair by min(|s|,|lambda|) and
      // (via the argmax selection below) branch on the pair with the largest
      // such value -- the most two-sided-infeasible pair. Unlike the product,
      // a large-magnitude side cannot inflate the score of a pair that is
      // nearly satisfied on its other side (scale-robust).
      const bool use_min = branch_rule == 3;
      // Row-based pairs are scored by (row residual) * lambda; the primal-tight
      // child forces the inequality row to equality.
      const HighsInt numpairs = mipsolver.mipdata_->numComplementarityPairs();
      for (HighsInt i = 0; i < numpairs; ++i) {
        // Clamped against the local domain: this is a branching decision, so
        // the question is what is still open in THIS node.  Without it a node
        // LP that is only scaled-optimal reports violations of pairs the node
        // has already resolved -- see the comment on the no-op guard below.
        const auto pairval =
            mipsolver.mipdata_->complementarityPairValue(i, sol, &localdom);
        // A pair is a branching candidate only if it fails the same per-part
        // test the leaf check uses; the product is used only for scoring.
        if (!pairval.valid || pairval.violation <= mipsolver.mipdata_->feastol)
          continue;
        // no_branch pairs (derived pairs, e.g. the bilevel layer's
        // lambda_lb perp lambda_ub) are excluded from candidate selection:
        // both children would merely zero a dual.  This cannot strand the
        // node against the MUST-become-a-candidate rule above, because the
        // registrar's contract (HighsComplementarityPair::no_branch)
        // guarantees any point violating a no_branch pair also violates a
        // branchable pair; the leaf feasibility test still sees the pair,
        // which is sound for the same reason -- at any point satisfying the
        // branchable pairs the derived pair is implied.
        if (pairval.no_branch) continue;
        // ... and only if its primal-tight child would actually tighten the
        // local domain.  With the clamp above this is belt and braces -- a
        // violated pair provably has a strictly tightening child, since the
        // residual is measured from a point inside the node -- but it is kept
        // for the one case the clamp does not cover: a column pair whose
        // primal side has a NEGATIVE lower bound, where |value| > feastol can
        // hold at a value the `col_upper = 0` child does not exclude.  (Such a
        // pair is malformed anyway: that child expresses "s = 0" only for a
        // nonnegative s.)  It also keeps any future branching decision shape
        // from silently reintroducing the loop below.
        //
        // What the loop was: HighsDomain::changeBound ACCEPTS a non-tightening
        // bound when the reason is kBranching, so a child that changes nothing
        // still lands on the domain stack and dive() reads it as progress.
        // Measured on general20-20-10-20-20-4 with the product links
        // registered: row 21 pinned to [1.53125, 1.53125], node LP
        // kUnscaledDualFeasible returning row activity -0.5038696832, so the
        // pair looked violated against the MODEL bounds and the same pin was
        // re-issued at every depth from 312 to >295,000.
        //
        // Indexing localdom directly is safe: a `valid` pair value has already
        // established `primal_col < colvalue.size()` and `row + 1 <
        // ARstart_.size()`, and HighsDomain's bound arrays are copies of the
        // model's (HighsDomain.cpp:71-80), so they are exactly numCol / numRow.
        if (pairval.is_row) {
          assert(pairval.row < (HighsInt)localdom.row_lower_.size());
          assert(pairval.row < (HighsInt)localdom.row_upper_.size());
          if (pairval.row_boundtype == HighsBoundType::kLower
                  ? pairval.row_boundval <= localdom.row_lower_[pairval.row]
                  : pairval.row_boundval >= localdom.row_upper_[pairval.row])
            continue;
        } else {
          assert(pairval.primal_col < (HighsInt)localdom.col_upper_.size());
          // No-op guard, side-aware: the primal-tight child pins the column
          // AT the pair's reference bound (col_boundval/col_boundtype), so
          // it only tightens when the local domain is not already there.
          if (pairval.col_boundtype == HighsBoundType::kUpper
                  ? localdom.col_upper_[pairval.primal_col] <=
                        pairval.col_boundval
                  : localdom.col_lower_[pairval.primal_col] >=
                        pairval.col_boundval)
            continue;
        }
        double score;
        if (use_pseudocost && !pairval.is_row) {
          // The primal-tight child moves the column BY the residual --
          // downward onto a lower-side reference bound, upward onto an
          // upper-side one; pick the matching pseudocost direction.
          double score_s =
              pairval.col_boundtype == HighsBoundType::kUpper
                  ? pseudocost.getPseudocostDownByDelta(pairval.primal_col,
                                                        pairval.primal)
                  : pseudocost.getPseudocostUpByDelta(pairval.primal_col,
                                                      pairval.primal);
          double score_lam = pseudocost.getPseudocostDownByDelta(
              pairval.dual_col, pairval.dual);
          score = score_s * score_lam;
        } else if (use_min) {
          score = pairval.violation;
        } else {
          score = std::fabs(pairval.primal) * std::fabs(pairval.dual);
        }
        // Partner priority: the candidate has passed every gate above
        // (violated, branchable, strictly tightening), so mode 2 picks it
        // outright — an infinite score keeps the single argmax code path —
        // and mode 1 quadruples its score.  partner_pair is -1 with the
        // flag off, so this never fires then.
        if (i == partner_pair) {
          if (partner_mode >= 2)
            score = kHighsInf;
          else
            score *= 4.0;
        }
        if (score > best_score) {
          best_score = score;
          best_lam = pairval.dual_col;
          best_is_row = pairval.is_row;
          // Branching points come from the clamped values too: they feed
          // pseudocost observations, which must describe the node the child
          // was actually cut from.
          best_dual_point = pairval.dual;
          if (pairval.is_row) {
            best_pair = -1;
            best_row = pairval.row;
            best_row_boundval = pairval.row_boundval;
            best_row_boundtype = pairval.row_boundtype;
            best_row_point = pairval.row_activity;
          } else {
            best_pair = i;
            best_s = pairval.primal_col;
            // the branching POINT is the column value (pseudocost deltas are
            // boundval - point); the residual only scores the pair
            best_primal_point = pairval.col_value;
            best_col_boundval = pairval.col_boundval;
            best_col_boundtype = pairval.col_boundtype;
          }
        }
      }
      if (best_is_row) {
        currnode.branchingdecision.column = best_row;
        currnode.branchingdecision.boundtype = best_row_boundtype;
        currnode.branchingdecision.boundval = best_row_boundval;
        currnode.branchingdecision.isRow = true;
        currnode.branching_point = best_row_point;
        currnode.compl_sibling_col = best_lam;
        currnode.compl_sibling_branching_point = best_dual_point;
        currnode.other_child_lb = childLb;
      } else if (best_s != -1) {
        currnode.branchingdecision.column = best_s;
        // Pin the primal member AT its pair's reference bound: {kUpper, 0}
        // for the historic lower-side-at-zero pairs, {kLower, ub} for an
        // upper-side pair.
        currnode.branchingdecision.boundtype = best_col_boundtype;
        currnode.branchingdecision.boundval = best_col_boundval;
        currnode.branchingdecision.isRow = false;
        currnode.branching_point = best_primal_point;
        currnode.compl_sibling_col = best_lam;
        currnode.compl_sibling_branching_point = best_dual_point;
        // Remember WHICH pair this node branched on so the child can find
        // its partner (see partner_mode above); stays -1 for row pairs.
        currnode.compl_branched_pair = best_pair;
        currnode.other_child_lb = childLb;
        // Genuine 3-way complementarity branching (HBS_3WAY_BRANCH).  The
        // winning pair fixes stage one -- child {y at this pair's reference
        // bound}.  If y's OTHER pair is live too, record it as the node's
        // second-stage plan: the dual-zero sibling created by the flip will
        // be split again on that pair on the spot, giving the leaves
        //   {y = lb} | {lambda_lb = 0, y = ub} | {lambda_lb = 0, lambda_ub = 0}
        // -- the complete three-way disjunction (see NodeData::compl3_*).
        // Selection is deliberately downstream of the argmax: the pair that
        // is branched is exactly the one the configured rule would pick
        // anyway, so the flag only ADDS the second stage and never perturbs
        // which pair the search branches on.
        const int three_way_mode = hbs3WayBranch();
        if (three_way_mode > 0 && best_pair >= 0) {
          mipsolver.mipdata_->compl3_col_.fetch_add(1,
                                                    std::memory_order_relaxed);
          const HighsInt partner =
              mipsolver.mipdata_->complPairPartner(best_pair);
          if (partner >= 0) {
            const auto pv = mipsolver.mipdata_->complementarityPairValue(
                partner, sol, &localdom);
            const double ftol = mipsolver.mipdata_->feastol;
            // Same variable, opposite side, branchable -- the partner map
            // guarantees all three, but a stale/degenerate registration must
            // not be able to turn the second stage into a branch on some
            // other column.
            const bool same_var = pv.valid && !pv.is_row && !pv.no_branch &&
                                  pv.primal_col == best_s &&
                                  pv.dual_col >= 0 &&
                                  pv.col_boundtype != best_col_boundtype;
            // BOTH children of the partner disjunction must strictly tighten.
            // A no-op child is what the candidate filter above guards against
            // for the first stage: HighsDomain::changeBound accepts a
            // non-tightening branching change, so a child that changes
            // nothing still reads as progress and the same decision can be
            // re-issued at every depth.
            const bool primal_child_tightens =
                same_var && (pv.col_boundtype == HighsBoundType::kUpper
                                 ? localdom.col_upper_[pv.primal_col] >
                                       pv.col_boundval + ftol
                                 : localdom.col_lower_[pv.primal_col] <
                                       pv.col_boundval - ftol);
            const bool dual_child_tightens =
                same_var && localdom.col_upper_[pv.dual_col] > ftol;
            if (primal_child_tightens && dual_child_tightens &&
                (three_way_mode < 2 || pv.violation > ftol)) {
              currnode.compl3_primal_col = pv.primal_col;
              currnode.compl3_dual_col = pv.dual_col;
              currnode.compl3_primal_boundval = pv.col_boundval;
              currnode.compl3_primal_boundtype = pv.col_boundtype;
              currnode.compl3_primal_point = pv.col_value;
              currnode.compl3_dual_point = pv.dual;
              mipsolver.mipdata_->compl3_planned_.fetch_add(
                  1, std::memory_order_relaxed);
            }
          }
        }
      }
    }
  }

  if (currnode.branchingdecision.column == -1) {
    if (lp->getStatus() == HighsLpRelaxation::Status::kOptimal) {
      // if the LP was solved to optimality and all columns are fixed, then this
      // particular assignment is not feasible or has a worse objective in the
      // original space, otherwise the node would not be open. Hence we prune
      // this particular assignment
      currnode.opensubtrees = 0;
      result = NodeResult::kLpInfeasible;
      return result;
    }
    lp->setIterationLimit();

    // create a fresh LP only with model rows since all integer columns are
    // fixed, the cutting planes are not required and the LP could not be solved
    // so we want to make it as easy as possible
    //
    // LP relaxation instantiation
    HighsLpRelaxation lpCopy(mipsolver);
    lpCopy.setProfiling(mipsolver.profiling_);
    lpCopy.loadModel();
    lpCopy.getLpSolver().changeColsBounds(0, mipsolver.numCol() - 1,
                                          localdom.col_lower_.data(),
                                          localdom.col_upper_.data());
    // temporarily use the fresh LP for the HighsSearch class
    HighsLpRelaxation* tmpLp = &lpCopy;
    std::swap(tmpLp, lp);

    // reevaluate the node with LP presolve enabled
    lp->getLpSolver().setOptionValue("presolve", kHighsOnString);
    result = evaluateNode();

    if (result == NodeResult::kOpen) {
      // LP still not solved, reevaluate with primal simplex
      lp->getLpSolver().clearSolver();
      lp->getLpSolver().setOptionValue("simplex_strategy",
                                       kSimplexStrategyPrimal);
      result = evaluateNode();
      lp->getLpSolver().setOptionValue("simplex_strategy",
                                       kSimplexStrategyDual);
      if (result == NodeResult::kOpen) {
        // LP still not solved, reevaluate with IPM instead of simplex
        lp->getLpSolver().clearSolver();
        lp->getLpSolver().setOptionValue("solver", "ipm");
        result = evaluateNode();

        if (result == NodeResult::kOpen) {
          highsLogUser(mipsolver.options_mip_->log_options,
                       HighsLogType::kWarning,
                       "Failed to solve node with all integer columns "
                       "fixed. Declaring node infeasible.\n");
          // LP still not solved, give up and declare as infeasible
          currnode.opensubtrees = 0;
          result = NodeResult::kLpInfeasible;
        }
      }
    }

    // restore old lp relaxation
    std::swap(tmpLp, lp);

    return result;
  }

  // finally open a new node with the branching decision added
  // and remember that we have one open subtree left
  HighsInt domchgPos = localdom.getDomainChangeStack().size();

  bool passStabilizerToChildNode =
      orbitsValidInChildNode(currnode.branchingdecision);
  localdom.changeBound(currnode.branchingdecision);
  currnode.opensubtrees = 1;
  nodestack.emplace_back(
      std::max(childLb, currnode.lower_bound), currnode.estimate,
      currnode.nodeBasis,
      passStabilizerToChildNode ? currnode.stabilizerOrbits : nullptr);
  nodestack.back().domgchgStackPos = domchgPos;
  nodestack.back().localCutStart = lp ? lp->numLocalCutRows() : 0;

  return NodeResult::kBranched;
}

HighsSearch::Compl3Plan HighsSearch::takeCompl3Plan(NodeData& node) const {
  Compl3Plan plan;
  if (node.compl3_primal_col == -1) return plan;
  plan.primal_col = node.compl3_primal_col;
  plan.dual_col = node.compl3_dual_col;
  plan.primal_boundval = node.compl3_primal_boundval;
  plan.primal_point = node.compl3_primal_point;
  plan.dual_point = node.compl3_dual_point;
  plan.primal_boundtype = node.compl3_primal_boundtype;
  // One-shot: this node has now spent its second stage.
  node.compl3_primal_col = -1;
  node.compl3_dual_col = -1;
  return plan;
}

void HighsSearch::pushCompl3Stage2(const Compl3Plan& plan) {
  if (!plan.active()) return;
  assert(!nodestack.empty());
  // The dual-zero fix that created this child has been propagated already, so
  // re-validate: either side of the partner disjunction may have become a
  // no-op, and installing a no-op branching decision is how the search loses
  // its termination argument (see the candidate filter in branch()).
  auto reject = [&](std::atomic<int64_t>& counter) {
    counter.fetch_add(1, std::memory_order_relaxed);
  };
  if (localdom.infeasible()) {
    reject(mipsolver.mipdata_->compl3_rej_infeas_);
    return;
  }
  const double ftol = getFeasTol();
  // The pin must lie strictly inside the current box.  Strictly INSIDE, not
  // merely tightening, because HighsDomain::changeBound silently CLAMPS a
  // branching bound that overshoots the opposite bound by up to feastol, and
  // a clamped boundval no longer matches the branchingdecision the three
  // backtrack paths assert against when the child is popped.
  if (plan.primal_boundtype == HighsBoundType::kUpper) {
    if (localdom.col_upper_[plan.primal_col] <= plan.primal_boundval + ftol ||
        localdom.col_lower_[plan.primal_col] > plan.primal_boundval) {
      reject(mipsolver.mipdata_->compl3_rej_primal_);
      return;
    }
  } else {
    if (localdom.col_lower_[plan.primal_col] >= plan.primal_boundval - ftol ||
        localdom.col_upper_[plan.primal_col] < plan.primal_boundval) {
      reject(mipsolver.mipdata_->compl3_rej_primal_);
      return;
    }
  }
  if (localdom.col_upper_[plan.dual_col] <= ftol) {
    reject(mipsolver.mipdata_->compl3_rej_dual_);
    return;
  }

  NodeData& child = nodestack.back();
  // The child was pushed with opensubtrees == 2 and no branching decision, so
  // it is an ordinary open node; turn it into a complementarity branch on the
  // partner pair.  Its own second child (the dual-zero flip) is produced by
  // the very same complFlip code path the 2-way scheme uses -- which is what
  // keeps all three backtrack variants correct here for free.
  child.branchingdecision.column = plan.primal_col;
  child.branchingdecision.boundtype = plan.primal_boundtype;
  child.branchingdecision.boundval = plan.primal_boundval;
  child.branchingdecision.isRow = false;
  child.branching_point = plan.primal_point;
  child.compl_sibling_col = plan.dual_col;
  child.compl_sibling_branching_point = plan.dual_point;
  // The partner-priority hint (HBS_PARTNER_PRIORITY) is deliberately left at
  // -1: this node HAS already consumed the partner, so pointing a grandchild
  // back at the pair we just branched would be actively wrong.
  child.compl_branched_pair = -1;
  child.other_child_lb = child.lower_bound;
  child.opensubtrees = 1;

  // Copy everything the grandchild needs before emplace_back invalidates
  // `child`.
  const double childlb = child.lower_bound;
  const double childest = child.estimate;
  auto childBasis = child.nodeBasis;
  const bool passStabilizer = orbitsValidInChildNode(child.branchingdecision);
  auto childOrbits = passStabilizer ? child.stabilizerOrbits : nullptr;
  const HighsDomainChange stage2chg = child.branchingdecision;

  const HighsInt domchgPos = localdom.getDomainChangeStack().size();
  localdom.changeBound(stage2chg);
  // Mirrors branch(): no propagation here, the grandchild's evaluateNode does
  // it -- so an immediately infeasible grandchild is pruned by the ordinary
  // path and backtrack() flips this node to its dual-zero sibling as usual.
  nodestack.emplace_back(childlb, childest, std::move(childBasis),
                         std::move(childOrbits));
  nodestack.back().domgchgStackPos = domchgPos;
  nodestack.back().localCutStart = lp ? lp->numLocalCutRows() : 0;
  if (lp) lp->flushDomain(localdom);
  mipsolver.mipdata_->compl3_fired_.fetch_add(1, std::memory_order_relaxed);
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
        if (recoverBasis && nodestack.back().nodeBasis)
          lp->setStoredBasis(std::move(nodestack.back().nodeBasis));
        lp->removeLocalCutsAfter(nodestack.back().localCutStart);
        nodestack.pop_back();
        localdom.backtrackToGlobal();
        lp->flushDomain(localdom);
        if (recoverBasis) lp->recoverBasis();
        return false;
      }

      lp->removeLocalCutsAfter(nodestack.back().localCutStart);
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
    const bool complFlip = currnode.compl_sibling_col != -1;
    // 3-way complementarity branching (HBS_3WAY_BRANCH): if this node planned
    // a second stage, take it now -- BEFORE the child is pushed, because
    // emplace_back on nodestack invalidates the `currnode` reference.  Taking
    // it consumes it, so a pruned child simply drops the plan.  A plan
    // implies a complementarity sibling: branch() only ever records one
    // together with compl_sibling_col.
    assert(currnode.compl3_primal_col == -1 || complFlip);
    const Compl3Plan compl3plan = takeCompl3Plan(currnode);
    if (complFlip) {
      // Complementarity branch: second child fixes the sibling (dual) variable.
      // Reset isRow: the dual side is always a column bound change even when the
      // primal-tight side was a row-active branch.
      currnode.branchingdecision.column = currnode.compl_sibling_col;
      currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
      currnode.branchingdecision.boundval = 0.0;
      currnode.branchingdecision.isRow = false;
      currnode.branching_point = currnode.compl_sibling_branching_point;
      currnode.compl_sibling_col = -1;
      currnode.compl_sibling_branching_point = 0.0;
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
    if (hbsBnbTrace() && !complFlip &&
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
        nodelb, currnode.estimate, currnode.nodeBasis,
        passStabilizerToChildNode ? currnode.stabilizerOrbits : nullptr);

    lp->flushDomain(localdom);
    nodestack.back().domgchgStackPos = domchgPos;
    nodestack.back().localCutStart = lp ? lp->numLocalCutRows() : 0;
    // Second stage of a 3-way branch: split the dual-zero child on the
    // partner pair at once, no LP solve in between (no-op with the flag off).
    pushCompl3Stage2(compl3plan);
    break;
  }

  if (recoverBasis && nodestack.back().nodeBasis) {
    lp->setStoredBasis(nodestack.back().nodeBasis);
    lp->recoverBasis();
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
        if (nodestack.back().nodeBasis)
          lp->setStoredBasis(std::move(nodestack.back().nodeBasis));
        lp->removeLocalCutsAfter(nodestack.back().localCutStart);
        nodestack.pop_back();
        localdom.backtrackToGlobal();
        lp->flushDomain(localdom);
        lp->recoverBasis();
        return false;
      }

      lp->removeLocalCutsAfter(nodestack.back().localCutStart);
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
    const bool complFlip = currnode.compl_sibling_col != -1;
    // See backtrack(): capture the 3-way second stage before the child push.
    // If the child is instead handed to the node queue below, the plan is
    // simply dropped -- the queued node re-branches from scratch when it is
    // installed, which is sound (it is an ordinary open node).
    assert(currnode.compl3_primal_col == -1 || complFlip);
    const Compl3Plan compl3plan = takeCompl3Plan(currnode);
    if (complFlip) {
      // Complementarity branch: second child fixes the sibling (dual) variable.
      // Reset isRow: the dual side is always a column bound change even when the
      // primal-tight side was a row-active branch.
      currnode.branchingdecision.column = currnode.compl_sibling_col;
      currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
      currnode.branchingdecision.boundval = 0.0;
      currnode.branchingdecision.isRow = false;
      currnode.branching_point = currnode.compl_sibling_branching_point;
      currnode.compl_sibling_col = -1;
      currnode.compl_sibling_branching_point = 0.0;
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
    if (hbsBnbTrace() && !complFlip &&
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
      std::vector<HighsInt> branchPositions;
      auto domchgStack = localdom.getReducedDomainChangeStack(branchPositions);
      double tmpTreeWeight = nodequeue.emplaceNode(
          std::move(domchgStack), std::move(branchPositions), nodelb,
          nodestack.back().estimate, getCurrentDepth() + 1);
      if (countTreeWeight) treeweight += tmpTreeWeight;
      localdom.backtrack();
      localdom.clearChangedCols(numChangedCols);
      continue;
    }
    nodestack.emplace_back(
        nodelb, currnode.estimate, currnode.nodeBasis,
        passStabilizerToChildNode ? currnode.stabilizerOrbits : nullptr);

    lp->flushDomain(localdom);
    nodestack.back().domgchgStackPos = domchgPos;
    nodestack.back().localCutStart = lp ? lp->numLocalCutRows() : 0;
    pushCompl3Stage2(compl3plan);
    break;
  }

  if (nodestack.back().nodeBasis) {
    lp->setStoredBasis(nodestack.back().nodeBasis);
    lp->recoverBasis();
  }

  return true;
}

bool HighsSearch::backtrackUntilDepth(HighsInt targetDepth) {
  if (nodestack.empty()) return false;
  assert(!nodestack.empty());
  if (getCurrentDepth() >= targetDepth) nodestack.back().opensubtrees = 0;

  while (nodestack.back().opensubtrees == 0) {
    depthoffset += nodestack.back().skipDepthCount;
    if (lp) lp->removeLocalCutsAfter(nodestack.back().localCutStart);
    nodestack.pop_back();

#ifndef NDEBUG
    HighsDomainChange branchchg =
#endif
        localdom.backtrack();
    if (nodestack.empty()) {
      lp->flushDomain(localdom);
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
  const bool complFlip = currnode.compl_sibling_col != -1;
  // See backtrack(): capture the 3-way second stage before the child push.
  assert(currnode.compl3_primal_col == -1 || complFlip);
  const Compl3Plan compl3plan = takeCompl3Plan(currnode);
  if (complFlip) {
    // Complementarity branch: the second child fixes the sibling (dual)
    // variable -- NEVER the integer-complement flip below, which would turn
    // the disjunction (s = 0 OR lambda = 0) into (s <= 0 OR s >= 1) on a
    // continuous column and silently lose every solution with s in (0,1).
    // The other two backtrack variants had this handling; its omission here
    // made whole feasible regions disappear and produced spurious
    // Infeasible results (e.g. general20-20-10-20-20-4).
    currnode.branchingdecision.column = currnode.compl_sibling_col;
    currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
    currnode.branchingdecision.boundval = 0.0;
    currnode.branchingdecision.isRow = false;
    currnode.branching_point = currnode.compl_sibling_branching_point;
    currnode.compl_sibling_col = -1;
    currnode.compl_sibling_branching_point = 0.0;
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
  if (hbsBnbTrace() && !complFlip &&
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
      currnode.lower_bound, currnode.estimate, currnode.nodeBasis,
      passStabilizerToChildNode ? currnode.stabilizerOrbits : nullptr);

  lp->flushDomain(localdom);
  nodestack.back().domgchgStackPos = domchgPos;
  nodestack.back().localCutStart = lp ? lp->numLocalCutRows() : 0;
  pushCompl3Stage2(compl3plan);
  if (nodestack.back().nodeBasis &&
      (HighsInt)nodestack.back().nodeBasis->row_status.size() ==
          lp->getLp().num_row_)
    lp->setStoredBasis(nodestack.back().nodeBasis);
  lp->recoverBasis();

  return true;
}

HighsSearch::NodeResult HighsSearch::dive(int64_t nodeLim) {
  reliableatnode.clear();

  do {
    ++nnodes;
    NodeResult result = evaluateNode();

    if (checkLimits(nnodes)) return result;

    if (result != NodeResult::kOpen) return result;

    // Possibly publish this node's LP point to the user-solution callback
    // (external heuristic re-seeding, HIGHS_USERSOL_NODE_FREQ cadence with
    // an optional HIGHS_USERSOL_MIN_DEPTH gate)
    if (!mipsolver.submip)
      mipsolver.mipdata_->possiblyQueryExternalSolutionAtNode(
          getCurrentDepth());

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
    return mipworker.upper_limit;
  }
}

double HighsSearch::getEpsilon() const { return mipsolver.mipdata_->epsilon; }

double HighsSearch::getOptimalityLimit() const {
  if (!mipsolver.mipdata_->parallelLockActive()) {
    return mipsolver.mipdata_->optimality_limit;
  } else {
    return mipworker.optimality_limit;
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
                               const bool print_display_line) {
  if (mipsolver.mipdata_->parallelLockActive()) {
    return mipworker.addIncumbent(sol, solobj, solution_source);
  } else {
    return mipsolver.mipdata_->addIncumbent(sol, solobj, solution_source,
                                            print_display_line);
  }
}
