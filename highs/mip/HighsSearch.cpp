/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsSearch.h"

#include <cstring>
#include <numeric>

#include "lp_data/HConst.h"
#include "mip/HighsCutGeneration.h"
#include "mip/HighsDomainChange.h"
#include "mip/HighsMipSolverData.h"

static bool hbsBnbTrace() {
  static const bool on = std::getenv("HBS_BNB_TRACE") != nullptr;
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
      currnode.lower_bound, currnode.estimate, currnode.nodeBasis,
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
      currnode.lower_bound, currnode.estimate, currnode.nodeBasis,
      passStabilizerToChildNode ? currnode.stabilizerOrbits : nullptr);
  nodestack.back().domgchgStackPos = domchgPos;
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
                       inheuristic ? heuristic_source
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

double HighsSearch::openNodesToQueue(HighsNodeQueue& nodequeue,
                                     int64_t* abandoned) {
  if (abandoned) *abandoned = 0;
  if (nodestack.empty()) return kHighsInf;

  // get the basis of the node highest up in the tree
  std::shared_ptr<const HighsBasis> basis;
  for (NodeData& nodeData : nodestack) {
    if (nodeData.nodeBasis) {
      basis = std::move(nodeData.nodeBasis);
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
  return abandoned_lb;
}

// openNodesToQueue costs O(depth) per open node -- a re-propagation on every
// backtrack plus a reduced domain-change stack per queued node -- so a stack
// of depth d costs O(d^2) time and memory.  Pair models dive that deep: on
// nexp-150-20-8-5_0_100 (pure LP-LP, 21k pairs) each pair branch costs one
// degenerate pivot on a flat bound, so a dive runs ~1000 levels before the
// bound reaches the cutoff, every level leaving an open sibling; queueing
// such a stack re-propagates all 21k pairs per level and took 10+ s past -t
// on the Mac (40 s on motherbase at -t 300).  On a limit stop those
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
  nodestack.clear();
  localdom.backtrackToGlobal();
  lp->flushDomain(localdom);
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
  // HBS_LAMBDA_PROBE: a pin round re-evaluates the node.  That pass must not
  // observe the parent's branching inferences a second time, now including
  // the pins and what they propagated.  Read and cleared here so a pass that
  // never reaches its LP does not leak the flag into the next node.
  const bool lprobe = lambdaProbeEnabled() && !inheuristic &&
                      !mipsolver.submip &&
                      mipsolver.mipdata_->numComplementarityPairs() > 0;
  const bool lprobe_reeval = lprobe && lambdaProbeWorker_.reeval_pending;
  lambdaProbeWorker_.reeval_pending = false;
  if (parent != nullptr && !parent->branchingdecision.isRow && !lprobe_reeval) {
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
    // HBS_LAMBDA_PROBE: the node LPs' simplex work (synthetic ticks) is the
    // probe gates' yardstick; the first solve of each evaluation is kept
    // apart from the re-solves after a pin round.
    const double _lpp_tick0 =
        lprobe ? lp->getLpSolver().cumulativeSyntheticTick() : 0.0;
    HighsLpRelaxation::Status status = lp->resolveLp(&localdom);
    if (lprobe) {
      const double ticks =
          lp->getLpSolver().cumulativeSyntheticTick() - _lpp_tick0;
      lambdaProbeWorker_.lp_ticks_all += ticks;
      if (!lprobe_reeval) {
        lambdaProbeWorker_.lp_ticks += ticks;
        ++lambdaProbeWorker_.lp_calls;
      }
      mipsolver.mipdata_->lambda_probe_.lp_ticks_ += ticks;
    }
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

    // HBS_LAMBDA_PROBE: probe the dual-side child of every open dichotomy by
    // propagation (mip/HighsLambdaProbe.h); an infeasible one pins the pair's
    // primal side node-locally and the node is re-evaluated.  A domain left
    // infeasible by the pins is pruned as bound-exceeding: the pins are
    // cutoff-conditional like the bounds they were derived from.
    if (lprobe && lp->scaledOptimal(status) && !localdom.infeasible()) {
      const bool clean_before = localdom.getChangedCols().empty();
      const HighsInt npin = lambdaProbeNode(
          *mipsolver.mipdata_, lambdaProbeWorker_, localdom,
          lp->getLpSolver().getSolution().col_value, currnode.domgchgStackPos);
      // The probes' bound changes are undone, but their columns stay on the
      // changed list, which the redcost section below reads as "re-evaluate"
      // -- an endless loop.  Nothing is pending unless a pin was applied.
      if (npin == 0 && clean_before && !localdom.infeasible())
        localdom.clearChangedCols();
      if (localdom.infeasible()) {
        ++mipsolver.mipdata_->lambda_probe_.prunes_;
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
                         inheuristic ? heuristic_source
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
      // λ-cleanup (HBS_LAMBDA_CLEANUP): the node LP's dual-block values are
      // pivot luck (zero cost, pinned only by stationarity), so re-derive
      // canonical duals as the min-complementarity-gap point of the small
      // auxiliary LP before scoring pairs.  Cleaned values feed ONLY the
      // score post-pass below and the incumbent overlay here -- never the LP
      // solution, pseudocosts, or the domain (see HighsLambdaCleanup.h).
      HighsLambdaCleanup& lc = mipsolver.mipdata_->lambda_cleanup_;
      std::vector<double> lc_dual, lc_float;
      bool lc_ok = false;
      if (lambdaCleanupEnabled() && lc.built) {
        const HighsLambdaCleanup::Result lc_res =
            lc.run(*mipsolver.mipdata_, localdom, sol, lambdaCleanupWorker_,
                   lc_dual, lc_float);
        if (lc_res == HighsLambdaCleanup::Result::kInfeasiblePrune) {
          // The subtree's dual-completion system is empty under the current
          // local bounds (see HighsLambdaCleanup::run).  Those bounds include
          // cutoff-conditional tightenings, so the exact claim is "no KKT
          // point BETTER THAN THE CUTOFF below this node" -- which is
          // precisely kBoundExceeding, and why this must never be upgraded
          // to an infeasibility result or conflict.
          mipsolver.mipdata_->debugSolution.nodePruned(localdom);
          // Credit the pruned subtree, as every other prune site does
          // (evaluateNode :1195, currentNodeToQueue, openNodesToQueue,
          // backtrack).  dive() returns straight out on a non-kBranched
          // result and backtrack() credits nothing for the popped node, so
          // omitting this silently under-counts pruned_treeweight -- which
          // drives the heuristic-effort estimator, making the solver believe
          // it is earlier in the tree than it is and over-spend on
          // heuristics.
          treeweight += std::ldexp(1.0, 1 - getCurrentDepth());
          currnode.opensubtrees = 0;
          result = NodeResult::kBoundExceeding;
          return result;
        }
        lc_ok = lc_res == HighsLambdaCleanup::Result::kCleaned;
        if (lc_ok && lp->getFractionalIntegers().empty() &&
            lp->unscaledPrimalFeasible(lp->getStatus())) {
          // Gap-zero incumbent hunt: if the cleaned duals resolve every pair,
          // the node solution overlaid with them is a feasible candidate.
          // addIncumbent independently re-certifies complementarity and
          // original-space feasibility, so a rejected overlay just falls
          // through to raw branching.
          std::vector<double> overlay(sol);
          for (size_t c = 0; c < lc.float_cols.size(); ++c) {
            const HighsInt mc = lc.float_cols[c];
            if (mc >= 0 && mc < (HighsInt)overlay.size() && c < lc_float.size())
              overlay[mc] = lc_float[c];
          }
          if (mipsolver.mipdata_->complementarityFeasible(overlay)) {
            ++lc.gapzero_nodes_;
            ++lc.incumbent_attempts_;
            double cutoffbnd = getCutoffBound();
            // Float columns all carry zero cost in the PRESOLVED model (a
            // build eligibility condition), so the overlay's objective equals
            // the node objective in that space.  Note this is NOT necessarily
            // its ORIGINAL-space objective: postsolve can reconstruct
            // eliminated columns, with their original cost, as functions of
            // surviving float columns.  Safe in the worsening direction (the
            // transformed value is re-read on acceptance); in the improving
            // direction a solobj < upper_bound gate can discard a genuinely
            // improving overlay.  Quality only, never unsound.
            if (addIncumbent(overlay, lp->getObjective(),
                             inheuristic
                                 ? heuristic_source
                                 : kSolutionSourceBilevelLambdaOverlay))
              ++lc.incumbents_;
            if (getUpperLimit() < cutoffbnd)
              lp->setObjectiveLimit(getUpperLimit());
            if (lp->unscaledDualFeasible(lp->getStatus()) &&
                lp->getObjective() >= getUpperLimit()) {
              addBoundExceedingConflict();
              mipsolver.mipdata_->debugSolution.nodePruned(localdom);
              treeweight += std::ldexp(1.0, 1 - getCurrentDepth());
              currnode.opensubtrees = 0;
              result = NodeResult::kBoundExceeding;
              return result;
            }
          }
        }
      }
      HighsInt best_s = -1, best_lam = -1;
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
      // λ-cleanup ranking applies to the default product rule only.  The
      // candidate SET and its filters below stay raw -- search progress
      // semantics untouched -- so the loop just collects the survivors and a
      // post-pass after it re-runs the argmax with cleaned duals.
      const bool lc_rank = lc_ok && branch_rule == 0;
      std::vector<
          std::pair<HighsInt, HighsMipSolverData::ComplementarityPairValue>>
          lc_cands;
      // Row-based pairs are scored by (row residual) * lambda; the primal-tight
      // child forces the inequality row to equality.
      const HighsInt numpairs = mipsolver.mipdata_->numComplementarityPairs();
      for (HighsInt i = 0; i < numpairs; ++i) {
        // Clamped against the local domain: this is a branching decision, so
        // the question is what is still open in THIS node.  Without it a node
        // LP that is only scaled-optimal reports violations of pairs the node
        // has already resolved -- see the comment on the no-op guard below.
        auto pairval =
            mipsolver.mipdata_->complementarityPairValue(i, sol, &localdom);
        // A pair is a branching candidate only if it fails the same per-part
        // test the leaf check uses; the product is used only for scoring.
        if (!pairval.valid || pairval.violation <= mipsolver.mipdata_->feastol)
          continue;
        // ... and only if its primal-tight child would actually tighten the
        // local domain.  CONTRACT: without this guard a non-tightening child
        // still lands on the domain stack (changeBound accepts it for reason
        // kBranching) and dive() reads it as progress -- an infinite no-op
        // dive.  Also covers the one case the clamp above does not: a column
        // pair whose primal side has a NEGATIVE lower bound.
        // (hang history + measurements: docs/propagation_hardening.md)
        //
        // Indexing localdom directly is safe: a `valid` pair value has already
        // established `primal_col < colvalue.size()` and `row + 1 <
        // ARstart_.size()`, and HighsDomain's bound arrays are copies of the
        // model's, so they are exactly numCol / numRow.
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
                        pairval.col_boundval) {
            // Backlog 2.4, the REAL fix.  This guard's own scenario is a
            // primal side that can sit BELOW its reference bound (the pair
            // is violated with the pin side already at the reference), and
            // there the standard one-sided pin never enforced s == 0 in the
            // first place: with the pin side at the reference, s = 0 means
            // the column is FIXED there, i.e. the OTHER side must rise to
            // the reference.  So flip the pin to the side that tightens.
            // The dichotomy is unchanged -- {column fixed at the reference}
            // union {lambda = 0} still covers every pair-feasible point --
            // and both children strictly tighten, so this candidate goes
            // through the ordinary pair-branch machinery (the reverted
            // repair's mistake was inventing a NEW exit instead).  If the
            // flipped side is ALSO at the reference the column is fixed
            // there, the clamped residual is 0 and the pair was never a
            // candidate, so this branch is complete.
            const bool flipped_tightens =
                pairval.col_boundtype == HighsBoundType::kUpper
                    ? localdom.col_lower_[pairval.primal_col] <
                          pairval.col_boundval
                    : localdom.col_upper_[pairval.primal_col] >
                          pairval.col_boundval;
            if (!flipped_tightens) continue;
            pairval.col_boundtype =
                pairval.col_boundtype == HighsBoundType::kUpper
                    ? HighsBoundType::kLower
                    : HighsBoundType::kUpper;
          }
        }
        if (lc_rank) lc_cands.emplace_back(i, pairval);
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
        if (score > best_score) {
          best_score = score;
          best_lam = pairval.dual_col;
          best_is_row = pairval.is_row;
          // Branching points come from the clamped values too: they feed
          // pseudocost observations, which must describe the node the child
          // was actually cut from.
          best_dual_point = pairval.dual;
          if (pairval.is_row) {
            best_row = pairval.row;
            best_row_boundval = pairval.row_boundval;
            best_row_boundtype = pairval.row_boundtype;
            best_row_point = pairval.row_activity;
          } else {
            best_s = pairval.primal_col;
            // the branching POINT is the column value (pseudocost deltas are
            // boundval - point); the residual only scores the pair
            best_primal_point = pairval.col_value;
            best_col_boundval = pairval.col_boundval;
            best_col_boundtype = pairval.col_boundtype;
          }
        }
      }
      if (lc_rank && !lc_cands.empty()) {
        // Two ranking modes over the raw survivors (HBS_LAMBDA_CLEANUP_RANK):
        //   product (DEFAULT): no filter, score with the CLEANED dual.
        //   veto: filter on the cleaned dual, score with the RAW one --
        //     branch only among pairs stationarity actually forces.
        // Product is the measured default (434-instance sweep, uniform
        // weights: beats veto on every metric, no flips).  A third "guarded"
        // mode (product score + veto filter) is a measured DEAD END.
        // If the cleanup zeroed every candidate's dual, the modified products
        // are all ~0 / the veto set is empty, so the raw pick above stands.
        // (full measurements + dead-end analysis: docs/lambda_cleanup.md)
        static const bool lc_veto = [] {
          const char* p = std::getenv("HBS_LAMBDA_CLEANUP_RANK");
          return p != nullptr && std::strcmp(p, "veto") == 0;
        }();
        double lc_best_score = -kHighsInf;
        HighsInt lc_best = -1;
        double lc_max_dual = 0.0;
        for (size_t k = 0; k < lc_cands.size(); ++k) {
          const double cd = std::fabs(lc_dual[lc_cands[k].first]);
          lc_max_dual = std::max(lc_max_dual, cd);
          if (lc_veto && cd <= mipsolver.mipdata_->feastol) continue;
          const double cscore =
              std::fabs(lc_cands[k].second.primal) *
              (lc_veto ? std::fabs(lc_cands[k].second.dual) : cd);
          if (cscore > lc_best_score) {
            lc_best_score = cscore;
            lc_best = (HighsInt)k;
          }
        }
        if (lc_max_dual > mipsolver.mipdata_->feastol && lc_best >= 0) {
          const auto& pv = lc_cands[lc_best].second;
          const bool changed = pv.is_row
                                   ? (!best_is_row || pv.row != best_row)
                                   : (best_is_row || pv.primal_col != best_s);
          if (changed) ++lc.picks_changed_;
          // CONTRACT: commit the cleaned winner with EVERY per-winner field
          // the raw loop assigns, including the bound-aware pin
          // (col_boundtype/col_boundval) -- a mismatched pin is a wrong bound
          // spec (no-op children or an unsound wrong-side pin).  Branching
          // points stay the RAW clamped values: only the RANKING used cleaned
          // duals. (rationale: docs/lambda_cleanup.md)
          best_lam = pv.dual_col;
          best_is_row = pv.is_row;
          best_dual_point = pv.dual;
          if (pv.is_row) {
            best_row = pv.row;
            best_row_boundval = pv.row_boundval;
            best_row_boundtype = pv.row_boundtype;
            best_row_point = pv.row_activity;
          } else {
            best_s = pv.primal_col;
            // CONTRACT: the branching POINT is the column VALUE, not the
            // residual -- pseudocost deltas are boundval - point.  They
            // coincide only for the historic at_upper=false, bound_val=0
            // encoding. (bug history: docs/lambda_cleanup.md)
            best_primal_point = pv.col_value;
            best_col_boundval = pv.col_boundval;
            best_col_boundtype = pv.col_boundtype;
          }
        }
      }
      // LEVERAGE-PROMOTED PICK.  The loop above only considers pairs the node
      // LP VIOLATES.  A complementarity pair is a valid dichotomy either way
      // (one child pins the primal member at its reference bound, the other
      // zeroes the dual; together they cover every complementarity-feasible
      // point), and the highest-value dichotomy on a KKT model is routinely
      // one the LP satisfies: the dual sits at 0 in the LP, so the pair scores
      // zero violation, yet fixing its UPPER bound to 0 is what unlocks the
      // stationarity FBBT cascade that pins thousands of primal members at
      // once.  complementarityRootProbe measured each pair's TWO-SIDED value
      // min(zA, zB) and published the winners in compl_leverage_pairs_ (best
      // first, capped, gated on a large fraction of the root gap).  Branch on
      // the first one still open here.
      //
      // Both children must still strictly tighten the local domain -- the same
      // guard the violated loop applies -- so this can neither lose a feasible
      // subtree nor create a no-op dive.  Priority only; never correctness.
      // (mushroom-best_50_50: 2231 -> 5 nodes.  docs: compl_probe.md)
      //
      // CONTRACT: only ever REORDER a branching decision the ordinary loop
      // already made.  With no violated pair the node is not a branching node
      // at all -- it falls through to the all-fixed prune below -- and turning
      // that into a branch would spend nodes re-deriving the same prune.
      for (HighsInt pi : mipsolver.mipdata_->compl_leverage_pairs_) {
        if (best_lam == -1) break;
        if (pi < 0 || pi >= numpairs) continue;
        const auto pv =
            mipsolver.mipdata_->complementarityPairValue(pi, sol, &localdom);
        if (!pv.valid) continue;
        // Already resolved in this node: nothing left to branch on.
        if (pv.dual_col < 0 ||
            localdom.col_upper_[pv.dual_col] <= mipsolver.mipdata_->feastol)
          continue;
        if (pv.is_row) {
          if (pv.row_boundtype == HighsBoundType::kLower
                  ? pv.row_boundval <= localdom.row_lower_[pv.row]
                  : pv.row_boundval >= localdom.row_upper_[pv.row])
            continue;
        } else {
          if (pv.col_boundtype == HighsBoundType::kUpper
                  ? localdom.col_upper_[pv.primal_col] <= pv.col_boundval
                  : localdom.col_lower_[pv.primal_col] >= pv.col_boundval)
            continue;
        }
        best_lam = pv.dual_col;
        best_is_row = pv.is_row;
        best_dual_point = pv.dual;
        if (pv.is_row) {
          best_row = pv.row;
          best_row_boundval = pv.row_boundval;
          best_row_boundtype = pv.row_boundtype;
          best_row_point = pv.row_activity;
        } else {
          best_s = pv.primal_col;
          best_primal_point = pv.col_value;
          best_col_boundval = pv.col_boundval;
          best_col_boundtype = pv.col_boundtype;
        }
        break;
      }
      // DIAGNOSTIC ONLY (HBS_BRANCH_TRACE): one line per complementarity
      // branching decision -- which dual column was picked and at what depth.
      {
        static const bool btrace = std::getenv("HBS_BRANCH_TRACE") != nullptr;
        if (btrace)
          fprintf(stderr, "[btrace] depth=%d lam=%d s=%d row=%d score=%g\n",
                  (int)localdom.getBranchDepth(), (int)best_lam, (int)best_s,
                  best_is_row ? (int)best_row : -1, best_score);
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
        currnode.other_child_lb = childLb;
      }
    }
  }

  if (currnode.branchingdecision.column == -1) {
    // Gated on inheuristic: only CLNS's effort clamp is meant to produce
    // this, but nothing STRUCTURALLY stops a kInterrupt reaching the tree's
    // own lpsolver -- root-LP racing installs a kCallbackSimplexInterrupt on
    // it (HighsLpRelaxation.cpp:2349) and a lane win leaves that status
    // behind.  Closing a node as infeasible on a stale interrupt would
    // discard a subtree, so the tree search must never take this path.
    if (inheuristic &&
        lp->getLpSolver().getModelStatus() == HighsModelStatus::kInterrupt) {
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
    if (lp->getStatus() == HighsLpRelaxation::Status::kOptimal) {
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
      // supplies a real disjunction instead.  See review_backlog_2026_09.md
      // 2.4.)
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
    // ... and the node's ROW bounds.  A row-active complementarity branching
    // pins a model row, and loadModel() copies the model's bounds, so without
    // this the fresh LP is a RELAXATION of the node being re-evaluated:
    // evaluateNode() calls flushDomain(localdom), but changedrows_ was already
    // consumed by the earlier flush, so nothing replays the pin.  The bound
    // direction is safe, but currnode.lower_bound, the estimate and any
    // pseudocost observation would then describe a different node.
    // Same NOT OBSERVED caveat as the prune above -- this block was reached
    // zero times on 45 curated instances.
    if (mipsolver.numRow() > 0 &&
        (HighsInt)localdom.row_lower_.size() >= mipsolver.numRow())
      lpCopy.getLpSolver().changeRowsBounds(0, mipsolver.numRow() - 1,
                                            localdom.row_lower_.data(),
                                            localdom.row_upper_.data());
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

  return NodeResult::kBranched;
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
        nodestack.pop_back();
        localdom.backtrackToGlobal();
        lp->flushDomain(localdom);
        if (recoverBasis) lp->recoverBasis();
        return false;
      }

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
        nodestack.pop_back();
        localdom.backtrackToGlobal();
        lp->flushDomain(localdom);
        lp->recoverBasis();
        return false;
      }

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
  if (complFlip) {
    // CONTRACT: the second child of a complementarity branch fixes the
    // sibling (dual) variable -- NEVER the integer-complement flip below,
    // which would turn (s = 0 OR lambda = 0) into (s <= 0 OR s >= 1) on a
    // continuous column and silently lose every solution with s in (0,1).
    // (bug history: docs/propagation_hardening.md)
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
    // The terminal footer / tree chart would otherwise wait for the dive to
    // end (printDisplayLine runs between dives): one dive on
    // rndgraph-80_3-3-3_002 took 15 s.  Serial search only -- under the
    // parallel tree only the main thread may read the global state.
    if (!mipsolver.submip && !mipsolver.mipdata_->parallelLockActive())
      mipsolver.mipdata_->publishTreeSnapshot(kSolutionSourceNone, nnodes);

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
    // The worker's own copy, tightened by whatever another worker has
    // published since the last pause -- asynchronous tree search only; the
    // barrier loop prunes against its own copy (async_limits_live_).
    if (!mipsolver.mipdata_->async_limits_live_) return mipworker.upper_limit;
    return std::min(mipworker.upper_limit,
                    mipsolver.mipdata_->async_upper_limit_.load(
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
                    mipsolver.mipdata_->async_optimality_limit_.load(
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
