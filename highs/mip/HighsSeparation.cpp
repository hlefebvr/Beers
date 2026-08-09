/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include <cstdio>
#include <cstdlib>
#include "mip/HighsSeparation.h"

#include <algorithm>
#include <cassert>
#include <queue>

#include "mip/HighsCliqueTable.h"
#include "mip/HighsDomain.h"
#include "mip/HighsImplications.h"
#include "mip/HighsLpAggregator.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsModkSeparator.h"
#include "mip/HighsPathSeparator.h"
#include "mip/HighsTableauSeparator.h"
#include "mip/HighsTransformedLp.h"
#include "mip/HighsComplementarityCuts.h"
#include "mip/HighsProductMcCormickCuts.h"
#include "mip/HighsSdProjectedCuts.h"
#include "mip/HighsSdCapBoundCuts.h"

HighsSeparation::HighsSeparation(HighsMipWorker& mipworker)
    : mipworker_(mipworker) {
  /*
  if (mipworker.mipsolver_.profiling_->mip_) {
    implBoundClock =
        mipworker.mipsolver_.profiling_->getSepaClockIndex(kImplboundSepaString);
    cliqueClock =
        mipworker.mipsolver_.profiling_->getSepaClockIndex(kCliqueSepaString);
  }
  */
  implBoundClock = 990;
  cliqueClock = 991;
  const HighsMipSolver& mipsolver = mipworker.getMipSolver();
  // With complementarity pairs, the intersection/Balas cuts are the only
  // separator that knows about the disjunctions; the generic MIP separators
  // target integrality structure that is absent (or subordinate) here and
  // only burn time, so they are not registered.
  const bool compl_mode = !mipsolver.model_->bilevel_.pairs.empty() ||
                          !mipsolver.model_->bilevel_.row_pairs.empty();
  if (!compl_mode) {
    separators.emplace_back(new HighsTableauSeparator(mipsolver));
    separators.emplace_back(new HighsPathSeparator(mipsolver));
    separators.emplace_back(new HighsModkSeparator(mipsolver));
  } else if (mipsolver.options_mip_->mip_complementarity_cuts &&
             mipsolver.options_mip_->mip_complementarity_cut_frequency > 0) {
    separators.emplace_back(new HighsComplementarityCuts(mipsolver));
  }
  // Lazy McCormick separation for registered bilinear product links: a
  // generic separator, independent of the complementarity machinery, that
  // fires only when links are present (the wrapper registers them for the
  // strong-duality z variables under the auto-SD lazy mode).
  if (!mipsolver.orig_model_->bilevel_.product.triples.empty())
    separators.emplace_back(new HighsProductMcCormickCuts(mipsolver));
  // z-free strong-duality projected cuts: active when a template is present
  // (installed by the wrapper's lazy-SD mode).  Self-gates by violation.
  // Both surviving forms run WITH presolve on: remapSdTemplate keeps the
  // mapped column-list template current through the affine postsolve map,
  // and the row-carried one is maintained inside presolve itself.
  if (!mipsolver.orig_model_->bilevel_.sd_template.links.empty())
    separators.emplace_back(new HighsSdProjectedCuts(mipsolver));
  // Lazy capacity-bound tightening of the exact-SD McCormick rows: fires
  // only once an incumbent exists and re-fires on each improvement, so it
  // is inert until the primal side delivers. Self-gating on the published
  // link data, which the bilevel wrapper fills only under
  // HBS_SD_CAPBOUND_LAZY.
  if (!mipsolver.model_->bilevel_.sd_capbound.links.empty())
    separators.emplace_back(new HighsSdCapBoundCuts(mipsolver, mipworker));
}

void HighsSeparation::flushCutStats() {
  // mipdata_ is reached through the (const) mip solver reference: the
  // unique_ptr does not propagate const, and the totals are shared state
  // guarded by their own mutex.
  HighsMipSolverData* mipdata = mipworker_.getMipSolver().mipdata_.get();
  if (mipdata == nullptr) return;
  std::lock_guard<std::mutex> guard(mipdata->sepa_cut_totals_mutex);
  for (const std::unique_ptr<HighsSeparator>& sep : separators) {
    auto& total = mipdata->sepa_cut_totals[sep->getName()];
    total.first += sep->getNumCutsFound();
    total.second += sep->getNumCalls();
    sep->resetStats();
  }
}

HighsSeparation::~HighsSeparation() { flushCutStats(); }

HighsInt HighsSeparation::separationRound(HighsDomain& propdomain,
                                          HighsLpRelaxation::Status& status) {
  const HighsSolution& sol = lp->getLpSolver().getSolution();

  HighsMipSolverData& mipdata = *lp->getMipSolver().mipdata_;

  auto propagateAndResolve = [&]() {
    if (propdomain.infeasible() || mipworker_.getGlobalDomain().infeasible()) {
      status = HighsLpRelaxation::Status::kInfeasible;
      propdomain.clearChangedCols();
      return -1;
    }

    propdomain.propagate();
    if (propdomain.infeasible()) {
      status = HighsLpRelaxation::Status::kInfeasible;
      propdomain.clearChangedCols();
      return -1;
    }

    // only modify cliquetable for master worker.
    if (&propdomain == &mipdata.getDomain())
      mipdata.cliquetable.cleanupFixed(mipdata.getDomain());

    if (mipworker_.getGlobalDomain().infeasible()) {
      status = HighsLpRelaxation::Status::kInfeasible;
      propdomain.clearChangedCols();
      return -1;
    }

    int numBoundChgs = (int)propdomain.getChangedCols().size();

    while (!propdomain.getChangedCols().empty()) {
      lp->setObjectiveLimit(mipworker_.upper_limit);
      status = lp->resolveLp(&propdomain);
      if (!lp->scaledOptimal(status)) return -1;

      if (&propdomain == &mipdata.getDomain() &&
          lp->unscaledDualFeasible(status)) {
        mipdata.redcostfixing.addRootRedcost(
            mipdata.mipsolver, lp->getSolution().col_dual, lp->getObjective());
        mipdata.complementarityAddRootRedcost(*lp);
        if (mipworker_.upper_limit != kHighsInf) {
          mipdata.redcostfixing.propagateRootRedcost(mipdata.mipsolver);
          // Any bound changes join propdomain's changed columns, so the
          // enclosing loop re-solves the LP and re-tightens with the
          // fresh gap until the fixpoint
          mipdata.complementarityPropagateRootRedcost();
        }
      }
    }

    return numBoundChgs;
  };

  // Implied-bound and clique separation derive from integrality structure;
  // with complementarity pairs present they are switched off along with the
  // generic separators (only the complementarity cuts remain).
  const bool compl_mode =
      !lp->getMipSolver().model_->bilevel_.pairs.empty() ||
      !lp->getMipSolver().model_->bilevel_.row_pairs.empty();
  if (!compl_mode) {
    if (!mipdata.parallelLockActive())
      lp->getMipSolver().profiling_->start(implBoundClock);
    mipdata.implications.separateImpliedBounds(
        *lp, lp->getSolution().col_value, mipworker_.getCutPool(),
        mipdata.feastol, mipworker_.getGlobalDomain(),
        mipdata.parallelLockActive());
    if (!mipdata.parallelLockActive())
      lp->getMipSolver().profiling_->stop(implBoundClock);
  }


  HighsInt ncuts = 0;
  HighsInt numboundchgs = propagateAndResolve();
  if (numboundchgs == -1)
    return 0;
  else
    ncuts += numboundchgs;

  // Cut-usefulness detector (node separation, complementarity mode): remember the
  // node's LP bound before the cut round so we can tell at the end whether the
  // round actually lifted it. See recordCutRound() at the return below.
  const bool cutuse_measure =
      compl_mode && mipdata.num_nodes != 0 && lp->scaledOptimal(lp->getStatus());
  const double cutuse_obj_before =
      cutuse_measure ? lp->getObjective() : -kHighsInf;
  auto recordCutRound = [&](bool forceImproved) {
    if (!cutuse_measure) return;
    static const HighsInt window = [] {
      const char* p = std::getenv("HBS_CUTUSE_WINDOW");
      return p ? std::max(1, std::atoi(p)) : 50;
    }();
    static const double minfrac = [] {
      const char* p = std::getenv("HBS_CUTUSE_MINFRAC");
      return p ? std::atof(p) : 0.15;
    }();
    const double tol =
        100.0 * mipdata.feastol * std::max(1.0, std::fabs(cutuse_obj_before));
    const bool improved =
        forceImproved || (lp->scaledOptimal(lp->getStatus()) &&
                          lp->getObjective() - cutuse_obj_before > tol);
    const HighsInt r = ++mipdata.cutuse_rounds_;
    if (improved) ++mipdata.cutuse_improving_;
    if (mipdata.cutuse_phase_.load(std::memory_order_relaxed) == 0 &&
        r >= window) {
      const int decision =
          mipdata.cutuse_improving_.load() < minfrac * r ? 2 : 1;
      int expected = 0;
      mipdata.cutuse_phase_.compare_exchange_strong(expected, decision);
    }
  };

  if (!compl_mode) {
    if (!mipdata.parallelLockActive())
      lp->getMipSolver().profiling_->start(cliqueClock);
    mipdata.cliquetable.separateCliques(
        lp->getMipSolver(), sol.col_value, mipworker_.getCutPool(),
        mipdata.feastol,
        mipdata.parallelLockActive() ? mipworker_.randgen
                                     : mipdata.cliquetable.getRandgen(),
        mipdata.parallelLockActive()
            ? mipworker_.getNumNeighbourhoodQueries()
            : mipdata.cliquetable.getNumNeighbourhoodQueries());
    if (!mipdata.parallelLockActive())
      lp->getMipSolver().profiling_->stop(cliqueClock);

    numboundchgs = propagateAndResolve();
    if (numboundchgs == -1)
      return 0;
    else
      ncuts += numboundchgs;
  }

  if (&propdomain != &mipworker_.getGlobalDomain())
    lp->computeBasicDegenerateDuals(
        mipdata.feastol, propdomain, mipworker_.getGlobalDomain(),
        mipworker_.getConflictPool(), mipworker_.getPseudocost(), true);

  HighsTransformedLp transLp(*lp, mipdata.implications,
                             mipworker_.getGlobalDomain());
  if (mipworker_.getGlobalDomain().infeasible()) {
    status = HighsLpRelaxation::Status::kInfeasible;
    recordCutRound(/*forceImproved=*/true);
    return 0;
  }
  HighsLpAggregator lpAggregator(*lp);

  for (const std::unique_ptr<HighsSeparator>& separator : separators) {
    separator->run(*lp, lpAggregator, transLp, mipworker_.getCutPool());
    if (mipworker_.getGlobalDomain().infeasible()) {
      status = HighsLpRelaxation::Status::kInfeasible;
      recordCutRound(/*forceImproved=*/true);
      return 0;
    }
  }

  numboundchgs = propagateAndResolve();
  if (numboundchgs == -1) {
    recordCutRound(/*forceImproved=*/true);
    return 0;
  } else
    ncuts += numboundchgs;

  mipworker_.getCutPool().separate(sol.col_value, propdomain, cutset,
                                   mipdata.feastol, mipdata.cutpools);
  // Also separate the global cut pool
  if (&mipworker_.getCutPool() != &mipdata.getCutPool()) {
    mipdata.getCutPool().separate(sol.col_value, propdomain, cutset,
                                  mipdata.feastol, mipdata.cutpools, true);
  }

  if (cutset.numCuts() > 0) {
    ncuts += cutset.numCuts();
    lp->addCuts(cutset);
    status = lp->resolveLp(&propdomain);
    lp->performAging(true);

    // only for the master domain.
    if (&propdomain == &mipdata.getDomain() &&
        lp->unscaledDualFeasible(status)) {
      mipdata.redcostfixing.addRootRedcost(
          mipdata.mipsolver, lp->getSolution().col_dual, lp->getObjective());
      mipdata.complementarityAddRootRedcost(*lp);
      if (mipdata.upper_limit != kHighsInf) {
        mipdata.redcostfixing.propagateRootRedcost(mipdata.mipsolver);
        mipdata.complementarityPropagateRootRedcost();
      }
    }
  }

  recordCutRound(/*forceImproved=*/false);
  return ncuts;
}

/// Check whether the current LP solution has any violated complementarity
/// pair: both members > feastol.  Covers column pairs (s_i, λ_i) and row
/// pairs (row_i, λ_i), where the row member is the residual of the
/// inequality row.
static bool hasViolatedComplementarityPair(const HighsMipSolver& mipsolver,
                                           const HighsLpRelaxation& lp) {
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver.model_->bilevel_.row_pairs;
  if (pairs.empty() && row_pairs.empty()) return false;
  const HighsSolution& sol = lp.getLpSolver().getSolution();
  const double feastol = mipsolver.mipdata_->feastol;
  for (const auto& pair : pairs) {
    // s side violated when its RESIDUAL from the pair's reference bound is
    // positive (== value for the historic lower-side-at-zero pairs)
    const double s_res = pair.at_upper
                             ? pair.bound_val - sol.col_value[pair.first]
                             : sol.col_value[pair.first] - pair.bound_val;
    if (s_res > feastol && sol.col_value[pair.second] > feastol) return true;
  }
  const HighsLp& lplp = lp.getLpSolver().getLp();
  if ((HighsInt)sol.row_value.size() == lplp.num_row_) {
    for (const auto& pair : row_pairs) {
      if (pair.first < 0 || pair.first >= lplp.num_row_) continue;
      if (sol.col_value[pair.second] <= feastol) continue;
      // row residual from the pair's stored reference bound (a row pinned
      // active by branching has its activity forced there, so res ~ 0 --
      // the verdict the old bound-structure reading produced via its
      // nearest-side arm)
      const double act = sol.row_value[pair.first];
      const double res = pair.at_upper ? pair.bound_val - act
                                       : act - pair.bound_val;
      if (res > feastol) return true;
    }
  }
  return false;
}

void HighsSeparation::separate(HighsDomain& propdomain) {
  HighsLpRelaxation::Status status = lp->getStatus();
  const HighsMipSolver& mipsolver = lp->getMipSolver();

  // Determine whether to run separation:
  //  (a) standard MIP case: fractional integer variables exist, OR
  //  (b) complementarity case: the LP is optimal but some pair (s_i, λ_i) has
  //      both components strictly positive (violated complementarity).
  const bool hasFractional = !lp->getFractionalIntegers().empty();
  const bool hasCompl = lp->scaledOptimal(status) &&
                        hasViolatedComplementarityPair(mipsolver, *lp);

  if (lp->scaledOptimal(status) && (hasFractional || hasCompl)) {
    // double firstobj = lp->getObjective();
    double firstobj = mipsolver.mipdata_->rootlpsolobj;

    while (lp->getObjective() < mipworker_.optimality_limit) {
      double lastobj = lp->getObjective();

      int64_t nlpiters = -lp->getNumLpIterations();
      HighsInt ncuts = separationRound(propdomain, status);
      nlpiters += lp->getNumLpIterations();

      if (mipsolver.mipdata_->parallelLockActive()) {
        mipworker_.getSepaLpIterations() += nlpiters;
      } else {
        mipsolver.mipdata_->sepa_lp_iterations += nlpiters;
        mipsolver.mipdata_->total_lp_iterations += nlpiters;
      }

      // printf("separated %" HIGHSINT_FORMAT " cuts\n", ncuts);

      // printf(
      //     "separation round %" HIGHSINT_FORMAT " at node %" HIGHSINT_FORMAT "
      //     added %" HIGHSINT_FORMAT " cuts objective changed " "from %g to %g,
      //     first obj is %g\n", nrounds, (HighsInt)nnodes, ncuts, lastobj,
      //     lp->getObjective(), firstobj);
      if (ncuts == 0 || !lp->scaledOptimal(status)) break;

      // For the standard MIP case, we stop if no fractional integers remain.
      // For the complementarity-only case, re-check violation.
      if (hasFractional && lp->getFractionalIntegers().empty()) break;
      if (!hasFractional && !hasViolatedComplementarityPair(mipsolver, *lp))
        break;

      // if the objective improved considerably we continue
      if ((lp->getObjective() - firstobj) <=
          std::max((lastobj - firstobj), mipsolver.mipdata_->feastol) * 1.01)
        break;
    }

    // printf("done separating\n");
  } else {
    // printf("no separation, just aging. status: %" HIGHSINT_FORMAT "\n",
    //        (HighsInt)status);
    lp->performAging(true);

    mipworker_.getCutPool().performAging();
  }
}
