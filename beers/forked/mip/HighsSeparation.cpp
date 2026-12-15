/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/mip/HighsSeparation.cpp; modified for Beers.
#include <cstdio>
#include <cstdlib>
#include "mip/HighsSeparation.h"

#include <algorithm>
#include <atomic>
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
#include "beers/mip/ComplementarityCuts.h"
#include "beers/mip/SdCapBoundCuts.h"
#include "beers/mip/SeparationHelpers.h"

using namespace beers::mip;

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
  //
  // Under the exact strong-duality rows of a leader whose linking columns
  // are binary, declared or implied (BilevelAnnotations::sd_exact_rows),
  // the integrality structure is the formulation, so the generic separators
  // are registered next to the complementarity cuts.  A generic cut is derived from the model rows,
  // the integrality of the integer columns and globally valid bounds
  // (HighsLpRelaxation::slackLower/slackUpper read the global domain's row
  // bounds), so it holds at every point of the row model and with that at
  // every point of the pair model.
  const bool compl_mode = !mipsolver.model_->bilevel_.pairs.empty() ||
                          !mipsolver.model_->bilevel_.row_pairs.empty();
  if (genericSeparation(mipsolver)) {
    separators.emplace_back(new HighsTableauSeparator(mipsolver));
    separators.emplace_back(new HighsPathSeparator(mipsolver));
    separators.emplace_back(new HighsModkSeparator(mipsolver));
  }
  if (compl_mode &&
      beers::core::compl_cuts_enabled(*mipsolver.options_mip_) &&
      mipsolver.options_mip_->bilevel_complementarity_cut_frequency > 0) {
    separators.emplace_back(new ComplementarityCuts(mipsolver));
  }
  // Lazy capacity-bound tightening of the exact-SD McCormick rows: fires
  // only once an incumbent exists and re-fires on each improvement, so it
  // is inert until the primal side delivers. Self-gating on the published
  // link data, which the bilevel wrapper fills only under
  // bilevel_sd_capacity_bounds.
  if (!mipsolver.model_->bilevel_.sd_capbound.links.empty())
    separators.emplace_back(new SdCapBoundCuts(mipsolver, mipworker));

  // Publish the node-depth slot to every separator (see HighsSeparator).
  for (const std::unique_ptr<HighsSeparator>& sep : separators)
    sep->setNodeDepthPtr(&cur_node_depth_);
}

HighsInt HighsSeparation::separationRound(HighsDomain& propdomain,
                                          HighsLpRelaxation::Status& status) {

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
  // Under the exact strong-duality rows both run again (see the
  // constructor).
  const bool compl_mode =
      !lp->getMipSolver().model_->bilevel_.pairs.empty() ||
      !lp->getMipSolver().model_->bilevel_.row_pairs.empty();
  const bool generic_sepa = genericSeparation(lp->getMipSolver());
  if (generic_sepa) {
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
  // round actually lifted it. See recordCutRound() at the return below.  The
  // option bilevel_cut_use_detector=off never measures, so the phase stays
  // undecided (0) and node cuts are never stopped.
  const bool cutuse_measure =
      mipdata.mipsolver.options_mip_->bilevel_cut_use_detector && compl_mode &&
      mipdata.num_nodes != 0 && lp->scaledOptimal(lp->getStatus());
  const double cutuse_obj_before =
      cutuse_measure ? lp->getObjective() : -kHighsInf;
  auto recordCutRound = [&](bool forceImproved) {
    if (!cutuse_measure) return;
    // The detector decides after this many rounds: node cuts stop when
    // fewer than this fraction of them lifted the bound.
    const HighsInt window = 50;
    const double minfrac = 0.15;
    const double tol =
        100.0 * mipdata.feastol * std::max(1.0, std::fabs(cutuse_obj_before));
    const bool improved =
        forceImproved || (lp->scaledOptimal(lp->getStatus()) &&
                          lp->getObjective() - cutuse_obj_before > tol);
    if (dstat.enabled && !lp->getMipSolver().submip) {
      const int b = depthBucket(cur_node_depth_);
      ++dstat.rounds[b];
      if (improved) ++dstat.improving[b];
      long m = dstat.maxdepth.load();
      while (cur_node_depth_ > m &&
             !dstat.maxdepth.compare_exchange_weak(m, cur_node_depth_)) {
      }
    }
    const HighsInt r = ++mipdata.cut_globalize_.cutuse_rounds_;
    if (improved) ++mipdata.cut_globalize_.cutuse_improving_;
    if (mipdata.cut_globalize_.cutuse_phase_.load(std::memory_order_relaxed) == 0 &&
        r >= window) {
      const int decision =
          mipdata.cut_globalize_.cutuse_improving_.load() < minfrac * r ? 2 : 1;
      int expected = 0;
      mipdata.cut_globalize_.cutuse_phase_.compare_exchange_strong(expected, decision);
    }
  };

  if (generic_sepa) {
    if (!mipdata.parallelLockActive())
      lp->getMipSolver().profiling_->start(cliqueClock);
    mipdata.cliquetable.separateCliques(
        lp->getMipSolver(), lp->colValues(), mipworker_.getCutPool(),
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
  HighsLpAggregator lpAggregator(*lp, mipworker_.getGlobalDomain());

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

  mipworker_.getCutPool().separate(lp->colValues(), propdomain, cutset,
                                   mipdata.feastol, mipdata.cutpools);
  // Also separate the global cut pool
  if (&mipworker_.getCutPool() != &mipdata.getCutPool()) {
    mipdata.getCutPool().separate(lp->colValues(), propdomain, cutset,
                                  mipdata.feastol, mipdata.cutpools, true);
  }

  // Every cut a separator produces goes through the cut pools, so
  // cutset.numCuts() is the whole story: a round that added nothing here
  // added nothing at all.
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

void HighsSeparation::separate(HighsDomain& propdomain) {
  HighsLpRelaxation::Status status = lp->getStatus();
  const HighsMipSolver& mipsolver = lp->getMipSolver();

  // Refresh the depth slot the separators read (HighsSeparator::nodeDepth).
  // getCurrentDepth() = nodestack.size() + depthoffset, i.e. the depth of
  // the node whose LP we are about to separate; it is a pure function of
  // the search path, so it is deterministic.
  cur_node_depth_ =
      (mipworker_.search_ptr_ && mipworker_.search_ptr_->hasNode())
          ? mipworker_.search_ptr_->getCurrentDepth()
          : HighsInt{0};

  // Determine whether to run separation:
  //  (a) standard MIP case: fractional integer variables exist, OR
  //  (b) complementarity case: the LP is optimal but some pair (s_i, λ_i) has
  //      both components strictly positive (violated complementarity).
  const bool hasFractional = !lp->getFractionalIntegers().empty();
  const bool hasCompl =
      lp->scaledOptimal(status) &&
      mipsolver.mipdata_->hasViolatedComplementarityPair(*lp);

  const bool dstat_on = dstat.enabled && !mipsolver.submip;
  long dstat_loop_rounds = 0;

  if (lp->scaledOptimal(status) && (hasFractional || hasCompl)) {
    // double firstobj = lp->getObjective();
    double firstobj = mipsolver.mipdata_->rootlpsolobj;

    while (lp->getObjective() < mipworker_.optimality_limit) {
      ++dstat_loop_rounds;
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
      if (!hasFractional &&
          !mipsolver.mipdata_->hasViolatedComplementarityPair(*lp))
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

  if (dstat_on) {
    ++dstat.calls;
    dstat.looprounds += dstat_loop_rounds;
    if (dstat_loop_rounds > 1) ++dstat.multi;
  }
}
