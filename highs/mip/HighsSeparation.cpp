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
#include "mip/HighsSupervalidCuts.h"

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
  const bool compl_mode = !mipsolver.model_->complementarity_pairs_.empty() ||
                          !mipsolver.model_->complementarity_row_pairs_.empty();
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
  if (!mipsolver.model_->product_triples_.empty())
    separators.emplace_back(new HighsProductMcCormickCuts(mipsolver));
  // z-free strong-duality projected cuts: active when a template is present
  // (installed by the wrapper's lazy-SD mode).  Self-gates by violation.
  // Default (mapped) and row-carried templates run WITH presolve on --
  // remapSdTemplate keeps the presolved-space template current; the legacy
  // column-list variant (HBS_LAZY_SD=5) lives on orig_model_ and requires
  // presolve off (the separator guards with num_col equality).
  if (!mipsolver.orig_model_->sd_template_.links.empty())
    separators.emplace_back(new HighsSdProjectedCuts(mipsolver));
  // Supervalid interdiction inequalities.  Self-gating: the bilevel wrapper
  // publishes cap pairs only after checking the structural conditions, the
  // zero-sum certificate, and that an accepted solution carries an OPTIMAL
  // follower response -- so an empty vector means "not applicable here".
  // Registering the pairs also forces presolve off, so model_ and orig_model_
  // share a column space and the stored indices stay valid.
  if (!mipsolver.model_->bilevel_.supervalid_cap_pairs.empty())
    separators.emplace_back(new HighsSupervalidCuts(mipsolver));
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
      !lp->getMipSolver().model_->complementarity_pairs_.empty() ||
      !lp->getMipSolver().model_->complementarity_row_pairs_.empty();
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
  const auto& pairs = mipsolver.model_->complementarity_pairs_;
  const auto& row_pairs = mipsolver.model_->complementarity_row_pairs_;
  if (pairs.empty() && row_pairs.empty()) return false;
  const HighsSolution& sol = lp.getLpSolver().getSolution();
  const double feastol = mipsolver.mipdata_->feastol;
  for (const auto& [col_s, col_l] : pairs)
    if (sol.col_value[col_s] > feastol && sol.col_value[col_l] > feastol)
      return true;
  const HighsLp& lplp = lp.getLpSolver().getLp();
  if ((HighsInt)sol.row_value.size() == lplp.num_row_) {
    for (const auto& [row, col_l] : row_pairs) {
      if (row < 0 || row >= lplp.num_row_) continue;
      if (sol.col_value[col_l] <= feastol) continue;
      const double rl = lplp.row_lower_[row];
      const double ru = lplp.row_upper_[row];
      const double act = sol.row_value[row];
      const double res = rl <= -kHighsInf
                             ? ru - act
                             : (ru >= kHighsInf ? act - rl
                                                : std::min(ru - act, act - rl));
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
