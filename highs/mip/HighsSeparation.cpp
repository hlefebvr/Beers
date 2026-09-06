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
#include "mip/HighsComplementarityCuts.h"
#include "mip/HighsSdProjectedCuts.h"
#include "mip/HighsSdCapBoundCuts.h"

// TEMPORARY INSTRUMENTATION (HBS_DEPTHSTAT=1): where in the tree do node
// separation rounds happen, and where do they actually lift the node LP
// bound?  Bucketed by log2(depth).  Counts main-solve node rounds only.
namespace {
int depthBucket(HighsInt d) {
  if (d <= 0) return 0;
  int b = 1;
  while ((HighsInt{1} << b) <= d && b < 12) ++b;
  return b;  // 1 -> depth 1, 2 -> 2..3, 3 -> 4..7, ...
}
const char* const kDepthBucketName[13] = {
    "0",      "1",       "2-3",     "4-7",     "8-15",    "16-31", "32-63",
    "64-127", "128-255", "256-511", "512-1k",  "1k-2k",   "2k+"};
struct DepthStat {
  const bool enabled = std::getenv("HBS_DEPTHSTAT") != nullptr;
  std::atomic<long> rounds[13];
  std::atomic<long> improving[13];
  std::atomic<long> maxdepth{0};
  // Round-loop shape: how many separate() calls, how many of them ran more
  // than one separationRound, and how many local cuts / local-cut re-solves
  // / local-cut cutoffs happened.
  std::atomic<long> calls{0}, multi{0}, looprounds{0};
  std::atomic<long> localcuts{0}, localresolves{0}, localcutoffs{0};
  DepthStat() {
    for (int i = 0; i < 13; ++i) {
      rounds[i].store(0);
      improving[i].store(0);
    }
  }
  ~DepthStat() {
    if (!enabled) return;
    long tr = 0, ti = 0;
    for (int i = 0; i < 13; ++i) {
      tr += rounds[i].load();
      ti += improving[i].load();
    }
    std::fprintf(stderr,
                 "[depthstat-round] node sepa rounds %ld, bound-improving %ld "
                 "(%.1f%%), maxdepth %ld\n",
                 tr, ti, tr ? 100.0 * ti / tr : 0.0, maxdepth.load());
    const long c = calls.load();
    std::fprintf(stderr,
                 "[depthstat-loop] separate() calls %ld, loop rounds %ld "
                 "(%.3f/call), multi-round calls %ld (%.1f%%); local cuts %ld "
                 "in %ld re-solves, %ld cut off the node\n",
                 c, looprounds.load(), c ? double(looprounds.load()) / c : 0.0,
                 multi.load(), c ? 100.0 * multi.load() / c : 0.0,
                 localcuts.load(), localresolves.load(), localcutoffs.load());
    for (int i = 0; i < 13; ++i) {
      const long r = rounds[i].load();
      if (!r) continue;
      std::fprintf(stderr,
                   "[depthstat-round]   d=%-8s rounds %8ld (%5.1f%%) improving "
                   "%8ld (%5.1f%%)\n",
                   kDepthBucketName[i], r, 100.0 * r / std::max(1L, tr),
                   improving[i].load(), 100.0 * improving[i].load() / r);
    }
  }
};
DepthStat dstat;
}  // namespace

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
  // z-free strong-duality projected cuts: active when a template is present
  // (installed by the wrapper's lazy-SD mode).  Self-gates by violation.
  // Both surviving forms run WITH presolve on: remapSdTemplate keeps the
  // mapped column-list template current through the affine postsolve map,
  // and the row-carried one is maintained inside presolve itself.
  // An aggregate_root template is pure bookkeeping for the one-shot root
  // EF-LP aggregation (HighsSdRootAggregate); arming the separator on top
  // of the aggregated row measured harmful (docs/sd_aggregation.md).
  if (!mipsolver.orig_model_->bilevel_.sd_template.links.empty() &&
      !mipsolver.orig_model_->bilevel_.sd_template.aggregate_root)
    separators.emplace_back(new HighsSdProjectedCuts(mipsolver));
  // Lazy capacity-bound tightening of the exact-SD McCormick rows: fires
  // only once an incumbent exists and re-fires on each improvement, so it
  // is inert until the primal side delivers. Self-gating on the published
  // link data, which the bilevel wrapper fills only under
  // HBS_SD_CAPBOUND_LAZY.
  if (!mipsolver.model_->bilevel_.sd_capbound.links.empty())
    separators.emplace_back(new HighsSdCapBoundCuts(mipsolver, mipworker));

  // Publish the node-depth slot to every separator (see HighsSeparator).
  for (const std::unique_ptr<HighsSeparator>& sep : separators)
    sep->setNodeDepthPtr(&cur_node_depth_);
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
    // Sub-family split, for separators that mix cut families (see
    // HighsSeparator::cutBreakdown).
    for (const auto& sub : sep->cutBreakdown())
      mipdata->sepa_cut_breakdown[sep->getName()][sub.first] += sub.second;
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
    if (dstat.enabled && !lp->getMipSolver().submip) {
      const int b = depthBucket(cur_node_depth_);
      ++dstat.rounds[b];
      if (improved) ++dstat.improving[b];
      long m = dstat.maxdepth.load();
      while (cur_node_depth_ > m &&
             !dstat.maxdepth.compare_exchange_weak(m, cur_node_depth_)) {
      }
    }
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

  // Node-local cuts bypass the cut pool: HighsComplementarityCuts and
  // HighsSdProjectedCuts deliver them straight into the LP matrix through
  // HighsLpRelaxation::addLocalCut, which appends the row and sets
  // status = kNotSet but does NOT re-optimize.  cutset is filled only from
  // the cut pools below, so cutset.numCuts() can never see them -- without
  // the delta taken here the round would return ncuts = 0 for a round that
  // produced cuts, the `if (cutset.numCuts() > 0)` re-solve below would not
  // fire, and the cut-usefulness detector would compare the node bound
  // against itself.
  // Within one round the delta is exactly "local cuts added": performAging
  // and removeObsoleteRows skip kLocal rows and removeLocalCutsAfter is
  // only called from HighsSearch backtracking, so the count is monotone
  // here.  It is identically zero for every non-bilevel separator (those
  // two are the only addLocalCut callers in the tree).
  const HighsInt nlocal_before = lp->numLocalCutRows();

  for (const std::unique_ptr<HighsSeparator>& separator : separators) {
    separator->run(*lp, lpAggregator, transLp, mipworker_.getCutPool());
    if (mipworker_.getGlobalDomain().infeasible()) {
      status = HighsLpRelaxation::Status::kInfeasible;
      recordCutRound(/*forceImproved=*/true);
      return 0;
    }
  }

  const HighsInt nlocal_added = lp->numLocalCutRows() - nlocal_before;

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

  // Node-local-cut accounting mode (HBS_LOCALCUT_ROUND, default 1):
  //   0 = legacy: local cuts are invisible to both the round loop and the
  //       cut-usefulness detector (the bug -- kept for A/B only)
  //   1 = re-solve for local cuts AND count them in ncuts, so a round that
  //       only produced local cuts can continue the round loop  [DEFAULT]
  //   2 = re-solve for local cuts but do NOT count them: the node bound and
  //       the detector see the truth, the round loop keeps its old
  //       termination behaviour.  Diagnostic -- it isolates the re-solve
  //       from the extra rounds, and measures neutral (geo wall 1.002 on
  //       154 curated instances) while mode 1 measures 0.991.
  // Counting local cuts WITHOUT the re-solve is not offered: the round loop
  // would spin re-separating an unchanged LP solution.
  static const int localcut_mode = [] {
    const char* p = std::getenv("HBS_LOCALCUT_ROUND");
    return p ? std::atoi(p) : 1;
  }();

  bool local_infeasible = false;
  if (cutset.numCuts() > 0) {
    ncuts += cutset.numCuts();
    if (localcut_mode == 1) ncuts += nlocal_added;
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
  } else if (nlocal_added > 0 && localcut_mode != 0 &&
             lp->getStatus() == HighsLpRelaxation::Status::kNotSet) {
    // The round's only output was node-local rows.  They sit in the LP
    // matrix unpriced (addLocalCut invalidated the status without
    // re-optimizing), so the node bound below is stale and recordCutRound
    // would be measuring the pre-cut objective against itself.  Price them.
    // No performAging here: no pool row was added, and the aging epoch
    // counter drives pool-row deletion cadence, which must not be perturbed.
    if (localcut_mode == 1) ncuts += nlocal_added;
    status = lp->resolveLp(&propdomain);
    local_infeasible = status == HighsLpRelaxation::Status::kInfeasible;
    if (dstat.enabled && !lp->getMipSolver().submip) {
      ++dstat.localresolves;
      if (local_infeasible) ++dstat.localcutoffs;
    }
  }
  if (dstat.enabled && !lp->getMipSolver().submip && nlocal_added > 0)
    dstat.localcuts += nlocal_added;

  recordCutRound(/*forceImproved=*/local_infeasible);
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
