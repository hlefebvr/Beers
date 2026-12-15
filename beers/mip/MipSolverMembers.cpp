/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipSolver written for Beers: the run banner, the solve
// diagnostics, the complementarity check of the final solution in the
// original space, and the unbounded-or-infeasible decision; and the free
// helpers of beers/mip/MipSolverHelpers.h.  The forked
// beers/forked/mip/HighsMipSolver.cpp keeps the upstream members.
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <iomanip>
#include <iostream>
#include <memory>
#include <mutex>
#include <numeric>
#include <sstream>
#include <thread>

#include "beers/util/det_effort.hpp"
#include "beers/util/env_flag.hpp"
#include "beers/util/log_layout.hpp"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "beers/mip/ComplementarityBranching.h"
#include "beers/mip/ComplementarityPairCheck.h"
#include "beers/mip/MipSolverHelpers.h"
#include "beers/mip/TreeSearchDriver.h"
#include "beers/util/MemoryProbe.h"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsModelUtils.h"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsDomain.h"
#include "mip/HighsImplications.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsSearch.h"
#include "mip/HighsSeparation.h"
#include "mip/MipTimer.h"
#include "presolve/HPresolve.h"
#include "presolve/HighsPostsolveStack.h"
#include "presolve/PresolveComponent.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"

using namespace beers::mip;

using std::fabs;

// One-time summary of the parallel configuration (before the restart loop).
// Raw tuning dump: -V only (beers_verbose()). The default view gets the wrapper's
// structured banner instead.
void HighsMipSolver::reportRunBanner() {
  // Honor output_flag: this dump goes to raw std::cout (it predates the
  // logging plumbing), so a silenced solve must skip it here -- the one
  // gate log_options would otherwise have applied (Appendix A residue).
  if (submip || !options_mip_->output_flag ||
      !beers::util::beers_verbose())
    return;
  const int nthreads = highs::parallel::num_threads();
  const bool has_pairs = !model_->bilevel_.pairs.empty() ||
                         !model_->bilevel_.row_pairs.empty();
  const bool tree_on = getMaxNumWorkers() > 1;
  // The loop TreeSearchDriver selects.
  const bool tree_async = tree_on && has_pairs;
  std::cout << "[parallel] threads=" << nthreads
            << "  tree-search=" << (tree_on ? "on" : "off");
  if (tree_on) std::cout << (tree_async ? " (async)" : " (barrier)");
  std::cout << '\n';

  // Full effective configuration: the feature controls (options), then the
  // tree and cut settings.
  {
    std::cout << "[config] features";
    for (const auto& c : beers::core::feature_controls())
      std::cout << " " << c.name << "="
                << beers::core::feature_control_value(*options_mip_, c);
    std::cout << "\n";
  }
  std::cout << "[config] max-workers=" << getNumTreeWorkers() << "\n";
  std::cout << "[config] cuts compl="
            << beers::core::compl_cuts_enabled(*options_mip_)
            << " root="
            << beers::core::compl_root_cuts_lane(*options_mip_)
            << " node="
            << beers::core::compl_node_cuts_lane(*options_mip_)
            << " policy=" << complementarityBranchingPolicyName(*options_mip_)
            << " point=" << complementarityBranchingPointName(*options_mip_)
            << " freq=" << options_mip_->bilevel_complementarity_cut_frequency
            << " globalize="
            << options_mip_->bilevel_node_cut_globalization
            << " redcost="
            << options_mip_->bilevel_reduced_cost_tightening << "\n";
}

// Diagnostic and instrumentation reporting at the end of a solve: the
// per-worker busy/idle profile, the final
// per-separator cut totals flush, the BEERS_NODE_PROFILE breakdown, the
// BEERS_LAMBDA_CLEANUP_STATS line and the complementarity separator
// statistics.  Everything here is either env-gated or
// output_flag-gated; none of it affects the solution or the model status.
void HighsMipSolver::reportSolveDiagnostics() {
// Per-worker busy time / idleness (only meaningful when >1 worker ran).
if (!submip && options_mip_->output_flag &&
    mipdata_->counters_.worker_busy_time_.size() > 1) {
  double busiest = 0.0, total = 0.0;
  for (double b : mipdata_->counters_.worker_busy_time_) {
    busiest = std::max(busiest, b);
    total += b;
  }
  if (busiest > 0.0) {
    // std::cout from inside libbeers reaches the process's stdout whatever
    // the embedder set log_to_console / log_stream / the user log callback
    // to.  This block is not behind a BEERS_* gate (the [node-profile] one
    // below is), so it is on the default path and belongs in the log
    // stream.  Assembled into one string so the line stays atomic, and
    // emitted at kInfo, which carries no prefix -- the bytes are unchanged
    // for the default output_flag=true runs.
    std::ostringstream line;
    line << "[worker-profile] busiest=" << busiest << "s";
    for (size_t i = 0; i < mipdata_->counters_.worker_busy_time_.size(); ++i) {
      const double b = mipdata_->counters_.worker_busy_time_[i];
      line << "  w" << i << "=" << b << "s(idle "
           << (100.0 * (busiest - b) / busiest) << "%)";
    }
    line << "\n";
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s",
                 line.str().c_str());
  }
}
// Node points the parallel tree deferred to the heuristic hook
// (HighsMipSolverData::runDeferredNodeQueries); -V only.
if (!submip && options_mip_->output_flag && beers::util::beers_verbose()) {
  std::lock_guard<std::mutex> lk(mipdata_->user_solutions_.deferred_node_mx_);
  if (mipdata_->user_solutions_.deferred_node_buffered_ > 0)
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "[node-hook] deferred node points: buffered=%lld "
                 "evicted=%lld replayed=%lld discarded=%lld "
                 "unreplayed=%lld syncs=%lld max-per-sync=%lld\n",
                 (long long)mipdata_->user_solutions_.deferred_node_buffered_,
                 (long long)mipdata_->user_solutions_.deferred_node_evicted_,
                 (long long)mipdata_->user_solutions_.deferred_node_replayed_,
                 (long long)mipdata_->user_solutions_.deferred_node_discarded_,
                 (long long)mipdata_->user_solutions_.deferred_node_queries_.size(),
                 (long long)mipdata_->user_solutions_.deferred_node_syncs_,
                 (long long)mipdata_->user_solutions_.deferred_node_max_per_sync_);
}
// Final cut summary: how many cuts each separator family added (root
// separation + all workers).  Live worker separation objects are flushed
// here; the root-separation object flushed on destruction at the end of
// root evaluation.
if (!submip) {
  // Flush worker cut stats into sepa_cut_totals; the per-family counts are
  // reported in the solving report's "Cuts" section (see solvingReport).
  for (HighsMipWorker& worker : mipdata_->workers)
    if (worker.sepa_ptr_) worker.sepa_ptr_->flushCutStats();
}
// Raw std::cout as well: a silenced solve (a PADM block MIP, possibly on a
// lane thread) prints nothing (see reportRootTimingBlock).
if (!submip && options_mip_->output_flag && beers::util::beers_node_profile() &&
    mipdata_->counters_.node_eval_count_) {
  const double p = mipdata_->counters_.node_prop_time_;
  const double l = mipdata_->counters_.node_lp_time_;
  const int64_t n = mipdata_->counters_.node_eval_count_;
  const int64_t bc = mipdata_->counters_.node_prop_boundchg_;
  const int64_t inf = mipdata_->counters_.node_prop_infeas_;
  const int64_t lpc = mipdata_->counters_.node_lp_calls_;
  const int64_t lpi = mipdata_->counters_.node_lp_iters_;
  if (lpc) {
    std::cout << "[node-profile] LP-CALLS=" << lpc << "  " << (1e3 * l / lpc)
              << "ms/call  " << (double(lpi) / lpc) << " iters/call  "
              << (lpi ? 1e3 * l / lpi : 0.0) << "ms/iter  (calls/node="
              << (double(lpc) / n) << ")\n";
    const auto* h = mipdata_->counters_.node_lp_iter_hist_;
    std::cout << "[node-profile]   iters/call hist: 0=" << (100.0 * h[0] / lpc)
              << "% 1=" << (100.0 * h[1] / lpc) << "% 2=" << (100.0 * h[2] / lpc)
              << "% 3=" << (100.0 * h[3] / lpc) << "% 4-7=" << (100.0 * h[4] / lpc)
              << "% 8-15=" << (100.0 * h[5] / lpc) << "% 16-31="
              << (100.0 * h[6] / lpc) << "% 32+=" << (100.0 * h[7] / lpc) << "%\n";
    const double fl = mipdata_->counters_.node_lp_flush_time_;
    const double sv = mipdata_->counters_.node_lp_solve_time_;
    const double ex = l - fl - sv;
    std::cout << "[node-profile]   resolveLp split/call: flush="
              << (1e3 * fl / lpc) << "ms  solve(optimizeLp)=" << (1e3 * sv / lpc)
              << "ms  extract(rest)=" << (1e3 * ex / lpc) << "ms\n";
  }
  std::cout << "[node-profile] nodes=" << n << "  entry-propagate=" << p
            << "s (" << (1e3 * p / n) << "ms/node)  node-lp=" << l << "s ("
            << (1e3 * l / n) << "ms/node)  prop/lp="
            << (l > 0 ? p / l : 0.0) << "  yield: boundchg/node="
            << (double(bc) / n) << "  infeas-prune="
            << (100.0 * inf / n) << "% of nodes\n";
  {
    const double et = mipdata_->counters_.node_eval_total_time_;
    const double bt = mipdata_->counters_.node_branch_time_;
    const double inEvalResidual = et - l - p;  // bookkeeping inside eval
    std::cout << "[node-profile]   RESIDUAL split: eval-total=" << et << "s ("
              << (1e3 * et / n) << "ms/node)  of which lp=" << l
              << "s prop=" << p << "s in-eval-bookkeeping=" << inEvalResidual
              << "s (" << (1e3 * inEvalResidual / n) << "ms/node)\n";
    std::cout << "[node-profile]   RESIDUAL split: branch-total=" << bt
              << "s (" << (1e3 * bt / n)
              << "ms/node, incl strong-branch LPs + child open)\n";
    const double fl = mipdata_->counters_.node_flush_time_;
    const double pr = mipdata_->counters_.node_prelp_other_time_;
    const double postbk = inEvalResidual - fl - pr;  // storeBasis+estimate+aging+compl-check
    std::cout << "[node-profile]     in-eval-bookkeeping split: flushDomain+objlim="
              << fl << "s (" << (1e3 * fl / n)
              << "ms/node) symmetry+inference=" << pr << "s post-LP(store+estimate+aging+complchk)="
              << postbk << "s (" << (1e3 * postbk / n) << "ms/node)\n";
    const double cm = mipdata_->counters_.node_commit_time_;
    const double es = mipdata_->counters_.node_estimate_time_;
    std::cout << "[node-profile]       post-LP split: commitSolve(storeBasis+"
                 "performAging)="
              << cm << "s (" << (1e3 * cm / n)
              << "ms/node) estimate+getBasis=" << es << "s ("
              << (1e3 * es / n) << "ms/node) complchk+fracint+other="
              << (postbk - cm - es) << "s\n";
    const double rc = mipdata_->counters_.node_redcost_time_;
    std::cout << "[node-profile]       post-LP redcost-fixing block: time=" << rc
              << "s (" << (1e3 * rc / n) << "ms/node)  yield: boundchg/node="
              << (double(mipdata_->counters_.node_redcost_boundchg_) / n)
              << "  infeas-prune=" << mipdata_->counters_.node_redcost_infeas_
              << " nodes (" << (100.0 * mipdata_->counters_.node_redcost_infeas_ / n)
              << "%)\n";
    // Search-loop driver clocks (serial only): where the wall outside the
    // node LP goes. eval1 = the per-queue-node evaluateNode BEFORE the dive
    // (redundant re-solve of the freshly installed node); theDive = the
    // dive() loop (evaluateNode+branch chain); sepa = node cut separation +
    // storeBasis + basis-consistency; prune/plunge/heur as named.
    const double dq = mipdata_->counters_.drv_queue_time_;
    const double ds = mipdata_->counters_.drv_sepa_time_;
    const double dp = mipdata_->counters_.drv_prune_time_;
    const double dpl = mipdata_->counters_.drv_plunge_time_;
    const double driverSum = dq + ds + dp + dpl;
    std::cout << "[node-profile]   SEARCH-LOOP segments(s): queue-pop/push="
              << dq << " sepa+storeBasis=" << ds << " prune+backtrack=" << dp
              << " backtrackPlunge=" << dpl << "  (sum=" << driverSum << "s, "
              << (1e3 * driverSum / n) << "ms/node)\n";
    std::cout << "[node-profile]     sepa+storeBasis breakdown: separate()="
              << mipdata_->counters_.drv_sepa_separate_time_
              << "s storeBasis+consistency="
              << mipdata_->counters_.drv_sepa_basis_time_ << "s\n";
  }
  const int64_t cc = mipdata_->counters_.compl_prop_calls_;
  if (cc)
    std::cout << "[node-profile]   of which compl-propagate: "
              << mipdata_->counters_.compl_prop_time_ << "s over " << cc
              << " calls  yield: changes/call="
              << (double(mipdata_->counters_.compl_prop_changes_) / cc)
              << "  infeas-prune=" << mipdata_->counters_.compl_prop_infeas_
              << " calls\n";
}
// BEERS_FACE_CANON_STATS: the branching-point strategies' face LPs and what
// the engine did with their points, summed over the searches of this solve.
if (!submip && std::getenv("BEERS_FACE_CANON_STATS")) {
  ComplBranchPointStats& fs = mipdata_->compl_branch_point_stats_;
  std::lock_guard<std::mutex> lock(fs.mutex);
  if (fs.lp.calls > 0)
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "[face-canon] calls %lld ok %lld iters %lld fail_status %lld "
                 "fail_obj %lld seconds %.3f setup %.3f rebuilds %lld used "
                 "%lld resolved %lld incumbents %lld prunes %lld fallback "
                 "%lld ticks %.4g dd_nonbasic %lld\n",
                 fs.lp.calls, fs.lp.ok, fs.lp.iters, fs.lp.fail_status,
                 fs.lp.fail_obj, fs.lp.seconds, fs.lp.setup_seconds,
                 fs.lp.rebuilds, fs.used, fs.resolved, fs.incumbents,
                 fs.prunes, fs.fallback, fs.lp.ticks, fs.lp.dd_nonbasic);
  // The face lane's anatomy (the PR #49 node-LP engine's face route).
  if (fs.lp.calls > 0) {
    const HighsLpRelaxation::FaceCanonStats& l = fs.lp;
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "[face-canon-lane] warm %lld hist %lld,%lld,%lld,%lld,%lld,"
                 "%lld,%lld,%lld edits col %lld row %lld path_cols %lld "
                 "fix_flips %lld row_fix_flips %lld same_point %lld t_bounds "
                 "%.3f t_edits %.3f t_solve %.3f t_extract %.3f node_starts "
                 "%lld node_start_iters %lld node_start_offs %lld\n",
                 l.warm_solves, l.hist[0], l.hist[1], l.hist[2], l.hist[3],
                 l.hist[4], l.hist[5], l.hist[6], l.hist[7], l.edit_cols,
                 l.edit_rows, l.path_cols, l.fix_flips, l.row_fix_flips,
                 l.same_point, l.t_bounds, l.t_edits, l.t_solve, l.t_extract,
                 l.node_starts, l.node_start_iters, l.node_start_offs);
  }
}
// Gated like every other diagnostic in cleanupSolve(): now that the feature
// is default-ON this would otherwise write to stdout on every solve of a
// pair-carrying model, ignoring output_flag/log_options -- a behaviour
// change for library consumers and for anything parsing solver output.
if (!submip && options_mip_->output_flag &&
    options_mip_->bilevel_dual_cleanup &&
    std::getenv("BEERS_LAMBDA_CLEANUP_STATS")) {
  const auto& lc = mipdata_->lambda_cleanup_;
  // repair_attempts_ in the gate too: the user-solution repair can fire at
  // the root of a solve that never branches (atlanta-ip closes at 0 nodes),
  // where calls_ is 0 and the line would otherwise be suppressed.
  if (lc.calls_ || lc.refused_ || lc.repair_attempts_)
    std::cout << "[lambda-cleanup] calls=" << lc.calls_
              << " lp-iters=" << lc.lp_iters_ << " time=" << lc.time_
              << "s update-time=" << lc.update_time_
              << "s solve-time=" << lc.solve_time_
              << "s pass-time=" << lc.pass_time_
              << "s extract-time=" << lc.extract_time_
              << "s solve-calls=" << lc.solve_calls_
              << " sparse-calls=" << lc.sparse_calls_
              << " bounds-changed/skipped=" << lc.bounds_changed_ << "/" << lc.bounds_skipped_
              << " costs-changed/skipped=" << lc.costs_changed_ << "/" << lc.costs_skipped_
              << " rows-changed/skipped=" << lc.rows_changed_ << "/" << lc.rows_skipped_
              << " cold-retries=" << lc.retries_cold_
              << " fallbacks=" << lc.fallbacks_ << " (infeas="
              << lc.fallback_infeasible_
              << " iterlim=" << lc.fallback_iterlimit_
              << " timelim=" << lc.fallback_timelimit_
              << " error=" << lc.fallback_error_ << ")"
              << " backoff-skips=" << lc.backoff_skips_
              << " refused=" << lc.refused_
              << " infeas-prunes=" << lc.infeas_prunes_
              << " prune-rechecks=" << lc.prune_rechecks_
              << " gap-zero-nodes=" << lc.gapzero_nodes_
              << " incumbent-attempts=" << lc.incumbent_attempts_
              << " accepted=" << lc.incumbents_
              << " picks-changed=" << lc.picks_changed_
              << " pairs-zeroed/violated=" << lc.pairs_zeroed_ << "/"
              << lc.pairs_violated_
              << " usersol-repair=" << lc.repair_attempts_
              << " (within-tol=" << lc.repair_within_tol_
              << " accepted=" << lc.repair_accepted_
              << " over-tol=" << lc.repair_over_tol_
              << " lp-failed=" << lc.repair_lp_failed_
              << " lp-iters=" << lc.repair_lp_iters_
              << " cold-retries=" << lc.repair_retries_cold_
              << " time=" << lc.repair_time_ << "s"
              << " max-residual=" << lc.repair_max_residual_ << ")\n";
}
// The complementarity separator statistics of this solve and its
// sub-MIPs (BEERS_CUT_DIAG, BEERS_CANDSTAT, BEERS_DEPTHSTAT,
// BEERS_FLOORSTAT, BEERS_COMPL_GLOBAL_STATS), to stderr whatever
// output_flag says, by every top-level solve of a model with pairs.
if (!submip && mipdata_->counters_.separation_diagnostics &&
    (!orig_model_->bilevel_.pairs.empty() ||
     !orig_model_->bilevel_.row_pairs.empty()))
  mipdata_->counters_.separation_diagnostics->report();
}

// Verify the reported original-space solution against the ORIGINAL model's
// complementarity pairs, storing the counts in
// complementarity_num_violated_ / complementarity_violation_.  Returns true
// when the model HAS pairs but the solution could not be lined up against the
// original columns, i.e. the check never ran -- the caller fails closed on
// that, exactly as on a real violation.
bool HighsMipSolver::verifyComplementarityInOriginalSpace(bool havesolution) {
// Cleared before the check below so the values can never be stale from an
// earlier cleanupSolve on this object -- they now feed the model status,
// not just a log line.
complementarity_num_violated_ = 0;
complementarity_violation_ = 0.0;
// Verify the original-space solution against the ORIGINAL model's
// complementarity pairs (column- and row-based).  The search checks pairs
// in the presolved space; a violation here means a presolve reduction or
// pair remapping lost a complementarity, so warn loudly.
// A model WITH pairs whose solution we cannot line up against the original
// columns has not been verified at all.  Leaving complementarity_violation_
// at 0 in that case reports "no violation" for a check that never ran, so
// record it and fail closed below.
const bool have_orig_pairs = !orig_model_->bilevel_.pairs.empty() ||
                             !orig_model_->bilevel_.row_pairs.empty();
bool complementarity_unverified =
    havesolution && have_orig_pairs &&
    (HighsInt)solution_.size() != orig_model_->num_col_;
if (complementarity_unverified)
  highsLogUser(options_mip_->log_options, HighsLogType::kWarning,
               "cannot verify complementarity: solution has %d entries but "
               "the original model has %d columns\n",
               (int)solution_.size(), (int)orig_model_->num_col_);
if (havesolution && (HighsInt)solution_.size() == orig_model_->num_col_ &&
    have_orig_pairs) {
  // Same tolerance and measure as the search's acceptance gate
  // (complementarityFeasible): a pair holds when one part is zero to
  // within mip_feasibility_tolerance, i.e. min(|a|,|b|) <= ctol.  Each part
  // is a bound or row residual, so this is the row/bound feasibility test of
  // the disjunction, in the same units.  The product |a*b| is deliberately
  // not tested: it mixes the units of both parts and flags complementary
  // points whose dual is large.
  const double ctol = options_mip_->mip_feasibility_tolerance;
  HighsInt num_viol = 0;
  double max_viol = 0.0;
  HighsInt max_viol_first = -1, max_viol_second = -1;
  double max_viol_a = 0.0, max_viol_b = 0.0;
  const auto& orig_pairs = orig_model_->bilevel_.pairs;
  const auto& orig_row_pairs = orig_model_->bilevel_.row_pairs;
  // Row activities from calculateRowValuesQuad: the activities
  // solutionFeasible judged this point on when it was accepted (every
  // original-space caller passes calculateRowValuesQuad values, or none).  A
  // plain-double product drifts by several ulps on a long row with large
  // terms, and at |b| ~ 1e10 one ulp exceeds the 1e-6 tolerance, so the
  // final check could otherwise overturn a point the incumbent gate
  // accepted, or pass one it rejected (issue #38).
  std::vector<double> activity;
  size_t num_row_pairs_checked = 0;
  if (!orig_row_pairs.empty() &&
      calculateRowValuesQuad(*orig_model_, solution_, activity) !=
          HighsStatus::kOk) {
    // Not checked at all (release builds, a row-wise matrix -- sizes are
    // guarded above): fail closed, as for a size mismatch.
    complementarity_unverified = true;
    highsLogUser(options_mip_->log_options, HighsLogType::kWarning,
                 "cannot verify row complementarity: row activities of the "
                 "original model could not be computed\n");
  } else if (!orig_row_pairs.empty()) {
    num_row_pairs_checked = orig_row_pairs.size();
  }
  // Column pairs on the original columns of the pair itself.
  using ColSite = OriginalPairSite<HighsLp::ComplementarityPair>;
  auto locateCol = [&](size_t i) -> ColSite {
    ColSite site;
    const auto& pair = orig_pairs[i];
    if (pair.first >= (HighsInt)solution_.size() ||
        pair.second >= (HighsInt)solution_.size())
      return site;
    site.pair = &pair;
    site.value = pair.first;
    site.dual = pair.second;
    return site;
  };
  // Row pairs: the residual is measured from the pair's stored reference
  // bound -- this loop runs in the ORIGINAL model space, where the
  // registration snapshot is authoritative.
  using RowSite = OriginalPairSite<HighsLp::ComplementarityRowPair>;
  auto locateRow = [&](size_t k) -> RowSite {
    RowSite site;
    const auto& pair = orig_row_pairs[k];
    const HighsInt row = pair.first;
    if (row < 0 || row >= orig_model_->num_row_ ||
        pair.second >= (HighsInt)solution_.size())
      return site;
    site.pair = &pair;
    site.value = row;
    site.dual = pair.second;
    return site;
  };
  // The verdict is solutionFeasible's (complPairViolation); `a` is the
  // pair's primal side, the residual from its reference bound (== value for
  // the historic lower-side-at-zero pairs).
  forEachOriginalSpacePair(
      orig_pairs.size(), num_row_pairs_checked, solution_.data(),
      activity.data(), locateCol, locateRow,
      [&](bool is_row, size_t index, double value, double bound_val,
          bool at_upper, double dual) {
        const double a = complPairResidual(at_upper, bound_val, value);
        const double viol =
            complPairViolation(value, bound_val, at_upper, dual, ctol);
        if (viol > ctol) {
          ++num_viol;
          if (viol > max_viol) {
            max_viol = viol;
            max_viol_first = is_row ? orig_row_pairs[index].first
                                    : orig_pairs[index].first;
            max_viol_second = is_row ? orig_row_pairs[index].second
                                     : orig_pairs[index].second;
            max_viol_a = a;
            max_viol_b = dual;
          }
        }
      });
  // Stored unconditionally (0 if no violations) so it always has a
  // meaningful value for solvingReport's Solution status block, not
  // just when something is wrong.
  complementarity_num_violated_ = num_viol;
  complementarity_violation_ = max_viol;
  if (num_viol > 0)
    highsLogUser(options_mip_->log_options, HighsLogType::kWarning,
                 "MIP solution violates %d complementarity pair(s) of the "
                 "original model (max violation %g, at pair "
                 "col/row=%d,col=%d with terms %g and %g)\n",
                 (int)num_viol, max_viol, (int)max_viol_first,
                 (int)max_viol_second, max_viol_a, max_viol_b);
}
  return complementarity_unverified;
}

// The search accepted a point as incumbent iff its upper bound is finite:
// upper_bound and the stored solution change together only in
// HighsMipSolverData::addIncumbent and the start-solution check.
// mipdata_->incumbent is NOT equivalent (runSetup seeds it from any stored
// point, feasible or not).
bool HighsMipSolver::hasAcceptedIncumbent() const {
  return mipdata_ && mipdata_->upper_bound < kHighsInf;
}

// kUnboundedOrInfeasible says that presolve found a dual infeasibility, or
// that the root LP was unbounded before any incumbent existed.  It decides
// nothing: the bilevel solver used to read it as "Infeasible" and so called
// an unbounded bilevel problem, and one with a finite optimum behind an
// unbounded relaxation, infeasible (issue #156).  Solving the relaxation
// once more, without presolve and with the run's simplex, tells the two
// apart.  The request asks for the primal simplex from the slack basis; the
// Beers LP engine answers a cold primal request on its own path (kAuto, see
// methodFor in BeersSimplex.cpp), which may be the dual path.  Either way
// the answer is Infeasible only with the simplex's infeasibility proof, and
// then the bilevel problem is infeasible too, and Unbounded only with an
// unbounded direction from a feasible point: the relaxation is unbounded,
// which the solver reports as such without a verdict on the bilevel
// problem.  The relaxation
// is orig_model_ with complementarity and integrality dropped: every point
// the MIP could accept lies in it.  A stop on the clock reports the time
// limit; any other outcome leaves the verdict undecided.
//
// Bilevel models only, and never in a sub-MIP: stock HiGHS keeps its
// verdict.  The solve happens only on this (rare) status, so it costs
// nothing elsewhere.
void HighsMipSolver::decideUnboundedOrInfeasible() {
  if (modelstatus_ != HighsModelStatus::kUnboundedOrInfeasible || submip ||
      !orig_model_->bilevel_.from_bilevel_driver())
    return;
  const double t0 = timer_.read();
  const double tl = options_mip_->time_limit;
  const double remaining = tl < kHighsInf ? tl - t0 : kHighsInf;
  LpStatus status = LpStatus::kNotSolved;
  if (remaining > 0) {
    // The run's simplex solver (bilevel_simplex_solver), as every auxiliary
    // LP of the MIP solver.
    std::unique_ptr<BeersObjectLp> lp(new BeersObjectLp());
    lp->selectSimplexSolver(*options_mip_);
    LpSettings settings;
    settings.output = LpToggle::kOff;
    settings.threads = LpThreads::kSerial;
    settings.primal_feasibility_tolerance =
        options_mip_->primal_feasibility_tolerance;
    settings.dual_feasibility_tolerance =
        options_mip_->dual_feasibility_tolerance;
    HighsLp relaxation = *orig_model_;
    relaxation.integrality_.clear();
    relaxation.bilevel_ = decltype(relaxation.bilevel_)();
    LpSolveRequest request;
    request.start = LpStart::kCold;
    request.method = LpMethod::kPrimalSimplex;
    request.presolve = LpToggle::kOff;
    if (remaining < kHighsInf) request.time_limit = remaining;
    LpSolveResult result;
    if (lp->configure(settings) != LpReturn::kError &&
        lp->loadLp(std::move(relaxation)) == LpReturn::kOk &&
        lp->solve(request, result) != LpReturn::kError)
      status = result.status;
  } else {
    status = LpStatus::kTimeLimit;
  }
  const char* verdict = "undecided";
  switch (status) {
    case LpStatus::kInfeasible:
      modelstatus_ = HighsModelStatus::kInfeasible;
      verdict = "infeasible";
      break;
    case LpStatus::kUnbounded:
      modelstatus_ = HighsModelStatus::kUnbounded;
      verdict = "unbounded";
      break;
    case LpStatus::kTimeLimit:
      modelstatus_ = HighsModelStatus::kTimeLimit;
      verdict = "undecided at the time limit";
      break;
    default:
      break;
  }
  highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
               "Infeasible or unbounded: the relaxation is %s (%s, re-solved "
               "without presolve, %.2fs)\n",
               verdict, lpStatusToString(status), timer_.read() - t0);
}

namespace beers {
namespace mip {

std::string bilevelStatusText(HighsModelStatus status) {
  if (status == HighsModelStatus::kObjectiveTarget)
    return "Objective target reached";
  if (status == HighsModelStatus::kUnbounded) return "Unbounded relaxation";
  return utilModelStatusToString(status);
}

void reportRootTimingBlock(const HighsMipSolver& solver,
                           HighsInt& root_eval_index,
                           const double root_timing_presolve,
                           const double root_timing_setup,
                           const RootTimingBaseline& base) {
  // Honor output_flag, as reportRunBanner does: the block goes to raw
  // std::cout, and a silenced solve can run off the main thread.  The PADM
  // lanes solve their MIP blocks (output_flag=false) on their own threads,
  // and a silenced solve must not write std::cout at all (issue #445).
  if (solver.submip || !solver.options_mip_->output_flag ||
      !beers::util::beers_verbose())
    return;
  const HighsMipSolverData& mipdata = *solver.mipdata_;
  const double rt_total = solver.timer_.read() - base.t0;
  // evaluateRootLp time includes the compl redcost/probe calls made within
  // it; subtract them so root-lp shows the pure LP-solve+propagation time.
  const double rt_lp_phase = mipdata.counters_.root_lp_time_ - base.lp0;
  const double rt_sep = mipdata.counters_.root_sep_time_ - base.sep0;
  const double rt_rc = mipdata.counters_.compl_redcost_time_ - base.rc0;
  const double rt_pr = mipdata.compl_probe_.total_time - base.pr0;
  const double rt_lp = std::max(0.0, rt_lp_phase - rt_rc - rt_pr);
  // The root heuristics (PADM + greedy) run inside the user-solution
  // callback, which the fork invokes during root evaluation; time them
  // there and break them out here.
  const double rt_heur = mipdata.counters_.user_solution_cb_time_ - base.heur0;
  // "other" = trivial/feasibility-jump + root heuristics + propagation +
  // misc, i.e. the residual after the accounted sub-steps. Clamped: the
  // buckets approximate a partition of the root-phase wall time.
  const double rt_other = std::max(
      0.0, rt_total - rt_lp - rt_sep - rt_rc - rt_pr - rt_heur);
  // Single per-restart entry, printed as a two-column table rounded to 4
  // decimals. presolve/setup are one-time (shown only on the initial root).
  // Formatted in a local stream and written whole: a PADM block MIP can run
  // this on a lane thread (BEERS_PADM_SOLVER_LOG turns its output on), so
  // the format state of std::cout must not change here.
  std::ostringstream os;
  auto row = [&os](const char* name, double v) {
    os << "  " << std::left << std::setw(14) << name << std::right
       << std::setw(10) << v << '\n';
  };
  os << "[root-timing] restart=" << root_eval_index << '\n';
  os << std::fixed << std::setprecision(4);
  os << "  " << std::left << std::setw(14) << "component" << std::right
     << std::setw(10) << "time(s)" << '\n';
  if (root_eval_index == 0) {
    row("presolve", root_timing_presolve);
    row("setup", root_timing_setup);
  }
  row("root-lp", rt_lp);
  row("separation", rt_sep);
  row("compl-redcost", rt_rc);
  row("compl-probe", rt_pr);
  row("heuristics", rt_heur);
  row("other", rt_other);
  row("root(total)", rt_total);
  std::cout << os.str();
  ++root_eval_index;
}

}  // namespace mip
}  // namespace beers
