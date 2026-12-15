/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipSolverData written for Beers: external solutions at
// tree nodes (the node query and its deferred replay) and the effective
// original bounds published to the external heuristics.  The forked
// beers/forked/mip/HighsMipSolverData.cpp keeps the upstream members.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <deque>
#include <mutex>
#include <vector>

#include "beers/util/env_flag.hpp"
#include "mip/HighsMipSolverData.h"
#include "presolve/HighsPostsolveStack.h"

void HighsMipSolverData::possiblyQueryExternalSolutionAtNode(
    const HighsInt depth, const std::vector<double>* node_point,
    const std::vector<double>* own_lp_point) {
  if (user_solutions_.usersol_node_freq_ <= 0) return;
  if (root_primal_.clns_active_) return;  // CLNS search nodes are not tree nodes
  // The callback machinery is main-thread-only (addIncumbent asserts
  // !parallelLockActive()); dive() also runs on parallel workers, so the
  // query never runs there.  A plain user callback is skipped under the
  // lock, as upstream does.  The heuristic hook keeps its node cadence: the
  // cadence counts the evaluated open nodes of all workers, and a worker
  // that hits it defers the point to the main thread's next sync
  // (runDeferredNodeQueries).  With more than one worker every dive runs
  // under the lock, so without this the hook never saw a node point.
  const bool locked = parallelLockActive();
  if (locked && !mipsolver.callback_->mip_heuristic_hook) return;
  // Under the lock a heuristic dive (node_point == nullptr) publishes its
  // own LP's column values.  The serial search publishes getLp()'s there:
  // the master LP, which for a RENS/RINS dive on its copy (heurlp) is the
  // point of the node the heuristic started from, not the dive's.  Under
  // the lock getLp() belongs to another thread, so the dive's own point
  // stands in.  The calling worker owns own_lp_point.  A search without
  // one publishes nothing and does not take a cadence slot.
  const std::vector<double>* defer_src =
      locked ? (node_point ? node_point : own_lp_point) : nullptr;
  if (locked && (!defer_src || defer_src->empty())) return;
  if ((user_solutions_.usersol_node_count_.fetch_add(1, std::memory_order_relaxed) + 1) %
          user_solutions_.usersol_node_freq_ !=
      0)
    return;
  if (locked) {
    // Copied before taking the lock: the source is this worker's.
    beers::mip::UserSolutionState::DeferredNodeQuery q{depth, *defer_src};
    // (copies: std::min binds references, which would odr-use the members)
    const size_t max_points = beers::mip::UserSolutionState::kMaxDeferredNodeQueries;
    const size_t max_doubles = beers::mip::UserSolutionState::kMaxDeferredNodeDoubles;
    const size_t cap = std::max<size_t>(
        1, std::min(max_points, max_doubles / q.point.size()));
    std::lock_guard<std::mutex> lk(user_solutions_.deferred_node_mx_);
    // Newest kept: an older point is staler (its node has moved on).
    while (user_solutions_.deferred_node_queries_.size() >= cap) {
      user_solutions_.deferred_node_queries_.pop_front();
      ++user_solutions_.deferred_node_evicted_;
    }
    user_solutions_.deferred_node_queries_.push_back(std::move(q));
    ++user_solutions_.deferred_node_buffered_;
    return;
  }
  user_solutions_.usersol_query_depth_ = depth;
  user_solutions_.usersol_node_point_ = node_point;
  queryExternalSolution(mipsolver.solution_objective_,
                        kExternalMipSolutionQueryOriginDive);
  user_solutions_.usersol_query_depth_ = -1;
  user_solutions_.usersol_node_point_ = nullptr;
}

void HighsMipSolverData::runDeferredNodeQueries() {
  assert(!parallelLockActive());
  std::deque<beers::mip::UserSolutionState::DeferredNodeQuery> pending;
  {
    std::lock_guard<std::mutex> lk(user_solutions_.deferred_node_mx_);
    pending.swap(user_solutions_.deferred_node_queries_);
  }
  if (pending.empty()) return;
  // Newest first: the queue holds at most kMaxDeferredNodeQueries points
  // (the newest; older ones were evicted on arrival), so one sync replays
  // -- postsolve plus hook entry, with every worker waiting -- at most that
  // many, whatever the worker count and the pause interval.  The points may
  // be stale (their nodes branched or pruned since): they are warm starts
  // only, and every candidate is certified at the serial acceptance.  The
  // hook's own gates (warm-up, cadence over published points, pool,
  // backoff) decide what runs, as at -j 1.
  size_t done = 0;
  for (auto it = pending.rbegin(); it != pending.rend(); ++it, ++done) {
    if (checkLimits()) break;
    user_solutions_.usersol_query_depth_ = it->depth;
    user_solutions_.usersol_node_point_ = &it->point;
    queryExternalSolution(mipsolver.solution_objective_,
                          kExternalMipSolutionQueryOriginDive);
    user_solutions_.usersol_query_depth_ = -1;
    user_solutions_.usersol_node_point_ = nullptr;
  }
  std::lock_guard<std::mutex> lk(user_solutions_.deferred_node_mx_);
  user_solutions_.deferred_node_replayed_ += done;
  ++user_solutions_.deferred_node_syncs_;
  user_solutions_.deferred_node_max_per_sync_ =
      std::max<int64_t>(user_solutions_.deferred_node_max_per_sync_, done);
  user_solutions_.deferred_node_discarded_ += pending.size() - done;
}

// The presolved model's column boxes, mapped back to ORIGINAL space, for the
// external heuristics (published through the hook's data_out).
//
// VALIDITY -- what "presolve-valid" means for a BACK-MAP.  A box published
// here should hold at every feasible point of the ORIGINAL model, which is a
// stronger claim than "presolve kept an optimal solution".  The boxes are
// feasibility-valid EXCEPT for the known optimality-based reductions listed
// at the end of this comment.  Two kinds of presolve fact qualify:
//   * bound TIGHTENINGS while any complementarity pair is alive: HPresolve
//     then blocks every DUAL reduction (dominatedColumns, dualFixing,
//     singletonColStuffing, removeDependentFreeCols, ...: all gated on
//     hasComplementarity()), so each tightening is a feasibility consequence;
//   * FORCED removals: removedFixedCol (the bounds had collapsed) and the
//     substitution / doubleton / slack recoveries, which are equalities.
// NOT valid: a CHOSEN fixing (fixedColAtLower / AtUpper / AtZero), where
// presolve PICKED a value among several feasible ones.  The motivating case:
// a retired pair's mu loses member protection, its only row disappears, and
// the now EMPTY zero-cost column is fixed at its lower bound 0 -- "any value
// works" in the presolved model, but in the original model that mu can be
// positive at a feasible point (sing44_0_100: 12795 mu pins of this kind,
// violated by greedy's gate-accepted duals by up to 3.1e5).  The flag lives
// on the affine map (AffinePrimalMap::Expr::chosen) and contaminates every
// expression composed from a chosen column.  Also chosen: any column whose
// bounds carry an OPTIMALITY-based fixing that the postsolve stack records
// (markOptimalityFix -- the C5 redundancy release's lambda := 0, which would
// otherwise leave via removedFixedCol and look forced).  (The SD template
// remap may use chosen constants: it works in PRESOLVED space, whose feasible
// set already contains the choice.)
//
// KNOWN EXCEPTIONS, still published: bounds PROPAGATED from an
// optimality-based fixing (the fixing itself is tracked, its consequences
// are not), including those from parallel-column dominance fixings of
// non-members, and implied-integer rounding after convertImpliedInteger.
// Harmless for correctness -- every heuristic candidate is re-certified
// against orig_model_ -- but they can cost a heuristic a point.
//
// The boxes are computed ONCE, from the first presolve, and published only
// while pairs are alive (call site): a restart's presolve sees cutoff-driven
// fixings (the incumbent bound), which are optimality-conditional, so the
// boxes are deliberately NOT refreshed there.
//
// Per original column j, from the affine postsolve map
// (HighsPostsolveStack::buildAffinePrimalMap, x_orig = c + sum a_k w_k):
//   forced removal (no linear part)  -> [c, c]
//   identity / linear transform / multi-column affine recovery
//                                    -> interval of c + a'w over the presolved
//                                       column boxes
//   chosen (or composed from chosen), poisoned recovery (ForcingColumn /
//   DuplicateColumn) or no entry     -> the original bound
// always intersected with the original bounds, so never looser.  A crossed
// intersection (numerical) keeps the original bounds for that column.
void HighsMipSolverData::computeEffectiveOrigBounds() {
  user_solutions_.eff_orig_bounds_computed_ = true;
  user_solutions_.eff_orig_col_lower_.clear();
  user_solutions_.eff_orig_col_upper_.clear();
  const HighsLp& orig = *mipsolver.orig_model_;
  const HighsLp& pres = *mipsolver.model_;
  if (pres.bilevel_.pairs.empty() && pres.bilevel_.row_pairs.empty()) return;
  const HighsInt n = orig.num_col_;
  const double t_start = mipsolver.timer_.read();
  std::vector<double> lo = orig.col_lower_, hi = orig.col_upper_;
  std::vector<HighsInt> cols(n);
  for (HighsInt j = 0; j < n; ++j) cols[j] = j;
  HighsInt n_chosen = 0, n_const_forced = 0, n_const_lower = 0,
           n_const_upper = 0, n_const_zero = 0, n_const_comp_forced = 0,
           n_const_comp_chosen = 0;
  presolve::HighsPostsolveStack::AffinePrimalMap amap;
  if (!postSolveStack.buildAffinePrimalMap(cols, amap)) return;
  for (const auto& kv : amap.expr) {
    const HighsInt j = kv.first;
    const auto& e = kv.second;
    if (j < 0 || j >= n || e.poisoned) continue;
    if (e.lin.empty()) {
      // census of the constant recoveries, by record kind (diagnostic)
      if (e.fix_type == (int)HighsBasisStatus::kNonbasic) ++n_const_forced;
      else if (e.fix_type == (int)HighsBasisStatus::kLower) ++n_const_lower;
      else if (e.fix_type == (int)HighsBasisStatus::kUpper) ++n_const_upper;
      else if (e.fix_type == (int)HighsBasisStatus::kZero) ++n_const_zero;
      else if (e.chosen) ++n_const_comp_chosen;
      else ++n_const_comp_forced;
    }
    if (e.chosen) {
      ++n_chosen;
      continue;  // a CHOSEN value is not a bound of the original model
    }
    double l = e.constant, u = e.constant;
    for (const auto& t : e.lin) {
      const HighsInt k = t.first;
      const double a = t.second;
      if (k < 0 || k >= pres.num_col_ || a == 0.0) continue;
      const double wl = pres.col_lower_[k], wu = pres.col_upper_[k];
      if (a > 0) {
        l = (l <= -kHighsInf || wl <= -kHighsInf) ? -kHighsInf : l + a * wl;
        u = (u >= kHighsInf || wu >= kHighsInf) ? kHighsInf : u + a * wu;
      } else {
        l = (l <= -kHighsInf || wu >= kHighsInf) ? -kHighsInf : l + a * wu;
        u = (u >= kHighsInf || wl <= -kHighsInf) ? kHighsInf : u + a * wl;
      }
    }
    const double nl = std::max(l, lo[j]);
    const double nu = std::min(u, hi[j]);
    if (nl > nu + mipsolver.options_mip_->primal_feasibility_tolerance)
      continue;  // numerically crossed: keep the original box
    lo[j] = std::min(nl, nu);
    hi[j] = nu;
  }
  user_solutions_.eff_orig_col_lower_ = std::move(lo);
  user_solutions_.eff_orig_col_upper_ = std::move(hi);
  if (beers::util::beers_verbose() ||
      beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "[eff-bounds] effective boxes for %d original columns "
                 "(%.2fs); constant recoveries: removedFixedCol %d, "
                 "fixedColAtLower %d, AtUpper %d, AtZero %d, composed forced "
                 "%d, composed chosen %d; %d chosen expression(s) skipped\n",
                 (int)n, mipsolver.timer_.read() - t_start,
                 (int)n_const_forced, (int)n_const_lower,
                 (int)n_const_upper, (int)n_const_zero,
                 (int)n_const_comp_forced, (int)n_const_comp_chosen,
                 (int)n_chosen);
}
