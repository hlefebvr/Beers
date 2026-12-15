/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_MIP_LAMBDA_CLEANUP_H_
#define BEERS_MIP_LAMBDA_CLEANUP_H_

#include <atomic>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

#include "beers/lp_iface/LpSolverTypes.h"
#include "util/HighsInt.h"

class BeersObjectLp;
class HighsDomain;
struct HighsMipSolverData;

namespace beers {
namespace mip {

struct ComplementarityPairValue;

// A statistics counter the parallel tree's workers bump concurrently (they
// share one LambdaCleanup through mipdata): relaxed atomic adds, read
// by value.  Copyable, unlike std::atomic, so the owning struct keeps its
// value semantics.  C++11 has no atomic<double>::fetch_add, hence the CAS.
template <typename T>
class RelaxedStat {
 public:
  RelaxedStat(T x = T()) : v_(x) {}
  RelaxedStat(const RelaxedStat& o) : v_(o.get()) {}
  RelaxedStat& operator=(const RelaxedStat& o) {
    v_.store(o.get(), std::memory_order_relaxed);
    return *this;
  }
  RelaxedStat& operator+=(T d) {
    T cur = v_.load(std::memory_order_relaxed);
    while (!v_.compare_exchange_weak(cur, cur + d, std::memory_order_relaxed))
      ;
    return *this;
  }
  RelaxedStat& operator++() { return *this += T(1); }
  // Raise the value to at least x (an atomic maximum).
  void storeMax(T x) {
    T cur = v_.load(std::memory_order_relaxed);
    while (cur < x &&
           !v_.compare_exchange_weak(cur, x, std::memory_order_relaxed))
      ;
  }
  T get() const { return v_.load(std::memory_order_relaxed); }
  operator T() const { return get(); }

 private:
  std::atomic<T> v_;
};

// bilevel_dual_cleanup -- canonical dual values for complementarity pair
// branching.  DEFAULT ON; bilevel_dual_cleanup=off disables it.
//
// The KKT reformulation's node LPs are structurally degenerate in the dual
// block: dual columns carry zero objective cost and are pinned only by
// stationarity rows over dual columns, so the lambda values at an LP vertex
// are pivot-order luck, and value-based pair branching scores pairs off that
// arbitrary vertex.  The cleanup solves a small auxiliary LP that, holding
// everything else fixed at the node solution, finds the minimum-gap lambda:
// min sum_pairs w_i * lambda_i, w_i = 1 per violated-partner pair (uniform;
// w_i = |partner value| would make the objective the TRUE complementarity
// gap -- docs/lambda_cleanup.md for why uniform measures better).  lambda_i > 0 at that optimum means
// stationarity plus the node's fixings FORCE the violation (a load-bearing
// pair); optimum 0 means every violated pair's dual can be driven to zero, so
// a fully complementary point exists at this (x, y) and the overlay is an
// incumbent candidate.
//
// Pair scoring then uses |raw primal| * |cleaned dual|
// (complBranchCleanupRerank in ComplementarityBranching.cpp).
//
// Soundness contract: cleaned values are used ONLY for (a) pair scoring,
// (b) assembling incumbent candidates that addIncumbent independently
// re-certifies (complementarity + original-space feasibility).  They are
// never written into the LP solver's solution, pseudocost observations, or
// any domain.  The cleanup LP uses model rows only, not cuts: branching
// guidance wants what stationarity + fixings force, and incumbent candidates
// are re-verified against the original model where any valid cut is implied.

// The option bilevel_dual_cleanup (DEFAULT ON) switches the clean-up on;
// off restores the un-cleaned pair scoring.  Flipped after a 434-instance
// measurement: +8 solved, zero lost, search tree cut by 63%.  (full
// numbers: docs/lambda_cleanup.md)

// A rejected user solution's duals are re-derived at its fixed primal point
// instead of discarding the candidate (bilevel_user_solution_dual_repair),
// with the cleanup structure, which is built whenever any of its consumers
// is on.  See
// LambdaCleanup::repairAtFixedPrimal.

// Per-search solver state: a persistent LP on its own solver object
// (BeersObjectLp) so the warm basis survives
// across nodes (per call only costs and bounds change).  Owned by the
// search's node relaxation (beers::DefaultNodeRelaxation), not the shared
// mipdata, so concurrent workers never share an LP.
struct LambdaCleanupWorker {
  std::unique_ptr<BeersObjectLp> lp;
  // Effort clamp for a search that owns this worker (the root overlay;
  // complementarityLns under BEERS_DETERMINISTIC): while `clamp` is set, every
  // solve carries `stop_tick` as its work deadline and stops once the LP's
  // cumulative work (BeersObjectLp::effort(), the simplex ticks)
  // passes it (a stopped solve falls back to the raw values, as an
  // iteration-limit out does).  The tree search never sets it.
  bool clamp = false;
  double stop_tick = 1e300;
  // The clamp's BUDGET, in work units of whichever LP is current.  stop_tick
  // is expressed in the running LP's own counter, and buildWorkerLp replaces
  // that LP with one whose counter restarts at 0 (the old count rolls into
  // ticks_retired) -- so a stop_tick set before a rebuild would allow the
  // retired count on top of the budget, exactly in the huge-cold-solve case
  // the clamp exists for.  Kept so the rebuild can re-derive stop_tick.
  double tick_budget = 0.0;
  // Backoff (unclamped workers):
  // a warm solve that stops at its iteration or time limit is a futile
  // call; after k consecutive ones (k <= 10) the next 2^k - 1 calls skip the
  // LP and fall back to the raw values.  An Optimal solve resets the
  // streak, and a new LP structure generation (restart) resets both.
  int futile_streak = 0;
  int64_t skip_left = 0;
  int64_t backoff_generation = -1;
  // Work of LPs this worker has already discarded (rebuilds).
  double ticks_retired = 0.0;
  // The solve-work account its LPs book into (beers/mip/SolveWork.h;
  // nullptr: none).  Set by the owner before a call; a rebuilt LP takes it.
  double* work_account = nullptr;
  // Points the current LP and every later one at `account`.
  void attachWork(double* account);
  // Work of every cleanup LP this worker has solved.
  double ticks() const;
  // Work of the current LP alone (0 without one): the counter stop_tick is
  // expressed in.
  double lpEffort() const;
  // Structure generation the LP was built from; a mismatch (MIP restart
  // rebuilt the structure for a re-presolved model) forces a rebuild.
  int64_t generation = -1;
  // True when the LP carries the elastic min-violation columns that
  // repairAtFixedPrimal needs (see its comment).  run() and
  // repairAtFixedPrimal build STRUCTURALLY DIFFERENT LPs over the same
  // closure, so a worker belongs to exactly one of them; a mismatch forces a
  // rebuild rather than silently solving the wrong program.
  bool elastic = false;
  // Elastic column of each closure row, -1 when that side is infinite (no
  // bound to relax).  elastic_lo carries +1 in the row and so relaxes its
  // LOWER bound; elastic_hi carries -1 and relaxes the UPPER bound.  Both are
  // >= 0 with cost 1, so the LP's optimal objective is the minimum achievable
  // total row violation and each column's value is that row's own violation.
  std::vector<LpIndex> elastic_lo, elastic_hi;
  // Description applied to the branching LP.  Rebuilt with the LP and kept
  // in step with the mixed-row infeasibility probe, whose freed rows must be
  // restored by the next call's sparse updates.  Elastic repair LPs do not
  // use these mirrors.
  std::vector<double> applied_lb, applied_ub, applied_cost;
  std::vector<double> applied_rl, applied_ru;
  // Per-call scratch buffers of LambdaCleanup::run, persisted here so
  // their heap capacity is reused across nodes.  Opaque: the pair-value
  // element type lives in MipSolverDataTypes.h, which the forked
  // HighsMipSolverData.h includes after this header.
  struct Scratch;
  std::unique_ptr<Scratch> scratch;
  // BEERS_LAMBDA_CLEANUP_TRACE capture (see LambdaCleanup.cpp): this
  // worker's id in the trace (-1 before its first traced build), the tree
  // depth of the node the next run() call serves (set by the caller; -1 =
  // no tree node, e.g. the root overlay), and the trace call ids of the
  // nearest recorded ancestors by depth (parent keying).
  int trace_id = -1;
  int trace_depth = -1;
  int64_t trace_calls = 0;
  // Trace call id of the last traced run() (for the caller's 'Q' outcome
  // record), -1 when the last run() wrote no record.
  int64_t trace_last_call = -1;
  // Simplex iterations of the node LP evaluation this run() serves (set by
  // the caller; -1 = unknown, e.g. the root overlay).  Feeds the trace's 'N'
  // record.
  int64_t node_iters = -1;
  std::vector<int64_t> trace_path;
  LambdaCleanupWorker();
  ~LambdaCleanupWorker();
};

struct LambdaCleanup {
  // One row of the closure R, with its support split into float entries
  // (columns of the cleanup LP) and fixed entries (model columns held at the
  // node solution, folded into the RHS per call).
  struct Row {
    HighsInt model_row = -1;
    // Model row bounds (post runSetup's integral rounding).  For a row_pairs
    // row these are only a fallback: row-active branching tightens row bounds
    // node-locally, so the per-call bounds come from the local domain.
    double lower = 0.0;
    double upper = 0.0;
    bool is_row_pair = false;
    // Fraction of feastol this row is widened by: min(1, |presolve row
    // scale|), so the widening is at most feastol in ORIGINAL units too
    // (issue #36: enigma's stationarity rows are scaled by up to 2^-20, and a
    // flat feastol widening came back as a 1.05 row violation).
    double widen = 1.0;
    std::vector<std::pair<HighsInt, double>> float_entries;  // cleanup col idx
    std::vector<std::pair<HighsInt, double>> fixed_entries;  // model col idx
  };

  bool built = false;
  // Some row is widened by less than feastol in presolved units (Row::widen).
  bool has_narrowed_rows = false;
  // Why `built` is false, so a caller can report the ACTUAL cause instead of
  // guessing.  Three of these are reachable on a healthy solve and only one of
  // them is the closure guard: with all three consumers off build() is never
  // called at all, and a model whose pairs the presolve all resolved has none to build from.
  enum class BuildStatus {
    kNeverBuilt,      // build() has not run (runSetup not reached yet)
    kDisabled,        // all three consumers off: build() is not called
    kNoPairs,         // the model carries no pairs (all resolved in presolve)
    kClosureRefused,  // the size guard tripped, or the float set came out empty
    kOk,
  };
  BuildStatus build_status = BuildStatus::kNeverBuilt;

  // One sentence naming the cause, for the user-solution discard report.
  const char* notBuiltReason() const {
    switch (build_status) {
      case BuildStatus::kDisabled:
        return "the lambda cleanup structure is off (bilevel_dual_cleanup, "
               "bilevel_root_dual_overlay and "
               "bilevel_user_solution_dual_repair all off)";
      case BuildStatus::kNoPairs:
        return "the model carries no complementarity pairs";
      case BuildStatus::kClosureRefused:
        return "no cleanup structure (closure guard refused)";
      case BuildStatus::kNeverBuilt:
        return "the cleanup structure was never built";
      case BuildStatus::kOk:
        break;
    }
    return "built";
  }
  // True when no closure row carries fixed (node-solution-valued) entries.
  // Then the cleanup LP is the EXACT dual-completion system of the subtree
  // (stationarity involves no primal columns), and its proven infeasibility
  // under the current local domain certifies that the subtree holds no
  // KKT-feasible point BETTER THAN THE CUTOFF -- the local dual bounds
  // include cutoff-conditional tightenings (redcost fixing), so the verdict
  // is a kBoundExceeding prune, never an infeasibility claim or conflict.
  // It is a prune the FBBT propagators cannot see (row-system reasoning,
  // not interval arithmetic).  With fixed entries the restriction is to one
  // (x, y) and no such conclusion holds.
  bool rows_self_contained = false;
  // Bumped on every build (i.e. every runSetup with the flag on), so worker
  // LPs built against a pre-restart model invalidate themselves.
  int64_t generation = 0;

  std::vector<HighsInt> float_cols;      // cleanup col -> model col
  std::vector<HighsInt> cleanup_col_of;  // model col -> cleanup col, -1 fixed
  // Flat pair index -> cleanup column of the pair's dual side; -1 when that
  // dual column did not qualify for the float set (its cleaned value is then
  // simply its raw value).
  std::vector<HighsInt> pair_dual_col;
  std::vector<Row> rows;

  // Cumulative stats, reported once at end of solve.  Written from the
  // search -- by every worker of the parallel tree at once -- hence relaxed
  // atomics (RelaxedStat).
  RelaxedStat<int64_t> calls_ = 0;
  RelaxedStat<int64_t> lp_iters_ = 0;
  RelaxedStat<double> time_ = 0.0;
  // Collected only when BEERS_LAMBDA_CLEANUP_STATS is set.  Disjoint from
  // main-node LP timing: update_time_ is description/options
  // work after worker construction; solve_time_ includes the LP's
  // full solve and final validation for warm/cold/probe solves.
  // Their sum excludes construction, scoring, and result extraction.
  RelaxedStat<double> update_time_ = 0.0;
  RelaxedStat<double> solve_time_ = 0.0;
  // The pair-value pass of the calls that reach the LP (neither all pairs
  // satisfied nor skipped by the backoff), and the result extraction after
  // an Optimal solve (cleaned_float / cleaned_dual).
  RelaxedStat<double> pass_time_ = 0.0;
  RelaxedStat<double> extract_time_ = 0.0;
  RelaxedStat<int64_t> solve_calls_ = 0;
  RelaxedStat<int64_t> sparse_calls_ = 0;
  // Entries submitted / left unchanged by the sparse main-call updates.
  RelaxedStat<int64_t> bounds_changed_ = 0;
  RelaxedStat<int64_t> costs_changed_ = 0;
  RelaxedStat<int64_t> rows_changed_ = 0;
  RelaxedStat<int64_t> bounds_skipped_ = 0;
  RelaxedStat<int64_t> costs_skipped_ = 0;
  RelaxedStat<int64_t> rows_skipped_ = 0;
  RelaxedStat<int64_t> fallbacks_ = 0;
  RelaxedStat<int64_t> fallback_infeasible_ = 0;
  RelaxedStat<int64_t> fallback_iterlimit_ = 0;
  RelaxedStat<int64_t> fallback_timelimit_ = 0;
  // Calls the backoff skipped (see LambdaCleanupWorker::futile_streak);
  // not in calls_ or fallbacks_.
  RelaxedStat<int64_t> backoff_skips_ = 0;
  // run() refused or failed outright (kError): the LP could not be set up,
  // or a solve failed -- never expected.
  RelaxedStat<int64_t> fallback_error_ = 0;
  RelaxedStat<int64_t> retries_cold_ = 0;
  RelaxedStat<int64_t> infeas_prunes_ = 0;
  // Prune verdicts re-checked at the full (pre-#36) widening.
  RelaxedStat<int64_t> prune_rechecks_ = 0;
  RelaxedStat<int64_t> refused_ = 0;
  RelaxedStat<int64_t> gapzero_nodes_ = 0;
  RelaxedStat<int64_t> incumbent_attempts_ = 0;
  RelaxedStat<int64_t> incumbents_ = 0;
  RelaxedStat<int64_t> picks_changed_ = 0;
  RelaxedStat<int64_t> pairs_zeroed_ = 0;
  RelaxedStat<int64_t> pairs_violated_ = 0;
  // repairAtFixedPrimal (user-solution dual re-derivation) -- kept apart from
  // the SEARCH-side counters above so the two paths never blur.  That means
  // ALL of them, effort included: the repair used to add its simplex
  // iterations, cold retries and wall time to run()'s, and to bump fallbacks_
  // from two of its four failure exits but not the other two.  repair_lp_failed_
  // is the repair's own "no usable verdict" counter and covers all four.
  // Relaxed atomics too: the search's lambda completion of leaf points
  // calls repairAtFixedPrimal from every worker of the parallel tree.
  RelaxedStat<int64_t> repair_attempts_ = 0;  // repair LP set up (every
                                                   // failure below is one)
  RelaxedStat<int64_t> repair_lp_failed_ = 0;  // no usable LP verdict
                                                    // (setup/kError/kUnknown/
                                                    // infeasible-columns)
  RelaxedStat<int64_t> repair_lp_iters_ = 0;  // simplex iterations, this
                                                   // path only
  RelaxedStat<int64_t> repair_retries_cold_ = 0;
  RelaxedStat<double> repair_time_ = 0.0;
  RelaxedStat<int64_t> repair_within_tol_ = 0;  // residual <= the
                                                     // certification tolerance
  RelaxedStat<int64_t> repair_over_tol_ = 0;  // a completion exists, but
                                                   // not a tight one
  RelaxedStat<int64_t> repair_accepted_ = 0;  // and the incumbent gate
                                                   // then took it
  RelaxedStat<double> repair_max_residual_ = 0.0;

  // Precompute the float set F and row closure R for the current (presolved)
  // model.  Called from runSetup after the row-wise matrix and the integral
  // row-bound rounding exist; a restart lands there again and rebuilds.
  void build(const HighsMipSolverData& mipdata);

  enum class Result {
    // Structure not built, no raw-violated pair, or the LP failed to reach a
    // definitive status: caller proceeds with raw values.
    kFallback,
    // cleaned_dual (and *cleaned_float when given) are filled.
    kCleaned,
    // The self-contained dual-completion system is infeasible under the
    // node's local domain (proven by a cold solve): the subtree holds no
    // KKT-feasible point better than the cutoff and can be pruned as
    // bound-exceeding.
    kInfeasiblePrune,
  };

  // Solve the cleanup LP at the node described by (sol, localdom).
  // BEERS_LAMBDA_CLEANUP_TRACE: the caller's outcome of the worker's last
  // traced run() ('Q' record: pick changed by the cleaned duals, number of
  // branching candidates).  No-op when tracing is off or the last run()
  // wrote no record.
  static void traceOutcome(LambdaCleanupWorker& worker, bool changed,
                           int64_t num_candidates);

  // cleaned_float may be nullptr: the values then stay readable through
  // cleanedFloat(worker) until the worker's next run().
  Result run(const HighsMipSolverData& mipdata, const HighsDomain& localdom,
             const std::vector<double>& sol, LambdaCleanupWorker& worker,
             std::vector<double>& cleaned_dual,
             std::vector<double>* cleaned_float);

  // The cleanup LP's column values of the worker's last kCleaned run() (by
  // cleanup column), without a copy; nullptr when the worker has no LP.
  // Valid until the worker's next run() / repairAtFixedPrimal.
  static const std::vector<double>* cleanedFloat(
      const LambdaCleanupWorker& worker);

  // ---------------------------------------------------------------------
  // Re-derive a candidate's DUALS at a fixed primal point.
  //
  // A heuristic that solves the follower independently (greedy's own LP,
  // PADM's 2nd block) returns whichever optimal dual basis its LP landed on.
  // That basis knows nothing about the KKT model's dual-side presolve
  // reductions -- dead rows, released bounds, duality-fixed sides, elastic
  // lambda pins, C1.d dominated bounds -- each of which pins a dual column
  // to zero.  A violating vector is discarded whole at the user-solution
  // gate, losing a candidate that was often the optimum.  See
  // beers/docs (heuristic dual injection) for how that lost an
  // instance.
  //
  // Rather than repair per rule, discard the candidate's duals and solve for
  // them: with (x, y) FIXED, complementarity stops being a disjunction --
  // a pair whose primal side is slack forces its dual to zero, a tight one
  // leaves it free, and both are plain bound fixings.  What remains is an LP
  // over the dual block: stationarity, dual signs, and the model's own
  // column bounds (which ARE the presolve pins).  Feasible => consistent
  // duals, by construction respecting every reduction, present and future.
  // Infeasible => this (x, y) admits no KKT completion and the candidate is
  // genuinely not bilevel-feasible.
  //
  // Distinct from run() on purpose: run() answers a BRANCHING question
  // (minimum-gap lambda for pair scores) and preconditions on an existing
  // violated pair, which a candidate need not have.  This answers a
  // CERTIFICATION question and always solves.
  //
  // MIN-VIOLATION, not feasibility-with-slack.  run() widens every closure
  // row by feastol before solving, because for BRANCHING a witness that
  // satisfies stationarity to within feastol is no worse than the raw dual
  // vertex, which satisfies it only to tolerance anyway.  For CERTIFICATION
  // that slack is precisely what the incumbent gate measures and rejects: the
  // relaxed LP is free to spend the whole feastol on any row, and it does
  // (measured on atlanta-ip_0_100: bound and complementarity violations gone,
  // a fresh row violation of ~feastol in their place).  So the closure rows
  // keep their EXACT bounds and each gets elastic slack columns priced at 1;
  // the LP then minimises the total row violation and reports the achieved
  // one.  A candidate that admits an exact dual completion gets residual 0
  // instead of "0 to feastol"; one that does not degrades to the smallest
  // miss instead of an arbitrary feasible-by-slack point.
  //
  // TOLERANCE CONTRACT: everything here is measured against the tolerance the
  // CERTIFICATION GATE applies -- HighsMipSolver::solutionFeasible's
  // options_mip_->mip_feasibility_tolerance -- read from that one place and
  // used for both the complementarity fixings and the residual acceptance
  // test.  Nothing may be loosened to make a candidate pass: a point that
  // only survives a looser tolerance than the gate applies is a point the
  // gate is right to reject.
  //
  // Column bounds come from the MODEL, never from a HighsDomain: worker
  // domains carry cutoff-conditional redcost tightenings, and certifying a
  // candidate against those could exclude a valid optimum.
  //
  // `sol` and `repaired` are REDUCED-space model vectors and must NOT alias.
  // On success (return true) the float columns of `repaired` carry the
  // re-derived duals and `residual` is the largest closure-row violation
  // attained; every other column is untouched, so a dual column outside the
  // float set keeps the candidate's own value (the caller re-certifies, so
  // that is a missed repair, never an unsound one).  On false `repaired` is
  // left exactly as passed in, and `residual` is the measured miss when the
  // LP produced one and kHighsInf when it did not.
  // ---------------------------------------------------------------------
  bool repairAtFixedPrimal(const HighsMipSolverData& mipdata,
                           const std::vector<double>& sol,
                           LambdaCleanupWorker& worker,
                           std::vector<double>& repaired, double& residual);

  // What the LAST repairAtFixedPrimal call concluded.  `residual` alone cannot
  // carry this: kHighsInf means both "the LP hit its iteration limit" and "the
  // COLUMN bounds are infeasible, so this (x, y) admits no KKT completion",
  // and those are opposite statements about the candidate.
  enum class RepairVerdict {
    kNotAttempted,     // no structure, no float set, or the LP could not be
                       // described (rebuild required)
    kNoVerdict,        // iteration limit / kUnknown: says nothing about (x, y)
    kNoCompletion,     // proven infeasible: this (x, y) has no KKT completion
    kOverTolerance,    // a completion exists, but outside the gate's tolerance
    kWithinTolerance,  // duals re-derived; `repaired` is filled
  };
  RelaxedStat<RepairVerdict> last_repair_verdict =
      RepairVerdict::kNotAttempted;

  // One sentence for the user-solution discard report.
  const char* repairNote() const {
    switch (last_repair_verdict) {
      case RepairVerdict::kNotAttempted:
        return "the auxiliary LP could not be set up";
      case RepairVerdict::kNoVerdict:
        return "the auxiliary LP reached no verdict";
      case RepairVerdict::kNoCompletion:
        return "this point admits no KKT dual completion";
      case RepairVerdict::kOverTolerance:
        return "no dual completion within the tolerance";
      case RepairVerdict::kWithinTolerance:
        break;
    }
    return "the duals were re-derived";
  }
};

// The clamped pair values the last LambdaCleanup::run call on `worker`
// computed at the node solution `sol` (same vector object) and its local
// domain, or nullptr.  The caller guarantees the local domain did not change
// since that call.
const std::vector<ComplementarityPairValue>* lambdaCleanupPairValues(
    const LambdaCleanupWorker& worker, const std::vector<double>& sol);
// For the pair values lambdaCleanupPairValues returns, one byte per pair,
// nonzero exactly when the pair passes the branching loop's candidate test
// (valid and !(violation <= feastol), feastol = mipdata.feastol), or nullptr
// when the last run() did not maintain the flags.
const uint8_t* lambdaCleanupCandidateFlags(
    const LambdaCleanupWorker& worker, const std::vector<double>& sol);

}  // namespace mip
}  // namespace beers

#endif
