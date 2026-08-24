/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef MIP_HIGHS_LAMBDA_CLEANUP_H_
#define MIP_HIGHS_LAMBDA_CLEANUP_H_

#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

#include "util/HighsInt.h"

class Highs;
class HighsDomain;
struct HighsMipSolverData;

// HBS_LAMBDA_CLEANUP -- canonical dual values for complementarity pair
// branching.  DEFAULT ON; HBS_LAMBDA_CLEANUP=0 disables it.
//
// The KKT reformulation's node LPs are structurally degenerate in the dual
// block: dual columns carry zero objective cost and are pinned only by
// stationarity rows over dual columns, so the lambda values at an LP vertex
// are pivot-order luck, and value-based pair branching scores pairs off that
// arbitrary vertex.  The cleanup solves a small auxiliary LP that, holding
// everything else fixed at the node solution, finds the minimum-gap lambda:
// min sum_pairs w_i * lambda_i, w_i = 1 per violated-partner pair by default
// (HBS_LAMBDA_CLEANUP_W=gap restores w_i = |partner value|, which makes the
// objective the TRUE complementarity gap -- docs/lambda_cleanup.md for why
// uniform measures better).  lambda_i > 0 at that optimum means
// stationarity plus the node's fixings FORCE the violation (a load-bearing
// pair); optimum 0 means every violated pair's dual can be driven to zero, so
// a fully complementary point exists at this (x, y) and the overlay is an
// incumbent candidate.
//
// Pair scoring then uses HBS_LAMBDA_CLEANUP_RANK: "product" (default) scores
// |raw primal| * |cleaned dual|; "veto" scores with the raw dual but admits
// only pairs whose cleaned dual stayed positive.  See HighsSearch.cpp.
//
// Soundness contract: cleaned values are used ONLY for (a) pair scoring,
// (b) assembling incumbent candidates that addIncumbent independently
// re-certifies (complementarity + original-space feasibility).  They are
// never written into the LP solver's solution, pseudocost observations, or
// any domain.  The cleanup LP uses model rows only, not cuts: branching
// guidance wants what stationarity + fixings force, and incumbent candidates
// are re-verified against the original model where any valid cut is implied.

// True iff HBS_LAMBDA_CLEANUP is set (cached; one value per process).
bool lambdaCleanupEnabled();

// Per-HighsSearch solver state: a persistent Highs instance so the warm basis
// survives across nodes (per call only costs and bounds change).  Owned by
// the search, not the shared mipdata, so concurrent workers never share an LP.
struct HighsLambdaCleanupWorker {
  std::unique_ptr<Highs> lp;
  // Structure generation the LP was built from; a mismatch (MIP restart
  // rebuilt the structure for a re-presolved model) forces a rebuild.
  int64_t generation = -1;
  // Columns given a nonzero cost by the previous call, so the objective swap
  // stays sparse (mirrors optimize_over in kkt_reformulation.hpp).
  std::vector<HighsInt> cost_cols;
  // Per-call scratch buffers of HighsLambdaCleanup::run, persisted here so
  // their heap capacity is reused across nodes.  Opaque: the pair-value
  // element type lives in HighsMipSolverData.h, which includes this header.
  struct Scratch;
  std::unique_ptr<Scratch> scratch;
  HighsLambdaCleanupWorker();
  ~HighsLambdaCleanupWorker();
};

struct HighsLambdaCleanup {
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
    std::vector<std::pair<HighsInt, double>> float_entries;  // cleanup col idx
    std::vector<std::pair<HighsInt, double>> fixed_entries;  // model col idx
  };

  bool built = false;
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

  // Cumulative stats, reported once at end of solve (plain members written
  // from the search, same convention as the compl_prop_* counters).
  int64_t calls_ = 0;
  int64_t lp_iters_ = 0;
  double time_ = 0.0;
  int64_t fallbacks_ = 0;
  int64_t fallback_infeasible_ = 0;
  int64_t fallback_iterlimit_ = 0;
  int64_t retries_cold_ = 0;
  int64_t infeas_prunes_ = 0;
  int64_t refused_ = 0;
  int64_t gapzero_nodes_ = 0;
  int64_t incumbent_attempts_ = 0;
  int64_t incumbents_ = 0;
  int64_t picks_changed_ = 0;
  int64_t pairs_zeroed_ = 0;
  int64_t pairs_violated_ = 0;

  // Precompute the float set F and row closure R for the current (presolved)
  // model.  Called from runSetup after the row-wise matrix and the integral
  // row-bound rounding exist; a restart lands there again and rebuilds.
  void build(const HighsMipSolverData& mipdata);

  enum class Result {
    // Structure not built, no raw-violated pair, or the LP failed to reach a
    // definitive status: caller proceeds with raw values.
    kFallback,
    // cleaned_dual / cleaned_float are filled.
    kCleaned,
    // The self-contained dual-completion system is infeasible under the
    // node's local domain (proven by a cold solve): the subtree holds no
    // KKT-feasible point better than the cutoff and can be pruned as
    // bound-exceeding.
    kInfeasiblePrune,
  };

  // Solve the cleanup LP at the node described by (sol, localdom).
  Result run(const HighsMipSolverData& mipdata, const HighsDomain& localdom,
             const std::vector<double>& sol, HighsLambdaCleanupWorker& worker,
             std::vector<double>& cleaned_dual,
             std::vector<double>& cleaned_float);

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
  // highs/bilevel/docs (heuristic dual injection) for how that lost an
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
  // Column bounds come from the MODEL, never from a HighsDomain: worker
  // domains carry cutoff-conditional redcost tightenings, and certifying a
  // candidate against those could exclude a valid optimum.
  //
  // `sol` and `repaired` are REDUCED-space model vectors.  On success the
  // float columns of `repaired` carry the re-derived duals; every other
  // column is untouched, so a dual column outside the float set keeps the
  // candidate's own value (addIncumbent re-certifies, so that is a missed
  // repair, never an unsound one).  Pass the GLOBAL domain: this certifies a
  // candidate rather than describing a node.
  // ---------------------------------------------------------------------
  bool repairAtFixedPrimal(const HighsMipSolverData& mipdata,
                           const std::vector<double>& sol,
                           HighsLambdaCleanupWorker& worker,
                           std::vector<double>& repaired);
};

#endif
