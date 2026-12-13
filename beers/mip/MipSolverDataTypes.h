/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/MipSolverDataTypes.h
 * @brief Beers types of the forked MIP solver data: one complementarity pair
 * evaluated at a solution, and the per-solve state and statistics of the
 * complementarity branching-point strategies.
 */
#ifndef BEERS_MIP_MIP_SOLVER_DATA_TYPES_H_
#define BEERS_MIP_MIP_SOLVER_DATA_TYPES_H_

#include <mutex>

#include "mip/HighsDomainChange.h"
#include "mip/HighsLpRelaxation.h"

namespace beers {
namespace mip {

// One complementarity pair evaluated at a column solution.  The primal side
// is the column's RESIDUAL from the pair's reference bound (column pairs --
// value - bound_val for a lower-side pair, bound_val - value for an
// upper-side one; every historic pair has bound_val == 0 and lower side, so
// this is the plain column value there) or the residual of the inequality
// row to its active bound (row pairs); the dual side is always a column
// value.  The violation is min(|primal|, |dual|) -- a PER-PART test,
// deliberately not the product s*lambda, which is scale-sensitive: a tiny
// residual times a large dual falsely trips it and wrongly rejects the
// optimum.  Magnitudes are compared because LP tolerance can make either
// part slightly negative, which would otherwise dominate the min and hide
// a real violation.
struct ComplementarityPairValue {
  // false when an index does not address the given solution (out of range);
  // such a pair is skipped, not treated as feasible or violated.
  bool valid = false;
  bool is_row = false;
  HighsInt primal_col = -1;  // column pairs only
  HighsInt row = -1;         // row pairs only
  HighsInt dual_col = -1;
  double primal = 0.0;
  double dual = 0.0;
  double violation = 0.0;
  // Column pairs: the bound change the primal-tight child imposes to pin
  // primal_col AT the pair's reference bound (mirror of row_* below).  For
  // a lower-side pair that is {kUpper, bound_val} -- historically
  // {kUpper, 0} -- and for an upper-side pair {kLower, bound_val}.
  double col_boundval = 0.0;
  HighsBoundType col_boundtype = HighsBoundType::kUpper;
  // Column pairs: the (clamped) column VALUE of the primal member --
  // distinct from `primal`, which is its residual from the reference
  // bound.  Branching points and pseudocost deltas need the value (delta =
  // boundval - value is then automatically signed by side); violation
  // tests need the residual.  They coincided historically (bound_val 0).
  double col_value = 0.0;
  // Row pairs only: the row activity, and the bound that the primal-tight
  // child imposes to force the row to equality.
  double row_activity = 0.0;
  double row_boundval = 0.0;
  HighsBoundType row_boundtype = HighsBoundType::kLower;
};

// Per-solve state of the complementarity branching-point strategy
// (beers/mip/ComplementarityBranching.h,
// ComplementarityBranchingPointStrategy).
// Written only by the strategy; shared by every search (worker, dive) of one
// solve and kept across restarts, so a decision taken once holds for the
// whole solve.  The searches of the parallel tree (the default at -j >= 2)
// run concurrently: a strategy reads and writes this state only while
// holding `mutex`.
struct ComplBranchPointSolveState {
  std::mutex mutex;
  // Strategy-defined decision, -1 undecided.  The built-in "auto" strategy:
  // 0 node point, 1 face-canonical point.
  int decision = -1;
};

// Engine-side statistics of the branching-point strategies of one solve:
// the face LPs (HighsLpRelaxation::faceCanonicalPoint) and what the engine
// did with the strategy points.  Each search tallies a node locally and
// adds it here under `mutex`; printed at the end of the solve when
// BEERS_FACE_CANON_STATS is set.
struct ComplBranchPointStats {
  std::mutex mutex;
  HighsLpRelaxation::FaceCanonStats lp;
  long long used = 0, fallback = 0, incumbents = 0, prunes = 0, resolved = 0;
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_MIP_SOLVER_DATA_TYPES_H_
