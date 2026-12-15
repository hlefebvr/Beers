/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/MipSolverDataTypes.h
 * @brief Beers types of the forked MIP solver data: the per-solve state and
 * statistics of the complementarity branching-point strategies, and (from
 * ComplementarityPairValue.h) one complementarity pair evaluated at a
 * solution.
 */
#ifndef BEERS_MIP_MIP_SOLVER_DATA_TYPES_H_
#define BEERS_MIP_MIP_SOLVER_DATA_TYPES_H_

#include <mutex>

#include "beers/mip/ComplementarityPairValue.h"
#include "mip/HighsLpRelaxation.h"

namespace beers {
namespace mip {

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
