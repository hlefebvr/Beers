/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/HeuristicCandidate.h
 * @brief Whether a candidate handed to the solution certifier comes from a
 * Beers heuristic, and whether its rejection is reported.
 */
#ifndef BEERS_MIP_HEURISTIC_CANDIDATE_H_
#define BEERS_MIP_HEURISTIC_CANDIDATE_H_

#include "beers/data/env_flag.hpp"
#include "lp_data/HighsCallback.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"

namespace beers {
namespace mip {

// The certification hook is also used by Beers' own heuristics. Their
// routine rejected candidates are diagnostics; an external user's rejection
// remains visible without verbose logging.
inline bool internalHeuristicCandidate(const HighsMipSolver& solver) {
  if (!solver.callback_) return false;
  const int src = solver.callback_->data_in.user_solution_source;
  return src == kSolutionSourceBilevelCompletion ||
         src == kSolutionSourceBilevelPolish ||
         src == kSolutionSourceBilevelPadm ||
         src == kSolutionSourceBilevelVertex;
}

inline bool reportCandidate(const HighsMipSolver& solver) {
  return !internalHeuristicCandidate(solver) || beers::util::beers_verbose();
}

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_HEURISTIC_CANDIDATE_H_
