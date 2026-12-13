/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/MipSolverHelpers.h
 * @brief Free helpers of the forked MIP solver: the bilevel status names
 * and the [root-timing] block of a root evaluation.
 */
#ifndef BEERS_MIP_MIP_SOLVER_HELPERS_H_
#define BEERS_MIP_MIP_SOLVER_HELPERS_H_

#include <string>

#include "lp_data/HighsModelUtils.h"
#include "mip/HighsMipSolver.h"

namespace beers {
namespace mip {

// A bilevel run names two statuses its own way (issue #156): the target
// stop as the solver reports it (Solver::exit_msg), and a ray as one of the
// relaxation, which does not decide the bilevel problem (the report's
// Reason row says so).  Every other status keeps HiGHS's name.
std::string bilevelStatusText(HighsModelStatus status);

// Baseline snapshot for the [root-timing] block: taken at the start of a
// root phase, deltas printed at its end (see reportRootTimingBlock).
struct RootTimingBaseline {
  double lp0, sep0, rc0, pr0, heur0, t0;
};

// --- [root-timing] block (per root evaluation) --- diagnostic, -V only.
void reportRootTimingBlock(const HighsMipSolver& solver,
                           HighsInt& root_eval_index,
                           const double root_timing_presolve,
                           const double root_timing_setup,
                           const RootTimingBaseline& base);

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_MIP_SOLVER_HELPERS_H_
