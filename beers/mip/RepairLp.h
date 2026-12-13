/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/RepairLp.h
 * @brief The certification repair LP of the forked MIP solver data: its
 * construction and the tick budget of its warm solves.
 */
#ifndef BEERS_MIP_REPAIR_LP_H_
#define BEERS_MIP_REPAIR_LP_H_

#include <memory>
#include <vector>

#include "beers/lp_iface/BeersObjectLp.h"
#include "mip/HighsMipSolver.h"

namespace beers {
namespace mip {

// One persistent certification repair LP per HighsMipSolverData, re-solved
// warm (the CLNS budget relies on it).  A cold solve presolves unless mip_root_presolve_only: HiGHS
// skips presolve whenever the LP holds a basis, so the warm re-solves of the
// persistent LP never presolve.  An unpresolved cold solve is cheaper on
// xuLarge1000-1 (0.14 vs 0.77 s) but fails supportcase12_0_100's repair
// after 101 863 iterations at -t 300, where the presolved solve certifies in
// 64 491 (2026-09-30).
// A warm repair solve may spend this many times the persistent LP's last
// optimal cold solve's ticks, and at least the floor (see
// transformNewIntegerFeasibleSolution).
const double kRepairWarmTickFactor = 2.0;
const double kRepairWarmTickFloor = 1e6;

// A new repair LP: orig_model_ with integrality and the complementarity
// pairs cleared (the repair enforces complementarity through its pinned
// bounds, and solutionFeasible re-checks it on the result) and the given
// bounds.  nullptr when no LP could be set up (the repair then fails).
std::unique_ptr<BeersObjectLp> newRepairLp(
    const HighsMipSolver& mipsolver, const std::vector<double>& col_lower,
    const std::vector<double>& col_upper, const std::vector<double>& row_lower,
    const std::vector<double>& row_upper);

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_REPAIR_LP_H_
