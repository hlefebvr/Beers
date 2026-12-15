/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/SdRootState.h
 * @brief The state of the strong-duality root rows that HighsMipSolverData
 * holds between presolve and the root: whether the aggregated rows were
 * delivered, the plain LP's point and the first LP's basis and cost that
 * seed the root LP.  The template remap's seconds are a tally in
 * MipCounters.
 *
 * The SD root block (SdRootAggregate.cpp: addSdRootAggregateModelRows and
 * the first-LP solve) writes it; seedRootLpFromFirstLp
 * (MipSolverDataRoot.cpp), evaluateRootNode and the heuristic hook's
 * publication read it.
 */
#ifndef BEERS_MIP_SD_ROOT_STATE_H_
#define BEERS_MIP_SD_ROOT_STATE_H_

#include <vector>

#include "lp_data/HStruct.h"
#include "util/HighsInt.h"

namespace beers {
namespace mip {

// Held once per HighsMipSolverData (its sd_root_); a sub-MIP constructs its
// own at the initial values below.  Written and read on the solving thread
// during presolve and the root evaluation, before any tree worker runs.
// performRestart drops sd_plain_lp_sol; the other members are consumed or
// replaced by the block and by seedRootLpFromFirstLp, never reset at a
// restart.
struct SdRootState {
  // Root SD aggregation delivered as permanent model rows at the end of
  // presolve (addSdRootAggregateModelRows).  Never reset: one derivation
  // per solve, restart presolve reduces the rows with the rest of the model.
  bool sd_root_agg_rows_done = false;
  // The optimal point of the plain LP (the presolved model without the SD
  // corner rows and the aggregated row), solved by the SD root block where
  // it appends an aggregated row, in presolved-model column space.
  // Published at the first-root-LP and end-of-root origins ALONGSIDE the
  // root point (as `mip_solution_alt`) where it differs from it, so the
  // root heuristics also run from a point that does not depend on which
  // optimal vertex the root LP returned, and keep whichever incumbent is
  // better.  Empty without an aggregated row, when the plain LP did not
  // solve to optimality, or with the option off.  Sized in the PRESOLVED
  // column space of the moment it was captured; a restart drops it (its
  // presolve can shift or scale the columns it keeps), and the publish site
  // re-checks its size against mipsolver.numCol().
  std::vector<double> sd_plain_lp_sol;
  // The first root LP's optimal basis (docs/sd_architecture.md).  The root
  // LP is the first LP, plus the aggregated row when one was appended, so it
  // is seeded with this basis (that row basic) and re-solved warm.
  // Consumed once by seedRootLpFromFirstLp.
  HighsBasis sd_first_lp_basis;
  // The first LP's simplex iterations behind sd_first_lp_basis: credited
  // to the seeded root solve (HighsLpRelaxation::creditRootWork).
  HighsInt sd_first_lp_iters = 0;
  // ... and its simplex ticks (the first LP solves on its own LP object, so
  // the main LP's tick counter never sees them); added to root_seed_ticks_
  // by seedRootLpFromFirstLp.
  double sd_first_lp_ticks = 0.0;
  // Ticks of a cold root solve done elsewhere for the seeded first root LP
  // (the SD root block's first LP), added to
  // HighsMipSolverData::firstlp_ticks_ (issue #46).
  double root_seed_ticks_ = 0.0;
  // Set by the SD root block when sd_first_lp_basis is to seed the root LP.
  bool sd_seed_root_lp = false;
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_SD_ROOT_STATE_H_
