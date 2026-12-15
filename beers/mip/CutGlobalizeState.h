/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/CutGlobalizeState.h
 * @brief The shared regime of the complementarity node cuts that
 * HighsMipSolverData holds for one search phase: whether locally derived
 * cuts are made global (the globalization kill-switch) and whether node
 * cuts are generated at all (the cut-usefulness detector).
 */
#ifndef BEERS_MIP_CUT_GLOBALIZE_STATE_H_
#define BEERS_MIP_CUT_GLOBALIZE_STATE_H_

#include <atomic>

#include "util/HighsInt.h"

namespace beers {
namespace mip {

// Held once per HighsMipSolverData (its cut_globalize_); a sub-MIP
// constructs its own at the initial values below.  Both regimes are
// decided on the aggregate sample of every separator of the search, so
// each worker decides as the serial search does.  The separators write and
// read the members from the thread that separates: the main thread at the
// root, every tree worker at its nodes (the barrier loop's workers and the
// asynchronous tree's workers run concurrently at -j >= 2), so every member
// is atomic.  runSetup resets the members (reset()) at the start of each
// search phase, before any worker runs.
struct CutGlobalizeState {
  // Globalization kill-switch of the complementarity node cuts
  // (ComplementarityCuts): attempts counts the shifted-apex attempts,
  // margin_dead those whose margins did not survive the shift.  Once
  // kGlobalizeMinAttempts attempts per worker have accrued,
  // decideGlobalizePhase moves the phase from probing to active, or to
  // disabled when the margin-death rate marks the instance pathological
  // (the general* family, where re-enabling the cuts per worker freezes
  // the bound); active may still move to disabled, never back.  The phase
  // decides whether poolGlobalCut buffers, pools or drops a cut and
  // whether a node separates globalizable cuts at all.
  // phase: 0 = probing, 1 = active, 2 = disabled.
  std::atomic<HighsInt> globalize_attempts_{0};
  std::atomic<HighsInt> globalize_margin_dead_{0};
  std::atomic<int> globalize_phase_{0};

  // Cut-usefulness detector of all complementarity node cuts
  // (HighsSeparation::separate): rounds counts the separation rounds,
  // improving those that lifted the LP bound.  After the probing window
  // the phase keeps the node cuts, or disables them when too few rounds
  // lifted the bound (bound-neutral churn that inflates the tree on the
  // general* family); ComplementarityCuts then generates no node cuts.
  // phase: 0 = probing, 1 = keep, 2 = disabled.
  std::atomic<HighsInt> cutuse_rounds_{0};
  std::atomic<HighsInt> cutuse_improving_{0};
  std::atomic<int> cutuse_phase_{0};

  // A fresh regime for a search phase (runSetup).
  void reset() {
    globalize_attempts_.store(0);
    globalize_margin_dead_.store(0);
    globalize_phase_.store(0);
    cutuse_rounds_.store(0);
    cutuse_improving_.store(0);
    cutuse_phase_.store(0);
  }
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_CUT_GLOBALIZE_STATE_H_
