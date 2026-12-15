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
#include <cstdint>

#include "util/HighsInt.h"

namespace beers {
namespace mip {

// The phase of a cut regime.  A phase moves forward only: probing to
// active or to disabled, active to disabled (the globalization kill-switch
// alone), never back.  For the cut-usefulness detector, active means the
// node cuts are kept.
enum class CutPhase : int { kProbing = 0, kActive = 1, kDisabled = 2 };

// Held once per HighsMipSolverData (its cut_globalize_); a sub-MIP
// constructs its own at the initial values below.  Both regimes are
// decided on the aggregate sample of every separator of the search, so
// each worker decides as the serial search does.  The separators write and
// read the members from the thread that separates: the main thread at the
// root, every tree worker at its nodes (the barrier loop's workers and the
// asynchronous tree's workers run concurrently at -j >= 2), so every member
// is atomic.  runSetup resets the members (reset()) at the start of each
// search phase, before any worker runs.
class CutGlobalizeState {
 public:
  // The globalization phase, as the separators read it (relaxed).
  CutPhase globalizePhase() const {
    return globalize_phase_.load(std::memory_order_relaxed);
  }
  // The cut-usefulness phase, as the separators read it (relaxed).
  CutPhase cutUsePhase() const {
    return cutuse_phase_.load(std::memory_order_relaxed);
  }

  // One shifted-apex attempt of the globalization, and one whose margins
  // did not survive the shift.
  void noteGlobalizeAttempt() { ++globalize_attempts_; }
  void noteGlobalizeMarginDead() { ++globalize_margin_dead_; }

  // The globalization decision on the aggregate sample.  Nothing changes
  // while the phase is disabled or fewer than min_attempts attempts have
  // accrued; the result is then false.  Otherwise the phase moves to
  // disabled when more than max_margin_dead of the attempts lost their
  // margins (from probing or active), else from probing to active; the
  // result is true and `pool` says whether the probing buffers are pooled
  // (the phase is active) or discarded.
  bool decideGlobalize(int64_t min_attempts, double max_margin_dead,
                       bool& pool) {
    CutPhase cur = globalize_phase_.load(std::memory_order_relaxed);
    if (cur == CutPhase::kDisabled) return false;  // terminal
    const int64_t att = globalize_attempts_.load();
    if (att < min_attempts) return false;
    const bool pathological =
        globalize_margin_dead_.load() > max_margin_dead * att;
    if (pathological) {
      // Advance to disabled from wherever we are (probing or active).
      while (cur != CutPhase::kDisabled &&
             !globalize_phase_.compare_exchange_weak(cur,
                                                     CutPhase::kDisabled)) {
      }
      pool = false;
    } else {
      if (cur == CutPhase::kProbing)
        globalize_phase_.compare_exchange_strong(cur, CutPhase::kActive);
      pool = globalize_phase_.load() == CutPhase::kActive;
    }
    return true;
  }

  // One separation round of the cut-usefulness detector: `improved` says
  // whether it lifted the LP bound.  After `window` rounds the phase moves
  // from probing to disabled when fewer than minfrac of the rounds
  // improved, else to active (the node cuts are kept).
  void recordSeparationRound(bool improved, HighsInt window, double minfrac) {
    const HighsInt r = ++cutuse_rounds_;
    if (improved) ++cutuse_improving_;
    if (cutuse_phase_.load(std::memory_order_relaxed) == CutPhase::kProbing &&
        r >= window) {
      const CutPhase decision = cutuse_improving_.load() < minfrac * r
                                    ? CutPhase::kDisabled
                                    : CutPhase::kActive;
      CutPhase expected = CutPhase::kProbing;
      cutuse_phase_.compare_exchange_strong(expected, decision);
    }
  }

  // A fresh regime for a search phase (runSetup).
  void reset() {
    globalize_attempts_.store(0);
    globalize_margin_dead_.store(0);
    globalize_phase_.store(CutPhase::kProbing);
    cutuse_rounds_.store(0);
    cutuse_improving_.store(0);
    cutuse_phase_.store(CutPhase::kProbing);
  }

 private:
  // Globalization kill-switch of the complementarity node cuts
  // (ComplementarityCuts): attempts counts the shifted-apex attempts,
  // margin_dead those whose margins did not survive the shift.  Once
  // kGlobalizeMinAttempts attempts per worker have accrued,
  // decideGlobalize moves the phase from probing to active, or to
  // disabled when the margin-death rate marks the instance pathological
  // (the general* family, where re-enabling the cuts per worker freezes
  // the bound); active may still move to disabled, never back.  The phase
  // decides whether poolGlobalCut buffers, pools or drops a cut and
  // whether a node separates globalizable cuts at all.
  std::atomic<HighsInt> globalize_attempts_{0};
  std::atomic<HighsInt> globalize_margin_dead_{0};
  std::atomic<CutPhase> globalize_phase_{CutPhase::kProbing};

  // Cut-usefulness detector of all complementarity node cuts
  // (HighsSeparation::separate): rounds counts the separation rounds,
  // improving those that lifted the LP bound.  After the probing window
  // the phase keeps the node cuts (active), or disables them when too few
  // rounds lifted the bound (bound-neutral churn that inflates the tree on
  // the general* family); ComplementarityCuts then generates no node cuts.
  std::atomic<HighsInt> cutuse_rounds_{0};
  std::atomic<HighsInt> cutuse_improving_{0};
  std::atomic<CutPhase> cutuse_phase_{CutPhase::kProbing};
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_CUT_GLOBALIZE_STATE_H_
