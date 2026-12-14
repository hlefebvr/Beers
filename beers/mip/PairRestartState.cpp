/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/PairRestartState.cpp
 * @brief The members of the pair restart policy state that touch only it.
 */
#include "beers/mip/PairRestartState.h"

#include "lp_data/HighsLp.h"
#include "mip/HighsDomain.h"

namespace beers {
namespace mip {

void PairRestartState::clearCheck() {
  check_decided_pairs = 0;
  check_open_pairs = 0;
  check_proved = false;
  check_probe_pairs = 0;
  check_time = -1.0;
  check_decisions.clear();
}

// The stall flag says that a rebuild came back byte-identical.  It goes
// stale once the global domain has tightened the bounds of a tenth of the
// columns past the model's (kDecidedPercent, the rate the check uses for
// pairs): a rebuild then changes the model by itself, and its root
// re-separates on the tighter bounds (weish11.dat-50 -r mip-lp, seed 11: the
// declined rebuild's root lifts the bound from 406.27 to 425.46 in 215
// separation rounds).  The pair count of the check does not see that.
bool PairRestartState::cutoffCheckApplies(const HighsLp& model,
                                          const HighsDomain& dom,
                                          double feastol) {
  check_tightened_cols = 0;
  if (!rebuild_stalled) return false;
  for (HighsInt j = 0; j < model.num_col_; ++j)
    if (dom.col_lower_[j] > model.col_lower_[j] + feastol ||
        dom.col_upper_[j] < model.col_upper_[j] - feastol)
      ++check_tightened_cols;
  return check_tightened_cols <
         0.01 * kDecidedPercent * double(model.num_col_);
}

void PairRestartState::requestGuessedCutoffRestart(double ub) {
  guessed_cutoff_ub.store(ub, std::memory_order_relaxed);
}

double PairRestartState::guessedCutoffRequest() const {
  return guessed_cutoff_ub.load(std::memory_order_relaxed);
}

void PairRestartState::dropGuessedCutoffRequest() {
  guessed_cutoff_ub.store(kHighsInf, std::memory_order_relaxed);
}

}  // namespace mip
}  // namespace beers
