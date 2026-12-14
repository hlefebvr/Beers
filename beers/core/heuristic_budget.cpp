// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies of HeuristicBudget (see heuristic_budget.h):
///         the root-heuristic wall/tick pool sizing and draw-down
///         (heur_pool_size/heur_budget/wall_left/heur_clock, ...).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/core/heuristic_budget.h>

#include <algorithm>

#include <beers/util/env_flag.hpp>

namespace beers::core
{
HeuristicBudget::Real
HeuristicBudget::heur_pool_left() const
      {
        return std::max(Real(0), heur_pool_ - heur_spent_);
      }

HeuristicBudget::Real
HeuristicBudget::heur_pool_size() const
      {
        // Strict parse: a word (off, ...) warns and keeps 0.05.  A number
        // <= 0 stops the run at startup (retired_environment_error).
        const Real frac =
          Real(::beers::util::beers_env_number("BEERS_HEUR_POOL_FRAC",
                                                      0.05));
        return std::max(Real(2), frac * bnb_time_limit);
      }

HeuristicBudget::Real
HeuristicBudget::heur_clock(const HighsCallbackOutput* d)
      {
        return det_effort()
          ? Real(d->synthetic_ticks) / det_ticks_per_sec()
          : Real(d->running_time);
      }

void
HeuristicBudget::note_callback_entry(const HighsCallbackOutput* d)
      {
        heur_wall_at_entry_ = Real(d->running_time);
        heur_wall_anchor_   = std::chrono::steady_clock::now();
        heur_wall_valid_    = true;
      }

HeuristicBudget::Real
HeuristicBudget::wall_left(const HighsCallbackOutput* d) const
      {
        const Real limit = wall_budget_ >= Real(0)
          ? wall_budget_ : bnb_time_limit;
        if (!heur_wall_valid_)              // no entry recorded: fall back to
          return limit                      // the snapshot, never worse than
                 - Real(d->running_time);   // the old behaviour
        return limit - heur_wall_at_entry_
          - std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - heur_wall_anchor_).count();
      }

HeuristicBudget::Real
HeuristicBudget::heur_budget(Real cap, Real floor,
                       const HighsCallbackOutput* d) const
      {
        // Keep the nominal work allowance independent of elapsed wall time.
        // Each engine separately receives the live global hard deadline.
        // Wall mode retains its optional phase-cap clamp.
        const Real tick_left = bnb_time_left(d);
        Real left = tick_left;
        if (!det_effort())
          {
            left = std::min(left, std::max(Real(0), wall_left(d)));
          }
        return std::max(floor, std::min(cap, left));
      }

bool
HeuristicBudget::node_heur_pool_exhausted(Real node_heur_wall) const
      {
        return node_heur_wall >=
               kNodeHeurPoolFrac * bnb_time_limit;
      }

} // namespace beers::core
