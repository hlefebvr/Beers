// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for HeurManager's budget helpers (see
///         heur_manager.h): the root-heuristic wall/tick pool sizing and
///         draw-down (heur_pool_size/heur_budget/wall_left/heur_clock, ...).
///         All heuristic STATE and the one-line accessors stay in the header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <bilevel/core/heur_manager.h>

namespace highs::bilevel::core
{
HeurManager::Real
HeurManager::heur_pool_left() const
      {
        return heur_all_ ? heur_pool_
                         : std::max(Real(0), heur_pool_ - heur_spent_);
      }

HeurManager::Real
HeurManager::heur_pool_size(const HighsCallbackOutput* d) const
      {
        Real frac = Real(0.05);
        if (const char* f = std::getenv("HBS_HEUR_POOL_FRAC"))
          frac = Real(std::atof(f));
        if (frac > Real(0))
          return std::max(Real(2), frac * padm_opts_.bnb_time_limit);
        // --- legacy: pool sized from the root work already spent ---------
        Real pool_k = Real(1.5);
        if (const char* k = std::getenv("HBS_HEUR_POOL_K"))
          pool_k = Real(std::atof(k));
        if (pool_k <= Real(0))
          return Real(0);   // per-heuristic fractions, no pool at all
        const Real root_work = heur_clock(d);
        const bool pool_full =
          ::highs::bilevel::util::hbs_env_on("HBS_HEUR_POOL_FULL", false);
        const Real ceiling = pool_full
          ? padm_opts_.bnb_time_limit - root_work
          : std::min(pool_k * root_work,
                     padm_opts_.bnb_time_limit - root_work);
        return std::max(Real(2), ceiling);
      }

HeurManager::Real
HeurManager::heur_clock(const HighsCallbackOutput* d)
      {
        return det_effort()
          ? Real(d->synthetic_ticks) / det_ticks_per_sec()
          : Real(d->running_time);
      }

void
HeurManager::note_callback_entry(const HighsCallbackOutput* d)
      {
        heur_wall_at_entry_ = Real(d->running_time);
        heur_wall_anchor_   = std::chrono::steady_clock::now();
        heur_wall_valid_    = true;
      }

HeurManager::Real
HeurManager::wall_left(const HighsCallbackOutput* d) const
      {
        if (!heur_wall_valid_)              // no entry recorded: fall back to
          return padm_opts_.bnb_time_limit  // the snapshot, never worse than
                 - Real(d->running_time);   // the old behaviour
        return padm_opts_.bnb_time_limit - heur_wall_at_entry_
          - std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - heur_wall_anchor_).count();
      }

HeurManager::Real
HeurManager::heur_budget(Real cap, Real floor,
                       const HighsCallbackOutput* d) const
      {
        // TWO clamps, and they are not the same clamp.
        //
        // bnb_time_left is TICK-denominated under HBS_DETERMINISTIC (default
        // on): that is the EFFORT budget, and it is what keeps the search
        // reproducible across machines.  Keep it.
        //
        // But ticks are not seconds.  determinism.md puts the calibration
        // tolerance at roughly 3x, so a phase that respects its tick budget
        // can still run far past the wall deadline the user asked for -- and
        // several phases each doing that COMPOUND.  Measured on
        // neos-5104907-jarama_0_100 at -t 300: root LP 3.89 + separation 0.47
        // + root heuristics 116.93 + compl. probe 69.09 + B&B ~156 = 346s of
        // Solve, every phase inside its own allowance and the total 15% over.
        //
        // So also clamp by the WALL time actually remaining.  When the time is
        // up it is up; that is a contract with the caller, not a modelling
        // choice, and it has nothing to do with determinism -- this clamp only
        // ever binds where we were going to break the stated limit anyway.
        // HBS_HEUR_WALL_CLAMP=0 restores the tick-only budget.
        const Real tick_left = bnb_time_left(d);
        Real left = tick_left;
        if (::highs::bilevel::util::hbs_env_on("HBS_HEUR_WALL_CLAMP", true))
          {
            left = std::min(left, std::max(Real(0), wall_left(d)));
          }
        return std::max(floor, std::min(cap, left));
      }

bool
HeurManager::node_heur_pool_exhausted() const
      {
        return node_heur_pool_frac_ > Real(0) &&
               node_heur_wall() >=
                   node_heur_pool_frac_ * padm_opts_.bnb_time_limit;
      }

} // namespace highs::bilevel::core
