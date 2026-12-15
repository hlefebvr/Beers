// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicBudget: the time and effort budget of the KKT heuristics.
///         The branch-and-bound time limit they are sized from, the soft
///         pool of the root-heuristic chain and its draw-down, the hard
///         wall allowance after preparation with its callback-entry
///         anchor, the cap formula every engine uses, and the node pools.
///         One member of HeuristicManager (`budget`).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_HEURISTIC_BUDGET_H
#define BEERS_HEURISTIC_BUDGET_H 1

#include <chrono>

#include "lp_data/HighsCallback.h"

#include <beers/util/det_effort.hpp>

namespace beers { namespace core {
  struct HeuristicBudget
  {
      using Real = double;

      // The solve-wide heuristic budget, in seconds: -t as given, in every
      // mode.  In wall mode (BEERS_DETERMINISTIC=0) bnb_time_limit is
      // re-based to -t minus the WALL preparation time
      // (set_budget_after_preparation), so a budget sized from it varies
      // with machine load; in deterministic mode the two are equal.
      // SolverHeuristics::setup_root_heuristics sets both from its options.
      Real  bnb_time_limit  = Real(3600);
      Real  nominal_time_limit = Real(3600);

      // ---- Root-heuristic budget (BEERS_HEUR_POOL_FRAC) ---------------------
      // ONE pool for the whole root-heuristic phase, drawn down in run order.
      // Until 2026-09-15 it was sized from the work the solve had ALREADY
      // done rather than from a fraction of the user's time limit.
      //
      // The old per-heuristic fractions (greedy 5%, PADM 10% of
      // bnb_time_limit) had two defects.  They made the SEARCH a function of
      // -t: on ex9_0_100 greedy got 15.0s / 3.0s / 2.0s at -t 300 / 60 / 40
      // and produced three different trees, so re-running with a larger limit
      // could return a worse answer.  And they were independent slices, so a
      // greedy that finished in 0.008s (2AP05-1) handed PADM nothing back.
      //
      // heur_clock() at the root callback measures presolve + root LP +
      // separation -- the only instance-intrinsic cost available at that
      // moment, in the same units the heuristics will spend, and (under the
      // default BEERS_DETERMINISTIC) denominated in synthetic ticks rather than
      // wall clock.  So the pool is deterministic and scales with instance
      // hardness by construction.
      // 2026-09-15 REDESIGN.  The pool is now a SOFT budget for the whole
      // consecutive chain (completion -> PADM -> sweep), sized as a fixed
      // FRACTION of the user's time limit instead of from root work, and
      // checked BETWEEN engines rather than inside them:
      //
      //   * completion runs UNCAPPED (the wall deadline is its only bound).
      //     A truncated follower LP yields NOTHING -- that is the whole
      //     mechanism behind the five no-primal instances -- so cutting an
      //     engine off mid-run does not save work, it destroys it.
      //   * PADM then runs unconditionally while we are under the budget.
      //   * if an engine finishes with a POINT in hand and the accumulated
      //     heuristic spend is over the budget, the chain stops.  With NO
      //     point we keep going: a point is worth more than the budget.
      //
      // SIZING (BEERS_HEUR_POOL_FRAC, default 0.05 -> 15 s at -t 300), and the
      // value was MEASURED, not assumed.  The old formula's two tails pull
      // in opposite directions and only one of them is visible from the
      // instances that motivated this:
      //
      //   * upper tail: `1.5 * root_work` gives ~117 s on
      //     neos-5104907-jarama_0_100 and ~84 s on neos-5049753-cuanza_0_100
      //     at -t 300 -- 39% and 28% of the user's limit.
      //   * lower tail, and this is the one that decides k: root_work is
      //     under a second on most of the curated set, so the pool is its
      //     `max(2, ...)` FLOOR.  The shipped, measured-best budget for the
      //     whole chain is therefore ~2 s on a typical instance, and any k
      //     that puts the pool far above that is not "a budget" -- it is a
      //     licence for the two engines that expand to fill one.
      //
      // Measured with the redesign in place, root-heuristic seconds at -t 300
      // (`bd131ac21` in brackets), objective identical in every cell:
      //     tbfp-network_0_100     k=0.10  33.3   k=0.05 15.2   k=0.02  8.4  [8.6]
      //     eilA101-2_0_100        k=0.10  32.7   k=0.05 (n/a)  k=0.02  6.8  [6.9]
      //     supportcase6_0_100     k=0.10  43.3                              [4.1]
      // i.e. the larger pools bought 25-40 s of PADM and bound-move sweep
      // per instance and changed NO objective.  The two pathologies are far
      // above any of these values, so they trip the between-engine check at
      // every k.
      //
      // 0.05 (2026-09-15, user decision).  Two things to be honest about.
      //
      // First, the sweep above was taken with ROUNDING OUTSIDE the budget:
      // round-relax and the polish ran whatever the pool said, so a pool
      // sized against the engines it did bound was sized against an
      // incomplete chain.  The rounding tax is real and measured -- 9.17 s
      // on neos-5104907-jarama_0_100 -- and raising the fraction is what
      // leaves room for it once a rule brings it in.
      //
      // Second, and this is the part a later reader would otherwise get
      // wrong: rounding is NOT in the budget.  The candidate polish
      // (round-cand) is an IMPROVER and a blanket stop would suppress it,
      // so it runs outside the between-engine check.  So this raise does
      // not yet buy the slack it was asked for; it makes the room ahead of
      // a rule, and what it costs meanwhile is bounded by the sweep above
      // -- the two capped engines expand into a bigger pool and change no
      // objective.
      //
      // 15 s at -t 300, with the cheap end of the set still bounded below
      // by the same 2 s floor.
      // Wall-clock anchor for wall_left(); see note_callback_entry.
      // Hard wall allowance after preparation; distinct from nominal work caps.
      Real wall_budget_ = Real(-1);
      void set_budget_after_preparation(Real remaining_wall)
      {
        wall_budget_ = remaining_wall;
        if (!det_effort()) bnb_time_limit = remaining_wall;
      }
      Real heur_wall_at_entry_ = Real(0);
      std::chrono::steady_clock::time_point heur_wall_anchor_{};
      bool heur_wall_valid_ = false;

      // Soft chain budget: LP work seconds in deterministic mode,
      // wall seconds otherwise. Every producer charges the same denomination.
      Real heur_pool_ = Real(0);
      // Drawn down by each heuristic in turn, by the main thread only.  The
      // greedy completion READS it on its own thread (heur_pool_left, in the
      // capped-completion config), but every such std::async is joined
      // before the main thread charges again, so the future's
      // synchronisation orders the accesses.  The greedy cost itself lands
      // at the JOIN (greedy_candidate), never on the async thread: a
      // thread-side charge raced the seed-pass rewind.
      Real heur_spent_ = Real(0);
      // Every charge of the solve, never reset or rewound (the passes reset
      // heur_spent_ and the alternate seed pass rewinds it): the heuristics
      // report checks its completion and PADM rows against it.
      Real heur_charged_total_ = Real(0);
      void charge_heur_spent(Real s)
      {
        heur_spent_ += s;
        heur_charged_total_ += s;
      }

      Real heur_pool_left() const;

      // Size of the soft chain budget.  ONE formula, used by the portfolio
      // pass and by the per-separation-round lane, so the two can never
      // disagree about how big the pool is (they did: the lane re-grew the
      // pool with the root-work formula, which is what let it reach 117 s).
      Real heur_pool_size() const;

      // The combined node gate: no node PADM run starts once node PADM has
      // spent this share of the B&B limit (node_heur_pool_exhausted reads
      // node PADM's spend alone, in effort seconds under
      // BEERS_DETERMINISTIC).  Each run gets what is left of node PADM's own
      // 5 % pool (node_pool), so the last run can reach 5 % minus what was
      // spent before it.  User node heuristics have their own pools and read
      // neither.  0.05 recovered 1 of 5 seeds, so it stays at 2 %.
      // (sizing rationale: docs/heuristics.md)
      static constexpr Real kNodeHeurPoolFrac = Real(0.02);
      // --- Deterministic effort accounting (BEERS_DETERMINISTIC=1) ---------
      // In deterministic mode the wall-clock heuristic budgets are driven by
      // cumulative simplex WORK instead (synthetic_ticks, converted to
      // second-equivalents so every existing constant keeps its meaning).
      // (why ticks, calibration measurements: docs/determinism.md and
      //  det_effort.hpp)
      // "Elapsed", in the seconds every existing budget is written in.
      static Real heur_clock(const HighsCallbackOutput* d);
      // Effort left in the whole B&B budget, in the same seconds every
      // heuristic cap is written in.  ALWAYS via heur_clock, never via
      // d->running_time: under BEERS_DETERMINISTIC (default on) the caps are
      // tick-denominated, and a wall read here lets machine speed decide
      // whether a heuristic fires and thus reshapes the tree.  That is not
      // hypothetical -- backlog 3.3 is a wall-clock quantity clamping a tick
      // budget, and the xu coin-flip was a wall race in exactly this spot.
      Real bnb_time_left(const HighsCallbackOutput* d) const
      { return bnb_time_limit - heur_clock(d); }

      // ---- THE ONE definition of "wall time left" ------------------------
      //
      // d->running_time is written ONCE per callback, at
      // HighsMipSolverData::setCallbackDataOut, immediately before the
      // callback is invoked.  It does NOT advance while the chain runs, and
      // the chain runs for minutes.  Every wall cap of the form
      //   bnb_time_limit - d->running_time
      // is therefore correct for the FIRST engine and stale for every engine
      // after it: the subtrahend is time already spent, so the clamp stops
      // binding exactly when it is needed.
      //
      // Measured shape of the bug (-t 300, callback entry at running_time
      // 20 s): the completion burns 150 s and finds nothing, so nothing
      // latches; padm_run_root is then handed min_cap = bnb_time_left and a
      // wall_cap of 300 - 20 = 280 s, counted from when PADM STARTS -- i.e.
      // PADM begins at wall 170 s holding a 280 s deadline.  Worst-case
      // overrun is one whole bnb_time_limit.
      //
      // The correction already existed as a lambda local to
      // RootHeuristicPass::run and could not be reached from padm_run_root,
      // greedy_compute_root or heur_budget (different function, different
      // class), which is exactly why it was applied once and never
      // propagated.  It lives here now and there is ONE of it.
      //
      // FRAME OF REFERENCE (checked, not assumed): bnb_time_limit is re-based
      // to `-t minus preparation` by set_heuristic_time_budget, and
      // running_time is the HiGHS MIP timer, which starts after prep.  Both
      // sides measure from the same origin, so the subtraction is sound --
      // the defect was only ever the stale read.
      //
      // WALL, deliberately, and NOT via heur_clock: this is the user's
      // -t contract, which is a wall-clock promise.  It is a CLAMP on top of
      // the tick-denominated budgets, never a substitute for them -- it can
      // only ever shorten a cap, so it cannot make a heuristic fire that the
      // deterministic budget would not have fired.
      void note_callback_entry(const HighsCallbackOutput* d);

      Real wall_left(const HighsCallbackOutput* d) const;

      // The heuristic cap formula: an engine's own cap, clamped against the
      // effort left, floored so a nearly-exhausted budget still buys one
      // usable attempt rather than a degenerate zero-length run.  Written out
      // by hand at seven sites before this; the floor is the part that varies
      // (1s everywhere except DVS's 0), so it is a parameter.
      Real heur_budget(Real cap, Real floor,
                       const HighsCallbackOutput* d) const;

      // The cumulative node pool of one node heuristic (node PADM and each
      // user heuristic at kNode): 5 % of the branch-and-bound budget.
      Real node_pool() const
      { return Real(0.05) * bnb_time_limit; }
      // `node_heur_wall`: the node heuristics' wall so far (node PADM's
      // cumulative node pool units, PadmState::padm_node_.secs).
      bool node_heur_pool_exhausted(Real node_heur_wall) const;
  };

}}  // namespace beers::core

#endif  // BEERS_HEURISTIC_BUDGET_H
