/**
 *  @file   det_effort.hpp
 *  @brief  Deterministic effort accounting (HBS_DETERMINISTIC).
 *
 *  Heuristic effort in this solver is budgeted in wall clock: pools measured
 *  in seconds, a warm-up gate on running_time, and per-run deadlines checked
 *  against steady_clock.  That makes the whole solve irreproducible, because
 *  machine speed decides how often a heuristic runs and how much it does per
 *  run, and every such run can move the incumbent and re-shape the tree.
 *
 *  Deterministic mode keeps all of those budgets and constants but denominates
 *  them in WORK rather than time.  The conversion constants below turn a work
 *  count into the seconds each budget is already written in, so no caller has
 *  to be re-tuned.
 *
 *  Unit choice is measured, not assumed.  Over 8 instances spanning 100..1800
 *  rows the candidate units tracked wall time as:
 *      LP iterations / s    max/min 39.5x   (CV 0.65)
 *      synthetic ticks / s  max/min  3.0x   (CV 0.40)
 *  so ticks (HFactor's count_pivot*20 + count_entry*10, i.e. work rather than
 *  events) are about 13x the better proxy.  A raw iteration count fails
 *  because a 1800-row LP grinds through iterations ~35x slower than a
 *  100-row one.  The residual 3x spread is a documented tolerance: a budget
 *  calibrated to T seconds lands within roughly that factor of T.
 */
#ifndef HIGHS_BILEVEL_CORE_DET_EFFORT_HPP_
#define HIGHS_BILEVEL_CORE_DET_EFFORT_HPP_

#include <cstdlib>

namespace highs { namespace bilevel { namespace core {

/// DEFAULT ON.  Every heuristic budget is denominated in work rather than wall
/// clock; HBS_DETERMINISTIC=0 restores the old wall-clock behaviour.
///
/// Flipped to default after measuring it on the full curated set (434
/// instances, TL 300, -j 1, four images on a per-instance barrier): the same
/// binary with the flag toggled solved 250 instances either way -- none gained,
/// none lost -- at -0.7% geomean time and -0.3% geomean nodes.  So
/// reproducibility here is free, not a trade.
///
/// KNOWN LIMITATION: the conversion constants below are calibrated on the
/// machine that measured them.  A budget is a fixed amount of WORK, so on
/// slower hardware it takes proportionally more wall clock -- i.e. a larger
/// share of a wall-clock time limit than it was tuned for.  A truncate-only
/// wall-clock cap (one that may shorten a budget but never extend it, leaving
/// runs reproducible wherever it does not bite) is the intended follow-up; it
/// is deliberately NOT bundled here because it would change behaviour on this
/// machine too and wants its own validation.
inline bool
det_effort()
{
  static const bool v = []() {
    const char* e = std::getenv("HBS_DETERMINISTIC");
    return !e || std::atoi(e) != 0;
  }();
  return v;
}

/// Simplex ticks per second (measured median on the reference machine).
inline double
det_ticks_per_sec()
{
  static const double v = []() {
    const char* e = std::getenv("HBS_TICKS_PER_SEC");
    return e ? std::atof(e) : 2.1e8;
  }();
  return v;
}

/// Feasibility-jump engine steps per second.  FJ is not LP-bound -- its inner
/// loop is combinatorial -- so its deterministic clock needs its own rate in
/// addition to the tick rate for the LP polishes it triggers.
inline double
det_fj_steps_per_sec()
{
  static const double v = []() {
    const char* e = std::getenv("HBS_FJ_STEPS_PER_SEC");
    // Measured median over interdiction45-3 / 2AP05-1 / weish10 (observed
    // range 2.1e5 .. 4.7e5, i.e. a 2.2x spread, comparable to the tick rate's
    // 3.0x).  An earlier placeholder of 2.0e6 was 6.7x too high, which would
    // have let every FJ burst overrun its cap by that factor.
    return e ? std::atof(e) : 3.0e5;
  }();
  return v;
}

}}}  // namespace highs::bilevel::core

#endif
