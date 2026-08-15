/**
 *  @file   det_effort.hpp
 *  @brief  Deterministic effort accounting (HBS_DETERMINISTIC).
 *
 *  Heuristic budgets are written in wall-clock seconds, which makes the
 *  solve irreproducible (machine speed re-shapes the tree).  Deterministic
 *  mode keeps all budgets and constants but denominates them in WORK
 *  (simplex ticks, FJ steps); the conversion constants below turn a work
 *  count into the seconds each budget is already written in, so no caller
 *  has to be re-tuned.  Ticks (HFactor's count_pivot*20 + count_entry*10)
 *  are the measured unit of choice -- ~13x better than LP iterations as a
 *  time proxy.  (measurements + rationale: docs/determinism.md)
 */
#ifndef HIGHS_BILEVEL_CORE_DET_EFFORT_HPP_
#define HIGHS_BILEVEL_CORE_DET_EFFORT_HPP_

#include <cstdlib>

#include <bilevel/data/env_flag.hpp>

namespace highs { namespace bilevel { namespace core {

/// DEFAULT ON.  Every heuristic budget is denominated in work rather than wall
/// clock; HBS_DETERMINISTIC=0 restores the old wall-clock behaviour.
/// (default-flip measurement + known calibration limitation:
/// docs/determinism.md)
inline bool
det_effort()
{
  static const bool v =
    ::highs::bilevel::util::hbs_env_on("HBS_DETERMINISTIC", true);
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
    // Measured median (calibration data: docs/determinism.md).
    return e ? std::atof(e) : 3.0e5;
  }();
  return v;
}

}}}  // namespace highs::bilevel::core

#endif
