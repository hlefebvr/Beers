/**
 *  @file   det_effort.hpp
 *  @brief  Deterministic effort accounting (BEERS_DETERMINISTIC).
 *
 *  Deterministic mode denominates bilevel phase and pool allowances in
 *  backend work, independently of elapsed preparation or phase wall time.
 *  The policy conversion below retains historical nominal budget constants.
 *  The work unit is the HiGHS backend's HEkk tick.  The bilevel driver
 *  retains the requested thread count: work budgets alone do not make
 *  parallel scheduling deterministic. The global wall deadline can truncate
 *  work. See docs/determinism.md for the precise repeatability scope.
 */
#ifndef BEERS_CORE_DET_EFFORT_HPP_
#define BEERS_CORE_DET_EFFORT_HPP_

#include <chrono>
#include <cstdlib>

#include <beers/data/env_flag.hpp>

namespace beers { namespace core {

/// DEFAULT ON.  Every heuristic budget is denominated in work rather than wall
/// clock, at every thread count. This does not serialize parallel scheduling.
/// BEERS_DETERMINISTIC=0 restores the old wall-clock behaviour.
/// (default-flip measurement + known calibration limitation:
/// docs/determinism.md)
inline bool
det_effort()
{
  static const bool v =
    ::beers::util::beers_env_on("BEERS_DETERMINISTIC", true);
  return v;
}

/// Policy work units per nominal budget second; historical HEkk calibration.
inline double
det_ticks_per_sec()
{
  static const double v = []() {
    const char* e = std::getenv("BEERS_TICKS_PER_SEC");
    return e ? std::atof(e) : 2.1e8;
  }();
  return v;
}

/// Effort a run has spent since it began, in the seconds every budget here is
/// written in: the WORK it did (simplex ticks at the calibrated rate) under
/// deterministic mode, elapsed wall otherwise.  `ticks_since_start` must be a
/// DELTA from the same instant `wall_start` marks -- passing a cumulative
/// counter charges the whole process history to this run.
///
inline double
effort_secs(double ticks_since_start,
            const std::chrono::steady_clock::time_point& wall_start)
{
  return det_effort()
    ? ticks_since_start / det_ticks_per_sec()
    : std::chrono::duration<double>(
        std::chrono::steady_clock::now() - wall_start).count();
}

}}  // namespace beers::core

#endif
