/**
 *  @file   root_primal.hpp
 *  @brief  Configuration of the root primal stack: dual-vertex search (DVS),
 *          complementarity RINS (CLNS), root lambda overlay
 *          and the PADM no-point cap.
 *
 *  DEFAULT ON.  Each part has its own feature control (feature_controls.h:
 *  bilevel_dvs_seeded, bilevel_dvs_root_lp, bilevel_dvs_no_point,
 *  bilevel_clns, bilevel_root_dual_overlay), each a DISABLE switch.  The
 *  budgets and gates without a control are fixed at the shipped values.  Mechanisms and measurements:
 *  docs/heuristics.md ("Root primal stack").
 *
 *  Budgets (`*_time`, `*_dry*`, the PADM cap) are budget seconds: EFFORT
 *  seconds under BEERS_DETERMINISTIC (the default), wall seconds otherwise.
 */
#ifndef BEERS_MIP_ROOT_PRIMAL_HPP_
#define BEERS_MIP_ROOT_PRIMAL_HPP_

#include <cstdint>
#include <cstdlib>
#include <string>
#include <vector>

#include <beers/util/env_flag.hpp>

namespace beers { namespace core {

/// Last-resort wall clamp of a DVS call in wall mode (BEERS_DETERMINISTIC=0):
/// at most max(1, factor x cap) + 0.05 s of wall (dvs_budget_mode).  Under
/// BEERS_DETERMINISTIC (the default) DVS stops on its work model and the -t
/// deadline only, and CLNS checks only the -t deadline: neither applies this
/// factor (docs/determinism.md, "Known remaining wall stops").  At 2-3 it
/// fired in normal operation and made root hits load-dependent.
constexpr double kHeurWallFactor = 5.0;

struct RootPrimalConfig
{
  // DEFAULT ON.  BEERS_DVS_TIME is a test hook; the other fields are fixed
  // (the switches are feature controls).  The values here are
  // the shipped configuration, certified on the 434-instance curated set
  // (run rpv2-300: 352 = 352 solved, 0 objective disagreements, -1.28% wall,
  // node-0 incumbent equal to the best known on 294 of 359 scored against
  // 219; clns_time 1.0 by run repairwarm-clns1-300: 352 = 352, root
  // optimum 272 -> 277 of 299, sgeo(1) 1.37 v 1.36).  There is no umbrella
  // switch: it existed only while the stack was opt-in.
  double dvs_time = 1.0;            // BEERS_DVS_TIME: seeded and root-LP cap
  double dvs_dry = 0.3;             // root-LP / no-point dry window
  double dvs_seeded_dry = 0.03;     // seeded dry window
  double dvs_rootlp_dry_min = 0.1;  // relative-window floor
  double dvs_nopoint_time = -1.0;   // no-point cap; < 0: min(30, 0.1 TL)
  int64_t dvs_max_nnz = 10000;      // seeded walk size gate
  // Total cap of PADM's no-point override; a larger allowance keeps neither
  // jarama nor supportcase12.
  double padm_nopoint_cap = 45.0;
  int64_t clns_nodes = 2000;        // node limit per rung
  // Budget of the whole ladder; 1.0 measured (root optimum 272 -> 277 of 299).
  double clns_time = 1.0;
  // Unpin fractions of the ladder.
  std::vector<double> clns_ladder{0.0, 0.1, 0.25, 0.5};
};

inline const RootPrimalConfig&
root_primal_config()
{
  static const RootPrimalConfig cfg = [] {
    using ::beers::util::beers_env_on;
    using ::beers::util::beers_env_double;
    RootPrimalConfig c;
    // Each knob reads its own default out of the struct: unset means the
    // shipped value, "0"/"off"/"no"/"false" disables that one part.
    c.dvs_time = beers_env_double("BEERS_DVS_TIME", c.dvs_time);
    return c;
  }();
  return cfg;
}

// Per-call cost lines ([dvs*], [clns], [root-overlay], [root-stack]): with
// -V or BEERS_ROOT_PRIMAL_LOG=1, like every other bracket-tagged diagnostic.
// The -V part is the running solve's (beers_verbose()).
inline bool
root_primal_log()
{
  if (::beers::util::beers_verbose()) return true;
  static const bool on =
      ::beers::util::beers_env_on("BEERS_ROOT_PRIMAL_LOG", false);
  return on;
}

}}  // namespace beers::core

#endif  // BEERS_MIP_ROOT_PRIMAL_HPP_
