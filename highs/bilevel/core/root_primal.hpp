/**
 *  @file   root_primal.hpp
 *  @brief  Configuration of the root primal stack: dual-vertex search (DVS),
 *          complementarity RINS (CLNS), root lambda overlay
 *          and the PADM no-point cap.
 *
 *  DEFAULT ON.  There is no umbrella switch: each part is enabled by its
 *  own knob's default and each knob (read here and nowhere else) is a
 *  DISABLE switch -- HBS_CLNS=0 is the stack without CLNS, HBS_DVS=0
 *  without the seeded walk.  The budgets and gates without a knob are
 *  fixed at the shipped values.  Mechanisms and measurements:
 *  docs/heuristics.md ("Root primal stack").
 *
 *  Budgets (`*_time`, `*_dry*`, the PADM cap) are budget seconds: EFFORT
 *  seconds under HBS_DETERMINISTIC (the default), wall seconds otherwise.
 */
#ifndef HIGHS_BILEVEL_CORE_ROOT_PRIMAL_HPP_
#define HIGHS_BILEVEL_CORE_ROOT_PRIMAL_HPP_

#include <cstdint>
#include <cstdlib>
#include <string>
#include <vector>

#include <bilevel/data/env_flag.hpp>

namespace highs { namespace bilevel { namespace core {

/// Last-resort wall clamp of every DVS call and CLNS ladder under
/// HBS_DETERMINISTIC: at most max(1, factor x cap) + 0.05 s of wall (DVS),
/// max(1, factor x budget) + 0.05 s (CLNS ladder).  A safety net against work
/// models that mis-rate a huge cold solve; within it the search stays
/// deterministic.  At 2-3 it fired in normal operation and made root hits
/// load-dependent.
constexpr double kHeurWallFactor = 5.0;

struct RootPrimalConfig
{
  // DEFAULT ON.  Every knob below is a DISABLE switch or, for HBS_DVS_TIME,
  // a test hook; the fields without a knob are fixed.  The values here are
  // the shipped configuration, certified on the 434-instance curated set
  // (run rpv2-300: 352 = 352 solved, 0 objective disagreements, -1.28% wall,
  // node-0 incumbent equal to the best known on 294 of 359 scored against
  // 219; clns_time 1.0 by run repairwarm-clns1-300: 352 = 352, root
  // optimum 272 -> 277 of 299, sgeo(1) 1.37 v 1.36).  There is no umbrella
  // switch: it existed only while the stack was opt-in.
  bool dvs = true;                  // HBS_DVS: seeded DVS, last engine
  bool dvs_rootlp = true;           // HBS_DVS_ROOTLP: root-LP DVS ahead of PADM
  bool dvs_nopoint = true;          // HBS_DVS_NOPOINT: no point in hand
  bool dvs_early_nopoint = true;    // early no-point call (needs dvs_nopoint)
  bool clns = true;                 // HBS_CLNS: complementarity RINS
  bool root_overlay = true;         // HBS_ROOT_OVERLAY: lambda overlay at root
  double dvs_time = 1.0;            // HBS_DVS_TIME: seeded and root-LP cap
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
  // Per-call cost lines ([dvs*], [clns], [root-overlay], [root-stack]):
  // with -V (HBS_VERBOSE) or HBS_ROOT_PRIMAL_LOG=1, like every other
  // bracket-tagged diagnostic.
  bool log = false;
};

inline const RootPrimalConfig&
root_primal_config()
{
  static const RootPrimalConfig cfg = [] {
    using ::highs::bilevel::util::hbs_env_on;
    using ::highs::bilevel::util::hbs_env_double;
    RootPrimalConfig c;
    // Each knob reads its own default out of the struct: unset means the
    // shipped value, "0"/"off"/"no"/"false" disables that one part.
    c.dvs = hbs_env_on("HBS_DVS", c.dvs);
    c.dvs_rootlp = hbs_env_on("HBS_DVS_ROOTLP", c.dvs_rootlp);
    c.dvs_nopoint = hbs_env_on("HBS_DVS_NOPOINT", c.dvs_nopoint);
    c.dvs_early_nopoint = c.dvs_nopoint;
    c.clns = hbs_env_on("HBS_CLNS", c.clns);
    c.root_overlay = hbs_env_on("HBS_ROOT_OVERLAY", c.root_overlay);
    c.dvs_time = hbs_env_double("HBS_DVS_TIME", c.dvs_time);
    c.log = ::highs::bilevel::util::hbs_verbose()
            || hbs_env_on("HBS_ROOT_PRIMAL_LOG", false);
    return c;
  }();
  return cfg;
}

}}}  // namespace highs::bilevel::core

#endif  // HIGHS_BILEVEL_CORE_ROOT_PRIMAL_HPP_
