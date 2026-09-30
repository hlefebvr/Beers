/**
 *  @file   root_primal.hpp
 *  @brief  Configuration of the root primal stack: dual-vertex search (DVS),
 *          complementarity RINS (CLNS), root lambda overlay
 *          and the PADM no-point cap.
 *
 *  DEFAULT ON.  There is no umbrella switch: each part is enabled by its
 *  own knob's default and each knob (read here and nowhere else) is a
 *  DISABLE switch -- HBS_CLNS=0 is the stack without CLNS, HBS_DVS=0
 *  without the seeded walk.  HBS_ROOT_PRIMAL no longer names anything in
 *  this file; it is HighsLpRelaxation's unrelated cold-root primal-simplex
 *  gate, which the umbrella used to collide with.  Mechanisms and
 *  measurements: docs/heuristics.md ("Root primal stack").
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
  // DEFAULT ON.  Every knob below is a DISABLE switch -- the values here are
  // the shipped configuration, certified on the 434-instance curated set
  // (run rpv2-300: 352 = 352 solved, 0 objective disagreements, -1.28% wall,
  // node-0 incumbent equal to the best known on 294 of 359 scored against
  // 219; clns_time 1.0 by run repairwarm-clns1-300: 352 = 352, root
  // optimum 272 -> 277 of 299, sgeo(1) 1.37 v 1.36).  There is no umbrella switch: it existed only while the stack was
  // opt-in, and its name collided with HighsLpRelaxation's unrelated
  // HBS_ROOT_PRIMAL cold-root simplex gate.
  bool dvs = true;                  // HBS_DVS: seeded DVS, last engine
  bool dvs_rootlp = true;           // HBS_DVS_ROOTLP: root-LP DVS ahead of PADM
  bool dvs_nopoint = true;          // HBS_DVS_NOPOINT: no point in hand
  bool dvs_early_nopoint = true;    // HBS_DVS_EARLY_NOPOINT (needs dvs_nopoint)
  bool clns = true;                 // HBS_CLNS: complementarity RINS
  bool root_overlay = true;         // HBS_ROOT_OVERLAY: lambda overlay at root
  double dvs_time = 1.0;            // HBS_DVS_TIME: seeded and root-LP cap
  double dvs_dry = 0.3;             // HBS_DVS_DRY: root-LP / no-point dry window
  double dvs_seeded_dry = 0.03;     // HBS_DVS_SEEDED_DRY: seeded dry window
  double dvs_rootlp_dry_min = 0.1;  // HBS_DVS_ROOTLP_DRY_MIN: relative-window floor
  double dvs_nopoint_time = -1.0;  // HBS_DVS_NOPOINT_TIME (< 0: min(30, 0.1 TL))
  int64_t dvs_max_nnz = 10000;      // HBS_DVS_MAX_NNZ: seeded walk size gate (<= 0: off)
  double padm_nopoint_cap = 45.0;   // HBS_PADM_NOPOINT_CAP (< 0: off)
  int64_t clns_nodes = 2000;        // HBS_CLNS_NODES: node limit per rung
  double clns_time = 1.0;           // HBS_CLNS_TIME: budget of the whole ladder
  // HBS_CLNS_LADDER: unpin fractions
  std::vector<double> clns_ladder{0.0, 0.1, 0.25, 0.5};
  // Per-call cost lines ([dvs*], [clns], [root-overlay], [root-stack]):
  // with -V (HBS_VERBOSE) or HBS_ROOT_PRIMAL_LOG=1, like every other
  // bracket-tagged diagnostic.
  bool log = false;
};

inline std::vector<double>
root_primal_parse_list(const char* s)
{
  std::vector<double> v;
  const std::string str = s ? s : "";
  size_t pos = 0;
  while (pos <= str.size())
    {
      size_t q = str.find(',', pos);
      if (q == std::string::npos) q = str.size();
      if (q > pos) v.push_back(std::atof(str.substr(pos, q - pos).c_str()));
      pos = q + 1;
    }
  if (v.empty()) v.push_back(0.0);
  return v;
}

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
    c.dvs_early_nopoint =
      c.dvs_nopoint && hbs_env_on("HBS_DVS_EARLY_NOPOINT", c.dvs_early_nopoint);
    c.clns = hbs_env_on("HBS_CLNS", c.clns);
    c.root_overlay = hbs_env_on("HBS_ROOT_OVERLAY", c.root_overlay);
    c.dvs_time = hbs_env_double("HBS_DVS_TIME", c.dvs_time);
    c.dvs_dry = hbs_env_double("HBS_DVS_DRY", c.dvs_dry);
    c.dvs_seeded_dry = hbs_env_double("HBS_DVS_SEEDED_DRY", c.dvs_seeded_dry);
    c.dvs_rootlp_dry_min =
      hbs_env_double("HBS_DVS_ROOTLP_DRY_MIN", c.dvs_rootlp_dry_min);
    c.dvs_nopoint_time =
      hbs_env_double("HBS_DVS_NOPOINT_TIME", c.dvs_nopoint_time);
    c.dvs_max_nnz = (int64_t)hbs_env_double("HBS_DVS_MAX_NNZ",
                                            double(c.dvs_max_nnz));
    // an off word disables the cap (hbs_env_double would read it as 0,
    // i.e. NO no-point budget at all)
    if (const char* v = std::getenv("HBS_PADM_NOPOINT_CAP"))
      c.padm_nopoint_cap =
        ::highs::bilevel::util::hbs_env_is_off_word(v)
          ? -1.0 : hbs_env_double("HBS_PADM_NOPOINT_CAP", c.padm_nopoint_cap);
    c.clns_nodes = (int64_t)hbs_env_double("HBS_CLNS_NODES",
                                           double(c.clns_nodes));
    c.clns_time = hbs_env_double("HBS_CLNS_TIME", c.clns_time);
    if (const char* v = std::getenv("HBS_CLNS_LADDER"))
      c.clns_ladder = root_primal_parse_list(v);
    c.log = ::highs::bilevel::util::hbs_verbose()
            || hbs_env_on("HBS_ROOT_PRIMAL_LOG", false);
    return c;
  }();
  return cfg;
}

}}}  // namespace highs::bilevel::core

#endif  // HIGHS_BILEVEL_CORE_ROOT_PRIMAL_HPP_
