/**
 *  @file   root_primal.hpp
 *  @brief  Configuration of the root primal stack: dual-vertex search (DVS),
 *          complementarity RINS (CLNS), warm repair LP, root lambda overlay
 *          and the PADM no-point cap.
 *
 *  ONE switch, HBS_ROOT_PRIMAL=1, turns the whole stack on with its tuned
 *  values; unset, every part is off and the solver is behaviour-identical
 *  to a build without the stack.  Each field keeps its own env override
 *  (read here and nowhere else), so single parts can still be A/B'd:
 *  e.g. HBS_ROOT_PRIMAL=1 HBS_CLNS=0 is the stack without CLNS, HBS_DVS=1
 *  alone is the seeded DVS with the stand-alone defaults.  Mechanisms and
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
  bool dvs = false;                 // HBS_DVS: seeded DVS, last engine
  bool dvs_lane = false;            // HBS_DVS_LANE: root-LP DVS ahead of PADM
  bool dvs_fallback = false;        // HBS_DVS_FALLBACK: end-of-root, no point
  bool dvs_early_fallback = false;  // HBS_DVS_EARLY_FALLBACK (needs fallback)
  bool clns = false;                // HBS_CLNS: complementarity RINS
  bool repair_warm = false;         // HBS_REPAIR_WARM: persistent repair LP
  bool root_overlay = false;        // HBS_ROOT_OVERLAY: lambda overlay at root
  double dvs_time = 1.0;            // HBS_DVS_TIME: seeded and lane cap
  double dvs_dry = 0.3;             // HBS_DVS_DRY: lane / fallback dry window
  double dvs_seeded_dry = 0.3;      // HBS_DVS_SEEDED_DRY: seeded dry window
  double dvs_lane_dry_min = 0.05;   // HBS_DVS_LANE_DRY_MIN: relative-window floor
  double dvs_fallback_time = -1.0;  // HBS_DVS_FALLBACK_TIME (< 0: min(30, 0.1 TL))
  int64_t dvs_max_nnz = 10000;      // HBS_DVS_MAX_NNZ: seeded walk size gate (<= 0: off)
  double padm_nopoint_cap = -1.0;   // HBS_PADM_NOPOINT_CAP (< 0: off)
  int64_t clns_nodes = 200;         // HBS_CLNS_NODES: node limit per rung
  double clns_time = 1.0;           // HBS_CLNS_TIME: budget of the whole ladder
  std::vector<double> clns_ladder{0.0};  // HBS_CLNS_LADDER: unpin fractions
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
    const bool all = hbs_env_on("HBS_ROOT_PRIMAL", false);
    RootPrimalConfig c;
    c.dvs = hbs_env_on("HBS_DVS", all);
    c.dvs_lane = hbs_env_on("HBS_DVS_LANE", all);
    c.dvs_fallback = hbs_env_on("HBS_DVS_FALLBACK", all);
    c.dvs_early_fallback =
      c.dvs_fallback && hbs_env_on("HBS_DVS_EARLY_FALLBACK", all);
    c.clns = hbs_env_on("HBS_CLNS", all);
    c.repair_warm = hbs_env_on("HBS_REPAIR_WARM", all);
    c.root_overlay = hbs_env_on("HBS_ROOT_OVERLAY", all);
    c.dvs_time = hbs_env_double("HBS_DVS_TIME", c.dvs_time);
    c.dvs_dry = hbs_env_double("HBS_DVS_DRY", c.dvs_dry);
    c.dvs_seeded_dry =
      hbs_env_double("HBS_DVS_SEEDED_DRY", all ? 0.03 : c.dvs_dry);
    c.dvs_lane_dry_min =
      hbs_env_double("HBS_DVS_LANE_DRY_MIN", all ? 0.1 : c.dvs_lane_dry_min);
    c.dvs_fallback_time =
      hbs_env_double("HBS_DVS_FALLBACK_TIME", c.dvs_fallback_time);
    c.dvs_max_nnz = (int64_t)hbs_env_double("HBS_DVS_MAX_NNZ",
                                            double(c.dvs_max_nnz));
    // an off word disables the cap (hbs_env_double would read it as 0,
    // i.e. NO no-point budget at all)
    {
      const char* v = std::getenv("HBS_PADM_NOPOINT_CAP");
      c.padm_nopoint_cap =
        v ? (::highs::bilevel::util::hbs_env_is_off_word(v)
               ? -1.0 : hbs_env_double("HBS_PADM_NOPOINT_CAP", -1.0))
          : (all ? 45.0 : -1.0);
    }
    c.clns_nodes = (int64_t)hbs_env_double("HBS_CLNS_NODES",
                                           all ? 2000.0 : double(c.clns_nodes));
    c.clns_time = hbs_env_double("HBS_CLNS_TIME", all ? 0.4 : c.clns_time);
    if (const char* v = std::getenv("HBS_CLNS_LADDER"))
      c.clns_ladder = root_primal_parse_list(v);
    else if (all)
      c.clns_ladder = {0.0, 0.1, 0.25, 0.5};
    c.log = ::highs::bilevel::util::hbs_verbose()
            || hbs_env_on("HBS_ROOT_PRIMAL_LOG", false);
    return c;
  }();
  return cfg;
}

}}}  // namespace highs::bilevel::core

#endif  // HIGHS_BILEVEL_CORE_ROOT_PRIMAL_HPP_
