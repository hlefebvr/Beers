// -----------------------------------------------------------------------------
/// @file
/// @brief  The preset tables for `highs-bilevel --preset <name>` (presets.h).
///
///         Format: one {"NAME", "value"} entry per line, environment knobs
///         first, then solver options.  Their semantics are documented in
///         highs/bilevel/docs/solver_options.md, which must list every name
///         used here (ctest hbs_presets_documented).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include "presets.h"

#include <cstdlib>

namespace highs::bilevel::app
{
  const std::vector<Preset>&
  presets()
  {
    static const std::vector<Preset> kPresets = {
      {
        "literature",
        "literature-only setup: PADM heuristics, SD corner rows, "
        "no compl. cuts",
        // Complementarity intersection cuts off (measured faster than root
        // cuts in this setup: litbase-cnone-300 vs litbase-300).
        "none",
        {
          // Primal heuristics: root PADM and node PADM only (the others are
          // options below).
          {"HBS_CLNS",                 "0"},
          {"HBS_ROOT_OVERLAY",         "0"},
          // Root probing (with it the probe's own reduced-cost fixing),
          // pair propagation, reduced-cost tightening.
          {"HIGHS_COMPL_PROBE",        "0"},
          {"HIGHS_COMPL_PROP",         "0"},
          {"HIGHS_COMPL_REDCOST",      "0"},
          // Lambda machinery in the tree (lambda probing: option below).
          {"HBS_LAMBDA_CLEANUP",       "0"},
          // Strong duality: corner rows only (no EF row; the exact SD row
          // is an option below).
          {"HBS_SD_AGGREGATE_EF",      "0"},
          // Restarts.
          {"HBS_PAIR_RESTART",         "0"},
        },
        {
          // Primal heuristics: root PADM and node PADM only.
          {"bilevel_greedy",                  "off"},
          {"bilevel_rounding",                "off"},
          {"bilevel_dvs_seeded",              "off"},
          {"bilevel_dvs_root_lp",             "off"},
          {"bilevel_dvs_no_point",            "off"},
          {"bilevel_padm_lanes",              "off"},
          {"bilevel_lambda_probing",          "off"},
          // Strong duality: no exact SD row.
          {"bilevel_sd_exact_row",            "off"},
          // Family-specific cuts.
          {"bilevel_strategy_value_cuts",     "off"},
        },
      },
    };
    return kPresets;
  }

  const Preset*
  find_preset(const std::string& name)
  {
    for (const Preset& p : presets())
      if (name == p.name) return &p;
    return nullptr;
  }

  std::vector<std::string>
  apply_preset_knobs(const Preset& preset)
  {
    std::vector<std::string> kept;
    for (const PresetKnob& k : preset.knobs)
      {
        if (std::getenv(k.name))
          kept.push_back(k.name);
        else
          setenv(k.name, k.value, 0);
      }
    return kept;
  }
} // namespace highs::bilevel::app
