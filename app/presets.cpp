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
        {},
        {
          // Primal heuristics: root PADM and node PADM only.
          {"bilevel_greedy",                  "off"},
          {"bilevel_rounding",                "off"},
          {"bilevel_dvs_seeded",              "off"},
          {"bilevel_dvs_root_lp",             "off"},
          {"bilevel_dvs_no_point",            "off"},
          {"bilevel_clns",                    "off"},
          {"bilevel_root_dual_overlay",       "off"},
          {"bilevel_padm_lanes",              "off"},
          // Root probing, pair propagation, reduced-cost tightening (at
          // the root, which includes the probe's own fixing, and at nodes).
          {"bilevel_root_probing",            "off"},
          {"bilevel_compl_propagation",       "0"},
          {"bilevel_reduced_cost_tightening", "0"},
          // Lambda machinery in the tree.
          {"bilevel_lambda_probing",          "off"},
          {"bilevel_dual_cleanup",            "off"},
          // The dual repair at fixed primal points: off as it was while
          // the clean-up structure it uses was built only for the clean-up.
          {"bilevel_user_solution_dual_repair", "off"},
          // Strong duality: corner rows only (no EF row, no exact SD row).
          {"bilevel_sd_root_ef",              "off"},
          {"bilevel_sd_exact_row",            "off"},
          // Family-specific cuts.
          {"bilevel_strategy_value_cuts",     "off"},
          // Restarts.
          {"bilevel_pair_restarts",           "off"},
          // Complementarity intersection cuts off, as -C none (measured
          // faster than root cuts in this setup: litbase-cnone-300 vs
          // litbase-300).
          {"bilevel_compl_root_cuts",         "off"},
          {"bilevel_compl_node_cuts",         "off"},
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
