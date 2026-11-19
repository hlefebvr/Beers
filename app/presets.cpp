// -----------------------------------------------------------------------------
/// @file
/// @brief  The preset tables for `highs-bilevel --preset <name>` (presets.h).
///
///         Format: one {"KNOB", "value"} entry per line.  Knob semantics are
///         documented in highs/bilevel/docs/solver_options.md, which must
///         list every name used here (ctest hbs_presets_documented).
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
        // No node engine: every interface LP is solved by the in-tree
        // HiGHS LP solver alone, so the literature arm measures none of the
        // fork's pinlp engine work.
        "none",
        {
          // Primal heuristics: root PADM and node PADM only.
          {"HBS_GREEDY",               "0"},
          {"HBS_ROUND",                "0"},
          {"HBS_DVS",                  "0"},
          {"HBS_DVS_ROOTLP",           "0"},
          {"HBS_DVS_NOPOINT",          "0"},
          {"HBS_CLNS",                 "0"},
          {"HBS_ROOT_OVERLAY",         "0"},
          {"HBS_PADM_LANES",           "0"},
          // Root probing (with it the probe's own reduced-cost fixing),
          // pair propagation, reduced-cost tightening.
          {"HIGHS_COMPL_PROBE",        "0"},
          {"HIGHS_COMPL_PROP",         "0"},
          {"HIGHS_COMPL_REDCOST",      "0"},
          // Lambda machinery in the tree.
          {"HBS_LAMBDA_CLEANUP",       "0"},
          {"HBS_LAMBDA_PROBE",         "0"},
          // Strong duality: corner rows only (no EF row, no exact SD row).
          {"HBS_SD_EXACT",             "0"},
          {"HBS_SD_AGGREGATE_EF",      "0"},
          // Family-specific cuts.
          {"HBS_STRATEGY_CUTS",        "0"},
          // Restarts.
          {"HBS_PAIR_RESTART",         "0"},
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
