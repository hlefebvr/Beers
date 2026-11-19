// -----------------------------------------------------------------------------
/// @file
/// @brief  Named configurations for `highs-bilevel --preset <name>`.
///
///         A preset is a fixed list of solver option settings (feature
///         controls, feature_controls.h).  The tables live in presets.cpp
///         and nothing else does, so a preset is edited by editing its
///         list.  Every option a preset sets must have a row in the
///         feature-control table of highs/bilevel/docs/solver_options.md
///         whose `literature` column holds the value; the ctest
///         hbs_presets_documented checks this, so a renamed or deleted
///         option fails the build's tests instead of silently measuring the
///         defaults (an unknown option name also stops the run).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_APP_PRESETS_H
#define HIGHS_BILEVEL_APP_PRESETS_H 1

#include <string>
#include <vector>

namespace highs::bilevel::app
{
  struct PresetSetting
  {
    const char* name;
    const char* value;
  };

  struct Preset
  {
    const char* name;
    const char* description;
    /// Solver option settings (name, value), placed in front of the
    /// command line's own settings; a name the command line sets is
    /// dropped from this list and named as an override.
    std::vector<PresetSetting> options;
  };

  /// All presets, in the order --help lists them.
  const std::vector<Preset>& presets();

  /// The preset called `name`, or nullptr.
  const Preset* find_preset(const std::string& name);
} // namespace highs::bilevel::app

#endif // HIGHS_BILEVEL_APP_PRESETS_H
