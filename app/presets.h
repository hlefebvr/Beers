// -----------------------------------------------------------------------------
/// @file
/// @brief  Named configurations for `highs-bilevel --preset <name>`.
///
///         A preset is a fixed list of solver option settings, a bundle of
///         environment knobs and a cut mode.  The tables live in presets.cpp
///         and nothing else does, so a preset is edited by editing its list.
///         Every knob and option name in that file must have a row in
///         highs/bilevel/docs/solver_options.md; the ctest
///         hbs_presets_documented checks this, so a renamed or deleted knob
///         fails the build's tests instead of silently measuring the
///         defaults.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_APP_PRESETS_H
#define HIGHS_BILEVEL_APP_PRESETS_H 1

#include <string>
#include <vector>

namespace highs::bilevel::app
{
  struct PresetKnob
  {
    const char* name;
    const char* value;
  };

  struct Preset
  {
    const char* name;
    const char* description;
    /// -C value the preset implies ("" = leave the cut mode alone).
    const char* cut_mode;
    std::vector<PresetKnob> knobs;
    /// Solver option settings (name, value), placed in front of the
    /// command line's own settings; a name the command line sets is
    /// dropped from this list and named as an override.
    std::vector<PresetKnob> options;
  };

  /// All presets, in the order --help lists them.
  const std::vector<Preset>& presets();

  /// The preset called `name`, or nullptr.
  const Preset* find_preset(const std::string& name);

  /// Export the preset's knobs into the environment.  A knob the caller
  /// already set keeps the caller's value (explicit beats preset); the names
  /// of those knobs are returned so the banner can say so.
  std::vector<std::string> apply_preset_knobs(const Preset& preset);
} // namespace highs::bilevel::app

#endif // HIGHS_BILEVEL_APP_PRESETS_H
