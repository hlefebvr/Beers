// -----------------------------------------------------------------------------
/// @file
/// @brief  One shared parser for boolean HBS_* environment gates.
///
///         Three incompatible conventions used to coexist (atoi, a
///         lower-cased word list, and a case-sensitive "0"/"off" check), so
///         the same syntax could ENABLE one feature and DISABLE another.
///         Every boolean env gate should go through hbs_env_on/hbs_env_off.
// -----------------------------------------------------------------------------

#ifndef BILEVEL_DATA_ENV_FLAG_HPP
#define BILEVEL_DATA_ENV_FLAG_HPP 1

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <iostream>
#include <string>

namespace highs::bilevel::util
{
  // True when the variable is set to a recognized OFF word/number.
  // Recognized (case-insensitive): off/false/no/0.  ON words: on/true/yes,
  // or any nonzero integer.  Unrecognized values warn once and count as ON
  // (matching the historic "anything else enables" convention).
  inline bool hbs_env_value_off(const char* name, const char* v)
  {
    std::string s(v);
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return (char)std::tolower(c); });
    if (s == "off" || s == "false" || s == "no" || s == "0") return true;
    if (s == "on" || s == "true" || s == "yes") return false;
    char* end = nullptr;
    const long n = std::strtol(s.c_str(), &end, 10);
    if (end != s.c_str() && *end == '\0') return n == 0;
    std::cerr << "[env] warning: unrecognized value '" << v << "' for "
              << name << ", treating as ON\n";
    return false;
  }

  /// Boolean gate with a default for the unset case.
  inline bool hbs_env_on(const char* name, bool default_on)
  {
    const char* v = std::getenv(name);
    if (!v) return default_on;
    return !hbs_env_value_off(name, v);
  }

  /// The -V gate (the app sets/unsets HBS_VERBOSE from the flag).  ONE
  /// predicate for every bracket-tagged `[tag] ...` diagnostic line: the
  /// default log shows the phase summaries only (read instance / presolve /
  /// KKT model / extended formulation / root / tree / report), and -V adds
  /// the per-mechanism detail behind them.
  inline bool hbs_verbose() { return hbs_env_on("HBS_VERBOSE", false); }

  /// Default-ON boolean gate: the convention for presolve rule gates
  /// (HBS_UL_*/HBS_LL_*), where unset means enabled and the knob exists as
  /// an ablation switch.  One definition here instead of a private static
  /// per consumer class.
  inline bool hbs_env_gate_on(const char* name)
  {
    return hbs_env_on(name, /*default_on=*/true);
  }

  /// Double knob (fractions, seconds, penalties).  Same word handling as
  /// hbs_env_int: off-words mean 0.0, on-words mean the default, and a
  /// non-numeric value warns and keeps the default rather than silently
  /// parsing to 0.0 (which for a gate-like fraction would disable the
  /// feature on a typo).
  inline double hbs_env_double(const char* name, double default_value)
  {
    const char* v = std::getenv(name);
    if (!v || !*v) return default_value;
    std::string s(v);
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return (char)std::tolower(c); });
    if (s == "off" || s == "false" || s == "no") return 0.0;
    if (s == "on" || s == "true" || s == "yes") return default_value;
    char* end = nullptr;
    const double x = std::strtod(v, &end);
    if (end == v || *end != '\0')
      {
        std::cerr << "[env] warning: non-numeric value '" << v << "' for "
                  << name << ", keeping default " << default_value << "\n";
        return default_value;
      }
    return x;
  }

  /// Integer knob (modes etc.).  Off-words (off/false/no) mean 0 -- scripts
  /// that used "HBS_X=off" under the old atoi parsing keep disabling the
  /// feature.  On-words mean the default (mode) value.  Any other
  /// non-numeric value warns and keeps the default rather than silently
  /// becoming 0, which for a default-on mode knob would DISABLE the feature
  /// on "HBS_X=on".
  inline int hbs_env_int(const char* name, int default_value)
  {
    const char* v = std::getenv(name);
    if (!v) return default_value;
    std::string s(v);
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return (char)std::tolower(c); });
    if (s == "off" || s == "false" || s == "no") return 0;
    if (s == "on" || s == "true" || s == "yes") return default_value;
    char* end = nullptr;
    const long n = std::strtol(v, &end, 10);
    if (end == v || *end != '\0')
      {
        std::cerr << "[env] warning: non-numeric value '" << v << "' for "
                  << name << ", keeping default " << default_value << "\n";
        return default_value;
      }
    return (int)n;
  }

  /// Numeric diagnostic or test parameter, parsed strictly: unset means the
  /// default, a number (strtod, so "inf" and "nan" too) is taken as given,
  /// and anything else -- an off/on word included -- warns and keeps the
  /// default.  Unlike hbs_env_double no word has a meaning of its own, so a
  /// parameter whose 0 selects a different code path (HBS_HEUR_POOL_FRAC)
  /// cannot be reached by "off".
  inline double hbs_env_number(const char* name, double default_value)
  {
    const char* v = std::getenv(name);
    if (!v) return default_value;
    char* end = nullptr;
    const double x = std::strtod(v, &end);
    if (end == v || *end != '\0')
      {
        std::cerr << "[env] warning: non-numeric value '" << v << "' for "
                  << name << ", keeping default " << default_value << "\n";
        return default_value;
      }
    return x;
  }

  /// The same for an integer parameter (strtol, base 10).
  inline int hbs_env_integer(const char* name, int default_value)
  {
    const char* v = std::getenv(name);
    if (!v) return default_value;
    char* end = nullptr;
    const long n = std::strtol(v, &end, 10);
    if (end == v || *end != '\0')
      {
        std::cerr << "[env] warning: non-integer value '" << v << "' for "
                  << name << ", keeping default " << default_value << "\n";
        return default_value;
      }
    return (int)n;
  }

}  // namespace highs::bilevel::util

#endif  // BILEVEL_DATA_ENV_FLAG_HPP
