// -----------------------------------------------------------------------------
/// @file
/// @brief  One shared parser for boolean BEERS_* environment gates.
///
///         Three incompatible conventions used to coexist (atoi, a
///         lower-cased word list, and a case-sensitive "0"/"off" check), so
///         the same syntax could ENABLE one feature and DISABLE another.
///         Every boolean env gate should go through beers_env_on/beers_env_off.
// -----------------------------------------------------------------------------

#ifndef BEERS_UTIL_ENV_FLAG_HPP
#define BEERS_UTIL_ENV_FLAG_HPP 1

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <iostream>
#include <string>

namespace beers { namespace util {
  // True when the variable is set to a recognized OFF word/number.
  // Recognized (case-insensitive): off/false/no/0.  ON words: on/true/yes,
  // or any nonzero integer.  Unrecognized values warn once and count as ON
  // (matching the historic "anything else enables" convention).
  inline bool beers_env_value_off(const char* name, const char* v)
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
  inline bool beers_env_on(const char* name, bool default_on)
  {
    const char* v = std::getenv(name);
    if (!v) return default_on;
    return !beers_env_value_off(name, v);
  }

  /// A fail-closed switch: how a gate that must not open by accident reads
  /// its variable.  Same vocabulary as beers_env_value_off (case-insensitive
  /// on/true/yes or a nonzero integer; off/false/no or 0), but an
  /// unrecognised value is kInvalid instead of ON, and nothing is printed:
  /// the caller refuses and says why.  Strict: the empty string, any
  /// leading or trailing whitespace, trailing characters after a number and
  /// an integer outside the range of long are all kInvalid.
  enum class EnvSwitch { kUnset, kOff, kOn, kInvalid };
  inline EnvSwitch beers_env_switch(const char* name)
  {
    const char* v = std::getenv(name);
    if (!v) return EnvSwitch::kUnset;
    std::string s(v);
    if (s.empty() || std::isspace((unsigned char)s.front()) ||
        std::isspace((unsigned char)s.back()))
      return EnvSwitch::kInvalid;
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return (char)std::tolower(c); });
    if (s == "off" || s == "false" || s == "no") return EnvSwitch::kOff;
    if (s == "on" || s == "true" || s == "yes") return EnvSwitch::kOn;
    char* end = nullptr;
    errno = 0;
    const long n = std::strtol(s.c_str(), &end, 10);
    if (end == s.c_str() + s.size() && errno != ERANGE)
      return n == 0 ? EnvSwitch::kOff : EnvSwitch::kOn;
    return EnvSwitch::kInvalid;
  }

  /// The -V gate.  ONE predicate for every bracket-tagged `[tag] ...`
  /// diagnostic line: the default log shows the phase summaries only (read
  /// instance / presolve / KKT model / extended formulation / root / tree /
  /// report), and -V adds the per-mechanism detail behind them.
  ///
  /// Inside a VerboseScope it is the scope's value, the same on every
  /// thread.  Outside one -- a model built before Solver::solve, or a HiGHS
  /// object driven directly -- it is BEERS_VERBOSE, read on each call.
  /// Defined in the library (log_layout.cpp), so the executable and
  /// libbeers share the value.
  bool beers_verbose();

  /// Sets the value beers_verbose() returns for its lifetime, at the entry
  /// of a run: the beers executable's main (from -V), and
  /// Solver::print_config_banner and Solver::solve (each from
  /// Options::verbose, for its own duration).  The outermost scope decides;
  /// a scope opened while another is alive changes nothing, so the
  /// executable's -V holds through its solve.  With `or_environment`,
  /// BEERS_VERBOSE switches an off value on, read once here.  A scope is
  /// opened before the solve starts any thread and closed after they are
  /// joined; the value is an atomic all the same.
  ///
  /// The value is one per process.  Two solves that overlap in time in one
  /// process both run with the value of the scope opened first, whatever
  /// the second one's option says; once the first scope closes, the rest of
  /// the second solve reads BEERS_VERBOSE, as code outside any scope does.
  /// A library caller's model construction runs between the banner's scope
  /// and the solve's, outside both: it reads BEERS_VERBOSE, unless the
  /// caller opens one VerboseScope around construction and solve, as the
  /// executable does.
  class VerboseScope
  {
  public:
    explicit VerboseScope(bool verbose, bool or_environment = false);
    ~VerboseScope();
    VerboseScope(const VerboseScope&) = delete;
    VerboseScope& operator=(const VerboseScope&) = delete;

  private:
    bool owner_ = false;
  };

  /// The BEERS_NODE_PROFILE gate of the node-profile timers and of the
  /// [node-profile] lines in the solving report.  The variable counts when
  /// it is set, whatever its value.  Read on the first call and kept for
  /// the rest of the process, so every site sees the same answer.
  inline bool beers_node_profile()
  {
    static const bool on = std::getenv("BEERS_NODE_PROFILE") != nullptr;
    return on;
  }

  /// Double knob (fractions, seconds, penalties).  Same word handling as
  /// beers_env_int: off-words mean 0.0, on-words mean the default, and a
  /// non-numeric value warns and keeps the default rather than silently
  /// parsing to 0.0 (which for a gate-like fraction would disable the
  /// feature on a typo).
  inline double beers_env_double(const char* name, double default_value)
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
  /// that used "BEERS_X=off" under the old atoi parsing keep disabling the
  /// feature.  On-words mean the default (mode) value.  Any other
  /// non-numeric value warns and keeps the default rather than silently
  /// becoming 0, which for a default-on mode knob would DISABLE the feature
  /// on "BEERS_X=on".
  inline int beers_env_int(const char* name, int default_value)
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
  /// default.  Unlike beers_env_double no word has a meaning of its own, so
  /// "off" cannot stand for a parameter's 0.
  inline double beers_env_number(const char* name, double default_value)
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
  inline int beers_env_integer(const char* name, int default_value)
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

}}  // namespace beers::util

#endif  // BEERS_UTIL_ENV_FLAG_HPP
