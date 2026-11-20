// Available under the MIT License; see LICENSE.
#include "beers/lp/PinEnv.h"

#include <algorithm>
#include <cassert>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

namespace beers { namespace lp {
namespace {

// Every BEERS_PIN_* variable an engine file reads (solver_options.md has a
// row for each).
const char* const kNames[] = {
    "BEERS_PIN_DRIFT_LOG",
    "BEERS_PIN_ITLOG",
    "BEERS_PIN_ITLOG_VARS",
    "BEERS_PIN_PERTURB_LOG",
    "BEERS_PIN_PERTURB_MAX_ROWS",
    "BEERS_PIN_SOLVE_LOG",
    "BEERS_PIN_TIMERS",
};

struct Snapshot {
  std::vector<std::pair<const char*, std::string>> set;  // name, value
  Snapshot() {
    for (const char* name : kNames)
      if (const char* v = std::getenv(name)) set.emplace_back(name, v);
  }
};

const Snapshot& snapshot() {
  static const Snapshot s;
  return s;
}

}  // namespace

const char* pinEnv(const char* name) {
  assert(std::find_if(std::begin(kNames), std::end(kNames), [&](const char* k) { return std::strcmp(k, name) == 0; }) !=
         std::end(kNames));
  for (const auto& kv : snapshot().set)
    if (std::strcmp(kv.first, name) == 0) return kv.second.c_str();
  return nullptr;
}

bool pinEnvOn(const char* name, bool dflt) {
  const char* v = pinEnv(name);
  if (!v) return dflt;
  std::string s(v);
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return char(std::tolower(c)); });
  return !(s == "0" || s == "off" || s == "false" || s == "no");
}

int pinEnvInt(const char* name, int dflt) {
  const char* v = pinEnv(name);
  if (!v) return dflt;
  char* end = nullptr;
  const long n = std::strtol(v, &end, 10);
  if (end == v || *end != '\0') {
    std::fprintf(stderr,
                 "[env] warning: non-integer value '%s' for %s, keeping "
                 "default %d\n",
                 v, name, dflt);
    return dflt;
  }
  return int(n);
}

}}  // namespace beers::lp
