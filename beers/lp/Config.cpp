// Available under the MIT License; see LICENSE.
#include "beers/lp/Config.h"

#include <cstdlib>

#include "beers/lp/Env.h"

namespace beers { namespace lp {

const Config& Config::defaults() {
  static const Config config = [] {
    Config c;
    c.perturbMaxRows = envInt("BEERS_PIN_PERTURB_MAX_ROWS", c.perturbMaxRows);
    c.driftLog = envOn("BEERS_PIN_DRIFT_LOG", c.driftLog);
    // Diagnostics: one line per ordinary dual iteration (densities of
    // rho / alphaRow / alphaCol, leaving weight and violation, ratio-test
    // outcome) and one per solve entry; the watched variables' lines.
    if (const char* e = envValue("BEERS_PIN_ITLOG")) {
      c.itLog = std::fopen(e, "a");
      if (c.itLog) std::setvbuf(c.itLog, nullptr, _IOFBF, 1 << 20);
    }
    if (const char* e = envValue("BEERS_PIN_ITLOG_VARS")) {
      for (const char* p = e; *p;) {
        c.itLogVars.push_back(std::atoi(p));
        while (*p && *p != ',') ++p;
        if (*p == ',') ++p;
      }
    }
    // One line per solve: cold entry, primal infeasibilities at entry,
    // columns perturbed at entry, iterations, status.
    if (const char* path = envValue("BEERS_PIN_SOLVE_LOG")) c.solveLog = std::fopen(path, "w");
    c.perturbLog = envValue("BEERS_PIN_PERTURB_LOG") != nullptr;
    return c;
  }();
  return config;
}

}}  // namespace beers::lp
