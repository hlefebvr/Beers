/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/ComplProbeSettings.h
 * @brief The settings the complementarity root probe (MipSolverDataProbe.cpp)
 * and its probe pass (ProbePass.cpp) share: the per-solve iteration cap of a
 * probe LP, the latched environment snapshot and the probe LP census file.
 */
#ifndef BEERS_MIP_COMPL_PROBE_SETTINGS_H_
#define BEERS_MIP_COMPL_PROBE_SETTINGS_H_

#include <cstdio>

namespace beers {
namespace mip {

// Per-solve simplex iteration cap of EVERY probe LP (serial, parallel
// workers); the best of five measured values.
constexpr int kProbeIterLimit = 200;
// Snapshot of the probe's remaining environment setting (diagnostics only),
// latched per process on first use.
struct ProbeEnvConfig {
  bool trace;          // BEERS_PROBE_TRACE: probe tracing/time-split diagnostics
  // max(10 x kProbeIterLimit, 1000): the per-solve iteration cap of the
  // engine route's base re-solve (rebase).  A capped-out re-solve keeps
  // its end state as the checkpoint and continues at the next LP-backed
  // eval, so its work accumulates instead of being redone from the old
  // checkpoint (with every re-solve capped the sides start from a state
  // hundreds of decisions behind, cap out too, and the fixings are lost).
  int rebase_cap;
  // Iteration bound of an idle re-solve of the value gate
  // (kProbeValueGate; 0: no pivot).
  int value_idle_it = 0;
};
const ProbeEnvConfig& probeEnv();
// diagnostic (BEERS_LP_PROBE_LOG=<path>): the probe LP census -- one
// PROBELP line per LP solve of a probe pass (warm base solve, forced side,
// base re-solve, pre-sniff copy), one PROBEPASS line per pass and one
// PROBEDEC line with the pass's decided sides.  nullptr when off.
FILE* probeCensusFile();

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_COMPL_PROBE_SETTINGS_H_
