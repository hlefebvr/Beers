// -----------------------------------------------------------------------------
/// @file
/// @brief  Shared support of the tests of the engine's routes on test LPs:
///         a check LP read into an LpModel, a test LP configured and loaded,
///         and the tally row of a route class with the difference of two
///         reads.  Needs BEERS_CHECK_LP_DIR (the directory of the check
///         LPs).  Test-side only -- never include from the library.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_CHECK_LP_ROUTE_TEST_SUPPORT_HPP
#define BEERS_CHECK_LP_ROUTE_TEST_SUPPORT_HPP 1

#include <cstdint>
#include <string>

#include "Highs.h"
#include "beers/check/BeersTestLp.h"
#include "beers/check/TestUtil.hpp"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/lp_iface/LpRouteTally.h"

namespace beers_test
{

// The check LP `name` (BEERS_CHECK_LP_DIR/<name>.mps) as a continuous
// LpModel; false when it cannot be read or converted.
inline bool readCheckLp(const std::string& name, LpModel& m) {
  Highs h;
  h.setOptionValue("output_flag", false);
  if (h.readModel(std::string(BEERS_CHECK_LP_DIR) + "/" + name + ".mps") ==
      HighsStatus::kError)
    return false;
  HighsLp lp = h.getLp();
  lp.integrality_.clear();
  return BeersObjectLp::fromHighsLp(lp, m) == LpReturn::kOk;
}

// A serial dual simplex LP, with or without LP presolve, loaded with
// `model`; throws on a failing call.
inline void setup(BeersTestLp& lp, const LpModel& model, bool presolve) {
  LpSettings settings;
  settings.method = LpMethod::kDualSimplex;
  settings.presolve = presolve ? LpToggle::kOn : LpToggle::kOff;
  settings.threads = LpThreads::kSerial;
  throwing::check(lp.configure(settings) != LpReturn::kError, "configure");
  throwing::check(lp.loadModel(model) != LpReturn::kError, "load");
}

// The tally row of a route class.
inline LpRouteClassCounts row(LpRouteClass cls) {
  LpRouteCounts counts;
  lpRouteTallyRead(counts);
  return counts.cls[int(cls)];
}
// What moved in a class row.
struct Delta {
  int64_t offered, answered, declined, unshaped;
};
inline Delta delta(const LpRouteClassCounts& a, const LpRouteClassCounts& b) {
  return {b.offered - a.offered, b.answered - a.answered,
          b.declined - a.declined, b.unshaped - a.unshaped};
}

}  // namespace beers_test

#endif  // BEERS_CHECK_LP_ROUTE_TEST_SUPPORT_HPP
