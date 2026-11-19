// Available under the MIT License; see LICENSE.
// The engine's environment overrides (BEERS_PIN_*), captured once per
// process.  Every engine instance -- node, probe copy, cleanup and face
// lanes, on every worker thread -- reads the same snapshot instead of
// calling getenv per construction or load (getenv is not safe against a
// concurrent setenv).  Set the variables before the first engine is built.
#ifndef LP_IFACE_PIN_PIN_ENV_H_
#define LP_IFACE_PIN_PIN_ENV_H_

namespace beers { namespace lp {

// The value of one of the engine's BEERS_PIN_* variables, nullptr when unset.
// Only the names listed in PinEnv.cpp are captured.
const char* pinEnv(const char* name);

// Switch semantics shared by every engine switch (the rule of the bilevel
// env helper): unset -> dflt; "0", "off", "false", "no" (any case) -> off;
// anything else -> on.
bool pinEnvOn(const char* name, bool dflt);

}}  // namespace beers::lp

#endif
