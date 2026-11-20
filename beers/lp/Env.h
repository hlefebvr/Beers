// Available under the MIT License; see LICENSE.
// The engine's environment overrides (BEERS_PIN_*), captured once per
// process.  Every engine instance -- node, probe copy, cleanup and face
// lanes, on every worker thread -- reads the same snapshot instead of
// calling getenv per construction or load (getenv is not safe against a
// concurrent setenv).  Set the variables before the first engine is built.
#ifndef BEERS_LP_ENV_H_
#define BEERS_LP_ENV_H_

namespace beers { namespace lp {

// The value of one of the engine's BEERS_PIN_* variables, nullptr when unset.
// Only the names listed in Env.cpp are captured.
const char* envValue(const char* name);

// Switch semantics shared by every engine switch (the rule of the bilevel
// env helper): unset -> dflt; "0", "off", "false", "no" (any case) -> off;
// anything else -> on.
bool envOn(const char* name, bool dflt);

// An integer setting, parsed strictly (the rule of the bilevel env helper):
// unset -> dflt; a base-10 integer -> its value; anything else warns on
// stderr and keeps dflt.
int envInt(const char* name, int dflt);

}}  // namespace beers::lp

#endif
