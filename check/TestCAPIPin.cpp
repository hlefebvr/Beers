// The C API tests check the built-in simplex, as the unit tests do
// (TestMain.cpp): this process pins every option set it creates to
// bilevel_simplex_solver = highs.
#include "beers/core/feature_controls.h"

extern "C" void pinBuiltinSimplexForTests(void) {
  beers::core::set_simplex_solver_process_default("highs");
}
