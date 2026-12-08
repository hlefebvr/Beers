// Runner of the Beers Catch cases (beers-unit-tests).  Define the cases in
// their own files; do not define CATCH_CONFIG_MAIN or CATCH_CONFIG_RUNNER
// anywhere else in this binary.
//
// The process pins bilevel_simplex_solver to "highs" for every option set
// it creates; "--simplex-solver beers-lp" (anywhere on the command line)
// runs the cases against the Beers LP engine instead, as the upstream
// suite's runner does (third_party/highs/check/TestMain.cpp).
// Available under the MIT License; see LICENSE.
#define CATCH_CONFIG_RUNNER
#include <cstring>
#include <string>
#include <vector>

#include "beers/core/feature_controls.h"
#include "catch.hpp"

int main(int argc, char* argv[]) {
  std::string solver = "highs";
  std::vector<char*> args;
  for (int i = 0; i < argc; ++i) {
    if (i > 0 && std::strcmp(argv[i], "--simplex-solver") == 0 &&
        i + 1 < argc) {
      solver = argv[++i];
      continue;
    }
    args.push_back(argv[i]);
  }
  beers::core::set_simplex_solver_process_default(solver);
  return Catch::Session().run(int(args.size()), args.data());
}
