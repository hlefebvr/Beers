// Main file for unit testing with catch. Define tests in a separate cpp
// file; do not define CATCH_CONFIG_MAIN or CATCH_CONFIG_RUNNER anywhere
// else. See correct-print-options in TestSetup.cpp.
//
// The HiGHS suite tests the built-in simplex, so this process pins
// bilevel_simplex_solver to "highs" for every option set it creates.
// "--simplex-solver beers-lp" (first on the command line) runs the same
// tests against the Beers LP engine instead: the conformance subset
// (ctest label beers_lp_conformance).
#define CATCH_CONFIG_RUNNER
#include <cstring>
#include <string>
#include <vector>

#include "beers/util/feature_controls.h"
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
