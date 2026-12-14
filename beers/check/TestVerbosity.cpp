// The verbosity of a run: VerboseScope sets what beers_verbose() returns,
// and the readers that gate a log on it give each solve of a process its
// own value.
// Available under the MIT License; see LICENSE.
#include <cstdlib>
#include <string>

#include "beers/mip/root_primal.hpp"
#include "beers/util/env_flag.hpp"
#include "beers/util/log_layout.hpp"
#include "catch.hpp"

namespace {
// BEERS_VERBOSE and BEERS_ROOT_PRIMAL_LOG unset for the case, and restored.
struct CleanEnvironment {
  const char* names[2] = {"BEERS_VERBOSE", "BEERS_ROOT_PRIMAL_LOG"};
  std::string saved[2];
  bool had[2] = {false, false};
  CleanEnvironment() {
    for (int i = 0; i < 2; ++i) {
      const char* v = std::getenv(names[i]);
      had[i] = v != nullptr;
      if (v) saved[i] = v;
      unsetenv(names[i]);
    }
  }
  ~CleanEnvironment() {
    for (int i = 0; i < 2; ++i) {
      if (had[i])
        setenv(names[i], saved[i].c_str(), 1);
      else
        unsetenv(names[i]);
    }
  }
};
}  // namespace

TEST_CASE("verbose-scope-value", "[verbosity]") {
  using beers::util::beers_verbose;
  using beers::util::VerboseScope;
  CleanEnvironment env;
  REQUIRE_FALSE(beers_verbose());
  {
    const VerboseScope outer(true);
    REQUIRE(beers_verbose());
    {
      // the outermost scope decides
      const VerboseScope inner(false, /*or_environment=*/true);
      REQUIRE(beers_verbose());
    }
    REQUIRE(beers_verbose());
  }
  REQUIRE_FALSE(beers_verbose());
  setenv("BEERS_VERBOSE", "1", 1);
  // outside a scope: the environment, read on each call
  REQUIRE(beers_verbose());
  {
    // the executable's form: the flag alone
    const VerboseScope scope(false);
    REQUIRE_FALSE(beers_verbose());
  }
  {
    // the library's form: the option, or the environment
    const VerboseScope scope(false, /*or_environment=*/true);
    REQUIRE(beers_verbose());
    unsetenv("BEERS_VERBOSE");
    REQUIRE(beers_verbose());
  }
  REQUIRE_FALSE(beers_verbose());
}

// Two solves of one process with different verbosity: each gets its own
// value at every reader, the first one's value is not kept.
TEST_CASE("verbose-two-solves", "[verbosity]") {
  CleanEnvironment env;
  for (const bool verbose : {true, false, true}) {
    const beers::util::VerboseScope scope(verbose);
    REQUIRE(beers::util::beers_verbose() == verbose);
    REQUIRE(beers::util::log_tree_view() == !verbose);
    REQUIRE(beers::core::root_primal_log() == verbose);
  }
}
