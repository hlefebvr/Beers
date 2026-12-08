// Writing a solution with ranging information: the ranging is computed
// outside a run, by writeSolution and at the end of a run.
// Available under the MIT License; see LICENSE.
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>

#include "Highs.h"
#include "catch.hpp"

const bool dev_run = false;

TEST_CASE("Ranging-write-solution", "[highs_test_ranging]") {
  // Writing a solution with ranging computes the ranging outside a run,
  // both from writeSolution and from the end of run
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string model_file =
      std::string(BEERS_CHECK_LP_DIR) + "/adlittle.mps";
  auto fileHasRanging = [](const std::string& file_name) {
    std::ifstream file(file_name);
    std::stringstream contents;
    contents << file.rdbuf();
    const std::string text = contents.str();
    return text.find("\n# Ranging\nValid\n") != std::string::npos &&
           text.find("\n# Cost ranging\n") != std::string::npos &&
           text.find("\n# Bound ranging\n") != std::string::npos;
  };
  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  REQUIRE(highs.readModel(model_file) == HighsStatus::kOk);
  REQUIRE(highs.run() == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("ranging", "on") == HighsStatus::kOk);

  const std::string write_file = test_name + "-write.sol";
  REQUIRE(highs.writeSolution(write_file, kSolutionStyleRaw) ==
          HighsStatus::kOk);
  REQUIRE(fileHasRanging(write_file));
  std::remove(write_file.c_str());

  const std::string run_file = test_name + "-run.sol";
  highs.clearSolver();
  REQUIRE(highs.setOptionValue("solution_file", run_file) == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("write_solution_style", kSolutionStyleRaw) ==
          HighsStatus::kOk);
  REQUIRE(highs.run() == HighsStatus::kOk);
  REQUIRE(fileHasRanging(run_file));
  std::remove(run_file.c_str());
}
