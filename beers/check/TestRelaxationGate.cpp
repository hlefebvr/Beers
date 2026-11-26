// -----------------------------------------------------------------------------
/// @file
/// @brief  The C++ side of the relaxation gate (issue #105): the
///         KktReformulation constructor refuses RelaxationMode::MIP_LP
///         unless BEERS_ALLOW_MIP_LP is on, so no entry point reaches the
///         internal relaxation by accident.  Matched controls: the same
///         construction with the switch on, and LP_LP without it.
///
///         usage: beers-test-relaxation-gate <instance without extension>
// -----------------------------------------------------------------------------

#include <cstdlib>
#include <iostream>
#include <string>

#include <beers/core/kkt_reformulation.h>
#include <beers/data/default_exception.hpp>
#include <beers/data/file_handling.hpp>

namespace {

using Problem = beers::core::KktReformulation;
using beers::core::RelaxationMode;

int failures = 0;

void check(bool ok, const std::string& what) {
  if (!ok) {
    std::cerr << "FAIL: " << what << "\n";
    ++failures;
  }
}

// "" when the construction succeeds, else the exception's message.
std::string construct(const std::string& path, RelaxationMode mode) {
  try {
    Problem problem(beers::util::FileHandling::get_mps_filename(path),
                    beers::util::FileHandling::get_aux_filename(path), mode);
    check(problem.relaxation_mode() == mode, "mode kept");
    return "";
  } catch (const beers::util::DefaultException& e) {
    return e.message();
  }
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::cerr << "usage: " << argv[0] << " <instance>\n";
    return 2;
  }
  const std::string path = argv[1];
  for (const char* off : {static_cast<const char*>(nullptr), "0", "off"}) {
    if (off)
      setenv("BEERS_ALLOW_MIP_LP", off, 1);
    else
      unsetenv("BEERS_ALLOW_MIP_LP");
    const std::string label =
        std::string("BEERS_ALLOW_MIP_LP=") + (off ? off : "<unset>");
    check(!Problem::mip_lp_allowed(), label + ": not allowed");
    const std::string msg = construct(path, RelaxationMode::MIP_LP);
    check(msg == Problem::mip_lp_refusal(), label + ": MIP_LP refused, got '" +
                                                msg + "'");
    check(construct(path, RelaxationMode::LP_LP).empty(),
          label + ": LP_LP constructs");
  }
  setenv("BEERS_ALLOW_MIP_LP", "1", 1);
  check(Problem::mip_lp_allowed(), "BEERS_ALLOW_MIP_LP=1: allowed");
  check(construct(path, RelaxationMode::MIP_LP).empty(),
        "BEERS_ALLOW_MIP_LP=1: MIP_LP constructs");
  if (failures) return 1;
  std::cout << "relaxation gate: MIP_LP refused unset, =0, =off; "
               "constructs with =1; LP_LP always\n";
  return 0;
}
