// -----------------------------------------------------------------------------
/// @file
/// @brief  The C++ side of the relaxation gate (issue #105): the
///         KktReformulation constructor admits RelaxationMode::LP_LP, admits
///         MIP_LP only when BEERS_ALLOW_MIP_LP holds an explicit on-value
///         (the gate fails closed: unset, an off-value, the empty string and
///         an unrecognised value all refuse, the last two saying the value
///         was not understood), and refuses every other mode (NONE, an
///         out-of-range value) whatever the switch says, so no entry point
///         reaches a non-lp-lp relaxation by accident.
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

bool contains(const std::string& s, const std::string& part) {
  return s.find(part) != std::string::npos;
}

// The modes that are never a KKT relaxation, whatever the switch says.
void checkNonKkt(const std::string& path, const std::string& label) {
  const std::string none = construct(path, RelaxationMode::NONE);
  check(contains(none, "relaxation mode NONE is not a KKT relaxation"),
        label + ": NONE refused, got '" + none + "'");
  const std::string cast = construct(path, static_cast<RelaxationMode>(7));
  check(contains(cast, "relaxation mode 7 is not a KKT relaxation"),
        label + ": out-of-range mode refused, got '" + cast + "'");
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::cerr << "usage: " << argv[0] << " <instance>\n";
    return 2;
  }
  const std::string path = argv[1];
  const std::string internal = "the mip-lp relaxation is internal and "
                               "experimental";
  // Values that refuse; `understood` = the refusal does not complain about
  // the value itself.
  struct Off {
    const char* value;  // nullptr = unset
    bool understood;
  };
  for (const Off off : {Off{nullptr, true}, Off{"0", true}, Off{"off", true},
                        Off{"", false}, Off{"garbage", false},
                        // Strict: whitespace on either side, trailing
                        // characters and an out-of-range integer.
                        Off{" 1", false}, Off{"1 ", false}, Off{" on", false},
                        Off{"on\t", false}, Off{"1x", false},
                        Off{"99999999999999999999999", false}}) {
    if (off.value)
      setenv("BEERS_ALLOW_MIP_LP", off.value, 1);
    else
      unsetenv("BEERS_ALLOW_MIP_LP");
    const std::string label = std::string("BEERS_ALLOW_MIP_LP=") +
                              (off.value ? "'" + std::string(off.value) + "'"
                                         : std::string("<unset>"));
    check(!Problem::mip_lp_allowed(), label + ": not allowed");
    const std::string msg = construct(path, RelaxationMode::MIP_LP);
    check(msg == Problem::relaxation_refusal(RelaxationMode::MIP_LP),
          label + ": the constructor throws the refusal");
    check(contains(msg, internal) &&
              contains(msg, "set BEERS_ALLOW_MIP_LP=1 to run it"),
          label + ": MIP_LP refused, got '" + msg + "'");
    check(contains(msg, "is not understood") != off.understood,
          label + ": the value is " +
              (off.understood ? "understood" : "reported as not understood") +
              ", got '" + msg + "'");
    check(msg.empty() || msg.back() != '\n', label + ": no trailing newline");
    check(construct(path, RelaxationMode::LP_LP).empty(),
          label + ": LP_LP constructs");
    checkNonKkt(path, label);
  }
  // The echoed value: control characters replaced, a long value cut.
  {
    const std::string value = "a\nb\x7f" + std::string(100000, 'x');
    setenv("BEERS_ALLOW_MIP_LP", value.c_str(), 1);
    const std::string msg = construct(path, RelaxationMode::MIP_LP);
    const std::string shown = "a?b?" + std::string(28, 'x') + "...";
    check(contains(msg, "BEERS_ALLOW_MIP_LP='" + shown + "' is not understood"),
          "long value with control characters: got '" + msg.substr(0, 200) +
              "'");
    check(msg.find('\n') == std::string::npos && msg.size() < 300,
          "long value: one short line, got " + std::to_string(msg.size()) +
              " characters");
  }
  for (const char* on : {"1", "on", "TRUE", "-1", "+2"}) {
    setenv("BEERS_ALLOW_MIP_LP", on, 1);
    const std::string label = std::string("BEERS_ALLOW_MIP_LP=") + on;
    check(Problem::mip_lp_allowed(), label + ": allowed");
    check(construct(path, RelaxationMode::MIP_LP).empty(),
          label + ": MIP_LP constructs");
    checkNonKkt(path, label);
  }
  if (failures) return 1;
  std::cout << "relaxation gate: MIP_LP refused unset, =0, =off; refused as "
               "not understood for '', garbage, surrounding whitespace, "
               "trailing characters and an out-of-range integer; a long value "
               "with control characters echoed cut and cleaned; constructs "
               "with =1, =on, =TRUE, =-1, =+2; NONE and an out-of-range mode "
               "always refused; LP_LP always\n";
  return 0;
}
