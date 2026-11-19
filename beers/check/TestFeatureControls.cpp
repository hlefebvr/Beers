// The feature controls as HiGHS options (beers/core/feature_controls.h):
//
//   options  every control is an option record bound to its own object's
//            field: setOptionValue reaches the field, a copy (the form the
//            sub-MIP solver uses, HighsPrimalHeuristics) carries the value,
//            and a record of the copy writes the copy only; bad values are
//            refused; every dependency names another control.
//   retired  a retired environment variable produces the error that names
//            its replacement option; a removed one says it was removed.
//   docs     every control has one row, with its type and default, in the
//            feature-control table of solver_options.md, and that table
//            names no other option.
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>

#include "Highs.h"
#include "beers/core/feature_controls.h"

namespace core = beers::core;

static void check(bool ok, const std::string& message) {
  if (!ok) throw std::runtime_error(message);
}

// A value of `c` other than its default, as an option string.
static std::string other_value(const core::FeatureControl& c) {
  const std::string d = core::feature_control_default(c);
  if (c.type == core::FeatureControlType::kBool) return d == "on" ? "off" : "on";
  if (c.type == core::FeatureControlType::kString) return d + "-other";
  return d == "0" ? "1" : "0";
}

static void test_options() {
  check(!core::feature_controls().empty(), "no feature control registered");
  const HighsOptions defaults;
  for (const core::FeatureControl& c : core::feature_controls()) {
    const std::string name = c.name;
    check(core::find_feature_control(name) == &c, name + ": not found by name");
    check(name.rfind("bilevel_", 0) == 0, name + ": not in the bilevel_ scheme");
    {
      std::istringstream reqs(c.requires);
      std::string req;
      while (reqs >> req)
        check(core::find_feature_control(req) != nullptr && req != name,
              name + ": requires '" + req + "', which is no other control");
    }
    check(core::feature_control_value(defaults, c) ==
              core::feature_control_default(c),
          name + ": a fresh HighsOptions is not at the default");

    Highs highs;
    highs.setOptionValue("output_flag", false);
    const std::string value = other_value(c);
    check(highs.setOptionValue(name, value) == HighsStatus::kOk,
          name + ": setOptionValue refused " + value);
    check(core::feature_control_value(highs.getOptions(), c) == value,
          name + ": setOptionValue did not reach the field");
    check(!core::feature_controls_equal(highs.getOptions(), defaults),
          name + ": feature_controls_equal missed the change");

    // Copy construction is the sub-MIP's form
    // (HighsPrimalHeuristics: HighsOptions submipoptions = *options_mip_).
    HighsOptions copy = highs.getOptions();
    check(core::feature_control_value(copy, c) == value,
          name + ": the copy lost the value");
    // The copy's record writes the copy, not the original.
    check(setLocalOptionValue(copy.log_options, name, copy.log_options,
                              copy.records,
                              core::feature_control_default(c)) ==
              OptionStatus::kOk,
          name + ": the copy's record refused the default");
    check(core::feature_control_value(copy, c) ==
              core::feature_control_default(c),
          name + ": the copy's record did not write the copy");
    check(core::feature_control_value(highs.getOptions(), c) == value,
          name + ": the copy's record wrote the original");

    HighsOptions assigned;
    assigned = highs.getOptions();
    check(core::feature_control_value(assigned, c) == value,
          name + ": copy assignment lost the value");

    // Through the Highs option API, as a library user reads it.
    if (c.type == core::FeatureControlType::kBool) {
      bool read = !(value == "on");
      check(highs.getOptionValue(name, read) == HighsStatus::kOk &&
                read == (value == "on"),
            name + ": getOptionValue disagrees");
      check(highs.setOptionValue(name, "maybe") != HighsStatus::kOk,
            name + ": accepted the value 'maybe'");
    } else if (c.type == core::FeatureControlType::kString) {
      // Any name is accepted here; an unregistered one falls back to the
      // built-in at the solve.
      std::string read;
      check(highs.getOptionValue(name, read) == HighsStatus::kOk &&
                read == value,
            name + ": getOptionValue disagrees");
    } else {
      check(highs.setOptionValue(name, HighsInt(-1)) != HighsStatus::kOk,
            name + ": accepted -1");
      check(highs.setOptionValue(name, c.mask_max + 1) != HighsStatus::kOk,
            name + ": accepted a value above its largest bit");
    }
    check(core::feature_control_value(highs.getOptions(), c) == value,
          name + ": a refused value changed the field");

    // Listed by the options API like every other user option.
    bool listed = false;
    for (HighsInt i = 0; i < highs.getNumOptions(); ++i) {
      std::string option;
      highs.getOptionName(i, &option);
      listed = listed || option == name;
    }
    check(listed, name + ": not listed by getOptionName");
  }
  std::cout << "options: " << core::feature_controls().size()
            << " controls OK\n";
}

static void test_retired() {
  check(core::retired_environment_error().empty(),
        "a retired variable is set in the test environment: " +
            core::retired_environment_error());
  for (const core::FeatureControl& c : core::feature_controls()) {
    std::istringstream names(c.replaces);
    std::string env;
    while (names >> env) {
      if (env[0] == '-') continue;
      setenv(env.c_str(), "0", 1);
      const std::string msg = core::retired_environment_error();
      unsetenv(env.c_str());
      check(msg.find(env) != std::string::npos &&
                msg.find(std::string("option ") + c.name) != std::string::npos,
            env + ": the error does not name the option " + c.name + ": " +
                msg);
    }
  }
  setenv("HBS_PLUNGE", "100", 1);
  const std::string msg = core::retired_environment_error();
  unsetenv("HBS_PLUNGE");
  check(msg.find("HBS_PLUNGE was removed") != std::string::npos,
        "a removed variable is not reported as removed: " + msg);
  check(core::retired_environment_error().empty(), "unset did not clear it");

  // A retired name reports its replacement only, not its new spelling.
  setenv("HBS_LAMBDA_PROBE", "0", 1);
  const std::string retired = core::retired_environment_error();
  unsetenv("HBS_LAMBDA_PROBE");
  check(retired.find("use the solver option bilevel_lambda_probing") !=
                std::string::npos &&
            retired.find("would be") == std::string::npos,
        "a retired name is not reported by its option alone: " + retired);

  // Any other name under an old prefix gives its BEERS_ spelling.
  // rename-to-beers: off
  const char* const kRenamed[][2] = {
      {"HBS_DETERMINISTIC", "BEERS_DETERMINISTIC"},
      {"HIGHS_COMPL_CUT_CHECK_SOL", "BEERS_COMPL_CUT_CHECK_SOL"},
      {"HIGHS_USERSOL_NODE_FREQ", "BEERS_USERSOL_NODE_FREQ"}};
  // rename-to-beers: on
  for (const auto& r : kRenamed) {
    setenv(r[0], "0", 1);
    const std::string m = core::retired_environment_error();
    unsetenv(r[0]);
    check(m.find(std::string(r[0]) + " is no longer read") !=
                  std::string::npos &&
              m.find(std::string(r[0]) + " would be " + r[1]) !=
                  std::string::npos,
          std::string(r[0]) + ": no rename message: " + m);
    check(core::renamed_environment_name(r[0]) == r[1],
          std::string(r[0]) + ": renamed_environment_name gives " +
              core::renamed_environment_name(r[0]));
  }
  // The new spellings, and names of other families, are accepted.
  for (const char* ok : {"BEERS_DETERMINISTIC", "HIGHS_DEBUGSOL", "PADM_X"}) {
    setenv(ok, "0", 1);
    const std::string m = core::retired_environment_error();
    unsetenv(ok);
    check(m.empty(), std::string(ok) + " is refused: " + m);
  }
  std::cout << "retired: OK\n";
}

// The rows of the "## Feature controls" table: | `name` | type | default |
static void test_docs(const std::string& path) {
  std::ifstream in(path);
  check(bool(in), "cannot read " + path);
  std::string line;
  bool in_section = false;
  std::set<std::string> seen;
  const std::regex row(R"(^\|\s*`([a-z0-9_]+)`\s*\|\s*([^|]*?)\s*\|\s*([^|]*?)\s*\|)");
  while (std::getline(in, line)) {
    if (line.rfind("## ", 0) == 0) in_section = line == "## Feature controls";
    std::smatch m;
    if (!in_section || !std::regex_search(line, m, row)) continue;
    const std::string name = m[1];
    const core::FeatureControl* c = core::find_feature_control(name);
    check(c != nullptr, path + ": row for " + name + ", which is no option");
    check(seen.insert(name).second, path + ": two rows for " + name);
    const std::string type =
        c->type == core::FeatureControlType::kBool     ? "bool"
        : c->type == core::FeatureControlType::kString ? "string"
        : "mask 0-" + std::to_string((long long)c->mask_max);
    check(m[2] == type, path + ": " + name + " has type '" + m[2].str() +
                            "', the option is '" + type + "'");
    check(m[3] == core::feature_control_default(*c),
          path + ": " + name + " has default '" + m[3].str() +
              "', the option has '" + core::feature_control_default(*c) + "'");
  }
  for (const core::FeatureControl& c : core::feature_controls())
    check(seen.count(c.name) == 1,
          path + ": no row for the option " + std::string(c.name));
  std::cout << "docs: " << seen.size() << " rows OK\n";
}

int main(int argc, char** argv) {
  try {
    const std::string mode = argc > 1 ? argv[1] : "";
    if (mode == "options")
      test_options();
    else if (mode == "retired")
      test_retired();
    else if (mode == "docs" && argc > 2)
      test_docs(argv[2]);
    else {
      std::cerr << "usage: " << argv[0] << " options | retired | docs <md>\n";
      return 2;
    }
  } catch (const std::exception& e) {
    std::cerr << "FAIL: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
