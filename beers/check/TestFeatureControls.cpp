// The feature controls as HiGHS options (beers/util/feature_controls.h):
//
//   options  every control is an option record bound to its own object's
//            field: setOptionValue reaches the field, a copy (the form the
//            sub-MIP solver uses, HighsPrimalHeuristics) carries the value,
//            and a record of the copy writes the copy only; bad values are
//            refused (any value outside the list of a closed string
//            control too); every dependency names another control, and a
//            `name=value` dependency one of its values.
//   retired  a retired environment variable produces the error that names
//            its replacement option; a removed one says it was removed.
//   highs    a model with complementarity pairs solved directly through
//            Highs::run refuses a retired variable with an error status; a
//            plain LP and a plain MIP solve as before.
//   docs     every control has one row, with its type, default and the
//            names it replaces, in the feature-control table of
//            solver_options.md, and that table names no other option; the
//            list of removed variables after it is the registry's.
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>

#include "Highs.h"
#include "beers/util/feature_controls.h"

namespace core = beers::core;

static void check(bool ok, const std::string& message) {
  if (!ok) throw std::runtime_error(message);
}

// A value of `c` other than its default, as an option string.
static std::string other_value(const core::FeatureControl& c) {
  const std::string d = core::feature_control_default(c);
  if (c.type == core::FeatureControlType::kBool) return d == "on" ? "off" : "on";
  if (c.type == core::FeatureControlType::kString) {
    if (!c.closed) return d + "-other";
    for (const std::string& v : c.known_values())
      if (v != d) return v;
  }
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
      while (reqs >> req) {
        const std::size_t eq = req.find('=');
        const core::FeatureControl* dep =
            core::find_feature_control(req.substr(0, eq));
        check(dep != nullptr && dep != &c,
              name + ": requires '" + req + "', which is no other control");
        if (eq != std::string::npos)
          check(dep->type == core::FeatureControlType::kString &&
                    dep->closed &&
                    core::feature_control_value_allowed(*dep,
                                                        req.substr(eq + 1)),
                name + ": requires '" + req + "', which is no value of " +
                    dep->name);
      }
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
      // Any name is accepted by an open control; an unregistered one falls
      // back to the built-in at the solve.  A closed one refuses a value
      // outside its list.
      std::string read;
      check(highs.getOptionValue(name, read) == HighsStatus::kOk &&
                read == value,
            name + ": getOptionValue disagrees");
      if (c.closed)
        check(highs.setOptionValue(name, "maybe") != HighsStatus::kOk,
              name + ": accepted the value 'maybe'");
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
  // Variables whose value was more than on/off say where the rest went.
  for (const auto& hint : {std::pair<const char*, const char*>{
                               "HBS_PADM", "flag -P first"},
                           {"HBS_PADM_NODE", "Options::padm_node_freq"}}) {
    setenv(hint.first, "2", 1);
    const std::string msg = core::retired_environment_error();
    unsetenv(hint.first);
    check(msg.find(hint.second) != std::string::npos,
          std::string(hint.first) + ": the error does not mention " +
              hint.second + ": " + msg);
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

  // The node query frequency under either environment name stops the run
  // as a name that is not a setting, without pointing to another name.
  for (const char* name : {"BEERS_USERSOL_NODE_FREQ", "HIGHS_USERSOL_NODE_FREQ"}) {
    setenv(name, "50", 1);
    const std::string m = core::retired_environment_error();
    unsetenv(name);
    check(m.find(std::string(name) + " is not a setting") != std::string::npos &&
              m.find("would be") == std::string::npos,
          std::string(name) + ": not reported as a name that is not a setting: " +
              m);
  }
  check(core::renamed_environment_name("HIGHS_USERSOL_NODE_FREQ").empty(),
        "HIGHS_USERSOL_NODE_FREQ is given a new spelling");

  // Any other name under an old prefix gives its BEERS_ spelling.
  const char* const kRenamed[][2] = {
      {"HBS_DETERMINISTIC", "BEERS_DETERMINISTIC"},
      {"HBS_PIN_TIMERS", "BEERS_LP_TIMERS"},
      {"HIGHS_COMPL_CUT_CHECK_SOL", "BEERS_COMPL_CUT_CHECK_SOL"},
      {"PADM_DUAL_RESOLVE", "BEERS_PADM_DUAL_RESOLVE"},
      {"PADM_SOLVER_LOG", "BEERS_PADM_SOLVER_LOG"}};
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
  for (const char* ok : {"BEERS_DETERMINISTIC", "HIGHS_DEBUGSOL", "PADM_X",
                         "BEERS_PADM_SOLVER_LOG", "BEERS_LP_TIMERS"}) {
    setenv(ok, "0", 1);
    const std::string m = core::retired_environment_error();
    unsetenv(ok);
    check(m.empty(), std::string(ok) + " is refused: " + m);
  }
  std::cout << "retired: OK\n";
}

// min -x - y over the box [0, 1]^2 with x + y <= 1.5: a pair (x, y) gives
// -1, integrality on x gives -1.5, neither gives -1.5.
enum class SmallModel { kLp, kMip, kPair };
static HighsStatus solve_small(SmallModel kind, double& objective) {
  Highs highs;
  highs.setOptionValue("output_flag", false);
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {-1, -1};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {1, 1};
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {1.5};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1, 1};
  if (kind == SmallModel::kMip)
    lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous};
  check(highs.passModel(lp) == HighsStatus::kOk, "passModel failed");
  if (kind == SmallModel::kPair)
    check(highs.addComplementarityPair(0, 1) == HighsStatus::kOk,
          "addComplementarityPair failed");
  const HighsStatus status = highs.run();
  objective = highs.getInfo().objective_function_value;
  return status;
}

static void test_highs() {
  check(core::retired_environment_error().empty(),
        "a retired variable is set in the test environment");
  double objective = 0;
  check(solve_small(SmallModel::kPair, objective) == HighsStatus::kOk &&
            objective == -1,
        "the pair model does not solve to -1 without a retired variable");
  for (const char* env : {"HIGHS_COMPL_PROP", "HBS_PLUNGE"}) {
    setenv(env, "0", 1);
    const HighsStatus pair = solve_small(SmallModel::kPair, objective);
    const HighsStatus lp = solve_small(SmallModel::kLp, objective);
    const double lp_objective = objective;
    const HighsStatus mip = solve_small(SmallModel::kMip, objective);
    unsetenv(env);
    check(pair == HighsStatus::kError,
          std::string(env) + ": the pair model was solved");
    check(lp == HighsStatus::kOk && lp_objective == -1.5,
          std::string(env) + ": the plain LP did not solve");
    check(mip == HighsStatus::kOk && objective == -1.5,
          std::string(env) + ": the plain MIP did not solve");
  }
  check(solve_small(SmallModel::kPair, objective) == HighsStatus::kOk,
        "the pair model fails after the variable was unset");
  std::cout << "highs: OK\n";
}

// The `backticked` words of `text` that match `word`.
static std::set<std::string> backticked(const std::string& text,
                                        const std::regex& word) {
  std::set<std::string> out;
  const std::regex tick("`([^`]*)`");
  for (auto it = std::sregex_iterator(text.begin(), text.end(), tick);
       it != std::sregex_iterator(); ++it) {
    const std::string w = (*it)[1];
    if (std::regex_match(w, word)) out.insert(w);
  }
  return out;
}

static std::string joined(const std::set<std::string>& names) {
  std::string out;
  for (const std::string& n : names) out += (out.empty() ? "" : " ") + n;
  return out.empty() ? "(none)" : out;
}

// The rows of the "## Feature controls" table:
//   | `name` | type | default | literature | replaces | ...
// and the "**Removed, no replacement.** These N variables" paragraph.
static void test_docs(const std::string& path) {
  std::ifstream in(path);
  check(bool(in), "cannot read " + path);
  std::string line;
  bool in_section = false;
  std::set<std::string> seen;
  const std::regex row(
      R"(^\|\s*`([a-z0-9_]+)`\s*\|\s*([^|]*?)\s*\|\s*([^|]*?)\s*\|)"
      R"(\s*[^|]*?\s*\|\s*([^|]*?)\s*\|)");
  const std::regex any_name("[-A-Za-z0-9_]+");
  const std::regex env_name("[A-Z][A-Z0-9_]*");
  std::string removed_text;
  bool in_removed = false;
  while (std::getline(in, line)) {
    if (line.rfind("## ", 0) == 0) in_section = line == "## Feature controls";
    if (in_section && line.rfind("**Removed, no replacement.**", 0) == 0)
      in_removed = true;
    if (in_removed) {
      if (line.empty()) {
        in_removed = false;
      } else {
        removed_text += line + "\n";
        continue;
      }
    }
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
    std::set<std::string> registry;
    {
      std::istringstream names(c->replaces);
      std::string n;
      while (names >> n) registry.insert(n);
    }
    const std::set<std::string> documented = backticked(m[4], any_name);
    check(documented == registry,
          path + ": " + name + " replaces '" + joined(documented) +
              "', the registry says '" + joined(registry) + "'");
  }
  {
    const std::set<std::string> documented =
        backticked(removed_text, env_name);
    const std::set<std::string> registry(
        core::removed_environment_names().begin(),
        core::removed_environment_names().end());
    check(!removed_text.empty(), path + ": no list of removed variables");
    check(documented == registry,
          path + ": the removed variables are '" + joined(documented) +
              "', the registry has '" + joined(registry) + "'");
    const std::string count =
        "These " + std::to_string(registry.size()) + " variables";
    check(removed_text.find(count) != std::string::npos,
          path + ": the removed list does not say '" + count + "'");
    check(registry.size() == core::removed_environment_names().size(),
          "the registry lists a removed variable twice");
  }
  for (const core::FeatureControl& c : core::feature_controls())
    check(seen.count(c.name) == 1,
          path + ": no row for the option " + std::string(c.name));
  std::cout << "docs: " << seen.size()
            << " rows and the removed list OK\n";
}

int main(int argc, char** argv) {
  try {
    const std::string mode = argc > 1 ? argv[1] : "";
    if (mode == "options")
      test_options();
    else if (mode == "retired")
      test_retired();
    else if (mode == "highs")
      test_highs();
    else if (mode == "docs" && argc > 2)
      test_docs(argv[2]);
    else {
      std::cerr << "usage: " << argv[0]
                << " options | retired | highs | docs <md>\n";
      return 2;
    }
  } catch (const std::exception& e) {
    std::cerr << "FAIL: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
