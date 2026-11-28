// -----------------------------------------------------------------------------
/// @file
/// @brief  Standalone LP-LP bilevel solver using HiGHS's native complementarity
///         branch-and-bound (no big-M).
///
///         Internalized into the fork from the wrapper repo. The reformulation
///         targets the fork-internal Highs directly (no model-interface template,
///         no wrapper facade) via the hgs_* helpers in beers/data/highs_model_ops.h.
///         See docs/internal/bilevel_internalization_plan.md.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <fstream>
#include <iostream>
#include <iomanip>
#include <getopt.h>
#include <sstream>
#include <cstdlib>
#include <cmath>
#include <stdlib.h>
#include <string>
#include <utility>
#include <vector>

#include <beers/core/feature_controls.h>
#include <beers/core/kkt_reformulation.h>
#include <beers/core/solver.h>
#include <beers/core/status_codes.hpp>
#include <beers/data/env_flag.hpp>
#include <beers/data/log_layout.hpp>
#include <beers/data/file_handling.hpp>
#include <beers/data/default_exception.hpp>

#include "beers/lp_iface/LpRequestDump.h"
#include "presets.h"

// Process exit status.  Every non-throwing path used to return 0, so a
// benchmark harness could not tell a proven optimum from a wall-clock
// timeout, an infeasible model or a numerical failure -- the run either
// produced a log line it could parse or it did not, and a crashed run and a
// solved one looked alike.  These codes make the outcome machine-readable
// without parsing the report.
//
// STABILITY CONTRACT: 0 stays "proven optimal" and 1 stays "the run did not
// produce a result" (usage error, unreadable instance, exception), which is
// what the shell reports for an aborted process anyway.  Scripts that only
// test `$? == 0` therefore keep working, except that a TIME LIMIT run -- which
// used to report success -- now reports 3.  That is the point of the change.
//
// 0-4 and 7-11 are live.  5 and 6 exist only to keep the switch below exhaustive:
// run_native_bnb never assigns SUBOPTIMAL, and INPROGRESS is the constructor
// value, always overwritten before solve() returns.  Seeing either in a
// harness means that changed.
enum BeersExitCode : int {
  kExitOptimal    = 0,  // proven optimal
  kExitError      = 1,  // usage / unreadable instance / exception
  kExitInfeasible = 2,  // proven infeasible (a valid result, not a failure)
  kExitTimeLimit  = 3,  // time limit reached; incumbent may or may not exist
  kExitNumeric    = 4,  // numerical trouble / any other MIP exit code
  kExitSuboptimal = 5,  // (not currently produced) unproven incumbent
  kExitInProgress = 6,  // (not currently produced) solve() set no status
  kExitMemoryLimit = 7, // stopped by the memory limit; incumbent may or may not exist
  kExitSolutionLimit = 8, // stopped by a node, leaf, improving-solution or
                          // iteration limit; incumbent may or may not exist
  kExitObjectiveTarget = 9, // stopped on objective_target: incumbent at least
                            // as good as the target, bound valid
  kExitUnboundedRelaxation = 10, // the relaxation is unbounded; the bilevel
                                 // problem is not decided, bound -inf
  kExitUnbounded = 11 // the problem is proven unbounded (a model that solves
                      // as a plain LP); bound -inf, no incumbent
};

// getopt_long values for the long-only options (no short letter): any
// value outside the char range works; these just have to be distinct from
// every character in short_opts_ext.
enum BeersLongOpt : int {
  kOptSeed         = 1002,  // --seed <n>
  kOptHighsOption  = 1003,  // --highs-option name=value (repeatable)
  kOptSerialTree   = 1004,  // --serial-tree (force serial tree at j >= 2)
  kOptPreset       = 1005,  // --preset <name> (beers/app/presets.cpp)
  kOptNoBuiltinRootHeur = 1006, // --no-builtin-root-heur
  kOptCheckFollowerUnboundedness = 1007,
  kOptFollowerUnboundednessTimeLimit = 1008,
  kOptNoCheckFollowerUnboundedness = 1009,
  kOptMemoryLimit  = 1011,  // --memory-limit <GB>
  kOptOptionsFile  = 1012,  // --options-file <path>
  kOptVersion      = 1013,  // --version
  kOptSimplex      = 1014,  // --simplex <beers-lp|highs>
  kOptParallelTree = 1015   // --parallel-tree (parallel tree on every model)
};

static int
exit_code_of(beers::core::StatusCode status)
{
  using SC = beers::core::StatusCode;
  switch (status)
    {
    case SC::OPTIMAL:     return kExitOptimal;
    case SC::INFEASIBLE:  return kExitInfeasible;
    case SC::TIME_LIMIT:  return kExitTimeLimit;
    case SC::MEMORY_LIMIT: return kExitMemoryLimit;
    case SC::SOLUTION_LIMIT: return kExitSolutionLimit;
    case SC::OBJECTIVE_TARGET: return kExitObjectiveTarget;
    case SC::UNBOUNDED_RELAXATION: return kExitUnboundedRelaxation;
    case SC::UNBOUNDED:   return kExitUnbounded;
    case SC::NUMERIC:     return kExitNumeric;
    case SC::SUBOPTIMAL:  return kExitSuboptimal;
    case SC::INPROGRESS:  return kExitInProgress;
    }
  return kExitNumeric;
}

int
main(int argc, char** argv)
{
  // HiPO wants serial BLAS and says so (openblas_set_num_threads(1) in
  // IpxWrapper), but an OpenMP build of OpenBLAS -- the Debian/Ubuntu
  // default -- re-reads omp_get_max_threads() of the CALLING thread on each
  // call, and HiPO calls BLAS from HiGHS executor workers, whose OpenMP
  // default is one thread per core.  A -j 4 root LP race then ran 22
  // threads at 950% CPU, and the HiPO lane itself starved (0 IPM iterations
  // in 8.6 s on ex9_50_50; 13 with this).  libgomp reads OMP_NUM_THREADS
  // once, when libhighs_extras is first loaded, so set the default here,
  // while the process is still single-threaded; a value the caller exported
  // wins.  Nothing else in the solver uses OpenMP.
  setenv("OMP_NUM_THREADS", "1", 0);

  // An environment variable the solver no longer reads stops the run before
  // anything else: a script that still exports one would otherwise measure
  // the defaults (feature_controls.h).
  {
    const std::string retired =
        beers::core::retired_environment_error();
    if (!retired.empty())
      {
        std::cerr << retired;
        return kExitError;
      }
  }
  // A malformed LP request dump selection (BEERS_LP_DUMP) is a usage error.
  {
    const std::string dump_error = lpRequestDumpConfigError();
    if (!dump_error.empty())
      {
        std::cerr << "Error: " << dump_error << "\n";
        return kExitError;
      }
  }

  using Real            = double;
  using Problem         = beers::core::KktReformulation;
  using Solver          = beers::core::Solver;
  using FileHandling   = beers::util::FileHandling;
  using RelaxationMode  = beers::core::RelaxationMode;

  const option long_opts[] = {
    { "instance",             required_argument, nullptr, 'i' },
    { "time-limit",           required_argument, nullptr, 't' },
    { "relaxation",           required_argument, nullptr, 'r' },
    { "branching-rule",       required_argument, nullptr, 'b' },
    { "threads",              required_argument, nullptr, 'j' },
    { "verbose",              no_argument,       nullptr, 'V' },
    { "cut-mode",             required_argument, nullptr, 'C' },
    { "padm",                 required_argument, nullptr, 'P' },
    { "padm-penalty",         required_argument, nullptr, 'Q' },
    { "presolve",             required_argument, nullptr, 'p' },
    // long-only options (no short letter): values above the char range
    { "serial-tree",          no_argument,       nullptr, kOptSerialTree },
    { "parallel-tree",        no_argument,       nullptr, kOptParallelTree },
    { "seed",                 required_argument, nullptr, kOptSeed },
    { "option",               required_argument, nullptr, 'o' },
    { "highs-option",         required_argument, nullptr, kOptHighsOption },
    { "simplex",              required_argument, nullptr, kOptSimplex },
    { "options-file",         required_argument, nullptr, kOptOptionsFile },
    { "preset",               required_argument, nullptr, kOptPreset },
    { "no-builtin-root-heur", no_argument,       nullptr, kOptNoBuiltinRootHeur },
    { "check-follower-unboundedness", no_argument, nullptr, kOptCheckFollowerUnboundedness },
    { "no-check-follower-unboundedness", no_argument, nullptr, kOptNoCheckFollowerUnboundedness },
    { "follower-unboundedness-time-limit", required_argument, nullptr, kOptFollowerUnboundednessTimeLimit },
    { "memory-limit",         required_argument, nullptr, kOptMemoryLimit },
    { "help",                 no_argument,       nullptr, 'h' },
    { "version",              no_argument,       nullptr, kOptVersion },
    // Accept and ignore -s (solver backend) for compatibility with test script
    { nullptr, no_argument, nullptr, 0 }
  };
  // add -s to short opts for test-script compatibility
  const char* const short_opts_ext = "i:t:r:b:j:VC:P:Q:p:o:h";

  std::string instance_path = "";
  int         time_limit    = 3600;
  double      follower_unboundedness_time_limit = 1.0;
  double      memory_limit_gb = 0.0;  // 0 = no deterministic cap (live check only)
  // The root-aggregated SD block is unconditional (only bilevel_sd_exact_row
  // pre-empts it), so there is no option for it.  -R and -X are GONE: they
  // are absent from short_opts_ext above, so both are REJECTED with
  // "invalid option".  Do not reinstate -R, or the claim that it is still
  // accepted -- a stale comment saying so once sent a reader to put `-R`
  // into a test command that then failed on argument parsing.  Lowercase
  // `-r` (relaxation mode, e.g. `-r lp-lp`) is unrelated and very much
  // alive.  (history: docs/solver_options.md)
  int         branching_rule = 0;  // 0=max-product, 1=pseudocost
  int         threads = 1;         // >1 enables parallel heuristics + probing
  int         random_seed = 0;     // HiGHS random_seed for the KKT model (0 = default)
  // --preset <name>: a list of option settings from beers/app/presets.cpp.  An
  // explicit setting of the same option (-o, -C, --simplex, ...)
  // beats the preset's.
  std::string preset_name;
  // -o / --option / --highs-option name=value and --options-file, in command
  // line order; applied to the KKT model last, after the preset's settings.
  std::vector<std::pair<std::string, std::string>> highs_options;
  bool        verbose = false;
  // Complementarity bound tightening happens entirely inside HiGHS presolve
  // (HPresolve::complementarityBoundTighten); there is no external pass.
  // PADM root heuristic's stopping mode: 1=first feasible, 2=partial
  // minimum, 3=objective-cut improvement rounds (default); -P off is the
  // two options bilevel_padm_root=off and bilevel_padm_node=off, a mode is
  // both on.  (mode
  // sweeps: docs/heuristics.md)
  int         padm_mode = 3;
  double      padm_penalty = 0.0;  // 0 = scale-aware default
  int         padm_node_freq = 50;     // node-level PADM every K-th open node
  RelaxationMode relaxation = RelaxationMode::LP_LP;
  std::string relaxation_arg;     // the last -r value
  bool        relaxation_given = false;  // -r appeared (`-r ""` is an error)
  // HiGHS presolve for the main KKT model; "off" restores the
  // original-column-space debugging route (BEERS_COMPL_CUT_CHECK_SOL,
  // presolve A/B), which used to need a separate environment switch.
  std::string presolve = "choose";

  auto parse_padm_mode = [](const std::string& m, int fallback) {
    if (m == "first")      return 1;
    if (m == "stationary") return 2;
    if (m == "improve")    return 3;
    return fallback;
  };

  std::string usage_string = "\nUsage: " + std::string(argv[0])
    + " -i <instance> [options]\n"
      "\n  -i, --instance <path>     instance to solve (required)\n"
      "  -t, --time-limit <secs>   wall-clock limit\n"
      "      --memory-limit <GB>   deterministic cap on the open-node storage\n"
      "                            estimate (default: none). Independent of this,\n"
      "                            the solve stops when the memory still available\n"
      "                            to the process runs low (--highs-option\n"
      "                            mip_min_free_memory=<MB>; 0 turns it off)\n"
      "  -b, --branching-rule <r>  max-product (default) | pseudocost\n"
      "  -j, --threads <n>         thread count (default 1). At -j >= 2 the\n"
      "                            run is not deterministic; tick budgets remain the default.\n"
      "                            Root probe and tree are parallel BY DEFAULT.\n"
      "      --serial-tree         force the tree SERIAL even at -j >= 2\n"
      "                            (-o bilevel_parallel_tree=off)\n"
      "      --parallel-tree       the parallel tree at -j >= 2, the default\n"
      "                            (-o bilevel_parallel_tree=on)\n"
      "      --seed <n>            HiGHS random_seed for the KKT model (default 0)\n"
      "      --simplex <s>         beers-lp (default) | highs: the simplex solver;\n"
      "                            beers-lp is the Beers LP engine beside the\n"
      "                            HiGHS LP solver, highs leaves every LP to the\n"
      "                            built-in HiGHS simplex\n"
      "                            (-o bilevel_simplex_solver=beers-lp | highs)\n"
      "  -o, --option k=v          solver option for the KKT model: a feature\n"
      "                            control (bilevel_*, solver_options.md) or any\n"
      "                            HiGHS option; repeatable, the last setting of\n"
      "                            a name wins. --highs-option is the same flag\n"
      "      --options-file <path> option settings, one 'name = value' per line\n"
      "                            ('#' starts a comment line, after any\n"
      "                            indentation), read in place\n"
      "  -C, --cut-mode <mode>     none | root (default) | node | both\n"
      "      --preset <name>       named configuration (beers/app/presets.cpp); an\n"
      "                            explicit setting of an option overrides it\n"
      "  -P, --padm <mode>         off | first | stationary | improve (default).\n"
      "                            off = no PADM: root and node PADM off\n"
      "                            (-o bilevel_padm_root=off and\n"
      "                            bilevel_padm_node=off); a mode sets the\n"
      "                            root stopping mode and both on\n"
      "  -Q, --padm-penalty <x>    0 = scale-aware default\n"
      "      --no-builtin-root-heur  switch the built-in bilevel ROOT\n"
      "                            heuristics off (node PADM, HiGHS and user\n"
      "                            heuristics still run)\n"
      "  -p, --presolve <mode>     on | off | choose (default). off = the\n"
      "                            original-column-space debug route\n"
      "      --check-follower-unboundedness\n"
      "                            follower presolve recession LP (default on;\n"
      "                            -o bilevel_follower_unboundedness_check=on)\n"
      "      --no-check-follower-unboundedness\n"
      "                            disable it (...=off)\n"
      "      --follower-unboundedness-time-limit <secs>\n"
      "                            whole-check cap (default 1; 0 = no budget)\n"
      "  -V, --verbose             verbose output\n"
      "  -h, --help                this message\n"
      "      --version             print the version and exit\n"
      "\n  The root-aggregated SD block is ON unconditionally.\n"
      "\nExit status: 0 optimal, 1 error (usage/instance/exception),\n"
      "  2 infeasible, 3 time limit, 4 numerical trouble or another solve\n"
      "  error, 7 memory limit, 8 node, solution or iteration limit,\n"
      "  9 objective target reached, 10 unbounded relaxation (the bilevel\n"
      "  problem is not decided), 11 unbounded (a model that solves as a\n"
      "  plain LP, proven unbounded).\n";

  // strict numeric parse: atoi/atof silently return 0 on garbage, which
  // turns "-t abc" into an instant timeout instead of a diagnostic
  auto parse_int = [&usage_string](const char* s, const char* what) {
    char* end = nullptr;
    const long v = std::strtol(s, &end, 10);
    if (end == s || *end != '\0')
      {
        std::cerr << "Invalid " << what << ": '" << s << "'\n"
                  << usage_string << std::endl;
        std::exit(1);
      }
    return (int)v;
  };
  auto parse_double = [&usage_string](const char* s, const char* what) {
    char* end = nullptr;
    const double v = std::strtod(s, &end);
    if (end == s || *end != '\0')
      {
        std::cerr << "Invalid " << what << ": '" << s << "'\n"
                  << usage_string << std::endl;
        std::exit(1);
      }
    return v;
  };

  // -C is the shorthand for the two cut options (default root on, node
  // off: -C root since 2026-09-09, certified on the curated 434,
  // boundstall2-rootcap30-300 vs heurhook-300: 352>351 solved and faster on
  // every aggregate).
  auto set_cut_mode = [&](const std::string& m) {
    const char* root = nullptr;
    const char* node = nullptr;
    if (m == "none")       { root = "off"; node = "off"; }
    else if (m == "root")  { root = "on";  node = "off"; }
    else if (m == "node")  { root = "off"; node = "on"; }
    else if (m == "both")  { root = "on";  node = "on"; }
    if (!root)
      {
        std::cerr << "Warning: unknown -C value '" << m
                  << "', keeping defaults\n";
        return;
      }
    highs_options.emplace_back("bilevel_compl_root_cuts", root);
    highs_options.emplace_back("bilevel_compl_node_cuts", node);
  };

  // Anchors the phase clock (log_layout.hpp): every block's close line
  // reports elapsed since here.
  beers::util::log_clock_start();

  while (true)
    {
      const auto opt = getopt_long(argc, argv, short_opts_ext, long_opts, nullptr);
      if (opt == -1) break;

      switch (opt)
        {
        case 'i': instance_path = optarg;  break;
        case 't': time_limit    = parse_int(optarg, "time limit (-t)"); break;
        case kOptCheckFollowerUnboundedness:
          highs_options.emplace_back("bilevel_follower_unboundedness_check", "on");
          break;
        case kOptNoCheckFollowerUnboundedness:
          highs_options.emplace_back("bilevel_follower_unboundedness_check", "off");
          break;
        case kOptFollowerUnboundednessTimeLimit:
          follower_unboundedness_time_limit = parse_double(
              optarg, "follower-unboundedness time limit");
          if (!std::isfinite(follower_unboundedness_time_limit) ||
              follower_unboundedness_time_limit < 0)
            {
              std::cerr << "Follower-unboundedness time limit must be finite and nonnegative\n";
              return kExitError;
            }
          break;
        case 'j': threads       = std::max(1, parse_int(optarg, "thread count (-j)")); break;
        case kOptSerialTree:
          highs_options.emplace_back("bilevel_parallel_tree", "off");
          break;
        case kOptParallelTree:
          highs_options.emplace_back("bilevel_parallel_tree", "on");
          break;
        case kOptMemoryLimit:
          memory_limit_gb = parse_double(optarg, "memory limit in GB (--memory-limit)");
          if (memory_limit_gb < 0.0) { std::cerr << "--memory-limit must be >= 0\n" << usage_string << std::endl; return kExitError; }
          break;
        case kOptSeed: random_seed = parse_int(optarg, "random seed (--seed)"); break;
        case kOptSimplex:
          {
            // Shorthand for the option bilevel_simplex_solver, appended to
            // the option list in place.
            const beers::core::FeatureControl* control =
                beers::core::find_feature_control("bilevel_simplex_solver");
            if (!beers::core::feature_control_value_allowed(*control, optarg))
              {
                std::cerr << "Invalid --simplex '" << optarg
                          << "': expected beers-lp or highs\n" << usage_string
                          << std::endl;
                return kExitError;
              }
            highs_options.emplace_back("bilevel_simplex_solver", optarg);
          }
          break;
        case 'o':
        case kOptHighsOption:
          {
            const std::string kv(optarg);
            const auto eq = kv.find('=');
            if (eq == std::string::npos || eq == 0 || eq + 1 == kv.size())
              {
                std::cerr << "Invalid -o / --option '" << kv
                          << "': expected name=value\n" << usage_string
                          << std::endl;
                return kExitError;
              }
            highs_options.emplace_back(kv.substr(0, eq), kv.substr(eq + 1));
          }
          break;
        case kOptOptionsFile:
          {
            // HiGHS options-file format (io/LoadOptions.cpp): one
            // `name = value` per line; blank lines and comment lines (the
            // first character other than a space or tab is '#') are
            // skipped.  The settings take the file's place in the command
            // line order.
            std::ifstream in(optarg);
            if (!in)
              {
                std::cerr << "Cannot read the options file '" << optarg
                          << "'\n";
                return kExitError;
              }
            const std::string blank = "\t\n\v\f\r\"\' ";
            auto trim = [&blank](const std::string& t) {
              const auto b = t.find_first_not_of(blank);
              if (b == std::string::npos) return std::string();
              return t.substr(b, t.find_last_not_of(blank) - b + 1);
            };
            std::string line;
            int line_no = 0;
            while (std::getline(in, line))
              {
                ++line_no;
                const auto first = line.find_first_not_of(" \t\r");
                if (first == std::string::npos || line[first] == '#')
                  continue;
                const auto eq = line.find('=');
                const std::string name =
                    eq == std::string::npos ? "" : trim(line.substr(0, eq));
                const std::string value =
                    eq == std::string::npos ? "" : trim(line.substr(eq + 1));
                if (name.empty() || value.empty())
                  {
                    std::cerr << "Invalid line " << line_no
                              << " of the options file '" << optarg
                              << "': expected name = value\n";
                    return kExitError;
                  }
                highs_options.emplace_back(name, value);
              }
          }
          break;
        case 'b':
          {
            std::string b(optarg);
            if (b == "pseudocost")
              branching_rule = 1;
            else if (b == "probe")
              branching_rule = 2;  // probe-seeded pseudocost
            else if (b == "maxminviolation")
              branching_rule = 3;  // argmax over pairs of min(|s|,|lambda|)
            else
              {
                if (b != "max-product" && b != "default")
                  std::cerr << "Warning: unknown -b value '" << b
                            << "', using max-product\n";
                branching_rule = 0;  // "max-product" or default
              }
          }
          break;
        case 'r':
          // Checked after the loop, so that --help still wins.
          relaxation_arg = optarg;
          relaxation_given = true;
          break;
        case 'V': verbose = true; break;
        case 'C':
          set_cut_mode(optarg);
          break;
        case kOptPreset: preset_name = optarg; break;
        case kOptNoBuiltinRootHeur:
          highs_options.emplace_back("bilevel_root_heuristics", "off");
          break;
        case 'P':
          // -P sets both PADM switches, appended in place like any option
          // setting, so the last -P wins and a later -o still wins over
          // it: off is root and node PADM off, a mode is both on.  An
          // unknown value changes nothing.
          if (std::string(optarg) == "off")
            {
              highs_options.emplace_back("bilevel_padm_root", "off");
              highs_options.emplace_back("bilevel_padm_node", "off");
            }
          else if (parse_padm_mode(optarg, 0) != 0)
            {
              padm_mode = parse_padm_mode(optarg, padm_mode);
              highs_options.emplace_back("bilevel_padm_root", "on");
              highs_options.emplace_back("bilevel_padm_node", "on");
            }
          break;
        case 'Q': padm_penalty = parse_double(optarg, "PADM penalty (-Q)"); break;
        case 'p':
          presolve = optarg;
          if (presolve != "on" && presolve != "off" && presolve != "choose")
            {
              std::cerr << "Invalid presolve mode (-p): '" << presolve
                        << "' (expected on|off|choose)\n"
                        << usage_string << std::endl;
              return kExitError;
            }
          break;
        case 'h':
          std::cout << usage_string << std::endl;
          return 0;  // asking for help is not an error
        case kOptVersion:
          std::cout << Solver::algorithm_info() << std::endl;
          return 0;
        case '?':
        default:
          std::cout << usage_string << std::endl;
          return kExitError;
        }
    }

  // -r is not in the help: lp-lp is the only relaxation users choose.  An
  // explicit `-r lp-lp` (the evaluation harness passes it) stays accepted;
  // mip-lp needs the internal switch (KktReformulation::mip_lp_allowed,
  // BEERS_ALLOW_MIP_LP); any other value used to mean lp-lp silently.
  if (relaxation_arg == "mip-lp")
    {
      const std::string refusal =
          Problem::relaxation_refusal(RelaxationMode::MIP_LP);
      if (!refusal.empty())
        {
          std::cerr << "Error: -r mip-lp: " << refusal << "\n";
          return kExitError;
        }
      relaxation = RelaxationMode::MIP_LP;
    }
  else if (relaxation_given && relaxation_arg != "lp-lp")
    {
      std::cerr << "Invalid relaxation mode (-r): '" << relaxation_arg
                << "' (lp-lp is the only relaxation)\n";
      return kExitError;
    }

  // The log starts with a blank line (after the options, so that --version
  // and --help print theirs alone).
  std::cout << "\n";

  // --preset: its option settings, in front of the command line's.
  std::string preset_banner;
  std::vector<std::pair<std::string, std::string>> preset_options;
  if (!preset_name.empty())
    {
      const beers::app::Preset* preset =
          beers::app::find_preset(preset_name);
      if (!preset)
        {
          std::cerr << "Unknown preset '" << preset_name << "'; known:";
          for (const auto& p : beers::app::presets())
            std::cerr << " " << p.name;
          std::cerr << "\n" << usage_string << std::endl;
          return kExitError;
        }
      preset_banner = preset_name;
      std::vector<std::string> overridden;
      // Preserve the full preset baseline for reporting. Its settings go
      // before the command line's, so the last explicit setting still wins.
      for (const auto& o : preset->options)
        {
          bool set_explicitly = false;
          for (const auto& kv : highs_options)
            set_explicitly = set_explicitly || kv.first == o.name;
          if (set_explicitly)
            overridden.push_back(o.name);
          preset_options.emplace_back(o.name, o.value);
        }
      if (!overridden.empty())
        {
          preset_banner += " (overridden:";
          for (const auto& n : overridden) preset_banner += " " + n;
          preset_banner += ")";
        }
    }

  // Test hook (ctest beers_padm_work_*): node PADM every K-th evaluated
  // open node instead of every 50th.  Node PADM itself is the option
  // bilevel_padm_node.
  if (const char* k = std::getenv("BEERS_TEST_PADM_NODE_FREQ"))
    {
      padm_node_freq =
        beers::util::beers_env_int("BEERS_TEST_PADM_NODE_FREQ", 0);
      if (padm_node_freq < 1)
        {
          std::cerr << "BEERS_TEST_PADM_NODE_FREQ='" << k
                    << "' is not a positive integer\n";
          return kExitError;
        }
    }

  // Expose -V to the deeper layers (HiGHS MIP core) that have no access to the
  // Options object -- currently the "Src:" legend gate. Unset otherwise so a
  // stale environment value cannot leak in.
  if (verbose)
    setenv("BEERS_VERBOSE", "1", 1);
  else
    unsetenv("BEERS_VERBOSE");
  // The parallel tree (option bilevel_parallel_tree, on by default) runs
  // at -j >= 2; --serial-tree switches it off.  It parallelises the TREE.
  // The parallel root probe and the
  // root LP race are on at -j >= 2.  The root heuristic chain is the same
  // at every thread count.

  if (instance_path.empty())
    {
      std::cout << "No instance specified.\n" << usage_string << std::endl;
      return kExitError;
    }

  try
    {
      typename Solver::Options options;
      options
        .time_limit(Real(time_limit))
        .follower_unboundedness_time_limit(follower_unboundedness_time_limit)
        .memory_limit_gb(Real(memory_limit_gb))
        .branching_rule(branching_rule)
        .verbose(verbose)
        .padm_mode(padm_mode)
        .padm_penalty(padm_penalty)
        .padm_node_freq(padm_node_freq)
        .presolve(presolve)
        .threads(threads)
        .random_seed(random_seed)
        .preset(preset_banner);
      for (const auto& kv : preset_options)
        options.add_preset_option(kv.first, kv.second);
      for (const auto& kv : highs_options)
        options.add_highs_option(kv.first, kv.second);

      const std::string usage = Solver::usage_error(options);
      if (!usage.empty())
        {
          std::cerr << usage;
          return kExitError;
        }
      // Banner BEFORE the instance load (see print_config_banner).
      Solver::print_config_banner(options, relaxation);
      std::cout << std::flush;

      std::string mps = FileHandling::get_mps_filename(instance_path);
      std::string aux = FileHandling::get_aux_filename(instance_path);
      // Title and source BEFORE the parse: on a large .mps.gz this is the
      // only output for as long as the parse takes, and a reader needs to
      // see WHICH phase is running, not learn afterwards that it ran.
      std::cout << beers::util::log_title("Instance")
                << beers::util::log_row("File", mps) << std::flush;
      beers::util::log_phase_begin();
      Problem problem(mps, aux, relaxation);

      // Read time + per-level dimensions as one block, right after the load,
      // so the phase change is visible in the log before the KKT build
      // starts.  LP-LP relaxes both levels' integrality, MIP-LP keeps the
      // upper level integer -- the counts are reported as the solved
      // reformulation sees them.  The structural DIAGNOSTICS (coupling,
      // interdiction detector) stay inside solve() under -V, since they need
      // the built model.
      problem.instance_data().report_dimensions(
          /*ul_relaxed=*/relaxation == RelaxationMode::LP_LP,
          /*ll_relaxed=*/true);
      std::cout << beers::util::log_phase_close() << "\n"
                << std::flush;

      Solver solver(problem);
      solver.solve(options);
      // Correctness verification happens inside the native MIP solver
      // (HighsMipSolver::cleanupSolve, "compl. viol." lines); the wrapper's
      // former, weaker duplicate check was removed.
      // (history: docs/internal/misc.md)
      return exit_code_of(solver.status());
    }
  catch (const beers::util::DefaultException& e)
    {
      std::cerr << "\nEXCEPTION IN " << e.where() << ": " << e.message()
                << "\n\n";
      return kExitError;
    }
  catch (const std::exception& e)
    {
      std::cerr << "\nEXCEPTION: " << e.what() << "\n\n";
      return kExitError;
    }
  catch (...)
    {
      std::cerr << "\nUNDEFINED_EXCEPTION\n";
      return kExitError;
    }
}
