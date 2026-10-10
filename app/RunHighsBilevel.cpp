// -----------------------------------------------------------------------------
/// @file
/// @brief  Standalone LP-LP bilevel solver using HiGHS's native complementarity
///         branch-and-bound (no big-M).
///
///         Internalized into the fork from the wrapper repo. The reformulation
///         targets the fork-internal Highs directly (no model-interface template,
///         no wrapper facade) via the hgs_* helpers in bilevel/data/highs_model_ops.h.
///         See docs/bilevel_internalization_plan.md.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <iostream>
#include <iomanip>
#include <getopt.h>
#include <sstream>
#include <cstdlib>
#include <stdlib.h>
#include <string>
#include <utility>
#include <vector>
#include <cmath>

#include <bilevel/core/kkt_reformulation.h>
#include <bilevel/core/solver.h>
#include <bilevel/core/packing_price_search.h>
#include <bilevel/core/status_codes.hpp>
#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/log_layout.hpp>
#include <bilevel/data/file_handling.hpp>
#include <bilevel/data/default_exception.hpp>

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
// 0-4 are live.  5 and 6 exist only to keep the switch below exhaustive:
// run_native_bnb never assigns SUBOPTIMAL, and INPROGRESS is the constructor
// value, always overwritten before solve() returns.  Seeing either in a
// harness means that changed.
enum HighsBilevelExitCode : int {
  kExitOptimal    = 0,  // proven optimal
  kExitError      = 1,  // usage / unreadable instance / exception
  kExitInfeasible = 2,  // proven infeasible (a valid result, not a failure)
  kExitTimeLimit  = 3,  // time limit reached; incumbent may or may not exist
  kExitNumeric    = 4,  // numerical trouble / any other MIP exit code
  kExitSuboptimal = 5,  // (not currently produced) unproven incumbent
  kExitInProgress = 6   // (not currently produced) solve() set no status
};

// getopt_long values for the long-only options (no short letter): any
// value outside the char range works; these just have to be distinct from
// every character in short_opts_ext.
enum HighsBilevelLongOpt : int {
  kOptParallelTree = 1001,  // --parallel-tree
  kOptSeed         = 1002,  // --seed <n>
  kOptHighsOption  = 1003,  // --highs-option name=value (repeatable)
  kOptSerialTree   = 1004,  // --serial-tree (force serial tree at j >= 2)
  kOptPreset       = 1005,  // --preset <name> (app/presets.cpp)
  kOptNoBuiltinRootHeur = 1006,  // --no-builtin-root-heur
  kOptPackingPriceSearch = 1007,
  kOptPackingPriceGap = 1008
};

// The experimental packing backend has its own spatial tree. The pair
// policy interface can select a complementarity pair, but cannot express
// continuous price splits or rebuild the local product envelopes.
static std::string
packing_number(double value)
{
  std::ostringstream out;
  out << std::setprecision(12) << value;
  return out.str();
}

static int
report_packing_price(const highs::bilevel::core::packing_price::Result& result,
                     double tolerance)
{
  namespace pp = highs::bilevel::core::packing_price;
  namespace lg = highs::bilevel::util;
  const char* status = "Numerical trouble";
  int exit_code = kExitNumeric;
  switch (result.status) {
    case pp::Status::kOptimal: status = "Optimal"; exit_code = kExitOptimal; break;
    case pp::Status::kTimeLimit: status = "Time limit reached"; exit_code = kExitTimeLimit; break;
    case pp::Status::kSearchLimit: status = "Search limit reached"; exit_code = kExitSuboptimal; break;
    case pp::Status::kUnsupported: status = "Unsupported"; exit_code = kExitError; break;
    case pp::Status::kNumerical: break;
  }
  std::cout << std::setprecision(12)
            << lg::log_title("Solving report")
            << lg::log_row("Status", status)
            << lg::log_row("Primal bound", packing_number(result.upper_bound))
            << lg::log_row("Dual bound", packing_number(result.lower_bound));
  if (result.has_incumbent) {
    const double gap = std::max(0.0, result.upper_bound - result.lower_bound) /
                       std::max(1.0, std::fabs(result.upper_bound));
    std::ostringstream value;
    value << std::setprecision(8) << 100 * gap << "% (tolerance: "
          << 100 * tolerance << "%)";
    std::cout << lg::log_row("Gap", value.str());
  } else {
    std::cout << lg::log_row("Gap", "inf");
  }
  std::cout << lg::log_row("Solution status", result.has_incumbent ? "feasible" : "none")
            << lg::log_row("Follower primal", packing_number(result.primal_objective))
            << lg::log_row("Witness gap", packing_number(result.max_witness_duality_gap))
            << lg::log_row("LP primal residual", packing_number(result.max_lp_primal_residual))
            << lg::log_row("LP dual residual", packing_number(result.max_lp_dual_residual))
            << lg::log_row("Nodes", std::to_string(result.splits))
            << lg::log_row("Price dimensions", std::to_string(result.price_dimensions))
            << lg::log_row("Price boxes open", std::to_string(result.active_boxes))
            << lg::log_row("LP solves", std::to_string(result.lp_solves))
            << lg::log_row("Primal evaluations", std::to_string(result.primal_calls))
            << lg::log_row("Timing", packing_number(result.elapsed_seconds))
            << lg::log_row("Termination", result.message) << std::flush;
  return exit_code;
}

static int
exit_code_of(highs::bilevel::core::StatusCode status)
{
  using SC = highs::bilevel::core::StatusCode;
  switch (status)
    {
    case SC::OPTIMAL:     return kExitOptimal;
    case SC::INFEASIBLE:  return kExitInfeasible;
    case SC::TIME_LIMIT:  return kExitTimeLimit;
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

  using Real            = double;
  using Problem         = highs::bilevel::core::KktReformulation;
  using Solver          = highs::bilevel::core::HiGHSBilevelSolver;
  using FileHandling   = highs::bilevel::util::FileHandling;
  using RelaxationMode  = highs::bilevel::core::RelaxationMode;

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
    { "parallel-tree",        no_argument,       nullptr, kOptParallelTree },
    { "serial-tree",          no_argument,       nullptr, kOptSerialTree },
    { "seed",                 required_argument, nullptr, kOptSeed },
    { "highs-option",         required_argument, nullptr, kOptHighsOption },
    { "preset",               required_argument, nullptr, kOptPreset },
    { "no-builtin-root-heur", no_argument,       nullptr, kOptNoBuiltinRootHeur },
    { "packing-price-search", no_argument,      nullptr, kOptPackingPriceSearch },
    { "packing-price-gap",   required_argument, nullptr, kOptPackingPriceGap },
    { "help",                 no_argument,       nullptr, 'h' },
    // Accept and ignore -s (solver backend) for compatibility with test script
    { nullptr, no_argument, nullptr, 0 }
  };
  // add -s to short opts for test-script compatibility
  const char* const short_opts_ext = "i:t:r:b:j:VC:P:Q:p:h";

  std::string instance_path = "";
  int         time_limit    = 3600;
  // The root-aggregated SD block is unconditional (only HBS_SD_EXACT
  // pre-empts it), so there is no option for it.  -R and -X are GONE: they
  // are absent from short_opts_ext above, so both are REJECTED with
  // "invalid option".  Do not reinstate -R, or the claim that it is still
  // accepted -- a stale comment saying so once sent a reader to put `-R`
  // into a test command that then failed on argument parsing.  Lowercase
  // `-r` (relaxation mode, e.g. `-r lp-lp`) is unrelated and very much
  // alive.  (history: docs/solver_options.md)
  int         branching_rule = 0;  // 0=max-product, 1=pseudocost
  int         threads = 1;         // >1 enables parallel heuristics + probing
  // Parallel TREE search. Tri-state: -1 = auto (DEFAULT ON at -j >= 2),
  // 1 = forced on (--parallel-tree), 0 = forced off (--serial-tree). The
  // effective bool is resolved from this and the thread count below.
  int         parallel_tree_mode = -1;
  int         random_seed = 0;     // HiGHS random_seed for the KKT model (0 = default)
  // --preset <name>: a knob bundle from app/presets.cpp.  An explicit -C
  // or an already-set env knob beats the preset's value.
  std::string preset_name;
  bool        cut_mode_given = false;
  // --highs-option name=value, repeatable; applied to the KKT model last.
  std::vector<std::pair<std::string, std::string>> highs_options;
  bool        verbose = false;
  // Complementarity bound tightening happens entirely inside HiGHS presolve
  // (HPresolve::complementarityBoundTighten); there is no external pass.
  bool        complementarity_cuts = true;
  // DEFAULT -C root since 2026-09-09: root separation on, node separation
  // off.  Certified on the curated 434 (boundstall2-rootcap30-300 vs
  // heurhook-300): 352>351 solved and faster on every aggregate, enabled
  // by the first-LP heuristics (no more separation starvation) and the
  // bound-stall separation exit.  -C node/both/none still override.
  bool        complementarity_root_cuts = true;
  bool        complementarity_node_cuts = false;
  // PADM root heuristic: 0=off, 1=first feasible, 2=partial minimum,
  // 3=objective-cut improvement rounds (default).
  // (mode sweeps: docs/heuristics.md)
  int         padm_mode = 3;
  double      padm_penalty = 0.0;  // 0 = scale-aware default
  bool        padm_ipm_init = false;
  // primal seed (root x,y first, exact LL duals second) matches how the
  // standalone PADM opens its alternation
  bool        padm_seed_primal = true;
  int         padm_node_freq = 50;     // node-level PADM every K-th open node (0=off)
  int         padm_node_min_depth = 0; // nodes shallower than this neither fire nor count
  RelaxationMode relaxation = RelaxationMode::LP_LP;
  // HiGHS presolve for the main KKT model; "off" restores the
  // original-column-space debugging route (HIGHS_COMPL_CUT_CHECK_SOL,
  // presolve A/B) that the HBS_PRESOLVE knob cull removed.
  std::string presolve = "choose";
  // --no-builtin-root-heur: Options::builtin_root_heuristics(false).
  bool builtin_root_heuristics = true;
  bool packing_price_search = false;
  double packing_price_gap = 1e-4;
  bool packing_price_gap_given = false;

  auto parse_padm_mode = [](const std::string& m, int fallback) {
    if (m == "off")        return 0;
    if (m == "first")      return 1;
    if (m == "stationary") return 2;
    if (m == "improve")    return 3;
    return fallback;
  };

  std::string usage_string = "\nUsage: " + std::string(argv[0])
    + " -i <instance> [options]\n"
      "\n  -i, --instance <path>     instance to solve (required)\n"
      "  -t, --time-limit <secs>   wall-clock limit\n"
      "  -r, --relaxation <mode>   lp-lp (default) | mip-lp\n"
      "  -b, --branching-rule <r>  max-product (default) | pseudocost\n"
      "  -j, --threads <n>         thread count (default 1). At -j >= 2 the\n"
      "                            root probe and tree run in parallel BY DEFAULT.\n"
      "      --parallel-tree       force parallel tree on (default at -j >= 2)\n"
      "      --serial-tree         force the tree SERIAL even at -j >= 2\n"
      "      --seed <n>            HiGHS random_seed for the KKT model (default 0)\n"
      "      --highs-option k=v    raw HiGHS option for the KKT model, applied\n"
      "                            last; repeatable (measurement passthrough)\n"
      "  -C, --cut-mode <mode>     none | root (default) | node | both\n"
      "      --preset <name>       named configuration (app/presets.cpp); an\n"
      "                            explicit -C or env knob overrides it\n"
      "  -P, --padm <mode>         off | first | stationary | improve (default)\n"
      "  -Q, --padm-penalty <x>    0 = scale-aware default\n"
      "      --no-builtin-root-heur  switch the built-in bilevel ROOT\n"
      "                            heuristics off (node PADM, HiGHS and user\n"
      "                            heuristics still run)\n"
      "      --packing-price-search  experimental resource-price search for\n"
      "                            continuous packing interdiction (-r lp-lp, -j 1);\n"
      "                            unsupported models use the ordinary KKT solver\n"
      "      --packing-price-gap <g> relative stopping gap (default 0.0001);\n"
      "                            requires --packing-price-search\n"
      "  -p, --presolve <mode>     on | off | choose (default). off = the\n"
      "                            original-column-space debug route\n"
      "  -V, --verbose             verbose output\n"
      "  -h, --help                this message\n"
      "\n  The root-aggregated SD block is ON unconditionally.\n"
      "\nExit status: 0 optimal, 1 error (usage/instance/exception),\n"
      "  2 infeasible, 3 time limit, 4 numerical trouble, 5 suboptimal.\n";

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

  auto set_cut_mode = [&](const std::string& m) {
    if (m == "none")       { complementarity_cuts = false; }
    else if (m == "root")  { complementarity_root_cuts = true;
                             complementarity_node_cuts = false; }
    else if (m == "node")  { complementarity_root_cuts = false;
                             complementarity_node_cuts = true; }
    else if (m == "both")  { complementarity_root_cuts = true;
                             complementarity_node_cuts = true; }
    else
      std::cerr << "Warning: unknown -C value '" << m
                << "', keeping defaults\n";
  };

  // Anchors the phase clock (log_layout.hpp): every block's close line
  // reports elapsed since here.
  highs::bilevel::util::log_clock_start();

  std::cout << "\n";
  while (true)
    {
      const auto opt = getopt_long(argc, argv, short_opts_ext, long_opts, nullptr);
      if (opt == -1) break;

      switch (opt)
        {
        case 'i': instance_path = optarg;  break;
        case 't': time_limit    = parse_int(optarg, "time limit (-t)"); break;
        case 'j': threads       = std::max(1, parse_int(optarg, "thread count (-j)")); break;
        case kOptParallelTree: parallel_tree_mode = 1; break;
        case kOptSerialTree:   parallel_tree_mode = 0; break;
        case kOptSeed: random_seed = parse_int(optarg, "random seed (--seed)"); break;
        case kOptHighsOption:
          {
            const std::string kv(optarg);
            const auto eq = kv.find('=');
            if (eq == std::string::npos || eq == 0 || eq + 1 == kv.size())
              {
                std::cerr << "Invalid --highs-option '" << kv
                          << "': expected name=value\n" << usage_string
                          << std::endl;
                return kExitError;
              }
            highs_options.emplace_back(kv.substr(0, eq), kv.substr(eq + 1));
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
          {
            std::string r(optarg);
            if (r == "lp-lp")
              relaxation = RelaxationMode::LP_LP;
            else if (r == "mip-lp")
              relaxation = RelaxationMode::MIP_LP;
            // default: LP_LP
          }
          break;
        case 'V': verbose = true; break;
        case 'C':
          set_cut_mode(optarg);
          cut_mode_given = true;
          break;
        case kOptPreset: preset_name = optarg; break;
        case kOptNoBuiltinRootHeur: builtin_root_heuristics = false; break;
        case kOptPackingPriceSearch: packing_price_search = true; break;
        case kOptPackingPriceGap:
          packing_price_gap = parse_double(optarg, "packing price gap");
          packing_price_gap_given = true;
          break;
        case 'P': padm_mode = parse_padm_mode(optarg, padm_mode); break;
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
        case '?':
        default:
          std::cout << usage_string << std::endl;
          return kExitError;
        }
    }

  if (packing_price_gap_given && !packing_price_search) {
    std::cerr << "--packing-price-gap requires --packing-price-search\n";
    return kExitError;
  }
  if (!std::isfinite(packing_price_gap) || packing_price_gap <= 0 || packing_price_gap >= 1) {
    std::cerr << "--packing-price-gap must be finite and strictly between 0 and 1\n";
    return kExitError;
  }

  // --preset: export its knobs BEFORE anything below reads the environment.
  std::string preset_banner;
  if (!preset_name.empty())
    {
      const highs::bilevel::app::Preset* preset =
          highs::bilevel::app::find_preset(preset_name);
      if (!preset)
        {
          std::cerr << "Unknown preset '" << preset_name << "'; known:";
          for (const auto& p : highs::bilevel::app::presets())
            std::cerr << " " << p.name;
          std::cerr << "\n" << usage_string << std::endl;
          return kExitError;
        }
      const std::vector<std::string> kept =
          highs::bilevel::app::apply_preset_knobs(*preset);
      if (preset->cut_mode[0] != '\0' && !cut_mode_given)
        set_cut_mode(preset->cut_mode);
      preset_banner = preset_name;
      std::vector<std::string> overridden = kept;
      if (cut_mode_given && preset->cut_mode[0] != '\0')
        overridden.insert(overridden.begin(), "-C");
      if (!overridden.empty())
        {
          preset_banner += " (overridden:";
          for (const auto& n : overridden) preset_banner += " " + n;
          preset_banner += ")";
        }
    }

  // Experiment hooks: override the PADM root heuristic without new CLI
  // plumbing in benchmark scripts.
  if (const char* pm = std::getenv("HBS_PADM"))
    padm_mode = parse_padm_mode(pm, padm_mode);
  padm_penalty =
    highs::bilevel::util::hbs_env_double("HBS_PADM_PENALTY", padm_penalty);
  // boolean/integer knobs go through hbs_env_on/hbs_env_int so "off"/"on"
  // words and "=0" behave consistently (defaulting to the CLI value when
  // the variable is unset)
  padm_ipm_init =
    highs::bilevel::util::hbs_env_on("HBS_PADM_IPM", padm_ipm_init);
  if (const char* ps = std::getenv("HBS_PADM_SEED"))
    padm_seed_primal = std::string(ps) != "dual";
  padm_node_freq =
    highs::bilevel::util::hbs_env_int("HBS_PADM_NODE", padm_node_freq);
  padm_node_min_depth =
    highs::bilevel::util::hbs_env_int("HBS_PADM_NODE_DEPTH",
                                      padm_node_min_depth);

  // Expose -V to the deeper layers (HiGHS MIP core) that have no access to the
  // Options object -- currently the "Src:" legend gate. Unset otherwise so a
  // stale environment value cannot leak in.
  if (verbose)
    setenv("HBS_VERBOSE", "1", 1);
  else
    unsetenv("HBS_VERBOSE");
  // Resolve the parallel-tree tri-state: auto (-1) turns it ON at -j >= 2.
  // --serial-tree (mode 0) forces it off; --parallel-tree (mode 1) forces on
  // (and warns if -j < 2, where the tree stays serial regardless).
  const bool parallel_tree =
      (parallel_tree_mode == 1) ||
      (parallel_tree_mode == -1 && threads >= 2);
  if (parallel_tree_mode == 1 && threads < 2)
    std::cerr << "Warning: --parallel-tree needs -j >= 2; ignored at -j "
              << threads << "\n";
  // Parallel tree parallelises the TREE.  The parallel root probe and the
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
        .branching_rule(branching_rule)
        .verbose(verbose)
        .complementarity_cuts(complementarity_cuts)
        .complementarity_root_cuts(complementarity_root_cuts)
        .complementarity_node_cuts(complementarity_node_cuts)
        .padm_mode(padm_mode)
        .padm_penalty(padm_penalty)
        .padm_ipm_init(padm_ipm_init)
        .padm_seed_primal(padm_seed_primal)
        .padm_node_freq(padm_node_freq)
        .padm_node_min_depth(padm_node_min_depth)
        .presolve(presolve)
        .threads(threads)
        .parallel_tree(parallel_tree)
        .random_seed(random_seed)
        .preset(preset_banner)
        .builtin_root_heuristics(builtin_root_heuristics);
      for (const auto& kv : highs_options)
        options.add_highs_option(kv.first, kv.second);

      // Banner BEFORE the instance load (see print_config_banner).
      if (!packing_price_search) {
        Solver::print_config_banner(options, relaxation);
      } else {
        namespace lg = highs::bilevel::util;
        std::cout << lg::log_title("Run configuration")
                  << lg::log_row("Backend requested", "packing resource-price search")
                  << lg::log_row("Relative gap", packing_number(packing_price_gap))
                  << lg::log_row("Threads", std::to_string(threads));
      }
      std::cout << std::flush;

      std::string mps = FileHandling::get_mps_filename(instance_path);
      std::string aux = FileHandling::get_aux_filename(instance_path);
      // Title and source BEFORE the parse: on a large .mps.gz this is the
      // only output for as long as the parse takes, and a reader needs to
      // see WHICH phase is running, not learn afterwards that it ran.
      std::cout << highs::bilevel::util::log_title("Instance")
                << highs::bilevel::util::log_row("File", mps) << std::flush;
      highs::bilevel::util::log_phase_begin();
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
      std::cout << highs::bilevel::util::log_phase_close() << "\n"
                << std::flush;

      if (packing_price_search) {
        namespace pp = highs::bilevel::core::packing_price;
        pp::Data data;
        std::string refusal;
        const bool lp_lp = relaxation == RelaxationMode::LP_LP;
        const bool supported = lp_lp && pp::detect(problem.instance_data(), true, true, data, refusal);
        if (supported) {
          if (threads != 1 || !highs_options.empty()) {
            std::cerr << "Packing price search requires -j 1 and does not accept --highs-option overrides\n";
            return kExitError;
          }
          std::cout << "[packing-price] active: " << data.item_count << " items, "
                    << data.follower_rows.size() << " resource prices\n" << std::flush;
          pp::Options price_options;
          price_options.time_limit = options.time_limit();
          price_options.relative_gap = packing_price_gap;
          return report_packing_price(pp::solve(data, price_options), packing_price_gap);
        }
        if (!lp_lp) refusal = "the experimental backend requires lp-lp relaxation";
        std::cout << "[packing-price] fallback to KKT: " << refusal << "\n";
        Solver::print_config_banner(options, relaxation);
      }

      Solver solver(problem);
      solver.solve(options);
      // Correctness verification happens inside the native MIP solver
      // (HighsMipSolver::cleanupSolve, "compl. viol." lines); the wrapper's
      // former, weaker duplicate check was removed.
      // (history: docs/misc.md)
      return exit_code_of(solver.status());
    }
  catch (const highs::bilevel::util::DefaultException& e)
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
