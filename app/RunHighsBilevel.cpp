// -----------------------------------------------------------------------------
/// @file
/// @brief  Standalone LP-LP bilevel solver using HiGHS's native complementarity
///         branch-and-bound (no big-M).
///
///         Internalized into the fork from the wrapper repo; the solver targets
///         a fork-internal Highs directly via bilevel_solver::util::BilevelModel
///         (the de-templated successor of HGS_C_Wrapper). See
///         docs/bilevel_internalization_plan.md.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <iostream>
#include <iomanip>
#include <getopt.h>
#include <stdlib.h>
#include <string>

#include <bilevel/core/mps_aux_problem.hpp>
#include <bilevel/core/default_policy.hpp>
#include <bilevel/core/solver.hpp>
#include <bilevel/data/file_handling.hpp>
#include <bilevel/data/default_exception.hpp>
#include <bilevel/data/bilevel_model.hpp>

int
main(int argc, char** argv)
{
  using Real            = double;
  using Model_Interface = bilevel_solver::util::BilevelModel;
  using Problem         = bilevel_solver::highs_bilevel::MPS_AUX_Problem<Model_Interface>;
  using Policy          = bilevel_solver::highs_bilevel::Default_Policy<Problem>;
  using Solver          = bilevel_solver::highs_bilevel::HiGHS_Bilevel_Solver<Policy>;
  using File_Handling   = bilevel_solver::util::File_Handling;
  using RelaxationMode  = bilevel_solver::highs_bilevel::RelaxationMode;

  const option long_opts[] = {
    { "instance",             required_argument, nullptr, 'i' },
    { "time-limit",           required_argument, nullptr, 't' },
    { "relaxation",           required_argument, nullptr, 'r' },
    { "add-initial-vis",      no_argument,       nullptr, 'R' },
    { "initial-lambda-bounds",no_argument,       nullptr, 'I' },
    { "first-mccormick-only", no_argument,       nullptr, 'F' },
    { "branching-rule",       required_argument, nullptr, 'b' },
    { "threads",              required_argument, nullptr, 'j' },
    { "verbose",              no_argument,       nullptr, 'V' },
    { "no-cuts",              no_argument,       nullptr, 'N' },
    { "cut-mode",             required_argument, nullptr, 'C' },
    { "padm",                 required_argument, nullptr, 'P' },
    { "padm-penalty",         required_argument, nullptr, 'Q' },
    { "help",                 no_argument,       nullptr, 'h' },
    // Accept and ignore -s (solver backend) for compatibility with test script
    { "mip-solver",           required_argument, nullptr, 's' },
    { nullptr, no_argument, nullptr, 0 }
  };
  // add -s to short opts for test-script compatibility
  const char* const short_opts_ext = "i:t:r:RIFb:j:VNC:P:Q:s:h";

  std::string instance_path = "";
  int         time_limit    = 3600;
  bool        add_vis       = false;
  bool        init_lb       = false;
  bool        first_mc_only = false;
  int         branching_rule = 0;  // 0=max-product, 1=pseudocost
  int         threads = 1;         // >1 enables parallel probing + tree search
  bool        verbose = false;
  // Complementarity bound tightening happens entirely inside HiGHS presolve
  // (HPresolve::complementarityBoundTighten); there is no external pass.
  bool        complementarity_cuts = true;
  bool        complementarity_root_cuts = false;
  bool        complementarity_node_cuts = true;
  // PADM root heuristic: 0=off, 1=first feasible, 2=partial minimum,
  // 3=objective-cut improvement rounds (default: mode-1 points are barely
  // feasible and rarely prune; mode 2 lands within a few percent of the
  // optimum for ~2 extra ADM iterations; mode 3's rounds re-solve off warm
  // bases and get within a fraction of a percent at the same wall cost --
  // see the sweeps in the padm-root commits)
  int         padm_mode = 3;
  double      padm_penalty = 0.0;  // 0 = scale-aware default
  bool        padm_ipm_init = false;
  // primal seed (root x,y first, exact LL duals second) matches how the
  // standalone PADM opens its alternation
  bool        padm_seed_primal = true;
  int         padm_local_improve = 0;  // 0=plain cut, 1=box, 2=pattern
  int         padm_node_freq = 50;     // node-level PADM every K-th open node (0=off)
  int         padm_node_min_depth = 0; // nodes shallower than this neither fire nor count
  bool        padm_node_pattern = false;  // cut-only by default
  RelaxationMode relaxation = RelaxationMode::LP_LP;

  auto parse_padm_mode = [](const std::string& m, int fallback) {
    if (m == "off")        return 0;
    if (m == "first")      return 1;
    if (m == "stationary") return 2;
    if (m == "improve")    return 3;
    return fallback;
  };

  std::string usage_string = "\nUsage: " + std::string(argv[0])
    + " -i <instance> [-t <secs>] [-R] [-r lp-lp]\n";

  std::cout << "\n";
  while (true)
    {
      const auto opt = getopt_long(argc, argv, short_opts_ext, long_opts, nullptr);
      if (opt == -1) break;

      switch (opt)
        {
        case 'i': instance_path = optarg;  break;
        case 't': time_limit    = std::atoi(optarg); break;
        case 'j': threads       = std::max(1, std::atoi(optarg)); break;
        case 'R': add_vis       = true;    break;
        case 'I': init_lb       = true;    break;
        case 'F': first_mc_only = true;    break;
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
              branching_rule = 0;  // "max-product" or default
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
        case 'N': complementarity_cuts = false; break;
        case 'C':
          {
            std::string m(optarg);
            if (m == "none")       { complementarity_cuts = false; }
            else if (m == "root")  { complementarity_root_cuts = true;
                                     complementarity_node_cuts = false; }
            else if (m == "node")  { complementarity_root_cuts = false;
                                     complementarity_node_cuts = true; }
            else if (m == "both")  { complementarity_root_cuts = true;
                                     complementarity_node_cuts = true; }
            // unknown value: leave defaults
          }
          break;
        case 'P': padm_mode = parse_padm_mode(optarg, padm_mode); break;
        case 'Q': padm_penalty = std::atof(optarg); break;
        case 's': break;  // ignore backend flag (always HiGHS)
        case 'h':
        case '?':
        default:
          std::cout << usage_string << std::endl;
          return 1;
        }
    }

  // Experiment hooks: override the PADM root heuristic without new CLI
  // plumbing in benchmark scripts.
  if (const char* pm = std::getenv("HBS_PADM"))
    padm_mode = parse_padm_mode(pm, padm_mode);
  if (const char* pp = std::getenv("HBS_PADM_PENALTY"))
    padm_penalty = std::atof(pp);
  if (const char* pi = std::getenv("HBS_PADM_IPM"))
    padm_ipm_init = std::atoi(pi) != 0;
  if (const char* ps = std::getenv("HBS_PADM_SEED"))
    padm_seed_primal = std::string(ps) != "dual";
  if (const char* pl = std::getenv("HBS_PADM_LOCAL"))
    padm_local_improve = std::atoi(pl);
  if (const char* pn = std::getenv("HBS_PADM_NODE"))
    padm_node_freq = std::atoi(pn);
  if (const char* pd = std::getenv("HBS_PADM_NODE_DEPTH"))
    padm_node_min_depth = std::atoi(pd);
  if (const char* pp2 = std::getenv("HBS_PADM_NODE_PATTERN"))
    padm_node_pattern = std::atoi(pp2) != 0;

  if (instance_path.empty())
    {
      std::cout << "No instance specified.\n" << usage_string << std::endl;
      return 1;
    }

  try
    {
      std::string mps = File_Handling::get_mps_filename(instance_path);
      std::string aux = File_Handling::get_aux_filename(instance_path);
      Problem problem(mps, aux, relaxation);
      Solver  solver(problem);

      typename Solver::Options options;
      options
        .time_limit(Real(time_limit))
        .add_initial_vis(add_vis)
        .initial_lambda_bounds(init_lb)
        .first_mccormick_only(first_mc_only)
        .branching_rule(branching_rule)
        .verbose(verbose)
        .complementarity_cuts(complementarity_cuts)
        .complementarity_root_cuts(complementarity_root_cuts)
        .complementarity_node_cuts(complementarity_node_cuts)
        .padm_mode(padm_mode)
        .padm_penalty(padm_penalty)
        .padm_ipm_init(padm_ipm_init)
        .padm_seed_primal(padm_seed_primal)
        .padm_local_improve(padm_local_improve)
        .padm_node_freq(padm_node_freq)
        .padm_node_min_depth(padm_node_min_depth)
        .padm_node_pattern(padm_node_pattern)
        .threads(threads);

      typename Solver::Visitor visitor;
      solver.solve(options, visitor);

      // Correctness guardrail: verify every ORIGINAL complementarity pair
      // against the returned solution.  A violated pair means presolve dropped
      // or mishandled a complementarity (e.g. an unsafe reduction on a member
      // column), so a reported "Optimal" is not actually bilevel-feasible.  We
      // run this always (not just under HBS_VERIFY) and warn loudly, turning
      // otherwise-silent wrong optima into a detectable failure.  Only
      // meaningful when a solution was produced (empty on Infeasible).
      {
        const auto& sol   = solver.solution();
        const auto& pairs = solver.problem().compl_pairs();
        const bool verbose_verify = std::getenv("HBS_VERIFY") != nullptr;
        if (!sol.empty())
          {
            double maxviol = 0.0; int nviol = 0;
            for (const auto& p : pairs)
              {
                double v = std::fabs(sol[p.first] * sol[p.second]);
                if (v > 1e-6) { ++nviol; if (v > maxviol) maxviol = v; }
              }
            if (verbose_verify)
              std::cout << "[verify] pairs=" << pairs.size()
                        << " violated=" << nviol
                        << " maxviol=" << maxviol << "\n";
            if (nviol > 0)
              std::cout << "\nWARNING: solution violates " << nviol << " of "
                        << pairs.size() << " complementarity pairs (max "
                        << maxviol << "). The reported objective is NOT "
                        << "bilevel-feasible; presolve likely dropped a "
                        << "complementarity. Re-run with HBS_PRESOLVE=off to "
                        << "check.\n";
          }
      }
    }
  catch (const bilevel_solver::util::Default_Exception& e)
    {
      std::cerr << "\nEXCEPTION IN " << e.where() << ": " << e.message()
                << "\n\n";
    }
  catch (const std::exception& e)
    {
      std::cerr << "\nEXCEPTION: " << e.what() << "\n\n";
    }
  catch (...)
    {
      std::cerr << "\nUNDEFINED_EXCEPTION\n";
    }

  return 0;
}
