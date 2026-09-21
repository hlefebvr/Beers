// -----------------------------------------------------------------------------
/// @file
/// @brief  LP-LP bilevel solver using HiGHS native complementarity branching.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_SOLVER_CCT
#define HIGHS_BILEVEL_SOLVER_CCT 1

#include <algorithm>
#include <chrono>
#include <limits>
#include <iomanip>
#include <vector>
#if defined(_WIN32)
#include <stdlib.h>   // _environ, for the env-knob report in solve()
#elif defined(__APPLE__)
#include <crt_externs.h>  // _NSGetEnviron(); macOS headers never declare environ
#else
#include <unistd.h>   // environ, for the env-knob report in solve()
#endif

#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/mip_solver_exit_codes.hpp>
#include <bilevel/core/status_codes.hpp>
#include <bilevel/data/pbc.hpp>
#include <bilevel/core/kkt_reformulation.hpp>
#include <bilevel/core/options.hpp>

namespace highs::bilevel
{
  namespace core
  {
    /**
     * @class HiGHSBilevelSolver
     * @brief Delegates complementarity B&B entirely to HiGHS's MIP engine.
     *
     * Lower-level presolve
     * --------------------
     * Before the KKT reformulation is built, a follower-only presolve
     * (LLPresolve, highs/bilevel/core/ll_presolve.hpp) applies C1.a duality
     * fixing, C1.b interval-FBBT dead/forced rows + bound releases, C1.c
     * elastic-chain lambda pins, and C3 lambda-ub FBBT on the dual columns.
     *
     * REGIME RULE: every certificate uses only follower rows + variable
     * boxes (leader integrality relaxed) -- leader ROWS are never imported
     * into a follower deduction (Kleinert/Manns/Schmidt/Weninger, EJCO
     * 2021, Fig. 1 catch).  Reductions are applied by bound pinning and
     * pair-registration skipping only; InstanceData is never structurally
     * shrunk, so no bilevel postsolve exists or is needed.
     * (full spec, env gates + rationale: docs/ll_presolve_spec.md)
     */
    class HiGHSBilevelSolver
    {
    public:
      using Problem = KktReformulation;
      using Options = core::Options<double, int>;

      using Real    = typename Problem::Real;
      using Index   = typename Problem::Index;
      using Count   = typename Problem::Count;

      using TimePoint = std::chrono::time_point<std::chrono::steady_clock>;

      explicit HiGHSBilevelSolver(Problem& problem)
        : problem_(problem)
        , status_(StatusCode::INPROGRESS)
        , incumbent_(std::numeric_limits<Real>::infinity())
        , best_bound_(-std::numeric_limits<Real>::infinity())
        , nodes_explored_(0)
      {}

      HiGHSBilevelSolver() = delete;
      HiGHSBilevelSolver(const HiGHSBilevelSolver&) = delete;

      void
      solve(const Options& options)
      {
        time_start_ = std::chrono::steady_clock::now();

        // Preparation-phase timing.  Everything below until run_native_bnb
        // happens BEFORE HiGHS starts its MIP clock, so none of it would
        // show up in the solving report's Timing block.  Collect named
        // phase durations here and publish them onto the B&B model right
        // before run_mip; cleanupSolve then folds the total into the
        // headline Timing figure and prints one sub-line per phase.  The
        // "instance load" phase (MPS/aux parsing) happened in the Problem
        // constructor, before solve() -- the problem recorded it for us.
        std::vector<std::pair<std::string, Real>> prep_phases;
        prep_phases.emplace_back("instance load",
                                 problem_.construction_time());
        phase_start_ = std::chrono::steady_clock::now();

        // The configuration banner is NOT printed here: the app prints it
        // (print_config_banner is static) before constructing the Problem,
        // so the log shows signs of life during a long instance load.

        setup_model(options, prep_phases);       // build + reports  ("reformulation")
        configure_cuts(options, prep_phases);    // SD/VI/strategy   ("cut setup", "strategy-value root cuts")
        setup_heuristics(options, prep_phases);  // PADM/greedy      ("heuristic setup")

        // Publish the collected preparation times onto the B&B model (the
        // total is re-measured from time_start_ so the report figure also
        // covers whatever fell between the stamps).
        const Real prep_total =
          problem_.construction_time() +
          Real(std::chrono::duration<double>(std::chrono::steady_clock::now()
                                             - time_start_).count());
        problem_.publish_prep_time(prep_total, std::move(prep_phases));

        run_native_bnb(options, prep_total);
      }

      // Outcome of the last solve().  run_native_bnb sets this on every
      // path (the MIPSolverExitCode switch has a default arm, and the
      // plain-LP fallback only corrects an already-set status), so after
      // solve() returns it is never INPROGRESS.  The app maps it to the
      // process exit status; a benchmark harness must be able to tell
      // "proven optimal" from "hit the wall" from "numerical trouble".
      StatusCode status() const { return status_; }
      Real       incumbent() const { return incumbent_; }
      Real       best_bound() const { return best_bound_; }
      Count      nodes_explored() const { return nodes_explored_; }

    private:

      // ------------------------------------------------------------------
      // SD-block precedence -- the SINGLE source of truth shared by solve()'s
      // branch selection and print_config_banner's display (the two used to
      // be hand-synced copies, and the banner lied about which branch ran:
      // docs/solver_options.md).  Only one SD mechanism is left, so this is
      // down to one field; HBS_SD_EXACT still outranks it, but its
      // certificate is per-instance runtime state (problem_.sd_exact_mode(),
      // decided after the banner prints), so it stays a Problem query at the
      // use sites.
      // ------------------------------------------------------------------
      struct SdPrecedence
      {
        bool vis_on;       //< the SD root-aggregation block is requested
      };

      static SdPrecedence
      resolve_sd_precedence(const Options& options)
      {
        SdPrecedence p;
        p.vis_on = options.add_initial_vis();
        return p;
      }

      // ------------------------------------------------------------------
      // solve() phases, in call order.  Purely mechanical split of the
      // former monolithic body; each phase closes with a stamp_phase call
      // naming the prep-timing sub-line it accounts for.
      // ------------------------------------------------------------------

      void
      stamp_phase(std::vector<std::pair<std::string, Real>>& prep_phases,
                  const char* label)
      {
        const auto now = std::chrono::steady_clock::now();
        prep_phases.emplace_back(
            label,
            Real(std::chrono::duration<double>(now - phase_start_).count()));
        phase_start_ = now;
      }

      // Phase 1: KKT build + presolve/structure reports + Slater bounds.
      void
      setup_model(const Options& options,
                  std::vector<std::pair<std::string, Real>>& prep_phases)
      {
        namespace lg = ::highs::bilevel::util;
        // Each phase announces itself BEFORE it works.  A title that carried
        // the phase's wall time could only be printed once the phase was
        // over, so a slow presolve or a big reformulation sat behind a silent
        // terminal; the cost now lands on the phase's last row instead.
        std::cout << lg::log_title("Bilevel Presolve") << std::flush;
        problem_.run_bilevel_presolve();
        // Each level prints "no reductions" on its own row, or opens a
        // sub-block of the rules that fired (ul_presolve.hpp/ll_presolve.hpp).
        problem_.ul_presolve().print_report();
        problem_.ll_presolve().print_report();
        std::cout << lg::log_row(
          "Time", lg::log_secs(problem_.ul_presolve().stats().secs +
                               problem_.ll_presolve().stats().secs))
                  << "\n";

        std::cout << lg::log_title("Single-level Reformulation") << std::flush;
        // Build the LP model: HPR + dual lower level
        problem_.build_model();
        // Register complementarity conditions (column- and row-based) with
        // HiGHS for native complementarity branching.
        problem_.add_complementarity_pairs();

        // Configure HiGHS for LP solving (must happen before any optimization,
        // including VI separation solves, so the global thread scheduler is
        // initialized with the correct thread count).
        //
        // The MAIN model always logs (presolve + B&B tree + solving report):
        // that is the primary user-facing output and is independent of -V.
        // Verbosity (-V) instead controls the AUXILIARY logging -- the PADM /
        // separation / probing LP solves -- which stay silent by default.
        problem_.configure(options.threads(), /*main model output=*/true,
                           options.presolve());

        // KKT build + UL/LL presolve + complementarity registration +
        // thread-scheduler setup.
        stamp_phase(prep_phases, "reformulation");
        // Kept for the "KKT model built in ..." line, which is printed right
        // before HiGHS reports the model's SIZE (its "LP has ..." line) --
        // cost and shape of the reformulation belong next to each other, and
        // that report only happens when the MIP solve starts.
        kkt_build_secs_ = prep_phases.back().second;

        // Structural diagnostics under -V: leader<->follower coupling stats +
        // the implied-binary interdiction detector.  The per-level dimensions
        // print at load time (app, InstanceData::report_dimensions); these
        // need the BUILT model, since the certificate reads its bounds.
        problem_.instance_data().report_structure(
            /*budget_polytope_integral=*/
            problem_.leader_binarization_certified());



        // The block stays open: HiGHS appends its Presolve / Compl. presolve
        // / Extended formulation rows to it as those phases finish
        // (HighsMipSolver, HighsSdRootAggregate), and the Root block's title
        // closes it.
        problem_.print_kkt_model_rows(kkt_build_secs_);

        // Slater-type dual bounds (HBS_SLATER=1 report only, =apply
        // tightens the dual column upper bounds, =row additionally adds the
        // aggregate certificate row for node-local propagation tightening).
        // Must run after configure() so the aux LP solves use the
        // initialized thread scheduler.
        const char* sl = std::getenv("HBS_SLATER");
        // off-words are "unset", not "arm report-only mode" -- with the old
        // presence test HBS_SLATER=0/off ENABLED the reporting pipeline
        // (solver_options.md Appendix A).
        if (sl && !highs::bilevel::util::hbs_env_value_off("HBS_SLATER", sl))
          {
            const std::string s(sl);
            // 10% of the solve budget, capped at 30s, as the per-LP wall
            // limit -- the pipeline previously had no deadline at all and
            // could SIGKILL setup before the B&B started.
            const Real slater_cap =
              std::min(Real(30.0), Real(0.1) * options.time_limit());
            problem_.compute_slater_dual_bounds(s == "apply" || s == "row",
                                                 s == "row",
                                                 options.threads(),
                                                 slater_cap);
          }
      }

      // Phase 2: -R / lazy-SD / SD-exact cut configuration + strategy-value
      // root cuts.
      void
      configure_cuts(const Options& options,
                     std::vector<std::pair<std::string, Real>>& prep_phases)
      {
        const SdPrecedence sd = resolve_sd_precedence(options);

        // Optionally strengthen the LP relaxation with a linearized SD cut
        // and initial McCormick overestimators.
        //
        // Skipped when HBS_SD_EXACT fired: the exact persistent row already
        // supersedes -R, and combining them produced a wrong Infeasible
        // verdict.  (rationale + measurements: docs/sd_lazy_modes.md)
        if (sd.vis_on && problem_.sd_exact_mode())
          {
            // Detail behind the "implied-binary leader" line the SD-exact
            // path already printed: -V material.
            if (::highs::bilevel::util::hbs_verbose())
              std::cout << "[sd-root-agg] skipped: the exact SD row already "
                           "supersedes it, and combining the two produced a "
                           "wrong Infeasible verdict when tried.\n";
          }
        else if (sd.vis_on)
          {
            // Every corner is derived from committed column bounds, so no
            // bound LP is solved and no separation model is built.
            // COVERAGE GATE, before the template is installed: one link
            // without a facet makes the aggregated SD row vacuous for
            // EVERY link, so the whole block is then pure cost.
            // Corners are computed once here and reused by the template.
            problem_.prepare_sd_corners();
            // READ-ONLY substrate census (HBS_SD_GATE_SCREEN=1, default off):
            // how many links the classic gate rejects that the C1/C2
            // complementarity forms would cover, and whether the corner
            // rows those families produce are vacuous.  Changes no verdict.
            problem_.screen_sd_gate();
            const auto bad =
              problem_.first_uncovered_sd_link();
            if (bad >= 0)
              {
                std::cout << "Strong-duality block skipped: link "
                          << (long long) bad
                          << " has no overestimator, which makes the SD row "
                             "vacuous for every link (an incomplete sum is "
                             "not a valid inequality, so the term cannot "
                             "just be dropped).\n";
              }
            else
              {
                // Root-aggregation mode (the only mode): NOTHING is built
                // here, only the mapped SD template is installed as
                // bookkeeping, and the z-block is rebuilt in presolved
                // space at the MIP root, solved warm from the root basis
                // and replaced by pooled cuts (HighsSdRootAggregate).
                problem_.setup_sd_aggregate_root_template();
              }
          }

        // Slater dual bounds + the SD root-aggregation block setup.
        stamp_phase(prep_phases, "cut setup");

        // Strategy-value root cuts: strict structural detection (consensus
        // interdiction), then a Kelley closure of value-function minorants
        // -- valid at every bilevel-feasible point.  Unconditional: the
        // detection is strict and O(nnz), a verified no-op on every
        // non-matching family (interdiction/general/T).  Where it DOES
        // match it is the only technique that moves the tree-* root bound
        // off 0 (0 -> 17.9-19.8; CGLP closure, level-1 RLT, SD/McCormick
        // and Slater all measured exactly 0), so there is nothing an
        // off-switch buys.
        problem_.add_strategy_value_root_cuts(options.time_limit(),
                                              options.threads());
        // Kelley closure with real LP solves, capped at
        // min(30, max(5, 0.1*TL)) seconds -- the largest single uncounted
        // block before this timing existed.
        stamp_phase(prep_phases, "strategy-value root cuts");
      }

      // Phase 3: root-heuristic (PADM / greedy / rounding) wiring.
      void
      setup_heuristics(const Options& options,
                       std::vector<std::pair<std::string, Real>>& prep_phases)
      {
        // Root heuristics (PADM, greedy, LP-point rounding): run after
        // root-node evaluation via the HiGHS user-solution callback,
        // warm-started from the root LP point; the manager injects the best
        // candidate as a first incumbent for the B&B.
        {
          typename Problem::PadmRootOptions padm_opts;
          padm_opts.mode            = options.padm_mode();
          padm_opts.initial_penalty = options.padm_penalty();
          padm_opts.time_limit      = options.padm_time_limit();
          padm_opts.max_iteration   = options.padm_max_iteration();
          padm_opts.bnb_time_limit  = options.time_limit();
          padm_opts.threads         = options.threads();
          padm_opts.ipm_init        = options.padm_ipm_init();
          padm_opts.seed_primal     = options.padm_seed_primal();
          padm_opts.node_freq       = options.padm_node_freq();
          padm_opts.node_min_depth  = options.padm_node_min_depth();
          problem_.setup_root_heuristics(padm_opts);
        }
        stamp_phase(prep_phases, "heuristic setup");
      }

    public:

      static std::string exit_msg(StatusCode code)
      {
        switch (code)
          {
          case StatusCode::OPTIMAL:     return "Optimal";
          case StatusCode::SUBOPTIMAL:  return "Suboptimal";
          case StatusCode::INFEASIBLE:  return "Infeasible";
          case StatusCode::TIME_LIMIT:  return "Time limit reached";
          case StatusCode::NUMERIC:     return "Numerical trouble";
          default:                       return "Unknown";
          }
      }

      static std::string version()    { return "(version 1.0)"; }
      static std::string copyright()  { return "(c) Thomas Kleinert"; }

      static std::string algorithm_info()
      {
        return "HiGHS Bilevel Solver " + version()
          + " using " + ::highs::bilevel::util::hgs_version() + ".";
      }

      // ------------------------------------------------------------------
      // The Configuration block -- first phase block of the run log (shape:
      // bilevel/data/log_layout.hpp).  Static and problem-free on purpose:
      // the app prints it BEFORE the instance load, so a multi-minute MPS/aux
      // parse on a large instance is not indistinguishable from a hang (no
      // output at all until SIGKILL).
      //
      // One block, not the former five sub-headings (Model / Search / Cuts /
      // Heuristics / Overrides): every row is a knob, the groups carried no
      // information a reader could act on, and five headings for eight rows
      // was the worst offender in a log that mixed four indent levels.
      // ------------------------------------------------------------------
      static void
      print_config_banner(const Options& options, RelaxationMode relaxation)
      {
        namespace lg = ::highs::bilevel::util;
        std::cout << "\n" << algorithm_info() << "\n" << copyright() << "\n\n";

        const char* branching =
            options.branching_rule() == 1   ? "pseudocost"
            : options.branching_rule() == 2 ? "probe-seeded pseudocost"
            : options.branching_rule() == 3 ? "max-min-violation"
                                            : "max-product";
        const char* padm =
            options.padm_mode() == 0   ? "off"
            : options.padm_mode() == 1 ? "first feasible"
            : options.padm_mode() == 2 ? "stationary"
                                       : "objective-cut improvement";

        std::cout << lg::log_title("Configuration");
        std::cout << lg::log_row("Relaxation",
                                 relaxation == RelaxationMode::LP_LP
                                     ? "lp-lp" : "mip-lp");
        std::cout << lg::log_row(
          "Time limit", std::to_string((long long)options.time_limit()) + " s");
        std::cout << lg::log_row("Threads",
                                 std::to_string((long long)options.threads()));
        std::cout << lg::log_row("Branching", branching);
        // Restarts are NOT a knob: HighsMipSolverData::restartAllowed()
        // suppresses them for pure-pair models (a rebuild discards the basis
        // lineage every pair rule depends on), and the only way they run
        // stock is the SD-exact certificate binarizing the leader -- which
        // announces itself with its own line.  Nothing to configure, so
        // nothing to print.  (measurements: docs/restart_policy.md)
        std::cout << lg::log_row(
          "Compl. cuts",
          options.complementarity_cuts()
              ? (std::string(options.complementarity_root_cuts() ? "root" : "")
                 + (options.complementarity_root_cuts() &&
                            options.complementarity_node_cuts()
                        ? " + " : "")
                 + (options.complementarity_node_cuts() ? "node" : "")
                 + (!options.complementarity_root_cuts() &&
                            !options.complementarity_node_cuts()
                        ? "off (separation disabled)" : ", freq 1"))
              : "off");
        // The banner prints before solve() takes the branch, so it shares
        // solve()'s view via resolve_sd_precedence rather than echoing the
        // env state.  (history: docs/solver_options.md)
        //
        // Root aggregation is the ONLY surviving SD cut mechanism: the
        // z-free regime corners plus the dual-aggregated row, appended as
        // permanent model rows at the root (HighsSdRootAggregate).  The
        // lazy/projected separator and its Kelley variant are deleted.
        // HBS_SD_EXACT outranks it where its certificate holds, but that is
        // per-instance STATE decided after this banner -- the firing path
        // prints its own line.  (history: docs/sd_lazy_modes.md)
        std::cout << lg::log_row(
          "Strong duality", resolve_sd_precedence(options).vis_on
                                ? "root aggregation (permanent model rows)"
                                : "off");
        if (options.padm_mode() == 0)
          std::cout << lg::log_row("PADM", "off");
        else
          {
            std::string p(padm);
            p += ", ";
            p += options.padm_penalty() == 0.0
                     ? std::string("scale-aware penalty")
                     : ("penalty " + std::to_string(options.padm_penalty()));
            p += ", " + std::to_string((long long)options.padm_max_iteration())
                 + " iters, ";
            p += options.padm_seed_primal() ? "primal seed" : "dual seed";
            std::cout << lg::log_row("PADM", p);
            std::cout << lg::log_row_cont(
              options.padm_node_freq() == 0
                  ? std::string("root only")
                  : ("nodes every " + std::to_string(options.padm_node_freq())
                     + ", min depth "
                     + std::to_string(options.padm_node_min_depth())));
          }

        // Overrides: HBS_*/HIGHS_*/PADM_* knobs set for this run (HBS_VERBOSE
        // excluded -- it is the -V flag, not a tuning knob).
        std::vector<std::string> knobs;
#if defined(_WIN32)
        for (char** e = _environ; e && *e; ++e)
#elif defined(__APPLE__)
        for (char** e = *_NSGetEnviron(); e && *e; ++e)
#else
        for (char** e = environ; e && *e; ++e)
#endif
          {
            const std::string kv(*e);
            const std::string name = kv.substr(0, kv.find('='));
            if (name == "HBS_VERBOSE") continue;
            if (name.rfind("HBS_", 0) == 0 || name.rfind("HIGHS_", 0) == 0 ||
                name.rfind("PADM_", 0) == 0)
              knobs.push_back(name);
          }
        std::sort(knobs.begin(), knobs.end());
        if (knobs.empty())
          std::cout << lg::log_row("Env knobs", "none (all defaults)");
        else
          {
            std::string joined;
            for (std::size_t i = 0; i < knobs.size(); ++i)
              joined += (i ? ", " : "") + knobs[i];
            std::cout << lg::log_row("Env knobs", joined);
          }
        std::cout << "\n";
      }

    private:

      // ------------------------------------------------------------------
      // Native HiGHS MIP B&B (complementarity branching inside HiGHS)
      // ------------------------------------------------------------------

      void
      run_native_bnb(const Options& options, Real prep_total)
      {
        const Real inf = std::numeric_limits<Real>::infinity();

        // Wall time since process start (constructor + solve so far), for
        // the Timing line of the synthesized reports below -- HiGHS prints
        // no bilevel "Solving report" on those paths, so no other timing
        // reaches the log.
        auto wall_now = [&] {
          return problem_.construction_time() +
                 Real(std::chrono::duration<double>(
                          std::chrono::steady_clock::now() - time_start_)
                          .count());
        };

        // Whether run_mip will actually solve a MIP (complementarity pairs
        // OR integer columns -- the SD-exact path binarizes the leader while
        // dropping the pairs). When ll_presolve fully resolves the lower
        // level (every pair removed -- e.g. glass-sc_50_50: all follower
        // vars duality-fixed, all LL rows dead), model_ is a plain LP and
        // run_mip's HiGHS solve emits an LP report, NOT the bilevel "Solving
        // report" -- so we synthesize one below. Captured BEFORE run_mip,
        // since HiGHS presolve clears pairs.
        const bool solves_as_mip = problem_.model_is_mip();

        // -t bounds TOTAL wall clock: the B&B gets whatever preparation left
        // over.  (history: docs/solver_options.md)
        const Real bnb_budget =
          std::max(Real(0), options.time_limit() - prep_total);
        // The heuristic wall caps must measure against the SAME reduced
        // budget: they subtract the HiGHS MIP timer (which starts after
        // prep) from bnb_time_limit, so leaving the full -t there would let
        // a root-callback heuristic overshoot the wall-clock contract by up
        // to its own cap on prep-heavy runs.
        problem_.set_heuristic_time_budget(bnb_budget);

        MIPSolverExitCode rc = problem_.run_mip(bnb_budget,
                                                       options.branching_rule(),
                                                       options.complementarity_root_cuts(),
                                                       options.complementarity_node_cuts(),
                                                       options.complementarity_cuts());

        switch (rc)
          {
          case MIPSolverExitCode::OPTIMAL:
            status_        = StatusCode::OPTIMAL;
            incumbent_     = problem_.mip_obj_val();
            best_bound_    = problem_.mip_dual_bound();
            nodes_explored_ = Count(problem_.mip_node_count());
            break;
          case MIPSolverExitCode::INFEASIBLE:
          case MIPSolverExitCode::INFEASIBLE_OR_UNBOUNDED:
            status_     = StatusCode::INFEASIBLE;
            incumbent_  = inf;
            best_bound_ = inf;
            break;
          case MIPSolverExitCode::TIME_LIMIT:
            status_     = StatusCode::TIME_LIMIT;
            incumbent_  = problem_.mip_obj_val();
            best_bound_ = problem_.mip_dual_bound();
            nodes_explored_ = Count(problem_.mip_node_count());
            break;
          default:
            status_ = StatusCode::NUMERIC;
            incumbent_  = inf;
            best_bound_ = -inf;
            break;
          }

        // Lower level fully resolved by ll_presolve -> model_ had no
        // complementarity pairs and no integer columns -> run_mip solved a
        // plain LP and HiGHS did NOT print the bilevel "Solving report".
        // Synthesize one (same shape as the empty-HPR case above) so
        // downstream log parsing and the user see a clean Status/objective
        // instead of a bare LP dump.
        if (!solves_as_mip)
          {
            // The MIP dual-bound / node-count accessors are meaningless for a
            // plain-LP solve (return 0 / -1).  At LP optimality the dual bound
            // equals the primal and there are no B&B nodes -- correct the state
            // so the visitor/caller and the report below agree.
            if (status_ == StatusCode::OPTIMAL)
              {
                best_bound_     = incumbent_;
                nodes_explored_ = 0;
              }
            const bool have_obj = status_ == StatusCode::OPTIMAL ||
                                  (status_ == StatusCode::TIME_LIMIT &&
                                   incumbent_ < inf);
            char pbuf[64], dbuf[64], tbuf[64], qbuf[64];
            std::snprintf(pbuf, sizeof(pbuf), "%.12g",
                          have_obj ? double(incumbent_) : double(inf));
            std::snprintf(dbuf, sizeof(dbuf), "%.12g",
                          have_obj ? double(best_bound_) : double(inf));
            std::snprintf(tbuf, sizeof(tbuf), "%.2f", double(wall_now()));
            std::snprintf(qbuf, sizeof(qbuf), "%.2f", double(prep_total));
            std::cout << "\nLower level fully resolved by presolve -> KKT model "
                         "is a plain LP (no complementarity pairs).\n"
                         "\nSolving report\n"
                      << "  Status            " << exit_msg(status_) << "\n"
                      << "  Primal bound      " << pbuf << "\n"
                      << "  Dual bound        " << dbuf << "\n"
                      << "  Gap               "
                      << (status_ == StatusCode::OPTIMAL ? "0%" : "inf") << "\n"
                      << "  Timing            " << tbuf << "\n"
                      << "                    " << qbuf << " (preparation)\n"
                      << "  Nodes             " << (long long)nodes_explored_
                      << "\n";
          }
      }

      // ---- Data ----
      Problem&      problem_;
      StatusCode   status_;
      Real          incumbent_;
      Real          best_bound_;
      Count         nodes_explored_;

      TimePoint    time_start_;
      TimePoint    phase_start_;  //< rolling start of the current prep phase
      Real          kkt_build_secs_ = Real(0);  //< the "reformulation" phase

    }; // class HiGHSBilevelSolver

  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_SOLVER_CCT
