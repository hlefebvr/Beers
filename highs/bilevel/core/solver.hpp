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

      using TimePoint = std::chrono::time_point<std::chrono::system_clock>;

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
        time_start_ = std::chrono::system_clock::now();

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
        phase_start_ = std::chrono::system_clock::now();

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
          Real(std::chrono::duration<double>(std::chrono::system_clock::now()
                                             - time_start_).count());
        problem_.publish_prep_time(prep_total, std::move(prep_phases));

        run_native_bnb(options, prep_total);
      }

    private:

      // ------------------------------------------------------------------
      // -R / lazy-SD precedence -- the SINGLE source of truth shared by
      // solve()'s branch selection and print_config_banner's display (the
      // two used to be hand-synced copies).  HBS_SD_EXACT outranks both,
      // but its certificate is per-instance runtime state
      // (problem_.sd_exact_mode(), decided after the banner prints), so it
      // stays a Problem query at the use sites; everything an options/env
      // read can decide lives here.
      // ------------------------------------------------------------------
      struct SdPrecedence
      {
        bool vis_on;       //< -R requested (add_initial_vis)
        int  lazy_mode;    //< HBS_LAZY_SD mode value (default 1)
        bool lazy_env_on;  //< lazy_mode != 0
        bool lazy_active;  //< lazy separator actually runs: env on AND not
                           //  superseded by -R's static block
      };

      static SdPrecedence
      resolve_sd_precedence(const Options& options)
      {
        SdPrecedence p;
        p.vis_on = options.add_initial_vis();
        // Mode knob; non-numeric values (e.g. "on") keep the default instead
        // of atoi'ing to 0 and silently disabling a default-on feature.
        p.lazy_mode =
            ::highs::bilevel::util::hbs_env_int("HBS_LAZY_SD", 1);
        p.lazy_env_on = p.lazy_mode != 0;
        p.lazy_active = p.lazy_env_on && !p.vis_on;  // -R supersedes lazy SD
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
        const auto now = std::chrono::system_clock::now();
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
        problem_.configure(options.threads(), /*main model output=*/true);

        // KKT build + UL/LL presolve + complementarity registration +
        // thread-scheduler setup.
        stamp_phase(prep_phases, "reformulation");

        // Pre-solve structure info: per-level dimensions + variable types (as
        // relaxed in the solved reformulation), then leader<->follower coupling
        // stats + the implied-binary interdiction detector. LP-LP relaxes both
        // levels; MIP-LP keeps the upper level integer.
        {
          const bool lp_lp =
            problem_.relaxation_mode() == RelaxationMode::LP_LP;
          problem_.instance_data().report_structure(
              /*ul_relaxed=*/lp_lp, /*ll_relaxed=*/true,
              /*budget_polytope_integral=*/problem_.leader_binarization_certified());
        }

        // Upper-level presolve report: pure-leader dominated-column fixings.
        problem_.ul_presolve().print_report();

        // Lower-level presolve report (C4): duality fixings, dead/forced
        // rows, bound releases, lambda pins, pairs removed (Delta k),
        // committed lambda ubs, FBBT rounds and wall time.  One quiet line
        // when nothing fired, the full block otherwise.
        problem_.ll_presolve().print_report();

        // Slater-type dual bounds (HBS_SLATER=1 report only, =apply
        // tightens the dual column upper bounds, =row additionally adds the
        // aggregate certificate row for node-local propagation tightening).
        // Must run after configure() so the aux LP solves use the
        // initialized thread scheduler.
        if (const char* sl = std::getenv("HBS_SLATER"))
          {
            const std::string s(sl);
            problem_.compute_slater_dual_bounds(s == "apply" || s == "row",
                                                 s == "row",
                                                 options.threads());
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
          std::cout << "\n-R (add_initial_vis) skipped: HBS_SD_EXACT's "
                       "persistent row already supersedes it, and combining "
                       "them produced a wrong Infeasible verdict when tried.\n";
        else if (sd.vis_on)
          {
            // HBS_R_BOXBOUNDS builds every overestimator from committed
            // column bounds, so no bound LP is solved and the separation
            // model (an HPR build + presolve) would be pure setup cost.
            if (!Problem::r_box_bounds()) problem_.setup_separation_model();
            // COVERAGE GATE, before a single column or row is created: one
            // link without a facet leaves its z free above and makes lin_sd
            // vacuous for EVERY link, so the whole block is then pure cost.
            // Corners are computed once here and reused by the builders.
            problem_.prepare_sd_corners(options.initial_lambda_bounds(),
                                        options.threads());
            const auto bad =
              problem_.first_uncovered_sd_link(options.initial_lambda_bounds());
            if (bad >= 0)
              {
                std::cout << "\n-R block skipped: link " << (long long) bad
                          << " has no overestimator, which makes lin_sd "
                             "vacuous for every link (an incomplete sum is "
                             "not a valid inequality, so the term cannot "
                             "just be dropped).\n\n";
              }
            else
              {
            // HBS_SD_AGGREGATE: 0 = keep the static block; 1 (default) =
            // replace it by its dual-aggregated rows once built, derived
            // pre-presolve on an aux copy (aggregate_and_drop_sd_block);
            // 2 = root-aggregation mode -- NOTHING is built here, only the
            // mapped SD template is installed as bookkeeping, and the
            // z-block is rebuilt in presolved space at the MIP root, solved
            // warm from the root basis and replaced by pooled cuts
            // (HighsSdRootAggregate).  Mode 2 pays presolve and the
            // root-scale LP once instead of twice.
            static const int agg_mode = (int)::highs::bilevel::util::
              hbs_env_num("HBS_SD_AGGREGATE", 1);
            if (agg_mode == 2)
              {
                problem_.setup_sd_aggregate_root_template();
                std::cout << "\n";
              }
            else
              {
            const bool aggregate = agg_mode != 0;
            const auto gate_mark = problem_.model_dims();
            const Index gate_first_row = gate_mark.first;
            const Index gate_first_col = gate_mark.second;

            problem_.add_linearized_sd();
            Count foes = problem_.add_initial_first_overestimators(
              options.initial_lambda_bounds(), options.threads());
            std::cout << "\nAdded " << foes
                      << " initial first overestimators.\n";
            Count soes = 0;
            if (!options.initial_lambda_bounds() && !options.first_mccormick_only())
              {
                soes = problem_.add_initial_second_overestimators();
                std::cout << "Added " << soes
                          << " initial second overestimators.\n";
              }
            // HBS_R_COMPL_OES: complementarity-substituted overestimators of
            // the SAME z_p -- estimators of one term, so they stack with the
            // two above.  =1 adds all facets; =2 only those cutting the root
            // LP point.  The identical substitution in the LAZY separator
            // stays gated on an open soundness question (see add_compl_oes_to).
            // (rationale + measurements: docs/sd_lazy_modes.md)
            if (Problem::r_compl_oes() == 1)
              {
                Count coes = problem_.add_initial_compl_overestimators();
                std::cout << "Added " << coes
                          << " initial complementarity overestimators";
                if (problem_.compl_dominated() > 0)
                  std::cout << " (" << (long long) problem_.compl_dominated()
                            << " skipped as dominated by the classic facet)";
                std::cout << ".\n";
              }
            else if (Problem::r_compl_oes() == 2)
              {
                Count coes = problem_.add_compl_oes_lazy(options.threads(), options.time_limit());
                std::cout << "Added " << coes
                          << " violated complementarity overestimators.\n";
              }
            // =3: keep the root bound, throw the block away -- one LP, one
            // dual-aggregated row (see aggregate_and_drop_sd_block).
            // =4: as =3, and then arm the z-free lazy separator on the
            // block-free model -- the root bound the block proves, kept in one
            // row, plus in-tree re-derivation, with no free z column anywhere.
            // =8: PARTIAL aggregation -- keep the top-K links in extended
            // form, aggregate the rest into lin_sd.  K from HBS_R_PARTIAL_K
            // (absolute) or HBS_R_PARTIAL_FRAC (share of links, default 0.1).
            if (aggregate)
              {
                // A small slice of the solve's own time limit: this LP is pure
                // setup, outside the -t accounting, and its median cost is
                // 0.01 s but exceeds 5 s on 15 of the 270 curated instances --
                // where it returns nothing and the block is simply kept.
                const Real agg_budget = Real(::highs::bilevel::util::hbs_env_num(
                    "HBS_SD_AGGREGATE_LP_FRAC", 0.01)) * options.time_limit();
                problem_.aggregate_and_drop_sd_block(
                    gate_first_row, gate_first_col, agg_budget);
              }
            std::cout << "\n";
              }
              }
          }
        // Lazy SD is ON BY DEFAULT (HBS_LAZY_SD=0 opts out; =2/3 select the
        // A/B variants).  Skipped entirely when HBS_SD_EXACT fired: the
        // exact persistent row provides the same guarantee for binary
        // leaves, and running BOTH once produced a wrong "proven optimal"
        // bound -- do not combine them.
        // (rationale + measurements: docs/sd_lazy_modes.md)
        else if (!problem_.sd_exact_mode() && sd.lazy_env_on)
          {
            // Lazy-SD modes (full catalog, measurements + the mode-6
            // post-mortem: docs/sd_lazy_modes.md):
            //  =1/=4/other nonzero (DEFAULT) mapped template: the column-list
            //     template is pushed through the affine postsolve map after
            //     every presolve round -- in-tree separation with presolve
            //     ON, no carrier rows, no fill-in.
            //  =2 root-Kelley: SD cuts derived pre-presolve as model rows,
            //     no in-tree re-derivation.
            //  =3 row-carried template: protected free carrier rows
            //     (presolve fill-in; superseded by the mapped default).
            //  =5 removed (unmapped baseline); falls through to the default.
            //  =6 z-persistent scaffold: MEASURED DEAD 2026-08-03; kept as a
            //     labelled negative result, not a tuning knob.
            if (sd.lazy_mode == 2)
              problem_.add_root_sd_cuts_kelley();
            else if (sd.lazy_mode == 6)
              problem_.setup_lazy_sd();
            else
              problem_.setup_lazy_sd_projected(sd.lazy_mode == 3 ? 3 : 4);
            // Root intersection cuts stay OFF by default so the SD separator
            // is measured in isolation; HBS_LAZY_SD_ROOTCUTS=1 re-enables.
            // (rationale: docs/sd_lazy_modes.md)
            lazy_sd_root_cuts_ = ::highs::bilevel::util::hbs_env_on(
                "HBS_LAZY_SD_ROOTCUTS", false);
          }

        // One line covering BOTH cut paths above: max-lambda OBBT LPs
        // avoided because derive_and_apply_lambda_bounds() already had a
        // closed-form bound.  Reported here so the DEFAULT lazy-SD path
        // shows it too, not just -R.
        if (problem_.lambda_obbt_skipped() > 0)
          std::cout << "Skipped " << (long long) problem_.lambda_obbt_skipped()
                    << " max-lambda OBBT LPs of "
                    << (long long) problem_.lambda_derived_count()
                    << " rows with a closed-form lambda bound.\n\n";

        // Slater dual bounds + initial VIs / lazy-SD / auto-SD-probe setup
        // (whichever of the branches above ran).
        stamp_phase(prep_phases, "cut setup");

        // Strategy-value root cuts: strict structural detection (consensus
        // interdiction), then a Kelley closure of value-function minorants
        // -- valid at every bilevel-feasible point.  No-op on non-matching
        // instances; HBS_STRATCUTS=0 disables.
        {
          if (::highs::bilevel::util::hbs_env_on("HBS_STRATCUTS", true))
            problem_.add_strategy_value_root_cuts(options.time_limit(),
                                                  options.threads());
        }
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
          padm_opts.verbose         = options.verbose();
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
      // Grouped run-configuration banner (Model / Search / Cuts / Heuristics
      // / Overrides). Static and problem-free on purpose: the app prints it
      // BEFORE the instance load, so a multi-minute MPS/aux parse on a large
      // instance is not indistinguishable from a hang (no output at all
      // until SIGKILL). Everything below it in the log (structure report,
      // presolve, tree, solving report) comes from HiGHS internals.
      // ------------------------------------------------------------------
      static void
      print_config_banner(const Options& options, RelaxationMode relaxation)
      {
        std::cout << "\n" << algorithm_info() << "\n" << copyright() << "\n\n";

        // setw must exceed the longest label ("Leader branching", 16) or that
        // row prints with no separating space before its value.
        auto row = [](const std::string& label, const std::string& value) {
          std::cout << "  " << std::left << std::setw(17) << label << value
                    << "\n";
        };
        auto onoff = [](bool on, bool root, bool node) -> std::string {
          if (!on) return "off";
          return std::string("on  (root: ") + (root ? "on" : "off")
                 + ", node: " + (node ? "on" : "off") + ")";
        };
        auto env_on = [](const char* n, bool def) {
          return ::highs::bilevel::util::hbs_env_on(n, def);
        };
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

        std::cout << "Model\n";
        row("Relaxation", relaxation == RelaxationMode::LP_LP
                              ? "lp-lp"
                              : "mip-lp");
        row("Time limit", std::to_string((long long)options.time_limit()) + " s");

        std::cout << "Search\n";
        row("Threads", std::to_string((long long)options.threads()));
        row("Branching", branching);
        // Mirrors HighsMipSolverData::restartAllowed(): pure-pair models
        // suppress ALL restarts (a rebuild discards the basis lineage every
        // pair rule depends on); if HBS_SD_EXACT's certificate fires it
        // binarizes the leader and drops the pairs, so restarts run stock.
        // (measurements: docs/restart_policy.md)
        if (relaxation == RelaxationMode::LP_LP)
          row("Restarts", "off (pure-pair; stock if SD-exact binarizes)");

        std::cout << "Cuts\n";
        row("Complementarity",
            options.complementarity_cuts()
                ? onoff(true, options.complementarity_root_cuts(),
                        options.complementarity_node_cuts())
                      + "  freq 1"
                : "off");
        // -R and the lazy SD separator are MUTUALLY EXCLUSIVE branches in
        // solve().  The banner prints before the branch is chosen, so it
        // shares solve()'s precedence via resolve_sd_precedence rather than
        // echoing the env state.  (history: docs/solver_options.md)
        const SdPrecedence sd = resolve_sd_precedence(options);
        const bool vis_on = sd.vis_on;
        const bool sd_env = sd.lazy_env_on;
        const bool sd_on  = sd.lazy_active;      // -R supersedes the lazy path
        row("Strong duality",
            !sd_env  ? "off"
            : vis_on ? "off (superseded by -R's static block)"
                     : onoff(true, env_on("HBS_LAZY_SD_ROOTCUTS", false),
                             env_on("HIGHS_SD_PROJ_NODE", true)));
        const bool sd_cut_on = env_on("HBS_SD_CUT", false);
        row("SD analytic M",
            !sd_cut_on ? "off"
            : sd_on    ? "on (inter-fire fingerprint only)"
            : vis_on   ? "on (no-op: -R supersedes the lazy SD path)"
                       : "on (no-op: HBS_LAZY_SD off)");
        // HBS_SD_EXACT outranks BOTH of the above where its certificate
        // holds.  Certification is per-instance and decided after this
        // banner, so name the precedence rather than the outcome.
        row("SD exact row",
            env_on("HBS_SD_EXACT", true)
                ? (vis_on ? "on (if certified: supersedes -R, binarize leader,"
                            " drop complementarity)"
                          : "on (if certified: binarize leader, drop complementarity)")
                : "off");
        row("Initial VIs",
            vis_on
                ? (options.first_mccormick_only()  ? "on (first McCormick only)"
                   : options.initial_lambda_bounds() ? "on (initial lambda bounds)"
                   : Problem::r_box_bounds()
                       ? (Problem::r_compl_oes() == 1
                              ? "on (-R, box bounds, + compl overestimators)"
                          : Problem::r_compl_oes() == 2
                              ? "on (-R, box bounds, + violated compl overestimators)"
                              : "on (-R, box bounds, no OBBT sweep)")
                       : "on (-R, OBBT bound sweep)")
                : "off");

        std::cout << "Heuristics\n";
        row("PADM mode", padm);
        if (options.padm_mode() != 0)
          {
            row("PADM penalty", options.padm_penalty() == 0.0
                                    ? std::string("scale-aware default")
                                    : std::to_string(options.padm_penalty()));
            row("PADM max iters",
                std::to_string((long long)options.padm_max_iteration()));
            row("PADM seed", options.padm_seed_primal() ? "primal" : "dual");
            row("PADM node freq",
                options.padm_node_freq() == 0
                    ? std::string("root only")
                    : ("every " + std::to_string(options.padm_node_freq())
                       + " nodes, min depth "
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
        std::cout << "Overrides\n";
        if (knobs.empty())
          row("Env knobs", "none (all defaults)");
        else
          {
            std::string joined;
            for (std::size_t i = 0; i < knobs.size(); ++i)
              joined += (i ? ", " : "") + knobs[i];
            row("Env knobs", joined);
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
                          std::chrono::system_clock::now() - time_start_)
                          .count());
        };

        // A bound LP over the primal HPR proved the HPR empty during the -R /
        // McCormick construction.  The HPR relaxes the bilevel-feasible set,
        // so an empty HPR means the bilevel instance itself is infeasible --
        // report it directly instead of running a doomed B&B (which would
        // reach the same verdict, only much later or not at all).
        if (problem_.separation_infeasible())
          {
            status_     = StatusCode::INFEASIBLE;
            incumbent_  = inf;
            best_bound_ = inf;
            // The normal solve summary is HiGHS's own "Solving report",
            // printed inside run_mip -- which we deliberately skip here. Emit
            // a minimal report in the SAME shape so downstream log parsing
            // (and the user) see a clean "Status Infeasible", not a missing
            // report that reads as a crash. Mirrors the fields HiGHS prints
            // for an infeasible model (Status/Primal/Dual/Gap/Nodes).
            char tbuf[64];
            std::snprintf(tbuf, sizeof(tbuf), "%.2f", double(wall_now()));
            std::cout << "\nHigh-point relaxation is empty during initial VI "
                         "construction -> bilevel instance is infeasible.\n"
                         "\nSolving report\n"
                         "  Status            Infeasible\n"
                         "  Primal bound      inf\n"
                         "  Dual bound        inf\n"
                         "  Gap               inf\n"
                         "  Timing            " << tbuf << "\n"
                         "                    " << tbuf << " (preparation)\n"
                         "  Nodes             0\n";
            return;
          }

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
                                                       options.complementarity_root_cuts()
                                                         || lazy_sd_root_cuts_,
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
      // Force root intersection-cut separation on; set only by
      // HBS_LAZY_SD_ROOTCUTS.
      bool          lazy_sd_root_cuts_ = false;
      Real          incumbent_;
      Real          best_bound_;
      Count         nodes_explored_;

      TimePoint    time_start_;
      TimePoint    phase_start_;  //< rolling start of the current prep phase

    }; // class HiGHSBilevelSolver

  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_SOLVER_CCT
