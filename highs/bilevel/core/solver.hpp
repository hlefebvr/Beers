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
#else
#include <unistd.h>   // environ, for the env-knob report in solve()
#endif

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
     * (LLPresolve, highs/bilevel/core/ll_presolve.hpp; spec in
     * highs/bilevel/docs/ll_presolve_spec.md) reduces the bilevel instance:
     *
     *  - C1.a duality fixing: a follower variable whose (maximize-convention)
     *    objective coefficient strictly prefers one bound while all of its
     *    '<='-form LL row coefficients make that move feasibility-safe sits
     *    at that bound at EVERY follower optimum, for every leader decision
     *    -- its bounds are pinned (lb = ub) and both of its bound pairs are
     *    skipped.  Zero-coefficient variables are never fixed (optimistic
     *    tie: the leader may prefer a non-bound optimum).
     *  - C1.b fixpoint interval FBBT over the LL rows (scratch boxes only):
     *    dead rows (never binding -> lambda := 0, row pair skipped), forced
     *    rows (always binding -> sense flipped to '=', free dual, no pair),
     *    and bound releases (a follower bound that can never be active ->
     *    its mu := 0, bound pair skipped; the bound itself is NOT moved).
     *  - C1.c elastic chain: interval FBBT on the KKT stationarity system
     *    with the C1.b releases applied; a lambda pinned to a positive value
     *    means its row binds at every KKT point (sense flipped to '='), a
     *    lambda pinned at 0 is treated like a dead row.
     *  - C3 lambda-ub FBBT: after the dual columns exist, the same
     *    stationarity FBBT derives finite lambda/mu upper bounds that are
     *    committed onto the KKT model (master-valid implied bounds; they
     *    feed the McCormick/OBBT/SD/Balas machinery).
     *
     * REGIME RULE: every certificate uses only follower rows + variable
     * boxes (leader integrality relaxed) -- leader ROWS are never imported
     * into a follower deduction (Kleinert/Manns/Schmidt/Weninger, EJCO 2021,
     * Fig. 1 catch).  Reductions are applied by bound pinning and
     * pair-registration skipping only; InstanceData is never structurally
     * shrunk, so no bilevel postsolve exists or is needed.
     *
     * Env gates: HBS_LL_PRESOLVE (master, default on; "off"/"0" disables),
     * sub-gates HBS_LL_DUALITY_FIX / HBS_LL_DEADROWS / HBS_LL_ELASTIC, and
     * HBS_LAMBDA_FBBT for C3 (independent of the master gate, default on).
     * A stats block ("Lower-level presolve") is printed next to the
     * "Bilevel structure" report after build_model().
     */
    class HiGHSBilevelSolver
    {
    public:
      using Problem = KktReformulation;
      using Options = core::Options<double, int>;

      using Real    = typename Problem::Real;
      using Index   = typename Problem::Index;
      using Count   = typename Problem::Count;

      using RealVector  = typename Problem::RealVector;
      using IndexVector = typename Problem::IndexVector;

      using TimePoint    = std::chrono::time_point<std::chrono::system_clock>;
      using TimeDuration = std::chrono::duration<Real>;

      explicit HiGHSBilevelSolver(Problem& problem)
        : problem_(problem)
        , status_(StatusCode::INPROGRESS)
        , incumbent_(std::numeric_limits<Real>::infinity())
        , best_bound_(-std::numeric_limits<Real>::infinity())
        , nodes_explored_(0)
        , solution_time_(0.0)
        , total_time_(0.0)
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
        auto phase_start = std::chrono::system_clock::now();
        auto stamp_phase = [&](const char* label) {
          const auto now = std::chrono::system_clock::now();
          prep_phases.emplace_back(
              label,
              Real(std::chrono::duration<double>(now - phase_start).count()));
          phase_start = now;
        };

        // Report the full configuration before solving so every log is
        // self-contained for later re-evaluation. Grouped by concern
        // (Model / Search / Cuts / Heuristics / Overrides) for readability.
        print_config_banner(options);

        // Build the LP model: HPR + dual lower level
        problem_.build_model();
        // Register complementarity conditions (column- and row-based) with
        // HiGHS for native complementarity branching.
        problem_.add_complementarity_slacks();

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
        stamp_phase("reformulation");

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

        const int lz_mode = [] {
          const char* lz = std::getenv("HBS_LAZY_SD");
          return lz ? std::atoi(lz) : 1;  // default ON
        }();

        // Optionally strengthen the LP relaxation with a linearized SD cut
        // and initial McCormick overestimators.
        //
        // Skipped when HBS_SD_EXACT fired: add_linearized_sd()'s z/lin_sd
        // machinery is built for the complementarity-registered model and
        // was found (empirically, the same way as the HBS_LAZY_SD
        // interaction above) to produce a wrong "Infeasible" verdict on a
        // real inter-fire instance with a known true optimum when combined
        // with the exact SD row + dropped complementarity. The exact row
        // already supersedes what -R would add here.
        if (options.add_initial_vis() && problem_.sd_exact_mode())
          std::cout << "\n-R (add_initial_vis) skipped: HBS_SD_EXACT's "
                       "persistent row already supersedes it, and combining "
                       "them produced a wrong Infeasible verdict when tried.\n";
        else if (options.add_initial_vis())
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
            // HBS_R_COMPL_OES=1 (default OFF): the complementarity-substituted
            // overestimators of the SAME z_p. Estimators of one term, not a
            // rival partition, so they stack with the two above rather than
            // needing their own lin_sd row. Default off because the identical
            // substitution in the lazy separator is still gated on an open
            // soundness question, and a static row cannot be retracted the way
            // a lazy cut can.
            // =2 adds only the facets that cut the root LP point (Kelley
            // loop on a plain-LP side copy), which is the direct answer to
            // what made =1 lose: there, all 2*m_C facets ride in every node
            // LP and the measurements said they are dominated at the points
            // actually visited.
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
            std::cout << "\n";
              }
          }
        // Auto-SD probe (HBS_AUTO_R, OPT-IN / default 0; 1 = seed the
        // projected z-free SD cut, 2 = full static -R block, 3 = lazy
        // scaffold — lin_sd + z + product links, McCormick facets separated
        // on demand with live bounds): on a plain-LP side copy, measure the
        // SD root lift; if it crosses
        // HBS_AUTO_R_LIFT (0.75, relative to |root bound|), apply the SD
        // machinery and enable root intersection-cut separation.  Probe
        // side-LPs are time-capped (2% of TL, >= 2s): a capped probe
        // declines to fire.
        //
        // DEFAULT OFF by measurement (2026-07-05 A/B, interdiction+mixed,
        // TL 30, both arms with strategy-value root cuts): mode 1 lost
        // (105 vs 107 solved, +51% time); mode 2 with the 0.75 gate tied on
        // solved (107=107) but +53% time with 4 losses / 1 win -- it fires
        // reliably only on the general20-30-10-* subfamily and the probe
        // overhead plus mis-fires on xuLarge sink the aggregate.  The
        // machinery stays as an opt-in knob (and the seeded-cuts channel
        // is infrastructure for dynamic re-emission); the standing verdict
        // is that SD cuts do not pay as an automatic default in HBS.
        // Explicit -R keeps its classic behavior and skips the probe.
        // Lazy SD is ON BY DEFAULT (user decision 2026-07-16, ahead of the
        // full-collection sweep): the mapped template + gap-triggered
        // refinement + dry-out combination is transformative on
        // SD-bound-critical families (clique: unsolvable -> node-0
        // seconds), at-or-near default elsewhere, with the known worst
        // case capped by the dry-out (xuLarge +26%, sweep to tune).
        // HBS_LAZY_SD=0 opts out; =2/3 select the A/B variants.
        //
        // Skipped entirely when HBS_SD_EXACT fired (problem_.sd_exact_mode()):
        // the exact persistent SD row it added already provides the same
        // guarantee for binary leaves, so the lazy separator is redundant --
        // and empirically, running BOTH together produced a wrong (too
        // high) "proven optimal" bound on a real inter-fire instance
        // (verified against the independently-established true optimum),
        // most likely from the two mechanisms tightening the same h_v/p
        // dual columns via different, interacting bound-setting paths.
        // Root-caused only as far as "don't combine them"; not worth
        // chasing further since HBS_SD_EXACT's own row makes it unneeded.
        else if (!problem_.sd_exact_mode() && lz_mode != 0)
          {
            // Lazy-SD variants (measured 2026-07-15 per family).  The
            // DEFAULT (=1, =4, any other nonzero) is the mapped template:
            // the original column-list template is pushed through the
            // affine postsolve map after every presolve round -- in-tree
            // separation with presolve ON, no carrier rows, no fill-in;
            // at-or-near best-known on every measured family.  A/B modes:
            //  =2 root-Kelley: SD cuts derived pre-presolve as model rows,
            //     presolve ON, no in-tree re-derivation.
            //  =3 row-carried template: protected free carrier rows (cause
            //     presolve fill-in, xuLarge 2.7x -- superseded by mapped).
            // A mode =5 built the SAME column-list template as the default but
            // skipped the postsolve remap, so it forced presolve+restarts off
            // for the whole solve.  It was the baseline the remap was measured
            // against, never a configuration worth shipping, and it is gone;
            // =5 now falls through to the mapped default.
            // NOTE a root gate ("skip SD if root-slack") was considered and
            // REJECTED: hp1/K5030 are root-slack under presolve yet won via
            // 30/37 in-tree node cuts; if slack-instance overhead ever
            // matters, add a dry-out counter (stop separating after N calls
            // with the TRUE bilinear gap non-violated), not a root gate.
            //  =6 z-persistent scaffold: the lin_sd row + z_p columns +
            //     registered product links, with NO static overestimator
            //     rows -- HighsProductMcCormickCuts separates the violated
            //     McCormick facets on demand. The motivation was that this
            //     is per-link stronger than the z-free modes, which pick only
            //     the single pointwise-tightest estimator per link, fold it
            //     into ONE aggregate row, and discard it next round: here
            //     both facets of every violated link would enter the pool and
            //     accumulate.
            //
            //     MEASURED DEAD (2026-08-03, 13 instances x 4 dynamism
            //     thresholds, lp-lp, TL 120, -j 1). Objectives always matched
            //     the default arm, so it is sound -- and uniformly worthless.
            //     Two independent reasons, either one fatal:
            //
            //     (a) It cannot survive presolve. remapProductTriples admits
            //         only a PURE RENAMING of z_col/u_col/every expression
            //         column, because a triple asserts the nonlinear identity
            //         z = u*(a'x) and no affine rewrite preserves that. The
            //         z_p are free continuous columns sitting in one row, so
            //         presolve substitutes them away immediately: measured
            //         0/857 triples surviving on normalClique50-70-3, at
            //         every restart generation. Both consumers (propagation
            //         and the separator) then refuse for the whole solve, so
            //         mode 6 adds 857 columns plus a vacuous row and gets
            //         nothing back -- dual bound pinned at 0 where the
            //         default closes the instance at node 0.
            //
            //     (b) Even with presolve off, where the links do survive and
            //         facets do get emitted (41 on that instance), the bound
            //         still does not move. lin_sd is base + sum_p z_p >= 0
            //         with every z_p free ABOVE, so it is vacuous until EVERY
            //         link carries a finite upper facet; short of that the LP
            //         simply reallocates the needed slack into whichever z_p
            //         still has a loose envelope, and no individual McCormick
            //         facet reads as violated. Raising the per-call cut limit
            //         from 10 to 5000 changed nothing (still 41 facets) --
            //         it is not a separation-throughput problem. Covering all
            //         m_C links up front is exactly what -R already does.
            //
            //     So HIGHS_PRODUCT_CUT_DYN could not be gated on measurement
            //     here: with presolve on, zero facets are emitted at 1e4,
            //     1e5, 1e6 and 1e8 alike, so the threshold is unobservable.
            //     Its 1e5 default remains justified only by the -R +
            //     HBS_PRODUCT_PROP=1 hang it was tuned on.
            //     Kept as a labelled negative result, not a tuning knob.
            if (lz_mode == 2)
              problem_.add_root_sd_cuts_kelley();
            else if (lz_mode == 6)
              problem_.setup_lazy_sd();
            else
              problem_.setup_lazy_sd_projected(lz_mode == 3 ? 3 : 4);
            // Root intersection cuts synergize with SD in principle, but
            // they also fill the pool and dominate the runtime on this
            // family -- keep them OFF by default so the SD separator is
            // measured in isolation; HBS_LAZY_SD_ROOTCUTS=1 re-enables.
            const char* rc = std::getenv("HBS_LAZY_SD_ROOTCUTS");
            auto_root_cuts_ = rc && std::atoi(rc) != 0;
          }
        else
          {
            const char* ar = std::getenv("HBS_AUTO_R");
            const int mode = ar ? std::atoi(ar) : 0;
            if (mode > 0)
              {
                const char* lf = std::getenv("HBS_AUTO_R_LIFT");
                const Real lift = lf ? (Real)std::atof(lf) : Real(0.75);
                const Real cap =
                  std::max(Real(2.0), Real(0.02) * options.time_limit());
                auto_root_cuts_ =
                  problem_.auto_sd_probe_and_seed(options.threads(), lift,
                                                   mode, cap);
              }
          }

        // One line covering BOTH cut paths above: the max-lambda OBBT LPs
        // avoided because derive_and_apply_lambda_bounds() already had a
        // closed-form bound for the row. Reported here rather than inside the
        // -R branch because the skip also fires in the lazy-SD path
        // (setup_lazy_sd_projected's link_u_ub), which is the DEFAULT -- so
        // reporting only under -R hid it on the common configuration.
        if (problem_.lambda_obbt_skipped() > 0)
          std::cout << "Skipped " << (long long) problem_.lambda_obbt_skipped()
                    << " max-lambda OBBT LPs of "
                    << (long long) problem_.lambda_derived_count()
                    << " rows with a closed-form lambda bound.\n\n";

        // Slater dual bounds + initial VIs / lazy-SD / auto-SD-probe setup
        // (whichever of the branches above ran).
        stamp_phase("cut setup");

        // Family-structural strategy-value root cuts (tree/forest
        // consensus interdiction, the bound-tied-at-0 family): strict
        // structural detection, then a Kelley closure of linear minorants
        // of the follower value function -- valid at every bilevel-feasible
        // point.  No-op on non-matching instances.  HBS_STRATCUTS=0
        // disables.
        {
          const char* sc = std::getenv("HBS_STRATCUTS");
          if (!sc || std::atoi(sc) != 0)
            strategy_root_cuts_ =
              problem_.add_strategy_value_root_cuts(options.time_limit(),
                                                     options.threads());
        }
        // Kelley closure with real LP solves, capped at
        // min(30, max(5, 0.1*TL)) seconds -- the largest single uncounted
        // block before this timing existed.
        stamp_phase("strategy-value root cuts");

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
          padm_opts.local_improve   = options.padm_local_improve();
          padm_opts.node_freq       = options.padm_node_freq();
          padm_opts.node_min_depth  = options.padm_node_min_depth();
          padm_opts.node_pattern    = options.padm_node_pattern();
          problem_.setup_root_heuristics(padm_opts);
        }
        stamp_phase("heuristic setup");

        // Publish the collected preparation times onto the B&B model (the
        // total is re-measured from time_start_ so the report figure also
        // covers whatever fell between the stamps).
        const Real prep_total =
          problem_.construction_time() +
          Real(std::chrono::duration<double>(std::chrono::system_clock::now()
                                             - time_start_).count());
        problem_.publish_prep_time(prep_total, std::move(prep_phases));

        run_native_bnb(options, prep_total);

        time_end_    = std::chrono::system_clock::now();
        total_time_  = time_end_ - time_start_;
        solution_time_ = total_time_;
      }

      // ---- Result accessors (embedding API) ----

      StatusCode status_code()         const { return status_; }
      Real        incumbent()           const { return incumbent_; }
      Real        best_bound()          const { return best_bound_; }
      Count       nodes_explored()      const { return nodes_explored_; }
      Count       strategy_root_cuts()  const { return strategy_root_cuts_; }
      TimeDuration total_time()        const { return total_time_; }
      TimeDuration solution_time()     const { return solution_time_; }
      const RealVector& solution()     const { return best_solution_; }
      Problem& problem()                      { return problem_; }
      const Problem& problem()          const { return problem_; }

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

      std::string algorithm_info() const
      {
        return "HiGHS Bilevel Solver " + version()
          + " using " + problem_.version() + ".";
      }

    private:

      // ------------------------------------------------------------------
      // Grouped run-configuration banner (Model / Search / Cuts / Heuristics
      // / Overrides). The solver's only user-facing output; everything below
      // (presolve, tree, solving report) comes from HiGHS internals.
      // ------------------------------------------------------------------
      void
      print_config_banner(const Options& options) const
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
          const char* v = std::getenv(n);
          return v ? std::atoi(v) != 0 : def;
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
        row("Relaxation", problem_.relaxation_mode() == RelaxationMode::LP_LP
                              ? "lp-lp"
                              : "mip-lp");
        row("Time limit", std::to_string((long long)options.time_limit()) + " s");

        std::cout << "Search\n";
        row("Threads", std::to_string((long long)options.threads()));
        row("Branching", branching);

        std::cout << "Cuts\n";
        row("Complementarity",
            options.complementarity_cuts()
                ? onoff(true, options.complementarity_root_cuts(),
                        options.complementarity_node_cuts())
                      + "  freq 1"
                : "off");
        // -R and the lazy SD separator are MUTUALLY EXCLUSIVE branches in
        // solve(): with -R no SD template is installed, so HighsSdProjectedCuts
        // (all three slicing channels and the OBBT refiner) never fires --
        // verified by a -R run emitting zero sd-proj/sd-remap lines.  This
        // banner used to read HBS_LAZY_SD alone and printed
        // "Strong duality on (root: off, node: on)" on every -R run, which is
        // simply false: it is the env state, not what runs.  The banner is
        // printed before the branch is chosen, so it cannot observe the
        // outcome -- it has to reproduce the same precedence here.
        const bool vis_on = options.add_initial_vis();
        const bool sd_env = env_on("HBS_LAZY_SD", true);
        const bool sd_on  = sd_env && !vis_on;   // -R supersedes the lazy path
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
        // HBS_SD_EXACT outranks BOTH of the above where its certificate holds:
        // solve() skips -R entirely and prints a line saying so. Whether it
        // fires is a per-instance structural question decided after this
        // banner, so name the precedence rather than implying the block below
        // is what will run.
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
        // over.  (Before 2026-08 the full -t went to the B&B and prep time
        // came on top, so time-limited runs overshot by the prep cost.)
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
                                                         || auto_root_cuts_,
                                                       options.complementarity_node_cuts(),
                                                       options.complementarity_cuts());

        switch (rc)
          {
          case MIPSolverExitCode::OPTIMAL:
            status_        = StatusCode::OPTIMAL;
            incumbent_     = problem_.mip_obj_val();
            best_bound_    = problem_.mip_dual_bound();
            nodes_explored_ = Count(problem_.mip_node_count());
            best_solution_ = problem_.mip_solution();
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
            if (incumbent_ < inf)
              best_solution_ = problem_.mip_solution();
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
      // Auto-SD probe fired: force root intersection-cut separation on.
      bool          auto_root_cuts_ = false;
      // Strategy-value root cuts added to the model before the B&B
      // (bilevel-side; not part of the MIP separator statistics).
      Count         strategy_root_cuts_ = 0;
      Real          incumbent_;
      Real          best_bound_;
      Count         nodes_explored_;
      RealVector   best_solution_;

      TimePoint    time_start_;
      TimePoint    time_end_;
      TimeDuration total_time_;
      TimeDuration solution_time_;

    }; // class HiGHSBilevelSolver

  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_SOLVER_CCT
