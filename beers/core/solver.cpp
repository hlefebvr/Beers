// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for Solver (see solver.h): the
///         end-to-end driver -- model setup, cut/heuristic configuration, the
///         config banner, and the native complementarity branch-and-bound run.
///         Trivial result accessors stay inline in the header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/core/solver.h>
#include <beers/core/bilevel_heuristic.h>
#include <beers/core/kkt_reformulation.h>
#include <beers/core/solver_heuristics.h>

#include <beers/util/feature_controls.h>

#include <algorithm>
#include <iomanip>
#include <limits>
#include <string>
#include <type_traits>
#include <utility>
#if defined(_WIN32)
#include <stdlib.h>   // _environ, for the env-knob report in solve()
#elif defined(__APPLE__)
#include <crt_externs.h>  // _NSGetEnviron(); macOS headers never declare environ
#else
#include <unistd.h>   // environ, for the env-knob report in solve()
#endif

#include <beers/util/log_layout.hpp>
#include "beers/lp_iface/LpRouteTally.h"
#include "mip/HighsLpRelaxation.h"
#include "beers/mip/ComplementarityBranching.h"
#include "beers/util/MemoryProbe.h"

using namespace beers::mip;

namespace beers
{
  namespace core
  {
static_assert(std::is_same<Solver::Real, KktReformulation::Real>::value &&
                std::is_same<Solver::Index, KktReformulation::Index>::value &&
                std::is_same<Solver::Count, KktReformulation::Count>::value,
              "Solver's Real, Index and Count are the problem's types");

Solver::Solver(Problem& problem)
        : problem_(problem)
        , heuristics_(new SolverHeuristics(problem))
        , status_(StatusCode::INPROGRESS)
        , incumbent_(std::numeric_limits<Real>::infinity())
        , best_bound_(-std::numeric_limits<Real>::infinity())
        , nodes_explored_(0)
      {}

Solver::~Solver() = default;

Solver::Count
Solver::configured_threads() const
      { return Count(problem_.kkt_model().getOptions().threads); }

void
Solver::add_heuristic(std::shared_ptr<BilevelHeuristic> heuristic)
      {
        heuristics_->add_user_heuristic(std::move(heuristic));
      }

void
Solver::solve(const Options& options)
      {
        time_start_ = std::chrono::steady_clock::now();
        // The solve's verbosity: Options::verbose, or BEERS_VERBOSE for a
        // library caller that sets it in the environment.
        const ::beers::util::VerboseScope verbose_scope(
          options.verbose(), /*or_environment=*/true);
        // The app checks this before parsing its arguments; a library caller
        // reaches it here.
        const std::string retired = retired_environment_error();
        if (!retired.empty())
          throw std::invalid_argument(retired);
        const std::string usage = usage_error(options);
        if (!usage.empty())
          throw std::invalid_argument(usage);
        // The solving report's LP-route block counts this solve only.
        lpRouteTallyReset();
        if (det_effort() && (!(det_ticks_per_sec() > 0) ||
                             !std::isfinite(det_ticks_per_sec())))
          throw std::invalid_argument("BEERS_TICKS_PER_SEC must be finite and positive");
        const auto preparation = prepare(options);
        if (preparation.outcome == PreparationOutcome::kReady)
          run_native_bnb(options, preparation.total);
        else
          report_preparation_exit(preparation);
      }

// Everything that happens BEFORE HiGHS starts its MIP clock: the
// bilevel presolve, reformulation, root cuts, heuristic wiring, and
// preparation timing. Private, and called only from solve() -- a
// public two-phase API would buy an invalid intermediate state, a second
// `options` to keep consistent and an ordering rule for the caller to get
// wrong, and nothing needs the seam (the one use for it, inspecting the
// built model, is BEERS_WRITE_MODEL inside run_mip).
//
// Returns an explicit outcome; only kReady may enter run_native_bnb.
Solver::PreparationResult
Solver::prepare(const Options& options)
      {
        // Named phase durations.  None of this would appear in the solving
        // report's Timing block on its own; cleanupSolve folds the total
        // into the headline figure and prints one sub-line per phase.  The
        // "instance load" phase (MPS/aux parsing) happened in the Problem
        // constructor, before solve() -- the problem recorded it for us.
        std::vector<std::pair<std::string, Real>> prep_phases;
        prep_phases.emplace_back("instance load",
                                 problem_.construction_time());
        phase_start_ = std::chrono::steady_clock::now();

        // The configuration banner is NOT printed here: the app prints it
        // (print_config_banner is static) before constructing the Problem,
        // so the log shows signs of life during a long instance load.

        const auto outcome = build_reformulation(options, prep_phases);
        if (outcome != PreparationOutcome::kReady)
          {
            const Real total = problem_.construction_time() +
                std::chrono::duration<double>(std::chrono::steady_clock::now()
                                               - time_start_).count();
            return {outcome, total, std::move(prep_phases),
                    problem_.presolve_outcome_reason()};
          }
        add_root_cuts(options, prep_phases);        // ("strategy-value root cuts")
        setup_heuristics(options, prep_phases);     // ("heuristic setup")

        // The total is re-measured from time_start_ so the report figure also
        // covers whatever fell between the stamps.
        const Real prep_total =
          problem_.construction_time() +
          Real(std::chrono::duration<double>(std::chrono::steady_clock::now()
                                             - time_start_).count());
        problem_.publish_prep_time(prep_total, std::move(prep_phases));
        problem_.publish_follower_objective();
        return {PreparationOutcome::kReady, prep_total, {}, {}};
      }

// The process's peak resident set as the MIP solving report prints it
// ("Peak memory", see HighsMipSolver::solvingReport); empty when unknown.
static std::string
peak_memory_row()
      {
        const double mb = beers::memory_probe::peakRssMb();
        if (mb < 0.0) return std::string();
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.0f MB", mb);
        return ::beers::util::log_row("Peak memory", buf);
      }

void
Solver::report_preparation_exit(const PreparationResult& preparation)
      {
        namespace lg = ::beers::util;
        status_ = preparation.outcome == PreparationOutcome::kInfeasible
                    ? StatusCode::INFEASIBLE : StatusCode::TIME_LIMIT;
        incumbent_ = std::numeric_limits<Real>::infinity();
        best_bound_ = status_ == StatusCode::INFEASIBLE
                        ? incumbent_ : -incumbent_;
        nodes_explored_ = 0;
        char total[64];
        std::snprintf(total, sizeof(total), "%.3fs total", preparation.total);
        std::cout << "\n" << lg::log_bold("Solving report") << "\n"
                  << lg::log_row("Status", exit_msg(status_))
                  << lg::log_row("Reason", preparation.reason)
                  << lg::log_row("Primal bound", "inf")
                  << lg::log_row("Dual bound", status_ == StatusCode::INFEASIBLE ? "inf" : "-inf")
                  << lg::log_row("Gap", "inf")
                  << lg::log_row("Timing", total);
        for (const auto& phase : preparation.phases)
          {
            char seconds[64];
            std::snprintf(seconds, sizeof(seconds), "%.3fs (", phase.second);
            std::cout << lg::log_row_cont(std::string(seconds) + phase.first + ")");
          }
        std::cout << lg::log_row("Nodes", "0") << peak_memory_row();
      }

void
Solver::stamp_phase(std::vector<std::pair<std::string, Real>>& prep_phases,
                  const char* label)
      {
        const auto now = std::chrono::steady_clock::now();
        prep_phases.emplace_back(
            label,
            Real(std::chrono::duration<double>(now - phase_start_).count()));
        phase_start_ = now;
      }

Solver::PreparationOutcome
Solver::build_reformulation(const Options& options,
                  std::vector<std::pair<std::string, Real>>& prep_phases)
      {
        namespace lg = ::beers::util;
        // Each phase announces itself BEFORE it works: a title carrying the
        // phase's wall time could only be printed once the phase was over, so
        // a slow presolve or a big reformulation sat behind a silent
        // terminal.  The cost lands on the phase's close line instead.
        //
        // The presolve block's ROWS are the exception.  Its ROWS, though, can
        // only be printed once build_model has run: the data-side rules
        // (duality fixing, dead/forced rows, FBBT) finish in
        // run_bilevel_presolve, but the DUAL-side ones -- apply_dual_side and
        // apply_dominated, which is where "Pairs removed" and most of the
        // lambda pins are counted -- run inside build_model, where they
        // produce the facts the dual block is created with
        // (derive_dual_facts).  Printing the block before that reported a
        // snapshot taken too early: on 2AP05-21 it lost "Pairs removed 26"
        // outright and showed one FBBT round too few.
        std::cout << lg::log_title("Bilevel Presolve") << std::flush;
        lg::log_phase_begin();
        LLPresolveOptions ll_options;
        // Resolve the run's last-wins HiGHS settings exactly as configure()
        // will apply them (the raw -o list last): the thread
        // count and the tree switch.  No optimization starts here.  Done before any LP is built,
        // so a rejected option is a clean error up front.
        Highs option_probe;
        option_probe.setOptionValue("output_flag", false);
        if (option_probe.setOptionValue("threads", options.threads()) != HighsStatus::kOk)
          throw std::invalid_argument("invalid thread count");
        apply_run_options(option_probe, options.highs_options(), /*strict=*/true);
        // The feature controls of this run, from the same list: the
        // presolve and the model build below read them before configure()
        // applies the list to the KKT model.
        const FeatureControlFields features = option_probe.getOptions();
        problem_.set_feature_controls(features);
        ll_options.features = features;
        if (features.bilevel_follower_unboundedness_check)
          {
            HighsInt effective_threads = 0;
            option_probe.getOptionValue("threads", effective_threads);
            ll_options.check_follower_unboundedness = true;
            ll_options.deterministic_recession = det_effort();
            ll_options.follower_unboundedness_time_limit =
                options.follower_unboundedness_time_limit();
            ll_options.threads = int(effective_threads);
            const auto now = std::chrono::steady_clock::now();
            const Real remaining = options.time_limit() -
                problem_.construction_time() -
                std::chrono::duration<double>(now - time_start_).count();
            const auto latest = std::chrono::steady_clock::time_point::max();
            const double horizon = std::chrono::duration<double>(latest - now).count();
            // The C++ API permits an unlimited or very large time budget.
            // Saturate before converting seconds to the clock's integer ticks.
            if (!(remaining > 0))
              ll_options.deadline = now;
            else if (!std::isfinite(remaining) || remaining >= horizon)
              ll_options.deadline = latest;
            else
              ll_options.deadline = now +
                  std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                    std::chrono::duration<double>(remaining));
          }
        const auto presolve_outcome = problem_.run_bilevel_presolve(ll_options);
        if (presolve_outcome != BilevelPresolveOutcome::kReady)
          {
            stamp_phase(prep_phases, "bilevel presolve");
            problem_.ul_presolve().print_report();
            problem_.ll_presolve().print_report();
            std::cout << lg::log_phase_close_measured(
                problem_.ul_presolve().stats().secs +
                problem_.ll_presolve().stats().secs) << "\n" << std::flush;
            return presolve_outcome == BilevelPresolveOutcome::kInfeasible
                ? PreparationOutcome::kInfeasible : PreparationOutcome::kTimeLimit;
          }
        // Build the LP model: HPR + dual lower level
        // Builds the HPR, derives the follower-side dual facts, creates the
        // dual block at those bounds, runs the SD-exact gate, registers the
        // complementarity pairs and installs the SD template -- everything
        // model-shaped, in one place.
        problem_.build_model();

        // Configure HiGHS for LP solving (must happen before any optimization,
        // including VI separation solves, so the global thread scheduler is
        // initialized with the correct thread count).
        //
        // The MAIN model always logs (presolve + B&B tree + solving report):
        // that is the primary user-facing output and is independent of -V.
        // Verbosity (-V) instead controls the AUXILIARY logging -- the PADM /
        // separation / probing LP solves -- which stay silent by default.
        // The -b branching policy goes in FRONT of the option list, so an
        // explicit setting of the same option overrides it like any other
        // driver-set value.
        auto highs_options = options.highs_options();
        if (!options.branching_policy().empty())
          highs_options.insert(highs_options.begin(),
                               {"bilevel_complementarity_branching_policy",
                                options.branching_policy()});
        if (options.memory_limit_gb() > 0.0)
          highs_options.emplace_back(
            "bilevel_max_tree_memory",
            std::to_string(options.memory_limit_gb() * 1024.0));
        problem_.configure(options.threads(), /*main model output=*/true,
                           options.presolve(),
                           options.random_seed(), highs_options);

        // KKT build + UL/LL presolve + complementarity registration +
        // thread-scheduler setup.
        stamp_phase(prep_phases, "reformulation");

        // The presolve rows, complete at last, and the block's own measured
        // cost -- NOT wall-since-title, which would charge the presolve for
        // the KKT build that ran inside its window.
        const Real presolve_secs =
          Real(problem_.ul_presolve().stats().secs +
               problem_.ll_presolve().stats().secs);
        problem_.ul_presolve().print_report();
        problem_.ll_presolve().print_report();
        std::cout << lg::log_phase_close_measured(double(presolve_secs))
                  << "\n";

        // ... and the build's own cost is what is left of the phase stamp.
        kkt_build_secs_ = std::max(Real(0), prep_phases.back().second -
                                              presolve_secs);
        std::cout << lg::log_title("Single-level Reformulation") << std::flush;
        lg::log_phase_begin();

        // Structural diagnostics under -V: leader<->follower coupling stats +
        // the implied-binary interdiction detector.  The per-level dimensions
        // print at load time (app, InstanceData::report_dimensions); these
        // need the BUILT model, since the certificate reads its bounds.
        {
          const bool lp_lp =
            problem_.relaxation_mode() == RelaxationMode::LP_LP;
          problem_.instance_data().report_structure(
              /*ul_relaxed=*/lp_lp, /*ll_relaxed=*/true,
              /*budget_polytope_integral=*/problem_.leader_binarization_certified());
        }

        // The Single-level Reformulation block stays open: HiGHS appends its
        // Presolve / Compl. presolve / SD root block rows to it as those
        // phases finish (HighsMipSolver, SdRootAggregate), and the Root
        // block's title closes it.
        problem_.print_kkt_model_rows(kkt_build_secs_);
        // The SD root-aggregation template: model content, but installed
        // here rather than in build_model because prepare_sd_corners
        // snapshots the dual column bounds, which must be final by then
        // (see the note at build_model's tail).
        //
        // Skipped when bilevel_sd_exact_row fired: the exact rows replace
        // the root block, and only that.
        if (problem_.sd_exact_rows_present())
          {
            // Detail behind the "implied-binary leader" or "declared-binary
            // leader" line the SD-exact path already printed: -V material.
            if (::beers::util::beers_verbose())
              std::cout << "[sd-root-agg] skipped: the exact SD rows "
                           "replace it.\n";
          }
        else
          {
            // Every corner is derived from committed column bounds, so no
            // bound LP is solved and no separation model is built.  The
            // template is ALWAYS installed: whether every link has a facet
            // (the coverage gate -- one uncovered link makes the aggregated
            // row vacuous for every link) is decided at the MIP root, on the
            // PRESOLVED boxes and after folding the links whose factor box
            // is a single point (SdRootAggregate,
            // deriveSdBlockAndCorners), and reported there as the
            // "SD root block" row.
            problem_.prepare_sd_corners();
            // Root-aggregation mode (the only mode): NOTHING is built here,
            // only the mapped SD template is installed as bookkeeping, and
            // the z-block is rebuilt in presolved space at the MIP root
            // (SdRootAggregate).
            problem_.setup_sd_aggregate_root_template();
          }

        // The SD root-aggregation template.
        stamp_phase(prep_phases, "cut setup");
        return PreparationOutcome::kReady;
      }

void
Solver::add_root_cuts(const Options& options,
                     std::vector<std::pair<std::string, Real>>& prep_phases)
      {
        // Strategy-value root cuts (bilevel_strategy_value_cuts, default
        // off): strict structural detection (consensus interdiction), then
        // a Kelley closure of value-function minorants -- valid at every
        // bilevel-feasible point.  The detection is strict and O(nnz), a
        // no-op on every non-matching family.  On the matching
        // network-interdiction instances (tree-*, rndgraph-*) the
        // implied-binary detection and the exact strong-duality
        // row reach about the same root bound after cut separation without these
        // cuts, and the runs are faster without them (solver_options.md).
        problem_.add_strategy_value_root_cuts(options.time_limit(),
          configured_threads(), std::max(Real(0), options.time_limit() -
            problem_.construction_time() - std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - time_start_).count()));
        // Kelley closure with real LP solves, capped at
        // min(30, max(5, 0.1*TL)) seconds -- the largest single uncounted
        // block before this timing existed.
        stamp_phase(prep_phases, "strategy-value root cuts");
      }

void
Solver::setup_heuristics(const Options& options,
                       std::vector<std::pair<std::string, Real>>& prep_phases)
      {
        // Root heuristics (PADM, greedy, LP-point rounding): run after
        // root-node evaluation via the HiGHS user-solution callback,
        // warm-started from the root LP point; the manager injects the best
        // candidate as a first incumbent for the B&B.
        {
          // bilevel_padm_root and bilevel_padm_node are independent: node
          // PADM builds its own instance when no root run did.
          const FeatureControlFields& features = problem_.feature_controls();
          if (options.padm_mode() < 1 || options.padm_mode() > 3)
            throw std::invalid_argument(
                "padm_mode must be 1, 2 or 3; switch root PADM off with "
                "the option bilevel_padm_root=off");
          if (options.padm_node_freq() < 1)
            throw std::invalid_argument(
                "padm_node_freq must be at least 1; switch node PADM off "
                "with the option bilevel_padm_node=off");
          SolverHeuristics::PadmRootOptions padm_opts;
          padm_opts.root = features.bilevel_padm_root;
          padm_opts.mode = options.padm_mode();
          padm_opts.initial_penalty = options.padm_penalty();
          padm_opts.time_limit      = options.padm_time_limit();
          padm_opts.max_iteration   = options.padm_max_iteration();
          padm_opts.bnb_time_limit  = options.time_limit();
          padm_opts.nominal_time_limit = options.time_limit();
          padm_opts.threads         = configured_threads();
          padm_opts.node_freq =
              features.bilevel_padm_node ? options.padm_node_freq() : 0;
          heuristics_->setup_root_heuristics(padm_opts);
        }
        // Registered user heuristics, one row in the open reformulation
        // block (none registered: nothing printed).
        if (heuristics_->num_user_heuristics() > 0)
          {
            std::string names;
            for (const std::string& n : heuristics_->user_heuristic_names())
              names += (names.empty() ? "" : ", ") + n;
            std::cout << ::beers::util::log_row("User heuristics",
                                                         names);
          }
        stamp_phase(prep_phases, "heuristic setup");
      }

std::string
Solver::exit_msg(StatusCode code)
      {
        switch (code)
          {
          case StatusCode::OPTIMAL:     return "Optimal";
          case StatusCode::SUBOPTIMAL:  return "Suboptimal";
          case StatusCode::INFEASIBLE:  return "Infeasible";
          case StatusCode::TIME_LIMIT:  return "Time limit reached";
          case StatusCode::NUMERIC:     return "Numerical trouble";
          case StatusCode::MEMORY_LIMIT: return "Memory limit reached";
          case StatusCode::SOLUTION_LIMIT: return "Solution limit reached";
          case StatusCode::OBJECTIVE_TARGET: return "Objective target reached";
          case StatusCode::UNBOUNDED_RELAXATION: return "Unbounded relaxation";
          case StatusCode::UNBOUNDED:   return "Unbounded";
          case StatusCode::INPROGRESS:   return "Unknown";
          }
        return "Unknown";
      }

std::string
Solver::algorithm_info()
      {
        return "Beers " + version();
      }

// The run's options as configure() will apply them: the thread count and
// the option list on a fresh Highs.  A setting HiGHS rejects is skipped
// here; usage_error() reports it before the run starts.  `tree`, if given,
// receives what the list said about the tree search.
static HighsOptions
resolved_options(const Options& options, TreeScheduling* tree = nullptr)
      {
        Highs probe;
        probe.setOptionValue("output_flag", false);
        probe.setOptionValue("threads", HighsInt(options.threads()));
        if (!options.branching_policy().empty())
          probe.setOptionValue("bilevel_complementarity_branching_policy",
                               options.branching_policy());
        const TreeScheduling scheduling =
            apply_run_options(probe, options.highs_options(), /*strict=*/false);
        if (tree) *tree = scheduling;
        return probe.getOptions();
      }

// Compare registry values rather than their command-line spelling.
static bool
same_option_value(const Highs& a, const Highs& b, const std::string& name)
      {
        HighsOptionType type;
        if (a.getOptionType(name, type) != HighsStatus::kOk) return false;
        switch (type)
          {
          case HighsOptionType::kBool:
            { bool x = false, y = false;
              a.getOptionValue(name, x); b.getOptionValue(name, y); return x == y; }
          case HighsOptionType::kInt:
            { HighsInt x = 0, y = 0;
              a.getOptionValue(name, x); b.getOptionValue(name, y); return x == y; }
          case HighsOptionType::kDouble:
            { double x = 0, y = 0;
              a.getOptionValue(name, x); b.getOptionValue(name, y); return x == y; }
          case HighsOptionType::kString:
            { std::string x, y;
              a.getOptionValue(name, x); b.getOptionValue(name, y); return x == y; }
          }
        return false;
      }

// Thread selection is independent of the work-budget policy.  An automatic
// request (threads = 0) is already resolved to the scheduler's size.
static int
run_threads(const HighsOptions& resolved)
      {
        return int(resolved.threads);
      }

// Whether the last setting of `name` in the option list came from the
// preset (Options is the context).
static bool
set_by_preset(const std::string& name, const void* ctx)
      {
        const Options& options = *static_cast<const Options*>(ctx);
        const auto& list = options.highs_options();
        bool from_preset = false;
        for (std::size_t i = 0; i < list.size(); ++i)
          if (list[i].first == name)
            from_preset = options.highs_option_from_preset(i);
        return from_preset;
      }

// Whether the command line, not the preset, set `name` (to any value; the
// caller checks the value).  The sequential PADM lanes test hook runs the
// lanes at one thread, so it accepts an explicit bilevel_padm_lanes=on.
static bool
set_explicitly(const std::string& name, const void* ctx)
      {
        const Options& options = *static_cast<const Options*>(ctx);
        if (name == "bilevel_padm_lanes" &&
            ::beers::util::beers_env_on("BEERS_TEST_PADM_LANES_SEQUENTIAL",
                                               false))
          return false;
        bool set = false;
        for (const auto& kv : options.highs_options())
          set = set || kv.first == name;
        return set && !set_by_preset(name, ctx);
      }

std::string
Solver::usage_error(const Options& options)
      {
        // An unknown option name or a value HiGHS refuses (a bad bool, a
        // mask out of range) is reported here, before the banner and the
        // instance load, in the order of the option list.
        std::string msg;
        {
          Highs probe;
          probe.setOptionValue("output_flag", false);
          // The options Beers added under the mip_ prefix carry the
          // bilevel_ prefix; the mip_ spelling names its bilevel_ one.
          static const char* const kBilevelPrefixed[] = {
              "complementarity_branching_policy",
              "complementarity_branching_point",
              "complementarity_cut_limit", "complementarity_cut_frequency",
              "best_bound_node_interval", "max_tree_memory",
              "min_free_memory"};
          const auto bilevel_spelling = [](const std::string& name) {
            for (const char* rest : kBilevelPrefixed)
              if (name == std::string("mip_") + rest)
                return std::string("bilevel_") + rest;
            return std::string();
          };
          for (const auto& kv : options.highs_options())
            if (!bilevel_spelling(kv.first).empty())
              msg += "Error: option: " + kv.first + " was removed; use " +
                     bilevel_spelling(kv.first) + ".\n";
            else if (kv.first == "mip_complementarity_branching_rule")
              // Removed: it only selected one of the four built-in policies
              // by number.
              msg += "Error: option: mip_complementarity_branching_rule was "
                     "removed; use bilevel_complementarity_branching_policy="
                     "max-product | pseudocost | probe | maxminviolation "
                     "(rules 0 to 3), or -b.\n";
            else if (probe.setOptionValue(kv.first, kv.second) !=
                     HighsStatus::kOk)
              msg += "Error: option: unknown option name or invalid value "
                     "in '" + kv.first + "=" + kv.second + "'.\n";
        }
        if (!msg.empty()) return msg;
        const HighsOptions resolved = resolved_options(options);
        return feature_control_usage_error(resolved,
                                           run_threads(resolved),
                                           set_explicitly, &options);
      }

void
Solver::print_config_banner(const Options& options, RelaxationMode relaxation)
      {
        // The Configuration block -- first phase block of the run log (shape:
        // beers/util/log_layout.hpp).  ONE block, not the former five
        // sub-headings (Model / Search / Cuts / Heuristics / Overrides):
        // every row is a knob, and five headings for eight rows was the worst
        // offender in a log that mixed four indent levels.
        namespace lg = ::beers::util;
        const lg::VerboseScope verbose_scope(options.verbose(),
                                             /*or_environment=*/true);
        // Cheers (U+1F37B, UTF-8 bytes) on a terminal only: piped logs stay
        // byte-identical.
        std::cout << "\n" << (lg::log_styled() ? "\xF0\x9F\x8D\xBB " : "")
                  << lg::log_brand(algorithm_info()) << "\n"
                  << copyright() << "\n\n";

        const char* padm =
            options.padm_mode() == 0   ? "off"
            : options.padm_mode() == 1 ? "first feasible"
            : options.padm_mode() == 2 ? "stationary"
                                       : "objective-cut improvement";

        TreeScheduling scheduling;
        const HighsOptions resolved = resolved_options(options, &scheduling);
        const bool verbose = lg::beers_verbose();
        lg::log_footer_time_limit(double(options.time_limit()));
        std::cout << lg::log_title("Configuration");
        if (!options.preset().empty())
          std::cout << lg::log_row("Preset", verbose ? options.preset() :
              options.preset().substr(0, options.preset().find(" (overridden:")));
        std::cout << lg::log_row("Relaxation",
                                 relaxation == RelaxationMode::LP_LP
                                     ? "lp-lp" : "mip-lp");
        std::cout << lg::log_row(
          "Time limit", std::to_string((long long)options.time_limit()) + " s");
        if (!resolved.bilevel_follower_unboundedness_check)
          std::cout << lg::log_row("Follower check", "off");
        else if (verbose || options.follower_unboundedness_time_limit() != 1.0)
          {
            std::ostringstream cap;
            cap << options.follower_unboundedness_time_limit()
                << (det_effort() ? " nominal work s" : " s wall time");
            std::cout << lg::log_row("Follower check", "unboundedness, budget " + cap.str());
          }
        const Count effective_threads = run_threads(resolved);
        std::string threads = std::to_string((long long)effective_threads);
        if (scheduling.threads_automatic) threads += " (automatic)";
        std::cout << lg::log_row("Threads", threads);
        const bool deterministic = det_effort() && effective_threads == 1;
        std::cout << lg::log_row("Deterministic", deterministic ? "yes" : "no");
        if (verbose)
          std::cout << lg::log_row("Budget policy",
            std::string(det_effort() ? "LP work budgets" : "wall time budgets") +
            (effective_threads == 1 ? ", serial scheduling" : ", parallel scheduling"));
        // Tree parallelism is its own switch (bilevel_parallel_tree);
        // say so whenever there is more than one thread, so a -j run
        // without it cannot be misread as a parallel tree search.  The row
        // names the setting that decided it; the Branch-and-bound block
        // names the tree that runs.
        if (effective_threads > 1)
          {
            if (resolved.parallel != kHighsOnString)
              std::cout << lg::log_row("Tree search", scheduling.raw_parallel
                  ? "serial (parallel=" + resolved.parallel + ")"
                  : std::string("serial"));
            else if (scheduling.raw_parallel && !resolved.bilevel_parallel_tree)
              std::cout << lg::log_row("Tree search",
                  "parallel (parallel=on overrides bilevel_parallel_tree=off)");
            else
              std::cout << lg::log_row("Tree search", "parallel");
          }
        // The root LP methods that race at this thread count (one entry:
        // no race); the Relaxation row in the Root block names the winner.
        {
          std::string methods;
          for (const std::string& m :
               HighsLpRelaxation::rootLpMethods(resolved, effective_threads))
            methods += (methods.empty() ? "" : ", ") + m;
          std::cout << lg::log_row("Root LP", methods);
        }
        if (options.random_seed() != 0)
          std::cout << lg::log_row(
            "Random seed", std::to_string((long long)options.random_seed()));
        if (verbose)
          for (const auto& kv : options.highs_options())
            if (!find_feature_control(kv.first))
              std::cout << lg::log_row("Options", kv.first + "=" + kv.second);
        if (options.memory_limit_gb() > 0.0 ||
            resolved.bilevel_max_tree_memory < kHighsInf)
          {
            char cap[64];
            std::snprintf(cap, sizeof(cap), "%g GB",
                options.memory_limit_gb() > 0.0 ? double(options.memory_limit_gb())
                    : resolved.bilevel_max_tree_memory / 1024.0);
            std::cout << lg::log_row("Tree memory limit", cap);
          }
        if (verbose)
          std::cout << lg::log_row("Memory stop",
              resolved.bilevel_min_free_memory == 0 ? "live check off" : "live check on");
        std::string point = complementarityBranchingPointName(resolved);
        point = point == "node" ? "node solution" :
                point == "face" ? "face solution" :
                point == "auto" ? "automatic point" : point;
        std::cout << lg::log_row("Branching",
            complementarityBranchingPolicyName(resolved) + ", " + point);
        // Restarts are NOT a CLI option: pure-pair models restart only on a
        // large tree improvement of the incumbent (bilevel_pair_restarts, logged
        // as "[pair-restart] incumbent trigger"); a pair model with integer
        // columns also restarts on the stock rule
        // (bilevel_mixed_pair_restarts).  (docs/restart_policy.md)
        {
          const bool root = compl_root_cuts_lane(resolved);
          const bool node = compl_node_cuts_lane(resolved);
          std::cout << lg::log_row(
            "Compl. cuts",
            compl_cuts_enabled(resolved)
                ? (std::string(root ? "root" : "") + (root && node ? " + " : "")
                   + (node ? "node" : "") + ", freq 1")
                : "off");
        }
        // Root aggregation is the ONLY surviving SD cut mechanism.
        // bilevel_sd_exact_row outranks it where its certificate holds, but that is
        // per-instance STATE decided after this banner -- the firing path
        // prints its own line.
        std::cout << lg::log_row("Strong duality",
                                 resolved.bilevel_sd_root_block
                                     ? (verbose ? "root aggregation (permanent model rows)"
                                                : "root aggregation")
                                     : "root aggregation off");
        // Printed only when switched off, so a default banner is unchanged.
        if (!resolved.bilevel_root_heuristics)
          std::cout << lg::log_row("Root heuristics",
                                   "built-in off (user and MIP heuristics only)");
        if (!resolved.bilevel_padm_root && !resolved.bilevel_padm_node)
          std::cout << lg::log_row("PADM", "off");
        else if (!resolved.bilevel_padm_root)
          std::cout << lg::log_row(
            "PADM", "root off, nodes every " +
                        std::to_string(options.padm_node_freq()));
        else
          {
            std::string p(padm);
            if (verbose)
              {
                p += ", ";
                p += options.padm_penalty() == 0.0
                         ? std::string("scale-aware penalty")
                         : ("penalty " + std::to_string(options.padm_penalty()));
                p += ", " + std::to_string((long long)options.padm_max_iteration())
                     + " iters, primal seed";
              }
            std::cout << lg::log_row("PADM", p);
            std::cout << lg::log_row_cont(
              !resolved.bilevel_padm_node
                  ? std::string("root only")
                  : ("nodes every " + std::to_string(options.padm_node_freq())));
          }

        // Detailed feature expansion is diagnostic. Normal output shows
        // only final explicit settings that differ from the preset baseline.
        if (verbose)
          {
            std::vector<std::string> rows = feature_control_banner_rows(
                resolved, run_threads(resolved), set_by_preset, &options);
            // A raw `parallel` decides the tree over bilevel_parallel_tree;
            // the row of a switch it contradicts says so.
            const bool tree_on = resolved.parallel == kHighsOnString;
            if (scheduling.raw_parallel && run_threads(resolved) > 1 &&
                tree_on != bool(resolved.bilevel_parallel_tree))
              for (std::string& row : rows)
                if (row.rfind("bilevel_parallel_tree=", 0) == 0 && row.back() == ')')
                  row.insert(row.size() - 1,
                             "; overridden by parallel=" + resolved.parallel);
            for (std::size_t i = 0; i < rows.size(); ++i)
              std::cout << (i == 0 ? lg::log_row("Features", rows[i])
                                   : lg::log_row_cont(rows[i]));
          }
        else
          {
            Highs actual;
            actual.passOptions(resolved);
            Highs preset;
            const auto& list = options.highs_options();
            for (std::size_t i = 0; i < list.size(); ++i)
              if (options.highs_option_from_preset(i))
                preset.setOptionValue(list[i].first, list[i].second);
            for (std::size_t i = 0; i < list.size(); ++i)
              {
                const std::string& name = list[i].first;
                if (options.highs_option_from_preset(i)) continue;
                bool last = true;
                for (std::size_t j = i + 1; j < list.size(); ++j)
                  if (list[j].first == name) last = false;
                if (!last) continue;
                const FeatureControl* control = find_feature_control(name);
                if (control)
                  {
                    const std::string value = feature_control_value(resolved, *control);
                    const std::string reason = feature_control_inactive_reason(
                        resolved, *control, run_threads(resolved));
                    if (!reason.empty())
                      {
                        if (value != "off" && value != "0")
                          std::cout << lg::log_row("Notice", name + "=" + value +
                              " has no effect (" + reason + ")");
                        continue;
                      }
                    if (control->known_values)
                      {
                        const auto known = control->known_values();
                        if (std::find(known.begin(), known.end(), value) == known.end())
                          {
                            std::cout << lg::log_row("Notice", name + "=" + value +
                                " not registered; uses " + feature_control_default(*control));
                            continue;
                          }
                      }
                    if (value == feature_control_value(preset.getOptions(), *control))
                      continue;
                    // Dedicated rows already describe these effective settings.
                    if (name == "bilevel_padm_root" || name == "bilevel_padm_node" ||
                        name == "bilevel_root_heuristics" ||
                        name == "bilevel_follower_unboundedness_check" ||
                        name == "bilevel_compl_root_cuts" || name == "bilevel_compl_node_cuts")
                      continue;
                    std::cout << lg::log_row("Overrides", name + "=" + value);
                  }
                else if (!same_option_value(actual, preset, name) &&
                         name != "bilevel_complementarity_branching_policy" &&
                         name != "bilevel_complementarity_branching_point" &&
                         name != "threads" && name != "bilevel_max_tree_memory")
                  std::cout << lg::log_row("Overrides", name + "=" + list[i].second);
              }
          }

        // Env knobs: the BEERS_*/HIGHS_*/PADM_* variables set for this run --
        // diagnostics, test hooks and the run mode -- with their values
        // (BEERS_VERBOSE excluded -- it is the -V flag).
        if (verbose)
          {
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
                if (name == "BEERS_VERBOSE") continue;
                if (name.rfind("BEERS_", 0) == 0 || name.rfind("HIGHS_", 0) == 0 ||
                    name.rfind("PADM_", 0) == 0)
                  knobs.push_back(kv);
              }
            std::sort(knobs.begin(), knobs.end());
            if (knobs.empty())
              std::cout << lg::log_row("Env knobs", "none");
            else
              {
                std::string joined;
                for (std::size_t i = 0; i < knobs.size(); ++i)
                  joined += (i ? ", " : "") + knobs[i];
                std::cout << lg::log_row("Env knobs", joined);
              }
          }
        std::cout << "\n";
      }

void
Solver::run_native_bnb(const Options& options, Real prep_total)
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
        // OR integer columns). When ll_presolve fully resolves the lower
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
        heuristics_->set_heuristic_time_budget(bnb_budget);

        // A plain-LP model never reaches the root, so no Root block will
        // open and nothing downstream would close the Single-level
        // Reformulation block the driver opened.  Closing it here is exact:
        // everything that block reports is already done.
        if (!solves_as_mip)
          std::cout << ::beers::util::log_phase_close() << "\n";

        // The heuristics fire-count section is appended to the solving
        // report the HiGHS solve emits.
        MIPSolverExitCode rc = problem_.run_mip(
          bnb_budget, [this] { heuristics_->print_heuristics_summary(); });

        switch (rc)
          {
          case MIPSolverExitCode::OPTIMAL:
            status_        = StatusCode::OPTIMAL;
            incumbent_     = problem_.mip_obj_val();
            best_bound_    = problem_.mip_dual_bound();
            nodes_explored_ = Count(problem_.mip_node_count());
            break;
          // INFEASIBLE_OR_UNBOUNDED is NOT a proof of infeasibility: HiGHS
          // returns it when presolve finds a dual infeasibility or the root
          // LP is unbounded before any incumbent exists.  It used to be
          // reported as INFEASIBLE, so a bilevel problem that is unbounded,
          // or has a finite optimum behind an unbounded relaxation, was
          // called infeasible (issue #156).  The MIP solver now decides the
          // verdict on the relaxation before its report
          // (HighsMipSolver::decideUnboundedOrInfeasible); one that stays
          // undecided is numerical trouble, see below.
          case MIPSolverExitCode::INFEASIBLE:
            status_     = StatusCode::INFEASIBLE;
            incumbent_  = inf;
            best_bound_ = inf;
            break;
          // The relaxation has a ray (complementarity and integrality
          // relaxed): that does not decide the bilevel problem, so no bound
          // is claimed.  An incumbent the solve found stays valid.  A model
          // that solves as a plain LP is the exception: that LP is the whole
          // (presolved) problem and every point of it is feasible for the
          // problem, so HiGHS's ray from a feasible point (kUnbounded, also
          // after the settle solve of an undecided presolve) proves the
          // problem unbounded.  An LP ray of a MIP proves nothing of the kind
          // (the MIP may be infeasible), so integer columns keep the
          // relaxation status.
          case MIPSolverExitCode::UNBOUNDED:
            status_     = solves_as_mip ? StatusCode::UNBOUNDED_RELAXATION
                                        : StatusCode::UNBOUNDED;
            incumbent_  = problem_.mip_obj_val();
            best_bound_ = -inf;
            nodes_explored_ = Count(problem_.mip_node_count());
            break;
          // objective_target reached (kObjectiveTarget): a requested stop
          // with an incumbent at least as good as the target; incumbent and
          // bound stay valid.  The MIP solver stops a bilevel model on the
          // target only with an accepted incumbent; should a stop without
          // one ever arrive (a withheld candidate, a plain-LP stop), the
          // target is not reached and it is a search limit like any other.
          case MIPSolverExitCode::USER_OBJ_LIMIT:
            incumbent_  = problem_.mip_obj_val();
            status_     = incumbent_ < inf ? StatusCode::OBJECTIVE_TARGET
                                           : StatusCode::SOLUTION_LIMIT;
            best_bound_ = problem_.mip_dual_bound();
            nodes_explored_ = Count(problem_.mip_node_count());
            break;
          // hgs_status maps kInterrupt here too: the only interrupt of this
          // solve is a budget stop, so INTERRUPTED never reaches the switch.
          case MIPSolverExitCode::TIME_LIMIT:
          case MIPSolverExitCode::INTERRUPTED:
            status_     = StatusCode::TIME_LIMIT;
            incumbent_  = problem_.mip_obj_val();
            best_bound_ = problem_.mip_dual_bound();
            nodes_explored_ = Count(problem_.mip_node_count());
            break;
          case MIPSolverExitCode::MEMORY_STOP:
            status_     = StatusCode::MEMORY_LIMIT;
            incumbent_  = problem_.mip_obj_val();
            best_bound_ = problem_.mip_dual_bound();
            nodes_explored_ = Count(problem_.mip_node_count());
            break;
          // HiGHS stops on mip_max_nodes, mip_max_leaves,
          // mip_max_improving_sols and mip_max_stall_nodes with one status,
          // kSolutionLimit (the report says "Solution limit reached" for
          // all of them); NODE_LIMIT
          // has no HiGHS status of its own and is mapped for completeness.
          // A search limit, like the clock: incumbent and bound stay valid.
          case MIPSolverExitCode::NODE_LIMIT:
          case MIPSolverExitCode::SOLUTION_LIMIT:
            status_     = StatusCode::SOLUTION_LIMIT;
            incumbent_  = problem_.mip_obj_val();
            best_bound_ = problem_.mip_dual_bound();
            nodes_explored_ = Count(problem_.mip_node_count());
            break;
          // A work limit of a model that solves as a plain LP: the HiGHS
          // options simplex_iteration_limit (ITERATION_LIMIT) and
          // objective_bound (kObjectiveBound -> CUTOFF; the MIP solver uses
          // objective_bound as a cutoff and never stops on it).  A search
          // limit like the ones above, but the LP's objective at the stop
          // is not a primal bound (dual simplex) nor a proven dual bound,
          // so neither is claimed.
          case MIPSolverExitCode::ITERATION_LIMIT:
          case MIPSolverExitCode::CUTOFF:
            status_     = StatusCode::SOLUTION_LIMIT;
            incumbent_  = inf;
            best_bound_ = -inf;
            break;
          // Numerical trouble proper: kSolveError (a reported solution
          // fails the original-space complementarity check), kUnknown
          // (SUBOPTIMAL), an unbounded-or-infeasible verdict the relaxation
          // solve could not decide, and the statuses a finished solve never
          // has (LOADED = kNotset, INPROGRESS, OUT_OF_MEMORY: hgs_status
          // produces neither of the last two).  Listed, not defaulted, so a
          // new exit code draws a -Wswitch warning here instead of becoming
          // numerical trouble silently.
          case MIPSolverExitCode::INFEASIBLE_OR_UNBOUNDED:
          case MIPSolverExitCode::NUMERIC:
          case MIPSolverExitCode::SUBOPTIMAL:
          case MIPSolverExitCode::LOADED:
          case MIPSolverExitCode::INPROGRESS:
          case MIPSolverExitCode::OUT_OF_MEMORY:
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
            // An unbounded LP: the objective HiGHS reports is that of the
            // point the ray starts from, not a bound worth claiming, and no
            // point is returned, so no incumbent is claimed either (the
            // primal bound stays inf, as the API's incumbent()); the dual
            // bound -inf below is the problem's exact value.
            if (status_ == StatusCode::UNBOUNDED)
              {
                incumbent_      = inf;
                nodes_explored_ = 0;
              }
            // Any other stop of the LP proves no dual bound: the accessor's
            // 0 is no bound, and a limit stop before an incumbent claims
            // nothing.  Infeasible keeps +inf.  The report prints the same
            // bound the API returns.
            if (status_ != StatusCode::OPTIMAL)
              {
                best_bound_     = status_ == StatusCode::INFEASIBLE ? inf : -inf;
                nodes_explored_ = 0;
              }
            const bool have_obj = status_ == StatusCode::OPTIMAL ||
                                  ((status_ == StatusCode::TIME_LIMIT ||
                                    status_ == StatusCode::MEMORY_LIMIT ||
                                    status_ == StatusCode::SOLUTION_LIMIT ||
                                    status_ == StatusCode::OBJECTIVE_TARGET) &&
                                   incumbent_ < inf);
            char pbuf[64], dbuf[64], tbuf[64], qbuf[64];
            std::snprintf(pbuf, sizeof(pbuf), "%.12g",
                          have_obj ? double(incumbent_) : double(inf));
            std::snprintf(dbuf, sizeof(dbuf), "%.12g", double(best_bound_));
            std::snprintf(tbuf, sizeof(tbuf), "%.2f", double(wall_now()));
            std::snprintf(qbuf, sizeof(qbuf), "%.2f", double(prep_total));
            namespace lg = ::beers::util;
            std::cout << "\nLower level fully resolved by presolve -> KKT model "
                         "is a plain LP (no complementarity pairs).\n\n"
                      << lg::log_bold("Solving report") << "\n"
                      << lg::log_row("Status", exit_msg(status_));
            if (status_ == StatusCode::UNBOUNDED)
              std::cout << lg::log_row("Reason", lg::kUnboundedReason);
            std::cout << lg::log_row("Primal bound", pbuf)
                      << lg::log_row("Dual bound", dbuf)
                      << lg::log_row("Gap", status_ == StatusCode::OPTIMAL
                                              ? "0%" : "inf")
                      << lg::log_row("Timing", std::string(tbuf) + "s total")
                      << lg::log_row_cont(std::string(qbuf) +
                                          "s (preparation)")
                      << lg::log_row("Nodes",
                                     std::to_string((long long)nodes_explored_))
                      << peak_memory_row();
          }
      }

  } // namespace core
} // namespace beers
