// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for HiGHSBilevelSolver (see solver.h): the
///         end-to-end driver -- model setup, cut/heuristic configuration, the
///         config banner, and the native complementarity branch-and-bound run.
///         Trivial result accessors stay inline in the header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <bilevel/core/solver.h>

#include <cmath>
#include <cstdlib>
#include <sstream>
#include <stdexcept>

#include <bilevel/data/log_layout.hpp>
#include "mip/HighsLpRelaxation.h"

namespace {
std::string
packing_number(double value)
{
  std::ostringstream out;
  out << std::setprecision(12) << value;
  return out.str();
}

}  // namespace

namespace highs::bilevel
{
  namespace core
  {
void
HiGHSBilevelSolver::solve(const Options& options)
      {
        time_start_ = std::chrono::steady_clock::now();
        packing_price_used_ = false;
        packing_price_result_ = packing_price::Result();
        status_ = StatusCode::INPROGRESS;
        if (try_packing_price_search(options)) return;
        run_native_bnb(options, prepare(options));
      }

bool
HiGHSBilevelSolver::try_packing_price_search(const Options& options)
      {
        if (!options.packing_price_search()) return false;
        namespace pp = packing_price;
        pp::Data data;
        std::string refusal;
        if (problem_.relaxation_mode() != RelaxationMode::LP_LP)
          refusal = "the packing backend requires lp-lp relaxation";
        else if (!options.highs_options().empty())
          refusal = "explicit raw HiGHS options require the KKT backend";
        else if (!options.preset().empty())
          refusal = "an explicit KKT preset requires the KKT backend";
        else if (problem_.num_user_heuristics() > 0)
          refusal = "registered user heuristics require the KKT backend";
        else if (std::getenv("HBS_WRITE_MODEL") || std::getenv("HBS_WRITE_SOL"))
          refusal = "requested KKT model/solution output requires the KKT backend";
        else if (problem_.kkt_model().getNumCol() > 0)
          refusal = "the KKT model has already been constructed";
        else if (!pp::detect(problem_.instance_data(), true, true, data, refusal))
          {}  // The detector supplies the structural refusal.
        if (!refusal.empty()) {
          std::cout << "[packing-price] fallback to KKT: " << refusal << "\n";
          return false;
        }
        if (std::isnan(options.time_limit()) || options.time_limit() < 0)
          throw std::invalid_argument("packing time limit must be nonnegative");
        std::cout << "[packing-price] active: " << data.item_count << " items, "
                  << data.follower_rows.size() << " resource prices; threads=1";
        if (options.threads() > 1)
          std::cout << " (requested budget " << options.threads() << ")";
        std::cout << "\n" << std::flush;
        pp::Options price_options;
        // The general solver charges instance construction and preparation
        // to its total wall budget. Charge structural selection the same way.
        const double preparation = problem_.construction_time() +
            std::chrono::duration<double>(std::chrono::steady_clock::now() - time_start_).count();
        price_options.time_limit = std::max(0.0, options.time_limit() - preparation);
        price_options.relative_gap = options.packing_price_gap();
        packing_price_result_ = pp::solve(data, price_options);
        if (packing_price_result_.status == pp::Status::kUnsupported)
          throw std::invalid_argument(packing_price_result_.message);
        packing_price_used_ = true;
        incumbent_ = packing_price_result_.upper_bound;
        best_bound_ = packing_price_result_.lower_bound;
        nodes_explored_ = packing_price_result_.splits;
        switch (packing_price_result_.status) {
          case pp::Status::kOptimal: status_ = StatusCode::OPTIMAL; break;
          case pp::Status::kTimeLimit: status_ = StatusCode::TIME_LIMIT; break;
          case pp::Status::kSearchLimit: status_ = StatusCode::SUBOPTIMAL; break;
          case pp::Status::kNumerical: status_ = StatusCode::NUMERIC; break;
          case pp::Status::kUnsupported: break;  // Refused before publication.
        }
        report_packing_price(options);
        return true;
      }

void
HiGHSBilevelSolver::report_packing_price(const Options& options) const
{
  const auto& result = packing_price_result_;
  const double tolerance = options.packing_price_gap();
  namespace pp = highs::bilevel::core::packing_price;
  namespace lg = highs::bilevel::util;
  const char* status = "Numerical trouble";
  switch (result.status) {
    case pp::Status::kOptimal: status = "Optimal"; break;
    case pp::Status::kTimeLimit: status = "Time limit reached"; break;
    case pp::Status::kSearchLimit: status = "Search limit reached"; break;
    case pp::Status::kUnsupported: status = "Unsupported"; break;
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
}

// Everything that happens BEFORE HiGHS starts its MIP clock: the
// reformulation, the root cuts, the heuristic wiring, and the preparation
// timing those three report.  Private, and called only from solve() -- a
// public two-phase API would buy an invalid intermediate state, a second
// `options` to keep consistent and an ordering rule for the caller to get
// wrong, and nothing needs the seam (the one use for it, inspecting the
// built model, is HBS_WRITE_MODEL inside run_mip).
//
// Returns the preparation total, which run_native_bnb reports.
HiGHSBilevelSolver::Real
HiGHSBilevelSolver::prepare(const Options& options)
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

        build_reformulation(options, prep_phases);  // ("reformulation")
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
        return prep_total;
      }

void
HiGHSBilevelSolver::stamp_phase(std::vector<std::pair<std::string, Real>>& prep_phases,
                  const char* label)
      {
        const auto now = std::chrono::steady_clock::now();
        prep_phases.emplace_back(
            label,
            Real(std::chrono::duration<double>(now - phase_start_).count()));
        phase_start_ = now;
      }

void
HiGHSBilevelSolver::build_reformulation(const Options& options,
                  std::vector<std::pair<std::string, Real>>& prep_phases)
      {
        namespace lg = ::highs::bilevel::util;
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
        problem_.configure_packing_price_support(options.highs_options());
        problem_.run_bilevel_presolve();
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
        problem_.configure(options.threads(), /*main model output=*/true,
                           options.presolve(), options.parallel_tree(),
                           options.random_seed(), options.highs_options());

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
        // phases finish (HighsMipSolver, HighsSdRootAggregate), and the Root
        // block's title closes it.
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
        if (sl && !highs::bilevel::util::hbs_env_is_off_word(sl))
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

        // The SD root-aggregation template: model content, but installed
        // here rather than in build_model because prepare_sd_corners
        // snapshots the dual column bounds and the Slater pipeline above is
        // their last writer (see the note at build_model's tail).
        //
        // Skipped when HBS_SD_EXACT fired: the exact persistent row already
        // supersedes the root aggregation, and combining them produced a
        // wrong Infeasible verdict.  (rationale + measurements:
        // docs/sd_lazy_modes.md)
        if (problem_.sd_exact_mode())
          {
            // Detail behind the "implied-binary leader" line the SD-exact
            // path already printed: -V material.
            if (::highs::bilevel::util::hbs_verbose())
              std::cout << "[sd-root-agg] skipped: the exact SD row already "
                           "supersedes it, and combining the two produced a "
                           "wrong Infeasible verdict when tried.\n";
          }
        else
          {
            // Every corner is derived from committed column bounds, so no
            // bound LP is solved and no separation model is built.  The
            // template is ALWAYS installed: whether every link has a facet
            // (the coverage gate -- one uncovered link makes the aggregated
            // row vacuous for every link) is decided at the MIP root, on the
            // PRESOLVED boxes and after folding the links whose factor box
            // is a single point (HighsSdRootAggregate,
            // deriveSdBlockAndCorners), and reported there as the
            // "SD root block" row.
            problem_.prepare_sd_corners();
            // Root-aggregation mode (the only mode): NOTHING is built here,
            // only the mapped SD template is installed as bookkeeping, and
            // the z-block is rebuilt in presolved space at the MIP root
            // (HighsSdRootAggregate).
            problem_.setup_sd_aggregate_root_template();
          }

        // Slater dual bounds + the SD root-aggregation template.
        stamp_phase(prep_phases, "cut setup");
      }

void
HiGHSBilevelSolver::add_root_cuts(const Options& options,
                     std::vector<std::pair<std::string, Real>>& prep_phases)
      {
        // Strategy-value root cuts: strict structural detection (consensus
        // interdiction), then a Kelley closure of value-function minorants
        // -- valid at every bilevel-feasible point.  Unconditional: the
        // detection is strict and O(nnz), a verified no-op on every
        // non-matching family (interdiction/general/T).  Where it DOES
        // match it is the only technique that moves the tree-* root bound
        // off 0 (0 -> 17.9-19.8; CGLP closure, level-1 RLT, SD/McCormick
        // and Slater all measured exactly 0).  HBS_STRATEGY_CUTS=0 exists
        // only for literature-only comparison arms.
        problem_.add_strategy_value_root_cuts(options.time_limit(),
                                              options.threads());
        // Kelley closure with real LP solves, capped at
        // min(30, max(5, 0.1*TL)) seconds -- the largest single uncounted
        // block before this timing existed.
        stamp_phase(prep_phases, "strategy-value root cuts");
      }

void
HiGHSBilevelSolver::setup_heuristics(const Options& options,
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
          problem_.set_builtin_root_heuristics(
            options.builtin_root_heuristics());
          problem_.setup_root_heuristics(padm_opts);
        }
        // Registered user heuristics, one row in the open reformulation
        // block (none registered: nothing printed).
        if (problem_.num_user_heuristics() > 0)
          {
            std::string names;
            for (const std::string& n : problem_.user_heuristic_names())
              names += (names.empty() ? "" : ", ") + n;
            std::cout << ::highs::bilevel::util::log_row("User heuristics",
                                                         names);
          }
        stamp_phase(prep_phases, "heuristic setup");
      }

std::string
HiGHSBilevelSolver::exit_msg(StatusCode code)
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

std::string
HiGHSBilevelSolver::algorithm_info()
      {
        return "HiGHS Bilevel Solver " + version()
          + " using " + ::highs::bilevel::util::hgs_version() + ".";
      }

void
HiGHSBilevelSolver::print_config_banner(const Options& options, RelaxationMode relaxation)
      {
        // The Configuration block -- first phase block of the run log (shape:
        // bilevel/data/log_layout.hpp).  ONE block, not the former five
        // sub-headings (Model / Search / Cuts / Heuristics / Overrides):
        // every row is a knob, and five headings for eight rows was the worst
        // offender in a log that mixed four indent levels.
        namespace lg = ::highs::bilevel::util;
        std::cout << "\n" << lg::log_brand(algorithm_info()) << "\n"
                  << copyright() << "\n\n";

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

        lg::log_footer_time_limit(double(options.time_limit()));
        std::cout << lg::log_title("Configuration")
                  << lg::log_row("Backend", options.packing_price_search()
                      ? "automatic (packing structure or KKT)" : "KKT (packing disabled)");
        if (!options.preset().empty())
          std::cout << lg::log_row("Preset", options.preset());
        std::cout << lg::log_row("Relaxation",
                                 relaxation == RelaxationMode::LP_LP
                                     ? "lp-lp" : "mip-lp");
        std::cout << lg::log_row(
          "Time limit", std::to_string((long long)options.time_limit()) + " s");
        std::cout << lg::log_row("Threads",
                                 std::to_string((long long)options.threads()));
        // Tree parallelism is its own switch (see Options::parallel_tree_);
        // say so whenever there is more than one thread, so a -j run
        // without it cannot be misread as a parallel tree search.
        if (options.threads() > 1)
          std::cout << lg::log_row("Tree search",
                                   options.parallel_tree() ? "parallel"
                                                           : "serial");
        // The root LP methods that race at this thread count (one entry:
        // no race); the Relaxation row in the Root block names the winner.
        {
          std::string methods;
          for (const std::string& m :
               HighsLpRelaxation::rootLpMethods(options.threads()))
            methods += (methods.empty() ? "" : ", ") + m;
          std::cout << lg::log_row("Root LP", methods);
        }
        if (options.random_seed() != 0)
          std::cout << lg::log_row(
            "Random seed", std::to_string((long long)options.random_seed()));
        for (const auto& kv : options.highs_options())
          std::cout << lg::log_row("HiGHS option", kv.first + "=" + kv.second);
        std::cout << lg::log_row("Branching", branching);
        // Restarts are NOT a CLI option: pure-pair models restart only on a
        // large tree improvement of the incumbent (HBS_PAIR_RESTART, logged
        // as "[pair-restart] incumbent trigger"), and they run stock only
        // when the SD-exact certificate binarizes the leader -- which
        // announces itself with its own line.  (docs/restart_policy.md)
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
        // Root aggregation is the ONLY surviving SD cut mechanism.
        // HBS_SD_EXACT outranks it where its certificate holds, but that is
        // per-instance STATE decided after this banner -- the firing path
        // prints its own line.  (docs/sd_lazy_modes.md)
        std::cout << lg::log_row("Strong duality",
                                 "root aggregation (permanent model rows)");
        // Printed only when switched off, so a default banner is unchanged.
        if (!options.builtin_root_heuristics())
          std::cout << lg::log_row("Root heuristics",
                                   "built-in off (user + HiGHS only)");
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

void
HiGHSBilevelSolver::run_native_bnb(const Options& options, Real prep_total)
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

        // A plain-LP model never reaches the root, so no Root block will
        // open and nothing downstream would close the Single-level
        // Reformulation block the driver opened.  Closing it here is exact:
        // everything that block reports is already done.
        if (!solves_as_mip)
          std::cout << ::highs::bilevel::util::log_phase_close() << "\n";

        // The user-owned node cadence's env value is the solve's, not the
        // process's: restored however run_mip leaves (no-op unless a kNode
        // user heuristic set it).
        struct RestoreUserNodeEnv
        {
          Problem& p;
          ~RestoreUserNodeEnv() { p.restore_user_node_env(); }
        } restore_user_node_env{problem_};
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
            namespace lg = ::highs::bilevel::util;
            std::cout << "\nLower level fully resolved by presolve -> KKT model "
                         "is a plain LP (no complementarity pairs).\n\n"
                      << lg::log_bold("Solving report") << "\n"
                      << lg::log_row("Status", exit_msg(status_))
                      << lg::log_row("Primal bound", pbuf)
                      << lg::log_row("Dual bound", dbuf)
                      << lg::log_row("Gap", status_ == StatusCode::OPTIMAL
                                              ? "0%" : "inf")
                      << lg::log_row("Timing", std::string(tbuf) + "s total")
                      << lg::log_row_cont(std::string(qbuf) +
                                          "s (preparation)")
                      << lg::log_row("Nodes",
                                     std::to_string((long long)nodes_explored_));
          }
      }

  } // namespace core
} // namespace highs::bilevel
