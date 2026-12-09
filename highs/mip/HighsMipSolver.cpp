/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsMipSolver.h"

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <iomanip>
#include <iostream>
#include <memory>
#include <mutex>
#include <numeric>
#include <sstream>
#include <thread>

#include "beers/core/det_effort.hpp"
#include "beers/data/env_flag.hpp"
#include "beers/data/log_layout.hpp"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsModelUtils.h"
#include "mip/HighsCliqueTable.h"
#include "beers/mip/HighsComplementarityBranching.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsDomain.h"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "mip/HighsImplications.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsSearch.h"
#include "mip/HighsSeparation.h"
#include "beers/mip/HighsTreeSearchDriver.h"
#include "mip/MipTimer.h"
#include "beers/util/HighsMemoryProbe.h"
#include "presolve/HPresolve.h"
#include "presolve/HighsPostsolveStack.h"
#include "presolve/PresolveComponent.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"

using std::fabs;

// A bilevel run names two statuses its own way (issue #156): the target
// stop as the solver reports it (Solver::exit_msg), and a ray as one of the
// relaxation, which does not decide the bilevel problem (the report's
// Reason row says so).  Every other status keeps HiGHS's name.
static std::string bilevelStatusText(HighsModelStatus status) {
  if (status == HighsModelStatus::kObjectiveTarget)
    return "Objective target reached";
  if (status == HighsModelStatus::kUnbounded) return "Unbounded relaxation";
  return utilModelStatusToString(status);
}

HighsMipSolver::HighsMipSolver(HighsCallback& callback,
                               const HighsOptions& options, const HighsLp& lp,
                               const HighsSolution& solution, bool submip,
                               HighsInt submip_level)
    : callback_(&callback),
      options_mip_(&options),
      model_(&lp),
      orig_model_(&lp),
      solution_objective_(kHighsInf),
      submip(submip),
      submip_level(submip_level),
      rootbasis(nullptr),
      pscostinit(nullptr),
      clqtableinit(nullptr),
      implicinit(nullptr) {
  timer_.setPrintfFlag(options_mip_->output_flag, options_mip_->log_to_console);
  assert(!submip || submip_level > 0);
  max_submip_level = 0;
  // Initialise empty terminator
  initialiseTerminator();
  assert(termination_status_ == HighsModelStatus::kNotset);
  if (solution.value_valid) {
#ifndef NDEBUG
    // MIP solver doesn't check row residuals, but they should be OK
    // so validate using assert
    bool valid, integral, feasible;
    assessLpPrimalSolution("For debugging: ", options, lp, solution, valid,
                           integral, feasible);
    assert(valid);
#endif
    // Initial solution can be infeasible, but need to set values for violation
    // and objective
    HighsCDouble quad_solution_objective_;
    // A pair model's point is judged on calculateRowValuesQuad activities
    // (nullptr makes solutionFeasible compute them), the ones
    // verifyComplementarityInOriginalSpace re-judges it on at the end if no
    // better point replaces it; plain MIP keeps the passed row values.
    const bool has_pairs = !orig_model_->bilevel_.pairs.empty() ||
                           !orig_model_->bilevel_.row_pairs.empty();
    solutionFeasible(orig_model_, solution.col_value,
                     has_pairs ? nullptr : &solution.row_value,
                     bound_violation_, row_violation_, integrality_violation_,
                     complementarity_violation_, quad_solution_objective_);
    solution_objective_ = double(quad_solution_objective_);
    solution_ = solution.col_value;
  }
}

HighsMipSolver::~HighsMipSolver() = default;


// One-time summary of the parallel configuration (before the restart loop).
// Raw tuning dump: -V only (BEERS_VERBOSE). The default view gets the wrapper's
// structured banner instead.
void HighsMipSolver::reportRunBanner() {
  // Honor output_flag: this dump goes to raw std::cout (it predates the
  // logging plumbing), so a silenced solve must skip it here -- the one
  // gate log_options would otherwise have applied (Appendix A residue).
  if (submip || !options_mip_->output_flag ||
      !beers::util::beers_env_on("BEERS_VERBOSE", false))
    return;
  const int nthreads = highs::parallel::num_threads();
  const bool has_pairs = !model_->bilevel_.pairs.empty() ||
                         !model_->bilevel_.row_pairs.empty();
  const bool tree_on = getMaxNumWorkers() > 1;
  // The loop HighsTreeSearchDriver selects.
  const bool tree_async = tree_on && has_pairs;
  std::cout << "[parallel] threads=" << nthreads
            << "  tree-search=" << (tree_on ? "on" : "off");
  if (tree_on) std::cout << (tree_async ? " (async)" : " (barrier)");
  std::cout << '\n';

  // Full effective configuration: the feature controls (options), then the
  // tree and cut settings.
  {
    std::cout << "[config] features";
    for (const auto& c : beers::core::feature_controls())
      std::cout << " " << c.name << "="
                << beers::core::feature_control_value(*options_mip_, c);
    std::cout << "\n";
  }
  std::cout << "[config] max-workers=" << getNumTreeWorkers() << "\n";
  std::cout << "[config] cuts compl="
            << beers::core::compl_cuts_enabled(*options_mip_)
            << " root="
            << beers::core::compl_root_cuts_lane(*options_mip_)
            << " node="
            << beers::core::compl_node_cuts_lane(*options_mip_)
            << " policy=" << complementarityBranchingPolicyName(*options_mip_)
            << " point=" << complementarityBranchingPointName(*options_mip_)
            << " freq=" << options_mip_->mip_complementarity_cut_frequency
            << " globalize="
            << options_mip_->bilevel_node_cut_globalization
            << " redcost="
            << options_mip_->bilevel_reduced_cost_tightening << "\n";
}

namespace {
// Baseline snapshot for the [root-timing] block: taken at the start of a
// root phase, deltas printed at its end (see reportRootTimingBlock).
struct RootTimingBaseline {
  double lp0, sep0, rc0, pr0, heur0, t0;
};
}  // namespace

// --- [root-timing] block (per root evaluation) --- diagnostic, -V only.
static void reportRootTimingBlock(const HighsMipSolver& solver,
                                  HighsInt& root_eval_index,
                                  const double root_timing_presolve,
                                  const double root_timing_setup,
                                  const RootTimingBaseline& base) {
  if (solver.submip ||
      !beers::util::beers_env_on("BEERS_VERBOSE", false))
    return;
  const HighsMipSolverData& mipdata = *solver.mipdata_;
  const double rt_total = solver.timer_.read() - base.t0;
  // evaluateRootLp time includes the compl redcost/probe calls made within
  // it; subtract them so root-lp shows the pure LP-solve+propagation time.
  const double rt_lp_phase = mipdata.root_lp_time_ - base.lp0;
  const double rt_sep = mipdata.root_sep_time_ - base.sep0;
  const double rt_rc = mipdata.compl_redcost_time_ - base.rc0;
  const double rt_pr = mipdata.root_probe_time_ - base.pr0;
  const double rt_lp = std::max(0.0, rt_lp_phase - rt_rc - rt_pr);
  // The root heuristics (PADM + greedy) run inside the user-solution
  // callback, which the fork invokes during root evaluation; time them
  // there and break them out here.
  const double rt_heur = mipdata.user_solution_cb_time_ - base.heur0;
  // "other" = trivial/feasibility-jump + root heuristics + propagation +
  // misc, i.e. the residual after the accounted sub-steps. Clamped: the
  // buckets approximate a partition of the root-phase wall time.
  const double rt_other = std::max(
      0.0, rt_total - rt_lp - rt_sep - rt_rc - rt_pr - rt_heur);
  // Single per-restart entry, printed as a two-column table rounded to 4
  // decimals. presolve/setup are one-time (shown only on the initial root).
  const std::ios_base::fmtflags _f = std::cout.flags();
  const std::streamsize _p = std::cout.precision();
  auto row = [](const char* name, double v) {
    std::cout << "  " << std::left << std::setw(14) << name << std::right
              << std::setw(10) << v << '\n';
  };
  std::cout << "[root-timing] restart=" << root_eval_index << '\n';
  std::cout << std::fixed << std::setprecision(4);
  std::cout << "  " << std::left << std::setw(14) << "component"
            << std::right << std::setw(10) << "time(s)" << '\n';
  if (root_eval_index == 0) {
    row("presolve", root_timing_presolve);
    row("setup", root_timing_setup);
  }
  row("root-lp", rt_lp);
  row("separation", rt_sep);
  row("compl-redcost", rt_rc);
  row("compl-probe", rt_pr);
  row("heuristics", rt_heur);
  row("other", rt_other);
  row("root(total)", rt_total);
  std::cout.flags(_f);
  std::cout.precision(_p);
  ++root_eval_index;
}

// One root evaluation phase (the body of run()'s restart target): pre-root
// heuristics, evaluateRootNode inside the explicit root-eval window, the
// [root-timing] diagnostic and the post-root cut aging.  Returns false when
// the solve must stop -- the caller performs cleanupSolve().
bool HighsMipSolver::runRootRestartPhase(HighsMipWorker& master_worker,
                                         HighsInt& root_eval_index,
                                         const double root_timing_presolve,
                                         const double root_timing_setup) {
  // Check limits have not been reached before evaluating root node
  if (mipdata_->checkLimits()) return false;
  // --- [root-timing] snapshot (start of the root phase) ---
  // Taken before the AfterSetup external-solution query because the root
  // heuristics (the user-solution callback) may fire at that origin.
  const RootTimingBaseline rt_base{
      mipdata_->root_lp_time_,       mipdata_->root_sep_time_,
      mipdata_->compl_redcost_time_, mipdata_->root_probe_time_,
      mipdata_->user_solution_cb_time_, timer_.read()};
  // Possibly query existence of an external solution
  if (!submip)
    mipdata_->queryExternalSolution(
        solution_objective_, kExternalMipSolutionQueryOriginAfterSetup);

  // Apply the trivial heuristics
  profiling_->start(kMipClockTrivialHeuristics);
  HighsModelStatus returned_model_status = mipdata_->trivialHeuristics();
  profiling_->stop(kMipClockTrivialHeuristics);
  if (modelstatus_ == HighsModelStatus::kNotset &&
      returned_model_status == HighsModelStatus::kInfeasible) {
    // trivialHeuristics can spot trivial infeasibility, so act on it
    modelstatus_ = returned_model_status;
    return false;
  }
  // Apply the feasibility jump heuristic (if enabled)
  if (options_mip_->mip_heuristic_run_feasibility_jump) {
    profiling_->start(kMipClockFeasibilityJump);
    HighsModelStatus returned_model_status = mipdata_->feasibilityJump();
    profiling_->stop(kMipClockFeasibilityJump);
    if (modelstatus_ == HighsModelStatus::kNotset &&
        returned_model_status == HighsModelStatus::kInfeasible) {
      // feasibilityJump can spot trivial infeasibility, so act on it
      modelstatus_ = returned_model_status;
      return false;
    }
  }
  // End of pre-root-node heuristics
  if (profiling_->mip_ && !submip)
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - starting evaluate root node\n",
                 timer_.read());
  profiling_->start(kMipClockEvaluateRootNode);
  // Explicit root-eval window for separators: mipdata_->num_nodes is only
  // flushed AFTER a plunge completes, so "num_nodes == 0" stays true for
  // every node of the first plunge -- separators that key root vs node
  // decisions (or persistent state, like the provisional SD cuts) on it
  // would misclassify those calls.  Restarts happen inside this window.
  mipdata_->root_eval_active_ = true;
  mipdata_->evaluateRootNode(master_worker);
  mipdata_->root_eval_active_ = false;
  // The handover from the root phase to the tree, stated once: everything
  // above is preparation reported in blocks, everything below is the tree
  // table and the report, at column 0.  Only for a bilevel model -- a
  // vanilla MIP has no root block to hand over from.
  // The block closes whatever the root's outcome: a time limit or an
  // optimal root inside it used to skip this whole branch, which dropped the
  // block's time line and its probe row and left the tree row that follows
  // under the Root title.  Only the handover itself needs a search to follow.
  if (!submip && !options_mip_->timeless_log &&
      model_->bilevel_.from_bilevel_driver())
  {
    // The complementarity probe has no row of its own in the root block --
    // it runs inside the root evaluation rather than reporting from it --
    // and on a pair model it is routinely the most expensive thing in that
    // block (0.10s of 0.12s on interKP-100-100-1-4), so a block that omits
    // it does not explain its own time.
    // Worth a row when it cost measurable time OR decided something: a probe
    // that ran, decided nothing and rounded to 0.00s explains no part of the
    // block's time and is one more line to read past.
    if (mipdata_->root_probe_decisions_ > 0 ||
        mipdata_->root_probe_time_ >= 0.005) {
      std::string v = std::to_string((long long)mipdata_->root_probe_decisions_)
                      + " side" +
                      (mipdata_->root_probe_decisions_ == 1 ? "" : "s") +
                      " decided";
      v += beers::util::log_paren(
          beers::util::log_secs(mipdata_->root_probe_time_));
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s",
                   beers::util::log_row("Compl. probe", v).c_str());
    }
    // A search follows: it gets a block of its own, like every phase before
    // it -- title here, the tree table as its body, its time line just
    // above the Solving report.  Otherwise the handover says why no search
    // follows: the tree table's one closing row comes next, and without a
    // line above it that row reads as the start of a search.
    if (modelstatus_ == HighsModelStatus::kNotset) {
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s\n%s",
                   beers::util::log_phase_close().c_str(),
                   beers::util::log_title("Branch-and-bound").c_str());
      // The tree that runs, under the first Branch-and-bound title of a
      // multi-threaded run: the Configuration block is printed before the
      // model exists and can only state the rule.
      if (!tree_search_reported_ && highs::parallel::num_threads() > 1) {
        tree_search_reported_ = true;
        const HighsInt workers = getNumTreeWorkers();
        const bool has_pairs = !model_->bilevel_.pairs.empty() ||
                               !model_->bilevel_.row_pairs.empty();
        std::string tree;
        if (workers > 1)
          tree = std::string("parallel, ") +
                 (has_pairs ? "asynchronous" : "barrier loop") +
                 ", " + std::to_string((long long)workers) + " workers";
        else
          tree = "serial";
        highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s",
                     beers::util::log_row("Tree search", tree).c_str());
      }
      beers::util::log_phase_begin();
      beers::util::log_plot_begin();
    } else {
      const std::string handover =
          modelstatus_ == HighsModelStatus::kTimeLimit
              ? "Time limit reached during the root"
              : "Stopped during the root: " +
                    bilevelStatusText(modelstatus_);
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                   "%s\n%s\n",
                   beers::util::log_phase_close().c_str(),
                   handover.c_str());
      // The tree view's table still records the root's state and the
      // final one (it replaces the tree table in every log but -V's).
      beers::util::log_plot_begin();
    }
  }
  profiling_->stop(kMipClockEvaluateRootNode);
  reportRootTimingBlock(*this, root_eval_index, root_timing_presolve,
                        root_timing_setup, rt_base);
  if (this->terminate()) {
    modelstatus_ = this->terminationStatus();
    return false;
  }
  if (profiling_->mip_ && !submip)
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - completed evaluate root node\n",
                 timer_.read());
  // age 5 times to remove stored but never violated cuts after root
  // separation
  profiling_->start(kMipClockPerformAging0);
  mipdata_->getCutPool().performAging();
  mipdata_->getCutPool().performAging();
  mipdata_->getCutPool().performAging();
  mipdata_->getCutPool().performAging();
  mipdata_->getCutPool().performAging();
  profiling_->stop(kMipClockPerformAging0);
  return true;
}

void HighsMipSolver::run() {
  modelstatus_ = HighsModelStatus::kNotset;
  max_submip_level = std::max(submip_level, max_submip_level);
  // Start the timer local to HighsMipSolver - independent of the
  // timer passed from Highs as a pointer that's used in
  // HighsProfiling
  this->timer_.start();
  improving_solution_file_ = nullptr;
  if (!submip && options_mip_->mip_improving_solution_file != "")
    improving_solution_file_ =
        fopen(options_mip_->mip_improving_solution_file.c_str(), "w");

  mipdata_ = decltype(mipdata_)(new HighsMipSolverData(*this));
  for (HighsInt iLp = 0; iLp < static_cast<HighsInt>(mipdata_->lps.size());
       iLp++)
    mipdata_->lps[iLp].setProfiling(this->profiling_);
  assert(profiling_);
  // The solve time clock shouldn't be running on entry
  assert(!profiling_->running(kSolveTime));
  // Wall time of the top-level presolve and setup phases, surfaced once in the
  // first [root-timing] block below (always on, independent of MIP profiling).
  double root_timing_presolve = 0.0;
  double root_timing_setup = 0.0;
  profiling_->start(kPresolveTime);
  profiling_->start(kMipClockInit);
  mipdata_->init();
#ifdef HIGHS_DEBUGSOL
  mipdata_->debugSolution.activate();
  bool debugSolActive = false;
  std::swap(mipdata_->debugSolution.debugSolActive, debugSolActive);
#endif
  profiling_->stop(kMipClockInit);
  profiling_->start(kMipClockRunPresolve);
  double compl_presolve_time = 0.0;
  {
    extern thread_local double hpresolve_compl_time_global;
    hpresolve_compl_time_global = 0.0;  // measure just this presolve
    const double _t0 = timer_.read();
    mipdata_->runMipPresolve(options_mip_->presolve_reduction_limit);
    root_timing_presolve = timer_.read() - _t0;
    compl_presolve_time = hpresolve_compl_time_global;
  }
  profiling_->stop(kMipClockRunPresolve);
  profiling_->stop(kPresolveTime);
  // Presolve timing split: total wall time and the complementarity-presolve
  // portion (the rest is the generic HiGHS presolve rounds). Only when the
  // model has complementarity pairs, and not for sub-MIPs / timeless logging
  // (keeps the reference test output deterministic).
  if (!submip && !options_mip_->timeless_log &&
      model_->bilevel_.from_bilevel_driver()) {
    // The Presolve row of the KKT model block the driver opened: the model as
    // it will actually be solved, plus what presolve cost.  The
    // regular/complementarity split only says something when the model HAS
    // pairs; the exact-SD form dropped them, so it gets the total alone
    // rather than a "complementarity 0.00s" that is true by construction.
    const bool has_pairs = !model_->bilevel_.pairs.empty() ||
                           !model_->bilevel_.row_pairs.empty();
    const long long pairs =
        (long long)(model_->bilevel_.pairs.size() +
                    model_->bilevel_.row_pairs.size());
    std::string value = std::to_string(model_->num_row_) + " rows, " +
                        std::to_string(model_->num_col_) + " cols, " +
                        std::to_string(
                            (long long)model_->a_matrix_.value_.size()) +
                        " nonzeros";
    if (pairs) value += ", " + std::to_string(pairs) + " compl. pairs";
    // The two rows answer different questions: this one is the model as it
    // will be solved and what presolve cost IN TOTAL, the next is what
    // happened to the complementarity pairs -- so the complementarity share
    // of the time belongs to that one, next to the census it explains.
    (void)has_pairs;
    highsLogUser(
        options_mip_->log_options, HighsLogType::kInfo, "%s",
        beers::util::log_row(
            "Presolve", value + beers::util::log_paren(
                                    beers::util::log_secs(
                                        root_timing_presolve)))
            .c_str());
    if (mipdata_->compl_col_total_ || mipdata_->compl_row_total_) {
      // The scratch FBBT pass of the complementarity tighten is skipped on
      // models over its work budget; say so, because every certificate it
      // would have supplied is then missing.  Silent when nothing skipped.
      int64_t fbbt_calls = 0, fbbt_budget = 0, fbbt_dried = 0, ub_commits = 0,
              ub_suppressed = 0;
      presolve::complScratchFbbtCounts(fbbt_calls, fbbt_budget, fbbt_dried,
                                       ub_commits, ub_suppressed);
      std::string skips;
      // Finite dual-member upper bounds committed from the scratch pass
      // (the stationarity FBBT the front end used to run as "C3").
      if (ub_commits > 0)
        skips += ", " + std::to_string((long long)ub_commits) +
                 " member ub" + (ub_commits == 1 ? "" : "s") + " committed";
      // Finite upper bounds on the follower's FREE duals, committed by the
      // early pass before the initial sweep (C3's free-dual half); -V adds
      // the pass's wall time.
      int64_t fd_commits = 0, fd_budget = 0;
      double fd_secs = 0.0;
      presolve::complFreeDualCounts(fd_commits, fd_budget, fd_secs);
      if (fd_commits > 0)
        skips += ", " + std::to_string((long long)fd_commits) +
                 " free-dual ub" + (fd_commits == 1 ? "" : "s") +
                 " committed";
      if (fd_budget > 0)
        skips += ", free-dual pass over budget";
      if (beers::util::beers_verbose() &&
          (fd_commits > 0 || fd_budget > 0)) {
        char buf[48];
        std::snprintf(buf, sizeof(buf), " (free-dual pass %.3fs)", fd_secs);
        skips += buf;
      }
      // -V / BEERS_PADM_DEBUG only: commits skipped because the pair's primal
      // side was already resolved (the fixed-side-mu guard)
      if (ub_suppressed > 0 &&
          (beers::util::beers_verbose() ||
           beers::util::beers_env_on("BEERS_PADM_DEBUG", false)))
        skips += ", " + std::to_string((long long)ub_suppressed) +
                 " suppressed (primal side resolved)";
      if (fbbt_budget > 0)
        skips += ", scratch FBBT over budget in " +
                std::to_string((long long)fbbt_budget) + " of " +
                std::to_string((long long)fbbt_calls) + " tighten calls";
      const std::string census =
          std::to_string(mipdata_->compl_col_total_) + " column (" +
          std::to_string(mipdata_->compl_col_kept_) + " kept), " +
          std::to_string(mipdata_->compl_row_total_) + " row (" +
          std::to_string(mipdata_->compl_row_kept_) + " kept)" + skips +
          beers::util::log_paren(
              beers::util::log_secs(compl_presolve_time));
      highsLogUser(
          options_mip_->log_options, HighsLogType::kInfo, "%s",
          beers::util::log_row("Compl. presolve", census).c_str());
    }
  }
  // SD/EF finalization: derive the aggregated strong-duality row on the
  // freshly presolved model and append it (plus the regime corners) as
  // permanent rows, before runSetup builds any row-indexed structure.  It
  // runs HERE, after the presolve line above, so its own summary line follows
  // the phase it comes after; it self-gates on the template and on
  // modelstatus_ being unset, which the early return below also requires.
  mipdata_->finalizeRootModel();
  if (profiling_->mip_ && !submip)
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - completed presolve\n", timer_.read());
  // Identify whether time limit has been reached (in presolve)
  if (modelstatus_ == HighsModelStatus::kNotset &&
      timer_.read() >= options_mip_->time_limit)
    modelstatus_ = HighsModelStatus::kTimeLimit;
  // A sub-MIP whose tree has stopped (tree_stop, which presolve polls too)
  // ends here with the status its next limit check would give, without the
  // setup and root on the model a stopped presolve leaves.
  if (modelstatus_ == HighsModelStatus::kNotset && tree_stop &&
      tree_stop->load(std::memory_order_relaxed))
    modelstatus_ = HighsModelStatus::kInterrupt;

  if (modelstatus_ != HighsModelStatus::kNotset) {
    // Presolve settled it: no root block will open, so nothing else would
    // close the Single-level Reformulation block the driver opened.
    if (!submip && model_->bilevel_.from_bilevel_driver())
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s\n",
                   beers::util::log_phase_close().c_str());
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "Presolve: %s\n",
                 utilModelStatusToString(modelstatus_).c_str());
    if (modelstatus_ == HighsModelStatus::kOptimal) {
      mipdata_->lower_bound = 0;
      mipdata_->upper_bound = 0;
      mipdata_->transformNewIntegerFeasibleSolution(std::vector<double>());
      mipdata_->saveReportMipSolution();
    }
    cleanupSolve();
    return;
  }

  profiling_->start(kSolveTime);
  if (profiling_->mip_ && !submip)
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - starting  setup\n", timer_.read());
  profiling_->start(kMipClockRunSetup);
#ifdef HIGHS_DEBUGSOL
  mipdata_->debugSolution.debugSolActive = debugSolActive;
#endif
  {
    const double _t0 = timer_.read();
    mipdata_->runSetup();
    root_timing_setup = timer_.read() - _t0;
  }
  profiling_->stop(kMipClockRunSetup);
  if (profiling_->mip_ && !submip)
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - completed setup\n", timer_.read());

  if (mipdata_->getDomain().infeasible()) {
    cleanupSolve();
    return;
  }
  // Initialise master worker.
  mipdata_->workers.emplace_back(
      *this, &mipdata_->getLp(), &mipdata_->getDomain(),
      &mipdata_->getCutPool(), &mipdata_->getConflictPool(),
      &mipdata_->getPseudoCost());

  HighsMipWorker& master_worker = mipdata_->workers[0];

  // One-time summary of the parallel configuration (before the restart
  // loop); -V only (see reportRunBanner).
  reportRunBanner();
  // Resolve the complementarity branching policy once per solve, so a
  // misspelt mip_complementarity_branching_policy is reported even when the
  // solve never branches on a pair.
  if (!submip && (!model_->bilevel_.pairs.empty() ||
                  !model_->bilevel_.row_pairs.empty()))
    complementarityBranchingCheckOptions(*options_mip_);

  // Index of the current root evaluation: 0 for the initial root, then
  // incremented on every restart (the root is re-evaluated per restart).
  HighsInt root_eval_index = 0;

restart:
  if (modelstatus_ == HighsModelStatus::kNotset) {
    // Root evaluation (initial root and every restart), including the
    // [root-timing] diagnostic; see runRootRestartPhase.
    if (!runRootRestartPhase(master_worker, root_eval_index,
                             root_timing_presolve, root_timing_setup)) {
      cleanupSolve();
      return;
    }
  }
  if (mipdata_->nodequeue.empty() || mipdata_->checkLimits()) {
    cleanupSolve();
    return;
  }

  mipdata_->updateLowerBound(mipdata_->nodequeue.getBestLowerBound());
  // The node-0 row reports the state the root hands over, so it names the lane
  // that produced the incumbent it prints.  Every display line a root lane
  // would have emitted is suppressed for a bilevel model, so this is the only
  // place that letter can appear; without it the row's Src is blank and the
  // owner of the root incumbent is unrecoverable from the log.
  // Vanilla keeps upstream's sourceless handover row: there every lane prints
  // its own line as it fires, so the letter is already in the table and
  // repeating it here would restate a solution that is not new.
  mipdata_->printDisplayLine(model_->bilevel_.from_bilevel_driver()
                                 ? mipdata_->incumbent_source_
                                 : kSolutionSourceNone);

  // The tree search itself (workers, per-node steps, sync, restarts, both
  // loops) lives in HighsTreeSearchDriver; one instance per root evaluation.
  {
    HighsTreeSearchDriver driver(*this, master_worker);
    if (driver.run()) goto restart;
  }

  cleanupSolve();
}

// Diagnostic and instrumentation reporting at the end of a solve: the
// per-worker busy/idle profile, the final
// per-separator cut totals flush, the BEERS_NODE_PROFILE breakdown and the
// BEERS_LAMBDA_CLEANUP_STATS line.  Everything here is either env-gated or
// output_flag-gated; none of it affects the solution or the model status.
void HighsMipSolver::reportSolveDiagnostics() {
// Per-worker busy time / idleness (only meaningful when >1 worker ran).
if (!submip && options_mip_->output_flag &&
    mipdata_->worker_busy_time_.size() > 1) {
  double busiest = 0.0, total = 0.0;
  for (double b : mipdata_->worker_busy_time_) {
    busiest = std::max(busiest, b);
    total += b;
  }
  if (busiest > 0.0) {
    // std::cout from inside libhighs reaches the process's stdout whatever
    // the embedder set log_to_console / log_stream / the user log callback
    // to.  This block is not behind a BEERS_* gate (the [node-profile] one
    // below is), so it is on the default path and belongs in the log
    // stream.  Assembled into one string so the line stays atomic, and
    // emitted at kInfo, which carries no prefix -- the bytes are unchanged
    // for the default output_flag=true runs.
    std::ostringstream line;
    line << "[worker-profile] busiest=" << busiest << "s";
    for (size_t i = 0; i < mipdata_->worker_busy_time_.size(); ++i) {
      const double b = mipdata_->worker_busy_time_[i];
      line << "  w" << i << "=" << b << "s(idle "
           << (100.0 * (busiest - b) / busiest) << "%)";
    }
    line << "\n";
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s",
                 line.str().c_str());
  }
}
// Node points the parallel tree deferred to the heuristic hook
// (HighsMipSolverData::runDeferredNodeQueries); -V only.
if (!submip && options_mip_->output_flag && beers::util::beers_verbose()) {
  std::lock_guard<std::mutex> lk(mipdata_->deferred_node_mx_);
  if (mipdata_->deferred_node_buffered_ > 0)
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "[node-hook] deferred node points: buffered=%lld "
                 "evicted=%lld replayed=%lld discarded=%lld "
                 "unreplayed=%lld syncs=%lld max-per-sync=%lld\n",
                 (long long)mipdata_->deferred_node_buffered_,
                 (long long)mipdata_->deferred_node_evicted_,
                 (long long)mipdata_->deferred_node_replayed_,
                 (long long)mipdata_->deferred_node_discarded_,
                 (long long)mipdata_->deferred_node_queries_.size(),
                 (long long)mipdata_->deferred_node_syncs_,
                 (long long)mipdata_->deferred_node_max_per_sync_);
}
// Final cut summary: how many cuts each separator family added (root
// separation + all workers).  Live worker separation objects are flushed
// here; the root-separation object flushed on destruction at the end of
// root evaluation.
if (!submip) {
  // Flush worker cut stats into sepa_cut_totals; the per-family counts are
  // reported in the solving report's "Cuts" section (see solvingReport).
  for (HighsMipWorker& worker : mipdata_->workers)
    if (worker.sepa_ptr_) worker.sepa_ptr_->flushCutStats();
}
if (!submip && std::getenv("BEERS_NODE_PROFILE") && mipdata_->node_eval_count_) {
  const double p = mipdata_->node_prop_time_;
  const double l = mipdata_->node_lp_time_;
  const int64_t n = mipdata_->node_eval_count_;
  const int64_t bc = mipdata_->node_prop_boundchg_;
  const int64_t inf = mipdata_->node_prop_infeas_;
  const int64_t lpc = mipdata_->node_lp_calls_;
  const int64_t lpi = mipdata_->node_lp_iters_;
  if (lpc) {
    std::cout << "[node-profile] LP-CALLS=" << lpc << "  " << (1e3 * l / lpc)
              << "ms/call  " << (double(lpi) / lpc) << " iters/call  "
              << (lpi ? 1e3 * l / lpi : 0.0) << "ms/iter  (calls/node="
              << (double(lpc) / n) << ")\n";
    const auto* h = mipdata_->node_lp_iter_hist_;
    std::cout << "[node-profile]   iters/call hist: 0=" << (100.0 * h[0] / lpc)
              << "% 1=" << (100.0 * h[1] / lpc) << "% 2=" << (100.0 * h[2] / lpc)
              << "% 3=" << (100.0 * h[3] / lpc) << "% 4-7=" << (100.0 * h[4] / lpc)
              << "% 8-15=" << (100.0 * h[5] / lpc) << "% 16-31="
              << (100.0 * h[6] / lpc) << "% 32+=" << (100.0 * h[7] / lpc) << "%\n";
    const double fl = mipdata_->node_lp_flush_time_;
    const double sv = mipdata_->node_lp_solve_time_;
    const double ex = l - fl - sv;
    std::cout << "[node-profile]   resolveLp split/call: flush="
              << (1e3 * fl / lpc) << "ms  solve(optimizeLp)=" << (1e3 * sv / lpc)
              << "ms  extract(rest)=" << (1e3 * ex / lpc) << "ms\n";
  }
  std::cout << "[node-profile] nodes=" << n << "  entry-propagate=" << p
            << "s (" << (1e3 * p / n) << "ms/node)  node-lp=" << l << "s ("
            << (1e3 * l / n) << "ms/node)  prop/lp="
            << (l > 0 ? p / l : 0.0) << "  yield: boundchg/node="
            << (double(bc) / n) << "  infeas-prune="
            << (100.0 * inf / n) << "% of nodes\n";
  {
    const double et = mipdata_->node_eval_total_time_;
    const double bt = mipdata_->node_branch_time_;
    const double inEvalResidual = et - l - p;  // bookkeeping inside eval
    std::cout << "[node-profile]   RESIDUAL split: eval-total=" << et << "s ("
              << (1e3 * et / n) << "ms/node)  of which lp=" << l
              << "s prop=" << p << "s in-eval-bookkeeping=" << inEvalResidual
              << "s (" << (1e3 * inEvalResidual / n) << "ms/node)\n";
    std::cout << "[node-profile]   RESIDUAL split: branch-total=" << bt
              << "s (" << (1e3 * bt / n)
              << "ms/node, incl strong-branch LPs + child open)\n";
    const double fl = mipdata_->node_flush_time_;
    const double pr = mipdata_->node_prelp_other_time_;
    const double postbk = inEvalResidual - fl - pr;  // storeBasis+estimate+aging+compl-check
    std::cout << "[node-profile]     in-eval-bookkeeping split: flushDomain+objlim="
              << fl << "s (" << (1e3 * fl / n)
              << "ms/node) symmetry+inference=" << pr << "s post-LP(store+estimate+aging+complchk)="
              << postbk << "s (" << (1e3 * postbk / n) << "ms/node)\n";
    const double cm = mipdata_->node_commit_time_;
    const double es = mipdata_->node_estimate_time_;
    std::cout << "[node-profile]       post-LP split: commitSolve(storeBasis+"
                 "performAging)="
              << cm << "s (" << (1e3 * cm / n)
              << "ms/node) estimate+getBasis=" << es << "s ("
              << (1e3 * es / n) << "ms/node) complchk+fracint+other="
              << (postbk - cm - es) << "s\n";
    const double rc = mipdata_->node_redcost_time_;
    std::cout << "[node-profile]       post-LP redcost-fixing block: time=" << rc
              << "s (" << (1e3 * rc / n) << "ms/node)  yield: boundchg/node="
              << (double(mipdata_->node_redcost_boundchg_) / n)
              << "  infeas-prune=" << mipdata_->node_redcost_infeas_
              << " nodes (" << (100.0 * mipdata_->node_redcost_infeas_ / n)
              << "%)\n";
    // Search-loop driver clocks (serial only): where the wall outside the
    // node LP goes. eval1 = the per-queue-node evaluateNode BEFORE the dive
    // (redundant re-solve of the freshly installed node); theDive = the
    // dive() loop (evaluateNode+branch chain); sepa = node cut separation +
    // storeBasis + basis-consistency; prune/plunge/heur as named.
    const double dq = mipdata_->drv_queue_time_;
    const double ds = mipdata_->drv_sepa_time_;
    const double dp = mipdata_->drv_prune_time_;
    const double dpl = mipdata_->drv_plunge_time_;
    const double driverSum = dq + ds + dp + dpl;
    std::cout << "[node-profile]   SEARCH-LOOP segments(s): queue-pop/push="
              << dq << " sepa+storeBasis=" << ds << " prune+backtrack=" << dp
              << " backtrackPlunge=" << dpl << "  (sum=" << driverSum << "s, "
              << (1e3 * driverSum / n) << "ms/node)\n";
    std::cout << "[node-profile]     sepa+storeBasis breakdown: separate()="
              << mipdata_->drv_sepa_separate_time_
              << "s storeBasis+consistency="
              << mipdata_->drv_sepa_basis_time_ << "s\n";
  }
  const int64_t cc = mipdata_->compl_prop_calls_;
  if (cc)
    std::cout << "[node-profile]   of which compl-propagate: "
              << mipdata_->compl_prop_time_ << "s over " << cc
              << " calls  yield: changes/call="
              << (double(mipdata_->compl_prop_changes_) / cc)
              << "  infeas-prune=" << mipdata_->compl_prop_infeas_
              << " calls\n";
}
// BEERS_PAIR_BRANCH_STATS: how many tree nodes were branched on a
// complementarity pair, against the node count.
if (!submip && std::getenv("BEERS_PAIR_BRANCH_STATS"))
  highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
               "[pair-branch] %lld of %lld nodes branched on a pair\n",
               (long long)mipdata_->pair_branchings_.load(),
               (long long)mipdata_->num_nodes);
// BEERS_FACE_CANON_STATS: the branching-point strategies' face LPs and what
// the engine did with their points, summed over the searches of this solve.
if (!submip && std::getenv("BEERS_FACE_CANON_STATS")) {
  HighsComplBranchPointStats& fs = mipdata_->compl_branch_point_stats_;
  std::lock_guard<std::mutex> lock(fs.mutex);
  if (fs.lp.calls > 0)
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "[face-canon] calls %lld ok %lld iters %lld fail_status %lld "
                 "fail_obj %lld seconds %.3f setup %.3f rebuilds %lld used "
                 "%lld resolved %lld incumbents %lld prunes %lld fallback "
                 "%lld ticks %.4g dd_nonbasic %lld\n",
                 fs.lp.calls, fs.lp.ok, fs.lp.iters, fs.lp.fail_status,
                 fs.lp.fail_obj, fs.lp.seconds, fs.lp.setup_seconds,
                 fs.lp.rebuilds, fs.used, fs.resolved, fs.incumbents,
                 fs.prunes, fs.fallback, fs.lp.ticks, fs.lp.dd_nonbasic);
  // The face lane's anatomy (the PR #49 node-LP engine's face route).
  if (fs.lp.calls > 0) {
    const HighsLpRelaxation::FaceCanonStats& l = fs.lp;
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "[face-canon-lane] warm %lld hist %lld,%lld,%lld,%lld,%lld,"
                 "%lld,%lld,%lld edits col %lld row %lld path_cols %lld "
                 "fix_flips %lld row_fix_flips %lld same_point %lld t_bounds "
                 "%.3f t_edits %.3f t_solve %.3f t_extract %.3f node_starts "
                 "%lld node_start_iters %lld node_start_offs %lld\n",
                 l.warm_solves, l.hist[0], l.hist[1], l.hist[2], l.hist[3],
                 l.hist[4], l.hist[5], l.hist[6], l.hist[7], l.edit_cols,
                 l.edit_rows, l.path_cols, l.fix_flips, l.row_fix_flips,
                 l.same_point, l.t_bounds, l.t_edits, l.t_solve, l.t_extract,
                 l.node_starts, l.node_start_iters, l.node_start_offs);
  }
}
// Gated like every other diagnostic in cleanupSolve(): now that the feature
// is default-ON this would otherwise write to stdout on every solve of a
// pair-carrying model, ignoring output_flag/log_options -- a behaviour
// change for library consumers and for anything parsing solver output.
if (!submip && options_mip_->bilevel_dual_cleanup &&
    std::getenv("BEERS_LAMBDA_CLEANUP_STATS")) {
  const auto& lc = mipdata_->lambda_cleanup_;
  // repair_attempts_ in the gate too: the user-solution repair can fire at
  // the root of a solve that never branches (atlanta-ip closes at 0 nodes),
  // where calls_ is 0 and the line would otherwise be suppressed.
  if (lc.calls_ || lc.refused_ || lc.repair_attempts_)
    std::cout << "[lambda-cleanup] calls=" << lc.calls_
              << " lp-iters=" << lc.lp_iters_ << " time=" << lc.time_
              << "s update-time=" << lc.update_time_
              << "s solve-time=" << lc.solve_time_
              << "s pass-time=" << lc.pass_time_
              << "s extract-time=" << lc.extract_time_
              << "s solve-calls=" << lc.solve_calls_
              << " sparse-calls=" << lc.sparse_calls_
              << " bounds-changed/skipped=" << lc.bounds_changed_ << "/" << lc.bounds_skipped_
              << " costs-changed/skipped=" << lc.costs_changed_ << "/" << lc.costs_skipped_
              << " rows-changed/skipped=" << lc.rows_changed_ << "/" << lc.rows_skipped_
              << " cold-retries=" << lc.retries_cold_
              << " fallbacks=" << lc.fallbacks_ << " (infeas="
              << lc.fallback_infeasible_
              << " iterlim=" << lc.fallback_iterlimit_
              << " timelim=" << lc.fallback_timelimit_
              << " error=" << lc.fallback_error_ << ")"
              << " backoff-skips=" << lc.backoff_skips_
              << " refused=" << lc.refused_
              << " infeas-prunes=" << lc.infeas_prunes_
              << " prune-rechecks=" << lc.prune_rechecks_
              << " gap-zero-nodes=" << lc.gapzero_nodes_
              << " incumbent-attempts=" << lc.incumbent_attempts_
              << " accepted=" << lc.incumbents_
              << " picks-changed=" << lc.picks_changed_
              << " pairs-zeroed/violated=" << lc.pairs_zeroed_ << "/"
              << lc.pairs_violated_
              << " usersol-repair=" << lc.repair_attempts_
              << " (within-tol=" << lc.repair_within_tol_
              << " accepted=" << lc.repair_accepted_
              << " over-tol=" << lc.repair_over_tol_
              << " lp-failed=" << lc.repair_lp_failed_
              << " lp-iters=" << lc.repair_lp_iters_
              << " cold-retries=" << lc.repair_retries_cold_
              << " time=" << lc.repair_time_ << "s"
              << " max-residual=" << lc.repair_max_residual_ << ")\n";
}
}

// Verify the reported original-space solution against the ORIGINAL model's
// complementarity pairs, storing the counts in
// complementarity_num_violated_ / complementarity_violation_.  Returns true
// when the model HAS pairs but the solution could not be lined up against the
// original columns, i.e. the check never ran -- the caller fails closed on
// that, exactly as on a real violation.
bool HighsMipSolver::verifyComplementarityInOriginalSpace(bool havesolution) {
// Cleared before the check below so the values can never be stale from an
// earlier cleanupSolve on this object -- they now feed the model status,
// not just a log line.
complementarity_num_violated_ = 0;
complementarity_violation_ = 0.0;
// Verify the original-space solution against the ORIGINAL model's
// complementarity pairs (column- and row-based).  The search checks pairs
// in the presolved space; a violation here means a presolve reduction or
// pair remapping lost a complementarity, so warn loudly.
// A model WITH pairs whose solution we cannot line up against the original
// columns has not been verified at all.  Leaving complementarity_violation_
// at 0 in that case reports "no violation" for a check that never ran, so
// record it and fail closed below.
const bool have_orig_pairs = !orig_model_->bilevel_.pairs.empty() ||
                             !orig_model_->bilevel_.row_pairs.empty();
bool complementarity_unverified =
    havesolution && have_orig_pairs &&
    (HighsInt)solution_.size() != orig_model_->num_col_;
if (complementarity_unverified)
  highsLogUser(options_mip_->log_options, HighsLogType::kWarning,
               "cannot verify complementarity: solution has %d entries but "
               "the original model has %d columns\n",
               (int)solution_.size(), (int)orig_model_->num_col_);
if (havesolution && (HighsInt)solution_.size() == orig_model_->num_col_ &&
    have_orig_pairs) {
  // Same tolerance and measure as the search's acceptance gate
  // (complementarityFeasible): a pair holds when one part is zero to
  // within mip_feasibility_tolerance, i.e. min(|a|,|b|) <= ctol.  Each part
  // is a bound or row residual, so this is the row/bound feasibility test of
  // the disjunction, in the same units.  The product |a*b| is deliberately
  // not tested: it mixes the units of both parts and flags complementary
  // points whose dual is large.
  const double ctol = options_mip_->mip_feasibility_tolerance;
  HighsInt num_viol = 0;
  double max_viol = 0.0;
  HighsInt max_viol_first = -1, max_viol_second = -1;
  double max_viol_a = 0.0, max_viol_b = 0.0;
  for (const auto& pair : orig_model_->bilevel_.pairs) {
    if (pair.first >= (HighsInt)solution_.size() ||
        pair.second >= (HighsInt)solution_.size())
      continue;
    // a = s-side RESIDUAL from the pair's reference bound (== value for
    // the historic lower-side-at-zero pairs); the verdict is
    // solutionFeasible's (complPairViolation)
    const double a = pair.at_upper
                         ? pair.bound_val - solution_[pair.first]
                         : solution_[pair.first] - pair.bound_val;
    const double b = solution_[pair.second];
    const double viol = complPairViolation(
        solution_[pair.first], pair.bound_val, pair.at_upper, b, ctol);
    if (viol > ctol) {
      ++num_viol;
      if (viol > max_viol) {
        max_viol = viol;
        max_viol_first = pair.first;
        max_viol_second = pair.second;
        max_viol_a = a;
        max_viol_b = b;
      }
    }
  }
  // Row activities from calculateRowValuesQuad: the activities
  // solutionFeasible judged this point on when it was accepted (every
  // original-space caller passes calculateRowValuesQuad values, or none).  A
  // plain-double product drifts by several ulps on a long row with large
  // terms, and at |b| ~ 1e10 one ulp exceeds the 1e-6 tolerance, so the
  // final check could otherwise overturn a point the incumbent gate
  // accepted, or pass one it rejected (issue #38).
  std::vector<double> activity;
  if (!orig_model_->bilevel_.row_pairs.empty() &&
      calculateRowValuesQuad(*orig_model_, solution_, activity) !=
          HighsStatus::kOk) {
    // Not checked at all (release builds, a row-wise matrix -- sizes are
    // guarded above): fail closed, as for a size mismatch.
    complementarity_unverified = true;
    highsLogUser(options_mip_->log_options, HighsLogType::kWarning,
                 "cannot verify row complementarity: row activities of the "
                 "original model could not be computed\n");
  } else if (!orig_model_->bilevel_.row_pairs.empty()) {
    for (const auto& pair : orig_model_->bilevel_.row_pairs) {
      HighsInt row = pair.first;
      if (row < 0 || row >= orig_model_->num_row_ ||
          pair.second >= (HighsInt)solution_.size())
        continue;
      // residual from the pair's stored reference bound -- this loop runs
      // in the ORIGINAL model space, where the registration snapshot is
      // authoritative
      const double a = activity[row];
      const double resid = pair.at_upper ? pair.bound_val - a
                                         : a - pair.bound_val;
      const double dual = solution_[pair.second];
      const double viol =
          complPairViolation(a, pair.bound_val, pair.at_upper, dual, ctol);
      if (viol > ctol) {
        ++num_viol;
        if (viol > max_viol) {
          max_viol = viol;
          max_viol_first = row;
          max_viol_second = pair.second;
          max_viol_a = resid;
          max_viol_b = dual;
        }
      }
    }
  }
  // Stored unconditionally (0 if no violations) so it always has a
  // meaningful value for solvingReport's Solution status block, not
  // just when something is wrong.
  complementarity_num_violated_ = num_viol;
  complementarity_violation_ = max_viol;
  if (num_viol > 0)
    highsLogUser(options_mip_->log_options, HighsLogType::kWarning,
                 "MIP solution violates %d complementarity pair(s) of the "
                 "original model (max violation %g, at pair "
                 "col/row=%d,col=%d with terms %g and %g)\n",
                 (int)num_viol, max_viol, (int)max_viol_first,
                 (int)max_viol_second, max_viol_a, max_viol_b);
}
  return complementarity_unverified;
}

// Turn the search results into the reported bounds and the final model
// status: the (integrality-rounded) dual bound, the primal bound, the node
// and iteration counts, the maximization sense flip, and the status decision
// itself -- including the complementarity override that must beat any status
// set earlier in the solve.
void HighsMipSolver::finalizeModelStatus(bool feasible, bool havesolution,
                                         bool complementarity_failed,
                                         bool search_incumbent) {
dual_bound_ = mipdata_->lower_bound;
if (mipdata_->objectiveFunction.isIntegral()) {
  double rounded_lower_bound =
      std::ceil(mipdata_->lower_bound *
                    mipdata_->objectiveFunction.integralScale() -
                mipdata_->feastol) /
      mipdata_->objectiveFunction.integralScale();
  dual_bound_ = std::max(dual_bound_, rounded_lower_bound);
}
dual_bound_ += model_->offset_;
primal_bound_ = mipdata_->upper_bound + model_->offset_;
node_count_ = mipdata_->num_nodes;
total_lp_iterations_ = mipdata_->total_lp_iterations;
dual_bound_ = std::min(dual_bound_, primal_bound_);
// A ray of a bilevel model's relaxation bounds nothing (issue #156).
if (modelstatus_ == HighsModelStatus::kUnbounded &&
    orig_model_->bilevel_.from_bilevel_driver())
  dual_bound_ = -kHighsInf;
primal_dual_integral_ = mipdata_->primal_dual_integral.value;

// adjust objective sense in case of maximization problem
if (orig_model_->sense_ == ObjSense::kMaximize) {
  dual_bound_ = -dual_bound_;
  primal_bound_ = -primal_bound_;
}

// Bilevel models: a kOptimal set from a stored point the search never
// accepted (restart presolve, objective_bound cutoff) and that fails the
// original-space check claims a solution there is none of; decide it as if
// no status had been set (kInfeasible, or kSolveError on a failed pair).
const bool pair_model = !orig_model_->bilevel_.pairs.empty() ||
                        !orig_model_->bilevel_.row_pairs.empty();
if (pair_model && modelstatus_ == HighsModelStatus::kOptimal &&
    !search_incumbent && !feasible)
  modelstatus_ = HighsModelStatus::kNotset;

// A node the tree closed without an LP answer (HighsSearch::branch, a node
// with every pair and integer column fixed): an exhausted tree proves neither
// optimality nor infeasibility unless the incumbent is within the
// optimality limit of that node's bound.
{
  const double unsolved_lb =
      mipdata_->unsolved_node_lb_.load(std::memory_order_relaxed);
  if (unsolved_lb < kHighsInf &&
      (modelstatus_ == HighsModelStatus::kNotset ||
       modelstatus_ == HighsModelStatus::kInfeasible) &&
      !(feasible && havesolution &&
        unsolved_lb >= mipdata_->optimality_limit)) {
    highsLogUser(options_mip_->log_options, HighsLogType::kWarning,
                 "A node with lower bound %g was closed without an LP "
                 "answer: the search is incomplete\n",
                 unsolved_lb + model_->offset_);
    modelstatus_ = HighsModelStatus::kUnknown;
  }
}

if (modelstatus_ == HighsModelStatus::kNotset ||
    modelstatus_ == HighsModelStatus::kInfeasible) {
  if (feasible && havesolution)
    modelstatus_ = HighsModelStatus::kOptimal;
  else if (complementarity_failed)
    modelstatus_ = HighsModelStatus::kSolveError;
  else
    modelstatus_ = HighsModelStatus::kInfeasible;
} else if (complementarity_failed &&
           (search_incumbent || modelstatus_ == HighsModelStatus::kOptimal)) {
  // A status set earlier in the solve must not survive when the INCUMBENT we
  // are about to report violates complementarity -- and that holds for the
  // LIMIT statuses too, not just kOptimal.  A caller that legitimately
  // accepts a kTimeLimit incumbent would otherwise be handed a
  // bilevel-INFEASIBLE point with no indication anything was wrong, which is
  // the same defect as reporting it optimal, minus the word "optimal".
  //
  // The test is on the search's own incumbent (search_incumbent: the search
  // accepted the point and set a finite upper bound), because only then does
  // the original-space refutation expose a defect (a lost pair).  When
  // nothing was ever accepted, the stored point is only the best REJECTED
  // candidate (saveReportMipSolution keeps one for diagnostics): a point
  // that violates complementarity is not feasible, so the limit stop simply
  // found no feasible point and its status stands.  See cleanupSolve, which
  // also withholds such a candidate from the caller.  kOptimal is the
  // exception: a status that claims a solution must not survive one that
  // fails (stock paths set it from a stored point without an incumbent,
  // e.g. the restart presolve and the objective_bound cutoff).
  modelstatus_ = HighsModelStatus::kSolveError;
}

// Bilevel models: an Infeasible verdict bounds the objective by +inf (in the
// original sense), as the Solver API reports it.  A verdict that presolve
// or decideUnboundedOrInfeasible settles leaves lower_bound at -inf, and
// the report would print a dual bound of -inf next to "Infeasible".
if (modelstatus_ == HighsModelStatus::kInfeasible && !submip &&
    orig_model_->bilevel_.from_bilevel_driver())
  dual_bound_ =
      orig_model_->sense_ == ObjSense::kMaximize ? -kHighsInf : kHighsInf;
}

// The search accepted a point as incumbent iff its upper bound is finite:
// upper_bound and the stored solution change together only in
// HighsMipSolverData::addIncumbent and the start-solution check.
// mipdata_->incumbent is NOT equivalent (runSetup seeds it from any stored
// point, feasible or not).
bool HighsMipSolver::hasAcceptedIncumbent() const {
  return mipdata_ && mipdata_->upper_bound < kHighsInf;
}

void HighsMipSolver::cleanupSolve() {
  reportSolveDiagnostics();
  for (HighsMipWorker& worker : mipdata_->workers) {
    assert(worker.solutions_.empty());
  }
  if (mipdata_->terminatorActive()) {
    if (mipdata_->terminatorTerminated()) {
      // Indicate that this instance has been interrupted
      modelstatus_ = HighsModelStatus::kHighsInterrupt;
    } else if (!submip) {
      // When sub-MIPs call cleanupSolve(), they generally don't have
      // a termination criterion for the whole MIP solver
      //
      // Possibly allow sub-MIPs to terminate if the time limit is
      // reached
      //
      // No other instance has terminated, so terminate
      mipdata_->terminatorTerminate();
    }
  }

  // Force a final logging line.  Normally sourceless -- it is a summary of
  // where the solve ended, not a report of a new solution.  The exception is a
  // bilevel solve the ROOT already closed: the handover row never printed (the
  // node queue was empty, so run() returned above it), which makes this the
  // only row in the table, and leaving it blank would hide the lane that
  // produced the optimum on exactly the instances where a root heuristic
  // solved the problem outright.
  const bool root_closed_bilevel_solve =
      mipdata_->num_disp_lines == 0 && model_->bilevel_.from_bilevel_driver();
  mipdata_->printDisplayLine(root_closed_bilevel_solve
                                 ? mipdata_->incumbent_source_
                                 : kSolutionSourceCleanup);
  // Stop the solve clock - which won't be running if presolve
  // determines the model status
  if (profiling_->running(kSolveTime)) profiling_->stop(kSolveTime);
  // Need to complete the calculation of P-D integral, checking for NO
  // gap change
  mipdata_->updatePrimalDualIntegral(
      mipdata_->lower_bound, mipdata_->lower_bound, mipdata_->upper_bound,
      mipdata_->upper_bound, false);
  profiling_->start(kPostsolveTime);

  decideUnboundedOrInfeasible();

  bool havesolution = solution_objective_ != kHighsInf;
  bool feasible;
  if (havesolution)
    feasible =
        bound_violation_ <= options_mip_->mip_feasibility_tolerance &&
        integrality_violation_ <= options_mip_->mip_feasibility_tolerance &&
        row_violation_ <= options_mip_->mip_feasibility_tolerance;
  else
    feasible = false;

  const bool complementarity_unverified =
      verifyComplementarityInOriginalSpace(havesolution);

  // CONTRACT: a solution that fails the complementarity test in the ORIGINAL
  // space is not feasible for the bilevel model and must not be reported as
  // kOptimal.  The failure mode is a solver defect (lost pair), not model
  // infeasibility, hence kSolveError -- and no new HighsModelStatus value:
  // the enum is int-cast through the C/C#/Python bindings and must only grow
  // at the end, alongside kMax.
  bool complementarity_failed = false;
  if (havesolution && (complementarity_violation_ >
                           options_mip_->mip_feasibility_tolerance ||
                       complementarity_unverified)) {
    complementarity_failed = true;
    feasible = false;
  }

  const bool search_incumbent = hasAcceptedIncumbent();
  finalizeModelStatus(feasible, havesolution, complementarity_failed,
                      search_incumbent);

  profiling_->stop(kPostsolveTime);
  timer_.stop();

  gap_ = fabs(primal_bound_ - dual_bound_);
  if (primal_bound_ == 0.0)
    gap_ = dual_bound_ == 0.0 ? 0.0 : kHighsInf;
  else if (primal_bound_ != kHighsInf)
    gap_ = fabs(primal_bound_ - dual_bound_) / fabs(primal_bound_);
  else
    gap_ = kHighsInf;

  //
  if (options_mip_->output_flag) {
    // solutionstatus is only used in solvingReport, but depends on
    // values of havesolution and feasible that are local to
    // HighsMipSolver::cleanupSolve
    const std::string solutionstatus =
        havesolution ? (feasible ? "feasible" : "infeasible") : "-";
    solvingReport(solutionstatus);
  }

  // A stored point the search never accepted is a rejected candidate, kept
  // only so the report above can name its violations.  It is not a solution:
  // withhold it, or Highs::callSolveMip would export its objective and
  // values as the incumbent of a run that found none (a time-limit stop with
  // only a 3.5e-6-infeasible candidate, atlanta-ip under --preset literature).
  // Bilevel (pair) models only, and never in a sub-MIP: stock HiGHS keeps
  // and exports its best infeasible point (an infeasible start included),
  // and a parent heuristic reads a sub-MIP's stored point.
  const bool pair_model = !orig_model_->bilevel_.pairs.empty() ||
                          !orig_model_->bilevel_.row_pairs.empty();
  // A FEASIBLE stored point is kept: a start presolve stopped before runSetup
  // could accept it is not a rejected candidate.
  if (pair_model && !submip && havesolution && !search_incumbent &&
      !feasible) {
    solution_.clear();
    solution_objective_ = kHighsInf;
  }

  assert(modelstatus_ != HighsModelStatus::kNotset);

  if (improving_solution_file_ != nullptr) fclose(improving_solution_file_);
}

// kUnboundedOrInfeasible says that presolve found a dual infeasibility, or
// that the root LP was unbounded before any incumbent existed.  It decides
// nothing: the bilevel solver used to read it as "Infeasible" and so called
// an unbounded bilevel problem, and one with a finite optimum behind an
// unbounded relaxation, infeasible (issue #156).  Solving the relaxation
// once more, without presolve and with the run's simplex, tells the two
// apart.  The request asks for the primal simplex from the slack basis; the
// Beers LP engine answers a cold primal request on its own path (kAuto, see
// methodFor in BeersSimplex.cpp), which may be the dual path.  Either way
// the answer is Infeasible only with the simplex's infeasibility proof, and
// then the bilevel problem is infeasible too, and Unbounded only with an
// unbounded direction from a feasible point: the relaxation is unbounded,
// which the solver reports as such without a verdict on the bilevel
// problem.  The relaxation
// is orig_model_ with complementarity and integrality dropped: every point
// the MIP could accept lies in it.  A stop on the clock reports the time
// limit; any other outcome leaves the verdict undecided.
//
// Bilevel models only, and never in a sub-MIP: stock HiGHS keeps its
// verdict.  The solve happens only on this (rare) status, so it costs
// nothing elsewhere.
void HighsMipSolver::decideUnboundedOrInfeasible() {
  if (modelstatus_ != HighsModelStatus::kUnboundedOrInfeasible || submip ||
      !orig_model_->bilevel_.from_bilevel_driver())
    return;
  const double t0 = timer_.read();
  const double tl = options_mip_->time_limit;
  const double remaining = tl < kHighsInf ? tl - t0 : kHighsInf;
  LpStatus status = LpStatus::kNotSolved;
  if (remaining > 0) {
    // The run's simplex solver (bilevel_simplex_solver), as every auxiliary
    // LP of the MIP solver.
    std::unique_ptr<BeersObjectLp> lp(new BeersObjectLp());
    lp->selectSimplexSolver(*options_mip_);
    LpSettings settings;
    settings.output = LpToggle::kOff;
    settings.threads = LpThreads::kSerial;
    settings.primal_feasibility_tolerance =
        options_mip_->primal_feasibility_tolerance;
    settings.dual_feasibility_tolerance =
        options_mip_->dual_feasibility_tolerance;
    HighsLp relaxation = *orig_model_;
    relaxation.integrality_.clear();
    relaxation.bilevel_ = decltype(relaxation.bilevel_)();
    LpSolveRequest request;
    request.start = LpStart::kCold;
    request.method = LpMethod::kPrimalSimplex;
    request.presolve = LpToggle::kOff;
    if (remaining < kHighsInf) request.time_limit = remaining;
    LpSolveResult result;
    if (lp->configure(settings) != LpReturn::kError &&
        lp->loadLp(std::move(relaxation)) == LpReturn::kOk &&
        lp->solve(request, result) != LpReturn::kError)
      status = result.status;
  } else {
    status = LpStatus::kTimeLimit;
  }
  const char* verdict = "undecided";
  switch (status) {
    case LpStatus::kInfeasible:
      modelstatus_ = HighsModelStatus::kInfeasible;
      verdict = "infeasible";
      break;
    case LpStatus::kUnbounded:
      modelstatus_ = HighsModelStatus::kUnbounded;
      verdict = "unbounded";
      break;
    case LpStatus::kTimeLimit:
      modelstatus_ = HighsModelStatus::kTimeLimit;
      verdict = "undecided at the time limit";
      break;
    default:
      break;
  }
  highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
               "Infeasible or unbounded: the relaxation is %s (%s, re-solved "
               "without presolve, %.2fs)\n",
               verdict, lpStatusToString(status), timer_.read() - t0);
}

void HighsMipSolver::solvingReport(const std::string& solutionstatus) const {
  std::array<char, 128> gapString =
      getGapString(gap_, primal_bound_, options_mip_);

  bool timeless_log = options_mip_->timeless_log;
  // On a bilevel run the report is the log's last block and takes the same
  // geometry as the blocks before it: label column 17, values at column 19,
  // continuations aligned under the value.  Upstream's own width is 18, and a
  // vanilla MIP keeps it -- this is the wrapper's log, not HiGHS's.
  const bool bl = orig_model_->bilevel_.from_bilevel_driver();
  const int lw = bl ? beers::util::kLogLabel : 18;
  // A label at least as long as the column ("Max sub-MIP depth" is exactly
  // 17) would otherwise run into its own value.
  auto row = [&](const std::string& label, const std::string& value) {
    std::ostringstream o;
    o << "  " << std::left << std::setw(lw) << label
      << ((int)label.size() >= lw ? " " : "") << value << "\n";
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s",
                 o.str().c_str());
  };
  auto cont = [&](const std::string& value) {
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s%s\n",
                 std::string(2 + lw, ' ').c_str(), value.c_str());
  };
  auto num = [](double v) {
    char b[64];
    std::snprintf(b, sizeof(b), "%.12g", v);
    return std::string(b);
  };
  // The report is the last thing on screen: the footer gives the terminal
  // back first (leaving the BEERS_BNB_PLOT chart in the scrollback, inside
  // the block), then the Branch-and-bound block closes on its time line (a
  // no-op when the root ended the solve).
  if (bl) {
    // Logged like every other line (log file, console switch, callbacks),
    // one line at a time: a chart row with its escapes can outgrow a
    // callback's message buffer as one block.
    const std::string table = beers::util::log_footer_stop();
    size_t a = 0;
    while (a < table.size()) {
      const size_t b = table.find('\n', a);
      const size_t e = b == std::string::npos ? table.size() : b;
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s\n",
                   table.substr(a, e - a).c_str());
      a = e + 1;
    }
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s",
                 beers::util::log_phase_close().c_str());
  }
  // "Solving report" is NOT retitled: compare_runs.py locates the report with
  // rfind('Solving report'), so the string is an interface.  Styling only
  // adds escapes on a terminal, where no script reads.
  highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "\n%s\n",
               bl ? beers::util::log_bold("Solving report").c_str()
                  : "Solving report");
  if (this->orig_model_->model_name_.length())
    row("Model", this->orig_model_->model_name_);
  row("Status", bl ? bilevelStatusText(modelstatus_)
                   : utilModelStatusToString(modelstatus_));
  if (bl && modelstatus_ == HighsModelStatus::kUnbounded)
    row("Reason", beers::util::kUnboundedRelaxationReason);
  row("Primal bound", num(primal_bound_));
  row("Dual bound", num(dual_bound_));
  row("Gap", gapString.data());
  if (!timeless_log)
    row("P-D integral", num(mipdata_->primal_dual_integral.value));
  row("Solution status", solutionstatus);
  if (solutionstatus != "-") {
    cont(num(solution_objective_) + " (objective)");
    cont(num(bound_violation_) + " (bound viol.)");
    cont(num(integrality_violation_) + " (int. viol.)");
    cont(num(row_violation_) + " (row viol.)");
    // Only meaningful (and only printed) for models with native
    // complementarity pairs -- i.e. this bilevel solver's KKT
    // reformulation -- so ordinary MIP solves don't get an irrelevant
    // "0 (compl. viol.)" line.
    if (!orig_model_->bilevel_.pairs.empty() ||
        !orig_model_->bilevel_.row_pairs.empty())
      cont(std::to_string((int)complementarity_num_violated_) +
           " (compl. viol., max " + num(complementarity_violation_) + ")");
  }
  if (!timeless_log) {
    auto callRecord = [&](HighsInt clock) {
      double mip_time = profiling_->read(clock, kMipRecord);
      double submip_time = profiling_->read(clock, kSubMipRecord);
      HighsInt mip_calls = profiling_->numCall(clock, kMipRecord);
      HighsInt submip_calls = profiling_->numCall(clock, kSubMipRecord);
      double total_time = mip_time + submip_time;
      // Only log postsolve if it's written as nonzero
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                   "                    %.2f (%s)\n", total_time,
                   profiling_->name[clock].c_str());
      if (mip_calls > 1 || submip_calls > 0) {
        highsLogUser(
            options_mip_->log_options, HighsLogType::kInfo,
            "                        MIP    time [calls] = %.2f [%d]\n",
            mip_time, int(mip_calls));
        if (submip_calls > 0)
          highsLogUser(
              options_mip_->log_options, HighsLogType::kInfo,
              "                        subMIP time [calls] = %.2f [%d]\n",
              submip_time, int(submip_calls));
      }
    };
    double total = timer_.read();
    // Bilevel: the wrapper publishes the wall time it spent BEFORE run()
    // started this timer (instance load, reformulation, UL/LL presolve, cut
    // and heuristic setup).  Fold it into the headline so "Timing" is true
    // wall time, and break it out like the other phases below.
    const auto& prep = orig_model_->bilevel_.prep_time;
    if (bl && !beers::util::beers_verbose()) {
      // FLAT, and in the phases the log already reported live.  The stock
      // tree is four levels deep (Timing -> phase -> sub-phase -> MIP/subMIP
      // call counts) and splits the solve across two of them, so reading off
      // "what did the root cost" meant adding five lines in your head.  The
      // whole breakdown is one -V away.
      const double solve_total = profiling_->read(kSolveTime, kMipRecord) +
                                 profiling_->read(kSolveTime, kSubMipRecord);
      const double t_heur_node = mipdata_->user_solution_cb_node_time_;
      const double t_heur_root =
          std::max(0.0, mipdata_->user_solution_cb_time_ - t_heur_node);
      const double t_sep = mipdata_->root_sep_time_;
      const double t_rc = mipdata_->compl_redcost_time_;
      const double t_pr = mipdata_->root_probe_time_;
      // Only the probe / redcost passes that ran INSIDE evaluateRootLp are
      // part of root_lp_time_; subtracting the totals (which include the
      // pass complementarityRootProbe makes from addIncumbent) zeroed this
      // row on probe-heavy instances.
      const double t_lp =
          std::max(0.0, mipdata_->root_lp_time_ -
                            mipdata_->compl_redcost_time_in_lp_ -
                            mipdata_->root_probe_time_in_lp_);
      const double t_root = t_lp + t_sep + t_heur_root + t_rc + t_pr;
      const double t_bnb = std::max(0.0, solve_total - t_root - t_heur_node);
      const double t_pre = profiling_->read(kPresolveTime, kMipRecord) +
                           profiling_->read(kPresolveTime, kSubMipRecord);
      const double t_post = profiling_->read(kPostsolveTime, kMipRecord) +
                            profiling_->read(kPostsolveTime, kSubMipRecord);
      auto secs = [](double v) { return beers::util::log_secs(v); };
      row("Timing", secs(total + prep.total) + " total");
      auto sub = [&](const char* label, double v) {
        std::ostringstream o;
        o << "    " << std::left << std::setw(lw - 2) << label
          << ((int)std::string(label).size() >= lw - 2 ? " " : "") << secs(v)
          << "\n";
        highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s",
                     o.str().c_str());
      };
      if (prep.total > 0.0) sub("Preparation", prep.total);
      sub("Presolve", t_pre);
      sub("Root", t_root);
      sub("Branch & bound", t_bnb + t_heur_node);
      sub("Postsolve", t_post);
    } else {
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "  Timing            %.2f\n", total + prep.total);
    if (prep.total > 0.0) {
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                   "                    %.2f (preparation)\n", prep.total);
      for (const auto& phase : prep.phases)
        highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                     "                        %.2f (%s)\n", phase.second,
                     phase.first.c_str());
    }
    callRecord(kPresolveTime);
    callRecord(kSolveTime);
    // Bilevel: break the solve phase into root sub-phases + branch-and-bound.
    // root_lp_time_ includes the compl redcost/probe calls made within root LP
    // evaluation, so subtract THOSE (the *_in_lp_ counters, not the totals)
    // for the pure root-LP figure; B&B is the residual after all root work.
    if (orig_model_->bilevel_.from_bilevel_driver()) {
      const double solve_total = profiling_->read(kSolveTime, kMipRecord) +
                                 profiling_->read(kSolveTime, kSubMipRecord);
      const double t_heur = mipdata_->user_solution_cb_time_;
      // Split the user-solution-callback time: the Dive-origin part is
      // node-level heuristic work (fired every K-th open node), NOT root
      // heuristics.  Charge it to its own "node heuristics" line so the "root
      // heuristics" figure reflects only the true end-of-root work.
      const double t_heur_node = mipdata_->user_solution_cb_node_time_;
      const double t_heur_root = std::max(0.0, t_heur - t_heur_node);
      const double t_sep = mipdata_->root_sep_time_;
      const double t_rc = mipdata_->compl_redcost_time_;
      const double t_pr = mipdata_->root_probe_time_;
      // Only the probe / redcost passes that ran INSIDE evaluateRootLp are
      // part of root_lp_time_; subtracting the totals (which include the
      // pass complementarityRootProbe makes from addIncumbent) zeroed this
      // row on probe-heavy instances.
      const double t_lp =
          std::max(0.0, mipdata_->root_lp_time_ -
                            mipdata_->compl_redcost_time_in_lp_ -
                            mipdata_->root_probe_time_in_lp_);
      const double t_bnb =
          std::max(0.0, solve_total - t_heur - t_sep - t_lp - t_rc - t_pr);
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                   "                        %.2f (root LP)\n"
                   "                        %.2f (root separation)\n"
                   "                        %.2f (root heuristics)\n"
                   "                        %.2f (compl. probe)\n"
                   "                        %.2f (compl. redcost)\n"
                   "                        %.2f (node heuristics)\n"
                   "                        %.2f (branch & bound)\n",
                   t_lp, t_sep, t_heur_root, t_pr, t_rc, t_heur_node, t_bnb);
    }
    callRecord(kPostsolveTime);
    }
  }
  row("Max sub-MIP depth", std::to_string(int(max_submip_level)));
  row("Nodes", std::to_string((long long unsigned)mipdata_->num_nodes));
  if (bl) {
    // The open nodes at the stop (the main queue plus what the asynchronous
    // tree left in its worker queues) and the process's peak resident set.
    // Campaign parsers key on "Open nodes" and "Peak memory"; keep both
    // labels and the leading numbers stable.
    HighsNodeQueue::Footprint fp = mipdata_->nodequeue.footprint();
    const HighsNodeQueue::Footprint& afp = mipdata_->async_frontier_;
    fp.nodes += afp.nodes;
    fp.domchgs += afp.domchgs;
    fp.branchings += afp.branchings;
    fp.keys += afp.keys;
    fp.bytes += afp.bytes;
    const double peak_fp = std::max(mipdata_->nodequeue.peakFootprintBytes(),
                                    mipdata_->async_peak_footprint_bytes_);
    char ob[200];
    std::snprintf(ob, sizeof(ob),
                  "%lld (%lld stored changes, %.1f per node; %lld keys; "
                  "%.1f MB, peak %.1f MB)",
                  (long long)fp.nodes, (long long)fp.domchgs,
                  fp.nodes ? double(fp.domchgs) / double(fp.nodes) : 0.0,
                  (long long)fp.keys, fp.bytes / 1048576.0,
                  peak_fp / 1048576.0);
    row("Open nodes", ob);
    const double peak_mb = highs_memory_probe::peakRssMb();
    if (!timeless_log && peak_mb >= 0.0) {
      char pb[64];
      std::snprintf(pb, sizeof(pb), "%.0f MB", peak_mb);
      row("Peak memory", pb);
    }
  }
  if (mipdata_->total_repair_lp)
    row("Repair LPs",
        std::to_string((long long unsigned)mipdata_->total_repair_lp) + " (" +
            std::to_string(
                (long long unsigned)mipdata_->total_repair_lp_feasible) +
            " feasible; " +
            std::to_string(
                (long long unsigned)mipdata_->total_repair_lp_iterations) +
            " iterations)");
  else
    row("Repair LPs", "0");
  // Candidate points the original-space check rejected (issue #36): without
  // this row a run that rejected every point it found looks as if it found
  // none.  Printed only on pair models and only when something was
  // rejected, so ordinary logs keep their shape.
  const int64_t leaves_retried = mipdata_->rejected_leaves_retried_;
  const int64_t leaves_rescued = mipdata_->rejected_leaves_rescued_;
  const int64_t leaves_branched = mipdata_->rejected_leaves_branched_;
  const int64_t leaves_pruned = mipdata_->rejected_leaves_pruned_;
  const bool pair_model = !orig_model_->bilevel_.pairs.empty() ||
                          !orig_model_->bilevel_.row_pairs.empty();
  if (pair_model &&
      (mipdata_->num_rejected_points_ || leaves_retried)) {
    char rj[200];
    std::snprintf(rj, sizeof(rj),
                  "%lld (max violation %.3g; leaves %lld re-solved tight, "
                  "%lld accepted, %lld re-branched, %lld pruned)",
                  (long long)mipdata_->num_rejected_points_,
                  mipdata_->max_rejected_violation_,
                  (long long)leaves_retried, (long long)leaves_rescued,
                  (long long)leaves_branched, (long long)leaves_pruned);
    row("Rejected points", rj);
    if (!hasAcceptedIncumbent() && mipdata_->num_rejected_points_)
      highsLogUser(options_mip_->log_options, HighsLogType::kWarning,
                   "No feasible solution accepted, but %lld candidate "
                   "solution(s) were rejected for violating the original "
                   "model by up to %.3g (numerical trouble; see "
                   "'untransformed violations' above)\n",
                   (long long)mipdata_->num_rejected_points_,
                   mipdata_->max_rejected_violation_);
  }
  // The search rules of a node relaxation other than the default; never
  // reached by the default, so ordinary logs keep their shape.
  const int64_t completions = mipdata_->node_lambda_completions_;
  const int64_t completion_failures = mipdata_->node_lambda_completion_failures_;
  const int64_t recoveries = mipdata_->node_recoveries_;
  const int64_t pool_separations = mipdata_->node_pool_separations_;
  if (completions || completion_failures || recoveries || pool_separations) {
    char nr[200];
    std::snprintf(nr, sizeof(nr),
                  "%lld lambda completions (%lld failed), %lld recoveries, "
                  "%lld pool separations (%lld rows refused)",
                  (long long)completions, (long long)completion_failures,
                  (long long)recoveries, (long long)pool_separations,
                  (long long)mipdata_->node_refused_cut_rows_.load());
    row("Node relaxation", nr);
  }
  row("LP iterations",
      std::to_string((long long unsigned)mipdata_->total_lp_iterations));
  // The guessed-cutoff sub-MIPs' iterations are not part of the count above
  // (guessed_cutoff_lp_iterations_); they are reported beside it.
  if (mipdata_->guessed_cutoff_lp_iterations_)
    cont("+ " +
         std::to_string(
             (long long unsigned)mipdata_->guessed_cutoff_lp_iterations_) +
         " (guessed-cutoff sub-MIPs)");
  // Preserve ordinary HiGHS reporting; Beers details are verbose-only.
  if (bl && beers::util::beers_verbose()) {
    if (mipdata_->sb_lp_iterations)
      cont(std::to_string((long long unsigned)mipdata_->sb_lp_iterations) +
           " (strong br.)");
    if (mipdata_->sepa_lp_iterations)
      cont(std::to_string((long long unsigned)mipdata_->sepa_lp_iterations) +
           " (separation)");
    if (mipdata_->heuristic_lp_iterations)
      cont(std::to_string((long long unsigned)mipdata_->heuristic_lp_iterations) +
           " (heuristics)");
    char tk[64];
    std::snprintf(tk, sizeof(tk), "%.0f", mipdata_->getLp().effort());
    row("Synthetic ticks", tk);
  }
  if (!bl) {
    // Deterministic work measure (see HEkk::cumulative_synthetic_tick_), printed
    // so the tick/second rate can be calibrated against wall clock.
    {
      char tk[64];
      std::snprintf(tk, sizeof(tk), "%.0f",
                    mipdata_->getLp().effort());
      row("Synthetic ticks", tk);
    }
    if (mipdata_->total_lp_iterations) {
      cont(std::to_string((long long unsigned)mipdata_->sb_lp_iterations) +
           " (strong br.)");
      cont(std::to_string((long long unsigned)mipdata_->sepa_lp_iterations) +
           " (separation)");
      cont(std::to_string((long long unsigned)mipdata_->heuristic_lp_iterations) +
           " (heuristics)");
    }
  }
  // Hinted LP routes (lp_iface/LpRouteTally.h), summed over every LP of the
  // run (worker, probe and cleanup clones, sub-MIPs).  Printed on bilevel
  // runs whose LPs carry a route only.
  if (bl && !submip) {
    LpRouteCounts rc;
    lpRouteTallyRead(rc);
    if (rc.any()) {
      int64_t offered = 0, answered = 0, declined = 0;
      for (const LpRouteClassCounts& c : rc.cls) {
        offered += c.offered;
        answered += c.answered;
        declined += c.declined;
      }
      char line[320];
      std::snprintf(line, sizeof(line),
                    "%lld of %lld hinted solves answered by the engine, "
                    "%lld unanswered",
                    (long long)answered, (long long)offered,
                    (long long)declined);
      row("LP routes", line);
      for (int k = 0; k < kLpRouteClassCount; ++k) {
        const LpRouteClassCounts& c = rc.cls[k];
        if (!c.offered) continue;
        std::snprintf(
            line, sizeof(line),
            "%s: %lld offered, %lld answered, %lld unanswered, %lld unshaped, "
            "%lld clamped; it %lld engine, %lld unanswered, %lld standard; "
            "%.2fs engine, %.2fs standard",
            lpRouteClassName(LpRouteClass(k)), (long long)c.offered,
            (long long)c.answered, (long long)c.declined,
            (long long)c.unshaped, (long long)c.clamped,
            (long long)c.engine_iterations, (long long)c.declined_iterations,
            (long long)c.standard_iterations, c.engine_us * 1e-6,
            c.standard_us * 1e-6);
        cont(line);
      }
      // The shape rules that kept requests from the engine, where any did.
      {
        std::string rules;
        for (int k = 0; k < kLpRouteClassCount; ++k)
          for (int r = 0; r < kLpRouteRefusalCount; ++r) {
            if (!rc.refused[k][r]) continue;
            if (!rules.empty()) rules += ", ";
            rules += std::string(lpRouteClassName(LpRouteClass(k))) + " " +
                     lpRouteRefusalName(LpRouteRefusal(r)) + " " +
                     std::to_string((long long)rc.refused[k][r]);
          }
        if (!rules.empty()) cont("not taken by rule: " + rules);
      }
      // The cold route's declines, by stage and engine reason.
      {
        std::string declines;
        for (int k = 0; k < kLpColdStageCount; ++k)
          for (int r = 0; r < kLpColdReasonCount; ++r) {
            if (!rc.cold_declines[k][r]) continue;
            if (!declines.empty()) declines += ", ";
            declines += std::string(lpRouteColdStageName(LpColdStage(k))) +
                        " " + lpRouteColdReasonName(r) + " " +
                        std::to_string((long long)rc.cold_declines[k][r]);
          }
        if (!declines.empty()) cont("cold declines: " + declines);
      }
      // The heuristic classes' declines, by class and engine reason.
      {
        std::string declines;
        for (int k = 0; k < kLpRouteHeuristicCount; ++k)
          for (int r = 0; r < kLpColdReasonCount; ++r) {
            if (!rc.heuristic_declines[k][r]) continue;
            if (!declines.empty()) declines += ", ";
            declines +=
                std::string(lpRouteClassName(
                    LpRouteClass(kLpRouteHeuristicFirst + k))) +
                " " + lpRouteColdReasonName(r) + " " +
                std::to_string((long long)rc.heuristic_declines[k][r]);
          }
        if (!declines.empty()) cont("heuristic declines: " + declines);
        std::string retries;
        for (int k = 0; k < kLpRouteHeuristicCount; ++k) {
          if (!rc.heuristic_retries[k][0]) continue;
          if (!retries.empty()) retries += ", ";
          retries += std::string(lpRouteClassName(
                         LpRouteClass(kLpRouteHeuristicFirst + k))) +
                     " " + std::to_string((long long)rc.heuristic_retries[k][1]) +
                     " of " +
                     std::to_string((long long)rc.heuristic_retries[k][0]);
        }
        if (!retries.empty())
          cont("heuristic solves answered by a primal second attempt: " +
               retries);
      }
      // The blocks of the alternating-direction heuristic: its continuous
      // block solves (the linear ones are LP-interface solves, in the
      // `padm block` row above when they are routed; a quadratic block is
      // a solver object and passes no route); the LPs inside its MIP block
      // solves are part of the class rows above and repeated here.
      if (rc.block.lp_solves || rc.block.mip_solves) {
        std::snprintf(line, sizeof(line),
                      "padm blocks: %lld continuous solves "
                      "(%lld it, %.2fs), %lld MIP solves (%.2fs)",
                      (long long)rc.block.lp_solves,
                      (long long)rc.block.lp_iterations,
                      rc.block.lp_us * 1e-6, (long long)rc.block.mip_solves,
                      rc.block.mip_us * 1e-6);
        cont(line);
        if (rc.block.mip_solves) {
          std::string rows;
          for (int k = 0; k < kLpRouteClassCount; ++k) {
            const int64_t* c = rc.block.cls[k];
            if (!c[0]) continue;
            std::snprintf(line, sizeof(line),
                          "%s %lld offered, %lld answered, %lld unanswered, "
                          "%lld unshaped, %lld clamped; ",
                          lpRouteClassName(LpRouteClass(k)), (long long)c[0],
                          (long long)c[1], (long long)c[2], (long long)c[3],
                          (long long)c[4]);
            rows += line;
          }
          std::snprintf(line, sizeof(line), "standard %lld solves, %lld it",
                        (long long)rc.block.standard_solves,
                        (long long)rc.block.standard_iterations);
          if (!rows.empty() || rc.block.standard_solves)
            cont("padm block LPs: " + rows + line);
        }
      }
      std::snprintf(line, sizeof(line),
                    "bootstrap: %lld loads, %lld cold starts (%lld from "
                    "slack), %lld cold restores, %lld drops",
                    (long long)rc.workspace_loads, (long long)rc.cold_starts,
                    (long long)rc.slack_starts, (long long)rc.cold_restores,
                    (long long)rc.drops);
      cont(line);
      std::snprintf(line, sizeof(line),
                    "recovery: %lld solves restarted from the reached basis, "
                    "%lld from the entry basis, %lld as a standalone solve; "
                    "%lld through a pivot small only in the scaled LP "
                    "(%lld answered)",
                    (long long)rc.recovered_fresh,
                    (long long)rc.recovered_entry,
                    (long long)rc.recovered_standalone,
                    (long long)rc.small_pivot_restarts,
                    (long long)rc.small_pivot_answered);
      cont(line);
      std::snprintf(line, sizeof(line),
                    "standard: %lld solves, %lld it, %.2fs",
                    (long long)rc.standard_solves,
                    (long long)rc.standard_iterations, rc.standard_us * 1e-6);
      cont(line);
      // Every built-in simplex solve of the run, on any solver object.
      std::snprintf(line, sizeof(line), "built-in simplex: %lld solves, %lld it",
                    (long long)rc.builtin_simplex_solves,
                    (long long)rc.builtin_simplex_iterations);
      cont(line);
      // Every solve of the engine as a solver object's own simplex solver
      // (bilevel_simplex_solver = beers-lp), on any solver object.
      if (rc.seam_simplex_solves || rc.seam_basis_installs) {
        std::snprintf(line, sizeof(line),
                      "engine simplex in solver objects: %lld solves "
                      "(%lld unanswered), %lld it, %lld basis installs",
                      (long long)rc.seam_simplex_solves,
                      (long long)rc.seam_simplex_unanswered,
                      (long long)rc.seam_simplex_iterations,
                      (long long)rc.seam_basis_installs);
        cont(line);
      }
    }
  }
  // Cuts added, per separator family (flushed from the workers in
  // cleanupSolve). Names carry a "Separation: " prefix that we strip here.
  if (!mipdata_->sepa_cut_totals.empty()) {
    int64_t total_cuts = 0;
    for (const auto& e : mipdata_->sepa_cut_totals) total_cuts += e.second.first;
    row("Cuts", std::to_string((long long)total_cuts));
    for (const auto& e : mipdata_->sepa_cut_totals) {
      std::string name = e.first;
      const std::string pfx = "Separation: ";
      if (name.rfind(pfx, 0) == 0) name = name.substr(pfx.size());
      cont(std::to_string((long long)e.second.first) + " " + name + " (" +
           std::to_string((long long)e.second.second) + " calls)");
      // Sub-family split for separators that mix cut families (see
      // HighsSeparator::cutBreakdown).  The family total above is a
      // pool+local-row delta over the whole separator, so on its own it
      // conflates families with different validity scope, delivery and
      // controls -- the complementarity separator's Balas intersection cuts
      // and its bound-product cuts.  Sub-lines are delivery stages and do
      // NOT sum to the total; all-zero rows are skipped.
      auto sub = mipdata_->sepa_cut_breakdown.find(e.first);
      if (sub != mipdata_->sepa_cut_breakdown.end())
        for (const auto& s : sub->second) {
          if (s.second == 0) continue;
          // One level under the family line, which sits at the value column.
          highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                       "%s%lld %s\n", std::string(2 + lw + 2, ' ').c_str(),
                       (long long)s.second, s.first.c_str());
        }
    }
    // Pool-side fate of the bound-product cuts: unlike the node-local
    // intersection cuts they go to the pool from globally valid bounds, so
    // they are subject to the pool's efficacy selection and aging.  Summed
    // over every pool (worker-local pools included).
    int64_t bpc_in = 0, bpc_out = 0;
    for (const HighsCutPool& p : mipdata_->cutpools) {
      bpc_in += p.getBpcPoolAdded();
      bpc_out += p.getBpcPoolDeleted();
    }
    if (bpc_in)
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                   "                      %lld bound-product still in pool "
                   "(%lld accepted, %lld aged out)\n",
                   (long long)(bpc_in - bpc_out), (long long)bpc_in,
                   (long long)bpc_out);
  }
  // Wall time of separation and of the stock primal heuristics (main solve;
  // a sub-MIP's own separation is inside its heuristic's time).  Separator
  // rows give calls, cuts and seconds for the root loop and for the tree.
  {
    auto secs = [](double v) {
      char b[32];
      std::snprintf(b, sizeof(b), "%.2fs", v);
      return std::string(b);
    };
    auto rnd = mipdata_->sepa_wall.find("round");
    if (rnd != mipdata_->sepa_wall.end() &&
        rnd->second.calls[0] + rnd->second.calls[1] > 0) {
      const HighsSepaWallTally& r = rnd->second;
      row("Separation time",
          secs(r.seconds[0]) + " in " + std::to_string((long long)r.calls[0]) +
              " root rounds, " + secs(r.seconds[1]) + " in " +
              std::to_string((long long)r.calls[1]) +
              " tree rounds (with LP re-solves)");
      for (const auto& e : mipdata_->sepa_wall) {
        if (e.first == "round") continue;
        const HighsSepaWallTally& t = e.second;
        if (t.seconds[0] + t.seconds[1] < 0.005 && t.cuts[0] + t.cuts[1] == 0)
          continue;
        std::string name = e.first;
        const std::string pfx = "Separation: ";
        const size_t at = name.find(pfx);
        if (at != std::string::npos) name.erase(at, pfx.size());
        cont(name + ": root " + std::to_string((long long)t.cuts[0]) +
             " cuts " + secs(t.seconds[0]) + ", tree " +
             std::to_string((long long)t.cuts[1]) + " cuts " +
             secs(t.seconds[1]));
      }
    }
    double heur_total = 0.0;
    for (const auto& e : mipdata_->heur_wall) heur_total += e.second.second;
    if (heur_total >= 0.005) {
      row("Heuristic time", secs(heur_total) + " in stock heuristics");
      for (const auto& e : mipdata_->heur_wall) {
        if (e.second.second < 0.005) continue;
        cont(e.first + ": " + std::to_string((long long)e.second.first) +
             " calls " + secs(e.second.second));
      }
    }
  }
}

// Only called in Highs::runPresolve
void HighsMipSolver::runMipPresolve(const HighsInt presolve_reduction_limit) {
  mipdata_ = decltype(mipdata_)(new HighsMipSolverData(*this));
  mipdata_->init();
  mipdata_->runMipPresolve(presolve_reduction_limit);
  // Same tail as the solve path (which calls it after printing the presolve
  // line): the SD/EF rows belong to the presolved model this path hands out.
  mipdata_->finalizeRootModel();
}

const HighsLp& HighsMipSolver::getPresolvedModel() const {
  return mipdata_->presolvedModel;
}

HighsPresolveStatus HighsMipSolver::getPresolveStatus() const {
  return mipdata_->presolve_status;
}

presolve::HighsPostsolveStack HighsMipSolver::getPostsolveStack() const {
  return mipdata_->postSolveStack;
}

void HighsMipSolver::callbackGetCutPool() const {
  assert(callback_->user_callback);
  assert(callback_->callbackActive(kCallbackMipGetCutPool));
  callback_->clearHighsCallbackOutput();
  HighsCallbackOutput& data_out = callback_->data_out;

  HighsSparseMatrix cut_matrix;
  mipdata_->getLp().getCutPool(data_out.cutpool_num_col,
                               data_out.cutpool_num_cut, data_out.cutpool_lower,
                               data_out.cutpool_upper, cut_matrix);

  // take ownership
  data_out.cutpool_start = std::move(cut_matrix.start_);
  data_out.cutpool_index = std::move(cut_matrix.index_);
  data_out.cutpool_value = std::move(cut_matrix.value_);

  const bool interrupt = mipdata_->interruptFromCallbackWithData(
      kCallbackMipGetCutPool, solution_objective_, "MIP cut pool");
  assert(!interrupt);
}

std::array<char, 128> getGapString(const double gap_,
                                   const double primal_bound_,
                                   const HighsOptions* options_mip_) {
  std::array<char, 128> gapString = {};
  if (gap_ == kHighsInf)
    std::strcpy(gapString.data(), "inf");
  else {
    double printTol = std::max(std::min(1e-2, 1e-1 * gap_), 1e-6);
    auto gapValString = highsDoubleToString(100.0 * gap_, printTol);
    double gapTol = options_mip_->mip_rel_gap;

    if (options_mip_->mip_abs_gap > options_mip_->mip_feasibility_tolerance) {
      gapTol = primal_bound_ == 0.0
                   ? kHighsInf
                   : std::max(gapTol,
                              options_mip_->mip_abs_gap / fabs(primal_bound_));
    }

    if (gapTol == 0.0)
      std::snprintf(gapString.data(), gapString.size(), "%s%%",
                    gapValString.data());
    else if (gapTol != kHighsInf) {
      printTol = std::max(std::min(1e-2, 1e-1 * gapTol), 1e-6);
      auto gapTolString = highsDoubleToString(100.0 * gapTol, printTol);
      std::snprintf(gapString.data(), gapString.size(),
                    "%s%% (tolerance: %s%%)", gapValString.data(),
                    gapTolString.data());
    } else
      std::snprintf(gapString.data(), gapString.size(), "%s%% (tolerance: inf)",
                    gapValString.data());
  }

  return gapString;
}

bool HighsMipSolver::solutionFeasible(const HighsLp* lp,
                                      const std::vector<double>& col_value,
                                      const std::vector<double>* pass_row_value,
                                      double& bound_violation,
                                      double& row_violation,
                                      double& integrality_violation,
                                      double& complementarity_violation,
                                      HighsCDouble& obj) const {
  bound_violation = 0;
  row_violation = 0;
  integrality_violation = 0;
  complementarity_violation = 0;
  const double mip_feasibility_tolerance =
      options_mip_->mip_feasibility_tolerance;

  obj = lp->offset_;

  if (kAllowDeveloperAssert)
    assert(col_value.size() == static_cast<size_t>(lp->num_col_));
  for (HighsInt i = 0; i != lp->num_col_; ++i) {
    const double value = col_value[i];
    obj += lp->col_cost_[i] * value;

    if (!lp->integrality_.empty() &&
        lp->integrality_[i] == HighsVarType::kInteger) {
      integrality_violation =
          std::max(fractionality(value), integrality_violation);
    }

    const double lower = lp->col_lower_[i];
    const double upper = lp->col_upper_[i];
    double primal_infeasibility;
    if (value < lower - mip_feasibility_tolerance) {
      primal_infeasibility = lower - value;
    } else if (value > upper + mip_feasibility_tolerance) {
      primal_infeasibility = value - upper;
    } else
      continue;

    bound_violation = std::max(bound_violation, primal_infeasibility);
  }

  // Check row feasibility if there are a positive number of rows.
  //
  // If there are no rows and pass_row_value is nullptr, then
  // row_value_p is also nullptr since row_value is not resized
  if (lp->num_row_ > 0) {
    std::vector<double> row_value;
    if (pass_row_value) {
      if (kAllowDeveloperAssert)
        assert((*pass_row_value).size() == static_cast<size_t>(lp->num_row_));
    } else {
      calculateRowValuesQuad(*lp, col_value, row_value);
    }
    const double* row_value_p =
        pass_row_value ? (*pass_row_value).data() : row_value.data();
    assert(row_value_p);

    for (HighsInt i = 0; i != lp->num_row_; ++i) {
      const double value = row_value_p[i];
      const double lower = lp->row_lower_[i];
      const double upper = lp->row_upper_[i];

      double primal_infeasibility;
      if (value < lower - mip_feasibility_tolerance) {
        primal_infeasibility = lower - value;
      } else if (value > upper + mip_feasibility_tolerance) {
        primal_infeasibility = value - upper;
      } else
        continue;

      row_violation = std::max(row_violation, primal_infeasibility);
    }

    // Row-based complementarity pairs (row residual vs. its dual column):
    // reuses row_value_p, already computed above for the row-feasibility
    // check. See the column-pair loop below for why this check exists at
    // all -- this function gates every path that can produce a new
    // incumbent (raw B&B candidate, repair LP, heuristics, user-supplied
    // solutions), so it is the right place for it, not an afterthought
    // run once at the very end of the solve.
    if (!lp->bilevel_.row_pairs.empty()) {
      for (const auto& pair : lp->bilevel_.row_pairs) {
        const HighsInt row = pair.first;
        if (row < 0 || row >= lp->num_row_ ||
            pair.second >= (HighsInt)col_value.size())
          continue;
        // residual from the pair's stored reference bound (`lp` is always a
        // model at rest -- orig_model_ or the presolved model -- so the
        // stored bound is its row bound on the pair's side), judged in the
        // rounded form of the row-bound test above (complPairViolation), so
        // the two tests agree on every activity
        const double viol = complPairViolation(
            row_value_p[row], pair.bound_val, pair.at_upper,
            col_value[pair.second], mip_feasibility_tolerance);
        complementarity_violation = std::max(complementarity_violation, viol);
      }
    }
  }

  // Column-based complementarity pairs: bound/row/integrality feasibility
  // does not imply complementarity (x_i*lam_i != 0 for a KKT pair).  The
  // repair LP in transformNewIntegerFeasibleSolution clears bilevel_.pairs /
  // bilevel_.row_pairs on its own model, so a repaired point has
  // zero complementarity enforcement unless this function rejects it here.
  for (const auto& pair : lp->bilevel_.pairs) {
    if (pair.first >= (HighsInt)col_value.size() ||
        pair.second >= (HighsInt)col_value.size())
      continue;
    // s side measured as its residual from the pair's reference bound
    // (== value for the historic lower-side-at-zero pairs), judged in the
    // rounded form of the column-bound test above
    const double viol = complPairViolation(
        col_value[pair.first], pair.bound_val, pair.at_upper,
        col_value[pair.second], mip_feasibility_tolerance);
    complementarity_violation = std::max(complementarity_violation, viol);
  }

  const bool feasible = bound_violation <= mip_feasibility_tolerance &&
                        integrality_violation <= mip_feasibility_tolerance &&
                        row_violation <= mip_feasibility_tolerance &&
                        complementarity_violation <= mip_feasibility_tolerance;
  return feasible;
}

std::vector<HighsModelStatus> HighsMipSolver::initialiseTerminatorRecord(
    HighsInt num_instance) const {
  std::vector<HighsModelStatus> record(num_instance, HighsModelStatus::kNotset);
  return record;
}

void HighsMipSolver::initialiseTerminator(HighsInt num_instance_,
                                          HighsInt my_instance_,
                                          HighsModelStatus* record_) {
  this->termination_status_ = HighsModelStatus::kNotset;
  this->terminator_.clear();
  this->terminator_.initialise(num_instance_, my_instance_, record_);
}

void HighsMipSolver::initialiseTerminator(const HighsMipSolver& mip_solver) {
  this->terminator_.clear();
  if (!mip_solver.mipdata_->terminatorActive()) return;
  assert(mip_solver.mipdata_->terminatorConcurrency() > 0);
  this->initialiseTerminator(mip_solver.mipdata_->terminatorConcurrency(),
                             mip_solver.mipdata_->terminatorMyInstance(),
                             mip_solver.terminator_.record);
}

void HighsMipSolver::setParallelLock(bool lock) const {
  if (!mipdata_->hasMultipleWorkers()) return;
  mipdata_->parallel_lock = lock;
  for (HighsConflictPool& conflictpool : mipdata_->conflictpools) {
    conflictpool.setAgeLock(lock);
  }
  mipdata_->cliquetable.setAllowParallel(!lock && !submip);
}

void HighsMipSolver::setProfiling(HighsProfiling* profiling) {
  assert(profiling);
  this->profiling_ = profiling;
}
