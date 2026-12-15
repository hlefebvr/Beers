/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/mip/HighsMipSolver.cpp; modified for Beers.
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

#include "beers/util/det_effort.hpp"
#include "beers/util/env_flag.hpp"
#include "beers/util/log_layout.hpp"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsModelUtils.h"
#include "mip/HighsCliqueTable.h"
#include "beers/mip/ComplementarityBranching.h"
#include "beers/mip/MipSolverHelpers.h"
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
#include "beers/mip/TreeSearchDriver.h"
#include "mip/MipTimer.h"
#include "beers/util/MemoryProbe.h"
#include "presolve/HPresolve.h"
#include "presolve/HighsPostsolveStack.h"
#include "presolve/PresolveComponent.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"

using namespace beers::mip;

using std::fabs;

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
      pair_lineage(!lp.bilevel_.pairs.empty() ||
                   !lp.bilevel_.row_pairs.empty()),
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
      mipdata_->counters_.root_lp_time_,       mipdata_->counters_.root_sep_time_,
      mipdata_->counters_.compl_redcost_time_, mipdata_->compl_probe_.total_time,
      mipdata_->counters_.user_solution_cb_time_, timer_.read()};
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
  // W at the end of the first root evaluation (its internal restarts
  // included; a tree restart's root counts as tree work).
  if (mipdata_->counters_.solve_work.root_end < 0.0)
    mipdata_->counters_.solve_work.root_end = mipdata_->solveWork().total();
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
    if (mipdata_->compl_probe_.root_decisions > 0 ||
        mipdata_->compl_probe_.total_time >= 0.005) {
      std::string v =
          std::to_string((long long)mipdata_->compl_probe_.root_decisions) +
          " side" + (mipdata_->compl_probe_.root_decisions == 1 ? "" : "s") +
          " decided";
      v += beers::util::log_paren(
          beers::util::log_secs(mipdata_->compl_probe_.total_time));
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
  if (!submip || separation_diagnostics_ == nullptr) {
    mipdata_->counters_.separation_diagnostics.reset(
        new beers::mip::SeparationDiagnostics());
    separation_diagnostics_ = mipdata_->counters_.separation_diagnostics.get();
  }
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
    // pairs; a model whose pairs the bilevel presolve all resolved gets the
    // total alone rather than a "complementarity 0.00s" that is true by
    // construction.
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
    if (mipdata_->display_.compl_col_total_ || mipdata_->display_.compl_row_total_) {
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
          std::to_string(mipdata_->display_.compl_col_total_) + " column (" +
          std::to_string(mipdata_->display_.compl_col_kept_) + " kept), " +
          std::to_string(mipdata_->display_.compl_row_total_) + " row (" +
          std::to_string(mipdata_->display_.compl_row_kept_) + " kept)" + skips +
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
    // A feasible stored solution (a MIP start) makes a model that presolve
    // calls infeasible feasible within the tolerances; cleanupSolve then
    // reports it as optimal, and so does this line.
    HighsModelStatus presolve_status = modelstatus_;
    if (presolve_status == HighsModelStatus::kInfeasible &&
        solution_objective_ != kHighsInf &&
        bound_violation_ <= options_mip_->mip_feasibility_tolerance &&
        integrality_violation_ <= options_mip_->mip_feasibility_tolerance &&
        row_violation_ <= options_mip_->mip_feasibility_tolerance &&
        complementarity_violation_ <= options_mip_->mip_feasibility_tolerance)
      presolve_status = HighsModelStatus::kOptimal;
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "Presolve: %s\n",
                 utilModelStatusToString(presolve_status).c_str());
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
  // misspelt bilevel_complementarity_branching_policy is reported even when the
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
                                 ? mipdata_->display_.incumbent_source_
                                 : kSolutionSourceNone);

  // The tree search itself (workers, per-node steps, sync, restarts, both
  // loops) lives in TreeSearchDriver; one instance per root evaluation.
  {
    TreeSearchDriver driver(*this, master_worker);
    if (driver.run()) goto restart;
  }

  cleanupSolve();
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
                                 ? mipdata_->display_.incumbent_source_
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
  // the enum is part of the library's API and must only grow at the end,
  // alongside kMax.
  bool complementarity_failed = false;
  if (havesolution && (complementarity_violation_ >
                           options_mip_->mip_feasibility_tolerance ||
                       complementarity_unverified)) {
    complementarity_failed = true;
    feasible = false;
  }

  // A feasible stored solution that no setup made the incumbent, because
  // presolve settled the model first (a MIP start of a model presolve calls
  // infeasible), becomes the incumbent now, so that the reported bounds
  // follow from it; an infeasible verdict then closes the gap at it.
  if (feasible && mipdata_->upper_bound == kHighsInf) {
    mipdata_->checkAddSolution();
    if (modelstatus_ == HighsModelStatus::kInfeasible &&
        mipdata_->upper_bound != kHighsInf)
      mipdata_->lower_bound = mipdata_->upper_bound;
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
      const double t_heur_node = mipdata_->counters_.user_solution_cb_node_time_;
      const double t_heur_root =
          std::max(0.0, mipdata_->counters_.user_solution_cb_time_ - t_heur_node);
      const double t_sep = mipdata_->counters_.root_sep_time_;
      const double t_rc = mipdata_->counters_.compl_redcost_time_;
      const double t_pr = mipdata_->compl_probe_.total_time;
      // Only the probe / redcost passes that ran INSIDE evaluateRootLp are
      // part of root_lp_time_; subtracting the totals (which include the
      // pass complementarityRootProbe makes from addIncumbent) zeroed this
      // row on probe-heavy instances.
      const double t_lp =
          std::max(0.0, mipdata_->counters_.root_lp_time_ -
                            mipdata_->counters_.compl_redcost_time_in_lp_ -
                            mipdata_->compl_probe_.total_time_in_root_lp);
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
      const double t_heur = mipdata_->counters_.user_solution_cb_time_;
      // Split the user-solution-callback time: the Dive-origin part is
      // node-level heuristic work (fired every K-th open node), NOT root
      // heuristics.  Charge it to its own "node heuristics" line so the "root
      // heuristics" figure reflects only the true end-of-root work.
      const double t_heur_node = mipdata_->counters_.user_solution_cb_node_time_;
      const double t_heur_root = std::max(0.0, t_heur - t_heur_node);
      const double t_sep = mipdata_->counters_.root_sep_time_;
      const double t_rc = mipdata_->counters_.compl_redcost_time_;
      const double t_pr = mipdata_->compl_probe_.total_time;
      // Only the probe / redcost passes that ran INSIDE evaluateRootLp are
      // part of root_lp_time_; subtracting the totals (which include the
      // pass complementarityRootProbe makes from addIncumbent) zeroed this
      // row on probe-heavy instances.
      const double t_lp =
          std::max(0.0, mipdata_->counters_.root_lp_time_ -
                            mipdata_->counters_.compl_redcost_time_in_lp_ -
                            mipdata_->compl_probe_.total_time_in_root_lp);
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
    const HighsNodeQueue::Footprint& afp = mipdata_->counters_.async_frontier_;
    fp.nodes += afp.nodes;
    fp.domchgs += afp.domchgs;
    fp.branchings += afp.branchings;
    fp.keys += afp.keys;
    fp.bytes += afp.bytes;
    const double peak_fp = std::max(mipdata_->nodequeue.peakFootprintBytes(),
                                    mipdata_->counters_.async_peak_footprint_bytes_);
    char ob[200];
    std::snprintf(ob, sizeof(ob),
                  "%lld (%lld stored changes, %.1f per node; %lld keys; "
                  "%.1f MB, peak %.1f MB)",
                  (long long)fp.nodes, (long long)fp.domchgs,
                  fp.nodes ? double(fp.domchgs) / double(fp.nodes) : 0.0,
                  (long long)fp.keys, fp.bytes / 1048576.0,
                  peak_fp / 1048576.0);
    row("Open nodes", ob);
    const double peak_mb = beers::memory_probe::peakRssMb();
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
  const int64_t leaves_retried = mipdata_->counters_.rejected_leaves_retried_;
  const int64_t leaves_rescued = mipdata_->counters_.rejected_leaves_rescued_;
  const int64_t leaves_branched = mipdata_->counters_.rejected_leaves_branched_;
  const int64_t leaves_pruned = mipdata_->counters_.rejected_leaves_pruned_;
  const bool pair_model = !orig_model_->bilevel_.pairs.empty() ||
                          !orig_model_->bilevel_.row_pairs.empty();
  if (pair_model &&
      (mipdata_->counters_.num_rejected_points_ || leaves_retried)) {
    char rj[200];
    std::snprintf(rj, sizeof(rj),
                  "%lld (max violation %.3g; leaves %lld re-solved tight, "
                  "%lld accepted, %lld re-branched, %lld pruned)",
                  (long long)mipdata_->counters_.num_rejected_points_,
                  mipdata_->counters_.max_rejected_violation_,
                  (long long)leaves_retried, (long long)leaves_rescued,
                  (long long)leaves_branched, (long long)leaves_pruned);
    row("Rejected points", rj);
    if (!hasAcceptedIncumbent() && mipdata_->counters_.num_rejected_points_)
      highsLogUser(options_mip_->log_options, HighsLogType::kWarning,
                   "No feasible solution accepted, but %lld candidate "
                   "solution(s) were rejected for violating the original "
                   "model by up to %.3g (numerical trouble; see "
                   "'untransformed violations' above)\n",
                   (long long)mipdata_->counters_.num_rejected_points_,
                   mipdata_->counters_.max_rejected_violation_);
  }
  // The search rules of a node relaxation other than the default; never
  // reached by the default, so ordinary logs keep their shape.
  const int64_t completions = mipdata_->counters_.node_lambda_completions_;
  const int64_t completion_failures = mipdata_->counters_.node_lambda_completion_failures_;
  const int64_t recoveries = mipdata_->counters_.node_recoveries_;
  const int64_t pool_separations = mipdata_->counters_.node_pool_separations_;
  if (completions || completion_failures || recoveries || pool_separations) {
    char nr[200];
    std::snprintf(nr, sizeof(nr),
                  "%lld lambda completions (%lld failed), %lld recoveries, "
                  "%lld pool separations (%lld rows refused)",
                  (long long)completions, (long long)completion_failures,
                  (long long)recoveries, (long long)pool_separations,
                  (long long)mipdata_->counters_.node_refused_cut_rows_.load());
    row("Node relaxation", nr);
  }
  row("LP iterations",
      std::to_string((long long unsigned)mipdata_->total_lp_iterations));
  // The guessed-cutoff sub-MIPs' iterations are not part of the count above
  // (guessed_cutoff_lp_iterations_); they are reported beside it.
  if (mipdata_->counters_.guessed_cutoff_lp_iterations_)
    cont("+ " +
         std::to_string(
             (long long unsigned)mipdata_->counters_.guessed_cutoff_lp_iterations_) +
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
  // The solve's own work W (beers/mip/SolveWork.h): the LP work of the
  // whole solve with the heuristics' work excluded, in effort seconds
  // (BEERS_TICKS_PER_SEC work units each), at the end of the solve and of
  // the first root evaluation; -V adds the parts.
  if (bl && !submip) {
    const double tps = beers::core::det_ticks_per_sec();
    const beers::mip::SolveWorkParts w = mipdata_->solveWork();
    const double root_end = mipdata_->counters_.solve_work.root_end;
    char wk[160];
    if (root_end >= 0.0)
      std::snprintf(wk, sizeof(wk), "%.3f effort-s (root %.3f)",
                    w.total() / tps, root_end / tps);
    else
      std::snprintf(wk, sizeof(wk), "%.3f effort-s", w.total() / tps);
    row("Work", wk);
    if (beers::util::beers_verbose()) {
      std::snprintf(wk, sizeof(wk),
                    "%.3f joint LP, %.3f face, %.3f clean-up, "
                    "%.3f completion",
                    w.joint / tps, w.face / tps, w.cleanup / tps,
                    w.completion / tps);
      cont(wk);
      std::snprintf(wk, sizeof(wk),
                    "%.3f probe, %.3f SD root, %.3f root race",
                    w.probe / tps, w.sd_root / tps, w.root_race / tps);
      cont(wk);
      std::snprintf(wk, sizeof(wk),
                    "tree workers: %.3f master, %.3f others, %.3f retired",
                    w.master / tps, w.other_workers / tps,
                    w.retired_workers / tps);
      cont(wk);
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
  if (!mipdata_->counters_.sepa_cut_totals.empty()) {
    int64_t total_cuts = 0;
    for (const auto& e : mipdata_->counters_.sepa_cut_totals) total_cuts += e.second.first;
    row("Cuts", std::to_string((long long)total_cuts));
    for (const auto& e : mipdata_->counters_.sepa_cut_totals) {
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
      auto sub = mipdata_->counters_.sepa_cut_breakdown.find(e.first);
      if (sub != mipdata_->counters_.sepa_cut_breakdown.end())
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
  // The heuristics report (-V): the bilevel layer prints the one table from
  // its own engines' rows and the ones the MIP solver ran (MipCounters).
  if (bl && !submip && callback_ && callback_->mip_heuristic_hook)
    callback_->mip_heuristic_hook->reportHeuristics(heuristicReport());
}

MipHeuristicReport HighsMipSolver::heuristicReport() const {
  MipHeuristicReport report;
  const double tps = beers::core::det_ticks_per_sec();
  report.work_end = mipdata_->solveWork().total() / tps;
  const double root_end = mipdata_->counters_.solve_work.root_end;
  report.work_root = root_end >= 0.0 ? root_end / tps : -1.0;
  {
    std::lock_guard<std::mutex> lk(mipdata_->counters_.heuristic_rows_mutex);
    report.rows = mipdata_->counters_.heuristic_rows;
  }
  if (hasAcceptedIncumbent()) {
    report.final_source =
        mipdata_->solutionSourceToString(mipdata_->display_.incumbent_source_)
            .c_str()[0];
    report.final_objective = solution_objective_;
  }
  for (int k = 0; k < kSolutionSourceCount && k < 64; ++k)
    if (mipdata_->counters_.incumbents_by_source[k] > 0)
      report.incumbents_by_source.emplace_back(
          mipdata_->solutionSourceToString(k).c_str()[0],
          mipdata_->counters_.incumbents_by_source[k]);
  return report;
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
    obj += static_cast<HighsCDouble>(lp->col_cost_[i]) * value;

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
