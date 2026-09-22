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

#include "bilevel/core/det_effort.hpp"
#include "bilevel/data/env_flag.hpp"
#include "bilevel/data/log_layout.hpp"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsModelUtils.h"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsDomain.h"
#include "mip/HighsImplications.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsSearch.h"
#include "mip/HighsSeparation.h"
#include "mip/MipTimer.h"
#include "presolve/HPresolve.h"
#include "presolve/HighsPostsolveStack.h"
#include "presolve/PresolveComponent.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"
#include "util/HighsNodeProfile.h"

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
    solutionFeasible(orig_model_, solution.col_value, &solution.row_value,
                     bound_violation_, row_violation_, integrality_violation_,
                     complementarity_violation_, quad_solution_objective_);
    solution_objective_ = double(quad_solution_objective_);
    solution_ = solution.col_value;
  }
}

HighsMipSolver::~HighsMipSolver() = default;

template <class F>
void HighsMipSolver::runTask(F&& f, highs::parallel::TaskGroup& tg,
                             bool parallel_lock, bool force_serial,
                             const std::vector<HighsInt>& indices) {
  if (indices.empty()) return;
  setParallelLock(parallel_lock);
  const bool spawn_tasks = !force_serial && indices.size() > 1 &&
                           !options_mip_->mip_search_simulate_concurrency;
  for (HighsInt i : indices) {
    if (spawn_tasks) {
      tg.spawn([&f, i] { f(i); });
    } else {
      f(i);
    }
  }
  if (spawn_tasks) {
    tg.taskWait();
  }
  setParallelLock(false);
}

// One-time summary of the parallel configuration (before the restart loop).
// Raw tuning dump: -V only (HBS_VERBOSE). The default view gets the wrapper's
// structured banner instead.
void HighsMipSolver::reportRunBanner() {
  // Honor output_flag: this dump goes to raw std::cout (it predates the
  // logging plumbing), so a silenced solve must skip it here -- the one
  // gate log_options would otherwise have applied (Appendix A residue).
  if (submip || !options_mip_->output_flag ||
      !highs::bilevel::util::hbs_env_on("HBS_VERBOSE", false))
    return;
  const int nthreads = highs::parallel::num_threads();
  const bool has_pairs = !model_->bilevel_.pairs.empty() ||
                         !model_->bilevel_.row_pairs.empty();
  // The real parallel probe is the background side-probe (default-on for
  // j>=2); it owns complementarity probing and reports here.  Single-sourced
  // with the actual gate
  // (HighsMipSolverData::complementarityBackgroundEnabled: j>=2 unless
  // HIGHS_COMPL_PROBE_BACKGROUND overrides).
  const bool probe_par =
      has_pairs && mipdata_->complementarityBackgroundEnabled();
  // PADM portfolio is a wrapper-side root heuristic (LP-LP / complementarity
  // path); report its intended state from the same signals.
  const bool padm_portfolio =
      has_pairs && nthreads > 1 &&
      highs::bilevel::util::hbs_env_on("HBS_PADM_PORTFOLIO", true);
  const bool tree_on = getMaxNumWorkers() > 1;
  const bool tree_async =
      tree_on && has_pairs &&
      highs::bilevel::util::hbs_env_on("HBS_TREE_ASYNC", true);
  std::cout << "[parallel] threads=" << nthreads
            << "  probing=" << (probe_par ? "on" : "off")
            << "  padm-portfolio=" << (padm_portfolio ? "on" : "off")
            << "  tree-search=" << (tree_on ? "on" : "off");
  if (tree_on) std::cout << (tree_async ? " (async)" : " (barrier)");
  std::cout << '\n';

  // Full effective configuration (env value with trailing '*' if overridden,
  // else the default). One place to see every tuning flag for a run.
  auto ev = [](const char* n, const char* def) -> std::string {
    const char* v = std::getenv(n);
    return v ? std::string(v) + "*" : std::string(def);
  };
  std::cout << "[config] max-workers=" << getMaxNumWorkers()
            << " (HBS_TREE_WORKERS=" << ev("HBS_TREE_WORKERS", "j+1")
            << ")\n";
  std::cout << "[config] defer-secs=" << ev("HBS_PARALLEL_START_SECS", "2.0")
            << " defer-nodes=" << ev("HBS_PARALLEL_START_NODES", "5000")
            << "  plunge=" << ev("HBS_PLUNGE", "adaptive")
            << "\n";
  std::cout << "[config] cut-detector window=" << ev("HBS_CUTUSE_WINDOW", "50")
            << " minfrac=" << ev("HBS_CUTUSE_MINFRAC", "0.15") << "\n";
  std::cout << "[config] cuts compl=" << options_mip_->mip_complementarity_cuts
            << " root=" << options_mip_->mip_complementarity_root_cuts
            << " node=" << options_mip_->mip_complementarity_node_cuts
            << " branch-rule="
            << options_mip_->mip_complementarity_branching_rule
            << " freq=" << options_mip_->mip_complementarity_cut_frequency
            << " globalize=" << ev("HIGHS_COMPL_GLOBALIZE", "2")
            << " redcost=" << ev("HIGHS_COMPL_REDCOST", "3") << "\n";
  std::cout << "[config] probe-bg="
            << ev("HIGHS_COMPL_PROBE_BACKGROUND", "auto")
            << " padm-portfolio=" << ev("HBS_PADM_PORTFOLIO", "auto")
            << "\n";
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
      !highs::bilevel::util::hbs_env_on("HBS_VERBOSE", false))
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
  if (!submip && !options_mip_->timeless_log &&
      model_->bilevel_.from_bilevel_driver() &&
      modelstatus_ == HighsModelStatus::kNotset)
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
      if (mipdata_->bgprobe_fixings_total)
        v += ", " + std::to_string((long long)mipdata_->bgprobe_fixings_total) +
             " from the background probe";
      v += highs::bilevel::util::log_paren(
          highs::bilevel::util::log_secs(mipdata_->root_probe_time_));
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s",
                   highs::bilevel::util::log_row("Compl. probe", v).c_str());
    }
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "%s\nStart branch-and-bound\n",
                 highs::bilevel::util::log_phase_close().c_str());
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

// Worker ramp-up policy: begin the parallel ramp (nodeLim 1 -> inf) the
// first time the deferred-parallelization thresholds arm; until then nodeLim
// stays inf so the serial phase does full plunges.  Once every worker
// exists, the per-dive node limit doubles until it exceeds 100, which
// restores full plunges (nodeLim = inf).  `parallelArmed` is invoked lazily,
// exactly as the old inline short-circuit did (it latches internally).
template <typename ArmedFn>
static void updateWorkerRampUp(HighsInt& nodeLim, const HighsInt num_workers,
                               const HighsInt max_num_workers,
                               ArmedFn&& parallelArmed) {
  if (nodeLim == kHighsIInf && num_workers < max_num_workers &&
      parallelArmed())
    nodeLim = 1;

  if (nodeLim != kHighsIInf) {
    if (num_workers >= max_num_workers) {
      nodeLim = std::max(HighsInt{20}, 2 * nodeLim);
    }
    if (nodeLim > 100) {
      nodeLim = kHighsIInf;
    }
  }
}

// One dive of worker i, bounded by nodeLim (kHighsIInf = unbounded).
// Returns true when this worker's plunge loop must stop (suboptimal node,
// or the dive node limit was reached).  The old `dive` lambda of run().
bool HighsMipSolver::diveWorker(HighsInt i, HighsInt nodeLim) {
  HighsMipWorker& worker = mipdata_->workers[i];
  const int64_t diveNodeLim = nodeLim == kHighsIInf
                                  ? std::numeric_limits<int64_t>::max()
                                  : worker.search_ptr_->nnodes + nodeLim;
  if (!worker.search_ptr_->currentNodePruned()) {
    if (!mipdata_->parallelLockActive()) profiling_->start(kMipClockTheDive);
    const HighsSearch::NodeResult search_dive_result =
        worker.search_ptr_->dive(diveNodeLim);
    if (!mipdata_->parallelLockActive()) profiling_->stop(kMipClockTheDive);
    if (search_dive_result == HighsSearch::NodeResult::kSubOptimal) {
      return true;
    }
    worker.search_ptr_->getLocalLeaves()++;
  }
  return nodeLim != kHighsIInf && worker.search_ptr_->nnodes >= diveNodeLim;
}

// Apply background side-probe fixings (main thread is the sole domain
// writer): add them to the global domain, propagate, and prune the
// now-redundant open nodes. A separate prune from the barrier's own prune so
// the node-kill count is attributable to the probe (logged when it kills
// nodes). A proof of no improvement below the cutoff closes the tree.
//
// Called from HighsMipSolver::run at the sync barrier and only when !submip.
// Kept out of run() because none of it is vanilla-path code: it is inert
// unless the model carries complementarity pairs and the side probe is armed
// (j >= 2), so on a plain MIP it is 60 lines run() has to be read past.
static void applyBackgroundProbeResults(HighsMipSolverData& mipdata,
                                        const HighsOptions& options) {
  std::vector<HighsDomainChange> bgfix;
  const bool bgproved = mipdata.backgroundProbeDrain(bgfix);
  if (bgproved) {
    mipdata.getDomain().markInfeasible();
    highsLogUser(options.log_options, HighsLogType::kInfo,
                 "[probe-bg] side-probe proved no improvement below the "
                 "cutoff -> tree closed\n");
  } else if (!bgfix.empty()) {
    const int64_t nodes_before = mipdata.nodequeue.numActiveNodes();
    for (const auto& d : bgfix) {
      if (mipdata.getDomain().infeasible()) break;
      mipdata.getDomain().changeBound(d, HighsDomain::Reason::unspecified());
    }
    if (!mipdata.getDomain().infeasible()) mipdata.getDomain().propagate();
    mipdata.pruned_treeweight += mipdata.nodequeue.pruneInfeasibleNodes(
        mipdata.getDomain(), mipdata.feastol);
    const int64_t killed = nodes_before - mipdata.nodequeue.numActiveNodes();
    mipdata.bgprobe_fixings_total += (int64_t)bgfix.size();
    mipdata.bgprobe_nodes_killed += killed;
    // Report every time the side probe lands fixings on the tree. `removed`
    // is the DIRECT effect (open nodes that contradict a fixing, pruned now);
    // the larger, indirect effect is the tightened global domain shrinking
    // the nodes branched after this point, which shows up in the final node
    // count rather than here.
    highsLogUser(options.log_options, HighsLogType::kInfo,
                 "[probe-bg] side-probe applied %d global fixings "
                 "(removed %d open tree nodes directly)\n",
                 (int)bgfix.size(), (int)killed);
  }
  // Non-fixing by-products: the improving-solution lower bound folds
  // into every updateLowerBound call; harvested dual proofs get a
  // one-shot FBBT against the global domain (same cutoff-valid class
  // as the fixings), then the domain re-propagates.
  std::vector<HighsMipSolverData::ProbeProof> bgproofs;
  const double bg_improving_lb =
      mipdata.backgroundProbeDrainByproducts(bgproofs);
  if (bg_improving_lb != -kHighsInf)
    mipdata.updateProbeImprovingLb(bg_improving_lb);
  if (!bgproofs.empty() && !mipdata.getDomain().infeasible()) {
    HighsInt proof_changes = 0;
    for (const auto& proof : bgproofs) {
      if (mipdata.getDomain().infeasible()) break;
      proof_changes += mipdata.applyProbeProofFBBT(proof);
    }
    if (proof_changes) {
      if (!mipdata.getDomain().infeasible()) mipdata.getDomain().propagate();
      mipdata.pruned_treeweight += mipdata.nodequeue.pruneInfeasibleNodes(
          mipdata.getDomain(), mipdata.feastol);
      highsLogUser(options.log_options, HighsLogType::kInfo,
                   "[probe-bg] %d dual proofs tightened %d global "
                   "bounds\n",
                   (int)bgproofs.size(), (int)proof_changes);
    }
  }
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
    extern double hpresolve_compl_time_global;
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
        highs::bilevel::util::log_row(
            "Presolve", value + highs::bilevel::util::log_paren(
                                    highs::bilevel::util::log_secs(
                                        root_timing_presolve)))
            .c_str());
    if (mipdata_->compl_col_total_ || mipdata_->compl_row_total_) {
      const std::string census =
          std::to_string(mipdata_->compl_col_total_) + " column (" +
          std::to_string(mipdata_->compl_col_kept_) + " kept), " +
          std::to_string(mipdata_->compl_row_total_) + " row (" +
          std::to_string(mipdata_->compl_row_kept_) + " kept)" +
          highs::bilevel::util::log_paren(
              highs::bilevel::util::log_secs(compl_presolve_time));
      highsLogUser(
          options_mip_->log_options, HighsLogType::kInfo, "%s",
          highs::bilevel::util::log_row("Compl. presolve", census).c_str());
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

  if (modelstatus_ != HighsModelStatus::kNotset) {
    // Presolve settled it: no root block will open, so nothing else would
    // close the Single-level Reformulation block the driver opened.
    if (!submip && model_->bilevel_.from_bilevel_driver())
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "%s\n",
                   highs::bilevel::util::log_phase_close().c_str());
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
  mipdata_->printDisplayLine();

  // Start the background side-probe (default-on for j>=2; the serial root probe
  // is skipped in that case, so the tree starts immediately and the side probe
  // front-loads the same fixings concurrently). Root eval (incl. any internal
  // restart) is complete and the incumbent exists, so the probe has a valid
  // cutoff and a stable root-domain snapshot; its fixings apply at the barrier.
  if (!submip) mipdata_->startBackgroundProbe(mipdata_->getLp());

  // Worker count (incl. the complementarity nthreads+1 cap and the
  // HBS_TREE_WORKERS override) is decided in getMaxNumWorkers().
  const HighsInt max_num_workers = getMaxNumWorkers();
  HighsInt num_workers = 1;
  highs::parallel::TaskGroup tg;
  // Asynchronous tree search for pair models (see the block after the main
  // loop).  Plain MIPs keep upstream's barrier loop untouched.
  const bool async_tree =
      !submip && max_num_workers > 1 &&
      (!model_->bilevel_.pairs.empty() || !model_->bilevel_.row_pairs.empty()) &&
      highs::bilevel::util::hbs_env_on("HBS_TREE_ASYNC", true);
  bool async_started = false;
  // Per-worker busy-time accounting (idleness diagnostic). resize preserves any
  // accumulation across restarts (max_num_workers is stable).
  mipdata_->worker_busy_time_.resize(std::max(max_num_workers, HighsInt{1}), 0.0);

  auto destroyOldWorkers = [&]() {
    if (mipdata_->workers.size() <= 1) return;
    while (mipdata_->domains.size() > 1) {
      mipdata_->domains.pop_back();
    }
    while (mipdata_->lps.size() > 1) {
      mipdata_->lps.pop_back();
    }
    while (mipdata_->pseudocosts.size() > 1) {
      mipdata_->pseudocosts.pop_back();
    }
    while (mipdata_->workers.size() > 1) {
      mipdata_->workers.pop_back();
    }
    while (mipdata_->cutpools.size() > 1) {
      mipdata_->cutpools.pop_back();
    }
    while (mipdata_->conflictpools.size() > 1) {
      mipdata_->conflictpools.pop_back();
    }
  };

  auto createNewWorkers = [&](HighsInt num_new_workers) {
    if (num_new_workers <= 0) return;
    // Remove all cuts from non-global pool for copied LP
    mipdata_->lps.emplace_back(mipdata_->getLp());
    // Have to set the global sub-solver call time pointer here for
    // new worker 0, since
    // HighsLpRelaxation::removeWorkerSpecificRows(); solves an LP
    mipdata_->lps.back().setProfiling(this->profiling_);
    mipdata_->lps.back().removeWorkerSpecificRows();
    for (HighsInt i = 0; i != num_new_workers; ++i) {
      if (i != 0) {
        mipdata_->lps.emplace_back(mipdata_->lps.back());
        mipdata_->lps.back().setProfiling(this->profiling_);
      }
      mipdata_->domains.emplace_back(mipdata_->getDomain());
      mipdata_->cutpools.emplace_back(
          numCol(), options_mip_->mip_pool_age_limit,
          options_mip_->mip_pool_soft_limit, mipdata_->cutpools.size());
      mipdata_->conflictpools.emplace_back(5 * options_mip_->mip_pool_age_limit,
                                           options_mip_->mip_pool_soft_limit);
      mipdata_->domains.back().addCutpool(mipdata_->cutpools.back());
      assert(mipdata_->domains.back().getDomainChangeStack().empty());
      mipdata_->domains.back().addConflictPool(mipdata_->conflictpools.back());
      mipdata_->pseudocosts.emplace_back(*this);
      mipdata_->workers.emplace_back(
          *this, &mipdata_->lps.back(), &mipdata_->domains.back(),
          &mipdata_->cutpools.back(), &mipdata_->conflictpools.back(),
          &mipdata_->pseudocosts.back());
      mipdata_->lps.back().setMipWorker(mipdata_->workers.back());
      mipdata_->lps.back().notifyCutPoolsLpCopied(1);
      mipdata_->workers.back().randgen.initialise(options_mip_->random_seed +
                                                  mipdata_->workers.size() - 1);
      mipdata_->workers.back().nodequeue.setNumCol(numCol());
      mipdata_->debugSolution.registerDomain(
          mipdata_->workers.back().search_ptr_->getLocalDomain());
    }
  };

  // Use case: Change pointers in master worker to local copies of global info
  auto constructAdditionalWorkerData = [&](HighsMipWorker& worker) {
    assert(mipdata_->cutpools.size() == 1 &&
           mipdata_->conflictpools.size() == 1);
    assert(&worker == &mipdata_->workers[0]);
    mipdata_->cutpools.emplace_back(numCol(), options_mip_->mip_pool_age_limit,
                                    options_mip_->mip_pool_soft_limit, 1);
    worker.setCutPool(&mipdata_->cutpools.back());
    mipdata_->conflictpools.emplace_back(5 * options_mip_->mip_pool_age_limit,
                                         options_mip_->mip_pool_soft_limit);
    worker.setConflictPool(&mipdata_->conflictpools.back());
    mipdata_->domains.emplace_back(mipdata_->getDomain());
    worker.setGlobalDomain(&mipdata_->domains.back());
    worker.getGlobalDomain().addCutpool(worker.getCutPool());
    assert(worker.getGlobalDomain().getDomainChangeStack().empty());
    worker.getGlobalDomain().addConflictPool(worker.getConflictPool());
    mipdata_->pseudocosts.emplace_back(*this);
    worker.setPseudocost(&mipdata_->pseudocosts.back());
    worker.getLpRelaxation().setMipWorker(worker);
    worker.resetSearch();
    worker.resetSepa();
    worker.nodequeue.clear();
    worker.nodequeue.setNumCol(numCol());
  };

  auto syncSolutions = [&]() -> void {
    // Note: Upper bound / limit of workers updated via addIncumbent
    for (HighsMipWorker& worker : mipdata_->workers) {
      for (auto& sol : worker.solutions_) {
        mipdata_->addIncumbent(std::get<0>(sol), std::get<1>(sol),
                               std::get<2>(sol));
      }
      worker.solutions_.clear();
    }
  };

  auto syncPools = [&](std::vector<HighsInt>& indices) -> void {
    if (!mipdata_->hasMultipleWorkers() || mipdata_->parallelLockActive())
      return;
    for (const HighsInt i : indices) {
      mipdata_->workers[i].getConflictPool().syncConflictPool(
          mipdata_->getConflictPool());
      mipdata_->workers[i].getCutPool().syncCutPool(*this,
                                                    mipdata_->getCutPool());
    }
    mipdata_->getCutPool().performAging();
    mipdata_->getConflictPool().performAging();
  };

  auto syncGlobalDomain = [&](std::vector<HighsInt>& indices) -> void {
    if (!mipdata_->hasMultipleWorkers()) return;
    for (const HighsInt i : indices) {
      HighsMipWorker& worker = mipdata_->workers[i];
      const auto& domchgstack = worker.getGlobalDomain().getDomainChangeStack();
      for (const HighsDomainChange& domchg : domchgstack) {
        // Complementarity propagation pushes ROW-bound entries (isRow) whose
        // .column is a row index: compare against the global domain's ROW
        // bounds for those (changeBound itself is already isRow-aware).
        const HighsDomain& dom = mipdata_->getDomain();
        const double cur_lower = domchg.isRow ? dom.row_lower_[domchg.column]
                                              : dom.col_lower_[domchg.column];
        const double cur_upper = domchg.isRow ? dom.row_upper_[domchg.column]
                                              : dom.col_upper_[domchg.column];
        if ((domchg.boundtype == HighsBoundType::kLower &&
             domchg.boundval > cur_lower) ||
            (domchg.boundtype == HighsBoundType::kUpper &&
             domchg.boundval < cur_upper)) {
          mipdata_->getDomain().changeBound(domchg,
                                            HighsDomain::Reason::unspecified());
        }
      }
    }
  };

  auto doResetWorkerDomain = [&](HighsInt i) {
    HighsMipWorker& worker = mipdata_->workers[i];
    for (const HighsDomainChange& domchg :
         mipdata_->getDomain().getDomainChangeStack()) {
      worker.getGlobalDomain().changeBound(domchg,
                                           HighsDomain::Reason::unspecified());
    }
#ifndef NDEBUG
    for (HighsInt col = 0; col < numCol(); ++col) {
      assert(mipdata_->getDomain().col_lower_[col] ==
             worker.getGlobalDomain().col_lower_[col]);
      assert(mipdata_->getDomain().col_upper_[col] ==
             worker.getGlobalDomain().col_upper_[col]);
    }
#endif
    worker.getGlobalDomain().setDomainChangeStack(
        std::vector<HighsDomainChange>());
    // Warning: Resetting local domain cannot be done in parallel (changes
    // propagationDomains of main pool)
    worker.search_ptr_->resetLocalDomain();
    worker.getGlobalDomain().clearChangedCols();
  };

  auto resetGlobalDomain = [&](bool force, bool resetWorkers) -> void {
    // if global propagation found bound changes, we update the domain
    if (!mipdata_->getDomain().getChangedCols().empty() || force) {
      profiling_->start(kMipClockUpdateLocalDomain);
      highsLogDev(options_mip_->log_options, HighsLogType::kInfo,
                  "added %" HIGHSINT_FORMAT " global bound changes\n",
                  (HighsInt)mipdata_->getDomain().getChangedCols().size());
      mipdata_->cliquetable.cleanupFixed(mipdata_->getDomain());
      if (mipdata_->hasMultipleWorkers() && resetWorkers) {
        // Sync worker domains here. cleanupFixed might have found extra changes
        std::vector<HighsInt> indices(num_workers);
        std::iota(indices.begin(), indices.end(), 0);
        runTask(doResetWorkerDomain, tg, false, true, indices);
      }
      for (const HighsInt col : mipdata_->getDomain().getChangedCols())
        mipdata_->implications.cleanupVarbounds(col);

      mipdata_->getDomain().setDomainChangeStack(
          std::vector<HighsDomainChange>());
      if (!mipdata_->hasMultipleWorkers())
        master_worker.search_ptr_->resetLocalDomain();
      mipdata_->getDomain().clearChangedCols();
      mipdata_->removeFixedIndices();
      profiling_->stop(kMipClockUpdateLocalDomain);
    }
  };

  auto syncGlobalPseudoCost = [&]() -> void {
    if (!mipdata_->hasMultipleWorkers()) return;
    for (HighsMipWorker& worker : mipdata_->workers) {
      mipdata_->getPseudoCost().flushPseudoCost(worker.getPseudocost());
    }
  };

  auto resetWorkerPseudoCosts = [&](std::vector<HighsInt>& indices) {
    if (!mipdata_->hasMultipleWorkers()) return;
    auto doResetWorkerPseudoCost = [&](HighsInt i) -> void {
      mipdata_->getPseudoCost().syncPseudoCost(
          mipdata_->workers[i].getPseudocost());
    };
    runTask(doResetWorkerPseudoCost, tg, false, false, indices);
  };

  master_worker.resetSearch();
  master_worker.resetSepa();
  master_worker.nodequeue.clear();
  master_worker.nodequeue.setNumCol(numCol());
  master_worker.upper_bound = mipdata_->upper_bound;
  master_worker.upper_limit = mipdata_->upper_limit;
  master_worker.optimality_limit = mipdata_->optimality_limit;
  destroyOldWorkers();
  mipdata_->debugSolution.registerDomain(
      master_worker.search_ptr_->getLocalDomain());

  profiling_->start(kMipClockSearch);
  int64_t numStallNodes = 0;
  int64_t lastLbLeave = 0;
  int64_t numQueueLeaves = 0;
  HighsInt numHugeTreeEstim = 0;
  int64_t numNodesLastCheck = mipdata_->num_nodes;
  int64_t nextCheck = mipdata_->num_nodes;
  double treeweightLastCheck = 0.0;
  double upperLimLastCheck = mipdata_->upper_limit;
  double lowerBoundLastCheck = mipdata_->lower_bound;

  enum class RestartVote { kNoCheck, kNoHugeTree, kHugeTree, kWouldRestart };

  auto nodesInstalled = [&]() -> bool {
    for (const HighsMipWorker& worker : mipdata_->workers) {
      if (worker.search_ptr_->hasNode()) return true;
    }
    return false;
  };

  auto checkRestart = [&](const HighsMipWorker& worker,
                          HighsInt numWorkerVotes) -> RestartVote {
    int64_t nNodes = worker.search_ptr_->nnodes + mipdata_->num_nodes;
    if (!submip && nNodes >= nextCheck && mipdata_->restartAllowed()) {
      const HighsInt nTreeRestarts =
          mipdata_->numRestarts - mipdata_->numRestartsRoot;
      const HighsCDouble treeWeight =
          worker.search_ptr_->treeweight + mipdata_->pruned_treeweight;
      double currNodeEstim =
          numNodesLastCheck - mipdata_->num_nodes_before_run +
          (nNodes - numNodesLastCheck) * double(1.0 - treeWeight) /
              std::max(double(treeWeight - treeweightLastCheck),
                       mipdata_->epsilon);
      // printf(
      //     "nTreeRestarts: %d, numNodesThisRun: %ld, numNodesLastCheck: %ld,
      //     " "currNodeEstim: %g, " "prunedTreeWeightDelta: %g,
      //     numHugeTreeEstim: %d, numLeavesThisRun:
      //     "
      //     "%ld\n",
      //     nTreeRestarts, mipdata_->num_nodes -
      //     mipdata_->num_nodes_before_run, numNodesLastCheck -
      //     mipdata_->num_nodes_before_run, currNodeEstim, 100.0 *
      //     double(mipdata_->pruned_treeweight - treeweightLastCheck),
      //     numHugeTreeEstim,
      //     mipdata_->num_leaves - mipdata_->num_leaves_before_run);

      bool doRestart = false;

      const double fixingRate = mipdata_->percentageInactiveIntegers();

      // Pure pair models: gate tree restarts on the same >= 10%
      // resolved-since-last-rebuild signal the root restart uses, else the
      // rebuild is byte-identical and restarts loop forever.  kNoHugeTree
      // resets the vote counter so the vote can rebuild if fixings arrive.
      // (rationale + measurements: docs/restart_policy.md)
      if (mipdata_->isPurePairModel() && fixingRate < 10.0)
        return RestartVote::kNoHugeTree;

      double activeIntegerRatio = 1.0 - fixingRate / 100.0;
      activeIntegerRatio *= activeIntegerRatio;
      bool hugeTree = false;

      if (!doRestart) {
        double gapReduction = 1.0;
        if (worker.upper_limit != kHighsInf) {
          double oldGap = upperLimLastCheck - lowerBoundLastCheck;
          double newGap = worker.upper_limit - mipdata_->lower_bound;
          gapReduction = oldGap / newGap;
        }

        if (gapReduction < 1.0 + (0.05 / activeIntegerRatio) &&
            currNodeEstim >= activeIntegerRatio * 20 *
                                 (nNodes - mipdata_->num_nodes_before_run)) {
          hugeTree = true;
        } else {
          numWorkerVotes = -kHighsIInf;
        }

        int64_t minHugeTreeOffset =
            (mipdata_->num_leaves + worker.search_ptr_->nleaves -
             mipdata_->num_leaves_before_run) /
            1000;
        int64_t minHugeTreeEstim = HighsIntegers::nearestInteger(
            activeIntegerRatio * (10 + minHugeTreeOffset) *
            std::pow(1.5, nTreeRestarts));

        doRestart = numHugeTreeEstim + numWorkerVotes >= minHugeTreeEstim;
      }

      if (doRestart) return RestartVote::kWouldRestart;
      if (hugeTree) return RestartVote::kHugeTree;
      return RestartVote::kNoHugeTree;
    }
    return RestartVote::kNoCheck;
  };

  auto performRestart = [&] {
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "\nRestarting search from the root node\n");
    // The side-probe's root-domain snapshot is stale after a restart
    // (re-presolve may renumber columns); stop it here and let the post-restart
    // root eval re-spawn it with a fresh snapshot.
    mipdata_->stopBackgroundProbe();
    mipdata_->performRestart();
    profiling_->stop(kMipClockSearch);
  };

  auto checkWorkerRestartVotes =
      [&](const std::vector<RestartVote>& votes) -> bool {
    HighsInt numVoters = 0;
    HighsInt numHugeTreeVotes = 0;
    HighsInt numRestartVotes = 0;
    for (const RestartVote vote : votes) {
      if (vote != RestartVote::kNoCheck) {
        ++numVoters;
        if (vote == RestartVote::kWouldRestart) {
          numRestartVotes++;
        } else if (vote == RestartVote::kHugeTree) {
          numHugeTreeVotes++;
        }
      }
    }
    bool forcedRestart = false;
    if (mipdata_->restartAllowed() && numVoters >= 2 &&
        numRestartVotes / static_cast<double>(numVoters) >= 0.25) {
      forcedRestart = true;
    }
    // Force a restart if enough individual workers vote for it
    if (forcedRestart) {
      performRestart();
      return true;
    }
    // Using joint information after workers are synced, query a restart
    const RestartVote vote = checkRestart(
        master_worker, (numRestartVotes + numHugeTreeVotes + 2) / 2);
    if (vote == RestartVote::kWouldRestart) {
      performRestart();
      return true;
    }

    // Update the appropriate values in case of no restart
    if (vote == RestartVote::kHugeTree) {
      nextCheck = mipdata_->num_nodes + 100;
      numHugeTreeEstim += (numRestartVotes + numHugeTreeVotes + 2) / 2;
    } else if (vote == RestartVote::kNoHugeTree) {
      numHugeTreeEstim = 0;
      treeweightLastCheck = static_cast<double>(mipdata_->pruned_treeweight);
      numNodesLastCheck = mipdata_->num_nodes;
      upperLimLastCheck = mipdata_->upper_limit;
      lowerBoundLastCheck = mipdata_->lower_bound;
    }
    return false;
  };

  auto getSearchIndicesWithNoNodes = [&](std::vector<HighsInt>& indices,
                                         std::vector<RestartVote>& restarts) {
    indices.clear();
    std::fill(restarts.begin(), restarts.end(), RestartVote::kNoCheck);

    const HighsInt num_search_workers =
        std::min(num_workers,
                 static_cast<HighsInt>(mipdata_->nodequeue.numActiveNodes()));
    const HighsInt num_heuristic_workers =
        mipdata_->upper_bound < kHighsInf
            ? std::max(HighsInt{1}, (num_search_workers + 3) / 4)
            : std::max(HighsInt{1}, (num_search_workers + 1) / 2);

    for (HighsInt i = 0; i < num_search_workers; i++) {
      assert(!mipdata_->workers[i].search_ptr_->hasNode());
      indices.emplace_back(i);
      mipdata_->workers[i].setAllowHeuristics(i < num_heuristic_workers);
    }
  };

  // HBS_NODE_PROFILE driver-segment timing (serial): RAII accumulator.
  static const bool _drv_prof = std::getenv("HBS_NODE_PROFILE") != nullptr;
  struct DrvTimer {
    bool on;
    HighsTimer& t;
    double t0;
    double& acc;
    DrvTimer(bool o, HighsTimer& tm, double& a)
        : on(o), t(tm), t0(o ? tm.read() : 0.0), acc(a) {}
    ~DrvTimer() {
      if (on) acc += t.read() - t0;
    }
  };

  auto installNodes = [&](std::vector<HighsInt>& indices,
                          bool& limit_reached) -> void {
    DrvTimer _dt(_drv_prof, timer_, mipdata_->drv_queue_time_);
    const HighsInt bb_interval =
        options_mip_->mip_best_bound_node_interval > 0
            ? options_mip_->mip_best_bound_node_interval
            : 10;

    for (const HighsInt i : indices) {
      if ((indices.size() == 1 && numQueueLeaves - lastLbLeave >= bb_interval) ||
          (indices.size() > 1 && i == 0)) {
        mipdata_->workers[i].search_ptr_->installNode(
            mipdata_->nodequeue.popBestBoundNode());
        lastLbLeave = numQueueLeaves;
      } else {
        HighsInt bestBoundNodeStackSize =
            mipdata_->nodequeue.getBestBoundDomchgStackSize();
        double bestBoundNodeLb = mipdata_->nodequeue.getBestLowerBound();
        HighsNodeQueue::OpenNode nextNode(mipdata_->nodequeue.popBestNode());
        if (nextNode.lower_bound == bestBoundNodeLb &&
            (HighsInt)nextNode.domchgstack.size() == bestBoundNodeStackSize)
          lastLbLeave = numQueueLeaves;
        mipdata_->workers[i].search_ptr_->installNode(std::move(nextNode));
      }

      ++numQueueLeaves;

      if (mipdata_->workers[i].search_ptr_->getCurrentEstimate() >=
          mipdata_->upper_limit) {
        ++numStallNodes;
        if (options_mip_->mip_max_stall_nodes != kHighsIInf &&
            numStallNodes >= options_mip_->mip_max_stall_nodes) {
          limit_reached = true;
          modelstatus_ = HighsModelStatus::kSolutionLimit;
          break;
        }
      } else
        numStallNodes = 0;
    }
  };

  auto evaluateNode = [&](HighsInt i) -> bool {
    if (!mipdata_->parallelLockActive())
      profiling_->start(kMipClockEvaluateNode1);
    if (mipdata_->workers[i].search_ptr_->evaluateNode() ==
        HighsSearch::NodeResult::kSubOptimal) {
      HighsNodeQueue& globalqueue = mipdata_->parallelLockActive()
                                        ? mipdata_->workers[i].nodequeue
                                        : mipdata_->nodequeue;
      mipdata_->workers[i].search_ptr_->currentNodeToQueue(globalqueue);
      if (!mipdata_->parallelLockActive())
        profiling_->stop(kMipClockEvaluateNode1);
      return true;
    }
    if (!mipdata_->parallelLockActive())
      profiling_->stop(kMipClockEvaluateNode1);
    return false;
  };

  auto pruneNode = [&](HighsInt i) -> bool {
    DrvTimer _dt(_drv_prof, timer_, mipdata_->drv_prune_time_);
    if (!mipdata_->parallelLockActive())
      profiling_->start(kMipClockNodePrunedLoop);
    bool pruned = false;
    if (mipdata_->workers[i].search_ptr_->currentNodePruned()) {
      mipdata_->workers[i].search_ptr_->backtrack();
      mipdata_->workers[i].getGlobalDomain().propagate();
      pruned = true;
      ++mipdata_->workers[i].search_ptr_->getLocalNodes();
      ++mipdata_->workers[i].search_ptr_->getLocalLeaves();
    }
    if (!mipdata_->parallelLockActive())
      profiling_->stop(kMipClockNodePrunedLoop);
    return mipdata_->workers[i].getGlobalDomain().infeasible() || pruned;
  };

  auto separateAndStoreBasis = [&](HighsInt i) -> bool {
    DrvTimer _dt(_drv_prof, timer_, mipdata_->drv_sepa_time_);
    HighsMipWorker& worker = mipdata_->workers[i];
    if (options_mip_->mip_allow_cut_separation_at_nodes) {
      DrvTimer _dts(_drv_prof, timer_, mipdata_->drv_sepa_separate_time_);
      if (!mipdata_->parallelLockActive())
        profiling_->start(kMipClockNodeSearchSeparation);
      worker.sepa_ptr_->separate(worker.search_ptr_->getLocalDomain());
      if (!mipdata_->parallelLockActive())
        profiling_->stop(kMipClockNodeSearchSeparation);
    } else {
      worker.getCutPool().performAging();
    }
    const double _basis_t0 = _drv_prof ? timer_.read() : 0.0;

    if (worker.getGlobalDomain().infeasible()) {
      worker.search_ptr_->cutoffNode();
      HighsNodeQueue& globalqueue = mipdata_->parallelLockActive()
                                        ? worker.nodequeue
                                        : mipdata_->nodequeue;
      worker.search_ptr_->openNodesToQueue(globalqueue);
      return true;
    }

    if (worker.getLpRelaxation().getStatus() !=
            HighsLpRelaxation::Status::kError &&
        worker.getLpRelaxation().getStatus() !=
            HighsLpRelaxation::Status::kNotSet)
      worker.getLpRelaxation().storeBasis();

    std::shared_ptr<const HighsBasis> basis =
        worker.getLpRelaxation().getStoredBasis();
    if (!basis ||
        !isBasisConsistent(worker.getLpRelaxation().getLp(), *basis)) {
      HighsBasis b = mipdata_->firstrootbasis;
      b.row_status.resize(worker.getLpRelaxation().numRows(),
                          HighsBasisStatus::kBasic);
      basis = std::make_shared<const HighsBasis>(std::move(b));
      worker.getLpRelaxation().setStoredBasis(basis);
    }

    if (_drv_prof)
      mipdata_->drv_sepa_basis_time_ += timer_.read() - _basis_t0;
    return false;
  };

  auto backtrackPlunge = [&](HighsInt i) {
    DrvTimer _dt(_drv_prof, timer_, mipdata_->drv_plunge_time_);
    if (!mipdata_->parallelLockActive())
      profiling_->start(kMipClockBacktrackPlunge);
    const bool backtrack_plunge =
        mipdata_->workers[i].search_ptr_->backtrackPlunge(
            mipdata_->parallelLockActive() ? mipdata_->workers[i].nodequeue
                                           : mipdata_->nodequeue);
    if (!mipdata_->parallelLockActive())
      profiling_->stop(kMipClockBacktrackPlunge);

    if (!backtrack_plunge) return true;

    assert(mipdata_->workers[i].search_ptr_->hasNode());

    if (mipdata_->workers[i].getConflictPool().getNumConflicts() >
        options_mip_->mip_pool_soft_limit) {
      mipdata_->workers[i].getConflictPool().performAging();
    }
    return false;
  };

  auto runHeuristics = [&](HighsInt i) -> bool {
    HighsMipWorker& worker = mipdata_->workers[i];
    if (!mipdata_->parallelLockActive())
      profiling_->start(kMipClockDiveEvaluateNode);
    const HighsSearch::NodeResult evaluate_node_result =
        worker.search_ptr_->evaluateNode();
    if (!mipdata_->parallelLockActive())
      profiling_->stop(kMipClockDiveEvaluateNode);

    if (evaluate_node_result == HighsSearch::NodeResult::kSubOptimal) {
      return true;
    }

    if (worker.search_ptr_->currentNodePruned()) {
      ++worker.search_ptr_->getLocalLeaves();
      return false;
    }

    if (!mipdata_->parallelLockActive())
      profiling_->start(kMipClockDivePrimalHeuristics);
    if (mipdata_->incumbent.empty()) {
      if (!mipdata_->parallelLockActive())
        profiling_->start(kMipClockDiveRandomizedRounding);
      mipdata_->heuristics.randomizedRounding(
          worker,
          worker.getLpRelaxation().getLpSolver().getSolution().col_value);
      if (!mipdata_->parallelLockActive())
        profiling_->stop(kMipClockDiveRandomizedRounding);
    }
    if (mipdata_->incumbent.empty()) {
      if (options_mip_->mip_heuristic_run_rens) {
        if (!mipdata_->parallelLockActive())
          profiling_->start(kMipClockDiveRens);
        mipdata_->heuristics.RENS(
            worker,
            worker.getLpRelaxation().getLpSolver().getSolution().col_value);
        if (!mipdata_->parallelLockActive())
          profiling_->stop(kMipClockDiveRens);
      }
    } else {
      if (options_mip_->mip_heuristic_run_rins) {
        if (!mipdata_->parallelLockActive())
          profiling_->start(kMipClockDiveRins);
        mipdata_->heuristics.RINS(
            worker,
            worker.getLpRelaxation().getLpSolver().getSolution().col_value);
        if (!mipdata_->parallelLockActive())
          profiling_->stop(kMipClockDiveRins);
      }
    }

    if (!mipdata_->parallelLockActive())
      profiling_->stop(kMipClockDivePrimalHeuristics);

    return worker.getGlobalDomain().infeasible();
  };

  // The dive itself lives in the named private method diveWorker (the old
  // `dive` lambda).

  auto processNodes = [&](const std::vector<HighsInt>& indices,
                          std::vector<RestartVote>& restarts,
                          const bool skip_separation, const HighsInt nodeLim,
                          const HighsInt plungeLimit, double avgiter) {
    auto processNode = [&](HighsInt i) {
      // Accumulate this worker's busy time on scope exit (covers early returns).
      struct BusyTimer {
        std::vector<double>& acc;
        HighsInt idx;
        std::chrono::steady_clock::time_point t0;
        BusyTimer(std::vector<double>& a, HighsInt i)
            : acc(a), idx(i), t0(std::chrono::steady_clock::now()) {}
        ~BusyTimer() {
          acc[idx] += std::chrono::duration<double>(
                          std::chrono::steady_clock::now() - t0)
                          .count();
        }
      } busy_timer(mipdata_->worker_busy_time_, i);
      HighsMipWorker& worker = mipdata_->workers[i];
      int64_t nodes_explored = 0;
      if (!skip_separation) {
        evaluateNode(i);
        if (pruneNode(i)) return;
        if (!mipdata_->parallelLockActive()) {
          if (mipdata_->checkLimits()) return;
          mipdata_->printDisplayLine();
        } else {
          if (worker.search_ptr_->checkLocalLimits()) return;
        }
        if (separateAndStoreBasis(i)) return;
      }
      worker.getConflictPool().performAging();
      HighsInt iterlimit = 10 * std::max(avgiter, mipdata_->avgrootlpiters);
      iterlimit = std::max({HighsInt{10000}, iterlimit,
                            HighsInt((3 * mipdata_->firstrootlpiters) / 2)});
      worker.getLpRelaxation().setIterationLimit(iterlimit);
      bool considerHeuristics = true;
      while (true) {
        if (considerHeuristics && (skip_separation || nodeLim == kHighsIInf) &&
            worker.getAllowHeuristics() && mipdata_->moreHeuristicsAllowed()) {
          if (runHeuristics(i)) break;
        }
        considerHeuristics = false;
        if (worker.getGlobalDomain().infeasible()) break;
        if (diveWorker(i, nodeLim)) break;
        if (worker.search_ptr_->checkLimits(
                worker.search_ptr_->getLocalNodes())) {
          break;
        }

        if (worker.search_ptr_->getLocalNodes() + nodes_explored >= plungeLimit)
          break;
        if (!mipdata_->parallelLockActive()) {
          nodes_explored += worker.search_ptr_->getLocalNodes();
        }
        if (backtrackPlunge(i)) break;
        if (!mipdata_->parallelLockActive()) {
          worker.search_ptr_->flushStatistics(*this);
          mipdata_->printDisplayLine();
        }
      }
      if (nodeLim == kHighsIInf) {
        restarts[i] = checkRestart(worker, 1);
      }
    };
    runTask(processNode, tg, true, false, indices);
  };

  auto syncSepaStats = [&](HighsMipWorker& worker) {
    mipdata_->cliquetable.getNumNeighbourhoodQueries() +=
        worker.getNumNeighbourhoodQueries();
    mipdata_->sepa_lp_iterations += worker.getSepaLpIterations();
    mipdata_->total_lp_iterations += worker.getSepaLpIterations();
    worker.resetSepaStats();
  };

  // Main solve loop
  std::vector<HighsInt> search_indices(1, 0);
  search_indices.reserve(max_num_workers);
  std::vector<RestartVote> workerRestartVotes(getMaxNumWorkers(),
                                              RestartVote::kNoCheck);
  bool root_node = true;  // Don't separate the root node again
  // Deferred parallelization: stay serial (one worker, full plunges) until
  // either threshold arms the ramp. Tunable/disable via
  // HBS_PARALLEL_START_SECS, HBS_PARALLEL_START_NODES (0,0 = ramp immediately).
  // (rationale: docs/parallel_tree_search.md)
  static const double par_start_secs = [] {
    const char* p = std::getenv("HBS_PARALLEL_START_SECS");
    return p ? std::atof(p) : 2.0;
  }();
  static const int64_t par_start_nodes = [] {
    const char* p = std::getenv("HBS_PARALLEL_START_NODES");
    return p ? std::atoll(p) : (int64_t)5000;
  }();
  // Deferral is a PAIR-model tuning (short bilevel instances lose on worker
  // setup); plain MIPs keep the upstream behaviour of ramping immediately.
  // The asynchronous loop ramps at once: its workers cost one LP copy each
  // and nothing else, and the deferred start was measured (2026-09-22) to
  // cost 10-20% of node rate on 4-8 s trees under the barrier loop.
  const bool defer_parallel = !async_tree &&
                              (!model_->bilevel_.pairs.empty() ||
                               !model_->bilevel_.row_pairs.empty());
  bool parallel_armed = false;
  // Frontier gate for the asynchronous loop: ramp only once the serial
  // search has opened at least async_min_open nodes (default 8 per thread,
  // HBS_TREE_ASYNC_MIN_OPEN).  Until then the loop below IS the -j 1 search
  // (one worker, full plunges).  Measured 2026-09-22 without the gate: trees
  // the serial search closes in 100-400 nodes by finding one incumbent early
  // (xuLarge1000-1, air04-0.1) grew 1.6-2.7x under four workers diving in
  // four subtrees before that incumbent appeared -- xu1000 4.6 s -> 6.1 s.
  // Threshold sweep at -j 4: 16 still armed xu1000 (node 61, tree 136-154
  // instead of 100); 32 keeps it serial and leaves air04 neutral-to-better;
  // 64 arms air04 later and cost it on one seed (1233 nodes, 17.9 s).  Wide
  // trees are untouched by any of these: kp500 (peak 81 open) arms at node
  // 223 of 9800 and enigma at node 307 of 35k at either 16 or 64.
  const HighsInt async_min_open = std::max(
      HighsInt{2},
      (HighsInt)highs::bilevel::util::hbs_env_int(
          "HBS_TREE_ASYNC_MIN_OPEN",
          8 * (int)std::min(max_num_workers,
                            (HighsInt)highs::parallel::num_threads())));
  int64_t async_armed_at_node = -1;
  auto parallelArmed = [&]() -> bool {
    if (parallel_armed) return true;
    if (max_num_workers <= 1 || submip) return false;
    if (async_tree) {
      if (mipdata_->nodequeue.numActiveNodes() >= async_min_open) {
        parallel_armed = true;
        async_armed_at_node = mipdata_->num_nodes;
      }
      return parallel_armed;
    }
    if (!defer_parallel) {
      parallel_armed = true;
      return true;
    }
    // Under deterministic effort accounting the "seconds" threshold is
    // denominated in synthetic simplex ticks (wall clock would make worker
    // spawn timing -- and hence the tree -- machine/load-dependent).
    const bool time_armed =
        highs::bilevel::core::det_effort()
            ? mipdata_->getLp().getLpSolver().cumulativeSyntheticTick() >=
                  par_start_secs * highs::bilevel::core::det_ticks_per_sec()
            : timer_.read() >= par_start_secs;
    if (mipdata_->num_nodes >= par_start_nodes || time_armed)
      parallel_armed = true;
    return parallel_armed;
  };
  // Serial until armed (nodeLim = inf); the parallel ramp (nodeLim 1->inf) begins
  // the first time we arm.
  HighsInt nodeLim = kHighsIInf;
  while (!mipdata_->nodequeue.empty()) {
    // Possibly query existence of an external solution
    if (!submip)
      mipdata_->queryExternalSolution(
          solution_objective_, kExternalMipSolutionQueryOriginBeforeDive);

    // Update global pseudo-cost with worker information
    syncGlobalPseudoCost();

    // Get new candidate worker search indices
    getSearchIndicesWithNoNodes(search_indices, workerRestartVotes);

    // Only update worker's pseudo-costs that have been assigned a node
    resetWorkerPseudoCosts(search_indices);

    // Assign nodes to workers
    bool limit_reached = false;
    if (root_node) {
      master_worker.search_ptr_->installNode(
          mipdata_->nodequeue.popBestBoundNode());
    } else {
      installNodes(search_indices, limit_reached);
    }
    if (limit_reached) break;

    // Worker ramp-up policy (nodeLim arming/doubling); see updateWorkerRampUp.
    updateWorkerRampUp(nodeLim, num_workers, max_num_workers, parallelArmed);

    // Process nodes (separation / heuristics / dives). Plunge length = barrier
    // interval: short plunges (15) only when the cut-usefulness detector
    // confirms cuts help (cutuse_phase_ == 1) and we are in parallel; serial
    // keeps 100.
    // HBS_PLUNGE forces a value; 0/off means "no override" (adaptive), the
    // same as unset -- it used to mean a forced plunge length of 1, i.e. an
    // aggressive best-first search, exactly what "off" does not say
    // (review backlog 3.13). (rationale: docs/parallel_tree_search.md)
    static const HighsInt env_plunge_val = (HighsInt)std::max(
        0, highs::bilevel::util::hbs_env_int("HBS_PLUNGE", 0));
    static const bool env_plunge_set = env_plunge_val > 0;
    static const HighsInt env_plunge = env_plunge_val;
    HighsInt plunge_limit;
    if (env_plunge_set)
      plunge_limit = env_plunge;
    else if (max_num_workers > 1 &&
             mipdata_->cutuse_phase_.load(std::memory_order_relaxed) == 1)
      plunge_limit = 15;
    else
      plunge_limit = 100;
    processNodes(search_indices, workerRestartVotes, root_node, nodeLim,
                 plunge_limit, mipdata_->getLp().getAvgSolveIters());

    root_node = false;

    // Sync statistics, check infeasibility, and flush nodes from worker queues.
    bool infeasible = false;
    for (HighsInt i : search_indices) {
      HighsMipWorker& worker = mipdata_->workers[i];
      if (worker.getGlobalDomain().infeasible()) {
        infeasible = true;
      }
      profiling_->start(kMipClockOpenNodesToQueue0);
      worker.search_ptr_->openNodesToQueue(mipdata_->nodequeue);
      while (worker.nodequeue.numNodes() > 0) {
        HighsNodeQueue::OpenNode node =
            std::move(worker.nodequeue.popBestNode());
        mipdata_->nodequeue.emplaceNode(
            std::move(node.domchgstack), std::move(node.branchings),
            node.lower_bound, node.estimate, node.depth);
      }
      profiling_->stop(kMipClockOpenNodesToQueue0);
      worker.search_ptr_->flushStatistics(*this);
      syncSepaStats(worker);
      mipdata_->heuristics.flushStatistics(*this, worker);
    }

    if (infeasible) {
      mipdata_->nodequeue.clear();
      for (HighsMipWorker& w : mipdata_->workers) w.nodequeue.clear();
      mipdata_->pruned_treeweight = 1.0;
      mipdata_->updateLowerBound(std::min(kHighsInf, mipdata_->upper_bound));
      break;
    }

    mipdata_->updateLowerBound(std::min(
        mipdata_->upper_bound, mipdata_->nodequeue.getBestLowerBound()));

    syncSolutions();

    // Re-arm the background side-probe with the latest incumbent (tighter
    // cutoff -> more refutations). Monotone; no-op if the probe is inactive.
    if (!submip) mipdata_->backgroundProbeSetCutoff(mipdata_->upper_limit);

    limit_reached = mipdata_->checkLimits();
    if (limit_reached) {
      mipdata_->printDisplayLine();
      break;
    }

    assert(!nodesInstalled());

    // Sync global information
    profiling_->start(kMipClockDomainPropgate);
    syncPools(search_indices);
    syncGlobalDomain(search_indices);
    mipdata_->getDomain().propagate();
    profiling_->stop(kMipClockDomainPropgate);

    profiling_->start(kMipClockPruneInfeasibleNodes);
    mipdata_->pruned_treeweight += mipdata_->nodequeue.pruneInfeasibleNodes(
        mipdata_->getDomain(), mipdata_->feastol);
    profiling_->stop(kMipClockPruneInfeasibleNodes);

    // Side-probe fixings and by-products land here, at the barrier (see
    // applyBackgroundProbeResults above the definition of run()).
    if (!submip) applyBackgroundProbeResults(*mipdata_, *options_mip_);

    if (mipdata_->getDomain().infeasible()) {
      mipdata_->nodequeue.clear();
      for (HighsMipWorker& w : mipdata_->workers) w.nodequeue.clear();
      mipdata_->pruned_treeweight = 1.0;
      mipdata_->updateLowerBound(std::min(kHighsInf, mipdata_->upper_bound));
      mipdata_->printDisplayLine();
      break;
    }

    mipdata_->updateLowerBound(std::min(
        mipdata_->upper_bound, mipdata_->nodequeue.getBestLowerBound()));
    mipdata_->printDisplayLine();

    if (mipdata_->nodequeue.empty()) break;

    // Reset global domain and sync worker's global domains.
    bool spawn_more_workers = parallelArmed() && num_workers < max_num_workers &&
                              mipdata_->nodequeue.numNodes() > num_workers;
    resetGlobalDomain(spawn_more_workers,
                      mipdata_->hasMultipleWorkers());

    if (nodeLim == kHighsIInf && checkWorkerRestartVotes(workerRestartVotes)) {
      // Side-probe's root snapshot is stale after a restart; stop+join it here,
      // the post-restart root eval re-spawns it fresh.
      mipdata_->stopBackgroundProbe();
      goto restart;
    }

    if (spawn_more_workers) {
      HighsInt new_max_num_workers =
          std::min(static_cast<HighsInt>(mipdata_->nodequeue.numNodes()),
                   max_num_workers);
      if (async_tree) {
        // One worker per scheduler thread (the main thread is worker 0);
        // they steal, so the queue size does not bound the count.
        new_max_num_workers = std::min(
            max_num_workers,
            static_cast<HighsInt>(highs::parallel::num_threads()));
      }
      mipdata_->getPseudoCost().removeChanged();
      if (num_workers == 1) {
        constructAdditionalWorkerData(master_worker);
      }
      createNewWorkers(new_max_num_workers - num_workers);
      num_workers = new_max_num_workers;
      if (async_tree && num_workers > 1) {
        async_started = true;
        break;  // hand the tree to the asynchronous loop below
      }
    }
  }

  // =========================================================================
  // Asynchronous tree search (pair models, --parallel-tree; HBS_TREE_ASYNC=0
  // keeps the barrier loop above).  Rationale and measurements:
  // docs/parallel_tree_search.md.
  //
  // Why not the barrier loop: on 4 cores it reaches 1.2-1.65x of the serial
  // node rate against a hardware ceiling of 3.4-4.0x, and the busiest worker
  // is inside node processing for only 40-46% of the wall -- the rest is the
  // main thread's per-plunge serial barrier (spill every open node, sync
  // pools/domains, prune the frontier, reset every worker's domain, refill).
  // Tree growth is 1.0 on this class, so the loss is all node rate.
  //
  // Design:
  //  * Every worker owns its subtree.  Its LIVE queue (worker.nodequeue) is
  //    written by HighsSearch during a plunge and touched by nobody else; at
  //    every plunge end it drains into the worker's PUBLIC queue.  A worker
  //    refills from its own public queue (best-estimate, with the usual
  //    best-bound cadence); an idle worker steals the best-bound node from
  //    the public queue holding the most open nodes.  All public-queue
  //    traffic and the idle bookkeeping go through ONE mutex -- a few
  //    operations per 100-node plunge, so it never contends -- which also
  //    makes termination exact: all workers idle and all public queues empty.
  //  * Hot path: the incumbent OBJECTIVE only.  A worker that accepts a
  //    solution publishes the tightened limits lock-free
  //    (async_upper_limit_) and every worker prunes against them at its next
  //    node.  Nothing else is shared between pauses.
  //  * Everything else moves at a PAUSE: the solutions themselves (the serial
  //    addIncumbent, which also drives root reduced-cost tightenings and the
  //    probe cutoff), side-probe fixings and dual proofs, cut / pseudocost /
  //    global-domain sync, bounding of every queue against the new cutoff,
  //    display, limits, the node-heuristic hook.  Pauses are event-driven (a
  //    buffered solution, probe output) plus a heartbeat; workers park at
  //    their next plunge end, so a pause costs one plunge of straggling and
  //    happens a handful of times per solve instead of every plunge.
  //  * Soundness invariant: every fact in a worker's global-domain copy is
  //    globally cutoff-valid (the copies only ever receive the master's
  //    changes at a pause plus propagation over globally valid cuts).  Copies
  //    may then differ between pauses only by such facts, so a node moved
  //    between workers decodes to a subproblem that differs from the
  //    original by a region holding no improving solution -- wasted work at
  //    worst, never a lost optimum.  Each pause re-equalises the copies.
  //  * No tree restarts in this mode (pure-pair models never restart anyway;
  //    the estimator would need aggregated per-worker statistics).
  //  * Not deterministic: who steals what depends on timing.  Measure with
  //    several seeds, or with mip_search_simulate_concurrency under the
  //    barrier loop for the tree-growth half.
  // =========================================================================
  if (async_started) {
    const HighsInt k = num_workers;
    auto& W = mipdata_->workers;
    struct AsyncState {
      std::mutex gmx;                          // public queues + idle count
      std::vector<std::unique_ptr<HighsNodeQueue>> pub;
      std::vector<int64_t> pubcount;           // active nodes per public queue
      std::vector<int64_t> sinceLb;            // best-bound cadence per worker
      std::mutex stats_mx;                     // flushStatistics into mipdata
      std::mutex park_mx;
      std::condition_variable park_cv;
      std::atomic<int> pause_req{0};
      std::atomic<bool> pausing{false};
      std::atomic<int> parked{0};
      std::atomic<uint64_t> epoch{0};
      int idle = 0;                            // under gmx
      std::atomic<int> running{0};             // workers 1..k-1 inside the loop
      std::atomic<bool> stop{false};
      std::atomic<bool> infeasible{false};
      std::atomic<int64_t> steals{0};
      std::atomic<int64_t> pauses{0};
    } st;
    st.pub.reserve(k);
    for (HighsInt i = 0; i < k; ++i) {
      st.pub.emplace_back(new HighsNodeQueue());
      st.pub.back()->setNumCol(numCol());
      st.pub.back()->setOptimalityLimit(mipdata_->optimality_limit);
    }
    st.pubcount.assign(k, 0);
    st.sinceLb.assign(k, 0);
    // The busy-time profile covers exactly the workers that exist here.
    mipdata_->worker_busy_time_.resize(k);
    // The open nodes so far are in the global queue; they become worker 0's
    // subtree and the others steal from it.  Suboptimal nodes (inside the
    // gap tolerance) stay where they are: nobody processes them anyway.
    while (!mipdata_->nodequeue.empty()) {
      HighsNodeQueue::OpenNode n(mipdata_->nodequeue.popBestNode());
      st.pub[0]->emplaceNode(std::move(n.domchgstack), std::move(n.branchings),
                             n.lower_bound, n.estimate, n.depth);
    }
    st.pubcount[0] = st.pub[0]->numActiveNodes();

    const HighsInt async_bb_interval =
        options_mip_->mip_best_bound_node_interval > 0
            ? options_mip_->mip_best_bound_node_interval
            : 10;
    const HighsInt async_plunge = std::max(
        HighsInt{1}, (HighsInt)highs::bilevel::util::hbs_env_int("HBS_PLUNGE", 100));
    const double heartbeat_secs =
        std::max(0.5, highs::bilevel::util::hbs_env_double(
                          "HBS_TREE_ASYNC_HEARTBEAT", 5.0));
    double last_pause_time = timer_.read();

    auto setHeuristicWorkers = [&]() {
      const HighsInt num_heur = mipdata_->upper_bound < kHighsInf
                                    ? std::max(HighsInt{1}, (k + 3) / 4)
                                    : std::max(HighsInt{1}, (k + 1) / 2);
      for (HighsInt i = 0; i < k; ++i) W[i].setAllowHeuristics(i < num_heur);
    };
    setHeuristicWorkers();

    // --- queue traffic (all under gmx) -----------------------------------
    auto drainLiveToPublic = [&](HighsInt i) {
      HighsNodeQueue& live = W[i].nodequeue;
      if (live.numNodes() == 0) return;
      std::lock_guard<std::mutex> lk(st.gmx);
      while (live.numNodes() > 0) {
        HighsNodeQueue::OpenNode n(live.popBestNode());
        st.pub[i]->emplaceNode(std::move(n.domchgstack),
                               std::move(n.branchings), n.lower_bound,
                               n.estimate, n.depth);
      }
      st.pubcount[i] = st.pub[i]->numActiveNodes();
    };
    // Refill from my own public queue, else steal the best-bound node from
    // the public queue with the most open nodes.  Returns false with the
    // caller marked idle (under the same lock, so the termination test
    // below cannot see a worker that is about to pop).
    auto takeNode = [&](HighsInt i, HighsNodeQueue::OpenNode& out,
                        bool& counted_idle) -> bool {
      std::lock_guard<std::mutex> lk(st.gmx);
      if (counted_idle) {
        --st.idle;
        counted_idle = false;
      }
      // Best-bound cadence: every async_bb_interval refills, take the node
      // with the smallest lower bound over ALL public queues, not just my
      // own.  Under the barrier loop worker 0 always took the global
      // best-bound node; per-queue cadences let the global minimum sit
      // unprocessed in one worker's queue and the reported dual bound
      // stalls (measured on OR30x250: 3.6x the nodes, a smaller bound move).
      if (++st.sinceLb[i] >= async_bb_interval) {
        st.sinceLb[i] = 0;
        HighsInt jmin = -1;
        double lbmin = kHighsInf;
        for (HighsInt j = 0; j < k; ++j) {
          if (st.pubcount[j] == 0) continue;
          const double lbj = st.pub[j]->getBestLowerBound();
          if (lbj < lbmin) {
            lbmin = lbj;
            jmin = j;
          }
        }
        if (jmin >= 0) {
          out = std::move(st.pub[jmin]->popBestBoundNode());
          st.pubcount[jmin] = st.pub[jmin]->numActiveNodes();
          if (jmin != i) st.steals.fetch_add(1, std::memory_order_relaxed);
          return true;
        }
      }
      HighsNodeQueue& mine = *st.pub[i];
      if (!mine.empty()) {
        out = std::move(mine.popBestNode());
        st.pubcount[i] = mine.numActiveNodes();
        return true;
      }
      HighsInt donor = -1;
      int64_t best = 0;
      for (HighsInt j = 0; j < k; ++j)
        if (j != i && st.pubcount[j] > best) {
          best = st.pubcount[j];
          donor = j;
        }
      if (donor >= 0) {
        out = std::move(st.pub[donor]->popBestBoundNode());
        st.pubcount[donor] = st.pub[donor]->numActiveNodes();
        st.steals.fetch_add(1, std::memory_order_relaxed);
        return true;
      }
      ++st.idle;
      counted_idle = true;
      if (st.idle == k) {
        // Every worker is idle and no public queue holds an active node, so
        // nothing can appear any more: the tree is exhausted.
        bool all_empty = true;
        for (HighsInt j = 0; j < k; ++j) all_empty = all_empty && st.pubcount[j] == 0;
        if (all_empty) st.stop.store(true);
      }
      return false;
    };

    // --- one plunge on the installed node (processNode without the barrier
    //     bookkeeping); ends with the search holding no node -------------
    auto plunge = [&](HighsInt i) {
      struct BusyTimer {
        std::vector<double>& acc;
        HighsInt idx;
        std::chrono::steady_clock::time_point t0;
        BusyTimer(std::vector<double>& a, HighsInt i)
            : acc(a), idx(i), t0(std::chrono::steady_clock::now()) {}
        ~BusyTimer() {
          acc[idx] += std::chrono::duration<double>(
                          std::chrono::steady_clock::now() - t0)
                          .count();
        }
      } busy_timer(mipdata_->worker_busy_time_, i);
      HighsMipWorker& worker = W[i];
      evaluateNode(i);
      if (!pruneNode(i) && !worker.search_ptr_->checkLocalLimits() &&
          !separateAndStoreBasis(i)) {
        worker.getConflictPool().performAging();
        HighsInt iterlimit =
            10 * std::max(worker.getLpRelaxation().getAvgSolveIters(),
                          mipdata_->avgrootlpiters);
        iterlimit = std::max({HighsInt{10000}, iterlimit,
                              HighsInt((3 * mipdata_->firstrootlpiters) / 2)});
        worker.getLpRelaxation().setIterationLimit(iterlimit);
        bool considerHeuristics = true;
        while (true) {
          if (considerHeuristics && worker.getAllowHeuristics() &&
              mipdata_->moreHeuristicsAllowed()) {
            if (runHeuristics(i)) break;
          }
          considerHeuristics = false;
          if (worker.getGlobalDomain().infeasible()) break;
          if (diveWorker(i, kHighsIInf)) break;
          if (worker.search_ptr_->checkLimits(
                  worker.search_ptr_->getLocalNodes()))
            break;
          if (worker.search_ptr_->getLocalNodes() >= async_plunge) break;
          if (backtrackPlunge(i)) break;
        }
      }
      if (worker.search_ptr_->hasNode())
        worker.search_ptr_->openNodesToQueue(worker.nodequeue);
      drainLiveToPublic(i);
      {
        std::lock_guard<std::mutex> lk(st.stats_mx);
        worker.search_ptr_->flushStatistics(*this);
        syncSepaStats(worker);
        mipdata_->heuristics.flushStatistics(*this, worker);
      }
      if (!worker.solutions_.empty()) st.pause_req.fetch_add(1);
      if (worker.getGlobalDomain().infeasible()) {
        // The worker's global domain is a superset of nothing improving:
        // the whole tree is done.
        st.infeasible.store(true);
        st.stop.store(true);
      }
    };

    // --- parking (workers 1..k-1) and the pause (worker 0) ---------------
    // pausing is read and cleared under park_mx: a worker that saw a stale
    // `pausing` must not park against an epoch the coordinator has already
    // advanced (it would wait for the NEXT pause while the coordinator waits
    // for parked == 0 -- a deadlock).
    auto park = [&](HighsInt i) {
      (void)i;
      std::unique_lock<std::mutex> lk(st.park_mx);
      if (!st.pausing.load() || st.stop.load()) return;
      const uint64_t e = st.epoch.load();
      st.parked.fetch_add(1);
      st.park_cv.wait(lk, [&] { return st.epoch.load() != e || st.stop.load(); });
      st.parked.fetch_sub(1);
    };
    auto pauseAndSync = [&]() {
      st.pauses.fetch_add(1, std::memory_order_relaxed);
      st.pausing.store(true);
      // Wait until every OTHER worker is either parked or has left the loop
      // (a stop request makes them leave instead of parking); only then is
      // it safe to drop the parallel lock and touch the shared structures.
      while (st.parked.load() < st.running.load())
        std::this_thread::sleep_for(std::chrono::microseconds(50));
      setParallelLock(false);
      // Solutions first: addIncumbent broadcasts the bounds to every worker,
      // runs the root reduced-cost tightenings into the master domain and
      // re-arms the side probe's cutoff.
      syncSolutions();
      if (!submip) applyBackgroundProbeResults(*mipdata_, *options_mip_);
      if (!submip) mipdata_->backgroundProbeSetCutoff(mipdata_->upper_limit);
      std::vector<HighsInt> all(k);
      std::iota(all.begin(), all.end(), 0);
      syncPools(all);
      syncGlobalDomain(all);
      if (!mipdata_->getDomain().infeasible()) mipdata_->getDomain().propagate();
      bool infeasible = mipdata_->getDomain().infeasible() || st.infeasible.load();
      if (!infeasible) {
        {
          std::lock_guard<std::mutex> lk(st.gmx);
          for (HighsInt i = 0; i < k; ++i) {
            st.pub[i]->setOptimalityLimit(mipdata_->optimality_limit);
            mipdata_->pruned_treeweight +=
                st.pub[i]->performBounding(mipdata_->upper_limit);
            st.pubcount[i] = st.pub[i]->numActiveNodes();
          }
        }
        syncGlobalPseudoCost();
        for (HighsInt i = 0; i < k; ++i)
          mipdata_->getPseudoCost().syncPseudoCost(W[i].getPseudocost());
        // Every worker copy of the global domain back to the master's
        // (serial; workers hold no node here).
        resetGlobalDomain(/*force=*/true, /*resetWorkers=*/true);
        // The bilevel node-heuristic hook (node PADM & co.) runs on the main
        // thread with the lock off, so only here.
        if (!submip)
          mipdata_->queryExternalSolution(
              solution_objective_, kExternalMipSolutionQueryOriginBeforeDive);
        infeasible = mipdata_->getDomain().infeasible();
      }
      mipdata_->async_upper_limit_.store(mipdata_->upper_limit);
      mipdata_->async_optimality_limit_.store(mipdata_->optimality_limit);
      double lb = mipdata_->nodequeue.getBestLowerBound();
      int64_t open = 0;
      {
        std::lock_guard<std::mutex> lk(st.gmx);
        for (HighsInt i = 0; i < k; ++i) {
          lb = std::min(lb, st.pub[i]->getBestLowerBound());
          open += st.pubcount[i];
        }
        if (infeasible) {
          for (HighsInt i = 0; i < k; ++i) st.pub[i]->clear();
          std::fill(st.pubcount.begin(), st.pubcount.end(), 0);
          open = 0;
          mipdata_->nodequeue.clear();
          mipdata_->pruned_treeweight = 1.0;
          lb = mipdata_->upper_bound;
          st.stop.store(true);
        }
      }
      mipdata_->updateLowerBound(std::min(mipdata_->upper_bound, lb));
      mipdata_->display_open_nodes_override_ = open;
      mipdata_->printDisplayLine();
      if (mipdata_->checkLimits()) st.stop.store(true);
      setHeuristicWorkers();
      setParallelLock(true);
      st.pause_req.store(0);
      last_pause_time = timer_.read();
      {
        std::lock_guard<std::mutex> lk(st.park_mx);
        st.pausing.store(false);
        st.epoch.fetch_add(1);
      }
      st.park_cv.notify_all();
      while (st.parked.load() > 0)
        std::this_thread::sleep_for(std::chrono::microseconds(20));
    };

    // --- the worker loop ---------------------------------------------------
    auto workerLoop = [&](HighsInt i) {
      HighsNodeQueue::OpenNode node;
      bool counted_idle = false;
      if (i > 0) st.running.fetch_add(1);
      while (!st.stop.load()) {
        if (i == 0) {
          if (st.pause_req.load() > 0 ||
              timer_.read() - last_pause_time >= heartbeat_secs ||
              (!submip && mipdata_->backgroundProbePending())) {
            pauseAndSync();
            if (st.stop.load()) break;
          }
        } else if (st.pausing.load()) {
          park(i);
          continue;
        }
        if (takeNode(i, node, counted_idle)) {
          W[i].search_ptr_->installNode(std::move(node));
          plunge(i);
          if (W[i].search_ptr_->checkLocalLimits()) st.stop.store(true);
          continue;
        }
        if (st.stop.load()) break;
        std::this_thread::sleep_for(std::chrono::microseconds(200));
      }
      if (counted_idle) {
        std::lock_guard<std::mutex> lk(st.gmx);
        --st.idle;
      }
      if (i > 0) st.running.fetch_sub(1);
    };

    setParallelLock(true);
    for (HighsInt i = 1; i < k; ++i) tg.spawn([&workerLoop, i] { workerLoop(i); });
    workerLoop(0);
    st.stop.store(true);
    {
      std::lock_guard<std::mutex> lk(st.park_mx);
      st.epoch.fetch_add(1);
    }
    st.park_cv.notify_all();
    tg.taskWait();
    setParallelLock(false);

    // Final bookkeeping: buffered solutions, leftover nodes back into the
    // global queue (a time limit leaves some), bound and display.
    syncSolutions();
    if (!submip) applyBackgroundProbeResults(*mipdata_, *options_mip_);
    // Active nodes only: the suboptimal ones (inside the gap tolerance) are
    // unlinked from both pop trees -- popping them would spin on node -1 --
    // and nothing would process them anyway.
    for (HighsInt i = 0; i < k; ++i) {
      while (!st.pub[i]->empty()) {
        HighsNodeQueue::OpenNode n(st.pub[i]->popBestNode());
        mipdata_->nodequeue.emplaceNode(std::move(n.domchgstack),
                                        std::move(n.branchings), n.lower_bound,
                                        n.estimate, n.depth);
      }
    }
    mipdata_->display_open_nodes_override_ = -1;
    if (st.infeasible.load() || mipdata_->getDomain().infeasible()) {
      mipdata_->nodequeue.clear();
      mipdata_->pruned_treeweight = 1.0;
    }
    mipdata_->updateLowerBound(std::min(
        mipdata_->upper_bound, mipdata_->nodequeue.getBestLowerBound()));
    mipdata_->checkLimits();
    mipdata_->printDisplayLine();
    if (!submip && highs::bilevel::util::hbs_env_on("HBS_VERBOSE", false))
      std::cout << "[async-tree] workers=" << k << " steals=" << st.steals.load()
                << " pauses=" << st.pauses.load()
                << " armed-at-node=" << async_armed_at_node
                << " (min-open " << async_min_open << ")\n";
  }

  syncSolutions();
  profiling_->stop(kMipClockSearch);

  cleanupSolve();
}

// Diagnostic and instrumentation reporting at the end of a solve: the
// cumulative side-probe impact, the per-worker busy/idle profile, the final
// per-separator cut totals flush, the HBS_NODE_PROFILE breakdown and the
// HBS_LAMBDA_CLEANUP_STATS line.  Everything here is either env-gated or
// output_flag-gated; none of it affects the solution or the model status.
void HighsMipSolver::reportSolveDiagnostics() {
// Cumulative side-probe impact (whenever it landed any fixings on the tree).
if (!submip && mipdata_->bgprobe_fixings_total > 0)
  highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
               "[probe-bg] side-probe applied %lld global fixings total, "
               "removed %lld open tree nodes directly\n",
               (long long)mipdata_->bgprobe_fixings_total,
               (long long)mipdata_->bgprobe_nodes_killed);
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
    // to.  This block is not behind an HBS_* gate (the [node-profile] one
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
if (!submip && std::getenv("HBS_NODE_PROFILE") && mipdata_->node_eval_count_) {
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
    {
      const HighsNodeProfile& np = nodeProfile();
      std::cout << "[node-profile]   node-resolve lane: taken=" << np.node_resolve_taken
                << "  fallback=" << np.node_resolve_fallback << "\n";
      if (np.node_resolve_taken) {
        std::cout << "[node-profile]   node-resolve split/taken-call: callSolveLp="
                  << (1e3 * np.node_resolve_callsolve_time / np.node_resolve_taken)
                  << "ms  returnFromOptimizeModel="
                  << (1e3 * np.node_resolve_return_time / np.node_resolve_taken)
                  << "ms\n";
      }
    }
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
    const HighsNodeProfile& np = nodeProfile();
    if (np.hekk_solve_calls) {
      const double hk = np.hekk_solve_time;
      const int64_t hkc = np.hekk_solve_calls;
      const double ri = np.hekk_reinit_time;
      std::cout << "[node-profile]   HEkk::solve=" << (1e3 * hk / hkc)
                << "ms/ekk-call (" << hkc << " calls)  optimizeLp-minus-HEkk="
                << (1e3 * (sv - hk) / lpc)
                << "ms/call (wrapper+moveLp+copyout)\n";
      std::cout << "[node-profile]   HEkk split/ekk-call: reinit(setup)="
                << (1e3 * ri / hkc) << "ms  pivot+cleanup="
                << (1e3 * (hk - ri) / hkc) << "ms\n";
      const double rb = np.hekk_rebuild_time;
      std::cout << "[node-profile]   of pivot+cleanup: dualRebuild="
                << (1e3 * rb / hkc) << "ms  true-pivot-loop="
                << (1e3 * (hk - ri - rb) / hkc) << "ms/ekk-call\n";
      // Per-iteration dual-simplex phase breakdown (locates the hotspot).
      const int64_t itc = np.hekk_it_count ? np.hekk_it_count : 1;
      // solveLpSimplex wrapper split (where optimizeLp-minus-HEkk goes).
      const int64_t wc = np.hekk_wrap_calls ? np.hekk_wrap_calls : 1;
      std::cout << "[node-profile]   wrapper us/call (over " << wc
                << "): moveLp=" << (1e6 * np.hekk_wrap_movelp / wc)
                << " copyout[getSol+getBasis]=" << (1e6 * np.hekk_wrap_copyout / wc)
                << " moveBack=" << (1e6 * np.hekk_wrap_moveback / wc) << "\n";
      std::cout << "[node-profile]   per-iterate us (over " << itc
                << " iters): chuzr=" << (1e6 * np.hekk_it_chuzr / itc)
                << " chuzc[btran+price+ratio]=" << (1e6 * np.hekk_it_chuzc / itc)
                << " ftran=" << (1e6 * np.hekk_it_ftran / itc)
                << " dual=" << (1e6 * np.hekk_it_dual / itc)
                << " primal=" << (1e6 * np.hekk_it_primal / itc)
                << " pivots[factor-upd]=" << (1e6 * np.hekk_it_pivots / itc)
                << "\n";
    }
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
    const double sb = mipdata_->node_storebasis_time_;
    const double ag = mipdata_->node_aging_time_;
    const double es = mipdata_->node_estimate_time_;
    std::cout << "[node-profile]       post-LP split: storeBasis=" << sb
              << "s (" << (1e3 * sb / n) << "ms/node) performAging=" << ag
              << "s estimate+getBasis+getObj=" << es << "s (" << (1e3 * es / n)
              << "ms/node) complchk+fracint+other=" << (postbk - sb - ag - es)
              << "s\n";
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
// Gated like every other diagnostic in cleanupSolve(): now that the feature
// is default-ON this would otherwise write to stdout on every solve of a
// pair-carrying model, ignoring output_flag/log_options -- a behaviour
// change for library consumers and for anything parsing solver output.
if (!submip && lambdaCleanupEnabled() &&
    std::getenv("HBS_LAMBDA_CLEANUP_STATS")) {
  const auto& lc = mipdata_->lambda_cleanup_;
  // repair_attempts_ in the gate too: the user-solution repair can fire at
  // the root of a solve that never branches (atlanta-ip closes at 0 nodes),
  // where calls_ is 0 and the line would otherwise be suppressed.
  if (lc.calls_ || lc.refused_ || lc.repair_attempts_)
    std::cout << "[lambda-cleanup] calls=" << lc.calls_
              << " lp-iters=" << lc.lp_iters_ << " time=" << lc.time_
              << "s cold-retries=" << lc.retries_cold_
              << " fallbacks=" << lc.fallbacks_ << " (infeas="
              << lc.fallback_infeasible_
              << " iterlim=" << lc.fallback_iterlimit_ << ")"
              << " refused=" << lc.refused_
              << " infeas-prunes=" << lc.infeas_prunes_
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
  const double ctol = options_mip_->mip_feasibility_tolerance;
  HighsInt num_viol = 0;
  double max_viol = 0.0;
  // Cross-check: the min(|a|,|b|) test above requires BOTH sides of a
  // pair to be non-negligible before flagging a violation, which is
  // fairly robust to scale mismatch between the two sides. The product
  // |a*b| is the more traditional complementarity residual, but is more
  // sensitive to scale mismatch (a huge b can push the product over
  // ctol even when a alone would pass) -- track both so a mismatch
  // between the two counts is itself a visible signal.
  HighsInt num_viol_product = 0;
  double max_viol_product = 0.0;
  HighsInt max_viol_first = -1, max_viol_second = -1;
  double max_viol_a = 0.0, max_viol_b = 0.0;
  for (const auto& pair : orig_model_->bilevel_.pairs) {
    if (pair.first >= (HighsInt)solution_.size() ||
        pair.second >= (HighsInt)solution_.size())
      continue;
    // a = s-side RESIDUAL from the pair's reference bound (== value for
    // the historic lower-side-at-zero pairs); the product cross-check
    // below then tests residual * dual, the actual complementarity
    // product.
    const double a = pair.at_upper
                         ? pair.bound_val - solution_[pair.first]
                         : solution_[pair.first] - pair.bound_val;
    const double b = solution_[pair.second];
    const double viol = std::min(std::fabs(a), std::fabs(b));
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
    const double viol_product = std::fabs(a * b);
    if (viol_product > ctol) {
      ++num_viol_product;
      max_viol_product = std::max(max_viol_product, viol_product);
    }
  }
  if (!orig_model_->bilevel_.row_pairs.empty()) {
    std::vector<double> activity(orig_model_->num_row_, 0.0);
    orig_model_->a_matrix_.product(activity, solution_);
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
      const double viol = std::min(std::fabs(resid), std::fabs(dual));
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
      const double viol_product = std::fabs(resid * dual);
      if (viol_product > ctol) {
        ++num_viol_product;
        max_viol_product = std::max(max_viol_product, viol_product);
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
  if (num_viol_product > 0)
    highsLogUser(options_mip_->log_options, HighsLogType::kWarning,
                 "MIP solution violates %d complementarity pair(s) "
                 "product-wise (|a*b| > %g, max product %g)\n",
                 (int)num_viol_product, ctol, max_viol_product);
}
  return complementarity_unverified;
}

// Turn the search results into the reported bounds and the final model
// status: the (integrality-rounded) dual bound, the primal bound, the node
// and iteration counts, the maximization sense flip, and the status decision
// itself -- including the complementarity override that must beat any status
// set earlier in the solve.
void HighsMipSolver::finalizeModelStatus(bool feasible, bool havesolution,
                                         bool complementarity_failed) {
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
primal_dual_integral_ = mipdata_->primal_dual_integral.value;

// adjust objective sense in case of maximization problem
if (orig_model_->sense_ == ObjSense::kMaximize) {
  dual_bound_ = -dual_bound_;
  primal_bound_ = -primal_bound_;
}

if (modelstatus_ == HighsModelStatus::kNotset ||
    modelstatus_ == HighsModelStatus::kInfeasible) {
  if (feasible && havesolution)
    modelstatus_ = HighsModelStatus::kOptimal;
  else if (complementarity_failed)
    modelstatus_ = HighsModelStatus::kSolveError;
  else
    modelstatus_ = HighsModelStatus::kInfeasible;
} else if (complementarity_failed) {
  // A status set earlier in the solve must not survive when the solution we
  // are about to report violates complementarity -- and that holds for the
  // LIMIT statuses too, not just kOptimal.  A caller that legitimately
  // accepts a kTimeLimit incumbent would otherwise be handed a
  // bilevel-INFEASIBLE point with no indication anything was wrong, which is
  // the same defect as reporting it optimal, minus the word "optimal".
  modelstatus_ = HighsModelStatus::kSolveError;
}
}

void HighsMipSolver::cleanupSolve() {
  // Catch-all: stop and join the background side-probe on every exit path.
  mipdata_->stopBackgroundProbe();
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

  // Force a final logging line
  mipdata_->printDisplayLine(kSolutionSourceCleanup);
  // Stop the solve clock - which won't be running if presolve
  // determines the model status
  if (profiling_->running(kSolveTime)) profiling_->stop(kSolveTime);
  // Need to complete the calculation of P-D integral, checking for NO
  // gap change
  mipdata_->updatePrimalDualIntegral(
      mipdata_->lower_bound, mipdata_->lower_bound, mipdata_->upper_bound,
      mipdata_->upper_bound, false);
  profiling_->start(kPostsolveTime);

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

  finalizeModelStatus(feasible, havesolution, complementarity_failed);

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
  const int lw = bl ? highs::bilevel::util::kLogLabel : 18;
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
  // "Solving report" is NOT retitled: compare_runs.py locates the report with
  // rfind('Solving report'), so the string is an interface.  Styling only
  // adds escapes on a terminal, where no script reads.
  highsLogUser(options_mip_->log_options, HighsLogType::kInfo, "\n%s\n",
               bl ? highs::bilevel::util::log_bold("Solving report").c_str()
                  : "Solving report");
  if (this->orig_model_->model_name_.length())
    row("Model", this->orig_model_->model_name_);
  row("Status", utilModelStatusToString(modelstatus_));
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
    if (bl && !highs::bilevel::util::hbs_verbose()) {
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
      const double t_lp = std::max(0.0, mipdata_->root_lp_time_ - t_rc - t_pr);
      const double t_root = t_lp + t_sep + t_heur_root + t_rc + t_pr;
      const double t_bnb = std::max(0.0, solve_total - t_root - t_heur_node);
      const double t_pre = profiling_->read(kPresolveTime, kMipRecord) +
                           profiling_->read(kPresolveTime, kSubMipRecord);
      const double t_post = profiling_->read(kPostsolveTime, kMipRecord) +
                            profiling_->read(kPostsolveTime, kSubMipRecord);
      auto secs = [](double v) { return highs::bilevel::util::log_secs(v); };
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
    // evaluation, so subtract them for the pure root-LP figure (as the old
    // [root-timing] block did); B&B is the residual after all root work.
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
      const double t_lp = std::max(0.0, mipdata_->root_lp_time_ - t_rc - t_pr);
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
  row("LP iterations",
      std::to_string((long long unsigned)mipdata_->total_lp_iterations));
  // Deterministic work measure (see HEkk::cumulative_synthetic_tick_), printed
  // so the tick/second rate can be calibrated against wall clock.
  {
    char tk[64];
    std::snprintf(tk, sizeof(tk), "%.0f",
                  mipdata_->getLp().getLpSolver().cumulativeSyntheticTick());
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
        // stored bound is its row bound on the pair's side)
        const double a = row_value_p[row];
        const double resid = pair.at_upper ? pair.bound_val - a
                                           : a - pair.bound_val;
        const double viol = std::min(std::fabs(resid),
                                     std::fabs(col_value[pair.second]));
        complementarity_violation = std::max(complementarity_violation, viol);
      }
    }
  }

  // Column-based complementarity pairs: bound/row/integrality feasibility
  // does not imply complementarity (x_i*lam_i != 0 for a KKT pair).  The
  // repair LP in transformNewIntegerFeasibleSolution clears bilevel_.pairs /
  // bilevel_.row_pairs on its throwaway model copy, so a repaired point has
  // zero complementarity enforcement unless this function rejects it here.
  for (const auto& pair : lp->bilevel_.pairs) {
    if (pair.first >= (HighsInt)col_value.size() ||
        pair.second >= (HighsInt)col_value.size())
      continue;
    // s side measured as its residual from the pair's reference bound
    // (== value for the historic lower-side-at-zero pairs)
    const double s_res = pair.at_upper
                             ? pair.bound_val - col_value[pair.first]
                             : col_value[pair.first] - pair.bound_val;
    const double viol =
        std::min(std::fabs(s_res), std::fabs(col_value[pair.second]));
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
