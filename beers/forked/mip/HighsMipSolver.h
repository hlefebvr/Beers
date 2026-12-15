/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/mip/HighsMipSolver.h; modified for Beers.
#ifndef MIP_HIGHS_MIP_SOLVER_H_
#define MIP_HIGHS_MIP_SOLVER_H_

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <limits>

#include "Highs.h"
#include "lp_data/HighsCallback.h"
#include "lp_data/HighsOptions.h"
#include "parallel/HighsParallel.h"

struct HighsMipSolverData;
struct MipHeuristicReport;
class HighsCutPool;
struct HighsPseudocostInitialization;
class HighsCliqueTable;
class HighsImplications;
class HighsMipWorker;
#include "beers/mip/Forward.h"

struct HighsTerminator {
  HighsInt num_instance;
  HighsInt my_instance;
  HighsModelStatus* record;
  void clear();
  void initialise(HighsInt num_instance_, HighsInt my_instance_,
                  HighsModelStatus* record_);
  HighsInt concurrency() const;
  void terminate();
  bool terminated() const;
  HighsModelStatus terminationStatus() const;
  void report(const HighsLogOptions log_options) const;
};

class HighsMipSolver {
 public:
  HighsCallback* callback_;
  const HighsOptions* options_mip_;
  const HighsLp* model_;
  const HighsLp* orig_model_;
  HighsModelStatus modelstatus_;
  std::vector<double> solution_;
  double solution_objective_;
  double bound_violation_;
  double integrality_violation_;
  double row_violation_;
  // Count and max violation of the ORIGINAL model's complementarity pairs
  // (column- and row-based) by the final incumbent; 0 if the model has
  // none, or none are violated. Set in cleanupSolve, printed in
  // solvingReport. Violation = min(|a|,|b|) for each pair's two terms,
  // exceeding mip_feasibility_tolerance; max_ is the max of that over
  // every violated pair.
  HighsInt complementarity_num_violated_ = 0;
  double complementarity_violation_ = 0.0;
  // The following are only to return data to HiGHS, and are set in
  // HighsMipSolver::cleanupSolve
  double dual_bound_;
  double primal_bound_;
  double gap_;
  int64_t node_count_;
  int64_t total_lp_iterations_;
  double primal_dual_integral_;

  FILE* improving_solution_file_;
  std::vector<HighsObjectiveSolution> saved_objective_and_solution_;

  bool submip;
  HighsInt submip_level;
  // The solve started from a model with complementarity pairs, or is a
  // sub-MIP of such a solve.  A restart whose presolve removes every pair
  // clears it (HighsMipSolverData::runSetup).
  bool pair_lineage;
  HighsInt max_submip_level;
  // The MIP stops (kIterationLimit) once its LP iterations reach this, and
  // each of its simplex solves is capped at what is left.  Set by the caller
  // of a work-budgeted sub-MIP (solveSubMip) and, for a top-level solve, by
  // Highs::setMipLpIterationLimit (a PADM MIP block's work clamp);
  // unlimited otherwise.
  int64_t submip_lp_iteration_limit = std::numeric_limits<int64_t>::max();
  // A sub-MIP stops (kInterrupt) once this flag is set: the asynchronous
  // tree's stop flag, handed to a sub-MIP that runs inline in its plunge
  // (solveSubMip) and inherited by that sub-MIP's own sub-MIPs.  Polled at
  // its limit checks, in its presolve (HPresolve::checkTimeLimit) and in its
  // complementarity probe passes (probePass).
  const std::atomic<bool>* tree_stop = nullptr;
  // Where the separators of this solve count their statistics: the object
  // run() creates in this solve's MIP data for a top-level solve, and the
  // starting solve's object for a sub-MIP (solveSubMip), so a sub-MIP's
  // counts appear in the report of the solve that started it.
  beers::mip::SeparationDiagnostics* separation_diagnostics_ = nullptr;
  const HighsBasis* rootbasis;
  const HighsPseudocostInitialization* pscostinit;
  const HighsCliqueTable* clqtableinit;
  const HighsImplications* implicinit;

  std::unique_ptr<HighsMipSolverData> mipdata_;

  // The Branch-and-bound block names the tree once per solve.
  bool tree_search_reported_ = false;

  // Atomic: in the asynchronous tree a worker's statistics flush
  // (HighsPrimalHeuristics::flushStatistics) records a sub-MIP's
  // termination here while the other workers test it in checkLimits.
  std::atomic<HighsModelStatus> termination_status_;
  HighsTerminator terminator_;

  void run();

  HighsInt numCol() const { return model_->num_col_; }

  HighsInt numRow() const { return model_->num_row_; }

  HighsInt numNonzero() const { return model_->a_matrix_.numNz(); }

  const double* colCost() const { return model_->col_cost_.data(); }

  double colCost(HighsInt col) const { return model_->col_cost_[col]; }

  const double* rowLower() const { return model_->row_lower_.data(); }

  double rowLower(HighsInt col) const { return model_->row_lower_[col]; }

  const double* rowUpper() const { return model_->row_upper_.data(); }

  double rowUpper(HighsInt col) const { return model_->row_upper_[col]; }

  const HighsVarType* variableType() const {
    return model_->integrality_.data();
  }

  HighsVarType variableType(HighsInt col) const {
    if (model_->integrality_.empty()) return HighsVarType::kContinuous;
    return model_->integrality_[col];
  }

  bool isColIntegral(const HighsInt col) const {
    return variableType(col) != HighsVarType::kContinuous;
  }

  bool isColInteger(const HighsInt col) const {
    return variableType(col) == HighsVarType::kInteger;
  }

  bool isColContinuous(const HighsInt col) const {
    return variableType(col) == HighsVarType::kContinuous;
  }

  HighsMipSolver(HighsCallback& callback, const HighsOptions& options,
                 const HighsLp& lp, const HighsSolution& solution,
                 bool submip = false, HighsInt submip_level = 0);

  ~HighsMipSolver();

  mutable HighsTimer timer_;
  HighsProfiling* profiling_ = nullptr;

  void cleanupSolve();
  // The three phases cleanupSolve is made of (see their definitions):
  // env/output_flag-gated end-of-solve instrumentation; the original-space
  // complementarity verification, which returns true when a pair-carrying
  // model's solution could not be checked at all; and the derivation of the
  // reported bounds and the final model status.
  void reportSolveDiagnostics();
  // The heuristics report's MIP side (MipHeuristicHook::reportHeuristics).
  MipHeuristicReport heuristicReport() const;
  bool verifyComplementarityInOriginalSpace(bool havesolution);
  bool hasAcceptedIncumbent() const;
  void finalizeModelStatus(bool feasible, bool havesolution,
                           bool complementarity_failed,
                           bool search_incumbent);
  void solvingReport(const std::string& solutionstatus) const;
  // Bilevel models: turns a kUnboundedOrInfeasible verdict into kInfeasible
  // or kUnbounded by solving the relaxation once more without presolve
  // (complementarity and integrality relaxed).  See the definition.
  void decideUnboundedOrInfeasible();

  void runMipPresolve(const HighsInt presolve_reduction_limit);
  const HighsLp& getPresolvedModel() const;
  HighsPresolveStatus getPresolveStatus() const;
  presolve::HighsPostsolveStack getPostsolveStack() const;

  void callbackGetCutPool() const;
  bool solutionFeasible(const HighsLp* lp, const std::vector<double>& col_value,
                        const std::vector<double>* pass_row_value,
                        double& bound_violation, double& row_violation,
                        double& integrality_violation,
                        double& complementarity_violation,
                        HighsCDouble& obj) const;

  void initialiseTerminator(HighsInt num_instance_ = 0,
                            HighsInt my_instance_ = kNoThreadInstance,
                            HighsModelStatus* record_ = nullptr);
  void initialiseTerminator(const HighsMipSolver& mip_solver);
  bool terminate() const {
    return this->termination_status_ != HighsModelStatus::kNotset;
  }
  HighsModelStatus terminationStatus() const {
    return this->termination_status_;
  }
  void setParallelLock(bool lock) const;
  void setProfiling(HighsProfiling* profiling);
  HighsInt getMaxNumWorkers() const {
    if (highs::parallel::num_threads() == 1 ||
        options_mip_->parallel != kHighsOnString || submip) {
      return 1;
    }
    const HighsInt nthreads =
        static_cast<HighsInt>(highs::parallel::num_threads());
    // Upstream's oversubscription for the barrier loop.  A pair model runs
    // the asynchronous tree, which takes one worker per thread
    // (getNumTreeWorkers).
    return static_cast<HighsInt>(std::ceil(1.7 * nthreads));
  }

  // The workers the tree search runs at most: the asynchronous tree (pair
  // models) takes one per scheduler thread, the barrier loop up to
  // getMaxNumWorkers().  The log and the
  // solving report state this number.
  HighsInt getNumTreeWorkers() const {
    const HighsInt max_workers = getMaxNumWorkers();
    const bool has_pairs =
        model_ && (!model_->bilevel_.pairs.empty() ||
                   !model_->bilevel_.row_pairs.empty());
    if (max_workers > 1 && has_pairs)
      return std::min(max_workers,
                      static_cast<HighsInt>(highs::parallel::num_threads()));
    return max_workers;
  }

 private:
  // --- run() phase helpers (mechanical extractions from the run() body;
  // same code, same order -- see their definitions) ---
  // One-time -V configuration banner (parallel + tuning flags); no-op for
  // sub-MIPs or off -V (beers::util::beers_verbose()).
  void reportRunBanner();
  // One root evaluation phase (initial root and every restart target),
  // including the [root-timing] diagnostic block and the post-root cut
  // aging.  Returns false when the solve must stop (the caller performs
  // cleanupSolve()).
  bool runRootRestartPhase(HighsMipWorker& master_worker,
                           HighsInt& root_eval_index,
                           double root_timing_presolve,
                           double root_timing_setup);
  // The tree search (workers, per-node steps, sync, restart votes, the
  // barrier and asynchronous loops) is TreeSearchDriver, which reads
  // the solver's state directly.
  friend class beers::mip::TreeSearchDriver;
};

#include "beers/mip/ComplementarityPairCheck.h"

std::array<char, 128> getGapString(const double gap_,
                                   const double primal_bound_,
                                   const HighsOptions* options_mip_);
#endif
