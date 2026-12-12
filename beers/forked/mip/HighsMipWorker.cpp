/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/mip/HighsMipWorker.cpp; modified for Beers.
#include "mip/HighsMipWorker.h"

#include "beers/node/node_relaxation_registry.h"
#include "mip/HighsMipSolverData.h"
#include "mip/MipTimer.h"

HighsMipWorker::HighsMipWorker(const HighsMipSolver& mipsolver,
                               HighsLpRelaxation* lp, HighsDomain* domain,
                               HighsCutPool* cutpool,
                               HighsConflictPool* conflictpool,
                               HighsPseudocost* pseudocost,
                               const beers::NodeRelaxation* prototype)
    : mipsolver_(mipsolver),
      mipdata_(*mipsolver_.mipdata_),
      lp_(lp),
      globaldom_(domain),
      cutpool_(cutpool),
      conflictpool_(conflictpool),
      pseudocost_(pseudocost),
      randgen(mipsolver.options_mip_->random_seed) {
  upper_bound = mipdata_.upper_bound;
  upper_limit = mipdata_.upper_limit;
  optimality_limit = mipdata_.optimality_limit;
  heuristics_allowed = true;
  search_ptr_ =
      std::unique_ptr<HighsSearch>(new HighsSearch(*this, getPseudocost()));
  sepa_ptr_ = std::unique_ptr<HighsSeparation>(new HighsSeparation(*this));
  // A new worker of the parallel tree clones the master's relaxation.  The
  // master is built before the root: it starts with the default, and the
  // selected relaxation is built from the new root (resetSearch).
  if (prototype) {
    const beers::NodeRelaxationSetup setup{*this, lp_, mipdata_.numRestarts};
    search_ptr_->setRelaxation(prototype->clone(setup));
  } else {
    search_ptr_->setLpRelaxation(lp_);
  }
  sepa_ptr_->setLpRelaxation(lp_);
}

HighsMipWorker::~HighsMipWorker() {
  search_ptr_.reset();
  sepa_ptr_.reset();
}

const HighsMipSolver& HighsMipWorker::getMipSolver() const {
  return mipsolver_;
}

void HighsMipWorker::resetSearch(SearchOrigin origin) {
  const beers::NodeRelaxationSetup setup{*this, lp_, mipdata_.numRestarts};
  std::unique_ptr<beers::NodeRelaxation> relaxation =
      origin == SearchOrigin::kSameRoot
          ? search_ptr_->relaxation().clone(setup)
          : beers::createNodeRelaxation(setup);
  search_ptr_.reset();
  search_ptr_ =
      std::unique_ptr<HighsSearch>(new HighsSearch(*this, getPseudocost()));
  search_ptr_->setRelaxation(std::move(relaxation));
}

void HighsMipWorker::resetSepa() {
  sepa_ptr_.reset();
  sepa_ptr_ = std::unique_ptr<HighsSeparation>(new HighsSeparation(*this));
  sepa_ptr_->setLpRelaxation(lp_);
}

bool HighsMipWorker::addIncumbent(const std::vector<double>& sol, double solobj,
                                  int solution_source, bool* rejected) {
  // A point the serial acceptance (HighsMipSolverData::addIncumbent at the
  // next sync) will reject must not move ANY limit, this worker's own copies
  // included: until the next pause they drive this worker's pruning, its
  // objective cutoff and its bound-exceeding conflict cuts, and those cuts
  // reach the global pool at the pause.  Re-basing the limits there does not
  // bring back a pruned subtree or retract a cut, so a limit taken from a
  // point that is never recorded can lose the optimum -- or close the tree as
  // infeasible if it was the first point.  The serial test runs on the
  // presolved vector with feastol and fails closed on unevaluable pairs; the
  // postsolved-space check in transformNewIntegerFeasibleSolution is not the
  // same test (review 2026-09-22 S1b; its fix gated only the shared atomics).
  // Candidate one-opt (HighsMipSolverData::candidateOneOpt): the moved
  // point lowers this worker's limits, and only the point as given is
  // buffered.  The serial acceptance at the sync rebuilds the same moved
  // point from it (the step depends on the point and the model only),
  // offers it first and takes the point as given when it rejects the moved
  // one.  When this worker's own check rejects the moved point, the point
  // as given takes the ordinary path.
  int compl_feasible = -1;
  if (!mipdata_.one_opt_cols_.empty()) {
    compl_feasible = mipdata_.complementarityFeasible(sol) ? 1 : 0;
    std::vector<double> moved;
    double moved_obj;
    if (compl_feasible &&
        mipdata_.candidateOneOpt(sol, solobj, upper_bound, moved, moved_obj)) {
      bool moved_rejected = false;
      lowerLimits(moved, moved_obj, &moved_rejected);
      if (!moved_rejected) {
        solutions_.emplace_back(sol, solobj, solution_source);
        return true;
      }
    }
  }
  const bool improves = solobj < upper_bound;
  if (improves && (compl_feasible == 1 ||
                   (compl_feasible < 0 && mipdata_.complementarityFeasible(sol))))
    lowerLimits(sol, solobj, rejected);
  // Can't repair solutions locally, so also buffer infeasible ones: the
  // serial acceptance at the next sync decides.
  if (improves) solutions_.emplace_back(sol, solobj, solution_source);
  return true;
}

void HighsMipWorker::lowerLimits(const std::vector<double>& sol, double solobj,
                                 bool* rejected) {
  if (!(solobj < upper_bound)) return;
  // Get the transformed objective and solution if required
  const std::pair<bool, double> transformed_solobj =
      transformNewIntegerFeasibleSolution(sol);
  if (!transformed_solobj.first && rejected) *rejected = true;
  if (transformed_solobj.first && transformed_solobj.second < upper_bound) {
    upper_bound = transformed_solobj.second;
    double new_upper_limit =
        mipdata_.computeNewUpperLimit(upper_bound, 0.0, 0.0);
    if (new_upper_limit < upper_limit) {
      upper_limit = new_upper_limit;
      optimality_limit = mipdata_.computeNewUpperLimit(
          upper_bound, mipsolver_.options_mip_->mip_abs_gap,
          mipsolver_.options_mip_->mip_rel_gap);
      // Asynchronous tree search: let every other worker prune against
      // this cutoff at its very next node (see async_upper_limit_).  The
      // atomics are re-based from mipdata at every sync as well.
      mipdata_.publishAsyncLimits(upper_limit, optimality_limit);
    }
  }
}

std::pair<bool, double> HighsMipWorker::transformNewIntegerFeasibleSolution(
    const std::vector<double>& sol) const {
  HighsSolution solution;
  solution.col_value = sol;
  solution.value_valid = true;

  // Perform primal postsolve to get the original column values
  mipsolver_.mipdata_->postSolveStack.undoPrimal(*mipsolver_.options_mip_,
                                                 solution, -1, true);

  // Determine the row values, as they aren't computed in primal
  // postsolve
  HighsStatus return_status =
      calculateRowValuesQuad(*mipsolver_.orig_model_, solution);
  if (kAllowDeveloperAssert) assert(return_status == HighsStatus::kOk);

  // compute the objective value in the original space
  double bound_violation_ = 0;
  double row_violation_ = 0;
  double integrality_violation_ = 0;
  double complementarity_violation_ = 0;

  HighsCDouble mipsolver_quad_objective_value = 0;

  bool feasible = mipsolver_.solutionFeasible(
      mipsolver_.orig_model_, solution.col_value, &solution.row_value,
      bound_violation_, row_violation_, integrality_violation_,
      complementarity_violation_, mipsolver_quad_objective_value);

  const double transformed_solobj = static_cast<double>(
      static_cast<HighsInt>(mipsolver_.orig_model_->sense_) *
          mipsolver_quad_objective_value -
      mipsolver_.model_->offset_);

  return std::make_pair(feasible, transformed_solobj);
}

bool HighsMipWorker::trySolution(const std::vector<double>& solution,
                                 const int solution_source) {
  if (static_cast<int>(solution.size()) != mipsolver_.model_->num_col_)
    return false;

  HighsCDouble obj = 0;

  for (HighsInt i = 0; i != mipsolver_.model_->num_col_; ++i) {
    if (solution[i] < mipsolver_.model_->col_lower_[i] - mipdata_.feastol)
      return false;
    if (solution[i] > mipsolver_.model_->col_upper_[i] + mipdata_.feastol)
      return false;
    if (mipsolver_.variableType(i) == HighsVarType::kInteger &&
        fractionality(solution[i]) > mipdata_.feastol)
      return false;

    obj += mipsolver_.colCost(i) * solution[i];
  }

  for (HighsInt i = 0; i != mipsolver_.model_->num_row_; ++i) {
    double rowactivity = 0.0;

    HighsInt start = mipdata_.ARstart_[i];
    HighsInt end = mipdata_.ARstart_[i + 1];

    for (HighsInt j = start; j != end; ++j)
      rowactivity += solution[mipdata_.ARindex_[j]] * mipdata_.ARvalue_[j];

    if (rowactivity > mipsolver_.rowUpper(i) + mipdata_.feastol) return false;
    if (rowactivity < mipsolver_.rowLower(i) - mipdata_.feastol) return false;
  }

  return addIncumbent(solution, static_cast<double>(obj), solution_source);
}

void HighsMipWorker::resetSepaStats() {
  sepa_stats.numNeighbourhoodQueries = 0;
  sepa_stats.sepa_lp_iterations = 0;
}

void HighsMipWorker::updateHeurStatsLpIters(int64_t lp_iters,
                                            int64_t total_repair_lp,
                                            int64_t total_repair_lp_feasible,
                                            int64_t total_repair_lp_iters) {
  heur_stats.lp_iterations += lp_iters;
  heur_stats.total_repair_lp += total_repair_lp;
  heur_stats.total_repair_lp_feasible += total_repair_lp_feasible;
  heur_stats.total_repair_lp_iterations += total_repair_lp_iters;
}

void HighsMipWorker::updateHeurStatsInfeasObservations(double fixingRate) {
  heur_stats.infeasObservations += fixingRate;
  ++heur_stats.numInfeasObservations;
}

void HighsMipWorker::updateHeurStatsSuccessObservations(double fixingRate) {
  heur_stats.successObservations += fixingRate;
  ++heur_stats.numSuccessObservations;
}

void HighsMipWorker::getHeurStatsValues(
    int64_t& total_repair_lp, int64_t& total_repair_lp_feasible,
    int64_t& total_repair_lp_iterations, int64_t& lp_iterations,
    double& successObservations, HighsInt& numSuccessObservations,
    double& infeasObservations, HighsInt& numInfeasObservations,
    HighsInt& max_submip_level, HighsModelStatus& termination_status) const {
  total_repair_lp = heur_stats.total_repair_lp;
  total_repair_lp_feasible = heur_stats.total_repair_lp_feasible;
  total_repair_lp_iterations = heur_stats.total_repair_lp_iterations;
  lp_iterations = heur_stats.lp_iterations;
  successObservations = heur_stats.successObservations;
  numSuccessObservations = heur_stats.numSuccessObservations;
  infeasObservations = heur_stats.infeasObservations;
  numInfeasObservations = heur_stats.numInfeasObservations;
  max_submip_level = heur_stats.max_submip_level;
  termination_status = heur_stats.termination_status_;
}

void HighsMipWorker::resetHeurStats() {
  heur_stats.total_repair_lp = 0;
  heur_stats.total_repair_lp_feasible = 0;
  heur_stats.total_repair_lp_iterations = 0;
  heur_stats.lp_iterations = 0;
  heur_stats.max_submip_level = 0;
  heur_stats.termination_status_ = HighsModelStatus::kNotset;
  heur_stats.successObservations = 0;
  heur_stats.numSuccessObservations = 0;
  heur_stats.infeasObservations = 0;
  heur_stats.numInfeasObservations = 0;
}