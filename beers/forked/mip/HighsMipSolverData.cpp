/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/mip/HighsMipSolverData.cpp; modified for Beers.
#include "mip/HighsMipSolverData.h"

#include "beers/util/MemoryProbe.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <unordered_map>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>
#include <random>
#include <sstream>
#include <string>

#include "../extern/pdqsort/pdqsort.h"
#include "beers/core/det_effort.hpp"
#include "beers/core/root_primal.hpp"
#include "beers/data/env_flag.hpp"
#include "beers/data/log_layout.hpp"
#include "lp_data/HighsModelUtils.h"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/mip/ComplementarityBranching.h"
#include "beers/mip/HeuristicCandidate.h"
#include "mip/HighsCutSafety.h"
#include "beers/mip/MipHeuristicHook.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsRedcostFixing.h"
#include "beers/mip/SdRootAggregate.h"
#include "mip/MipTimer.h"
#include "parallel/HighsParallel.h"
#include "presolve/HPresolve.h"
#include "util/HighsIntegers.h"

using namespace beers::mip;

HighsMipSolverData::HighsMipSolverData(HighsMipSolver& mipsolver)
    : mipsolver(mipsolver),
      lps(1, HighsLpRelaxation(mipsolver)),
      domains(1, HighsDomain(mipsolver)),
      pseudocosts(1),
      parallel_lock(false),
      heuristics(mipsolver),
      cliquetable(mipsolver.numCol()),
      implications(mipsolver),
      objectiveFunction(mipsolver),
      presolve_status(HighsPresolveStatus::kNotSet),
      cliquesExtracted(false),
      rowMatrixSet(false),
      analyticCenterComputed(false),
      analyticCenterStatus(HighsModelStatus::kNotset),
      detectSymmetries(false),
      numRestarts(0),
      numRestartsRoot(0),
      numCliqueEntriesAfterPresolve(0),
      numCliqueEntriesAfterFirstPresolve(0),
      feastol(0.0),
      epsilon(0.0),
      heuristic_effort(0.0),
      dispfreq(0),
      firstlpsolobj(-kHighsInf),
      rootlpsolobj(-kHighsInf),
      complrootlpobj(-kHighsInf),
      complprobeupperlimit(kHighsInf),
      complprobetime(0.0),
      numintegercols(0),
      maxTreeSizeLog2(0),
      pruned_treeweight(0),
      avgrootlpiters(0.0),
      disptime(0.0),
      last_disptime(0.0),
      firstrootlpiters(0),
      num_nodes(0),
      num_leaves(0),
      num_leaves_before_run(0),
      num_nodes_before_run(0),
      total_repair_lp(0),
      total_repair_lp_feasible(0),
      total_repair_lp_iterations(0),
      total_lp_iterations(0),
      heuristic_lp_iterations(0),
      sepa_lp_iterations(0),
      sb_lp_iterations(0),
      total_lp_iterations_before_run(0),
      heuristic_lp_iterations_before_run(0),
      sepa_lp_iterations_before_run(0),
      sb_lp_iterations_before_run(0),
      num_disp_lines(0),
      numImprovingSols(0),
      lower_bound(-kHighsInf),
      upper_bound(kHighsInf),
      upper_limit(kHighsInf),
      optimality_limit(kHighsInf),
      debugSolution(mipsolver) {
  conflictpools.emplace_back(5 * mipsolver.options_mip_->mip_pool_age_limit,
                             mipsolver.options_mip_->mip_pool_soft_limit);
  cutpools.emplace_back(mipsolver.numCol(),
                        mipsolver.options_mip_->mip_pool_age_limit,
                        mipsolver.options_mip_->mip_pool_soft_limit, 0);
  getDomain().addCutpool(getCutPool());
  getDomain().addConflictPool(getConflictPool());
  cliquetable.setAllowParallel(!mipsolver.submip);
}

std::string HighsMipSolverData::solutionSourceToString(
    const int solution_source, const bool code) const {
  if (solution_source == kSolutionSourceNone) {
    if (code) return " ";
    return "None";
    //  } else if (solution_source == kSolutionSourceInitial) {
    //    if (code) return "0";
    //    return "Initial";
  } else if (solution_source == kSolutionSourceBranching) {
    if (code) return "B";
    return "Branching";
  } else if (solution_source == kSolutionSourceCentralRounding) {
    if (code) return "C";
    return "Central rounding";
  } else if (solution_source == kSolutionSourceFeasibilityPump) {
    if (code) return "F";
    return "Feasibility pump";
  } else if (solution_source == kSolutionSourceHeuristic) {
    if (code) return "H";
    return "Heuristic";
  } else if (solution_source == kSolutionSourceShifting) {
    if (code) return "I";
    return "Shifting";
  } else if (solution_source == kSolutionSourceFeasibilityJump) {
    if (code) return "J";
    return "Feasibility jump";
  } else if (solution_source == kSolutionSourceSubMip) {
    if (code) return "L";
    return "Sub-MIP";
  } else if (solution_source == kSolutionSourceEmptyMip) {
    if (code) return "P";
    return "Empty MIP";
  } else if (solution_source == kSolutionSourceRandomizedRounding) {
    if (code) return "R";
    return "Randomized rounding";
  } else if (solution_source == kSolutionSourceSolveLp) {
    if (code) return "S";
    return "Solve LP";
  } else if (solution_source == kSolutionSourceEvaluateNode) {
    if (code) return "T";
    return "Evaluate node";
  } else if (solution_source == kSolutionSourceUnbounded) {
    if (code) return "U";
    return "Unbounded";
  } else if (solution_source == kSolutionSourceUserSolution) {
    if (code) return "X";
    return "User solution";
  } else if (solution_source == kSolutionSourceBilevelCompletion) {
    if (code) return "G";
    return "Completion";
  } else if (solution_source == kSolutionSourceBilevelPolish) {
    if (code) return "O";
    return "Polish";
  } else if (solution_source == kSolutionSourceBilevelPadm) {
    if (code) return "A";
    return "PADM";
  } else if (solution_source == kSolutionSourceBilevelLambdaOverlay) {
    if (code) return "D";
    return "Lambda overlay";
  } else if (solution_source == kSolutionSourceBilevelVertex) {
    if (code) return "W";
    return "Dual vertex search";
  } else if (solution_source == kSolutionSourceBilevelComplRins) {
    if (code) return "N";
    return "Complementarity RINS";
  } else if (solution_source == kSolutionSourceZiRound) {
    if (code) return "Z";
    return "ZI Round";
  } else if (solution_source == kSolutionSourceTrivialZ) {
    if (code) return "z";
    return "Trivial zero";
  } else if (solution_source == kSolutionSourceTrivialL) {
    if (code) return "l";
    return "Trivial lower";
  } else if (solution_source == kSolutionSourceTrivialU) {
    if (code) return "u";
    return "Trivial upper";
  } else if (solution_source == kSolutionSourceTrivialP) {
    if (code) return "p";
    return "Trivial point";
  } else if (solution_source == kSolutionSourceCleanup) {
    if (code) return " ";
    return "";
  } else if (solution_source == kSolutionSourceBilevelUser) {
    if (code) return std::string(1, user_source_letter_);
    return "User heuristic";
  } else {
    printf("HighsMipSolverData::solutionSourceToString: Unknown source = %d\n",
           solution_source);
    assert(0 == 111);
    if (code) return "*";
    return "None";
  }
}

bool HighsMipSolverData::checkSolution(
    const std::vector<double>& solution) const {
  for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
    if (solution[i] < mipsolver.model_->col_lower_[i] - feastol) return false;
    if (solution[i] > mipsolver.model_->col_upper_[i] + feastol) return false;
    if (mipsolver.isColInteger(i) && fractionality(solution[i]) > feastol)
      return false;
  }

  for (HighsInt i = 0; i != mipsolver.numRow(); ++i) {
    double rowactivity = 0.0;

    HighsInt start = ARstart_[i];
    HighsInt end = ARstart_[i + 1];

    for (HighsInt j = start; j != end; ++j)
      rowactivity += solution[ARindex_[j]] * ARvalue_[j];

    if (rowactivity > mipsolver.rowUpper(i) + feastol) return false;
    if (rowactivity < mipsolver.rowLower(i) - feastol) return false;
  }

  return true;
}

std::vector<std::tuple<HighsInt, HighsInt, double>>
HighsMipSolverData::getInfeasibleRows(
    const std::vector<double>& solution) const {
  std::vector<std::tuple<HighsInt, HighsInt, double>> infeasibleRows;
  for (HighsInt i = 0; i != mipsolver.numRow(); ++i) {
    HighsInt start = ARstart_[i];
    HighsInt end = ARstart_[i + 1];

    HighsCDouble row_activity_quad = 0.0;
    for (HighsInt j = start; j != end; ++j)
      row_activity_quad +=
          static_cast<HighsCDouble>(solution[ARindex_[j]]) * ARvalue_[j];

    double row_activity = static_cast<double>(row_activity_quad);
    if (row_activity > mipsolver.rowUpper(i) + feastol) {
      double difference = std::abs(row_activity - mipsolver.rowUpper(i));
      infeasibleRows.push_back({i, +1, difference});
    }
    if (row_activity < mipsolver.rowLower(i) - feastol) {
      double difference = std::abs(mipsolver.rowLower(i) - row_activity);
      infeasibleRows.push_back({i, -1, difference});
    }
  }
  return infeasibleRows;
}

bool HighsMipSolverData::trySolution(const std::vector<double>& solution,
                                     const int solution_source) {
  probeSideThreadNote("trySolution");
  if (int(solution.size()) != mipsolver.numCol()) return false;

  HighsCDouble obj = 0;

  for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
    if (solution[i] < mipsolver.model_->col_lower_[i] - feastol) return false;
    if (solution[i] > mipsolver.model_->col_upper_[i] + feastol) return false;
    if (mipsolver.isColInteger(i) && fractionality(solution[i]) > feastol)
      return false;

    obj += static_cast<HighsCDouble>(mipsolver.colCost(i)) * solution[i];
  }

  for (HighsInt i = 0; i != mipsolver.numRow(); ++i) {
    double rowactivity = 0.0;

    HighsInt start = ARstart_[i];
    HighsInt end = ARstart_[i + 1];

    for (HighsInt j = start; j != end; ++j)
      rowactivity += solution[ARindex_[j]] * ARvalue_[j];

    if (rowactivity > mipsolver.rowUpper(i) + feastol) return false;
    if (rowactivity < mipsolver.rowLower(i) - feastol) return false;
  }

  return addIncumbent(solution, double(obj), solution_source);
}

bool HighsMipSolverData::solutionRowFeasible(
    const std::vector<double>& solution) const {
  for (HighsInt i = 0; i != mipsolver.numRow(); ++i) {
    HighsCDouble c_double_rowactivity = HighsCDouble(0.0);

    HighsInt start = ARstart_[i];
    HighsInt end = ARstart_[i + 1];

    for (HighsInt j = start; j != end; ++j)
      c_double_rowactivity +=
          static_cast<HighsCDouble>(solution[ARindex_[j]]) * ARvalue_[j];

    double rowactivity = double(c_double_rowactivity);
    if (rowactivity > mipsolver.rowUpper(i) + feastol) return false;
    if (rowactivity < mipsolver.rowLower(i) - feastol) return false;
  }
  return true;
}

HighsModelStatus HighsMipSolverData::trivialHeuristics() {
  //  printf("\nHighsMipSolverData::trivialHeuristics() Number of continuous
  //  columns is %d\n",
  //	 int(continuous_cols.size()));
  if (continuous_cols.size() > 0) return HighsModelStatus::kNotset;
  const HighsInt num_try_heuristic = 4;
  const std::vector<int> heuristic_source = {
      kSolutionSourceTrivialZ, kSolutionSourceTrivialL, kSolutionSourceTrivialU,
      kSolutionSourceTrivialP};

  std::vector<double> col_lower = mipsolver.model_->col_lower_;
  std::vector<double> col_upper = mipsolver.model_->col_upper_;
  const std::vector<double>& row_lower = mipsolver.model_->row_lower_;
  const std::vector<double>& row_upper = mipsolver.model_->row_upper_;
  const HighsSparseMatrix& matrix = mipsolver.model_->a_matrix_;
  // Determine the following properties, according to which some
  // trivial heuristics are duplicated or fail immediately
  bool all_integer_lower_non_positive = true;
  bool all_integer_lower_zero = true;
  bool all_integer_lower_finite = true;
  bool all_integer_upper_finite = true;
  for (HighsInt integer_col = 0; integer_col < numintegercols; integer_col++) {
    HighsInt iCol = integer_cols[integer_col];
    // Round bounds in to nearest integer
    col_lower[iCol] = std::ceil(col_lower[iCol]);
    col_upper[iCol] = std::floor(col_upper[iCol]);
    const bool legal_bounds =
        col_lower[iCol] <= col_upper[iCol] && col_lower[iCol] < kHighsInf &&
        col_upper[iCol] > -kHighsInf && !std::isnan(col_lower[iCol]) &&
        !std::isnan(col_upper[iCol]);
    if (!legal_bounds) {
      assert(legal_bounds);
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                   "HighsMipSolverData::trivialHeuristics() has detected "
                   "infeasible/illegal bounds [%g, %g] for column %d: MIP is "
                   "infeasible\n",
                   col_lower[iCol], col_upper[iCol], int(iCol));
      return HighsModelStatus::kInfeasible;
    }
    // If bounds are inconsistent then MIP is infeasible
    if (col_lower[iCol] > col_upper[iCol]) return HighsModelStatus::kInfeasible;

    if (col_lower[iCol] > 0) all_integer_lower_non_positive = false;
    if (col_lower[iCol]) all_integer_lower_zero = false;
    if (col_lower[iCol] <= -kHighsInf) all_integer_lower_finite = false;
    if (col_upper[iCol] >= kHighsInf) all_integer_upper_finite = false;
    // Only continue if one of the properties still holds
    if (!(all_integer_lower_non_positive || all_integer_lower_zero ||
          all_integer_upper_finite))
      break;
  }
  const bool all_integer_boxed =
      all_integer_lower_finite && all_integer_upper_finite;
  //  printf(
  //      "Trying trivial heuristics\n"
  //      "   all_integer_lower_non_positive = %d\n"
  //      "   all_integer_lower_zero = %d\n"
  //      "   all_integer_upper_finite = %d\n"
  //      "   all_integer_boxed = %d\n",
  //      all_integer_lower_non_positive, all_integer_lower_zero,
  //      all_integer_upper_finite, all_integer_boxed);
  const double feasibility_tolerance =
      mipsolver.options_mip_->mip_feasibility_tolerance;
  // Loop through the trivial heuristics
  std::vector<double> solution(mipsolver.numCol());
  for (HighsInt try_heuristic = 0; try_heuristic < num_try_heuristic;
       try_heuristic++) {
    if (try_heuristic == 0) {
      // First heuristic is to see whether all-zero for integer
      // variables is feasible
      //
      // If there is a positive lower bound then the heuristic fails
      if (!all_integer_lower_non_positive) continue;
      // Determine whether a zero row activity is feasible
      bool heuristic_failed = false;
      for (HighsInt iRow = 0; iRow < mipsolver.numRow(); iRow++) {
        if (row_lower[iRow] > feasibility_tolerance ||
            row_upper[iRow] < -feasibility_tolerance) {
          heuristic_failed = true;
          break;
        }
      }
      if (heuristic_failed) continue;
      solution.assign(mipsolver.numCol(), 0);
    } else if (try_heuristic == 1) {
      // Second heuristic is to see whether all-lower for integer
      // variables (if distinct from all-zero) is feasible
      if (all_integer_lower_zero) continue;
      // Trivially feasible for columns
      if (!solutionRowFeasible(col_lower)) continue;
      solution = col_lower;
    } else if (try_heuristic == 2) {
      // Third heuristic is to see whether all-upper for integer
      // variables is feasible
      //
      // If there is an infinite upper bound then the heuristic fails
      if (!all_integer_upper_finite) continue;
      // Trivially feasible for columns
      if (!solutionRowFeasible(col_upper)) continue;
      solution = col_upper;
    } else if (try_heuristic == 3) {
      // Fourth heuristic is to see whether the "lock point" is feasible
      if (!all_integer_boxed) continue;
      for (HighsInt integer_col = 0; integer_col < numintegercols;
           integer_col++) {
        HighsInt iCol = integer_cols[integer_col];
        HighsInt num_positive_values = 0;
        HighsInt num_negative_values = 0;
        for (HighsInt iEl = matrix.start_[iCol]; iEl < matrix.start_[iCol + 1];
             iEl++) {
          if (matrix.value_[iEl] > 0)
            num_positive_values++;
          else
            num_negative_values++;
        }
        solution[iCol] = num_positive_values > num_negative_values
                             ? col_lower[iCol]
                             : col_upper[iCol];
      }
      // Trivially feasible for columns
      if (!solutionRowFeasible(solution)) continue;
    }

    HighsCDouble cdouble_obj = 0.0;
    for (HighsInt iCol = 0; iCol < mipsolver.numCol(); iCol++)
      cdouble_obj +=
          static_cast<HighsCDouble>(mipsolver.colCost(iCol)) * solution[iCol];
    double obj = double(cdouble_obj);
    const double save_upper_bound = upper_bound;
    const bool new_incumbent =
        addIncumbent(solution, obj, heuristic_source[try_heuristic]);
  }
  return HighsModelStatus::kNotset;
}

void HighsMipSolverData::startAnalyticCenterComputation(
    const highs::parallel::TaskGroup& taskGroup) {
  taskGroup.spawn([&]() {
    // first check if the analytic centre computation should be cancelled, e.g.
    // due to early return in the root node evaluation
    //
    // Highs instantiation
    Highs ipm;
    ipm.setProfiling(mipsolver.profiling_);
    ipm.setOptionValue("output_flag", false);
    // The host's simplex solver (the analytic centre never reaches one,
    // but every solver object of a run takes the run's)
    ipm.setOptionValue("bilevel_simplex_solver",
                       mipsolver.options_mip_->bilevel_simplex_solver);
    const std::vector<double>& sol = ipm.getSolution().col_value;
    // Don't use presolve - because this can lead to postsolve putting
    // integer variables onto bounds. This is not just a "less good"
    // AC. It can have implications leading to erroneous fixing of
    // variables and a suboptimal solution declared as optimal.
    ipm.setOptionValue("presolve", kHighsOffString);
    ipm.setOptionValue("solver", kIpxString);
    ipm.setOptionValue("ipm_iteration_limit", 200);
    ipm.setOptionValue("run_crossover", kHighsOffString);
    ipm.setOptionValue("run_centring", true);
    // The solve's remaining time, read when the task starts: the task may
    // wait in the queue, and the root waits for it (taskGroup.sync, or the
    // task group's destructor on an early return), so a solve without a
    // limit would run past the solve's own.  A solve stopped by it ends with
    // kTimeLimit and leaves analyticCenter empty, so no stopped iterate is
    // used.
    const double time_left =
        mipsolver.options_mip_->time_limit - mipsolver.timer_.read();
    if (time_left <= 0) return;
    if (time_left < kHighsInf)
      ipm.setOptionValue("time_limit", time_left);
    HighsLp lpmodel(*mipsolver.model_);
    lpmodel.col_cost_.assign(lpmodel.num_col_, 0.0);
    lpmodel.integrality_.clear();
    lpmodel.bilevel_.pairs.clear();
    lpmodel.bilevel_.row_pairs.clear();
    ipm.passModel(std::move(lpmodel));
    const HighsInt profiling_clock = kSubSolverIpxAc;
    if (mipsolver.profiling_) mipsolver.profiling_->start(profiling_clock);
    ipm.optimizeLp();
    if (mipsolver.profiling_) mipsolver.profiling_->stop(profiling_clock);
    if (ipm.getModelStatus() == HighsModelStatus::kTimeLimit) {
      analyticCenterStatus = HighsModelStatus::kTimeLimit;
      return;
    }
    if (HighsInt(sol.size()) != mipsolver.numCol()) return;
    analyticCenterStatus = ipm.getModelStatus();
    // The model status only indicates that the LP is solved, which is
    // true for any feasible point since the costs are zero. Fixing
    // variables in finishAnalyticCenterComputation requires the point to
    // be centred, so only accept an optimal status if centring succeeded
    if (ipm.getInfo().centring_status != kCentringStatusSuccess)
      analyticCenterStatus = HighsModelStatus::kUnknown;
    analyticCenter = sol;
  });
}

void HighsMipSolverData::finishAnalyticCenterComputation(
    const highs::parallel::TaskGroup& taskGroup) {
  if (mipsolver.profiling_->mip_) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - starting  analytic centre synch\n",
                 mipsolver.timer_.read());
    fflush(stdout);
  }
  taskGroup.sync();
  if (mipsolver.profiling_->mip_) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - completed analytic centre synch\n",
                 mipsolver.timer_.read());
    fflush(stdout);
  }
  analyticCenterComputed = true;
  // Disable fixings if presolve=off as it possible to produce valid analytic
  // centers close to a bound when adding sets of equalities and redundant
  // constraints
  if (analyticCenterStatus == HighsModelStatus::kOptimal &&
      mipsolver.options_mip_->presolve != kHighsOffString) {
    HighsInt nfixed = 0;
    HighsInt nintfixed = 0;
    for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
      double boundRange = mipsolver.mipdata_->getDomain().col_upper_[i] -
                          mipsolver.mipdata_->getDomain().col_lower_[i];
      if (boundRange == 0.0) continue;

      const double tolerance =
          (mipsolver.mipdata_->feastol / 10) * std::min(boundRange, 1.0);

      if (analyticCenter[i] <= mipsolver.model_->col_lower_[i] + tolerance) {
        mipsolver.mipdata_->getDomain().changeBound(
            HighsBoundType::kUpper, i, mipsolver.model_->col_lower_[i],
            HighsDomain::Reason::unspecified());
        if (mipsolver.mipdata_->getDomain().infeasible()) return;
        ++nfixed;
        if (mipsolver.isColInteger(i)) ++nintfixed;
      } else if (analyticCenter[i] >=
                 mipsolver.model_->col_upper_[i] - tolerance) {
        mipsolver.mipdata_->getDomain().changeBound(
            HighsBoundType::kLower, i, mipsolver.model_->col_upper_[i],
            HighsDomain::Reason::unspecified());
        if (mipsolver.mipdata_->getDomain().infeasible()) return;
        ++nfixed;
        if (mipsolver.isColInteger(i)) ++nintfixed;
      }
    }
    if (nfixed > 0)
      highsLogDev(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                  "Fixing %d columns (%d integers) sitting at bound at "
                  "analytic center\n",
                  int(nfixed), int(nintfixed));
    mipsolver.mipdata_->getDomain().propagate();
    if (mipsolver.mipdata_->getDomain().infeasible()) return;
  }
}

void HighsMipSolverData::startSymmetryDetection(
    const highs::parallel::TaskGroup& taskGroup,
    std::unique_ptr<SymmetryDetectionData>& symData) {
  symData = std::unique_ptr<SymmetryDetectionData>(new SymmetryDetectionData());
  symData->symDetection.loadModelAsGraph(
      mipsolver.mipdata_->presolvedModel,
      mipsolver.options_mip_->small_matrix_value);
  // The refinement, here and in the task below, stops at the time limit
  // (issue #127), the same wall-clock check as checkLimits; the clock is read
  // only when a limit is set.  A stopped detection counts as no symmetry.
  if (mipsolver.options_mip_->time_limit < kHighsInf) {
    const HighsMipSolver* mip = &mipsolver;
    symData->symDetection.setStopCheck([mip]() {
      return mip->timer_.read() >= mip->options_mip_->time_limit;
    });
  }
  detectSymmetries = symData->symDetection.initializeDetection();
  if (symData->symDetection.wasStopped())
    // the same separators as the lines of finishSymmetryDetection
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "\nSymmetry detection stopped at the time limit%s",
                 mipsolver.model_->bilevel_.from_bilevel_driver() ? "\n"
                                                                  : "\n\n");

  if (detectSymmetries) {
    taskGroup.spawn([&]() {
      double startTime = mipsolver.timer_.getWallTime();
      symData->symDetection.run(symData->symmetries);
      symData->detectionTime = mipsolver.timer_.getWallTime() - startTime;
    });
  } else
    symData.reset();
}

void HighsMipSolverData::finishSymmetryDetection(
    const highs::parallel::TaskGroup& taskGroup,
    std::unique_ptr<SymmetryDetectionData>& symData) {
  taskGroup.sync();

  symmetries = std::move(symData->symmetries);
  if (symData->symDetection.wasStopped()) {
    // run() stopped at the time limit and returned no symmetries
    detectSymmetries = false;
    symData.reset();
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "\nSymmetry detection stopped at the time limit%s",
                 mipsolver.model_->bilevel_.from_bilevel_driver() ? "\n"
                                                                  : "\n\n");
    return;
  }
  std::string symmetry_time =
      mipsolver.options_mip_->timeless_log
          ? ""
          : highsFormatToString(" %.1fs", symData->detectionTime);
  highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
               "\nSymmetry detection completed in%s\n", symmetry_time.c_str());

  // Upstream closes this block with a blank line because a tree display ROW
  // follows it.  In a bilevel run the next thing is the tree HEADER, which
  // opens with its own blank line -- so the block closes with a single
  // newline and the reader gets one separator, not two.
  const char* sym_tail =
      mipsolver.model_->bilevel_.from_bilevel_driver() ? "\n" : "\n\n";
  if (symmetries.numGenerators == 0) {
    detectSymmetries = false;
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "No symmetry present%s", sym_tail);
  } else if (symmetries.orbitopes.size() == 0) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "Found %d generator(s)%s", int(symmetries.numGenerators),
                 sym_tail);

  } else {
    if (symmetries.numPerms != 0) {
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                   "Found %d generator(s) and %d full orbitope(s) acting on %d "
                   "columns%s",
                   int(symmetries.numPerms), int(symmetries.orbitopes.size()),
                   int(symmetries.columnToOrbitope.size()), sym_tail);
    } else {
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                   "Found %d full orbitope(s) acting on %d columns%s",
                   int(symmetries.orbitopes.size()),
                   int(symmetries.columnToOrbitope.size()), sym_tail);
    }
  }
  symData.reset();

  for (HighsOrbitopeMatrix& orbitope : symmetries.orbitopes)
    orbitope.determineOrbitopeType(cliquetable);

  if (symmetries.numPerms != 0) {
    StabilizerOrbitWorkspace workspace;
    globalOrbits = symmetries.computeStabilizerOrbits(getDomain(), workspace);
  }
}

double HighsMipSolverData::limitsToGap(const double use_lower_bound,
                                       const double use_upper_bound, double& lb,
                                       double& ub) const {
  double offset = mipsolver.model_->offset_;
  lb = use_lower_bound + offset;
  if (std::abs(lb) <= epsilon) lb = 0;
  ub = kHighsInf;
  double gap = kHighsInf;
  if (use_upper_bound != kHighsInf) {
    ub = use_upper_bound + offset;
    if (std::fabs(ub) <= epsilon) ub = 0;
    lb = std::min(ub, lb);
    if (ub == 0.0)
      gap = lb == 0.0 ? 0.0 : kHighsInf;
    else
      gap = (ub - lb) / fabs(ub);
  }
  return gap;
}

double HighsMipSolverData::computeNewUpperLimit(double ub, double mip_abs_gap,
                                                double mip_rel_gap) const {
  double new_upper_limit;
  if (objectiveFunction.isIntegral()) {
    new_upper_limit =
        (std::floor(objectiveFunction.integralScale() * ub - 0.5) /
         objectiveFunction.integralScale());

    if (mip_rel_gap != 0.0)
      new_upper_limit = std::min(
          new_upper_limit,
          ub - std::ceil(mip_rel_gap * fabs(ub + mipsolver.model_->offset_) *
                             objectiveFunction.integralScale() -
                         mipsolver.mipdata_->epsilon) /
                   objectiveFunction.integralScale());

    if (mip_abs_gap != 0.0)
      new_upper_limit = std::min(
          new_upper_limit,
          ub - std::ceil(mip_abs_gap * objectiveFunction.integralScale() -
                         mipsolver.mipdata_->epsilon) /
                   objectiveFunction.integralScale());

    // add feasibility tolerance so that the next best integer feasible solution
    // is definitely included in the remaining search
    new_upper_limit += feastol;
  } else {
    new_upper_limit = std::min(ub - feastol, std::nextafter(ub, -kHighsInf));

    if (mip_rel_gap != 0.0)
      new_upper_limit =
          std::min(new_upper_limit,
                   ub - mip_rel_gap * fabs(ub + mipsolver.model_->offset_));

    if (mip_abs_gap != 0.0)
      new_upper_limit = std::min(new_upper_limit, ub - mip_abs_gap);
  }

  return new_upper_limit;
}

bool HighsMipSolverData::moreHeuristicsAllowed() const {
  // in the beginning of the search and in sub-MIP heuristics we only allow
  // what is proportionally for the currently spent effort plus an initial
  // offset. This is because in a sub-MIP we usually do a truncated search and
  // therefore should not extrapolate the time we spent for heuristics as in
  // the other case. Moreover, since we estimate the total effort for
  // exploring the tree based on the weight of the already pruned nodes, the
  // estimated effort the is not expected to be a good prediction in the
  // beginning.
  if (mipsolver.submip) {
    return heuristic_lp_iterations < total_lp_iterations * heuristic_effort;
  } else if (pruned_treeweight < 1e-3 &&
             num_leaves - num_leaves_before_run < 10 &&
             num_nodes - num_nodes_before_run < 1000) {
    // in the main MIP solver allow an initial offset of 10000 heuristic LP
    // iterations
    if (heuristic_lp_iterations <
        total_lp_iterations * heuristic_effort + 10000)
      return true;
  } else if (heuristic_lp_iterations <
             100000 + ((total_lp_iterations - heuristic_lp_iterations -
                        sb_lp_iterations) >>
                       1)) {
    // compute the node LP iterations in the current run as only those should be
    // used when estimating the total required LP iterations to complete the
    // search
    int64_t heur_iters_curr_run =
        heuristic_lp_iterations - heuristic_lp_iterations_before_run;
    int64_t sb_iters_curr_run = sb_lp_iterations - sb_lp_iterations_before_run;
    int64_t node_iters_curr_run = total_lp_iterations -
                                  total_lp_iterations_before_run -
                                  heur_iters_curr_run - sb_iters_curr_run;
    // now estimate the total fraction of LP iterations that we have spent on
    // heuristics by assuming the node iterations of the current run will
    // grow proportional to the pruned weight of the current tree and the
    // iterations spent for anything else are just added as an offset
    double total_heuristic_effort_estim =
        heuristic_lp_iterations /
        ((total_lp_iterations - node_iters_curr_run) +
         node_iters_curr_run / std::max(0.01, double(pruned_treeweight)));
    // since heuristics help most in the beginning of the search, we want to
    // spent the time we have for heuristics in the first 80% of the tree
    // exploration. Additionally we want to spent the proportional effort
    // of heuristics that is allowed in the first 30% of tree exploration as
    // fast as possible, which is why we have the max(0.3/0.8,...).
    // Hence, in the first 30% of the tree exploration we allow to spent all
    // effort available for heuristics in that part of the search as early as
    // possible, whereas after that we allow the part that is proportionally
    // adequate when we want to spent all available time in the first 80%.
    if (total_heuristic_effort_estim <
        std::max(0.3 / 0.8, std::min(double(pruned_treeweight), 0.8) / 0.8) *
            heuristic_effort) {
      // printf(
      //     "heuristic lp iterations: %ld, total_lp_iterations: %ld, "
      //     "total_heur_effort_estim = %.3f%%\n",
      //     heuristic_lp_iterations, total_lp_iterations,
      //     total_heuristic_effort_estim);
      return true;
    }
  }

  return false;
}

void HighsMipSolverData::removeFixedIndices() {
  integral_cols.erase(
      std::remove_if(integral_cols.begin(), integral_cols.end(),
                     [&](HighsInt col) { return getDomain().isFixed(col); }),
      integral_cols.end());
  integer_cols.erase(
      std::remove_if(integer_cols.begin(), integer_cols.end(),
                     [&](HighsInt col) { return getDomain().isFixed(col); }),
      integer_cols.end());
  implint_cols.erase(
      std::remove_if(implint_cols.begin(), implint_cols.end(),
                     [&](HighsInt col) { return getDomain().isFixed(col); }),
      implint_cols.end());
  continuous_cols.erase(
      std::remove_if(continuous_cols.begin(), continuous_cols.end(),
                     [&](HighsInt col) { return getDomain().isFixed(col); }),
      continuous_cols.end());
}

void HighsMipSolverData::init() {
  postSolveStack.initializeIndexMaps(mipsolver.numRow(), mipsolver.numCol());
  mipsolver.orig_model_ = mipsolver.model_;
  feastol = mipsolver.options_mip_->mip_feasibility_tolerance;
  epsilon = mipsolver.options_mip_->small_matrix_value;
  if (mipsolver.clqtableinit)
    cliquetable.buildFrom(mipsolver.orig_model_, *mipsolver.clqtableinit);
  cliquetable.setMinEntriesForParallelism(
      highs::parallel::num_threads() > 1
          ? mipsolver.options_mip_->mip_min_cliquetable_entries_for_parallelism
          : kHighsIInf);
  if (mipsolver.implicinit) implications.buildFrom(*mipsolver.implicinit);
  heuristic_effort = mipsolver.options_mip_->mip_heuristic_effort;
  detectSymmetries = mipsolver.options_mip_->mip_detect_symmetry;

  firstlpsolobj = -kHighsInf;
  rootlpsolobj = -kHighsInf;
  analyticCenterComputed = false;
  analyticCenterStatus = HighsModelStatus::kNotset;
  maxTreeSizeLog2 = 0;
  numRestarts = 0;
  numRestartsRoot = 0;
  pair_inc_restarts_ = 0;
  numImprovingSols = 0;
  pruned_treeweight = 0;
  avgrootlpiters = 0;
  num_nodes = 0;
  num_nodes_before_run = 0;
  num_leaves = 0;
  num_leaves_before_run = 0;
  total_repair_lp = 0;
  total_repair_lp_feasible = 0;
  total_repair_lp_iterations = 0;
  num_rejected_points_ = 0;
  max_rejected_violation_ = 0.0;
  rejected_leaves_retried_ = 0;
  rejected_leaves_rescued_ = 0;
  rejected_leaves_branched_ = 0;
  rejected_leaves_pruned_ = 0;
  node_lambda_completions_ = 0;
  node_lambda_completion_failures_ = 0;
  node_recoveries_ = 0;
  node_pool_separations_ = 0;
  node_refused_cut_rows_ = 0;
  sdcap_cuts_parallel_ = 0;
  sdcap_cuts_side_workers_ = 0;
  total_lp_iterations = 0;
  heuristic_lp_iterations = 0;
  sepa_lp_iterations = 0;
  sb_lp_iterations = 0;
  total_lp_iterations_before_run = 0;
  heuristic_lp_iterations_before_run = 0;
  sepa_lp_iterations_before_run = 0;
  sb_lp_iterations_before_run = 0;
  num_disp_lines = 0;
  numCliqueEntriesAfterPresolve = 0;
  numCliqueEntriesAfterFirstPresolve = 0;
  cliquesExtracted = false;
  rowMatrixSet = false;
  lower_bound = -kHighsInf;
  upper_bound = kHighsInf;
  upper_limit = mipsolver.options_mip_->objective_bound;
  optimality_limit = mipsolver.options_mip_->objective_bound;
  primal_dual_integral.initialise();

  if (mipsolver.options_mip_->mip_report_level == 0)
    dispfreq = 0;
  else if (mipsolver.options_mip_->mip_report_level == 1)
    dispfreq = 2000;
  else
    dispfreq = 100;
}

void HighsMipSolverData::runMipPresolve(
    const HighsInt presolve_reduction_limit) {
  mipsolver.timer_.start(mipsolver.timer_.presolve_clock);
  presolve::HPresolve presolve;
  if (!presolve.okSetInput(mipsolver, presolve_reduction_limit)) {
    mipsolver.modelstatus_ = HighsModelStatus::kMemoryLimit;
    presolve_status = HighsPresolveStatus::kOutOfMemory;
  } else {
    // Presolve runs even when complementarity pairs are present.
    // HPresolve::complementarityBoundTighten (called inside fastPresolveLoop)
    // fixes dual variables whose slack is provably positive.  After presolve,
    // pair indices are remapped from original to presolved column space.
    mipsolver.modelstatus_ = presolve.run(postSolveStack);
    presolve_status = presolve.getPresolveStatus();
    remapComplementarityPairs();
    // The free-dual scope list is read from orig_model_ through the
    // postsolve stack only (FollowerFreeDuals); the copy okSetInput
    // carried onto presolvedModel holds ORIGINAL indices, so drop it rather
    // than leave stale indices on the presolved model.
    presolvedModel.bilevel_.follower_free_duals.clear();
    // The template is pushed through the affine postsolve map, which keeps
    // it usable WITH presolve on, at the root and at tree nodes.
    // LIVENESS, NOT LINK COUNT.  This gate used to read
    //   !links.empty()
    // which silently skipped the remap for a template that is live but has
    // ZERO links -- and a 0-link template is legitimate, not degenerate:
    // setup_sd_aggregate_root_template emits one link per lower-level row
    // that contains a leader variable, so a model whose lower level has no
    // coupling row installs a template with a full base form and no links at
    // all.  Skipping the remap leaves presolvedModel's template holding
    // ORIGINAL KKT column indices, which the root delivery then applies to
    // the PRESOLVED model: either rejected outright, or -- when presolve
    // removed few enough columns that the stale indices stay in range --
    // silently attached to the wrong columns.
    // So key it on the template being PRESENT: a base form is the thing the
    // consumers actually read, and `aggregate_root` marks the -R carrier
    // even before anything else is filled in.
    const HighsLp::SdTemplate& orig_sd_template =
        mipsolver.orig_model_->bilevel_.sd_template;
    if (!orig_sd_template.links.empty() ||
        !orig_sd_template.base_index.empty() ||
        orig_sd_template.aggregate_root) {
      const double t_remap = mipsolver.timer_.read();
      remapSdTemplate();
      sd_remap_secs = mipsolver.timer_.read() - t_remap;
    }
    // Same treatment for the capacity-bound links, so SdCapBoundCuts
    // runs with presolve and restarts ON. This single hook covers the root
    // presolve, every restart, and the presolve-only path.
    if (!mipsolver.orig_model_->bilevel_.sd_capbound.links.empty())
      remapCapBoundLinks();
  }
  mipsolver.timer_.stop(mipsolver.timer_.presolve_clock);

  // Report the final presolve reductions unless this is a restart
  if (mipsolver.options_mip_->presolve != kHighsOffString && numRestarts == 0)
    reportPresolveReductions(mipsolver.options_mip_->log_options,
                             presolve_status, *mipsolver.orig_model_,
                             *mipsolver.model_);
  // finalizeRootModel() is NOT called here: the caller invokes it after it has
  // printed the presolve wall-clock line, so the log reads presolve (with its
  // total) -> extended formulation, and the SD/EF solve is no longer charged
  // to the presolve figure it printed underneath itself.
}

// The stored solution (a MIP start, or the incumbent kept over a restart)
// becomes the incumbent of the current model if it is feasible.  Run when
// the search (re-)starts, and when presolve settled the model before any
// setup, so that a feasible start still gives the solve's bounds.
void HighsMipSolverData::checkAddSolution() {
  if (mipsolver.solution_objective_ != kHighsInf) {
    // Assigning new incumbent
    incumbent = postSolveStack.getReducedPrimalSolution(mipsolver.solution_);
    // return the objective value in the transformed space
    double solobj =
        mipsolver.solution_objective_ * (int)mipsolver.orig_model_->sense_ -
        mipsolver.model_->offset_;
    // The complementarity term must be part of this check: a MIP start that
    // violates only s*lambda=0 is infeasible for the true problem, and
    // accepting it below would set upper_bound/upper_limit from it and could
    // prune the true optimum.  Mirrors the four-term check used when
    // transformed incumbents are re-validated (see currentFeasible in
    // transformNewIntegerFeasibleSolution).
    bool feasible = mipsolver.bound_violation_ <=
                        mipsolver.options_mip_->mip_feasibility_tolerance &&
                    mipsolver.integrality_violation_ <=
                        mipsolver.options_mip_->mip_feasibility_tolerance &&
                    mipsolver.row_violation_ <=
                        mipsolver.options_mip_->mip_feasibility_tolerance &&
                    mipsolver.complementarity_violation_ <=
                        mipsolver.options_mip_->mip_feasibility_tolerance;
    if (numRestarts == 0) {
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                   "\nMIP start solution is %s, objective value is %.12g\n",
                   feasible ? "feasible" : "infeasible",
                   mipsolver.solution_objective_);
      // The supplied solution need not be the postsolve of the incumbent
      // taken from it (upstream HiGHS #3510), so the bounds use the
      // objective of the incumbent in the current model, and the stored
      // objective follows it.
      const double previous_solution_objective = mipsolver.solution_objective_;
      const double incumbent_objective =
          double(mipsolver.model_->objectiveCDoubleValue(incumbent));
      mipsolver.solution_objective_ =
          int(mipsolver.orig_model_->sense_) * incumbent_objective;
      solobj = incumbent_objective - mipsolver.model_->offset_;
      if (std::fabs(mipsolver.solution_objective_ -
                    previous_solution_objective) /
              (1 + std::fabs(previous_solution_objective)) >
          mipsolver.options_mip_->mip_feasibility_tolerance)
        highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                     "MIP start solution is %s%s: objective value is %.12g\n",
                     feasible ? "feasible" : "infeasible",
                     postSolveStack.numReductions() > 0
                         ? " in the reduced space"
                         : "",
                     mipsolver.solution_objective_);
    }
    if (feasible && solobj < upper_bound) {
      double prev_upper_bound = upper_bound;

      upper_bound = solobj;

      bool bound_change = upper_bound != prev_upper_bound;
      if (!mipsolver.submip && bound_change)
        updatePrimalDualIntegral(lower_bound, lower_bound, prev_upper_bound,
                                 upper_bound);

      double new_upper_limit = computeNewUpperLimit(solobj, 0.0, 0.0);

      saveReportMipSolution(new_upper_limit);
      if (new_upper_limit < upper_limit) {
        upper_limit = new_upper_limit;
        optimality_limit =
            computeNewUpperLimit(solobj, mipsolver.options_mip_->mip_abs_gap,
                                 mipsolver.options_mip_->mip_rel_gap);
        nodequeue.setOptimalityLimit(optimality_limit);
      }
    }
    if (!mipsolver.submip && feasible && mipsolver.callback_->user_callback &&
        mipsolver.callback_->active[kCallbackMipSolution]) {
      assert(!mipsolver.submip);
      mipsolver.callback_->clearHighsCallbackOutput();
      mipsolver.callback_->data_out.mip_solution = mipsolver.solution_;
      const bool interrupt = interruptFromCallbackWithData(
          kCallbackMipSolution, mipsolver.solution_objective_,
          "Feasible solution");
      assert(!interrupt);
    }
  }
}

void HighsMipSolverData::runSetup() {
  const HighsLp& model = *mipsolver.model_;

  // node cadence for publishing LP points to the user-solution callback
  if (const char* p = std::getenv("BEERS_USERSOL_NODE_FREQ"))
    usersol_node_freq_ = std::atoll(p);
  // A restart re-presolves: points deferred in the old column space are void.
  {
    std::lock_guard<std::mutex> lk(deferred_node_mx_);
    deferred_node_discarded_ += deferred_node_queries_.size();
    deferred_node_queries_.clear();
  }

  // Indicate that the first LP has not been solved
  this->getLp().setSolvedFirstLp(false);

  // Leverage-promoted branching pairs are indices into the PREVIOUS epoch's
  // pair list; a restart re-presolves and remaps.  Drop them here rather than
  // rely on complementarityRootProbe running again (it may be budget-skipped),
  // which would otherwise leave the search preferring an unrelated pair.
  compl_leverage_pairs_.clear();
  setupCandidateOneOpt();

  last_disptime = -kHighsInf;
  disptime = 0;

  // Transform the reference of the objective limit and lower/upper
  // bounds from the original model to the current model, undoing the
  // transformation done before restart so that the offset change due
  // to presolve is incorporated. Bound changes are transitory, so no
  // real gap change, and no update to P-D integral is necessary
  upper_limit -= mipsolver.model_->offset_;
  optimality_limit -= mipsolver.model_->offset_;

  lower_bound -= mipsolver.model_->offset_;
  upper_bound -= mipsolver.model_->offset_;
  // Same offset round-trip as lower_bound: the probe-derived improving
  // bound is a pure objective value and survives restarts (-inf stays -inf).
  if (compl_probe_improving_lb_ != -kHighsInf)
    compl_probe_improving_lb_ -= mipsolver.model_->offset_;

  checkAddSolution();

  if (mipsolver.numCol() == 0)
    addIncumbent(std::vector<double>(), 0, kSolutionSourceEmptyMip);

  redcostfixing = HighsRedcostFixing();
  // Fresh globalization kill-switch regime for this search phase (see
  // HighsMipSolverData.h / ComplementarityCuts). Matches the old
  // per-separator lifetime, which reset on each restart.
  globalize_attempts_.store(0);
  globalize_margin_dead_.store(0);
  globalize_phase_.store(0);
  cutuse_rounds_.store(0);
  cutuse_improving_.store(0);
  cutuse_phase_.store(0);
  complrootredcost.clear();
  complrootvalue.clear();
  complrootlower.clear();
  complrootlpobj = -kHighsInf;
  // Re-arm the probe only when the last restart actually changed the model
  // (compl_probe_rearm_, set by performRestart; true on the first setup).
  // An unchanged rebuild leaves cutoff and domain as the previous pass saw
  // them, so re-probing is provably dry. (measurements: docs/restart_policy.md)
  if (compl_probe_rearm_) complprobeupperlimit = kHighsInf;
  complprobetime = 0.0;  // probe budget tracker; reset per setup by design.
  complprobeeffort_ = 0.0;
  // CONTRACT: do NOT make this budget cumulative (never-reset).  The
  // post-restart probe pass is load-bearing -- it drives the root
  // complementarity separation to a fixpoint; skipping it leaves the LP at a
  // degenerate vertex where root separation grinds all maxSepaRounds without
  // lifting the bound. (eil33 history: docs/compl_probe.md)
  // The *_time_ timing accumulators are NOT reset here -- they are read via
  // deltas in the [root-timing] block and a mid-eval reset would clobber a
  // live delta.
  complprobelp.reset();
  getPseudoCost() = HighsPseudocost(mipsolver);
  nodequeue.setNumCol(mipsolver.numCol());
  nodequeue.setOptimalityLimit(optimality_limit);

  continuous_cols.clear();
  integer_cols.clear();
  implint_cols.clear();
  integral_cols.clear();

  rowMatrixSet = false;
  if (!rowMatrixSet) {
    rowMatrixSet = true;
    highsSparseTranspose(model.num_row_, model.num_col_, model.a_matrix_.start_,
                         model.a_matrix_.index_, model.a_matrix_.value_,
                         ARstart_, ARindex_, ARvalue_);
    // (re-)initialize number of uplocks and downlocks
    uplocks.assign(model.num_col_, 0);
    downlocks.assign(model.num_col_, 0);
    for (HighsInt i = 0; i != model.num_col_; ++i) {
      HighsInt start = model.a_matrix_.start_[i];
      HighsInt end = model.a_matrix_.start_[i + 1];
      for (HighsInt j = start; j != end; ++j) {
        HighsInt row = model.a_matrix_.index_[j];

        if (model.row_lower_[row] != -kHighsInf) {
          if (model.a_matrix_.value_[j] < 0)
            ++uplocks[i];
          else
            ++downlocks[i];
        }
        if (model.row_upper_[row] != kHighsInf) {
          if (model.a_matrix_.value_[j] < 0)
            ++downlocks[i];
          else
            ++uplocks[i];
        }
      }
    }
  }

  rowintegral.resize(mipsolver.numRow());

  // compute the maximal absolute coefficients to filter propagation
  maxAbsRowCoef.resize(mipsolver.numRow());
  minAbsRowCoef.resize(mipsolver.numRow());
  for (HighsInt i = 0; i != mipsolver.numRow(); ++i) {
    double maxabsval = 0.0;
    double minabsval = 0.0;

    HighsInt start = ARstart_[i];
    HighsInt end = ARstart_[i + 1];
    bool integral = true;
    for (HighsInt j = start; j != end; ++j) {
      integral = integral && mipsolver.isColIntegral(ARindex_[j]) &&
                 fractionality(ARvalue_[j]) <= epsilon;

      const double absval = std::abs(ARvalue_[j]);
      maxabsval = std::max(maxabsval, absval);
      if (absval > 0.0)
        minabsval = minabsval == 0.0 ? absval : std::min(minabsval, absval);
    }

    if (integral) {
      if (presolvedModel.row_lower_[i] != -kHighsInf)
        presolvedModel.row_lower_[i] =
            std::ceil(presolvedModel.row_lower_[i] - feastol);

      if (presolvedModel.row_upper_[i] != kHighsInf)
        presolvedModel.row_upper_[i] =
            std::floor(presolvedModel.row_upper_[i] + feastol);
    }

    rowintegral[i] = integral;
    maxAbsRowCoef[i] = maxabsval;
    minAbsRowCoef[i] = minabsval;
  }

  // λ-cleanup structure for the current (re)presolved model.  Placed after
  // the row-wise matrix transpose and the integral row-bound rounding above
  // so the stored rows match what the tree solves; a restart lands here again
  // and the generation bump invalidates every worker's persistent cleanup LP.
  // Built whenever one of its three consumers is on: the clean-up at
  // branching, the root lambda overlay and the user-solution dual repair
  // each use it as a tool, and none needs the others.
  const HighsOptions& lc_options = *mipsolver.options_mip_;
  if (lc_options.bilevel_dual_cleanup ||
      lc_options.bilevel_root_dual_overlay ||
      lc_options.bilevel_user_solution_dual_repair)
    lambda_cleanup_.build(*this);
  else
    // build() is what records why it did not build, so the one path that
    // never calls it has to record its own reason.
    lambda_cleanup_.build_status = LambdaCleanup::BuildStatus::kDisabled;
  if (mipsolver.options_mip_->bilevel_lambda_probing &&
      numComplementarityPairs() > 0)
    lambda_probe_.build(*this);

  // compute row activities and propagate all rows once
  objectiveFunction.setupCliquePartition(getDomain(), cliquetable);
  getDomain().setupObjectivePropagation();
  getDomain().computeRowActivities();
  getDomain().propagate();
  if (getDomain().infeasible()) {
    if (beers::util::beers_env_on("BEERS_SD_ROOT_AGG_DEBUG", false)) {
      std::printf("[sd-root-agg] debug: runSetup DOMAIN PROPAGATION proved "
                  "infeasibility (reason type %d index %d, stack pos %d)\n",
                  (int)getDomain().infeasibleReason().type,
                  (int)getDomain().infeasibleReason().index,
                  (int)getDomain().infeasiblePos());
      const auto& stk = getDomain().getDomainChangeStack();
      for (size_t k = 0; k < stk.size() && k < 8; ++k)
        std::printf("[sd-root-agg] debug: domchg[%zu] col %d %s %.12g "
                    "(reason type %d index %d)\n",
                    k, (int)stk[k].column,
                    stk[k].boundtype == HighsBoundType::kLower ? "lb" : "ub",
                    stk[k].boundval,
                    (int)getDomain().domchgReason((HighsInt)k).type,
                    (int)getDomain().domchgReason((HighsInt)k).index);
      if (getDomain().infeasibleReason().type >= -4 &&
          getDomain().infeasibleReason().type <= -3) {
      } else if (!stk.empty()) {
        const auto rsn = getDomain().domchgReason(0);
        if (rsn.type == -3 || rsn.type == -4) {
          const HighsInt row = rsn.index;
          std::printf("[sd-root-agg] debug: row %d domain minact %.12g "
                      "maxact %.12g, model lo %.12g up %.12g\n",
                      (int)row, getDomain().getMinActivity(row),
                      getDomain().getMaxActivity(row),
                      mipsolver.model_->row_lower_[row],
                      mipsolver.model_->row_upper_[row]);
          const HighsInt col = stk[0].column;
          std::printf("[sd-root-agg] debug: col %d model bounds [%.12g, "
                      "%.12g] domain [%.12g, %.12g]\n",
                      (int)col, mipsolver.model_->col_lower_[col],
                      mipsolver.model_->col_upper_[col],
                      getDomain().col_lower_[col],
                      getDomain().col_upper_[col]);
        }
      }
    }
    mipsolver.modelstatus_ = HighsModelStatus::kInfeasible;

    updateLowerBound(kHighsInf);

    pruned_treeweight = 1.0;
    return;
  }

  if (model.num_col_ == 0) {
    mipsolver.modelstatus_ = HighsModelStatus::kOptimal;
    return;
  }

  if (checkLimits()) return;
  // extract cliques if they have not been extracted before

  for (HighsInt col : getDomain().getChangedCols())
    implications.cleanupVarbounds(col);
  getDomain().clearChangedCols();

  getLp().setPresolve(false);

  checkObjIntegrality();
  rootlpsol.clear();
  firstlpsol.clear();
  firstlp_solved_ = false;
  rootlp_solved_ = false;
  HighsInt num_binary = 0;
  HighsInt num_domain_fixed = 0;
  maxTreeSizeLog2 = 0;
  for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
    switch (mipsolver.variableType(i)) {
      case HighsVarType::kContinuous:
        if (getDomain().isFixed(i)) {
          num_domain_fixed++;
          continue;
        }
        continuous_cols.push_back(i);
        break;
      case HighsVarType::kImplicitInteger:
        if (getDomain().isFixed(i)) {
          num_domain_fixed++;
          continue;
        }
        implint_cols.push_back(i);
        integral_cols.push_back(i);
        break;
      case HighsVarType::kInteger:
        if (getDomain().isFixed(i)) {
          num_domain_fixed++;
          if (fractionality(getDomain().col_lower_[i]) > feastol) {
            // integer variable is fixed to a fractional value -> infeasible
            if (beers::util::beers_env_on("BEERS_SD_ROOT_AGG_DEBUG", false))
              std::printf("[sd-root-agg] debug: runSetup FRACTIONAL-FIXED "
                          "integer col %d at %.12g\n",
                          (int)i, getDomain().col_lower_[i]);
            mipsolver.modelstatus_ = HighsModelStatus::kInfeasible;

            updateLowerBound(kHighsInf);

            pruned_treeweight = 1.0;
            return;
          }
          continue;
        }
        integer_cols.push_back(i);
        integral_cols.push_back(i);
        maxTreeSizeLog2 += (HighsInt)std::ceil(
            std::log2(std::min(1024.0, 1.0 + mipsolver.model_->col_upper_[i] -
                                           mipsolver.model_->col_lower_[i])));
        // NB Since this is for counting the number of times the
        // condition is true using the bitwise operator avoids having
        // any conditional branch whereas using the logical operator
        // would require a branch due to short circuit
        // evaluation. Semantically both is equivalent and correct. If
        // there was any code to be executed for the condition being
        // true then there would be a conditional branch in any case
        // and I would have used the logical to begin with.
        //
        // Hence any compiler warning can be ignored safely
        num_binary +=
            (static_cast<HighsInt>(mipsolver.model_->col_lower_[i] == 0.0) &
             static_cast<HighsInt>(mipsolver.model_->col_upper_[i] == 1.0));
        break;
      case HighsVarType::kSemiContinuous:
      case HighsVarType::kSemiInteger:
        highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kError,
                     "Semicontinuous or semiinteger variables should have been "
                     "reformulated away before HighsMipSolverData::runSetup() "
                     "is called.");
        throw std::logic_error("Unexpected variable type");
    }
  }

  basisTransfer();

  numintegercols = integer_cols.size();
  // Also gate on complementarity: the symmetry graph does not encode
  // (s,lambda) pairs, so detected generators need not map pairs to pairs --
  // orbital fixing derived from them is invalid for the true problem.  The
  // stabilizer machinery additionally cannot represent compl branchings
  // (continuous-column assert in computeStabilizerOrbits, row indices
  // misread as columns for row-active branches).  Pure LP-LP models never
  // reach this anyway (no binaries), but a mixed model with binaries AND
  // pairs must not run pair-blind symmetry.
  // Also off under the capacity-cut guard (issue #182; HPresolve::
  // capacityGuard is the presolve side): orbital fixing keeps only some
  // optimal points, and its composition with the lazy capacity cuts, which
  // hold only at one representative follower dual, is not proven
  // (docs/sd_capacity_bound.md, "The capacity cut composed with HiGHS
  // reductions").
  const bool capacityGuard =
      !mipsolver.submip &&
      !mipsolver.orig_model_->bilevel_.sd_capbound.links.empty();
  detectSymmetries = detectSymmetries && num_binary > 0 &&
                     mipsolver.model_->bilevel_.pairs.empty() &&
                     mipsolver.model_->bilevel_.row_pairs.empty() &&
                     !capacityGuard;
  if (capacityGuard && numRestarts == 0 && beers::util::beers_verbose())
    std::printf("[sd-capbound-guard] on: presolve without existence-based "
                "reductions (C5 pair release off), symmetry detection "
                "off\n");
  numCliqueEntriesAfterPresolve = cliquetable.getNumEntries();
  // A restart whose presolve removed every complementarity pair leaves a
  // pairless MIP: from here on this solve, and the sub-MIPs it starts, plunge
  // depth-first like a solve that never had pairs (see
  // HighsSearch::backtrackPlunge).  Solves that never reach such a restart
  // keep the plunge postponement.
  if (numRestarts > 0 && mipsolver.model_->bilevel_.pairs.empty() &&
      mipsolver.model_->bilevel_.row_pairs.empty())
    mipsolver.pair_lineage = false;
  HighsInt num_col = mipsolver.numCol();
  HighsInt num_general_integer = numintegercols - num_binary;
  HighsInt num_implied_integer = implint_cols.size();
  HighsInt num_continuous = continuous_cols.size();
  assert(num_col == num_continuous + num_binary + num_general_integer +
                        num_implied_integer + num_domain_fixed);
  if (numRestarts == 0 && mipsolver.model_->bilevel_.from_bilevel_driver() &&
      !beers::util::beers_verbose()) {
    // Suppressed for a bilevel model: the Presolve row of the KKT model block
    // already reported exactly this model, in the log's one geometry, and
    // this block reports it a third time (after "LP has ..." and the presolve
    // progress lines).  The thread/worker sentence it also carried is
    // configuration -- the Configuration block states the thread count.
    numCliqueEntriesAfterFirstPresolve = cliquetable.getNumEntries();
  } else if (numRestarts == 0) {
    numCliqueEntriesAfterFirstPresolve = cliquetable.getNumEntries();
    highsLogUser(
        mipsolver.options_mip_->log_options, HighsLogType::kInfo,
        // clang-format off
		 "\nSolving MIP model with:\n"
		 "   %" HIGHSINT_FORMAT " row%s\n"
		 "   %" HIGHSINT_FORMAT " col%s ("
		 "%" HIGHSINT_FORMAT" binary, "
		 "%" HIGHSINT_FORMAT " integer, "
		 "%" HIGHSINT_FORMAT" implied int., "
		 "%" HIGHSINT_FORMAT " continuous, "
		 "%" HIGHSINT_FORMAT " domain fixed)\n"
		 "   %" HIGHSINT_FORMAT " nonzero%s\n"
		 "   %" HIGHSINT_FORMAT " complementarity pair%s\n"
		 "   Thread count %" HIGHSINT_FORMAT " (of "
		 "%" HIGHSINT_FORMAT " threads). "
		 "Using %" HIGHSINT_FORMAT " max workers. "
		 "Parallel search %s\n",
        // clang-format on
        mipsolver.numRow(), mipsolver.numRow() == 1 ? "" : "s", num_col,
        num_col == 1 ? "" : "s", num_binary, num_general_integer,
        num_implied_integer, num_continuous, num_domain_fixed,
        mipsolver.numNonzero(), mipsolver.numNonzero() == 1 ? "" : "s",
        static_cast<HighsInt>(mipsolver.model_->bilevel_.pairs.size() +
                              mipsolver.model_->bilevel_.row_pairs.size()),
        (mipsolver.model_->bilevel_.pairs.size() +
         mipsolver.model_->bilevel_.row_pairs.size()) == 1
            ? ""
            : "s",
        HighsInt{highs::parallel::num_threads()},
        HighsInt{static_cast<int>(std::thread::hardware_concurrency())},
        mipsolver.getNumTreeWorkers(),
        mipsolver.getMaxNumWorkers() > 1 ? "on" : "off");
  } else {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "Model after restart has "
                 // clang-format off
		 "%" HIGHSINT_FORMAT " row%s, "
		 "%" HIGHSINT_FORMAT " col%s ("
		 "%" HIGHSINT_FORMAT " bin., "
		 "%" HIGHSINT_FORMAT " int., "
		 "%" HIGHSINT_FORMAT " impl., "
		 "%" HIGHSINT_FORMAT " cont., "
		 "%" HIGHSINT_FORMAT " dom.fix.), "
		 "%" HIGHSINT_FORMAT " nonzero%s, and "
		 "%" HIGHSINT_FORMAT " complementarity pair%s\n",
                 // clang-format on
                 mipsolver.numRow(), mipsolver.numRow() == 1 ? "" : "s",
                 num_col, num_col == 1 ? "" : "s", num_binary,
                 num_general_integer, num_implied_integer, num_continuous,
                 num_domain_fixed, mipsolver.numNonzero(),
                 mipsolver.numNonzero() == 1 ? "" : "s",
                 static_cast<HighsInt>(
                     mipsolver.model_->bilevel_.pairs.size() +
                     mipsolver.model_->bilevel_.row_pairs.size()),
                 (mipsolver.model_->bilevel_.pairs.size() +
                  mipsolver.model_->bilevel_.row_pairs.size()) == 1
                     ? ""
                     : "s");
  }

  heuristics.setupIntCols();

#ifdef HIGHS_DEBUGSOL
  if (debugSolution.debugSolActive) {
    debugSolution.debugSolution.clear();
    debugSolution.debugSolution = postSolveStack.getReducedPrimalSolution(
        debugSolution.debugOrigSolution);
    debugSolution.debugSolObjective = 0;
    HighsCDouble debugsolobj = 0.0;
    for (HighsInt i = 0; i != mipsolver.numCol(); ++i)
      debugsolobj +=
          mipsolver.colCost(i) * HighsCDouble(debugSolution.debugSolution[i]);
    debugSolution.debugSolObjective = static_cast<double>(debugsolobj);
    // The presolved space was just rebuilt, so any cached row activity is
    // stale even when the row count is unchanged; registerDomain recomputes.
    debugSolution.debugSolRowActivity.clear();
    debugSolution.registerDomain(getDomain());
    assert(checkSolution(debugSolution.debugSolution));
  }
#endif

  if (upper_limit == kHighsInf) analyticCenterComputed = false;
  analyticCenterStatus = HighsModelStatus::kNotset;
  analyticCenter.clear();

  symmetries.clear();

  if (numRestarts != 0)
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "\n");
}

// One persistent certification repair LP per HighsMipSolverData, re-solved
// warm (the CLNS budget relies on it).  A cold solve presolves unless mip_root_presolve_only: HiGHS
// skips presolve whenever the LP holds a basis, so the warm re-solves of the
// persistent LP never presolve.  An unpresolved cold solve is cheaper on
// xuLarge1000-1 (0.14 vs 0.77 s) but fails supportcase12_0_100's repair
// after 101 863 iterations at -t 300, where the presolved solve certifies in
// 64 491 (2026-09-30).
// A warm repair solve may spend this many times the persistent LP's last
// optimal cold solve's ticks, and at least the floor (see
// transformNewIntegerFeasibleSolution).
static const double kRepairWarmTickFactor = 2.0;
static const double kRepairWarmTickFloor = 1e6;

// The repair LP's settings.  Every setting has a neutral meaning; the
// limits (wall time, work cap) are per solve (transformNewIntegerFeasible-
// Solution).
static LpSettings repairLpSettings(const HighsMipSolver& mipsolver) {
  LpSettings settings;
  settings.output = LpToggle::kOff;
  // Set primal feasibility tolerance for LP solves according to
  // mip_feasibility_tolerance. Interestingly, dual feasibility
  // tolerance not set to smaller tolerance as in
  // HighsLpRelaxationconstructor.
  double mip_primal_feasibility_tolerance =
      mipsolver.options_mip_->mip_feasibility_tolerance;
  if (!mipsolver.orig_model_->bilevel_.row_pairs.empty())
    // A row forced active for a complementarity pair has no single
    // column to snap to an exact value afterward, unlike a fixed column --
    // its residual is whatever slack the LP's own tolerance allows. Give
    // it headroom under mip_feasibility_tolerance by keeping HiGHS's own
    // (tighter) default here instead of loosening to match, so the
    // residual lands well clear of the edge instead of right on it.
    mip_primal_feasibility_tolerance =
        std::min(mip_primal_feasibility_tolerance, 1e-7);
  settings.primal_feasibility_tolerance = mip_primal_feasibility_tolerance;
  // Presolve is the LP's choice (HiGHS: "choose") unless only root
  // presolve is allowed.
  if (mipsolver.options_mip_->mip_root_presolve_only)
    settings.presolve = LpToggle::kOff;
  // Until a good decision can be made on whether to use simplex or
  // IPX to solve an LP without a basis, use simplex
  settings.method = LpMethod::kDualSimplex;
  // Serial, on whichever thread publishes the solution.
  settings.threads = LpThreads::kSerial;
  return settings;
}

// A new repair LP: orig_model_ with integrality and the complementarity
// pairs cleared (the repair enforces complementarity through its pinned
// bounds, and solutionFeasible re-checks it on the result) and the given
// bounds.  nullptr when no LP could be set up (the repair then fails).
static std::unique_ptr<BeersObjectLp> newRepairLp(
    const HighsMipSolver& mipsolver, const std::vector<double>& col_lower,
    const std::vector<double>& col_upper, const std::vector<double>& row_lower,
    const std::vector<double>& row_upper) {
  // The repair LP is a routed LP: its cold solve carries the cold hint
  // (with bilevel_node_lp_cold_solves), its re-solves the auxiliary hint
  // (solve_repair), tallied in the repair row.
  const HighsOptions& options = *mipsolver.options_mip_;
  std::unique_ptr<BeersObjectLp> lp(new BeersObjectLp());
  lp->setUpRouted(options);
  // The node route alone: the repair LP carries no cleanup hint.
  lp->setAuxiliaryRoutes(LpRouteClass::kRepair);
  // The MIP's minimal solve entry (optimizeLp) and the profiling target it
  // dereferences.
  lp->setRunEntry(false);
  lp->highs().setProfiling(mipsolver.profiling_);
  if (lp->configure(repairLpSettings(mipsolver)) == LpReturn::kError)
    return nullptr;
  HighsLp model = *mipsolver.orig_model_;
  model.integrality_.clear();
  model.bilevel_.pairs.clear();
  model.bilevel_.row_pairs.clear();
  model.col_lower_ = col_lower;
  model.col_upper_ = col_upper;
  model.row_lower_ = row_lower;
  model.row_upper_ = row_upper;
  if (lp->loadLp(std::move(model)) == LpReturn::kError) return nullptr;
  return lp;
}

double HighsMipSolverData::transformNewIntegerFeasibleSolution(
    const std::vector<double>& sol, const bool possibly_store_as_new_incumbent,
    bool* rejected) {
  // A caller's repair tick cap (rootLambdaOverlay) applies to THIS
  // transform only: consume it here, before anything below can recurse.
  // The improving addIncumbent that follows fires complementarityRootProbe,
  // whose own publishes come back through here -- they must get the
  // ordinary (uncapped) repair, not the
  // overlay's small clamp.
  const double repair_tick_cap = repair_tick_cap_;
  repair_tick_cap_ = kHighsInf;
  HighsSolution solution;
  solution.col_value = sol;
  solution.value_valid = true;
  // Perform primal postsolve to get the original column values
  postSolveStack.undoPrimal(*mipsolver.options_mip_, solution);
  // Determine the row values, as they aren't computed in primal
  // postsolve
  HighsStatus return_status =
      calculateRowValuesQuad(*mipsolver.orig_model_, solution);
  if (kAllowDeveloperAssert) assert(return_status == HighsStatus::kOk);
  bool allow_try_again = true;
  // -V: one [repair] line per repair LP, printed once the result is checked
  char repair_trace[256] = "";
try_again:

  // compute the objective value in the original space
  double bound_violation_ = 0;
  double row_violation_ = 0;
  double integrality_violation_ = 0;
  double complementarity_violation_ = 0;
  HighsCDouble mipsolver_quad_objective_value = 0;
  bool feasible = mipsolver.solutionFeasible(
      mipsolver.orig_model_, solution.col_value, &solution.row_value,
      bound_violation_, row_violation_, integrality_violation_,
      complementarity_violation_, mipsolver_quad_objective_value);
  double mipsolver_objective_value = double(mipsolver_quad_objective_value);
  if (!feasible && allow_try_again && rejected) *rejected = true;
  if (!feasible && allow_try_again) {
    const HighsLp& orig_lp = *mipsolver.orig_model_;
    // The repair LP is orig_model_ as a pure LP (see newRepairLp) with
    // these bounds: orig_model_'s, tightened below.
    std::vector<double> col_lower = orig_lp.col_lower_;
    std::vector<double> col_upper = orig_lp.col_upper_;
    std::vector<double> row_lower = orig_lp.row_lower_;
    std::vector<double> row_upper = orig_lp.row_upper_;
    // Fix one side of each complementarity pair to zero in the repair LP,
    // rather than just clearing the pairs and letting the LP land wherever
    // it likes: clearing them (below) means nothing thereafter enforces
    // complementarity, so the repair could easily "succeed" with a point
    // that solutionFeasible then rejects anyway. Which side to pin is a
    // choice -- fixing either one to zero is sufficient for min(|a|,|b|)=0
    // -- so pick the side already closer to zero in the raw candidate, as
    // that is the side a consistent B&B branching decision would have
    // pinned. If that choice is incompatible with the integer fixing
    // below, the repair LP simply comes back infeasible and the original
    // (still-violating) solution falls through to be rejected as before.
    // A column fixed to [0,0] below is enforced only up to the LP's own
    // primal feasibility tolerance, so the repair LP can come back with e.g.
    // 3.8e-6 instead of exactly 0 -- close enough for the LP, but potentially
    // outside mip_feasibility_tolerance and so still rejected by
    // solutionFeasible. Since we deliberately fixed the column's bounds, its
    // true intended value is exactly 0; snap it after the solve (below)
    // instead of leaving that residual in.
    // (col, pin value) so the post-solve snap restores the intended value:
    // 0 for a dual victim or a lower-side primal at its zero bound, the
    // pair's reference bound for a bound-aware primal victim.
    std::vector<std::pair<HighsInt, double>> complementarity_zero_cols;
    for (const auto& pair : mipsolver.orig_model_->bilevel_.pairs) {
      if (pair.first < 0 || pair.first >= orig_lp.num_col_ ||
          pair.second < 0 || pair.second >= orig_lp.num_col_)
        continue;
      // compare RESIDUALS: the s side's distance from its reference bound
      // against the dual's distance from zero
      const double s_resid =
          pair.at_upper ? pair.bound_val - solution.col_value[pair.first]
                        : solution.col_value[pair.first] - pair.bound_val;
      HighsInt victim;
      double pin;
      if (std::fabs(s_resid) <= std::fabs(solution.col_value[pair.second])) {
        victim = pair.first;
        pin = pair.bound_val;
      } else {
        victim = pair.second;
        pin = 0.0;
      }
      col_lower[victim] = std::max(col_lower[victim], pin);
      col_upper[victim] = std::min(col_upper[victim], pin);
      complementarity_zero_cols.push_back({victim, pin});
    }
    for (const auto& pair : mipsolver.orig_model_->bilevel_.row_pairs) {
      const HighsInt row = pair.first;
      const HighsInt col = pair.second;
      if (row < 0 || row >= orig_lp.num_row_ || col < 0 ||
          col >= orig_lp.num_col_)
        continue;
      // Residual from the pair's stored reference bound (this loop runs in
      // the ORIGINAL model space, where the registration snapshot is
      // authoritative) -- no bound-structure/nearest-side reconstruction.
      const double a = solution.row_value[row];
      const double rowResid = pair.at_upper ? pair.bound_val - a
                                            : a - pair.bound_val;
      if (std::fabs(rowResid) <= std::fabs(solution.col_value[col])) {
        // Force the row active at the pair's reference bound.  Unlike a
        // fixed column, there is no single value to snap after the solve --
        // the row bound only constrains a combination of columns -- so this
        // side's residual is whatever the LP's own tolerance leaves it at;
        // if that's still too much, solutionFeasible correctly rejects the
        // repair rather than accepting a fabricated pass.
        if (pair.at_upper)
          row_lower[row] = pair.bound_val;
        else
          row_upper[row] = pair.bound_val;
      } else {
        col_lower[col] = std::max(col_lower[col], 0.0);
        col_upper[col] = std::min(col_upper[col], 0.0);
        complementarity_zero_cols.push_back({col, 0.0});
      }
    }
    for (HighsInt i = 0; i != mipsolver.orig_model_->num_col_; ++i) {
      if (!mipsolver.orig_model_->integrality_.empty() &&
          mipsolver.orig_model_->integrality_[i] == HighsVarType::kInteger) {
        double solval = std::round(solution.col_value[i]);
        col_lower[i] = std::max(col_lower[i], solval);
        col_upper[i] = std::min(col_upper[i], solval);
      }
    }
    this->total_repair_lp++;
    const double repair_t0 = mipsolver.timer_.read();
    double repair_ticks = 0.0;
    HighsInt repair_iters = 0;
    // One solve of `lp` under a work cap (kHighsInf = none) and the MIP's
    // remaining wall time (at least 0.1 s); returns its result.
    auto solve_repair = [&](BeersObjectLp& lp, const double tick_cap) {
      LpSolveRequest request;
      request.time_limit = std::max(
          mipsolver.options_mip_->time_limit - mipsolver.timer_.read(), 0.1);
      request.work_limit = tick_cap;
      // The first solve of a new repair LP without a work cap: the cold
      // route.  Every other solve (a warm re-solve from the held basis
      // after the bound edits, a cold redo under the remaining tick cap):
      // the repair route, the engine's auxiliary route under the cap as
      // its work limit.
      if (!lp.highs().basisValid() && tick_cap == kHighsInf) {
        if (mipsolver.options_mip_->bilevel_node_lp_cold_solves &&
            lp.routesHints(kLpHintColdStart))
          request.hints = kLpHintColdStart;
      } else if (lp.routesHints(kLpHintAuxiliary)) {
        request.hints = kLpHintAuxiliary;
      }
      LpSolveResult result;
      lp.solve(request, result);
      repair_ticks += result.work;
      // a failed solve reports -1 iterations
      repair_iters += (HighsInt)std::max<LpCount>(0, result.simplex_iterations);
      return result;
    };
    bool warm_lost = false;
    double cold_tick_cap = repair_tick_cap;
    // A held LP without a basis (a presolved solve that ends infeasible,
    // interrupted or at the time limit clears it) would only presolve
    // again under the warm cap: rebuild it for a cold solve.
    if (repair_lp_ && !repair_lp_->highs().basisValid()) {
      repair_lp_.reset();
      ++repair_no_basis_;
    }
    if (repair_lp_) {
      assert(repair_lp_->highs().getNumCol() == orig_lp.num_col_ &&
             repair_lp_->highs().getNumRow() == orig_lp.num_row_);
      const bool bounds_ok =
          repair_lp_->highs().changeColsBounds(0, orig_lp.num_col_ - 1,
                                               col_lower.data(),
                                               col_upper.data()) ==
              HighsStatus::kOk &&
          (orig_lp.num_row_ == 0 ||
           repair_lp_->highs().changeRowsBounds(0, orig_lp.num_row_ - 1,
                                                row_lower.data(),
                                                row_upper.data()) ==
               HighsStatus::kOk);
      if (!bounds_ok) repair_lp_.reset();
    }
    if (repair_lp_) {
      // The warm solve may spend kRepairWarmTickFactor x the last optimal
      // cold solve's ticks (floor kRepairWarmTickFloor).  Beyond that the
      // new point is far from the held basis and the unpresolved warm
      // solve loses to a presolved cold one: neos-4722843-widden_0_100's
      // warm repairs ran 40-84x the cold solve's ticks (3.1 s against
      // 1.4 s cold), while every other warm repair over xu6 / real28 /
      // hitdvs stayed within 0.64x of its cold solve or under 1.1e5
      // ticks.  A lost warm solve (capped, or an outcome other than
      // optimal / infeasible / time limit) is redone cold on a rebuilt
      // LP, which becomes the next warm start -- unless the caller's tick
      // cap is used up, in which case the warm result stands and goes
      // through the same check as any repair result.
      const double warm_tick_cap =
          std::min(repair_tick_cap,
                   std::max(kRepairWarmTickFloor,
                            kRepairWarmTickFactor * repair_cold_ticks_));
      const LpSolveResult result = solve_repair(*repair_lp_, warm_tick_cap);
      const LpStatus st = result.status;
      // Stopped by the work cap (nothing else can interrupt this LP):
      // lost only when the warm cap, not the caller's, was the binding one.
      warm_lost = st == LpStatus::kWorkLimit || st == LpStatus::kInterrupted
                      ? warm_tick_cap < repair_tick_cap
                      : st != LpStatus::kOptimal &&
                            st != LpStatus::kInfeasible &&
                            st != LpStatus::kTimeLimit;
      if (warm_lost && repair_tick_cap - result.work > 0.0) {
        repair_lp_.reset();
        ++repair_cold_redo_;
        cold_tick_cap = repair_tick_cap - result.work;
      }
    }
    if (!repair_lp_) {
      repair_lp_ = newRepairLp(mipsolver, col_lower, col_upper, row_lower,
                               row_upper);
      if (repair_lp_) {
        const LpSolveResult result = solve_repair(*repair_lp_, cold_tick_cap);
        if (result.status == LpStatus::kOptimal)
          repair_cold_ticks_ = result.work;
      }
    }
    BeersObjectLp* repair = repair_lp_.get();
    repair_ticks_ += repair_ticks;
    this->total_repair_lp_iterations += repair_iters;
    if (beers::util::beers_verbose())
      snprintf(repair_trace, sizeof(repair_trace),
               "[repair] n=%d warm_lost=%d no_basis=%lld "
               "cold_redo=%lld status=%s iters=%d ticks=%.4g time=%.3f",
               int(total_repair_lp), int(warm_lost),
               (long long)repair_no_basis_, (long long)repair_cold_redo_,
               repair ? lpStatusToString(repair->lastResult().status)
                      : "no-lp",
               int(repair_iters), repair_ticks,
               mipsolver.timer_.read() - repair_t0);
    if (repair && repair->lastResult().primal_status ==
                      LpSolutionStatus::kFeasible) {
      this->total_repair_lp_feasible++;
      solution.value_valid = repair->highs().primalValuesValid();
      solution.dual_valid = repair->highs().dualValuesValid();
      solution.col_value = repair->colValues();
      solution.col_dual = repair->colDuals();
      solution.row_value = repair->rowValues();
      solution.row_dual = repair->rowDuals();
      // Snapping a forced-zero column is exact: we hard-fixed its bounds to
      // [0,0], so its true value is 0 and any nonzero the LP reports is pure
      // solve-tolerance noise. A forced-active row is different -- the row
      // bound only constrains a *combination* of columns, not any one of
      // them, so there is no single value to snap; the row's residual is
      // whatever it is once its (unsnapped) columns are fixed. Recompute row
      // values from the snapped columns instead of trusting the LP's own
      // row_value, since that's what solutionFeasible and the final
      // complementarity check both use.
      // Recomputed for every pair model, not only after a snap: the LP's
      // row_value differs from calculateRowValuesQuad by ulps on long rows,
      // and verifyComplementarityInOriginalSpace re-judges the stored point
      // on calculateRowValuesQuad activities (issue #38).  Plain MIP keeps
      // the LP's row values.
      for (const auto& cp : complementarity_zero_cols)
        if (cp.first >= 0 && cp.first < (HighsInt)solution.col_value.size())
          solution.col_value[cp.first] = cp.second;
      if (!mipsolver.orig_model_->bilevel_.pairs.empty() ||
          !mipsolver.orig_model_->bilevel_.row_pairs.empty())
        calculateRowValuesQuad(*mipsolver.orig_model_, solution);
      allow_try_again = false;
      goto try_again;
    }
  }

  const double transformed_solobj =
      static_cast<double>(static_cast<HighsInt>(mipsolver.orig_model_->sense_) *
                              mipsolver_quad_objective_value -
                          mipsolver.model_->offset_);
  if (repair_trace[0])
    printf("%s certified=%d objective=%.17g\n", repair_trace, int(feasible),
           transformed_solobj);

  // Possible MIP solution callback
  if (!mipsolver.submip && feasible && mipsolver.callback_->user_callback &&
      mipsolver.callback_->active[kCallbackMipSolution]) {
    mipsolver.callback_->clearHighsCallbackOutput();
    mipsolver.callback_->data_out.mip_solution = solution.col_value;
    const bool interrupt = interruptFromCallbackWithData(
        kCallbackMipSolution, mipsolver_objective_value, "Feasible solution");
    assert(!interrupt);
  }

  // Catch the case where the repaired solution now has worse objective
  // than the current stored solution
  if (transformed_solobj >= upper_bound && !sol.empty()) {
    return transformed_solobj;
  }

  if (possibly_store_as_new_incumbent) {
    // Store the solution as incumbent in the original space if there
    // is no solution or if it is feasible
    if (feasible) {
      // if (!allow_try_again)
      //   printf("repaired solution with value %g\n",
      //   mipsolver_objective_value);
      // store
      mipsolver.row_violation_ = row_violation_;
      mipsolver.bound_violation_ = bound_violation_;
      mipsolver.integrality_violation_ = integrality_violation_;
      mipsolver.complementarity_violation_ = complementarity_violation_;
      mipsolver.solution_ = std::move(solution.col_value);
      mipsolver.solution_objective_ = mipsolver_objective_value;
      // Bilevel: the follower's objective at this incumbent, for the log.
      // Here and not in saveReportMipSolution, which user solutions (every
      // bilevel heuristic's) skip.  The wrapper publishes it over the
      // original columns, solution_'s space.
      const auto& fo = mipsolver.orig_model_->bilevel_.follower_obj;
      if (!mipsolver.submip && !fo.empty()) {
        follower_obj_ = fo.value(mipsolver.solution_);
        has_follower_obj_ = true;
        beers::util::log_follower_value(follower_obj_,
                                                 !fo.mirrors_leader);
      }
    } else {
      bool currentFeasible =
          mipsolver.solution_objective_ != kHighsInf &&
          mipsolver.bound_violation_ <=
              mipsolver.options_mip_->mip_feasibility_tolerance &&
          mipsolver.integrality_violation_ <=
              mipsolver.options_mip_->mip_feasibility_tolerance &&
          mipsolver.row_violation_ <=
              mipsolver.options_mip_->mip_feasibility_tolerance &&
          mipsolver.complementarity_violation_ <=
              mipsolver.options_mip_->mip_feasibility_tolerance;
      ++num_rejected_points_;
      max_rejected_violation_ = std::max(
          {max_rejected_violation_, bound_violation_, integrality_violation_,
           row_violation_, complementarity_violation_});
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kWarning,
                   "Solution with objective %g has untransformed violations: "
                   "bound = %.4g; integrality = %.4g; row = %.4g; "
                   "complementarity = %.4g\n",
                   mipsolver_objective_value, bound_violation_,
                   integrality_violation_, row_violation_,
                   complementarity_violation_);
      if (!currentFeasible) {
        // if the current incumbent is non existent or also not feasible we
        // still store the new one
        mipsolver.row_violation_ = row_violation_;
        mipsolver.bound_violation_ = bound_violation_;
        mipsolver.integrality_violation_ = integrality_violation_;
        mipsolver.complementarity_violation_ = complementarity_violation_;
        mipsolver.solution_ = std::move(solution.col_value);
        mipsolver.solution_objective_ = mipsolver_objective_value;
      }

      // return infinity so that it is not used for bounding
      return kHighsInf;
    }
  }

  // return the objective value in the transformed space
  return transformed_solobj;
}

double HighsMipSolverData::percentageInactiveIntegers() const {
  // No integer columns: nothing to fix.  A pure-pair model never reaches
  // here from a restart trigger (restartAllowed() bans the stock triggers
  // on it); a model without integer columns and without pairs (the last
  // pair removed by a restart's presolve) reports 0 rather than 0 / 0.
  if (numintegercols == 0) return 0.0;
  return 100.0 *
         (1.0 - static_cast<double>(integer_cols.size() -
                                    cliquetable.getSubstitutions().size()) /
                    numintegercols);
}

void HighsMipSolverData::performRestart() {
  HighsBasis root_basis;
  HighsPseudocostInitialization pscostinit(
      getPseudoCost(), mipsolver.options_mip_->mip_pscost_minreliable,
      postSolveStack);

  mipsolver.pscostinit = &pscostinit;
  ++numRestarts;
  // Any restart hands the current cutoff to the rebuilt root, so a pending
  // guessed-cutoff request is spent.
  guessed_cutoff_restart_ub_.store(kHighsInf, std::memory_order_relaxed);
  // [pair-restart] rebuild line: model size before and after every rebuild
  // of a pair-carrying model (whichever trigger fired); pair-free models skip
  // the bookkeeping entirely.
  const bool pair_diag = !mipsolver.submip &&
                         (!mipsolver.model_->bilevel_.pairs.empty() ||
                          !mipsolver.model_->bilevel_.row_pairs.empty());
  HighsInt diag_cols0 = 0, diag_rows0 = 0, diag_nnz0 = 0;
  size_t diag_pairs0 = 0, diag_rpairs0 = 0;
  const int64_t diag_nodes = num_nodes;
  if (pair_diag) {
    diag_cols0 = presolvedModel.num_col_;
    diag_rows0 = presolvedModel.num_row_;
    diag_nnz0 = presolvedModel.a_matrix_.numNz();
    diag_pairs0 = mipsolver.model_->bilevel_.pairs.size();
    diag_rpairs0 = mipsolver.model_->bilevel_.row_pairs.size();
  }
  num_leaves_before_run = num_leaves;
  num_nodes_before_run = num_nodes;
  total_lp_iterations_before_run = total_lp_iterations;
  heuristic_lp_iterations_before_run = heuristic_lp_iterations;
  sepa_lp_iterations_before_run = sepa_lp_iterations;
  sb_lp_iterations_before_run = sb_lp_iterations;
  HighsInt numLpRows = getLp().numRows();
  HighsInt numModelRows = mipsolver.numRow();
  HighsInt numCuts = numLpRows - numModelRows;
  // Signature of the model this restart replaces, compared after the
  // re-presolve below to decide whether the follow-up probe pass may
  // re-arm (compl_probe_rearm_): an unchanged rebuild means an unchanged
  // domain and cutoff, so the pass would be provably dry. Bounds and
  // matrix values are part of the signature (by copy) because a rebuild
  // can tighten a bound without touching any dimension or pair count --
  // dims alone classified such a rebuild as "unchanged" and wrongly
  // suppressed a probe pass that had new material to chew on. A spurious
  // "changed" (e.g. from a permuted but equal matrix) merely re-arms the
  // probe, which is the pre-change behavior -- safe direction.
  const auto model_signature = [](const HighsLp& lp) {
    return std::make_tuple(lp.num_row_, lp.num_col_, lp.a_matrix_.numNz(),
                           lp.bilevel_.pairs.size(),
                           lp.bilevel_.row_pairs.size(), lp.col_lower_,
                           lp.col_upper_, lp.row_lower_, lp.row_upper_,
                           lp.a_matrix_.value_);
  };
  // Both signature consumers (compl_probe_rearm_, restart_sig_stalled_) are
  // pair-model machinery; skip the O(nnz) bound/value deep copies on
  // pair-free models entirely.
  const bool signature_needed = !presolvedModel.bilevel_.pairs.empty() ||
                                !presolvedModel.bilevel_.row_pairs.empty();
  const auto prev_signature =
      signature_needed ? model_signature(presolvedModel)
                       : decltype(model_signature(presolvedModel))();
  if (numCuts > 0) postSolveStack.appendCutsToModel(numCuts);
  auto integrality = std::move(presolvedModel.integrality_);
  auto complementarity_pairs =
      std::move(presolvedModel.bilevel_.pairs);
  auto complementarity_row_pairs =
      std::move(presolvedModel.bilevel_.row_pairs);
  auto sd_template = std::move(presolvedModel.bilevel_.sd_template);
  // The driver marker rides along for the same reason as the pairs below: the
  // rebuild takes the LP relaxation, which carries no bilevel annotations, so
  // anything not restored here is lost for the rest of the solve.  Losing
  // this one would flip the log back to stock HiGHS shape mid-run on exactly
  // the models that restart most -- the binarized exact-SD ones.
  const bool from_driver = presolvedModel.bilevel_.from_driver;
  double offset = presolvedModel.offset_;
  {
    // The LP relaxation with its cuts, as the HighsLp it was loaded from.
    HighsLp relaxation_lp;
    getLp().exportLp(relaxation_lp);
    presolvedModel = std::move(relaxation_lp);
  }
  presolvedModel.offset_ = offset;
  presolvedModel.integrality_ = std::move(integrality);
  // The B&B LP relaxation clears bilevel_.pairs and
  // bilevel_.row_pairs (it only stores LP structure). Restore both so
  // runMipPresolve() continues to skip presolve, preventing it from treating
  // this as a plain LP, and so the restarted presolve round keeps protecting
  // pair members (without the row pairs it would drop LL rows as redundant
  // and silently lose their complementarity).  Cut rows are appended after
  // the model rows, so the row indices stay valid.
  presolvedModel.bilevel_.pairs = std::move(complementarity_pairs);
  presolvedModel.bilevel_.row_pairs =
      std::move(complementarity_row_pairs);
  // Restore the SD template for the same reason.  It is re-derived from the
  // original model by remapSdTemplate either way, so restoring it here is
  // harmless.
  presolvedModel.bilevel_.sd_template = std::move(sd_template);
  presolvedModel.bilevel_.from_driver = from_driver;
  // A restart re-evaluates the root, so the Root block opens again: its rows
  // would otherwise arrive under the title of the pass before the rebuild.
  bnb_block_open_ = false;
#ifdef HIGHS_DEBUGSOL
  bool debugSolActive = false;
  std::swap(debugSolution.debugSolActive, debugSolActive);
#endif

  const HighsBasis& basis = firstrootbasis;
  if (basis.valid) {
    // if we have a basis after solving the root LP, we expand it to the
    // original space so that it can be used for constructing a starting basis
    // for the presolved model after the restart
    root_basis.col_status.resize(postSolveStack.getOrigNumCol());
    root_basis.row_status.resize(postSolveStack.getOrigNumRow(),
                                 HighsBasisStatus::kBasic);
    root_basis.valid = true;
    root_basis.useful = true;

    for (HighsInt i = 0; i < mipsolver.numCol(); ++i)
      root_basis.col_status[postSolveStack.getOrigColIndex(i)] =
          basis.col_status[i];

    HighsInt numRow = basis.row_status.size();
    for (HighsInt i = 0; i < numRow; ++i)
      root_basis.row_status[postSolveStack.getOrigRowIndex(i)] =
          basis.row_status[i];

    mipsolver.rootbasis = &root_basis;
  }

  // Transform the reference of the objective limit and lower/upper
  // bounds to the original model, since offset will generally change
  // in presolve. Bound changes are transitory, so no real gap change,
  // and no update to P-D integral is necessary
  upper_limit += mipsolver.model_->offset_;
  optimality_limit += mipsolver.model_->offset_;

  upper_bound += mipsolver.model_->offset_;
  lower_bound += mipsolver.model_->offset_;
  // -inf stays -inf (IEEE); pairs with the subtraction in runSetup.
  compl_probe_improving_lb_ += mipsolver.model_->offset_;

  // remove the current incumbent. Any incumbent is already transformed into the
  // original space and kept there
  incumbent.clear();
  // The plain LP optimum is a point of the presolved space before this
  // restart.  The restart's presolve can shift or scale a column it keeps
  // (an integer column's lower bound moved to zero, for one), so a point
  // of the same length can still mean other values: drop it.
  sd_plain_lp_sol.clear();
  pruned_treeweight = 0;
  nodequeue.clear();
  globalOrbits.reset();

  // Need to be able to set presolve reduction limit separately when
  // restarting - so that bugs in presolve restart can be investigated
  // independently (see #1553)
  //
  // However, when restarting, presolve is (naturally) applied to the
  // presolved problem, so have to control the number of _further_
  // presolve reductions
  //
  // The number of further presolve reductions must be positive,
  // otherwise the MIP solver cycles, hence
  // restart_presolve_reduction_limit cannot be zero
  //
  // Although postSolveStack.numReductions() is size_t, it makes no
  // sense to use presolve_reduction_limit when the number of
  // reductions is vast
  HighsInt num_reductions = HighsInt(postSolveStack.numReductions());
  HighsInt restart_presolve_reduction_limit =
      mipsolver.options_mip_->restart_presolve_reduction_limit;
  assert(restart_presolve_reduction_limit);
  HighsInt further_presolve_reduction_limit =
      restart_presolve_reduction_limit >= 0
          ? num_reductions + restart_presolve_reduction_limit
          : -1;
  runMipPresolve(further_presolve_reduction_limit);
  if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
    // Presolve has returned the temporary cuts to the pool. Synchronize the
    // row map before finalization can append permanent rows to the model.
    postSolveStack.removeCutsFromModel();
    assert(postSolveStack.getNumRowIndex() == presolvedModel.num_row_);
  }
  // Restart rebuild: same finalization tail the first presolve gets (it moved
  // out of runMipPresolve so the solve path can print the presolve line
  // first).  Self-gates, so a restart after the rows were already delivered
  // is a no-op.
  finalizeRootModel();

  // Unchanged rebuild -> the post-restart probe pass would re-probe the
  // same pairs at the same cutoff and find nothing; tell runSetup not to
  // re-arm it. Any change (dims, nonzeros, pair counts) keeps the re-arm.
  const bool rebuild_unchanged =
      signature_needed && model_signature(presolvedModel) == prev_signature;
  compl_probe_rearm_ = !rebuild_unchanged;
  // An unchanged rebuild also stalls the restart trigger itself: the
  // fixing-rate level that fired this restart is untouched by a no-op
  // rebuild, so the next check re-fires on the same state, forever (see
  // restart_sig_stalled_ in the header).  Scoped to pair-carrying models:
  // the churn is driven by pair machinery (pair resolutions and pinned
  // members that presolve cannot bake into the rebuild), and stock MIP
  // behavior must not change on pair-free models.
  if (rebuild_unchanged && (!mipsolver.model_->bilevel_.pairs.empty() ||
                            !mipsolver.model_->bilevel_.row_pairs.empty()))
    restart_sig_stalled_ = true;
  if (pair_diag)
    highsLogUser(
        mipsolver.options_mip_->log_options, HighsLogType::kInfo,
        "[pair-restart] #%d at node %lld: cols %d->%d "
        "rows %d->%d nnz %d->%d pairs %zu->%zu row-pairs %zu->%zu%s\n",
        (int)numRestarts, (long long)diag_nodes, (int)diag_cols0,
        (int)presolvedModel.num_col_, (int)diag_rows0,
        (int)presolvedModel.num_row_, (int)diag_nnz0,
        (int)presolvedModel.a_matrix_.numNz(), diag_pairs0,
        mipsolver.model_->bilevel_.pairs.size(), diag_rpairs0,
        mipsolver.model_->bilevel_.row_pairs.size(),
        mipsolver.modelstatus_ != HighsModelStatus::kNotset
            ? " (solved by the restart presolve)"
            : (rebuild_unchanged ? " (unchanged)" : ""));

  if (mipsolver.modelstatus_ != HighsModelStatus::kNotset) {
    // transform the objective limit to the current model
    upper_limit -= mipsolver.model_->offset_;
    optimality_limit -= mipsolver.model_->offset_;

    if (mipsolver.modelstatus_ == HighsModelStatus::kOptimal) {
      mipsolver.mipdata_->upper_bound = 0;
      mipsolver.mipdata_->transformNewIntegerFeasibleSolution(
          std::vector<double>());
    } else {
      upper_bound -= mipsolver.model_->offset_;
    }

    // lower_bound still relates to the original model, and the offset
    // is never applied, since MIP solving is complete, and
    // lower_bound is set to upper_bound, so apply the offset now, so
    // that housekeeping in updatePrimalDualIntegral is correct
    lower_bound -= mipsolver.model_->offset_;

    // There must be a gap change, since it's now zero, so always call
    // updatePrimalDualIntegral (unless solving a sub-MIP)
    //
    // Surely there must be a lower bound change
    updateLowerBound(upper_bound, true,
                     mipsolver.modelstatus_ != HighsModelStatus::kOptimal);
    if (mipsolver.solution_objective_ != kHighsInf &&
        mipsolver.modelstatus_ == HighsModelStatus::kInfeasible)
      mipsolver.modelstatus_ = HighsModelStatus::kOptimal;
    return;
  }
  // Bounds are currently in the original space since presolve will have
  // changed offset_
#ifdef HIGHS_DEBUGSOL
  debugSolution.debugSolActive = debugSolActive;
#endif
  runSetup();
  if (mipsolver.terminate()) return;

  // HighsNodeQueue oldNodeQueue;
  // std::swap(nodequeue, oldNodeQueue);

  // Ensure master worker is pointing to the correct cut and conflict pools
  if (!workers.empty()) {
    workers[0].setCutPool(&getCutPool());
    workers[0].setConflictPool(&getConflictPool());
    workers[0].setGlobalDomain(&getDomain());
    workers[0].setPseudocost(&getPseudoCost());
    workers[0].upper_bound = upper_bound;
    workers[0].upper_limit = upper_limit;
    workers[0].optimality_limit = optimality_limit;
  }

  // remove the pointer into the stack-space of this function
  if (mipsolver.rootbasis == &root_basis) mipsolver.rootbasis = nullptr;
  mipsolver.pscostinit = nullptr;
}

void HighsMipSolverData::basisTransfer() {
  // if a root basis is given, construct a basis for the root LP from
  // in the reduced problem space after presolving
  if (mipsolver.rootbasis) {
    const HighsInt numRow = mipsolver.numRow();
    const HighsInt numCol = mipsolver.numCol();
    firstrootbasis.col_status.assign(numCol, HighsBasisStatus::kNonbasic);
    firstrootbasis.row_status.assign(numRow, HighsBasisStatus::kBasic);
    firstrootbasis.valid = true;
    firstrootbasis.alien = true;
    firstrootbasis.useful = true;

    // A row first appended during this restart has a basic slack.
    const auto& originalRowStatus = mipsolver.rootbasis->row_status;
    for (HighsInt i = 0; i < numRow; ++i) {
      const HighsInt origRow = postSolveStack.getOrigRowIndex(i);
      if (origRow < static_cast<HighsInt>(originalRowStatus.size()))
        firstrootbasis.row_status[i] = originalRowStatus[origRow];
    }

    for (HighsInt i = 0; i < numCol; ++i) {
      HighsBasisStatus status =
          mipsolver.rootbasis->col_status[postSolveStack.getOrigColIndex(i)];
      firstrootbasis.col_status[i] = status;
    }
  }
}

const std::vector<double>& HighsMipSolverData::getSolution() const {
  return incumbent;
}

bool HighsMipSolverData::addIncumbent(const std::vector<double>& sol,
                                      double solobj, const int solution_source,
                                      const bool print_display_line,
                                      const bool is_user_solution,
                                      bool* rejected) {
  probeSideThreadNote("addIncumbent");
  assert(!parallelLockActive());
  // The offer of a moved point (candidate one-opt, below) is part of this
  // call.
  const bool moved_offer = in_one_opt_;
  in_one_opt_ = false;
  // profile for the [clns] cost line (cheap; no behaviour depends on it)
  if (!moved_offer) ++addinc_calls_;
  struct AddIncTimer {
    HighsMipSolverData& md;
    double t0;
    bool on;
    ~AddIncTimer() {
      if (on) md.addinc_time_ += md.mipsolver.timer_.read() - t0;
    }
  } addinc_timer{*this, mipsolver.timer_.read(), !moved_offer};
  // Reject solutions that violate complementarity, column pairs and row pairs
  // alike (for a row pair the residual of the inequality row must be
  // complementary to its dual column).
  if (!complementarityFeasible(sol)) return false;
  // Candidate one-opt: the point with its costed columns outside the
  // follower's structure moved to where its rows allow is offered first;
  // the point as given follows when that one is not taken.
  std::vector<double> moved;
  double moved_obj;
  if (!moved_offer && !one_opt_cols_.empty() &&
      candidateOneOpt(sol, solobj, upper_bound, moved, moved_obj)) {
    // The repair tick cap a caller set (rootLambdaOverlay) holds for the
    // point as given as well.
    const double cap = repair_tick_cap_;
    bool moved_rejected = false;
    in_one_opt_ = true;
    const bool taken =
        addIncumbent(moved, moved_obj, solution_source, print_display_line,
                     is_user_solution, &moved_rejected);
    in_one_opt_ = false;
    const bool log = ::beers::core::root_primal_config().log;
    if (taken) {
      if (log)
        printf("[one-opt] objective %.10g -> %.10g at node %lld\n", solobj,
               moved_obj, (long long)num_nodes);
      return true;
    }
    repair_tick_cap_ = cap;
    if (moved_rejected && log)
      printf("[one-opt] objective %.10g rejected by the acceptance, the "
             "point as given (%.10g) follows\n",
             moved_obj, solobj);
  }
  const bool execute_mip_solution_callback =
      !is_user_solution && !mipsolver.submip &&
      (mipsolver.callback_->user_callback
           ? mipsolver.callback_->active[kCallbackMipSolution]
           : false);
  // Determine whether the potential new incumbent should be
  // transformed
  //
  // Happens if solobj improves on the upper bound or the MIP solution
  // callback is active
  const bool possibly_store_as_new_incumbent = solobj < upper_bound;
  const bool get_transformed_solution =
      possibly_store_as_new_incumbent || execute_mip_solution_callback;
  // Get the transformed objective and solution if required
  const double t_transform0 = mipsolver.timer_.read();
  const double transformed_solobj =
      get_transformed_solution
          ? transformNewIntegerFeasibleSolution(
                sol, possibly_store_as_new_incumbent,
                // A transform run only for the solution callback (point not
                // improving) is not a rejected candidate.
                possibly_store_as_new_incumbent ? rejected : nullptr)
          : 0;
  transform_time_ += mipsolver.timer_.read() - t_transform0;
  if (possibly_store_as_new_incumbent) {
    solobj = transformed_solobj;
    if (solobj >= upper_bound) return false;

    double prev_upper_bound = upper_bound;

    upper_bound = solobj;
    for (HighsMipWorker& worker : workers) {
      worker.upper_bound = upper_bound;
    }

    bool bound_change = upper_bound != prev_upper_bound;
    if (!mipsolver.submip && bound_change)
      updatePrimalDualIntegral(lower_bound, lower_bound, prev_upper_bound,
                               upper_bound);

    // Assigning new incumbent
    incumbent = sol;
    incumbent_source_ = solution_source;
    double new_upper_limit = computeNewUpperLimit(solobj, 0.0, 0.0);

    if (!is_user_solution && !mipsolver.submip)
      saveReportMipSolution(new_upper_limit);
    if (new_upper_limit < upper_limit) {
      ++addinc_improving_;
      ++numImprovingSols;
      upper_limit = new_upper_limit;
      optimality_limit =
          computeNewUpperLimit(solobj, mipsolver.options_mip_->mip_abs_gap,
                               mipsolver.options_mip_->mip_rel_gap);
      nodequeue.setOptimalityLimit(optimality_limit);
      for (HighsMipWorker& worker : workers) {
        worker.upper_limit = upper_limit;
        worker.optimality_limit = optimality_limit;
      }
      debugSolution.newIncumbentFound();
      getDomain().propagate();
      if (!getDomain().infeasible())
        redcostfixing.propagateRootRedcost(mipsolver);
      if (!getDomain().infeasible()) {
        const double _rc_t0 = mipsolver.timer_.read();
        complementarityPropagateRootRedcost();
        compl_redcost_time_ += mipsolver.timer_.read() - _rc_t0;
        if (in_root_lp_eval_ > 0)
          compl_redcost_time_in_lp_ += mipsolver.timer_.read() - _rc_t0;
      }
      // The probe's only product is complementarity pair fixings, which serve
      // the tree.  Once `lower_bound > optimality_limit` the bound certifies
      // this incumbent optimal and there is no tree left to serve, so the pass
      // cannot change any outcome.  (measurements: docs/compl_probe.md)
      if (!getDomain().infeasible() && lower_bound <= optimality_limit)
        complementarityRootProbe();

      // Two calls to printDisplayLine added for completeness,
      // ensuring that when the root node has an integer solution, a
      // logging line is issued

      if (getDomain().infeasible()) {
        pruned_treeweight = 1.0;
        nodequeue.clear();
        if (print_display_line)
          printDisplayLine(solution_source);  // Added for completeness
        return true;
      }
      cliquetable.extractObjCliques(mipsolver);
      if (getDomain().infeasible()) {
        pruned_treeweight = 1.0;
        nodequeue.clear();
        if (print_display_line)
          printDisplayLine(solution_source);  // Added for completeness
        return true;
      }
      pruned_treeweight += nodequeue.performBounding(upper_limit);
      printDisplayLine(solution_source);
    }
  } else if (incumbent.empty()) {
    // Assigning new incumbent
    incumbent = sol;
    incumbent_source_ = solution_source;
  }

  return true;
}

static std::array<char, 22> convertToPrintString(int64_t val) {
  decltype(convertToPrintString(std::declval<int64_t>())) printString = {};
  double l = std::log10(std::max(1.0, double(val)));
  switch (int(l)) {
    case 0:
    case 1:
    case 2:
    case 3:
    case 4:
    case 5:
      std::snprintf(printString.data(), printString.size(), "%" PRId64, val);
      break;
    case 6:
    case 7:
    case 8:
      std::snprintf(printString.data(), printString.size(), "%" PRId64 "k",
                    val / 1000);
      break;
    default:
      std::snprintf(printString.data(), printString.size(), "%" PRId64 "m",
                    val / 1000000);
  }

  return printString;
}

static std::array<char, 22> convertToPrintString(double val,
                                                 const char* trailingStr = "") {
  decltype(convertToPrintString(std::declval<double>(),
                                std::declval<char*>())) printString = {};
  double l = std::abs(val) == kHighsInf
                 ? 0.0
                 : std::log10(std::max(1e-6, std::abs(val)));
  switch (int(l)) {
    case 0:
    case 1:
    case 2:
    case 3:
      std::snprintf(printString.data(), printString.size(), "%.10g%s", val,
                    trailingStr);
      break;
    case 4:
      std::snprintf(printString.data(), printString.size(), "%.11g%s", val,
                    trailingStr);
      break;
    case 5:
      std::snprintf(printString.data(), printString.size(), "%.12g%s", val,
                    trailingStr);
      break;
    case 6:
    case 7:
    case 8:
    case 9:
    case 10:
      std::snprintf(printString.data(), printString.size(), "%.13g%s", val,
                    trailingStr);
      break;
    default:
      std::snprintf(printString.data(), printString.size(), "%.9g%s", val,
                    trailingStr);
  }

  return printString;
}

void HighsMipSolverData::printSolutionSourceKey() const {
  std::stringstream ss;
  // kSolutionSourceCleanup - which is not a solution source, but used to
  // force the last logging line to be printed - ends the key.  The fork's
  // kSolutionSourceBilevelUser sits after it on purpose: its letter belongs
  // to a user heuristic, not to the solver, so the key does not list it.
  const int last_enum = kSolutionSourceCleanup;
  // Set the index of the last solution source to be printed in each
  // line of the key. Four or five can be printed, depending on the
  // lengths of the solution source strings in that line.
  //
  // GENERATED, not written out: upstream's {4, 9, 14, last_enum} put every
  // source past the 14th on one line, so each letter the fork adds made that
  // line longer -- with G/O/A/D it ran to four times the width of the others.
  std::vector<int> limits;
  for (int k = 4; k < last_enum; k += 5) limits.push_back(k);
  if (limits.empty() || limits.back() != last_enum) limits.push_back(last_enum);
  assert(limits.size() >= 2 && last_enum > limits[limits.size() - 2]);

  ss.str(std::string());
  for (int k = 0; k < limits[0]; k++) {
    if (k == 0) {
      ss << "\nSrc: ";
    } else {
      ss << "; ";
    }
    ss << solutionSourceToString(k) << " => "
       << solutionSourceToString(k, false);
  }
  highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
               "%s;\n", ss.str().c_str());
  int to_line = limits.size() - 1;
  for (int line = 0; line < to_line; line++) {
    ss.str(std::string());
    for (int k = limits[line]; k < limits[line + 1]; k++) {
      if (k == limits[line]) {
        ss << "     ";
      } else {
        ss << "; ";
      }
      ss << solutionSourceToString(k) << " => "
         << solutionSourceToString(k, false);
    }
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "%s%s\n", ss.str().c_str(), line < to_line - 1 ? ";" : "");
  }
}

// The terminal footer's tree snapshot (and BEERS_BNB_PLOT's data point), four
// times a second, whether or not a table row prints: between rows it is what
// shows the search moving.  Called from printDisplayLine and, so that a long
// dive does not freeze it, after every node the serial search evaluates --
// `unflushed_nodes` is that search's count not yet added to num_nodes.
// Cheap when not due: a timer read and a comparison.
void HighsMipSolverData::publishTreeSnapshot(const int solution_source,
                                             const int64_t unflushed_nodes) {
  if (mipsolver.submip || root_eval_active_ ||
      mipsolver.options_mip_->timeless_log ||
      !mipsolver.model_->bilevel_.from_bilevel_driver())
    return;
  const double now = mipsolver.timer_.read();
  if (now - last_footer_time_ < 0.25 &&
      solution_source == kSolutionSourceNone)
    return;
  if (!beers::util::log_tree_view()) return;
  {
    last_footer_time_ = now;
    const int64_t shown_nodes = num_nodes + unflushed_nodes;
    double flb, fub;
    const double fgap = 1e2 * limitsToGap(lower_bound, upper_bound, flb, fub);
    char gap_s[32];
    if (fgap >= 9999.)
      std::snprintf(gap_s, sizeof(gap_s), "gap large");
    else
      std::snprintf(gap_s, sizeof(gap_s), "gap %.2f%%", fgap);
    // What a reader wants at a glance first: incumbent, bound, gap (the
    // clocks are the footer's own), then how far the tree has come.
    const int sense = (int)mipsolver.orig_model_->sense_;
    const std::string inc_s =
        upper_bound != kHighsInf
            ? highsFormatToString("incumbent %.10g", sense * fub) +
                  (has_follower_obj_
                       ? highsFormatToString(" \u00b7 follower %.10g",
                                             follower_obj_)
                       : std::string())
            : std::string("no incumbent");
    char b[240] = "";
    if (beers::util::log_tree_view()) {
      // The tree view's table carries the figures: the footer keeps only
      // the stage and its clocks.
    } else
      std::snprintf(b, sizeof(b),
                    "%s \u00b7 bound %.10g \u00b7 %s \u00b7 %s nodes",
                    inc_s.c_str(), sense * flb, gap_s,
                    convertToPrintString(shown_nodes).data());
    beers::util::log_footer_detail(b);
    // The source letter marks the incumbent's step on the chart and its row
    // in the chart's table -- only for a STRICT improvement: HiGHS also
    // reports solutions that merely tie the incumbent.
    // "Strict" beyond round-off: a tie can come back smaller in the last
    // digits, below what the table shows (1e-9 relative).
    const bool improving =
        solution_source != kSolutionSourceNone &&
        (last_plot_ub_ == kHighsInf ||
         upper_bound <
             last_plot_ub_ - 1e-9 * std::max(1.0, std::fabs(last_plot_ub_)));
    if (improving) last_plot_ub_ = upper_bound;
    const std::string src_s =
        improving ? solutionSourceToString(solution_source) : std::string();
    const size_t src_at = src_s.find_first_not_of(' ');
    beers::util::log_plot_point(
        sense * flb, sense * fub, upper_bound != kHighsInf, fgap,
        (long long)shown_nodes,
        src_at == std::string::npos ? '\0' : src_s[src_at],
        src_at == std::string::npos
            ? std::string()
            : solutionSourceToString(solution_source, false),
        // Under the async tree the open nodes live in the workers' queues:
        // the driver's pause sets the count, as for the tree table.
        (long long)(display_open_nodes_override_ >= 0
                        ? display_open_nodes_override_
                        : nodequeue.numActiveNodes()));
  }
}

void HighsMipSolverData::printDisplayLine(const int solution_source) {
  // MIP logging method
  //
  // Note that if the original problem is a maximization, the cost
  // coefficients are negated so that the MIP solver only solves a
  // minimization. Hence, in preparing to print the display line, the
  // dual bound (lb) is always less than the primal bound (ub). When
  // printed, the sense of the optimization is applied so that the
  // values printed correspond to the original objective.

  // No point in computing all the logging values if logging is off
  bool output_flag = *mipsolver.options_mip_->log_options.output_flag;
  if (!output_flag) return;

  bool timeless_log = mipsolver.options_mip_->timeless_log;
  disptime = timeless_log ? disptime + 1 : mipsolver.timer_.read();
  publishTreeSnapshot(solution_source, 0);
  if (solution_source == kSolutionSourceNone &&
      disptime - last_disptime <
          mipsolver.options_mip_->mip_min_logging_interval)
    return;
  // Bilevel (EITHER shape -- complementarity pairs, or the binarized
  // exact-SD form that has none): the root phase is reported as plain
  // sentences instead (root relaxation / cut separation, printed from
  // evaluateRootNode), so the B&B table starts only after the end-of-root
  // heuristics query -- during root evaluation the tree columns carry no
  // information (0 nodes, static bounds). Plain MIP output is unchanged.
  // Placed AFTER the min-interval gate so the MIP-logging callback below
  // keeps its stock cadence: monitoring must not go dark for the whole root
  // phase just because the table row is suppressed.
  if (root_eval_active_ && mipsolver.model_->bilevel_.from_bilevel_driver()) {
    mipsolver.callback_->clearHighsCallbackOutput();
    const bool interrupt = interruptFromCallbackWithData(
        kCallbackMipLogging, mipsolver.solution_objective_, "MIP logging");
    assert(!interrupt);
    return;
  }
  // Consumed only by a line that is actually PRINTED.  While this sat above
  // the root suppression, every suppressed root-phase call reset the clock,
  // so the first tree line -- the node-0 row, which carries no solution
  // source and is therefore interval-gated -- was throttled away: 2AP05-21
  // opened its table at node 920.
  last_disptime = disptime;
  std::string time_string =
      timeless_log ? "" : highsFormatToString(" %7.1fs", disptime);

  // Bilevel: an extra table section reporting complementarity violation of the
  // current relaxation point (only when the model carries complementarity
  // pairs, so plain MIP output is unchanged).
  const bool has_compl =
      !mipsolver.model_->bilevel_.pairs.empty() ||
      !mipsolver.model_->bilevel_.row_pairs.empty();
  const std::string compl_hdr0 = has_compl ? "  Complementarity |" : "";
  // The tree view's table replaces this one while it records (every log
  // but -V's, from the Branch-and-bound handover on): pinned and live on a
  // terminal, printed final at the report.  Gated on the recording itself,
  // not on the mode: a solve that never reaches the handover (an early
  // limit, a timeless log) keeps this table rather than losing both.
  const bool plot_view = beers::util::log_tree_recording() &&
                         !mipsolver.submip &&
                         mipsolver.model_->bilevel_.from_bilevel_driver();
  const std::string compl_hdr1 = has_compl ? "  #Viol   MaxViol |" : "";

  if (num_disp_lines % 20 == 0 && !plot_view) {
    // The "Src:" legend is verbose reference material; show it only under -V.
    if (num_disp_lines == 0 &&
        beers::util::beers_env_on("BEERS_VERBOSE", false))
      printSolutionSourceKey();
    std::string work_string0 = timeless_log ? "   Work" : "      Work      ";
    std::string work_string1 = timeless_log ? "LpIters" : "LpIters     Time";
    const std::string hdr0 = highsFormatToString(
        "        Nodes      |    B&B Tree     |            Objective Bounds              |  Dynamic Constraints |%s %s",
        compl_hdr0.c_str(), work_string0.c_str());
    const std::string hdr1 = highsFormatToString(
        "Src  Proc. InQueue |  Leaves   Expl. | BestBound       BestSol              Gap |   Cuts   InLp Confl. |%s %s",
        compl_hdr1.c_str(), work_string1.c_str());
    // The first header of a bilevel run sits right under the
    // Branch-and-bound title, as every block's rows do under theirs.
    const bool under_title =
        num_disp_lines == 0 && mipsolver.model_->bilevel_.from_bilevel_driver();
    // On a terminal: the group line dimmed and the '|' borders as dim thin
    // rules, so the column names are what the eye reads.  Same columns,
    // same widths ("│" is one column); piped output keeps the ASCII form.
    const bool styled_hdr = beers::util::log_styled() &&
                            mipsolver.model_->bilevel_.from_bilevel_driver();
    auto rules = [](const std::string& h, bool dim_rule) {
      std::string out;
      for (char c : h)
        out += c != '|'  ? std::string(1, c)
               : dim_rule ? beers::util::log_dim("\u2502")
                          : std::string("\u2502");
      return out;
    };
    const std::string h0 =
        styled_hdr ? beers::util::log_dim(rules(hdr0, false)) : hdr0;
    const std::string h1 = styled_hdr ? rules(hdr1, true) : hdr1;
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "%s%s\n%s\n\n", under_title ? "" : "\n", h0.c_str(),
                 h1.c_str());

    //"   %7s | %10s | %10s | %10s | %10s | %-15s | %-15s | %7s | %7s "
    //"| %8s | %8s\n",
    //"time", "open nodes", "nodes", "leaves", "lpiters", "dual bound",
    //"primal bound", "cutpool", "confl.", "gap", "explored");
  }

  ++num_disp_lines;

  // Complementarity violation of the current relaxation point: for each pair
  // the residual is min(|a|, |b|) -- column pairs use the two column values,
  // row pairs use (row slack to the active bound, dual value) -- matching the
  // leaf-feasibility / branching test. #Viol counts pairs above feastol.
  std::string compl_val;
  if (has_compl) {
    const std::vector<double>& sol =
        getLp().colValues();
    char buf[64];
    if (sol.empty()) {
      std::snprintf(buf, sizeof(buf), " %6s %9s", "-", "-");
    } else {
      HighsInt num_viol = 0;
      double max_viol = 0.0;
      complementarityFeasible(sol, &num_viol, &max_viol);
      std::snprintf(buf, sizeof(buf), " %6" HIGHSINT_FORMAT " %9.2e", num_viol,
                    max_viol);
    }
    compl_val = buf;
  }

  auto print_nodes = convertToPrintString(num_nodes);
  auto queue_nodes = convertToPrintString(
      display_open_nodes_override_ >= 0 ? display_open_nodes_override_
                                        : nodequeue.numActiveNodes());
  auto print_leaves = convertToPrintString(num_leaves - num_leaves_before_run);

  double explored = 100 * double(pruned_treeweight);

  double lb;
  double ub;
  double gap = limitsToGap(lower_bound, upper_bound, lb, ub);
  gap *= 1e2;
  if (mipsolver.options_mip_->objective_bound < ub)
    ub = mipsolver.options_mip_->objective_bound;

  auto print_lp_iters = convertToPrintString(total_lp_iterations);

  // On an interactive terminal, bilevel runs only (log_bold is a no-op when
  // piped, so logs are byte-identical): a row that brings a new incumbent
  // shows its source letter and BestSol in bold.  Fields are padded BEFORE
  // they are wrapped, so the columns stay aligned.
  namespace lgc = beers::util;
  const bool styled =
      lgc::log_styled() && mipsolver.model_->bilevel_.from_bilevel_driver();
  // A row brings an incumbent when it has a source letter; the closing row
  // is printed with a source whose letter is blank.
  const std::string src_letter = solutionSourceToString(solution_source);
  const bool new_incumbent =
      src_letter.find_first_not_of(' ') != std::string::npos;
  auto field = [](const char* v, int w) {
    return highsFormatToString("%-*s", w, v);
  };
  auto src_field = [&]() {
    return styled && new_incumbent ? lgc::log_bold(src_letter) : src_letter;
  };
  auto ub_field = [&](const char* v) {
    const std::string f = field(v, 15);
    return styled && new_incumbent ? lgc::log_bold(f) : f;
  };
  HighsInt dynamic_constraints_in_lp =
      getLp().numRows() > 0 ? getLp().numRows() - getLp().getNumModelRows() : 0;
  // The diagnostic columns (Cuts .. LpIters) as one field, dimmed on a
  // terminal: the progress columns are what the eye should land on, and
  // nothing is dropped.  Same text as the plain format, so the columns stay
  // where they were.
  std::string diag = highsFormatToString(
      "%6" HIGHSINT_FORMAT " %6" HIGHSINT_FORMAT " %6" HIGHSINT_FORMAT "%s   %7s",
      getCutPool().getNumCuts(), dynamic_constraints_in_lp,
      getConflictPool().getNumConflicts(), compl_val.c_str(),
      print_lp_iters.data());
  if (styled) diag = lgc::log_dim(diag);
  if (plot_view) {
    // Nothing to print: every incumbent is a row of the chart's own table
    // (the final one, with all of them, stays in the scrollback).
  } else {
    if (upper_bound != kHighsInf) {
      std::array<char, 22> gap_string = {};
      if (gap >= 9999.)
        std::strcpy(gap_string.data(), "Large");
      else
        std::snprintf(gap_string.data(), gap_string.size(), "%.2f%%", gap);

      std::array<char, 22> ub_string;
      if (mipsolver.options_mip_->objective_bound < ub) {
        ub_string =
            convertToPrintString((int)mipsolver.orig_model_->sense_ * ub, "*");
      } else
        ub_string = convertToPrintString((int)mipsolver.orig_model_->sense_ * ub);

      auto lb_string =
          convertToPrintString((int)mipsolver.orig_model_->sense_ * lb);

      highsLogUser(
          mipsolver.options_mip_->log_options, HighsLogType::kInfo,
          // clang-format off
                   " %s %7s %7s   %7s %6.2f%%   %-15s %s %8s   %s%s\n",
          // clang-format on
          src_field().c_str(), print_nodes.data(),
          queue_nodes.data(), print_leaves.data(), explored, lb_string.data(),
          ub_field(ub_string.data()).c_str(), gap_string.data(), diag.c_str(),
          time_string.c_str());
    } else {
      std::array<char, 22> ub_string;
      if (mipsolver.options_mip_->objective_bound < ub) {
        ub_string =
            convertToPrintString((int)mipsolver.orig_model_->sense_ * ub, "*");
      } else
        ub_string = convertToPrintString((int)mipsolver.orig_model_->sense_ * ub);

      auto lb_string =
          convertToPrintString((int)mipsolver.orig_model_->sense_ * lb);

      highsLogUser(
          mipsolver.options_mip_->log_options, HighsLogType::kInfo,
          // clang-format off
          " %s %7s %7s   %7s %6.2f%%   %-15s %-15s %8.2f   %s%s\n",
          // clang-format on
          src_field().c_str(), print_nodes.data(),
          queue_nodes.data(), print_leaves.data(), explored, lb_string.data(),
          ub_string.data(), gap, diag.c_str(), time_string.c_str());
    }
  }
  // Check that limitsToBounds yields the same values for the
  // dual_bound, primal_bound (modulo optimization sense) and
  // mip_rel_gap
  double dual_bound;
  double primal_bound;
  double mip_rel_gap;
  limitsToBounds(dual_bound, primal_bound, mip_rel_gap);
  mip_rel_gap *= 1e2;
  assert(dual_bound == (int)mipsolver.orig_model_->sense_ * lb);
  assert(primal_bound == (int)mipsolver.orig_model_->sense_ * ub);
  assert(gap == mip_rel_gap);

  // Possibly interrupt from MIP logging callback
  mipsolver.callback_->clearHighsCallbackOutput();
  const bool interrupt = interruptFromCallbackWithData(
      kCallbackMipLogging, mipsolver.solution_objective_, "MIP logging");
  assert(!interrupt);
}

bool HighsMipSolverData::rootSeparationRound(
    HighsMipWorker& worker, HighsSeparation& sepa, HighsInt& ncuts,
    HighsLpRelaxation::Status& status) {
  int64_t tmpLpIters = -getLp().getNumLpIterations();
  const double _sep_t0 = mipsolver.timer_.read();
  ncuts = sepa.separationRound(getDomain(), status);
  root_sep_time_ += mipsolver.timer_.read() - _sep_t0;
  tmpLpIters += getLp().getNumLpIterations();
  avgrootlpiters = getLp().getAvgSolveIters();
  total_lp_iterations += tmpLpIters;
  sepa_lp_iterations += tmpLpIters;

  status = evaluateRootLp(worker);
  if (status == HighsLpRelaxation::Status::kInfeasible) return true;

  const std::vector<double>& solvals =
      getLp().colValues();

  if (mipsolver.submip || incumbent.empty()) {
    heuristics.randomizedRounding(worker, solvals);
    if (mipsolver.options_mip_->mip_heuristic_run_shifting)
      heuristics.shifting(worker, solvals);
    heuristics.flushStatistics(mipsolver, worker);
    // External heuristics on the round's re-solved LP point, mirroring the
    // native per-round rounding/shifting above: fired only while no
    // incumbent exists -- the gate is the throttle, there is no cadence.
    if (!mipsolver.submip && incumbent.empty())
      queryExternalSolution(mipsolver.solution_objective_,
                            kExternalMipSolutionQueryOriginRootSepaRound);
    status = evaluateRootLp(worker);
    if (status == HighsLpRelaxation::Status::kInfeasible) return true;
  }

  return false;
}

HighsLpRelaxation::Status HighsMipSolverData::evaluateRootLp(
    HighsMipWorker& worker) {
  // Accumulate wall time of the whole root LP-evaluation phase on every return
  // path (for the [root-timing] block). The compl redcost/probe calls made
  // within are tracked separately and subtracted at display time.
  struct LpTimeAccum {
    HighsTimer& t;
    double& acc;
    double t0;
    ~LpTimeAccum() { acc += t.read() - t0; }
  } _lp_accum{mipsolver.timer_, root_lp_time_, mipsolver.timer_.read()};
  // Mark the region root_lp_time_ covers, so the probe / redcost passes that
  // run from inside it can be told from the ones that do not (see the
  // *_in_lp_ members).
  struct RootLpEvalScope {
    int& depth;
    explicit RootLpEvalScope(int& d) : depth(d) { ++depth; }
    ~RootLpEvalScope() { --depth; }
  } _root_lp_scope{in_root_lp_eval_};
  do {
    getDomain().propagate();

    if (globalOrbits && !getDomain().infeasible())
      globalOrbits->orbitalFixing(getDomain());

    if (getDomain().infeasible()) {
      updateLowerBound(std::min(kHighsInf, upper_bound));
      pruned_treeweight = 1.0;
      num_nodes += 1;
      num_leaves += 1;
      return HighsLpRelaxation::Status::kInfeasible;
    }

    bool lpBoundsChanged = false;
    if (!getDomain().getChangedCols().empty()) {
      lpBoundsChanged = true;
      removeFixedIndices();
      getLp().flushDomain(getDomain());
    }

    bool lpWasSolved = false;
    HighsLpRelaxation::Status status;
    if (lpBoundsChanged ||
        getLp().currentLpStatus() == LpStatus::kNotSolved) {
      int64_t lpIters = -getLp().getNumLpIterations();
      status = getLp().resolveLp(&getDomain());
      lpIters += getLp().getNumLpIterations();
      total_lp_iterations += lpIters;
      avgrootlpiters = getLp().getAvgSolveIters();
      lpWasSolved = true;

      // The LP keeps some free sides that the domain bounds
      // (HighsLpRelaxation::keepModelFreeSides).  An unbounded answer of
      // that looser LP is checked once with the domain's bounds before a
      // status is claimed; the relaxation keeps the domain's bounds from
      // then on.
      if (status == HighsLpRelaxation::Status::kUnbounded &&
          getLp().passDomainBoundsExactly(getDomain())) {
        int64_t lpIters2 = -getLp().getNumLpIterations();
        status = getLp().resolveLp(&getDomain());
        lpIters2 += getLp().getNumLpIterations();
        total_lp_iterations += lpIters2;
        highsLogUser(mipsolver.options_mip_->log_options,
                     HighsLogType::kInfo,
                     "[lp-free-sides] root LP unbounded with free sides kept; "
                     "with the domain's bounds: %s\n",
                     status == HighsLpRelaxation::Status::kUnbounded
                         ? "unbounded"
                         : "bounded");
      }
      if (status == HighsLpRelaxation::Status::kUnbounded) {
        if (mipsolver.solution_.empty())
          mipsolver.modelstatus_ = HighsModelStatus::kUnboundedOrInfeasible;
        else
          mipsolver.modelstatus_ = HighsModelStatus::kUnbounded;

        pruned_treeweight = 1.0;
        num_nodes += 1;
        num_leaves += 1;
        return status;
      }

      if (status == HighsLpRelaxation::Status::kOptimal &&
          getLp().getFractionalIntegers().empty() &&
          addIncumbent(getLp().colValues(),
                       getLp().getObjective(), kSolutionSourceEvaluateNode)) {
        mipsolver.modelstatus_ = HighsModelStatus::kOptimal;
        updateLowerBound(upper_bound);
        pruned_treeweight = 1.0;
        num_nodes += 1;
        num_leaves += 1;
        return HighsLpRelaxation::Status::kInfeasible;
      }

      if (status == HighsLpRelaxation::Status::kOptimal &&
          mipsolver.options_mip_->mip_heuristic_run_zi_round)
        heuristics.ziRound(worker,
                           getLp().colValues());

    } else
      status = getLp().getStatus();

    if (status == HighsLpRelaxation::Status::kInfeasible) {
      updateLowerBound(std::min(kHighsInf, upper_bound));
      pruned_treeweight = 1.0;
      num_nodes += 1;
      num_leaves += 1;
      return status;
    }

    if (getLp().unscaledDualFeasible(getLp().getStatus())) {
      updateLowerBound(std::max(getLp().getObjective(), lower_bound));

      if (lpWasSolved) {
        redcostfixing.addRootRedcost(
            mipsolver, getLp().colDuals(),
            getLp().getObjective());
        {
          const double _rc_t0 = mipsolver.timer_.read();
          complementarityAddRootRedcost(getLp());
          compl_redcost_time_ += mipsolver.timer_.read() - _rc_t0;
          if (in_root_lp_eval_ > 0)
            compl_redcost_time_in_lp_ += mipsolver.timer_.read() - _rc_t0;
        }
        complementarityProbeSeedLp(getLp());
        if (upper_limit != kHighsInf) {
          redcostfixing.propagateRootRedcost(mipsolver);
          {
            const double _rc_t0 = mipsolver.timer_.read();
            complementarityPropagateRootRedcost();
            compl_redcost_time_ += mipsolver.timer_.read() - _rc_t0;
            if (in_root_lp_eval_ > 0)
              compl_redcost_time_in_lp_ += mipsolver.timer_.read() - _rc_t0;
          }
          // Same root-closed guard as in addIncumbent: the `lower_bound >
          // optimality_limit` prune below is the very next statement, so
          // probing here can only produce fixings for a tree that is about to
          // be discarded.  (measurements: docs/compl_probe.md)
          if (!getDomain().infeasible() && lower_bound <= optimality_limit)
            complementarityRootProbe(&getLp());
        }
      }
    }

    if (lower_bound > optimality_limit) {
      pruned_treeweight = 1.0;
      num_nodes += 1;
      num_leaves += 1;
      return HighsLpRelaxation::Status::kInfeasible;
    }

    if (getDomain().getChangedCols().empty()) return status;
  } while (true);
}

static void clockOff(HighsProfiling* profiling) {
  if (!profiling->mip_) return;
  if (profiling->isSubMip()) return;
  // Make sure that exactly one of the following clocks is running
  const int clock0_running =
      profiling->running(kMipClockEvaluateRootNode0) ? 1 : 0;
  const int clock1_running =
      profiling->running(kMipClockEvaluateRootNode1) ? 1 : 0;
  const int clock2_running =
      profiling->running(kMipClockEvaluateRootNode2) ? 1 : 0;
  const bool one_running = clock0_running + clock1_running + clock2_running;
  if (!one_running)
    printf("HighsMipSolverData::clockOff Clocks running are (%d; %d; %d)\n",
           clock0_running, clock1_running, clock2_running);
  assert(one_running);
  if (clock0_running) profiling->stop(kMipClockEvaluateRootNode0);
  if (clock1_running) profiling->stop(kMipClockEvaluateRootNode1);
  if (clock2_running) profiling->stop(kMipClockEvaluateRootNode2);
}

// The root heuristics pass of evaluateRootNode: root reduced-cost fixing,
// RENS and the feasibility pump, each followed by a re-solve of the root LP
// and -- when global bounds moved -- one more separation round.  It was
// written as a `do { ... } while (false)` whose `break`s are early exits from
// the pass, so those become `return false` (carry on with the root
// evaluation) and the infeasible/limit exits become `return true` (the caller
// must stop the root clock and return).
bool HighsMipSolverData::runRootHeuristicsPass(
    HighsMipWorker& worker, HighsSeparation& sepa, HighsProfiling* profiling,
    HighsLpRelaxation::Status& status, HighsInt& nseparounds) {
  if (rootlpsol.empty()) return false;
  // Complementarity RINS (bilevel_clns, RootPrimal.cpp)
  if (runComplementarityLnsLadder(worker)) return true;
  if (upper_limit != kHighsInf && !moreHeuristicsAllowed()) return false;

  if (mipsolver.options_mip_->mip_heuristic_run_root_reduced_cost) {
    profiling->start(kMipClockRootHeuristicsReducedCost);
    heuristics.rootReducedCost(worker);
    profiling->stop(kMipClockRootHeuristicsReducedCost);
    heuristics.flushStatistics(mipsolver, worker);
  }

  if (checkLimits()) return true;

  // if there are new global bound changes we re-evaluate the LP and do one
  // more separation round
  bool separate = !getDomain().getChangedCols().empty();
  profiling->start(kMipClockEvaluateRootLp);
  status = evaluateRootLp(worker);
  profiling->stop(kMipClockEvaluateRootLp);
  if (status == HighsLpRelaxation::Status::kInfeasible)
    return true;
  if (separate && getLp().scaledOptimal(status)) {
    HighsInt ncuts;
    profiling->start(kMipClockRootSeparationRound1);
    const bool root_separation_round_result =
        rootSeparationRound(worker, sepa, ncuts, status);
    profiling->stop(kMipClockRootSeparationRound1);
    if (root_separation_round_result) return true;
    ++nseparounds;
    printDisplayLine();
  }

  if (upper_limit != kHighsInf && !moreHeuristicsAllowed()) return false;

  if (checkLimits()) return true;
  if (mipsolver.options_mip_->mip_heuristic_run_rens) {
    profiling->start(kMipClockRootHeuristicsRens);
    heuristics.RENS(worker, rootlpsol);
    profiling->stop(kMipClockRootHeuristicsRens);
    heuristics.flushStatistics(mipsolver, worker);
  }

  if (checkLimits()) return true;
  // if there are new global bound changes we re-evaluate the LP and do one
  // more separation round
  separate = !getDomain().getChangedCols().empty();
  profiling->start(kMipClockEvaluateRootLp);
  status = evaluateRootLp(worker);
  profiling->stop(kMipClockEvaluateRootLp);
  if (status == HighsLpRelaxation::Status::kInfeasible)
    return true;
  if (separate && getLp().scaledOptimal(status)) {
    HighsInt ncuts;
    profiling->start(kMipClockRootSeparationRound2);
    const bool root_separation_round_result =
        rootSeparationRound(worker, sepa, ncuts, status);
    profiling->stop(kMipClockRootSeparationRound2);
    if (root_separation_round_result) return true;
    ++nseparounds;

    printDisplayLine();
    // Possibly query existence of an external solution
    if (!mipsolver.submip)
      mipsolver.mipdata_->queryExternalSolution(
          mipsolver.solution_objective_,
          kExternalMipSolutionQueryOriginEvaluateRootNode3);
  }

  if (upper_limit != kHighsInf || mipsolver.submip) return false;

  if (checkLimits()) return true;
  profiling->start(kMipClockRootFeasibilityPump);
  heuristics.feasibilityPump(worker);
  profiling->stop(kMipClockRootFeasibilityPump);
  heuristics.flushStatistics(mipsolver, worker);

  if (checkLimits()) return true;
  profiling->start(kMipClockEvaluateRootLp);
  status = evaluateRootLp(worker);
  profiling->stop(kMipClockEvaluateRootLp);
  if (status == HighsLpRelaxation::Status::kInfeasible)
    return true;
  return false;
}

// One round of the root separation loop of evaluateRootNode.  The loop
// condition, the surrounding kMipClockRootSeparation clock and the two exits
// that cannot cross a function boundary stay with the caller: this returns
// kContinue for a normal round, kBreak where the inline body used to `break`,
// and kReturn where it used to stop the separation clock and leave the root
// evaluation.  Every local below is an alias into the per-pass loop state, so
// the body is unchanged from when it was inline.
HighsMipSolverData::RootSepaStep HighsMipSolverData::rootSeparationLoopStep(
    HighsMipWorker& worker, HighsSeparation& sepa,
    highs::parallel::TaskGroup& tg, HighsProfiling* profiling,
    HighsLpRelaxation::Status& status, RootSepaLoop& loop,
    HighsInt maxSepaRounds, bool hasSdTemplate,
    bool compute_analytic_centre) {
  HighsInt& stall = loop.stall;
  HighsInt& bound_stall = loop.bound_stall;
  double& smoothprogress = loop.smoothprogress;
  HighsInt& nseparounds = loop.nseparounds;
  std::vector<double>& avgdirection = loop.avgdirection;
  std::vector<double>& curdirection = loop.curdirection;

  printDisplayLine();

  if (checkLimits()) {
    return RootSepaStep::kReturn;
  }

  if (nseparounds == maxSepaRounds) return RootSepaStep::kBreak;

  removeFixedIndices();

  if (!mipsolver.submip && restartAllowed() &&
      mipsolver.options_mip_->presolve != kHighsOffString) {
    // Early separation exit to go restart -- pointless (and wasteful of
    // cut rounds) when the restart below is disabled, hence the gate.
    double fixingRate = percentageInactiveIntegers();
    if (fixingRate >= 10.0) {
      stall = -1;
      return RootSepaStep::kBreak;
    }
  }

  ++nseparounds;

  HighsInt ncuts;

  const HighsInt pool_cuts_before_round = getCutPool().getNumCuts();
  profiling->start(kMipClockRootSeparationRound);
  const bool root_separation_round_result =
      rootSeparationRound(worker, sepa, ncuts, status);
  profiling->stop(kMipClockRootSeparationRound);
  if (root_separation_round_result) {
    return RootSepaStep::kReturn;
  }
  // Round-exit for template-only rounds: when the SD template is the SOLE
  // reason this loop is running (no fractional integers, no flag-enabled
  // complementarity root cuts) and the round added no CUT, exit instead
  // of spending the stall allowance.  The check is on cut-pool growth,
  // not on rootSeparationRound's ncuts, which also counts propagation
  // bound changes -- the root redcost fixpoint yields those every round
  // on some instances (xuLarge) and would keep an SD-slack loop spinning.
  // Node separation is unaffected: a root-slack template still separates
  // in the tree (hp1/K5030 win via node cuts with zero root cuts), and
  // default mode never entered this loop at all, so exiting early only
  // converges to default behavior.
  if (hasSdTemplate && getCutPool().getNumCuts() == pool_cuts_before_round &&
      getLp().getFractionalIntegers().empty() &&
      !hasViolatedComplementarityPairs())
    return RootSepaStep::kBreak;
  if (nseparounds >= 5 && !mipsolver.submip && !analyticCenterComputed &&
      compute_analytic_centre) {
    if (checkLimits()) {
      return RootSepaStep::kReturn;
    }
    profiling->start(kMipClockRootSeparationFinishAnalyticCentreComputation);
    finishAnalyticCenterComputation(tg);
    profiling->stop(kMipClockRootSeparationFinishAnalyticCentreComputation);

    profiling->start(kMipClockRootSeparationCentralRounding);
    heuristics.centralRounding(worker);
    profiling->stop(kMipClockRootSeparationCentralRounding);

    heuristics.flushStatistics(mipsolver, worker);

    if (checkLimits()) {
      return RootSepaStep::kReturn;
    }
    profiling->start(kMipClockRootSeparationEvaluateRootLp);
    status = evaluateRootLp(worker);
    profiling->stop(kMipClockRootSeparationEvaluateRootLp);
    if (status == HighsLpRelaxation::Status::kInfeasible) {
      return RootSepaStep::kReturn;
    }
  }

  HighsCDouble sqrnorm = 0.0;
  const auto& solvals = getLp().getSolution().col_value;

  for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
    curdirection[i] = firstlpsol[i] - solvals[i];

    // if (mip.integrality_[i] == 2 && lp.getObjective() > firstobj &&
    //    std::abs(curdirection[i]) > 1e-6)
    //  pseudocost.addObservation(i, -curdirection[i],
    //                            lp.getObjective() - firstobj);

    sqrnorm += curdirection[i] * curdirection[i];
  }
#if 1
  double scale = double(1.0 / sqrt(sqrnorm));
  sqrnorm = 0.0;
  HighsCDouble dotproduct = 0.0;
  for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
    avgdirection[i] =
        (scale * curdirection[i] - avgdirection[i]) / nseparounds;
    sqrnorm += avgdirection[i] * avgdirection[i];
    dotproduct += avgdirection[i] * curdirection[i];
  }
#endif

  double progress = double(dotproduct / sqrt(sqrnorm));

  if (nseparounds == 1) {
    smoothprogress = progress;
  } else {
    double alpha = 1.0 / 3.0;
    double nextprogress = (1.0 - alpha) * smoothprogress + alpha * progress;

    if (nextprogress < smoothprogress * 1.01 &&
        (getLp().getObjective() - firstlpsolobj) <=
            (rootlpsolobj - firstlpsolobj) * 1.001)
      ++stall;
    else {
      stall = 0;
    }
    smoothprogress = nextprogress;
  }

  // Bound-based tailing-off exit for the COMPLEMENTARITY root-cut
  // configuration: k = 5 consecutive rounds without LP OBJECTIVE improvement end root
  // separation, regardless of whether separators still produce cuts.
  // The stock stall test above requires the smoothed DIRECTION progress
  // to stagnate as well, and a loop whose cuts keep displacing the
  // vertex without lifting the bound resets it every round -- on
  // xuLarge under -C root that ran 34-60 rounds with the bound frozen
  // bit-for-bit from round 1 (76s over 23 instances for zero tree
  // change).  Objective-stagnation ALONE being sufficient is standard
  // practice (SCIP separating/maxstallroundsroot, default 1; the classic
  // Padberg-Rinaldi tailing-off rule); k = 5 is deliberately more
  // patient than SCIP because ncuts here also counts propagation bound
  // changes and the SD-template rounds deliver their content late on
  // some families.
  //
  // SCOPE: armed only under the root cut lane flag (-C root /
  // both) -- the configuration the win was measured in.  Everything
  // else (the native separators on integer-carrying models, the
  // SD-template fallback rounds) keeps the stock exit criteria
  // unchanged.  Measured on the curated 434 at defaults no instance
  // even reaches 6 rounds, so this gate changes nothing there today;
  // it guarantees the default path stays stock-identical by
  // construction rather than empirically.
  // 13-15 % faster, 0 flips.
  constexpr HighsInt bound_stall_k = 5;
  // A clamped or quasi-infinite LP objective carries no improvement
  // signal: on biella1_0_100 the root objective sits pinned at 1e+10 for
  // the whole separation phase while the loop's real payoff (propagation
  // and conflict content that close the root at ONE node) never touches
  // it -- counting those rounds as stalled turned an 8.5s solve into a
  // timeout.  Leave the counter untouched there: neither progress nor
  // stagnation is observable.
  const double bound_improve_tol =
      1e-6 * std::max(1.0, std::fabs(getLp().getObjective()));
  if (std::fabs(getLp().getObjective()) >= 1e9 ||
      std::fabs(rootlpsolobj) >= 1e9)
    ;  // no signal
  else if (getLp().getObjective() > rootlpsolobj + bound_improve_tol)
    bound_stall = 0;
  else
    ++bound_stall;

  // BEERS_SEP_TRACE: one line per root separation round (diagnostic only).
  static const bool sep_trace = std::getenv("BEERS_SEP_TRACE") != nullptr;
  if (sep_trace)
    fprintf(stderr,
            "[sep] round=%d obj=%.9g prev=%.9g ncuts=%d stall=%d bound_stall=%d "
            "lpcuts=%d t=%.2f\n",
            (int)nseparounds, getLp().getObjective(), rootlpsolobj, (int)ncuts,
            (int)stall, (int)bound_stall, (int)getLp().numRows(),
            mipsolver.timer_.read());

  rootlpsolobj = getLp().getObjective();
  getLp().setIterationLimit(std::max(10000, int(10 * avgrootlpiters)));
  if (ncuts == 0) return RootSepaStep::kBreak;
  // The root cut lane is a bilevel setting: a plain MIP keeps the stock
  // exit (its default is the driver's, root cuts on).
  if (mipsolver.model_->bilevel_.from_bilevel_driver() &&
      beers::core::compl_root_cuts_lane(*mipsolver.options_mip_) &&
      bound_stall >= bound_stall_k)
    return RootSepaStep::kBreak;

  // Possibly query existence of an external solution
  if (!mipsolver.submip)
    mipsolver.mipdata_->queryExternalSolution(
        mipsolver.solution_objective_,
        kExternalMipSolutionQueryOriginEvaluateRootNode1);
  return RootSepaStep::kContinue;
}

HighsMipSolverData::RootRestartOutcome HighsMipSolverData::performRootRestart(
    highs::parallel::TaskGroup& tg, HighsProfiling* profiling,
    double fixingRate, bool check_terminate) {
  tg.cancel();
  highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
               "\n%.1f%% inactive integer columns, restarting\n", fixingRate);
  tg.taskWait();
  profiling->start(kMipClockPerformRestart);
  performRestart();
  profiling->stop(kMipClockPerformRestart);
  if (check_terminate && mipsolver.terminate())
    return RootRestartOutcome::kReturnBare;
  ++numRestartsRoot;
  if (mipsolver.modelstatus_ == HighsModelStatus::kNotset)
    return RootRestartOutcome::kRestartLoop;
  return RootRestartOutcome::kReturnClockOff;
}

void HighsMipSolverData::evaluateRootNode(HighsMipWorker& worker) {
  // The analytic centre only feeds central rounding (a heuristic that cannot
  // produce complementarity-feasible points) and bound fixing; skip the IPM
  // solve entirely when complementarity pairs are present.
  const bool compute_analytic_centre =
      mipsolver.model_->bilevel_.pairs.empty() &&
      mipsolver.model_->bilevel_.row_pairs.empty();
  HighsInt maxSepaRounds = mipsolver.submip ? 5 : kHighsIInf;
  if (numRestarts == 0) {
    // For LP-LP bilevel (no integer vars, only complementarity pairs),
    // maxTreeSizeLog2 == 0 → 2*sqrt(0) == 0 → no root separation rounds.
    // Use the number of complementarity pairs to bound the tree size instead.
    const HighsInt effectiveLog2 =
        maxTreeSizeLog2 > 0
            ? maxTreeSizeLog2
            : (HighsInt)(mipsolver.model_->bilevel_.pairs.size() +
                         mipsolver.model_->bilevel_.row_pairs.size());
    maxSepaRounds =
        std::min(HighsInt(2 * std::sqrt(effectiveLog2)), maxSepaRounds);
  }
  std::unique_ptr<SymmetryDetectionData> symData;
  highs::parallel::TaskGroup tg;
  HighsProfiling* profiling = mipsolver.profiling_;
  // The root LP's re-solves carry the root route's hint for the whole root
  // evaluation, in-root restarts included (HighsLpRelaxation::
  // setBeersLpRootContext); the tree search's solves of the same LP do not.
  struct RootRouteScope {
    HighsMipSolverData& data;
    explicit RootRouteScope(HighsMipSolverData& d) : data(d) {
      data.getLp().setBeersLpRootContext(true);
    }
    ~RootRouteScope() { data.getLp().setBeersLpRootContext(false); }
  } root_route_scope(*this);
restart:
  profiling->start(kMipClockEvaluateRootNode0);

  // Sentence-style root logging (bilevel models with complementarity pairs,
  // matching the display suppression in printDisplayLine): the root LP and
  // the cut loop are reported as one sentence each instead of tree display
  // lines. Baselines are per root pass -- an in-root restart jumps back here
  // and re-takes them.
  const bool sentence_root_log =
      !mipsolver.submip && mipsolver.model_->bilevel_.from_bilevel_driver();
  const double sentence_sep_time0 = root_sep_time_;

  if (detectSymmetries) {
    profiling->start(kMipClockStartSymmetryDetection);
    startSymmetryDetection(tg, symData);
    profiling->stop(kMipClockStartSymmetryDetection);
  }
  if (compute_analytic_centre && !analyticCenterComputed) {
    if (profiling->mip_)
      highsLogUser(
          mipsolver.options_mip_->log_options, HighsLogType::kInfo,
          "MIP-Timing: %11.2g - starting analytic centre calculation\n",
          mipsolver.timer_.read());
    profiling->start(kMipClockStartAnalyticCentreComputation);
    startAnalyticCenterComputation(tg);
    profiling->stop(kMipClockStartAnalyticCentreComputation);
  }

  // (experiment) dual_simplex_cost_perturbation_multiplier 10.0 on the LP
  getLp().setIterationLimit();
  getLp().loadModel();
  // The LP keeps the model's free sides until the first restart only
  // (HighsLpRelaxation::keepModelFreeSides); a restart says how many
  // columns had them and how many have them now (none).
  if (numRestarts == 0) {
    lpFreeSideColsFirstRound_ = getLp().numFreeSideCols();
  } else if (!mipsolver.submip && (!mipsolver.model_->bilevel_.pairs.empty() ||
                                   !mipsolver.model_->bilevel_.row_pairs.empty())) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "[lp-free-sides] restart #%d: LP columns with a free side "
                 "kept: %d (first round: %d)\n",
                 (int)numRestarts, (int)getLp().numFreeSideCols(),
                 (int)lpFreeSideColsFirstRound_);
  }
  getDomain().clearChangedCols();
  getLp().setObjectiveLimit(upper_limit);

  updateLowerBound(std::max(lower_bound, getDomain().getObjectiveLowerBound()));

  printDisplayLine();

  // Possibly query existence of an external solution
  if (!mipsolver.submip)
    mipsolver.mipdata_->queryExternalSolution(
        mipsolver.solution_objective_,
        kExternalMipSolutionQueryOriginEvaluateRootNode0);

  // check if only root presolve is allowed
  if (firstrootbasis.valid)
    getLp().setBasis(firstrootbasis);
  else if (seedRootLpFromFirstLp()) {
    // basis installed; the warm solve skips LP presolve as the
    // firstrootbasis path does
  } else if (mipsolver.options_mip_->mip_root_presolve_only)
    getLp().setPresolve(false);
  else
    getLp().setPresolve(true);
  if (mipsolver.options_mip_->highs_debug_level)
    getLp().setOutput(mipsolver.options_mip_->output_flag);
  //  (debug) the LP's log_dev_level / log_file

  getLp().resetRootLpMethod();
  std::unique_ptr<beers::util::LiveRow> root_lp_live;
  if (sentence_root_log && !bnb_block_open_) {
    // Opens the Root block ahead of the root LP, so a long root solve shows
    // where the run is while it runs and is charged to the Root block, not
    // to the Single-level Reformulation block above it (which closes here:
    // its rows came from three sites, none of which knows it is over).
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "%s\n%s", beers::util::log_phase_close().c_str(),
                 beers::util::log_title("Root").c_str());
    beers::util::log_phase_begin();
    bnb_block_open_ = true;
    const HighsOptions& mo = *mipsolver.options_mip_;
    if (beers::util::live_rows_enabled() && mo.output_flag &&
        mo.log_to_console) {
      std::string what;
      // "Concurrent Dual Simplex and IPX" / "Dual Simplex".
      std::vector<std::string> ms{"Dual Simplex"};
      if (getLp().rootRaceWillArm()) {
        const std::vector<std::string> all = HighsLpRelaxation::rootLpMethods(
            mo, mo.threads > 0 ? mo.threads
                           : (HighsInt)highs::parallel::num_threads());
        ms.insert(ms.end(), all.begin() + 1, all.end());
      } else if (getLp().rootLpMethod() != "dual simplex") {
        ms[0] = getLp().rootLpMethod();
      }
      for (size_t k = 0; k < ms.size(); ++k)
        what += (k == 0 ? "" : k + 1 < ms.size() ? ", "
                           : ms.size() > 2       ? ", and "
                                                 : " and ") +
                ms[k];
      if (ms.size() > 1) what = "Concurrent " + what;
      root_lp_live.reset(new beers::util::LiveRow(
          "Relaxation", [what] { return what; }));
      beers::util::LiveRow* live = root_lp_live.get();
      getLp().setRootLpDoneHook([live] { live->stop(); });
    }
  }
  const double sentence_lp_t0 = mipsolver.timer_.read();
  const int64_t sentence_lp_iters0 = total_lp_iterations;
  profiling->start(kMipClockEvaluateRootLp);
  HighsLpRelaxation::Status status = evaluateRootLp(worker);
  profiling->stop(kMipClockEvaluateRootLp);
  if (root_lp_live) {
    root_lp_live->stop();
    getLp().setRootLpDoneHook(nullptr);
  }
  if (numRestarts == 0) firstrootlpiters = total_lp_iterations;

  getLp().setOutput(false);
  getLp().setPresolve(false);
  getLp().setSerialNodeLps();

  if (status == HighsLpRelaxation::Status::kInfeasible ||
      status == HighsLpRelaxation::Status::kUnbounded)
    return clockOff(profiling);

  firstlpsol = getLp().getSolution().col_value;
  firstlp_solved_ =
      HighsLpRelaxation::scaledOptimal(status);
  // simplex ticks of the root LP up to its first optimum (root-primal-stack
  // budgets are scaled by it: bilevel_root_dual_overlay's clamp, the [clns] line).
  // First round only, like firstrootlpiters: the HEkk tick counter is never
  // reset, so after a restart it would add the whole pre-restart run, and
  // the restarted root LP starts from firstrootbasis (no cold solve), so
  // its own ticks would not measure the instance's root LP cost either.
  if (numRestarts == 0)
    firstlp_ticks_ = getLp().effort() + root_seed_ticks_;
  firstlpsolobj = getLp().getObjective();
  rootlpsolobj = firstlpsolobj;

  if (sentence_root_log) {
    // Objective reported with the same offset/sense treatment as the tree
    // display's BestBound column.
    double lb, ub;
    limitsToGap(lower_bound, upper_bound, lb, ub);
    char v[160];
    const HighsInt method_iters = getLp().rootLpMethodIters();
    std::snprintf(v, sizeof(v), "%.6g (%lld %s iterations)",
                  (int)mipsolver.orig_model_->sense_ * lb,
                  method_iters >= 0
                      ? (long long)method_iters
                      : (long long)(total_lp_iterations - sentence_lp_iters0),
                  getLp().rootLpMethod().c_str());
    const std::string value = std::string(v) + beers::util::log_paren(
        beers::util::log_secs(mipsolver.timer_.read() - sentence_lp_t0));
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "%s", beers::util::log_row("Relaxation", value).c_str());
    if (beers::util::beers_verbose() && getLp().rootLpCrossoverIters() >= 0)
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                   "%s", beers::util::log_row("LP timing",
                       "IPM " + beers::util::log_secs(getLp().rootLpIpmTime()) +
                       ", crossover " + beers::util::log_secs(
                           getLp().rootLpCrossoverTime())).c_str());

  }

  if (getLp().basisValid() && getLp().numRows() == mipsolver.numRow())
    getLp().getBasis(firstrootbasis);
  else {
    // the root basis is later expected to be consistent for the model without
    // cuts so set it to the slack basis if the current basis already includes
    // cuts, e.g. due to a restart
    firstrootbasis.col_status.assign(mipsolver.numCol(),
                                     HighsBasisStatus::kNonbasic);
    firstrootbasis.row_status.assign(mipsolver.numRow(),
                                     HighsBasisStatus::kBasic);
    firstrootbasis.valid = true;
    firstrootbasis.useful = true;
  }

  if (getCutPool().getNumCuts() != 0) {
    assert(numRestarts != 0);
    HighsCutSet cutset;
    profiling->start(kMipClockSeparateLpCuts);
    getCutPool().separateLpCutsAfterRestart(cutset);
    profiling->stop(kMipClockSeparateLpCuts);
#ifdef HIGHS_DEBUGSOL
    for (HighsInt i = 0; i < cutset.numCuts(); ++i) {
      debugSolution.checkCut(cutset.ARindex_.data() + cutset.ARstart_[i],
                             cutset.ARvalue_.data() + cutset.ARstart_[i],
                             cutset.ARstart_[i + 1] - cutset.ARstart_[i],
                             cutset.upper_[i]);
    }
#endif
    getLp().addCuts(cutset);
    profiling->start(kMipClockEvaluateRootLp);
    status = evaluateRootLp(worker);
    profiling->stop(kMipClockEvaluateRootLp);
    getLp().removeObsoleteRows();
    if (status == HighsLpRelaxation::Status::kInfeasible)
      return clockOff(profiling);
  }

  getLp().setIterationLimit(std::max(10000, int(10 * avgrootlpiters)));

  // make sure first line after solving root LP is printed
  last_disptime = -kHighsInf;
  disptime = 0;

  if (mipsolver.options_mip_->mip_heuristic_run_zi_round)
    heuristics.ziRound(worker, firstlpsol);
  profiling->start(kMipClockRandomizedRounding);
  heuristics.randomizedRounding(worker, firstlpsol);
  profiling->stop(kMipClockRandomizedRounding);
  if (mipsolver.options_mip_->mip_heuristic_run_shifting)
    heuristics.shifting(worker, firstlpsol);

  heuristics.flushStatistics(mipsolver, worker);

  // External heuristics on the FIRST root LP solution, before any root cut
  // separation -- the same timing as the native heuristics above.  This is
  // the hook call point that guarantees the (bilevel) heuristics their root
  // shot even when the separation loop goes on to consume the whole budget:
  // the legacy end-of-root query only fires after the loop terminates.
  if (!mipsolver.submip)
    queryExternalSolution(mipsolver.solution_objective_,
                          kExternalMipSolutionQueryOriginRootFirstLp);

  profiling->start(kMipClockEvaluateRootLp);
  status = evaluateRootLp(worker);
  profiling->stop(kMipClockEvaluateRootLp);
  if (status == HighsLpRelaxation::Status::kInfeasible)
    return clockOff(profiling);

  rootlpsolobj = firstlpsolobj;
  removeFixedIndices();
  if (restartAllowed() &&
      mipsolver.options_mip_->presolve != kHighsOffString) {
    double fixingRate = percentageInactiveIntegers();
    if (fixingRate >= 10.0) {
      const RootRestartOutcome outcome =
          performRootRestart(tg, profiling, fixingRate,
                             /*check_terminate=*/false);
      if (outcome == RootRestartOutcome::kRestartLoop) {
        clockOff(profiling);
        goto restart;
      }
      if (outcome == RootRestartOutcome::kReturnBare) return;

      return clockOff(profiling);
    }
  }

  // begin separation
  if (profiling->mip_) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - starting  separation\n",
                 mipsolver.timer_.read());
    fflush(stdout);
  }
  profiling->start(kMipClockRootSeparation);
  // Per-pass state of the root separation loop (see rootSeparationLoopStep).
  // `stall` and `nseparounds` are read again after the loop -- by the restart
  // block and the sentence-style root log -- hence the aliases, which keep
  // every later use spelled exactly as it was.
  RootSepaLoop loop;
  loop.avgdirection.resize(mipsolver.numCol());
  loop.curdirection.resize(mipsolver.numCol());
  HighsInt& stall = loop.stall;
  HighsInt& nseparounds = loop.nseparounds;
  HighsSeparation sepa(worker);
  sepa.setLpRelaxation(&getLp());

  // root cut lane flag set:    25 rounds (aggressive root cutting).
  // root cut lane flag clear:   3 rounds (standard, but complementarity
  //   root separation is disabled via hasViolatedComplementarityPairs anyway).
  // A plain MIP keeps the stock 3: the lane is a bilevel setting whose
  // default is the driver's (root cuts on).
  const HighsInt rootStallLimit =
      mipsolver.model_->bilevel_.from_bilevel_driver() &&
              beers::core::compl_root_cuts_lane(
                  *mipsolver.options_mip_)
          ? 25
          : 3;
  // HISTORY, and why this reads orig_model_ on purpose.  This clause was
  // added for the SD projected-cut separator, which lived in the generic
  // `separators` vector: without it an LP-LP model (no fractional integers)
  // whose complementarity pairs happen to be root-satisfied never entered
  // the loop and the SD cut never got its root shot.  That separator is
  // GONE -- `separators` now holds tableau / path / mod-k /
  // ComplementarityCuts / SdCapBoundCuts, and the only remaining
  // sd_template consumer is addSdRootAggregateModelRows, which has already
  // run (inside finalizeRootModel) by the time we get here.  So this is no
  // longer a gate in front of a template consumer; it is a plain "take root
  // rounds on SD-template instances" knob, and the review finding that it
  // must therefore read the PRESOLVED template does not follow.
  //
  // The index spaces differ in COUNT -- remapSdTemplate can drop links
  // (measured e.g. orig=320 -> solving=59) and can clear the presolved copy
  // outright -- and the BOOLEAN DOES diverge.  (An earlier revision of this
  // comment claimed "0 divergences over ~90 root evaluations"; that was
  // measured without reaching a restart and is RETRACTED.)  Reproduced:
  // K5040W06.KNP under -r mip-lp restarts, and the restart's remapSdTemplate
  // reports "all 40 link(s) vanished under presolve (0 zero, 40 folded)", so
  // the presolved template is empty while orig_model_ still carries 40 links
  // and this gate reads TRUE with nothing left to serve.  Mode- AND
  // restart-dependent: 15 of 24 sampled mip-lp runs restart, 0 of the lp-lp
  // runs do -- which is why a single-mode sweep saw nothing.
  //
  // Left reading orig_model_ anyway: the consequence is COST ONLY (extra root
  // separation rounds plus the raised stall allowance), never a wrong answer,
  // and switching the read is not obviously better -- it would also stop
  // taking rounds on instances whose template survives. Backlog 6.3.
  //
  // Same PROTECTION POLICY as HPresolve's template veto: the extra rounds
  // are a cost spent only where the template's stored boxes already prove
  // the block derivable (sdTemplateCoveredOnStoredBoxes).  A template that
  // fails that test is still installed and still judged at the root -- it
  // just does not buy root rounds before the root has spoken.
  const HighsLp::SdTemplate& orig_sdt =
      mipsolver.orig_model_->bilevel_.sd_template;
  const bool hasSdTemplate =
      !orig_sdt.links.empty() && sdTemplateCoveredOnStoredBoxes(orig_sdt);
  while (getLp().scaledOptimal(status) &&
         (!getLp().getFractionalIntegers().empty() ||
          hasViolatedComplementarityPairs() || hasSdTemplate) &&
         stall < rootStallLimit) {
    const RootSepaStep step =
        rootSeparationLoopStep(worker, sepa, tg, profiling, status, loop,
                               maxSepaRounds, hasSdTemplate,
                               compute_analytic_centre);
    if (step == RootSepaStep::kReturn) {
      profiling->stop(kMipClockRootSeparation);
      return clockOff(profiling);
    }
    if (step == RootSepaStep::kBreak) break;
  }
  profiling->stop(kMipClockRootSeparation);
  if (profiling->mip_) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - completed separation\n",
                 mipsolver.timer_.read());
    fflush(stdout);
  }

  getLp().setIterationLimit();
  profiling->start(kMipClockEvaluateRootLp);
  status = evaluateRootLp(worker);
  profiling->stop(kMipClockEvaluateRootLp);
  if (status == HighsLpRelaxation::Status::kInfeasible)
    return clockOff(profiling);

  rootlpsol = getLp().colValues();
  rootlp_solved_ =
      HighsLpRelaxation::scaledOptimal(status);
  rootlpsolobj = getLp().getObjective();
  getLp().setIterationLimit(std::max(10000, int(10 * avgrootlpiters)));

  if (mipsolver.options_mip_->mip_heuristic_run_zi_round) {
    heuristics.ziRound(worker, firstlpsol);
    heuristics.flushStatistics(mipsolver, worker);
  }
  if (mipsolver.options_mip_->mip_heuristic_run_shifting) {
    heuristics.shifting(worker, rootlpsol);
    heuristics.flushStatistics(mipsolver, worker);
  }

  if (!analyticCenterComputed && compute_analytic_centre) {
    if (checkLimits()) return clockOff(profiling);

    profiling->start(kMipClockFinishAnalyticCentreComputation);
    finishAnalyticCenterComputation(tg);
    profiling->stop(kMipClockFinishAnalyticCentreComputation);

    profiling->start(kMipClockRootCentralRounding);
    heuristics.centralRounding(worker);
    profiling->stop(kMipClockRootCentralRounding);

    heuristics.flushStatistics(mipsolver, worker);

    // if there are new global bound changes we re-evaluate the LP and do one
    // more separation round
    if (checkLimits()) return clockOff(profiling);
    bool separate = !getDomain().getChangedCols().empty();
    profiling->start(kMipClockEvaluateRootLp);
    status = evaluateRootLp(worker);
    profiling->stop(kMipClockEvaluateRootLp);
    if (status == HighsLpRelaxation::Status::kInfeasible)
      return clockOff(profiling);
    if (separate && getLp().scaledOptimal(status)) {
      HighsInt ncuts;
      profiling->start(kMipClockRootSeparationRound0);
      const bool root_separation_round_result =
          rootSeparationRound(worker, sepa, ncuts, status);
      profiling->stop(kMipClockRootSeparationRound0);
      if (root_separation_round_result) return clockOff(profiling);
      ++nseparounds;
      printDisplayLine();
    }
  }

  printDisplayLine();
  // Possibly query existence of an external solution
  if (!mipsolver.submip)
    mipsolver.mipdata_->queryExternalSolution(
        mipsolver.solution_objective_,
        kExternalMipSolutionQueryOriginEvaluateRootNode2);

  // Possible cut extraction callback
  if (!mipsolver.submip && mipsolver.callback_->user_callback &&
      mipsolver.callback_->callbackActive(kCallbackMipGetCutPool))
    mipsolver.callbackGetCutPool();
  if (checkLimits()) return clockOff(profiling);

  profiling->stop(kMipClockEvaluateRootNode0);
  profiling->start(kMipClockEvaluateRootNode1);
  if (runRootHeuristicsPass(worker, sepa, profiling, status, nseparounds))
    return clockOff(profiling);

  profiling->stop(kMipClockEvaluateRootNode1);
  profiling->start(kMipClockEvaluateRootNode2);
  if (lower_bound > upper_limit) {
    mipsolver.modelstatus_ = HighsModelStatus::kOptimal;
    pruned_treeweight = 1.0;
    num_nodes += 1;
    num_leaves += 1;
    return clockOff(profiling);
  }

  // if there are new global bound changes we re-evaluate the LP and do one
  // more separation round
  bool separate = !getDomain().getChangedCols().empty();
  profiling->start(kMipClockEvaluateRootLp);
  status = evaluateRootLp(worker);
  profiling->stop(kMipClockEvaluateRootLp);
  if (status == HighsLpRelaxation::Status::kInfeasible)
    return clockOff(profiling);
  if (separate && getLp().scaledOptimal(status)) {
    HighsInt ncuts;
    profiling->start(kMipClockRootSeparationRound3);
    const bool root_separation_round_result =
        rootSeparationRound(worker, sepa, ncuts, status);
    profiling->stop(kMipClockRootSeparationRound3);
    if (root_separation_round_result) return clockOff(profiling);
    ++nseparounds;
    printDisplayLine();
  }

  if (sentence_root_log && nseparounds > 0) {
    double lb, ub;
    limitsToGap(lower_bound, upper_bound, lb, ub);
    const HighsInt cuts_in_lp =
        getLp().numRows() > 0 ? getLp().numRows() - getLp().getNumModelRows()
                              : 0;
    char v[192];
    std::snprintf(v, sizeof(v),
                  "%d round%s, %d cuts in LP model, objective %.6g (%.2fs)",
                  (int)nseparounds, nseparounds == 1 ? "" : "s",
                  (int)cuts_in_lp, (int)mipsolver.orig_model_->sense_ * lb,
                  root_sep_time_ - sentence_sep_time0);
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "%s",
                 beers::util::log_row("Separation", v).c_str());
  }

  // Possibly query existence of an external solution
  if (!mipsolver.submip)
    mipsolver.mipdata_->queryExternalSolution(
        mipsolver.solution_objective_,
        kExternalMipSolutionQueryOriginEvaluateRootNode4);

  removeFixedIndices();
  if (getLp().basisValid()) getLp().removeObsoleteRows();
  rootlpsolobj = getLp().getObjective();

  printDisplayLine();

  if (lower_bound <= upper_limit) {
    if (!mipsolver.submip && restartAllowed() &&
        mipsolver.options_mip_->presolve != kHighsOffString) {
      if (!analyticCenterComputed && compute_analytic_centre) {
        profiling->start(kMipClockFinishAnalyticCentreComputation);
        finishAnalyticCenterComputation(tg);
        profiling->stop(kMipClockFinishAnalyticCentreComputation);
      }
      double fixingRate = percentageInactiveIntegers();
      if (fixingRate >= 2.5 + 7.5 * mipsolver.submip ||
          (!mipsolver.submip && fixingRate > 0 && numRestarts == 0)) {
        // Hoisted ahead of the shared restart body below; nothing that body
        // does before this point reads stall, maxSepaRounds or nseparounds.
        if (stall != -1) maxSepaRounds = std::min(maxSepaRounds, nseparounds);
        const RootRestartOutcome outcome =
            performRootRestart(tg, profiling, fixingRate,
                               /*check_terminate=*/true);
        if (outcome == RootRestartOutcome::kReturnBare) return;
        if (outcome == RootRestartOutcome::kRestartLoop) {
          clockOff(profiling);
          goto restart;
        }
        return clockOff(profiling);
      }
    }

    if (detectSymmetries) {
      finishSymmetryDetection(tg, symData);
      profiling->start(kMipClockEvaluateRootLp);
      status = evaluateRootLp(worker);
      profiling->stop(kMipClockEvaluateRootLp);
      if (status == HighsLpRelaxation::Status::kInfeasible)
        return clockOff(profiling);
    }

    // add the root node to the nodequeue to initialize the search
    nodequeue.emplaceNode(
        std::vector<HighsDomainChange>(), std::vector<HighsInt>(), lower_bound,
        getLp().computeBestEstimate(worker.getPseudocost()), 1);
  }
  // End of HighsMipSolverData::evaluateRootNode()
  clockOff(profiling);
}

bool HighsMipSolverData::checkLimits(int64_t nodeOffset) const {
  const HighsOptions& options = *mipsolver.options_mip_;

  // This MIP instance may have been terminated
  if (terminatorActive())
    if (this->terminatorTerminated()) return true;

  // The asynchronous tree that runs this sub-MIP has stopped.
  if (mipsolver.tree_stop &&
      mipsolver.tree_stop->load(std::memory_order_relaxed)) {
    if (mipsolver.modelstatus_ == HighsModelStatus::kNotset)
      mipsolver.modelstatus_ = HighsModelStatus::kInterrupt;
    return true;
  }

  // Possible user interrupt
  if (!mipsolver.submip && !parallelLockActive() &&
      mipsolver.callback_->user_callback) {
    mipsolver.callback_->clearHighsCallbackOutput();
    if (interruptFromCallbackWithData(kCallbackMipInterrupt,
                                      mipsolver.solution_objective_,
                                      "MIP check limits")) {
      if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
        highsLogDev(options.log_options, HighsLogType::kInfo,
                    "User interrupt\n");
        mipsolver.modelstatus_ = HighsModelStatus::kInterrupt;
      }
      return true;
    }
  }
  // Possible termination due to objective being at least as good as
  // the target value
  //
  // Bilevel models stop only on an ACCEPTED incumbent (finite upper_bound):
  // solution_objective_ can hold a rejected candidate or an infeasible
  // start, which cleanupSolve withholds from a pair model, and the run would
  // then report "Objective target reached" without a solution (issue #156).
  // Plain MIP keeps the stock test.
  const bool target_needs_incumbent =
      mipsolver.orig_model_->bilevel_.from_bilevel_driver();
  if (!mipsolver.submip && mipsolver.solution_objective_ < kHighsInf &&
      (!target_needs_incumbent || upper_bound < kHighsInf) &&
      options.objective_target > -kHighsInf) {
    // Note:
    //
    // Whether the sense is ObjSense::kMinimize or
    // ObjSense::kMaximize, the undefined value of
    // mipsolver.solution_objective_ is kHighsInf, and the default
    // target value is -kHighsInf, so had to rule out these cases in
    // the conditional statement above.
    //
    // mipsolver.solution_objective_ is the actual objective of the
    // MIP - including the offset, and independent of objective sense
    //
    // The target is reached if the objective is below (above) the
    // target value when minimizing (maximizing).
    const int int_sense = int(this->mipsolver.orig_model_->sense_);
    const bool reached_objective_target =
        int_sense * mipsolver.solution_objective_ <
        int_sense * options.objective_target;
    if (reached_objective_target) {
      if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
        highsLogDev(options.log_options, HighsLogType::kInfo,
                    "Reached objective target\n");
        mipsolver.modelstatus_ = HighsModelStatus::kObjectiveTarget;
      }
      return true;
    }
  }

  if (options.mip_max_nodes != kHighsIInf &&
      num_nodes + nodeOffset >= options.mip_max_nodes) {
    if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
      highsLogDev(options.log_options, HighsLogType::kInfo,
                  "Reached node limit\n");
      mipsolver.modelstatus_ = HighsModelStatus::kSolutionLimit;
    }
    return true;
  }

  if (mipsolver.submip &&
      total_lp_iterations >= mipsolver.submip_lp_iteration_limit) {
    if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
      highsLogDev(options.log_options, HighsLogType::kInfo,
                  "Reached LP iteration limit\n");
      mipsolver.modelstatus_ = HighsModelStatus::kIterationLimit;
    }
    return true;
  }

  if (options.mip_max_leaves != kHighsIInf &&
      num_leaves >= options.mip_max_leaves) {
    if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
      highsLogDev(options.log_options, HighsLogType::kInfo,
                  "Reached leaf node limit\n");
      mipsolver.modelstatus_ = HighsModelStatus::kSolutionLimit;
    }
    return true;
  }

  if (options.mip_max_improving_sols != kHighsIInf &&
      numImprovingSols >= options.mip_max_improving_sols) {
    if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
      highsLogDev(options.log_options, HighsLogType::kInfo,
                  "Reached improving solution limit\n");
      mipsolver.modelstatus_ = HighsModelStatus::kSolutionLimit;
    }
    return true;
  }

  // Memory stop.  Sub-MIPs keep their own small queues and are exempt.
  if (!mipsolver.submip && memoryStop()) return true;

  //  const double time = mipsolver.timer_.read();
  //  printf("checkLimits: time = %g\n", time);
  if (options.time_limit < kHighsInf &&
      mipsolver.timer_.read() >= options.time_limit) {
    if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
      highsLogDev(options.log_options, HighsLogType::kInfo,
                  "Reached time limit\n");
      mipsolver.modelstatus_ = HighsModelStatus::kTimeLimit;
    }
    return true;
  }

  return false;
}

void HighsMipSolverData::checkObjIntegrality() {
  objectiveFunction.checkIntegrality(epsilon);
  if (objectiveFunction.isIntegral() && numRestarts == 0) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "Objective function is integral with scale %g\n",
                 objectiveFunction.integralScale());
  }
}

void HighsMipSolverData::setupDomainPropagation() {
  const HighsLp& model = *mipsolver.model_;
  highsSparseTranspose(model.num_row_, model.num_col_, model.a_matrix_.start_,
                       model.a_matrix_.index_, model.a_matrix_.value_, ARstart_,
                       ARindex_, ARvalue_);

  getPseudoCost() = HighsPseudocost(mipsolver);

  // compute the maximal absolute coefficients to filter propagation
  maxAbsRowCoef.resize(mipsolver.numRow());
  minAbsRowCoef.resize(mipsolver.numRow());
  for (HighsInt i = 0; i != mipsolver.numRow(); ++i) {
    double maxabsval = 0.0;
    double minabsval = 0.0;

    HighsInt start = ARstart_[i];
    HighsInt end = ARstart_[i + 1];
    for (HighsInt j = start; j != end; ++j) {
      const double absval = std::abs(ARvalue_[j]);
      maxabsval = std::max(maxabsval, absval);
      if (absval > 0.0)
        minabsval = minabsval == 0.0 ? absval : std::min(minabsval, absval);
    }

    maxAbsRowCoef[i] = maxabsval;
    minAbsRowCoef[i] = minabsval;
  }

  getDomain() = HighsDomain(mipsolver);
  getDomain().computeRowActivities();

}


void HighsMipSolverData::saveReportMipSolution(const double new_upper_limit) {
  const bool non_improving = new_upper_limit >= upper_limit;
  if (mipsolver.submip) return;
  if (non_improving) return;

  if (mipsolver.callback_->user_callback) {
    if (mipsolver.callback_->active[kCallbackMipImprovingSolution]) {
      mipsolver.callback_->clearHighsCallbackOutput();
      mipsolver.callback_->data_out.mip_solution = mipsolver.solution_;
      const bool interrupt = interruptFromCallbackWithData(
          kCallbackMipImprovingSolution, mipsolver.solution_objective_,
          "Improving solution");
      assert(!interrupt);
    }
  }

  if (mipsolver.options_mip_->mip_improving_solution_save) {
    HighsObjectiveSolution record;
    record.objective = mipsolver.solution_objective_;
    record.col_value = mipsolver.solution_;
    mipsolver.saved_objective_and_solution_.push_back(record);
  }
  FILE* file = mipsolver.improving_solution_file_;
  if (file) {
    writeLpObjective(file, mipsolver.options_mip_->log_options,
                     *(mipsolver.orig_model_), mipsolver.solution_);
    writePrimalSolution(
        file, mipsolver.options_mip_->log_options, *(mipsolver.orig_model_),
        mipsolver.solution_,
        mipsolver.options_mip_->mip_improving_solution_report_sparse);
  }
}

void HighsMipSolverData::limitsToBounds(double& dual_bound,
                                        double& primal_bound,
                                        double& mip_rel_gap) const {
  mip_rel_gap = limitsToGap(lower_bound, upper_bound, dual_bound, primal_bound);
  primal_bound =
      std::min(mipsolver.options_mip_->objective_bound, primal_bound);
  // Adjust objective sense in case of maximization problem
  if (this->mipsolver.orig_model_->sense_ == ObjSense::kMaximize) {
    dual_bound = -dual_bound;
    primal_bound = -primal_bound;
  }
}

void HighsMipSolverData::updateLowerBound(double new_lower_bound,
                                          const bool check_bound_change,
                                          const bool check_prev_data) {
  // Fold in the probe-derived improving-solution bound: valid as a global
  // lower bound (non-improving solutions are >= cutoff > this value by
  // construction), and always <= upper_bound since only values below the
  // probe cutoff are recorded. Callers overwrite lower_bound from the node
  // queue each iteration, so the fold must happen here, not at harvest time.
  if (compl_probe_improving_lb_ > new_lower_bound)
    new_lower_bound = compl_probe_improving_lb_;
  // A node closed without an LP answer keeps its bound (noteUnsolvedNode).
  const double unsolved_lb = unsolved_node_lb_.load(std::memory_order_relaxed);
  if (unsolved_lb < new_lower_bound) new_lower_bound = unsolved_lb;
  // Update lower bound
  double prev_lower_bound = lower_bound;
  lower_bound = new_lower_bound;
  if (!mipsolver.submip && lower_bound != prev_lower_bound)
    updatePrimalDualIntegral(prev_lower_bound, lower_bound, upper_bound,
                             upper_bound, check_bound_change, check_prev_data);
}

// Interface to callbackAction, with mipsolver_objective_value since
// incumbent value (mipsolver.solution_objective_) is not right for
// callback_type = kCallbackMipSolution

void HighsMipSolverData::setCallbackDataOut(
    const double mipsolver_objective_value) const {
  double dual_bound;
  double primal_bound;
  double mip_rel_gap;
  limitsToBounds(dual_bound, primal_bound, mip_rel_gap);
  mipsolver.callback_->data_out.running_time = mipsolver.timer_.read();
  // The work of the master's joint LP: a node relaxation without one counts
  // its node work in its own cumulativeWork(), which is not included.
  mipsolver.callback_->data_out.synthetic_ticks =
      mipsolver.mipdata_->getLp().effort();
  mipsolver.callback_->data_out.objective_function_value =
      mipsolver_objective_value;
  mipsolver.callback_->data_out.mip_node_count = mipsolver.mipdata_->num_nodes;
  mipsolver.callback_->data_out.mip_total_lp_iterations =
      mipsolver.mipdata_->total_lp_iterations;
  mipsolver.callback_->data_out.mip_primal_bound = primal_bound;
  mipsolver.callback_->data_out.mip_dual_bound = dual_bound;
  mipsolver.callback_->data_out.mip_gap = mip_rel_gap;
}

bool HighsMipSolverData::interruptFromCallbackWithData(
    const int callback_type, const double mipsolver_objective_value,
    const std::string message) const {
  if (!mipsolver.callback_->callbackActive(callback_type)) return false;
  assert(!mipsolver.submip);
  setCallbackDataOut(mipsolver_objective_value);
  return mipsolver.callback_->callbackAction(callback_type, message);
}

void HighsMipSolverData::queryExternalSolution(
    const double mipsolver_objective_value,
    const ExternalMipSolutionQueryOrigin external_solution_query_origin) {
  assert(!mipsolver.submip);
  HighsCallback* callback = mipsolver.callback_;
  // Two consumers share this dispatcher.  The solver-driven heuristic hook
  // (beers/mip/MipHeuristicHook.h) is invoked at the four seed-publishing
  // origins -- mapped onto its call points below -- and takes precedence;
  // the kCallbackMipUserSolution user callback remains the external-API
  // channel and fires at every origin when no hook is installed.
  bool is_hook_point = true;
  HighsMipHeuristicCallPoint call_point;
  switch (external_solution_query_origin) {
    case kExternalMipSolutionQueryOriginRootFirstLp:
      call_point = HighsMipHeuristicCallPoint::kFirstRootLp;
      break;
    case kExternalMipSolutionQueryOriginRootSepaRound:
      call_point = HighsMipHeuristicCallPoint::kRootSepaRound;
      break;
    case kExternalMipSolutionQueryOriginEvaluateRootNode4:
      call_point = HighsMipHeuristicCallPoint::kRootDone;
      break;
    case kExternalMipSolutionQueryOriginDive:
      call_point = HighsMipHeuristicCallPoint::kNode;
      break;
    default:
      is_hook_point = false;
      call_point = HighsMipHeuristicCallPoint::kRootDone;  // unused
      break;
  }
  const bool use_hook = callback->mip_heuristic_hook && is_hook_point;
  // Root lambda overlay (bilevel_root_dual_overlay, RootPrimal.cpp)
  if (use_hook) rootLambdaOverlayAtHook(external_solution_query_origin);
  const bool use_callback =
      !use_hook && callback->user_callback &&
      callback->active[kCallbackMipUserSolution];
  if (use_hook || use_callback) {
    setCallbackDataOut(mipsolver_objective_value);
    callback->data_out.external_solution_query_origin =
        external_solution_query_origin;
    callback->data_out.mip_node_depth =
        external_solution_query_origin == kExternalMipSolutionQueryOriginDive
            ? usersol_query_depth_
            : 0;
    // Publish an LP relaxation point, postsolved to the original model
    // space, so an external heuristic can warm-start from it: the PLAIN
    // root LP optimum at the first-root-LP call point, the current LP
    // point at each incumbent-less root separation round, the
    // cut-strengthened root point at the end-of-root origin, and -- with
    // BEERS_USERSOL_NODE_FREQ = K > 0 -- the node LP point at every K-th
    // evaluated open node (the Dive origin, fired from HighsSearch::dive).
    // undoPrimal replays the whole reduction stack, so the per-node
    // publishing stays off unless requested.
    callback->data_out.mip_solution.clear();
    callback->data_out.mip_solution_alt.clear();
    const std::vector<double>* publish_src = nullptr;
    const std::vector<double>* publish_alt_src = nullptr;
    const bool publish_alt_seed =
        external_solution_query_origin ==
            kExternalMipSolutionQueryOriginEvaluateRootNode4 ||
        external_solution_query_origin ==
            kExternalMipSolutionQueryOriginRootFirstLp;
    if (external_solution_query_origin ==
            kExternalMipSolutionQueryOriginRootFirstLp &&
        firstlpsol.size() == static_cast<size_t>(mipsolver.numCol())) {
      // A seed from an LP that did not finish is an interrupted simplex
      // iterate, not a relaxation point (see firstlp_solved_): run the
      // heuristics without a seed instead.
      if (firstlp_solved_) publish_src = &firstlpsol;
    } else if (external_solution_query_origin ==
                   kExternalMipSolutionQueryOriginEvaluateRootNode4 &&
               rootlpsol.size() == static_cast<size_t>(mipsolver.numCol())) {
      if (rootlp_solved_) publish_src = &rootlpsol;
    } else if (external_solution_query_origin ==
                   kExternalMipSolutionQueryOriginDive ||
               external_solution_query_origin ==
                   kExternalMipSolutionQueryOriginRootSepaRound) {
      // node cadence already applied by possiblyQueryExternalSolutionAtNode;
      // the root separation round publishes the round's re-solved LP point
      const std::vector<double>& lpsol =
          usersol_node_point_ ? *usersol_node_point_ : getLp().colValues();
      if (lpsol.size() == static_cast<size_t>(mipsolver.numCol()))
        publish_src = &lpsol;
    }
    if (publish_alt_seed && publish_src) {
      // Second root point: the optimum of the plain LP (the presolved model
      // without the SD rows), in the same column space.  A weaker bound, but
      // a point that does not depend on which optimal vertex the root LP
      // returned, and the point (not the bound) is what the root heuristics
      // warm-start from.  Published alongside, never instead of, the
      // primary root point; the bilevel side runs its seed-dependent
      // producers from both and keeps the better OBJECTIVE.
      publish_alt_src =
          sd_plain_lp_sol.size() == static_cast<size_t>(mipsolver.numCol())
              ? &sd_plain_lp_sol
              : nullptr;
    }
    if (publish_src) {
      HighsSolution publish_solution;
      publish_solution.col_value = *publish_src;
      publish_solution.value_valid = true;
      postSolveStack.undoPrimal(*mipsolver.options_mip_, publish_solution);
      callback->data_out.mip_solution = std::move(publish_solution.col_value);
    }
    if (publish_alt_src && !callback->data_out.mip_solution.empty()) {
      HighsSolution alt_solution;
      alt_solution.col_value = *publish_alt_src;
      alt_solution.value_valid = true;
      postSolveStack.undoPrimal(*mipsolver.options_mip_, alt_solution);
      // Only publish a point that actually DIFFERS: an identical vector
      // would buy a duplicate heuristic pass and nothing else.  Compared
      // in the published (original) space at the MIP feasibility
      // tolerance, against the primary point only, so the test is
      // deterministic.
      const double tol = mipsolver.options_mip_->mip_feasibility_tolerance;
      bool differs = alt_solution.col_value.size() !=
                     callback->data_out.mip_solution.size();
      for (size_t i = 0; !differs && i < alt_solution.col_value.size(); ++i)
        differs = std::fabs(alt_solution.col_value[i] -
                            callback->data_out.mip_solution[i]) > tol;
      if (differs)
        callback->data_out.mip_solution_alt = std::move(alt_solution.col_value);
    }
    callback->clearHighsCallbackInput();
    // Let the callback ask for the real verdict on a candidate while it can
    // still act on it (HighsCallbackInput::trySolution): without that, one
    // candidate that this handler goes on to reject consumes the single
    // injection and every better candidate behind it is lost.  Installed
    // after the reset above, taken down again as soon as the callback
    // returns, so no other callback type can reach it.
    callback->data_in.user_solution_certifier = &userSolutionCertifierCallback;
    callback->data_in.user_solution_certifier_data = this;
    user_solution_cert_.valid = false;

    // Take the certifier down again, and charge the elapsed time, even if the
    // invocation leaves by exception.  The bilevel hook adapter catches its
    // own heuristics, but callbackAction runs arbitrary EXTERNAL user code
    // with no catch anywhere between here and the search.  A leaked certifier
    // pointer would stay armed for every later callback of any type, and the
    // uncharged time would silently un-account the heuristics in the solving
    // report.  Scoped tightly around the invocation so the charging boundary
    // is exactly what it was: the certification/addIncumbent tail below is
    // still outside it.
    //
    // Split the callback wall time by origin so the solving report can charge
    // the root heuristics (root call points) separately from the node-level
    // heuristics (Dive origin, fired every K-th open node).  Lumping both into
    // one "root heuristics" counter mis-attributed several seconds of NODE
    // heuristic work to the root -- see the solving-report accounting in
    // HighsMipSolver::cleanupSolve.
    struct CallbackInvocationScope {
      HighsMipSolverData& data;
      HighsCallback* cb;
      ExternalMipSolutionQueryOrigin origin;
      double t0;
      ~CallbackInvocationScope() {
        const double dt = data.mipsolver.timer_.read() - t0;
        cb->data_in.user_solution_certifier = nullptr;
        cb->data_in.user_solution_certifier_data = nullptr;
        data.user_solution_cb_time_ += dt;
        if (origin == kExternalMipSolutionQueryOriginDive)
          data.user_solution_cb_node_time_ += dt;
      }
    };
    bool interrupt = false;
    {
      CallbackInvocationScope _cb_scope{*this, callback,
                                        external_solution_query_origin,
                                        mipsolver.timer_.read()};
      if (use_hook) {
        // Effective original-column boxes (computeEffectiveOrigBounds):
        // computed once, at the first hook call of the solve (normally
        // kFirstRootLp) and only from the FIRST presolve -- never after a
        // restart, whose presolve has seen cutoff-driven fixings.  Published
        // only while the solving model still carries complementarity pairs:
        // once the last pair is gone, dual reductions are open again and the
        // boxes are no longer feasibility-valid for what follows.
        if (!eff_orig_bounds_computed_) {
          if (numRestarts == 0)
            computeEffectiveOrigBounds();
          else
            eff_orig_bounds_computed_ = true;  // too late: publish nothing
        }
        const bool pairs_alive = !mipsolver.model_->bilevel_.pairs.empty() ||
                                 !mipsolver.model_->bilevel_.row_pairs.empty();
        const bool publish_eff =
            pairs_alive && !eff_orig_col_lower_.empty() &&
            eff_orig_col_lower_.size() ==
                static_cast<size_t>(mipsolver.orig_model_->num_col_);
        callback->data_out.effective_col_lower =
            publish_eff ? &eff_orig_col_lower_ : nullptr;
        callback->data_out.effective_col_upper =
            publish_eff ? &eff_orig_col_upper_ : nullptr;
        callback->mip_heuristic_hook->runHeuristics(
            call_point, callback->data_out, callback->data_in);
        callback->data_out.effective_col_lower = nullptr;
        callback->data_out.effective_col_upper = nullptr;
      } else {
        interrupt = callback->callbackAction(kCallbackMipUserSolution,
                                             "MIP User solution");
      }
    }
    // NO header re-print here.  A root-call-point invocation may write its own
    // log block (the bilevel root heuristics table) between two tree display
    // lines, and this used to reset num_disp_lines so the header came back as
    // a section break.  In practice that is the ONLY thing that duplicated the
    // header -- a solve rarely reaches the 20-row cadence -- so the table
    // header appeared twice for no information gain.  The heuristics table is
    // self-labelling; the tree columns do not need re-announcing after it.
    // (user_printed_log still carries the signal for anything else that wants
    // to know the callback printed.)
    assert(!interrupt);
    if (callback->data_in.user_has_solution) {
      // The armed point still has to be certified -- but if the callback
      // already certified this very point through trySolution, the cached
      // verdict answers for it and the repair LP is not solved twice.
      if (!certifyUserSolution(callback->data_in.user_solution)) return;
      const bool print_display_line = true;
      const bool is_user_solution = true;
      // The certified objective is in the original space; the incumbent's
      // objective is in the current (presolved) model, without its offset.
      const double user_solution_objective_value =
          double(HighsInt(mipsolver.orig_model_->sense_)) *
              user_solution_cert_.objective -
          mipsolver.model_->offset_;
      const double repair_residual = user_solution_cert_.repair_residual;
      // The lane the callback named, or the generic user-solution source
      // when it named none (every non-bilevel callback, and any bilevel lane
      // that has no letter of its own).
      const int user_src = callback->data_in.user_solution_source;
      const int solution_source =
          (user_src > kSolutionSourceNone && user_src < kSolutionSourceCount)
              ? user_src
              : int(kSolutionSourceUserSolution);
      // A user bilevel heuristic names its own tree-table letter.
      if (solution_source == kSolutionSourceBilevelUser)
        user_source_letter_ = callback->data_in.user_solution_letter
                                  ? callback->data_in.user_solution_letter
                                  : 'E';
      const bool added = addIncumbent(
          user_solution_cert_.reduced, user_solution_objective_value,
          solution_source, print_display_line, is_user_solution);
      // A user-submitted repair reports whether the incumbent gate took it,
      // with the objective in the original space, as the rejection in
      // certifyUserSolution prints it.  For built-in heuristic candidates
      // that detail is verbose-only; the tree table already shows the
      // source of accepted incumbents.
      if (user_solution_cert_.repaired) {
        if (added) {
          ++lambda_cleanup_.repair_accepted_;
          if (reportCandidate(mipsolver)) {
            highsLogUser(mipsolver.options_mip_->log_options,
                         HighsLogType::kInfo,
                         "%s with objective %g accepted "
                         "after re-deriving its duals at the fixed primal point "
                         "(stationarity residual %.4g)\n",
                         internalHeuristicCandidate(mipsolver)
                             ? "Heuristic candidate" : "User-supplied solution",
                         user_solution_cert_.objective, repair_residual);
          }
        } else if (reportCandidate(mipsolver)) {
          highsLogUser(mipsolver.options_mip_->log_options,
                       HighsLogType::kWarning,
                       "%s with objective %g had its duals "
                       "re-derived (stationarity residual %.4g) but was not "
                       "taken by the incumbent gate (not improving, or its "
                       "complementarity re-check failed)\n",
                       internalHeuristicCandidate(mipsolver)
                           ? "Heuristic candidate" : "User-supplied solution",
                       user_solution_cert_.objective, repair_residual);
        }
      }
    }
  }
}

HighsInt HighsMipSolverData::terminatorConcurrency() const {
  return mipsolver.terminator_.num_instance;
}

HighsInt HighsMipSolverData::terminatorMyInstance() const {
  return mipsolver.terminator_.my_instance;
}

void HighsMipSolverData::terminatorTerminate() {
  assert(terminatorActive());
  mipsolver.terminator_.terminate();
}

bool HighsMipSolverData::terminatorTerminated() const {
  if (this->terminatorActive())
    mipsolver.termination_status_ = mipsolver.terminator_.terminationStatus();
  return mipsolver.termination_status_ != HighsModelStatus::kNotset;
}

static double possInfRelDiff(const double v0, const double v1,
                             const double den) {
  double rel_diff;
  if (std::fabs(v0) == kHighsInf) {
    if (std::fabs(v1) == kHighsInf) {
      rel_diff = 0;
    } else {
      rel_diff = kHighsInf;
    }
  } else {
    if (std::fabs(v1) == kHighsInf) {
      rel_diff = kHighsInf;
    } else {
      rel_diff = std::fabs(v1 - v0) / std::max(1.0, std::fabs(den));
    }
  }
  return rel_diff;
}

void HighsMipSolverData::updatePrimalDualIntegral(const double from_lower_bound,
                                                  const double to_lower_bound,
                                                  const double from_upper_bound,
                                                  const double to_upper_bound,
                                                  const bool check_bound_change,
                                                  const bool check_prev_data) {
  // Parameters to updatePrimalDualIntegral are lower and upper bounds
  // before/after a change
  //
  // updatePrimalDualIntegral should only be called when there is a
  // change in one of the bounds, except when the final update is
  // made, in which case the bounds must NOT have changed. By default,
  // a check for some bound change is made, unless check_bound_change
  // is false, in which case there is a check for unchanged bounds.
  //
  HighsPrimaDualIntegral& pdi = this->primal_dual_integral;
  // HighsPrimaDualIntegral struct contains the following data
  //
  // * value: Current value of the P-D integral
  //
  // * prev_lb: Value of lb that was computed from to_lower_bound in
  //   the previous call. Used as a check that the value of lb
  //   computed from from_lower_bound in this call is equal - to
  //   within bound_change_tolerance. If not true, then a change in lb
  //   has been missed. Only for checking/debugging
  //
  // * prev_ub: Ditto for upper_bound. Only for checking/debugging
  //
  // * prev_gap: Ditto for gap. Only for checking/debugging
  //
  // * prev_time: Used to determine the time spent at the previous gap

  double from_lb;
  double from_ub;
  const double from_gap =
      this->limitsToGap(from_lower_bound, from_upper_bound, from_lb, from_ub);
  double to_lb;
  double to_ub;
  const double to_gap =
      this->limitsToGap(to_lower_bound, to_upper_bound, to_lb, to_ub);

  const double lb_difference = possInfRelDiff(from_lb, to_lb, to_lb);
  const double ub_difference = possInfRelDiff(from_ub, to_ub, to_ub);
  const double bound_change_tolerance = 0;
  const bool bound_change = lb_difference > bound_change_tolerance ||
                            ub_difference > bound_change_tolerance;

  if (check_bound_change) {
    if (!bound_change) {
      if (from_lower_bound == to_lower_bound &&
          from_upper_bound == to_upper_bound) {
        const double lower_bound_difference =
            possInfRelDiff(from_lower_bound, to_lower_bound, to_lower_bound);
        const double upper_bound_difference =
            possInfRelDiff(from_upper_bound, to_upper_bound, to_upper_bound);
        assert(bound_change);
      }
    }
  } else {
    if (bound_change) {
      if (from_lower_bound != to_lower_bound ||
          from_upper_bound != to_upper_bound) {
        const double lower_bound_difference =
            possInfRelDiff(from_lower_bound, to_lower_bound, to_lower_bound);
        const double upper_bound_difference =
            possInfRelDiff(from_upper_bound, to_upper_bound, to_upper_bound);
        assert(!bound_change);
      }
    }
  }
  if (pdi.value > -kHighsInf) {
    // updatePrimalDualIntegral has been called previously, so can
    // usually test housekeeping, even if gap is still inf
    //
    // The one case where the checking can't be done comes after restart, where
    // the
    //
    if (check_prev_data) {
      // These housekeeping tests check that the previous saved
      // lower/upper bounds and gap are very close to the "from"
      // lower/upper bounds and corresponding gap. They are usually
      // identical, but rounding error can occur when passing through
      // reset, when the old/new offsets are added/subtracted from the
      // bounds due to changes in offset during presolve.
      const double lb_inconsistency =
          possInfRelDiff(from_lb, pdi.prev_lb, pdi.prev_lb);
      const bool lb_consistent = lb_inconsistency < 1e-12;
      const double ub_inconsistency =
          possInfRelDiff(from_ub, pdi.prev_ub, pdi.prev_ub);
      const bool ub_consistent = ub_inconsistency < 1e-12;
      const double gap_inconsistency =
          possInfRelDiff(from_gap, pdi.prev_gap, 1.0);
      const bool gap_consistent = gap_inconsistency < 1e-12;
      assert(lb_consistent);
      assert(ub_consistent);
      assert(gap_consistent);
    }
    if (to_gap < kHighsInf) {
      double time = mipsolver.timer_.read();
      if (from_gap < kHighsInf) {
        // Need to update the P-D integral
        double time_diff = time - pdi.prev_time;
        assert(time_diff >= 0);
        pdi.value += time_diff * pdi.prev_gap;
      }
      pdi.prev_time = time;
    }
  } else {
    pdi.value = 0;
  }
  pdi.prev_lb = to_lb;
  pdi.prev_ub = to_ub;
  pdi.prev_gap = to_gap;
}

void HighsPrimaDualIntegral::initialise() { this->value = -kHighsInf; }

void HighsTerminator::clear() {
  this->num_instance = 0;
  this->my_instance = kNoThreadInstance;
  this->record = nullptr;
}

void HighsTerminator::initialise(HighsInt num_instance_, HighsInt my_instance_,
                                 HighsModelStatus* record_) {
  this->clear();
  this->num_instance = num_instance_;
  this->my_instance = my_instance_;
  this->record = record_;
}

HighsInt HighsTerminator::concurrency() const { return this->num_instance; }

void HighsTerminator::terminate() {
  assert(this->record);
  assert(this->my_instance < this->num_instance);
  this->record[this->my_instance] = HighsModelStatus::kHighsInterrupt;
}

HighsModelStatus HighsTerminator::terminationStatus() const {
  assert(this->record);
  for (HighsInt instance = 0; instance < this->num_instance; instance++) {
    if (this->record[instance] != HighsModelStatus::kNotset)
      return this->record[instance];
  }
  return HighsModelStatus::kNotset;
}

void HighsTerminator::report(const HighsLogOptions log_options) const {
  highsLogUser(log_options, HighsLogType::kInfo, "\nTerminator:        ");
  for (HighsInt instance = 0; instance < this->num_instance; instance++)
    highsLogUser(log_options, HighsLogType::kInfo, " %20d",
                 int(this->record[instance]));
  highsLogUser(log_options, HighsLogType::kInfo, "\n");
}
