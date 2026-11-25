// The simplex solver of a Highs object, as an abstract interface
//
// A Highs object holds exactly one simplex solver and reaches it only
// through this interface. The object owns the model, basis, solution,
// info, options and the presolve flow; the implementation owns what a
// simplex keeps between solves (factor, its own basis representation,
// edge weights and so on). The built-in implementation is
// HighsSimplex. See beers/docs/simplex_interface.md.
// Available under the MIT License; see LICENSE.
#ifndef LP_DATA_BEERS_SIMPLEX_SOLVER_H_
#define LP_DATA_BEERS_SIMPLEX_SOLVER_H_

#include <string>

#include "lp_data/HighsStatus.h"

class HighsLpSolverObject;

// What a simplex solve is for, as the object knows it at the call
// site. An implementation may use it to choose its start and method;
// the built-in simplex ignores it.
enum class BeersSimplexSolveKind {
  // The object's incumbent LP (with or without a basis)
  kIncumbent = 0,
  // The LP reduced by presolve, with strictly smaller dimensions
  kReduced,
  // The incumbent LP after postsolve, from the postsolved basis
  kPostsolveCleanup,
  // Clean-up after an unwelcome interior point status
  kIpmCleanup,
  // Primal simplex on the incumbent LP to settle presolve's
  // unbounded-or-infeasible verdict
  kPrimalSettle,
};

class BeersSimplexSolver {
 public:
  BeersSimplexSolver() = default;
  BeersSimplexSolver(const BeersSimplexSolver&) = delete;
  BeersSimplexSolver& operator=(const BeersSimplexSolver&) = delete;
  virtual ~BeersSimplexSolver() = default;

  // Solve solver_object.lp_. On return the object's model_status_,
  // basis_, solution_ and highs_info_ are set as the built-in simplex
  // sets them.
  virtual HighsStatus solve(HighsLpSolverObject& solver_object,
                            BeersSimplexSolveKind kind) = 0;

  // Discard all retained data (the next LP may have other dimensions)
  virtual void clear() = 0;
  // Keep the retained data allocated but mark it unusable
  virtual void invalidate() = 0;
  // Name of the LP the next solve works on, for logging
  virtual void setLpName(const std::string& name) = 0;
  // The factor pivot threshold the last solve ended with; false when
  // the last solve did not set one
  virtual bool pivotThresholdAfterSolve(double& threshold) const = 0;
};

#endif  // LP_DATA_BEERS_SIMPLEX_SOLVER_H_
