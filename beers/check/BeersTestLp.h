// A test's LP on its own solver object: BeersObjectLp (silent, run() as
// entry, the infinite bound enforced, the tick clock) with the call forms
// the LP tests were written in -- edits, views and state queries that
// report an LpReturn -- each a one-line forward to the solver object's own
// call.  Test code only: the solver's LPs call their objects directly.
#ifndef BEERS_CHECK_BEERS_TEST_LP_H_
#define BEERS_CHECK_BEERS_TEST_LP_H_

#include <memory>
#include <string>
#include <vector>

#include "Highs.h"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/lp_iface/LpSolverTypes.h"

class BeersTestLp : public BeersObjectLp {
 public:
  BeersTestLp() = default;
  // (Fixtures derive from it and are deleted through it.)
  virtual ~BeersTestLp() = default;

  // ---- Model views ---------------------------------------------------------
  LpIndex numCols() const { return highs().getNumCol(); }
  LpIndex numRows() const { return highs().getNumRow(); }
  LpCount numNonzeros() const { return highs().getNumNz(); }
  LpSense objectiveSense() const {
    return highs().getLp().sense_ == ObjSense::kMaximize ? LpSense::kMaximize
                                                         : LpSense::kMinimize;
  }
  double objectiveOffset() const { return highs().getLp().offset_; }
  const double* colCostData() const { return highs().getLp().col_cost_.data(); }
  const double* colLowerData() const {
    return highs().getLp().col_lower_.data();
  }
  const double* colUpperData() const {
    return highs().getLp().col_upper_.data();
  }
  const double* rowLowerData() const {
    return highs().getLp().row_lower_.data();
  }
  const double* rowUpperData() const {
    return highs().getLp().row_upper_.data();
  }
  // ---- Edits -------------------------------------------------------------
  LpReturn changeObjectiveSense(LpSense sense) {
    return lpReturn(highs().changeObjectiveSense(
        sense == LpSense::kMaximize ? ObjSense::kMaximize : ObjSense::kMinimize));
  }
  LpReturn changeObjectiveOffset(double offset) {
    return lpReturn(highs().changeObjectiveOffset(offset));
  }
  LpReturn changeColCosts(LpIndex num, const LpIndex* cols, const double* cost) {
    return lpReturn(highs().changeColsCost(num, cols, cost));
  }
  LpReturn changeColCostsRange(LpIndex from, LpIndex to, const double* cost) {
    return lpReturn(highs().changeColsCost(from, to, cost));
  }
  LpReturn changeColBounds(LpIndex num, const LpIndex* cols,
                           const double* lower, const double* upper) {
    return lpReturn(highs().changeColsBounds(num, cols, lower, upper));
  }
  LpReturn changeColBoundsRange(LpIndex from, LpIndex to, const double* lower,
                                const double* upper) {
    return lpReturn(highs().changeColsBounds(from, to, lower, upper));
  }
  LpReturn changeRowBounds(LpIndex num, const LpIndex* rows,
                           const double* lower, const double* upper) {
    return lpReturn(highs().changeRowsBounds(num, rows, lower, upper));
  }
  LpReturn changeRowBoundsRange(LpIndex from, LpIndex to, const double* lower,
                                const double* upper) {
    return lpReturn(highs().changeRowsBounds(from, to, lower, upper));
  }
  LpReturn changeCoefficient(LpIndex row, LpIndex col, double value) {
    return lpReturn(highs().changeCoeff(row, col, value));
  }
  LpReturn deleteRowsRange(LpIndex from, LpIndex to) {
    return lpReturn(highs().deleteRows(from, to));
  }
  LpReturn deleteRowsMask(LpIndex* mask) {
    return lpReturn(highs().deleteRows(mask));
  }
  LpReturn deleteColsRange(LpIndex from, LpIndex to) {
    return lpReturn(highs().deleteCols(from, to));
  }
  LpReturn deleteColsMask(LpIndex* mask) {
    return lpReturn(highs().deleteCols(mask));
  }

  // ---- Basis, state and answers --------------------------------------------
  bool basisValid() const { return highs().basisValid(); }
  bool primalValuesValid() const { return highs().primalValuesValid(); }
  bool dualValuesValid() const { return highs().dualValuesValid(); }
  LpReturn clearSolverState() { return lpReturn(highs().clearSolver()); }
  LpReturn currentSolveState(LpSolveResult& state) const {
    return solveState(state);
  }
  double dualFeasibilityTolerance() const {
    return highs().getOptions().dual_feasibility_tolerance;
  }
  LpSolveDefaults solveDefaults() const {
    return solveDefaultsOf(highs().getOptions());
  }
  LpMethod resolvedMethod(LpMethod method) const {
    return effectiveMethodOf(highs().getOptions(), method);
  }
  LpReturn getFarkasRay(bool& has_ray, LpSparseVector& multipliers) {
    return farkasRay(has_ray, multipliers);
  }
  bool hasFactorization() const { return highs().hasInvert(); }
  const double* dualEdgeWeights() const { return highs().getDualEdgeWeights(); }
  LpReturn saveIterate() { return lpReturn(highs().putIterate()); }
  LpReturn restoreIterate() { return lpReturn(highs().getIterate()); }
  LpReturn saveIterateForHints(uint32_t hints) {
    return highs().putRetainedIterate(hints) == HighsStatus::kOk
               ? LpReturn::kOk
               : LpReturn::kWarning;
  }
  bool hintedIterateSaved() const { return highs().retainedIterateSaved(); }
  size_t retainedBytes() const { return highs().simplexRetainedBytes(); }
  void deferDualExport() { highs().deferSimplexDualExport(); }

  // ---- Set-up --------------------------------------------------------------
  HighsStatus setHighsOptionValue(const std::string& name, bool value) {
    return setOption(name, value);
  }
  HighsStatus setHighsOptionValue(const std::string& name, HighsInt value) {
    return setOption(name, value);
  }
  HighsStatus setHighsOptionValue(const std::string& name, double value) {
    return setOption(name, value);
  }
  HighsStatus setHighsOptionValue(const std::string& name,
                                  const std::string& value) {
    return setOption(name, value);
  }
  HighsStatus setHighsOptionValue(const std::string& name, const char* value) {
    return setOption(name, std::string(value));
  }
  void initializeSingleThreadedProfiling(HighsProfiling* profiling) {
    highs().initializeSingleThreadedProfiling(profiling);
  }
  const BeersSimplexClass& routeClass() const { return highs().simplexClass(); }
  LpReturn loadHighsLp(const HighsLp& lp) { return loadLp(lp); }
  LpReturn loadHighsLp(HighsLp&& lp) { return loadLp(std::move(lp)); }
  // A copy by the object LP's copy recipe (BeersObjectLp::copyFrom).
  std::unique_ptr<BeersTestLp> clone() {
    std::unique_ptr<BeersTestLp> copy(new BeersTestLp());
    copy->copyFrom(*this);
    return copy;
  }
};

// A new test LP; with `engine_routes` its class takes the engine's routes
// (the node route's states and the cleanup lane).
inline std::unique_ptr<BeersTestLp> makeTestLp(bool engine_routes) {
  std::unique_ptr<BeersTestLp> lp(new BeersTestLp());
  if (engine_routes) lp->takeEngineRoutes();
  return lp;
}

// A new test LP set up as the MIP sets up its routed LPs
// (BeersObjectLp::setUpRouted with the host's options).
inline std::unique_ptr<BeersTestLp> makeRoutedTestLp(const HighsOptions& host) {
  std::unique_ptr<BeersTestLp> lp(new BeersTestLp());
  lp->setUpRouted(host);
  return lp;
}

#endif
