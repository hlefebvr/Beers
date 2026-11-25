/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/BeersLpBackend.h
 * @brief The node-engine composite: Beers LP over one standard backend.
 *
 * BeersLpBackend is an LpSolverInterface that owns a standard backend (any
 * LpSolverInterface: the bootstrap and every solve the engine does not
 * take) and Beers LP's routes of the LP (BeersLpRoutes, with the standard
 * backend as their host):
 *
 *  - the node route (BeersLpRoute.h): pair-tree node LPs, their separation
 *    re-solves and the complementarity probe re-solves (hints
 *    kLpHintBilevelPairTree / kLpHintComplProbe), and the auxiliary LPs of
 *    the primal heuristics (kLpHintAuxiliary);
 *  - the cleanup lane (BeersLpCleanupLane.h): the lambda-cleanup and face LPs
 *    (kLpHintBilevelCleanup, with kLpHintFaceLp for the face LP).
 *
 * It owns the routing, the engine checkpoints and kept starts, the edit
 * log, the fallback protocol (a declined request is answered by the
 * standard backend in the same call, warm from the engine's basis) and the
 * engine's effort charge (a clock of its own: effort() is the standard
 * backend's clock plus that charge).  Every edit is forwarded to the
 * standard backend, so
 * its model is always current; the engine reads that model through the
 * neutral views (no copy per solve).  The standard backend reports changes
 * made through its own backend-specific set-up to this composite
 * (setDelegateOwner / onDelegateEvent).
 *
 * Contract, routes and mechanics: beers/docs/beers_lp.md;
 * the interface side: beers/docs/lp_solver_interface.md.
 * This header names no engine type; the routes are private units.
 */
#ifndef LP_IFACE_BEERS_LP_BACKEND_H_
#define LP_IFACE_BEERS_LP_BACKEND_H_

#include <cstdint>
#include <memory>
#include <vector>

#include "beers/lp_iface/BeersLpRoutes.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "beers/lp_iface/LpSolverInterface.h"

class BeersLpBackend : public LpSolverInterface {
 public:
  // Takes `standard` over (non-null).  Both routes start on; the creator
  // applies the cleanup-lane control with enableCleanup
  // (createRoutedLpSolver), the report and cache settings come from the
  // environment (BeersLpAdapterConfig).
  explicit BeersLpBackend(std::unique_ptr<LpSolverInterface> standard);
  ~BeersLpBackend() override;

  // The composite behind `solver` (checks kind()), or nullptr.
  static BeersLpBackend* from(LpSolverInterface* solver);
  static const BeersLpBackend* from(const LpSolverInterface* solver);

  LpSolverInterface& standard() { return *standard_; }
  const LpSolverInterface& standard() const { return *standard_; }

  // ---- LpSolverInterface -------------------------------------------------
  LpBackendKind kind() const override;
  uint32_t capabilities() const override;
  std::unique_ptr<LpSolverInterface> clone() const override;
  LpReturn configure(const LpSettings& settings) override;
  double dualFeasibilityTolerance() const override;
  LpSolveDefaults solveDefaults() const override;
  LpMethod resolvedMethod(LpMethod method) const override;
  int nativeStatusCode(LpStatus status) const override;
  LpSolverInterface* standardSolver() override;
  const LpSolverInterface* standardSolver() const override;
  bool nativeSolveRequired() const override;
  bool onDelegateEvent(LpDelegateEvent event) override;
  bool honoursWorkLimit(LpMethod method,
                        LpToggle crossover = LpToggle::kDefault) const override;
  bool countsAllWork(LpMethod method,
                     LpToggle crossover = LpToggle::kDefault) const override;
  bool honoursInterrupt(LpMethod method) const override;

  LpReturn loadModel(const LpModel& model) override;
  LpReturn loadModel(LpModel&& model) override;
  LpIndex numCols() const override;
  LpIndex numRows() const override;
  LpSense objectiveSense() const override;
  double objectiveOffset() const override;
  LpReturn getColCosts(LpIndex from, LpIndex to, double* cost) const override;
  LpReturn getColBounds(LpIndex from, LpIndex to, double* lower,
                        double* upper) const override;
  LpReturn getRowBounds(LpIndex from, LpIndex to, double* lower,
                        double* upper) const override;
  LpReturn getColumn(LpIndex col, std::vector<LpIndex>& index,
                     std::vector<double>& value) const override;
  LpReturn getRow(LpIndex row, std::vector<LpIndex>& index,
                  std::vector<double>& value) const override;
  LpCount numNonzeros() const override;
  const double* colCostData() const override;
  const double* colLowerData() const override;
  const double* colUpperData() const override;
  const double* rowLowerData() const override;
  const double* rowUpperData() const override;
  bool colwiseMatrixData(const LpIndex*& start, const LpIndex*& index,
                         const double*& value) const override;
  LpReturn getModel(LpModel& model) const override;

  LpReturn changeObjectiveSense(LpSense sense) override;
  LpReturn changeObjectiveOffset(double offset) override;
  LpReturn changeColCosts(LpIndex num, const LpIndex* cols,
                          const double* cost) override;
  LpReturn changeColCostsRange(LpIndex from, LpIndex to,
                               const double* cost) override;
  LpReturn changeColBounds(LpIndex num, const LpIndex* cols,
                           const double* lower, const double* upper) override;
  LpReturn changeColBoundsRange(LpIndex from, LpIndex to, const double* lower,
                                const double* upper) override;
  LpReturn changeRowBounds(LpIndex num, const LpIndex* rows,
                           const double* lower, const double* upper) override;
  LpReturn changeRowBoundsRange(LpIndex from, LpIndex to, const double* lower,
                                const double* upper) override;
  LpReturn changeCoefficient(LpIndex row, LpIndex col, double value) override;
  LpReturn addRows(LpIndex num, const double* lower, const double* upper,
                   LpIndex num_nz, const LpIndex* start, const LpIndex* index,
                   const double* value) override;
  LpReturn addCols(LpIndex num, const double* cost, const double* lower,
                   const double* upper, LpIndex num_nz, const LpIndex* start,
                   const LpIndex* index, const double* value) override;
  LpReturn deleteRowsRange(LpIndex from, LpIndex to) override;
  LpReturn deleteRowsMask(LpIndex* mask) override;
  LpReturn deleteColsRange(LpIndex from, LpIndex to) override;
  LpReturn deleteColsMask(LpIndex* mask) override;

  LpReturn getBasis(LpBasis& basis) const override;
  LpReturn setBasis(const LpBasis& basis) override;
  bool basisValid() const override;
  LpBasisStatus colBasisStatus(LpIndex col) const override;
  LpBasisStatus rowBasisStatus(LpIndex row) const override;
  LpReturn clearSolverState() override;
  LpReturn currentSolveState(LpSolveResult& state) const override;

  bool primalValuesValid() const override;
  bool dualValuesValid() const override;
  const std::vector<double>& colValues() const override;
  const std::vector<double>& colDuals() const override;
  const std::vector<double>& rowValues() const override;
  const std::vector<double>& rowDuals() const override;
  double objectiveValue() const override;
  std::vector<double>& mutableColValues() override;
  std::vector<double>& mutableColDuals() override;
  void deferDualExport() override;

  LpReturn getFarkasRay(bool& has_ray, LpSparseVector& multipliers) override;
  bool hasFactorization() const override;
  const LpIndex* basicHeader() const override;
  LpReturn basisInverseRow(LpIndex position, LpSparseVector& row) override;
  LpReturn basisInverseRowDense(LpIndex position, double* row) override;
  LpReturn tableauRow(LpIndex position, LpSparseVector& row,
                      const LpSparseVector* binv_row = nullptr) override;
  LpReturn tableauRowDense(LpIndex position, double* row,
                           const double* binv_row = nullptr) override;
  LpReturn tableauColumn(LpIndex col, LpSparseVector& column) override;
  LpReturn setPrimalStart(LpIndex num, const double* col_values) override;
  // The engine makes no steepest-edge claim: nullptr while it holds the
  // current state.
  const double* dualEdgeWeights() const override;
  LpReturn saveIterate() override;
  LpReturn restoreIterate() override;
  void notifyExternalChange(uint32_t changes) override;
  // saveIterateForHints keeps the live engine's state as the checkpoint
  // when the engine answered the last solve (the complementarity probe's
  // pass base); otherwise no checkpoint is held.
  // leaveHintedRoute releases the live engine WITHOUT handing its basis to
  // the standard backend (the probe route guard): the next standard solve
  // continues from that backend's own iterate.
  LpReturn saveIterateForHints(uint32_t hints) override;
  bool hintedIterateSaved() const override;
  void leaveHintedRoute() override;
  void keepStart(LpStartTag& tag) override;
  void releaseStart(const LpStartTag& tag) override;
  void preferStart(const LpStartTag& tag) override;
  size_t retainedBytes() const override;
  bool routesHints(uint32_t hints) const override;

  // ---- Engine diagnostics and switches (BeersLpRoutes) ---------------------
  BeersLpRoutes& routes() { return routes_; }
  const BeersLpRoutes& routes() const { return routes_; }
  const BeersLpNodeStats& nodeStats() const { return routes_.nodeStats(); }
  beers::lp::DualSimplex* nodeEngine() { return routes_.nodeEngine(); }
  void reportRoutes() { routes_.reportRoutes(); }
  void setReportLevel(int level) { routes_.setReportLevel(level); }
  int64_t sharedSnapshots() const { return routes_.sharedSnapshots(); }
  void enableNodeLp(bool on) { routes_.enableNodeLp(on); }
  const BeersLpCleanupStats& cleanupStats() const {
    return routes_.cleanupStats();
  }
  const beers::lp::DualSimplex* cleanupEngine() const {
    return routes_.cleanupEngine();
  }
  void enableCleanup(bool on) { routes_.enableCleanup(on); }
  bool cleanupEnabled() const { return routes_.cleanupEnabled(); }
  void setAuxiliaryClass(LpRouteClass cls) { routes_.setAuxiliaryClass(cls); }
  void failColdStagesForTesting(int stages) {
    routes_.failColdStagesForTesting(stages);
  }

 protected:
  LpReturn solveNative(const LpSolveRequest& request, double native_work_stop,
                       LpSolveResult& result) override;
  // The standard backend's clock (its own solver's work) plus the
  // engine's charge, which this composite books itself (chargeEngine).
  double nativeEffort() const override {
    return standard_->effort() + engine_effort_;
  }
  double nativeEffortPerUnit() const override { return 1.0; }

 private:
  // The routes' host: the standard backend (model views, settings, its
  // basis as the store between engine states, LP presolve) and this
  // composite's clock.
  class Host final : public BeersLpRouteHost {
   public:
    explicit Host(BeersLpBackend& backend) : b_(backend) {}
    LpIndex numCols() const override { return s().numCols(); }
    LpIndex numRows() const override { return s().numRows(); }
    LpSense objectiveSense() const override { return s().objectiveSense(); }
    LpCount numNonzeros() const override { return s().numNonzeros(); }
    const double* colCostData() const override { return s().colCostData(); }
    const double* colLowerData() const override { return s().colLowerData(); }
    const double* colUpperData() const override { return s().colUpperData(); }
    const double* rowLowerData() const override { return s().rowLowerData(); }
    const double* rowUpperData() const override { return s().rowUpperData(); }
    LpReturn getModel(LpModel& model) const override {
      return s().getModel(model);
    }
    LpSolveDefaults solveDefaults() const override {
      return s().solveDefaults();
    }
    LpMethod resolvedMethod(LpMethod method) const override {
      return s().resolvedMethod(method);
    }
    bool nativeSolveRequired() const override {
      return s().nativeSolveRequired();
    }
    int nativeStatusCode(LpStatus status) const override {
      return s().nativeStatusCode(status);
    }
    LpBackendKind kind() const override { return s().kind(); }
    bool basisValid() const override { return s().basisValid(); }
    LpReturn getBasis(LpBasis& basis) const override {
      return s().getBasis(basis);
    }
    LpReturn setBasis(const LpBasis& basis) override {
      return b_.standard_->setBasis(basis);
    }
    bool reducesModels() const override {
      return (s().capabilities() & kLpCapabilityReduction) != 0;
    }
    LpReturn reduceModel(double time_limit, LpReduction& reduction) override {
      return b_.standard_->reduceModel(time_limit, reduction);
    }
    LpReturn expandReduced(const LpBasis& reduced_basis,
                           const std::vector<double>& col_value_reduced,
                           const std::vector<double>& col_dual_reduced,
                           const std::vector<double>& row_dual_reduced,
                           LpBasis& basis,
                           std::vector<double>& col_value) override {
      return b_.standard_->expandReduced(reduced_basis, col_value_reduced,
                                         col_dual_reduced, row_dual_reduced,
                                         basis, col_value);
    }
    void releaseReduction() override { b_.standard_->releaseReduction(); }
    void clearSolverState() override { b_.standard_->clearSolverState(); }
    double effort() const override { return b_.effort(); }
    void chargeEngine(double native_effort) override {
      b_.engine_effort_ += native_effort;
    }

   private:
    const LpSolverInterface& s() const { return *b_.standard_; }
    BeersLpBackend& b_;
  };

  std::unique_ptr<LpSolverInterface> standard_;
  // The engine's charge since construction, part of nativeEffort().
  double engine_effort_ = 0;
  Host host_;
  BeersLpRoutes routes_;
};

#endif  // LP_IFACE_BEERS_LP_BACKEND_H_
