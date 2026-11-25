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
 * LpSolverInterface: the bootstrap, the fallback and every solve the
 * engine does not take) and Beers LP's two routes:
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
#include <chrono>
#include <memory>
#include <vector>

#include "beers/lp_iface/LpRouteTally.h"
#include "beers/lp_iface/LpSolverInterface.h"

class BeersLpCleanupLane;
struct BeersLpCleanupStats;
struct BeersLpNodeStats;
namespace beers { namespace lp {
class DualSimplex;
}}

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

  // ---- Engine diagnostics and switches -------------------------------------
  // Counters of the node route (BeersLpRoute.h).
  const BeersLpNodeStats& nodeStats() const;
  // The node route's resident engine, null before its first workspace
  // (tests arm its fault hooks and read its counters).
  beers::lp::DualSimplex* nodeEngine();
  // With BEERS_LP_NODE_LP_REPORT set: the lanes' report lines (BEERS_LP_CLEANUP*,
  // BEERS_LP_NODE_*; BeersLpBackendReport.cpp) to stderr, once per backend; the
  // live workspace's counters join the totals.  The destructor reports for
  // an owner that did not call it.
  void reportRoutes();
  // Label of the BEERS_LP_NODE_* report lines: the owning MIP's sub-MIP level
  // (0 = main MIP), -1 when not set.
  void setReportLevel(int level);
  // Node engine: snapshots that shared their base checkpoint so far.
  int64_t sharedSnapshots() const;
  // The node route and the cleanup lane switched on or off (tests and the
  // creator: createRoutedLpSolver applies bilevel_node_lp_cleanup_lane).
  void enableNodeLp(bool on);
  const BeersLpCleanupStats& cleanupStats() const;
  // The lane's engine (nullptr before its first solve); counters only.
  const beers::lp::DualSimplex* cleanupEngine() const;
  void enableCleanup(bool on);
  bool cleanupEnabled() const;
  // The tally class of this LP's auxiliary requests (kLpHintAuxiliary):
  // the heuristic or model-build step that owns the LP (LpRouteClass::kDvs
  // .. kRounding; any other class is ignored).  clone() keeps it.
  void setAuxiliaryClass(LpRouteClass cls);
  // Test hook (fault injection): the cold route discards the solves of
  // these stages (bit 1 << LpColdStage) as declines.
  void failColdStagesForTesting(int stages);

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
  class BeersLpRoute;
  friend class BeersLpRoute;
  // abandon the live engine, drop the node route's states and workspace
  // and the cleanup lane (structural, option or external changes).
  void dropEngineState();
  // The drop configure() recorded, applied now: called first by every entry
  // that starts new work on the engine state (solves, edits, basis and
  // start changes, checkpoints).  Reads of the last answer do not call it.
  void applyPendingDrop();
  // The payload kind this composite stamps on engine bases (kBeersLp).
  LpBackendKind payloadKind() const;
  // Payload kinds whose tags it reads as its own: kBeersLp, and the standard
  // backend's kind (the tree stores bases in the standard layout and
  // returns them under that kind).
  bool ownsPayload(LpBackendKind kind) const;
  // `basis` as the standard backend takes it: a kBeersLp payload relabelled
  // with the standard backend's kind (a copy in forward_scratch_), any
  // other basis as it is.  A caller's inexact basis keeps its flag: the
  // standard backend repairs it as it would on its own.
  const LpBasis& forStandard(const LpBasis& basis);
  // forStandard for a basis the engine's state produced (the carried basis
  // of a column or coefficient event, a pending engine's statuses, the
  // cold route's postsolved basis), which the next engine solve installs:
  // an inexact one of the current model's size goes over square and marked
  // exact, and a singular one is repaired by the engine's factor at that
  // install (or by the standard solver at its own solve), not by the
  // standard backend's repair.  Square: the first num_row basic variables
  // in column-then-row order stay basic, the others become kNonbasic (the
  // solver places them at a bound), and a basis short of basic variables
  // takes the first nonbasic logicals in row order (the engine's own rule
  // for a basis it installs).
  const LpBasis& engineBasisForStandard(const LpBasis& basis);
  // Start tags across the standard backend.  A standard backend whose
  // basis carries no payload drops the engine tag of a
  // basis handed to it.  The composite remembers the tag of the last
  // tagged basis it handed over and, while the standard backend's basis
  // still has exactly those statuses, stamps it back on what getBasis
  // returns.  A standard backend that keeps payloads
  // returns its own and is left alone.
  void rememberHanded(const LpBasis& basis);
  void restampHanded(LpBasis& basis) const;

  // Book work of the engine (the routes, the cleanup lane, the cold
  // route's reduction) in the units of the standard backend's clock.
  void chargeEngine(double native_effort) { engine_effort_ += native_effort; }

  std::unique_ptr<LpSolverInterface> standard_;
  // The engine's charge since construction, part of nativeEffort().
  double engine_effort_ = 0;
  // The node route and the cleanup lane; both always exist.
  std::unique_ptr<BeersLpRoute> route_;
  std::unique_ptr<BeersLpCleanupLane> clean_;
  bool reported_ = false;  // reportRoutes ran
  // Engine state a changed tolerance made stale (configure): the cleanup
  // lane alone (primal tolerance) or both engines (dual tolerance).  It
  // still holds the answer of the last solve, so it is dropped only by
  // applyPendingDrop.
  enum class PendingDrop : uint8_t { kNone, kCleanupLane, kEngines };
  PendingDrop pending_drop_ = PendingDrop::kNone;
  // A request the engine declined is returned unanswered (answerDeclined):
  // status kUnknown, call status kError, no solution.  Until the next solve
  // the results read as invalid, sized to the current model (zero vectors),
  // and currentSolveState() returns that outcome.
  bool unanswered_ = false;
  LpSolveResult unanswered_result_;
  mutable std::vector<double> unanswered_cols_, unanswered_rows_;
  LpReturn answerDeclined(LpCount pivots,
                          std::chrono::steady_clock::time_point whole_start,
                          LpSolveResult& result);
  const std::vector<double>& unansweredVector(bool cols) const;
  // The `standard` row of the route tally for this LP (LpRouteTally.h).
  LpRouteStandardBuffer route_standard_;
  LpBasis forward_scratch_;  // forStandard's copy
  // rememberHanded: the statuses and tag of the last tagged basis handed to
  // the standard backend (handed_.valid false: none).
  LpBasis handed_;
};

#endif  // LP_IFACE_BEERS_LP_BACKEND_H_
