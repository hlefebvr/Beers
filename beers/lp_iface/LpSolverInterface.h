/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_iface/LpSolverInterface.h
 * @brief Solver-neutral LP interface: one resident LP, edited and re-solved.
 *
 * Contract, capability model, effort normalisation, ownership, the access
 * rule for backend-specific configuration, and the per-backend mapping of
 * every call: beers/docs/lp_solver_interface.md.
 *
 * Ownership.  One instance per LP per worker.  An instance is not
 * thread-safe and shares no mutable state with any other instance; it may be
 * created on one thread and solved on another, never used by two at once.
 *
 * Validity of returned references and pointers (solution vectors, the
 * model views *Data() and colwiseMatrixData(), basicHeader(),
 * dualEdgeWeights()): until the next mutating call on the same instance (any edit, setBasis, clearSolverState, solve,
 * restoreIterate, loadModel, configure).
 */
#ifndef LP_IFACE_LP_SOLVER_INTERFACE_H_
#define LP_IFACE_LP_SOLVER_INTERFACE_H_

#include <memory>
#include <string>
#include <vector>

#include "beers/lp_iface/LpSolverTypes.h"

class LpSolverInterface {
 public:
  virtual ~LpSolverInterface();
  LpSolverInterface(const LpSolverInterface&) = delete;
  LpSolverInterface& operator=(const LpSolverInterface&) = delete;

  // ---- Identity and capabilities ---------------------------------------
  // Backend-specific set-up is reached by checking kind() and casting to the
  // concrete backend class (rule in the design note).
  virtual LpBackendKind kind() const = 0;
  // LpCapability bits.  Constant over the instance's lifetime.
  virtual uint32_t capabilities() const = 0;
  bool hasCapability(LpCapability capability) const {
    return (capabilities() & capability) != 0;
  }

  // ---- Lifecycle --------------------------------------------------------
  // Same backend, same configuration, same model, same basis (if valid);
  // no solution, effort counter starting at zero.
  virtual std::unique_ptr<LpSolverInterface> clone() const = 0;
  // Changes settings for the solves that follow.  It does not invalidate
  // the results of the last solve: the status, the objective, the solution
  // vectors and the basis read after configure() are the ones read before
  // it, until the next other mutating call.  A caller may tighten a
  // tolerance for one solve and restore it before it reads the answer.
  // This is a promise about the values: references and pointers taken
  // before configure() are read again after it (validity rule above).
  virtual LpReturn configure(const LpSettings& settings) = 0;
  // The dual feasibility tolerance solves use (whatever set it: configure()
  // or the backend's own set-up).
  virtual double dualFeasibilityTolerance() const = 0;
  // Tolerances, iteration and time limit, drop threshold a solve uses where
  // its request sets none (LpSolveDefaults).  Default: the dual tolerance,
  // everything else unknown or none.
  virtual LpSolveDefaults solveDefaults() const;
  // The method a solve with `method` runs: an explicit method as given (or
  // what an overriding configuration makes of it), kDefault resolved to the
  // configured one.  kDefault back: the backend cannot tell.
  virtual LpMethod resolvedMethod(LpMethod method) const { return method; }
  // The backend's raw status code (LpSolveResult::native_status) for an
  // outcome its own solver would report as `status`; -1: none.  Lets a
  // composite label its specialised solver's results in the standard
  // solver's codes.  Default: -1.
  virtual int nativeStatusCode(LpStatus) const { return -1; }

  // ---- Composition --------------------------------------------------------
  // A backend may answer some solves with a specialised solver of its own
  // over a standard backend it owns (a composite).  standardSolver() is
  // that standard backend, or this backend itself (the default).
  // Backend-specific set-up (kind() and cast) goes through it.
  virtual LpSolverInterface* standardSolver() { return this; }
  virtual const LpSolverInterface* standardSolver() const { return this; }
  // The next solve must be answered by this backend's own solver: an
  // instrument or callback is armed on it, or its model has crossed
  // bounds.  Default: false.
  virtual bool nativeSolveRequired() const { return false; }
  // Work another solver did for this instance (a composite's specialised
  // solver), in this backend's native effort: part of effort() from now
  // on.  false: the backend books no external work (the caller keeps it).
  virtual bool addExternalEffort(double native_effort);
  // effort() without the external work booked with addExternalEffort().
  virtual double ownEffort() const { return effort(); }
  // The composite that owns this backend as its standard solver (nullptr:
  // none).  The backend reports changes made through its backend-specific
  // set-up, and raw hand-outs of its native solver, to the owner
  // (onDelegateEvent), which never forwards them back.
  void setDelegateOwner(LpSolverInterface* owner) { delegate_owner_ = owner; }
  // An owned backend's event.  For kRawRead / kRawWrite: true asks the
  // backend to re-solve natively before it hands the native solver out (the
  // owner's specialised solver answered the last solve).  Default: false.
  virtual bool onDelegateEvent(LpDelegateEvent event);

  // ---- Model ------------------------------------------------------------
  // Replace the model.  kError (instance untouched) if !model.consistent().
  virtual LpReturn loadModel(const LpModel& model) = 0;
  // Same; the backend may take the vectors over.
  virtual LpReturn loadModel(LpModel&& model) = 0;

  // Queries of the current model, unscaled.  Range forms: [from, to]
  // inclusive; output arrays have to - from + 1 entries.
  virtual LpIndex numCols() const = 0;
  virtual LpIndex numRows() const = 0;
  virtual LpSense objectiveSense() const = 0;
  virtual double objectiveOffset() const = 0;
  virtual LpReturn getColCosts(LpIndex from, LpIndex to,
                               double* cost) const = 0;
  virtual LpReturn getColBounds(LpIndex from, LpIndex to, double* lower,
                                double* upper) const = 0;
  virtual LpReturn getRowBounds(LpIndex from, LpIndex to, double* lower,
                                double* upper) const = 0;
  // Nonzeros of column `col` of A (row indices) or of row `row` (column
  // indices); the vectors are resized to the nonzero count.
  virtual LpReturn getColumn(LpIndex col, std::vector<LpIndex>& index,
                             std::vector<double>& value) const = 0;
  virtual LpReturn getRow(LpIndex row, std::vector<LpIndex>& index,
                          std::vector<double>& value) const = 0;
  // Number of nonzeros of A.
  virtual LpCount numNonzeros() const = 0;
  // Read-only views of the current column costs and bounds (numCols()
  // entries) and row bounds (numRows() entries): no copy.  Valid until the
  // next mutating call.  They show the model as the backend holds it now,
  // including any change the backend made itself during a solve.  A backend
  // without native arrays keeps a cache.
  virtual const double* colCostData() const = 0;
  virtual const double* colLowerData() const = 0;
  virtual const double* colUpperData() const = 0;
  virtual const double* rowLowerData() const = 0;
  virtual const double* rowUpperData() const = 0;
  // Read-only view of A column-wise, no copy: column j holds row indices
  // index[start[j] .. start[j + 1]) with values value[...], in the
  // backend's entry order (the order getColumn() reports).  That order is
  // unspecified (each backend documents its own); callers must not
  // infer a row's identity from its position in the column.  Valid until the
  // next mutating call.  Required of every backend (the node LP reads A
  // only through it): one without native column-wise arrays serves it from
  // a cache it rebuilds after structural edits.  Returns true; false means
  // the backend failed (pointers untouched).
  virtual bool colwiseMatrixData(const LpIndex*& start, const LpIndex*& index,
                                 const double*& value) const = 0;
  // The whole current model.  The default assembles it from the queries
  // above (getColumn for A, so each column keeps the backend's entry order).
  virtual LpReturn getModel(LpModel& model) const;

  // ---- Edits ------------------------------------------------------------
  // Invalid bounds: a lower bound of +infinity or an upper bound of
  // -infinity (lpBoundsValid) makes a load, a bound edit or an add refuse
  // with kError and leave the model unchanged.
  // Crossed bounds (lower > upper) are accepted by every load and edit
  // (kOk, or kWarning: a backend may warn), and
  // the views and queries report them as given.  While a row or column
  // crosses by at least the primal feasibility tolerance, the next solve
  // returns kInfeasible with no ray, no iterations and 0 work, and may drop
  // the basis.  A narrower crossing may be solved with the bounds made
  // consistent; the views may then show either the bounds as given or what
  // the backend solved.  The tolerance is the backend's primal feasibility
  // tolerance, whose default differs between backends: configure it
  // (LpSettings) where the verdict on a narrow crossing matters.  This
  // holds for every request, hints included.
  virtual LpReturn changeObjectiveSense(LpSense sense) = 0;
  virtual LpReturn changeObjectiveOffset(double offset) = 0;
  // Set forms: indices in any order, no duplicates.  Range forms: [from, to]
  // inclusive, data indexed from 0.
  virtual LpReturn changeColCosts(LpIndex num, const LpIndex* cols,
                                  const double* cost) = 0;
  virtual LpReturn changeColCostsRange(LpIndex from, LpIndex to,
                                       const double* cost) = 0;
  virtual LpReturn changeColBounds(LpIndex num, const LpIndex* cols,
                                   const double* lower,
                                   const double* upper) = 0;
  virtual LpReturn changeColBoundsRange(LpIndex from, LpIndex to,
                                        const double* lower,
                                        const double* upper) = 0;
  virtual LpReturn changeRowBounds(LpIndex num, const LpIndex* rows,
                                   const double* lower,
                                   const double* upper) = 0;
  virtual LpReturn changeRowBoundsRange(LpIndex from, LpIndex to,
                                        const double* lower,
                                        const double* upper) = 0;
  virtual LpReturn changeCoefficient(LpIndex row, LpIndex col,
                                     double value) = 0;
  // Row-wise CSR (start has num entries).
  virtual LpReturn addRows(LpIndex num, const double* lower,
                           const double* upper, LpIndex num_nz,
                           const LpIndex* start, const LpIndex* index,
                           const double* value) = 0;
  // Column-wise CSC (start has num entries).
  virtual LpReturn addCols(LpIndex num, const double* cost,
                           const double* lower, const double* upper,
                           LpIndex num_nz, const LpIndex* start,
                           const LpIndex* index, const double* value) = 0;
  virtual LpReturn deleteRowsRange(LpIndex from, LpIndex to) = 0;
  // In: mask[i] = 1 deletes row i.  Out: mask[i] = new index or -1.
  virtual LpReturn deleteRowsMask(LpIndex* mask) = 0;
  virtual LpReturn deleteColsRange(LpIndex from, LpIndex to) = 0;
  virtual LpReturn deleteColsMask(LpIndex* mask) = 0;

  // ---- Basis and solver state --------------------------------------------
  // Fills `basis` (reusing its capacity).  basis.valid = false if none.
  virtual LpReturn getBasis(LpBasis& basis) const = 0;
  virtual LpReturn setBasis(const LpBasis& basis) = 0;
  virtual bool basisValid() const = 0;
  // Status of one column / row in the current basis, without copying it.
  // Precondition: basisValid().  After an edit that may invalidate the
  // basis the result is backend-defined; callers check basisValid() first.
  virtual LpBasisStatus colBasisStatus(LpIndex col) const = 0;
  virtual LpBasisStatus rowBasisStatus(LpIndex row) const = 0;
  // Drop basis, factorization and solution; the next solve is cold.
  virtual LpReturn clearSolverState() = 0;

  // ---- Solve --------------------------------------------------------------
  // Non-virtual: the one place work units are converted to native effort
  // (request.work_limit / work_deadline) and native effort back to units
  // (result.work).  Calls solveNative().  Also stores lastResult().
  //
  // Refused before any work (kError, native_status = -1, no side effect):
  // a finite work_limit or work_deadline for which
  // honoursWorkLimit(request.method, request.crossover) is false, and an
  // interrupt flag with a method for which honoursInterrupt() is false.
  LpReturn solve(const LpSolveRequest& request, LpSolveResult& result);

  // Whether a solve with `method` stops at the request's work limit, and
  // whether it polls the request's interrupt flag.  kDefault asks about the
  // method the configuration selects; a configuration that lets the backend
  // choose counts only if every method it may pick honours the limit.
  //
  // A backend may count only part of a method's work (each backend
  // documents which part).  A method honours the work limit when it stops
  // within its counted part once that passes the limit; the uncounted part
  // runs to its own limits (iterations, time).  `crossover` is the
  // request's crossover toggle (kDefault: the configured one), which can
  // decide whether a counted part runs at all.  A backend that counts all
  // of a method's work is stricter, and conforms.
  virtual bool honoursWorkLimit(
      LpMethod method, LpToggle crossover = LpToggle::kDefault) const = 0;
  // Whether a solve with `method` (and `crossover`, as above) counts ALL of
  // its work, so that an honoured work limit bounds the whole solve rather
  // than only its counted part.  false for a method that counts nothing.
  virtual bool countsAllWork(
      LpMethod method, LpToggle crossover = LpToggle::kDefault) const = 0;
  virtual bool honoursInterrupt(LpMethod method) const = 0;
  const LpSolveResult& lastResult() const { return last_result_; }
  // The most recent solve's outcome as the backend reports it NOW.  An edit,
  // a basis change or clearSolverState() may invalidate it (which ones is
  // backend-defined, as it is for the solution vectors): status kNotSolved
  // and the scalars "unknown".  Returns kOk while the backend's solve
  // information is current, kWarning once it has been invalidated, and
  // kWarning with kNotSolved before any model is loaded or solved.
  // lastResult() is the snapshot taken when the solve returned and does not
  // change.  `work` and `seconds` are 0.
  virtual LpReturn currentSolveState(LpSolveResult& state) const = 0;

  // ---- Results of the last solve ----------------------------------------
  virtual bool primalValuesValid() const = 0;
  virtual bool dualValuesValid() const = 0;
  virtual const std::vector<double>& colValues() const = 0;
  virtual const std::vector<double>& colDuals() const = 0;  // reduced costs
  virtual const std::vector<double>& rowValues() const = 0;  // activities
  virtual const std::vector<double>& rowDuals() const = 0;
  virtual double objectiveValue() const = 0;
  // The same storage as colValues() / colDuals(), writable, for a caller
  // that post-processes the last solution in place (a repaired point,
  // corrected degenerate duals).  The edit is what the accessors return
  // until the next mutating call.  It may also be seen by the backend until
  // its next solve: the storage can be the backend's own solution, from
  // which a solve without a valid basis may build its starting basis.
  // Edit only values the caller would hand the backend anyway.
  virtual std::vector<double>& mutableColValues() = 0;
  virtual std::vector<double>& mutableColDuals() = 0;
  // The caller reads the primal values of the last solve and may not read
  // its duals.  A backend that exports lazily may postpone the dual export
  // to the first colDuals() / rowDuals(); the values read then are the
  // ones an immediate export would have returned.  Default: nothing.
  virtual void deferDualExport() {}

  // ---- Effort --------------------------------------------------------------
  // Cumulative work this instance has done, in LP work units: native effort
  // divided by nativeEffortPerUnit().  Monotone; never reset by edits.  The
  // unit's calibration is in the design note.  Work outside the counted
  // part of a method (honoursWorkLimit) may not be counted (it may add 0).
  double effort() const { return nativeEffort() / nativeEffortPerUnit(); }

  // ---- Optional: model reduction (kLpCapabilityReduction) ----------------
  // The backend's LP presolve and postsolve without a solve, for a
  // composite whose own solver answers a cold request behind them.
  // reduceModel reduces the current model within `time_limit` wall seconds
  // (kLpInf: none) and keeps what expandReduced needs until the next
  // reduceModel, releaseReduction or model change; the model, the basis
  // and the solver state stay as they are.  expandReduced maps an optimal
  // primal-dual solution and basis of the reduced model (duals and
  // statuses in the reduced model's minimisation sense) back: `basis` is a
  // basis of the current model (valid, statuses refined to the bounds the
  // values sit at; not installed), `col_value` its column values.  The
  // basis is the one an exact solve would call optimal; rounding may
  // leave it short of that, so the caller re-solves from it.  Without
  // the capability both return kError.
  virtual LpReturn reduceModel(double time_limit, LpReduction& reduction);
  virtual LpReturn expandReduced(const LpBasis& reduced_basis,
                                 const std::vector<double>& col_value_reduced,
                                 const std::vector<double>& col_dual_reduced,
                                 const std::vector<double>& row_dual_reduced,
                                 LpBasis& basis,
                                 std::vector<double>& col_value);
  virtual void releaseReduction() {}

  // ---- Optional: Farkas ray (kLpCapabilityFarkasRay) ---------------------
  // After kInfeasible: multipliers w over rows such that the aggregated row
  // (w^T A) x <= sum_i w_i * (w_i > 0 ? row_upper_i : row_lower_i) has no
  // solution in the column box.
  // A ray may be absent even after kInfeasible (infeasibility proved
  // without one, e.g. by presolve): has_ray = false, returns kOk.
  // Without the capability: has_ray = false, returns kWarning (refusal).
  virtual LpReturn getFarkasRay(bool& has_ray, LpSparseVector& multipliers);

  // ---- Optional: tableau (kLpCapabilityTableau) --------------------------
  // True when the backend holds a factorization; the other tableau queries
  // need one.  It may be false after setBasis or after any edit (until the
  // next solve); when true it describes the current basis and matrix.
  virtual bool hasFactorization() const;
  // Variable index of the basic variable at each basis position (size
  // num_row), or nullptr.
  virtual const LpIndex* basicHeader() const;
  // Row `position` of B^{-1} (dimension num_row).  The logical of row i has
  // column +e_i in B.
  virtual LpReturn basisInverseRow(LpIndex position, LpSparseVector& row);
  // The same row written densely into `row` (num_row entries).  A backend
  // may compute it with another kernel than basisInverseRow(), so the two
  // can differ in the last bits; a caller that mixes them must not assume
  // bitwise equality.  Default: basisInverseRow() scattered.
  virtual LpReturn basisInverseRowDense(LpIndex position, double* row);
  // Structural part of row `position` of B^{-1}[A I] (dimension num_col);
  // binv_row, when given, is that position's basisInverseRow() result
  // (dimension num_row, else kError with `row` left empty).
  virtual LpReturn tableauRow(LpIndex position, LpSparseVector& row,
                              const LpSparseVector* binv_row = nullptr);
  // Dense form of tableauRow(): `row` gets all num_col entries; binv_row,
  // when given, is that position's basisInverseRowDense() result (num_row
  // entries).  Default: tableauRow() scattered.
  virtual LpReturn tableauRowDense(LpIndex position, double* row,
                                   const double* binv_row = nullptr);
  // B^{-1} a_col (dimension num_row, indexed by basis position).  The
  // nonzeros are listed in the order the backend produced them, as for
  // basisInverseRow(): deterministic for a given instance and solve
  // history, so a caller may break ties by it.
  virtual LpReturn tableauColumn(LpIndex col, LpSparseVector& column);

  // ---- Optional: primal start (kLpCapabilityPrimalStart) ----------------
  // Column values (num == numCols()) the next solve starts from: the
  // instance drops its basis and solution, and the backend builds its
  // starting basis from the point (a crash hint; the point need not be
  // feasible, and the result contract is unchanged).  kError (instance
  // untouched) for a wrong size, an empty model or a null pointer.
  // Without the capability: kWarning, nothing done (the solve starts as it
  // would).  A backend may use the start only in some methods (and then
  // prefer one of them for kDefault; design note); an explicit method that
  // ignores it solves as without one.
  virtual LpReturn setPrimalStart(LpIndex num, const double* col_values);

  // ---- Optional: dual edge weights (kLpCapabilityDualEdgeWeights) --------
  // Weights in basis-position order, or nullptr.
  virtual const double* dualEdgeWeights() const;

  // ---- Iterate snapshot (kLpCapabilityIterateSnapshot) -------------------
  // With the capability: basis + factorization + edge weights.  Without it
  // the base class keeps an LpBasis and restores it with setBasis(): same
  // vertex, refactorised, edge weights as setBasis() leaves them.
  virtual LpReturn saveIterate();
  virtual LpReturn restoreIterate();

  // ---- Optional: hinted-route checkpoints ---------------------------------
  // For a backend that answers requests carrying certain hints with a
  // specialised solver of its own (LpSolveRoute).  A backend without one
  // keeps the defaults: nothing saved, nothing to leave.
  //
  // saveIterate() for re-solves that will carry `hints`: the backend may
  // first hand the current iterate (after an Optimal solve) to the solver
  // that answers such requests, so that restoreIterate() reinstates it
  // there.  kOk: such a checkpoint is held.  kWarning: the backend has no
  // route for `hints` (or cannot hand the iterate over); nothing is saved
  // and an earlier checkpoint is left as it was.
  virtual LpReturn saveIterateForHints(uint32_t hints);
  // A checkpoint taken by saveIterateForHints() is still held (edits that
  // invalidate it, raw access or a reload drop it).
  virtual bool hintedIterateSaved() const;
  // The caller stops sending requests the specialised solver answers (a
  // route decision of its own, e.g. a measured comparison).  The next solve
  // continues from the standard solver's own last iterate instead of the
  // specialised solver's current one; a saveIterateForHints() checkpoint
  // stays.  Call only between solves whose results have been read.
  virtual void leaveHintedRoute();
  // Whether solves carrying all of these hints may be answered by a
  // specialised solver of this backend (the route is configured on).  A
  // caller may skip the bookkeeping of a route nobody takes.  The default
  // routes nothing.
  virtual bool routesHints(uint32_t hints) const;

  // ---- Optional: starts of queued nodes -----------------------------------
  // A search that sets a node aside names the state its parent's basis came
  // from (LpStartTag); when it takes the node up again it offers that state
  // as the start of the node's next solve.  All three choose starts only:
  // they never change what is optimal, though on a degenerate LP another
  // start may end at another optimal basis.  The default holds no states
  // and does nothing.
  // keepStart(): a later preferStart() may name this state, so a backend
  // that holds solved states may keep it (it may still drop it).  It may
  // set tag.holder: the state is then released once every copy of the tag
  // is gone (a node pruned in the queue, a subtree closed), without a
  // releaseStart().
  virtual void keepStart(LpStartTag& tag);
  // releaseStart(): a hint: this copy of the tag (the node that named the
  // state) is about to go.  A backend that set tag.holder still decides
  // liveness by the holder alone; the hint only says when to look.
  virtual void releaseStart(const LpStartTag& tag);
  // preferStart(): the next node solve may start from the named state
  // instead of the current one, if the backend still holds it and judges
  // it the better start; the node is taken up.
  virtual void preferStart(const LpStartTag& tag);
  // Bytes of solver state the backend retains for later solves (checkpoint
  // caches, kept starts), each shared object counted once; 0 by default.
  // May be read from another thread (the MIP's tree-memory limit).
  virtual size_t retainedBytes() const;

  // ---- Changes made outside the interface --------------------------------
  // Whoever mutates the backend's native solver directly (design note,
  // access rule) reports it here.  LpExternalChange bits.
  virtual void notifyExternalChange(uint32_t changes);

 protected:
  LpSolverInterface();

  // Backend solve.  native_work_stop is the absolute native-effort value at
  // which to stop (kLpInf = none), already reduced from work_limit and
  // work_deadline.  Fills every field of `result` except `work`.
  virtual LpReturn solveNative(const LpSolveRequest& request,
                               double native_work_stop,
                               LpSolveResult& result) = 0;
  // Cumulative native effort of this instance.
  virtual double nativeEffort() const = 0;
  // Native effort per LP work unit (design note, effort normalisation).
  virtual double nativeEffortPerUnit() const = 0;

  // Forget the emulated snapshot (called by implementations on structural
  // edits and loadModel, where a stored basis no longer fits).
  void dropEmulatedIterate();
  // Report `event` to the owning composite, if any (setDelegateOwner);
  // its answer, false without an owner.
  bool notifyDelegateOwner(LpDelegateEvent event) const {
    return delegate_owner_ != nullptr &&
           delegate_owner_->onDelegateEvent(event);
  }

  // The `num` sparse vectors of an addRows/addCols call (start has num
  // entries, the last vector ends at num_nz): starts tiling [0, num_nz],
  // every index in [0, dim), no index twice in one vector, every value
  // finite with |value| < kLpLargeMatrixValue.  O(num + num_nz) amortised.
  // Backends refuse a call that fails it before touching their solver, so
  // a refused add changes nothing.
  bool validAddVectors(LpIndex num, LpIndex num_nz, const LpIndex* start,
                       const LpIndex* index, const double* value,
                       LpIndex dim);
  // The index set of a set-form edit: every index in [0, dim), none twice
  // (the contract's "no duplicates").  O(num), no allocation once the
  // marks have grown to dim.  A backend whose solver does not refuse such
  // a set itself checks it first.
  bool validIndexSet(LpIndex num, const LpIndex* set, LpIndex dim);

 private:
  LpSolveResult last_result_;
  LpBasis emulated_iterate_;
  bool has_emulated_iterate_ = false;
  LpSolverInterface* delegate_owner_ = nullptr;
  // validAddVectors' marks (-1 = unmarked), kept between calls.
  std::vector<LpIndex> add_vector_marks_;
};

// ---- Construction -----------------------------------------------------------
// Defined with the backend (LpSolverFactory.cpp), not in the neutral layer.
//
// A fresh, empty instance of the standard backend: with engine kBeersLp
// wrapped in the Beers LP composite (BeersLpBackend), with kNone alone.
// Backend-specific configuration is applied by the creator afterwards on
// the concrete class, never through this API.
std::unique_ptr<LpSolverInterface> createLpSolver(LpNodeEngine engine);
// The same with defaultLpNodeEngine().
std::unique_ptr<LpSolverInterface> createLpSolver();
// The node engine of a solver created without a selection: kBeersLp, the
// default of the solver option bilevel_node_lp_engine.
LpNodeEngine defaultLpNodeEngine();

#endif  // LP_IFACE_LP_SOLVER_INTERFACE_H_
