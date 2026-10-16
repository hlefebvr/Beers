/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/LpSolverInterface.h
 * @brief Solver-neutral LP interface: one resident LP, edited and re-solved.
 *
 * Contract, capability model, effort normalisation, ownership, the access
 * rule for backend-specific configuration, and the per-backend mapping of
 * every call: highs/bilevel/docs/lp_solver_interface.md.
 *
 * Ownership.  One instance per LP per worker.  An instance is not
 * thread-safe and shares no mutable state with any other instance; it may be
 * created on one thread and solved on another, never used by two at once.
 *
 * Validity of returned references and pointers (solution vectors,
 * basicHeader(), dualEdgeWeights()): until the next mutating call on the
 * same instance (any edit, setBasis, clearSolverState, solve,
 * restoreIterate, loadModel, configure).
 */
#ifndef LP_IFACE_LP_SOLVER_INTERFACE_H_
#define LP_IFACE_LP_SOLVER_INTERFACE_H_

#include <memory>
#include <string>
#include <vector>

#include "lp_iface/LpSolverTypes.h"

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
  virtual LpReturn configure(const LpSettings& settings) = 0;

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

  // ---- Edits ------------------------------------------------------------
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
  // Drop basis, factorization and solution; the next solve is cold.
  virtual LpReturn clearSolverState() = 0;

  // ---- Solve --------------------------------------------------------------
  // Non-virtual: the one place work units are converted to native effort
  // (request.work_limit / work_deadline) and native effort back to units
  // (result.work).  Calls solveNative().  Also stores lastResult().
  //
  // Refused before any work (kError, native_status = -1, no side effect):
  // a finite work_limit or work_deadline with a method for which
  // honoursWorkLimit() is false, and an interrupt flag with a method for
  // which honoursInterrupt() is false.
  LpReturn solve(const LpSolveRequest& request, LpSolveResult& result);

  // Whether a solve with `method` stops at the request's work limit, and
  // whether it polls the request's interrupt flag.  kDefault asks about the
  // method the configuration selects; a configuration that lets the backend
  // choose counts only if every method it may pick honours the limit.
  virtual bool honoursWorkLimit(LpMethod method) const = 0;
  virtual bool honoursInterrupt(LpMethod method) const = 0;
  const LpSolveResult& lastResult() const { return last_result_; }

  // ---- Results of the last solve ----------------------------------------
  virtual bool primalValuesValid() const = 0;
  virtual bool dualValuesValid() const = 0;
  virtual const std::vector<double>& colValues() const = 0;
  virtual const std::vector<double>& colDuals() const = 0;  // reduced costs
  virtual const std::vector<double>& rowValues() const = 0;  // activities
  virtual const std::vector<double>& rowDuals() const = 0;
  virtual double objectiveValue() const = 0;

  // ---- Effort --------------------------------------------------------------
  // Cumulative work this instance has done, in LP work units: native effort
  // divided by nativeEffortPerUnit().  Monotone; never reset by edits.  The
  // unit's calibration is in the design note.  Work done by a method for
  // which honoursWorkLimit() is false may not be counted (it may add 0).
  double effort() const { return nativeEffort() / nativeEffortPerUnit(); }

  // ---- Optional: Farkas ray (kLpCapabilityFarkasRay) ---------------------
  // After kInfeasible: multipliers w over rows such that the aggregated row
  // (w^T A) x <= sum_i w_i * (w_i > 0 ? row_upper_i : row_lower_i) has no
  // solution in the column box.
  // A ray may be absent even after kInfeasible (infeasibility proved
  // without one, e.g. by presolve): has_ray = false, returns kOk.
  // Without the capability: has_ray = false, returns kWarning (refusal).
  virtual LpReturn getFarkasRay(bool& has_ray, LpSparseVector& multipliers);

  // ---- Optional: tableau (kLpCapabilityTableau) --------------------------
  // True when a factorization of the current basis is available.
  virtual bool hasFactorization() const;
  // Variable index of the basic variable at each basis position (size
  // num_row), or nullptr.
  virtual const LpIndex* basicHeader() const;
  // Row `position` of B^{-1} (dimension num_row).  The logical of row i has
  // column +e_i in B.
  virtual LpReturn basisInverseRow(LpIndex position, LpSparseVector& row);
  // Structural part of row `position` of B^{-1}[A I] (dimension num_col);
  // binv_row, when given, is that position's basisInverseRow() result
  // (dimension num_row, else kError with `row` left empty).
  virtual LpReturn tableauRow(LpIndex position, LpSparseVector& row,
                              const LpSparseVector* binv_row = nullptr);
  // B^{-1} a_col (dimension num_row, indexed by basis position).
  virtual LpReturn tableauColumn(LpIndex col, LpSparseVector& column);

  // ---- Optional: dual edge weights (kLpCapabilityDualEdgeWeights) --------
  // Weights in basis-position order, or nullptr.
  virtual const double* dualEdgeWeights() const;

  // ---- Iterate snapshot (kLpCapabilityIterateSnapshot) -------------------
  // With the capability: basis + factorization + edge weights.  Without it
  // the base class keeps an LpBasis and restores it with setBasis(): same
  // vertex, refactorised, edge weights only if kLpCapabilityBasisEdgeWeights.
  virtual LpReturn saveIterate();
  virtual LpReturn restoreIterate();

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

 private:
  LpSolveResult last_result_;
  LpBasis emulated_iterate_;
  bool has_emulated_iterate_ = false;
};

// ---- Selection --------------------------------------------------------------
// Defined with the backends (LpSolverFactory.cpp), not in the neutral layer.
//
// Whether `kind` is compiled into this build.
bool lpBackendAvailable(LpBackendKind kind);
// The build's default backend.  A user-facing selector arrives with the
// second backend.
LpBackendKind defaultLpBackend();
// A fresh, empty instance, or nullptr (with *error set if given) when the
// backend is not available.  Backend-specific configuration is applied by
// the creator afterwards on the concrete class, never through this API.
std::unique_ptr<LpSolverInterface> createLpSolver(LpBackendKind kind,
                                                  std::string* error = nullptr);

#endif  // LP_IFACE_LP_SOLVER_INTERFACE_H_
