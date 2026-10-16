/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/LpSolverInterface.h
 * @brief Solver-neutral LP interface: one resident LP, edited and re-solved.
 *
 * Contract, capability model, effort normalisation, ownership and the
 * HiGHS/CPLEX mapping of every call: highs/bilevel/docs/lp_solver_interface.md.
 *
 * Ownership.  One instance per LP per worker.  An instance is not
 * thread-safe and shares no mutable state with any other instance; it may be
 * created on one thread and solved on another, never used by two at once.
 *
 * Validity of returned references and pointers (solution vectors, model(),
 * basicHeader(), dualEdgeWeights()): until the next mutating call on the
 * same instance (any edit, setBasis, clearSolverState, solve, restoreIterate,
 * loadModel, configure).
 */
#ifndef LP_IFACE_LP_SOLVER_INTERFACE_H_
#define LP_IFACE_LP_SOLVER_INTERFACE_H_

#include <memory>
#include <string>
#include <vector>

#include "lp_data/HighsLp.h"
#include "lp_iface/LpSolverTypes.h"

class Highs;
class HighsLpBackend;

class LpSolverInterface {
 public:
  virtual ~LpSolverInterface();
  LpSolverInterface(const LpSolverInterface&) = delete;
  LpSolverInterface& operator=(const LpSolverInterface&) = delete;

  // ---- Identity and capabilities ---------------------------------------
  virtual LpBackendKind kind() const = 0;
  // LpCapability bits.  Constant over the instance's lifetime.
  virtual uint32_t capabilities() const = 0;
  bool hasCapability(LpCapability capability) const {
    return (capabilities() & capability) != 0;
  }

  // ---- Lifecycle --------------------------------------------------------
  // Same backend, same configuration, same model, same basis (if valid);
  // no solution, effort counter starting at zero.  HiGHS: passOptions +
  // passModel(getLp()) + setBasis(getBasis()), the HighsLpRelaxation copy
  // constructor's recipe.  CPLEX: CPXcloneprob.
  virtual std::unique_ptr<LpSolverInterface> clone() const = 0;
  virtual HighsStatus configure(const LpSettings& settings) = 0;

  // ---- Model ------------------------------------------------------------
  // LP only: a nonempty integrality_ with any non-continuous entry is
  // refused (kError).  HighsLp's annotation channels (bilevel_, ...) are
  // outside the contract; the HiGHS backend forwards the object unchanged,
  // so callers keep clearing them as they do today.
  virtual HighsStatus loadModel(const HighsLp& lp) = 0;
  virtual HighsStatus loadModel(HighsLp&& lp) = 0;
  // Current model, unscaled.  HiGHS: Highs::getLp(); other backends keep a
  // HighsLp mirror updated by every edit.
  virtual const HighsLp& model() const = 0;
  HighsInt numCols() const { return model().num_col_; }
  HighsInt numRows() const { return model().num_row_; }

  virtual HighsStatus changeObjectiveSense(ObjSense sense) = 0;
  virtual HighsStatus changeObjectiveOffset(double offset) = 0;
  // Set forms: indices in any order, no duplicates.  Range forms: [from, to]
  // inclusive, data indexed from 0.
  virtual HighsStatus changeColCosts(HighsInt num, const HighsInt* cols,
                                     const double* cost) = 0;
  virtual HighsStatus changeColCostsRange(HighsInt from, HighsInt to,
                                          const double* cost) = 0;
  virtual HighsStatus changeColBounds(HighsInt num, const HighsInt* cols,
                                      const double* lower,
                                      const double* upper) = 0;
  virtual HighsStatus changeColBoundsRange(HighsInt from, HighsInt to,
                                           const double* lower,
                                           const double* upper) = 0;
  virtual HighsStatus changeRowBounds(HighsInt num, const HighsInt* rows,
                                      const double* lower,
                                      const double* upper) = 0;
  virtual HighsStatus changeRowBoundsRange(HighsInt from, HighsInt to,
                                           const double* lower,
                                           const double* upper) = 0;
  virtual HighsStatus changeCoefficient(HighsInt row, HighsInt col,
                                        double value) = 0;
  // Row-wise CSR (start has num entries).
  virtual HighsStatus addRows(HighsInt num, const double* lower,
                              const double* upper, HighsInt num_nz,
                              const HighsInt* start, const HighsInt* index,
                              const double* value) = 0;
  // Column-wise CSC (start has num entries).
  virtual HighsStatus addCols(HighsInt num, const double* cost,
                              const double* lower, const double* upper,
                              HighsInt num_nz, const HighsInt* start,
                              const HighsInt* index, const double* value) = 0;
  virtual HighsStatus deleteRowsRange(HighsInt from, HighsInt to) = 0;
  // In: mask[i] = 1 deletes row i.  Out: mask[i] = new index or -1
  // (Highs::deleteRows(mask) and CPXdelsetrows share this contract).
  virtual HighsStatus deleteRowsMask(HighsInt* mask) = 0;
  virtual HighsStatus deleteColsRange(HighsInt from, HighsInt to) = 0;
  virtual HighsStatus deleteColsMask(HighsInt* mask) = 0;

  // ---- Basis and solver state --------------------------------------------
  // Fills `basis` (reusing its capacity).  basis.valid = false if none.
  virtual HighsStatus getBasis(LpBasis& basis) const = 0;
  virtual HighsStatus setBasis(const LpBasis& basis) = 0;
  virtual bool basisValid() const = 0;
  // Drop basis, factor and solution; the next solve is cold.
  virtual HighsStatus clearSolverState() = 0;

  // ---- Solve --------------------------------------------------------------
  // Non-virtual: the one place work units are converted to native effort
  // (request.work_limit / work_deadline) and native effort back to units
  // (result.work).  Calls solveNative().  Also stores lastResult().
  HighsStatus solve(const LpSolveRequest& request, LpSolveResult& result);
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
  // divided by nativeEffortPerUnit().  Monotone; never reset by edits.
  // One unit is calibrated to one HEkk synthetic tick, so the HiGHS backend
  // divides by exactly 1.0 and every existing tick budget keeps its meaning.
  // HiGHS ticks count simplex work only; barrier/PDLP work is not in them.
  double effort() const { return nativeEffort() / nativeEffortPerUnit(); }

  // ---- Optional: Farkas ray (kLpCapabilityFarkasRay) ---------------------
  // After kInfeasible: multipliers w over rows such that the aggregated row
  // (w^T A) x <= sum_i w_i * (w_i > 0 ? row_upper_i : row_lower_i) has no
  // solution in the column box.  HiGHS: w = -(getDualRaySparse ray), entry
  // order preserved.  CPLEX: CPXdualfarkas (sign mapped by the backend).
  // Without the capability: has_ray = false, returns kWarning (refusal).
  virtual HighsStatus getFarkasRay(bool& has_ray, LpSparseVector& multipliers);

  // ---- Optional: tableau (kLpCapabilityTableau) --------------------------
  // True when a factorization of the current basis is available.
  virtual bool hasFactorization() const;
  // Variable index of the basic variable at each basis position (size
  // num_row), or nullptr.  HiGHS: getBasicVariablesArray(); CPLEX:
  // CPXgetbhead, translated (-(i+1) -> num_col + i).
  virtual const HighsInt* basicHeader() const;
  // Row `position` of B^{-1} (dimension num_row).  The logical of row i has
  // column +e_i in B (HiGHS; CPLEX to be verified, design note open
  // question 1).
  virtual HighsStatus basisInverseRow(HighsInt position, LpSparseVector& row);
  // Structural part of row `position` of B^{-1}[A I] (dimension num_col);
  // binv_row, when given, is that position's basisInverseRow() result.
  virtual HighsStatus tableauRow(HighsInt position, LpSparseVector& row,
                                 const LpSparseVector* binv_row = nullptr);
  // B^{-1} a_col (dimension num_row, indexed by basis position).
  virtual HighsStatus tableauColumn(HighsInt col, LpSparseVector& column);

  // ---- Optional: dual edge weights (kLpCapabilityDualEdgeWeights) --------
  // Weights in basis-position order, or nullptr.
  virtual const double* dualEdgeWeights() const;

  // ---- Iterate snapshot (kLpCapabilityIterateSnapshot) -------------------
  // With the capability: basis + factor + edge weights (HiGHS putIterate /
  // getIterate).  Without it the base class keeps an LpBasis and restores
  // it with setBasis(): same vertex, refactorised, edge weights only if
  // kLpCapabilityBasisEdgeWeights.
  virtual HighsStatus saveIterate();
  virtual HighsStatus restoreIterate();

  // ---- Escape hatches (rules in the design note) -------------------------
  // Configuration hatch: the concrete HiGHS backend, for backend-private
  // tuning at SET-UP time (options pass-through, profiling, solve entry,
  // callback chaining, frozen-randvec guard).  nullptr for other backends.
  // May be kept permanently; must never change what a solve means.
  virtual HighsLpBackend* highsBackendOrNull();
  // Raw hatch: the underlying Highs, or nullptr.  Migration-only and for
  // the features declared out of scope.  Every use is tagged
  // `LPIFACE-HATCH(<site>)`, handles nullptr, and reports any mutation via
  // notifyExternalChange().
  virtual Highs* highsOrNull();
  virtual void notifyExternalChange(uint32_t changes);  // LpExternalChange

 protected:
  LpSolverInterface();

  // Backend solve.  native_work_stop is the absolute native-effort value at
  // which to stop (kHighsInf = none), already reduced from work_limit and
  // work_deadline.  Fills every field of `result` except `work`.
  virtual HighsStatus solveNative(const LpSolveRequest& request,
                                  double native_work_stop,
                                  LpSolveResult& result) = 0;
  // Cumulative native effort of this instance (HiGHS: HEkk synthetic ticks;
  // CPLEX: deterministic ticks via CPXgetdettime).
  virtual double nativeEffort() const = 0;
  // Native effort per LP work unit.  HiGHS: 1.0 exactly.  CPLEX: a
  // calibration constant (design note, effort normalisation).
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
// Whether `kind` is compiled into this build (kHighs always; kCplex only
// with the optional CPLEX target, stage 5).
bool lpBackendAvailable(LpBackendKind kind);
// The build's default backend.  Stage 1: always kHighs.  A user-facing
// selector (option `lp_backend`) arrives with the second backend.
LpBackendKind defaultLpBackend();
// A fresh, empty instance, or nullptr (with *error set if given) when the
// backend is not available.  Backend-private configuration is applied by
// the creator afterwards through highsBackendOrNull() (or the CPLEX
// equivalent), never through the neutral API.
std::unique_ptr<LpSolverInterface> createLpSolver(LpBackendKind kind,
                                                  std::string* error = nullptr);

#endif  // LP_IFACE_LP_SOLVER_INTERFACE_H_
