/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_iface/BeersObjectLp.h
 * @brief An LP that is a solver object itself, with the per-solve recipe.
 *
 * The owner holds the Highs object (the MIP's LP relaxation holds it as a
 * member, as upstream does) and solves it through this class, which
 * carries what the LP interface's HiGHS adapter did around each solve:
 * the request's option overrides and their restore, the callback for its
 * work stop and interrupt flag, the deferred set-up of a request the
 * engine's routes may answer, the refusals of requests the object cannot
 * honour, the status mapping, the copy recipe of a clone, the request dump
 * and the slow-solve log; and the reads and sets of the basis in the
 * tree's form (LpBasis) through the object's own-form methods.  The rules
 * are the adapter's (beers/docs/lp_solver_interface.md); the work clock is
 * the object's synthetic tick counter, the entry optimizeLp() unless the
 * owner selects run().  Not thread-safe; one per solver object.
 */
#ifndef LP_IFACE_BEERS_OBJECT_LP_H_
#define LP_IFACE_BEERS_OBJECT_LP_H_

#include <atomic>
#include <chrono>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "Highs.h"
#include "beers/lp_iface/LpSolverTypes.h"
#include "util/HVector.h"

struct LpRequestDumpTicket;

class BeersObjectLp {
 public:
  explicit BeersObjectLp(Highs& lp);
  BeersObjectLp(const BeersObjectLp&) = delete;
  BeersObjectLp& operator=(const BeersObjectLp&) = delete;

  Highs& highs() { return lp_; }
  const Highs& highs() const { return lp_; }

  // ---- Set-up ------------------------------------------------------------
  // Silent, bounds of magnitude kLpInfiniteBound and above infinite; with
  // the engine selected in `host`, the class of an LP with routes (the
  // node route's states and, unless bilevel_node_lp_cleanup_lane is off,
  // the cleanup lane); and the host's simplex solver.
  void setUpRouted(const HighsOptions& host);
  // The copy recipe of a clone: silent, the source's options and model,
  // its class and the simplex solver's immutable LP data, its current
  // basis (with its tag while it is the source's retained state), its
  // entry, barrier solver and settings.  No callback, no profiling.
  void copyFrom(BeersObjectLp& source);
  // The sticky settings as options (LpSolverInterface::configure).  A
  // thread policy other than kInherit is applied at each solve
  // (applyThreadPolicy).
  LpReturn configure(const LpSettings& settings);
  const LpSettings& settings() const { return settings_; }
  // `solver` value for LpMethod::kBarrier.
  void setBarrierSolver(const std::string& solver) { barrier_solver_ = solver; }
  const std::string& barrierSolver() const { return barrier_solver_; }
  // run() instead of optimizeLp() as the solve entry.
  void setRunEntry(bool run) { run_entry_ = run; }
  // A HiGHS option set from outside: the simplex solver's retained states
  // go first (the adapter's setHighsOptionValue).
  void setOption(const std::string& name, bool value);
  void setOption(const std::string& name, HighsInt value);
  void setOption(const std::string& name, double value);
  void setOption(const std::string& name, const std::string& value);

  // ---- Solve -----------------------------------------------------------
  // One solve with `request` (LpSolverInterface::solve on the adapter):
  // refused before any work (kError, native_status -1) when a work limit
  // or deadline is set for a method that does not honour it, an interrupt
  // flag for one that does not poll it, or a cutoff when maximising.
  LpReturn solve(const LpSolveRequest& request, LpSolveResult& result);
  const LpSolveResult& lastResult() const { return last_result_; }
  // The last solve's outcome as the object reports it now
  // (LpSolverInterface::currentSolveState).
  LpReturn solveState(LpSolveResult& state) const;
  // Its status alone, and whether it is still current.
  LpStatus currentStatus() const;
  bool solveInfoCurrent() const;
  // The objective of the current answer.
  double objectiveValue() const;
  // Cumulative work in LP work units: the synthetic tick counter.
  double effort() const { return lp_.cumulativeSyntheticTick(); }
  // Whether a method honours a work limit / an interrupt flag here.
  bool honoursWorkLimit(LpMethod method, LpToggle crossover) const;
  bool honoursInterrupt(LpMethod method) const;

  // The status mapping of a solve's outcome, as a pure function of what
  // the object reports (tested on its own).
  struct ResultInputs {
    HighsStatus call_status = HighsStatus::kOk;
    HighsModelStatus model_status = HighsModelStatus::kNotset;
    const HighsInfo* info = nullptr;
    const HighsLp* lp = nullptr;
    BeersSimplexAnswerNote note;
    bool basis_valid = false;
    double primal_tolerance = 0;
    bool work_stop_fired = false;
    bool interrupt_fired = false;
  };
  static void mapResult(const ResultInputs& in, LpSolveResult& result);

  // ---- Basis in the tree's form ----------------------------------------
  // getBasis / setBasis with the payload tag, as the adapter's; a basis the
  // simplex solver holds in this form is read and set without the
  // object's HighsBasis (Highs::getSimplexOwnBasis with the form id
  // kBeersSimplexOwnBasisNeutralLp; any other form takes the plain path).
  void getBasis(LpBasis& basis) const;
  void getBasis(HighsBasis& basis) const;
  LpReturn setBasis(const LpBasis& basis);
  // The statuses alone (no tag read).
  void getBasisStatuses(std::vector<LpBasisStatus>& col_status,
                        std::vector<LpBasisStatus>& row_status) const;
  LpBasisStatus colBasisStatus(HighsInt col) const {
    return static_cast<LpBasisStatus>(lp_.getBasisStatus(col));
  }
  LpBasisStatus rowBasisStatus(HighsInt row) const {
    return static_cast<LpBasisStatus>(lp_.getBasisStatus(lp_.getNumCol() + row));
  }
  void keepStart(LpStartTag& tag);
  void releaseStart(const LpStartTag& tag);
  void preferStart(const LpStartTag& tag);

  // ---- Edits that need checking ----------------------------------------
  // addRows with the adapter's check of the added vectors (starts tiling
  // [0, num_nz], indices in range and not repeated in a row, finite values
  // below kLpLargeMatrixValue); kError and nothing added when it fails.
  LpReturn addRows(HighsInt num, const double* lower, const double* upper,
                   HighsInt num_nz, const HighsInt* start,
                   const HighsInt* index, const double* value);

  // ---- Tableau and ray ---------------------------------------------------
  LpReturn basisInverseRow(HighsInt position, LpSparseVector& row);
  LpReturn basisInverseRowDense(HighsInt position, double* row);
  LpReturn tableauRow(HighsInt position, LpSparseVector& row,
                      const LpSparseVector* binv_row);
  LpReturn tableauRowDense(HighsInt position, double* row,
                           const double* binv_row);
  // The Farkas multipliers of an infeasible LP (the negated dual ray).
  LpReturn farkasRay(bool& has_ray, LpSparseVector& multipliers);

  static LpReturn lpReturn(HighsStatus status);

 private:
  // The request's per-solve option overrides with the values they
  // replace (restored after the solve).
  struct SavedOptions {
    double time_limit = 0, objective_bound = 0;
    HighsInt simplex_iteration_limit = 0, ipm_iteration_limit = 0,
             simplex_strategy = 0;
    std::string solver, presolve, run_crossover;
    bool time_limit_set = false, objective_bound_set = false,
         simplex_iteration_limit_set = false, ipm_iteration_limit_set = false,
         simplex_strategy_set = false, solver_set = false,
         presolve_set = false, run_crossover_set = false,
         ipm_basis_cleanup_set = false;
  };
  // The set-up of one solve: made before the solve or, for a request the
  // routes may answer, by the object when a solve reads it (setUpOf).
  struct SolveSetUp {
    const LpSolveRequest* request = nullptr;
    double work_stop = kHighsInf;
    SavedOptions saved;
    bool applied = false;
    std::chrono::steady_clock::time_point since;
  };
  LpReturn applyRequest(const LpSolveRequest& request, SavedOptions& saved);
  void restoreRequest(const SavedOptions& saved);
  LpReturn applyThreadPolicy();
  void armCallback(const LpSolveRequest& request, double work_stop);
  void disarmCallback();
  static bool setUpOf(void* data, bool begin);
  static double workClockOf(const void* data);
  LpMethod effectiveMethod(LpMethod method) const;
  void fillResult(HighsStatus call_status, LpSolveResult& result) const;
  void finish(const LpSolveRequest& request, LpSolveResult& result,
              const LpRequestDumpTicket& dump,
              std::chrono::steady_clock::time_point start);

  Highs& lp_;
  LpSettings settings_;
  std::string barrier_solver_ = kIpmString;
  bool run_entry_ = false;
  LpSolveResult last_result_;
  SolveSetUp set_up_;
  double stop_work_ = kHighsInf;
  const std::atomic<bool>* stop_flag_ = nullptr;
  bool stop_work_fired_ = false;
  bool stop_flag_fired_ = false;
  bool callback_installed_ = false;
  bool callback_started_ = false;
  double solved_primal_tolerance_ = -1.0;
  HVector hvector_scratch_;
  HighsBasis basis_scratch_;
  mutable LpBasis status_scratch_;
  std::vector<LpIndex> add_vector_marks_;
};

#endif  // LP_IFACE_BEERS_OBJECT_LP_H_
