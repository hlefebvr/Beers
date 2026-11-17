/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/CplexLpBackend.h
 * @brief The CPLEX backend behind LpSolverInterface (optional build).
 *
 * Compiled only with the CMake option LP_IFACE_CPLEX=ON, which links IBM
 * ILOG CPLEX (proprietary): binaries built with it are for local use and
 * must not be distributed.  Without LP_IFACE_HAVE_CPLEX the .cpp compiles
 * to nothing.  This header does not include cplex.h: the environment and
 * problem are held through CPLEX's own opaque struct names.
 *
 * Mapping, verified conventions, status table, capabilities and
 * limitations: highs/bilevel/docs/lp_solver_interface.md, "Stage 5a".
 *
 * Summary of the conventions (each verified by a fixture test):
 *  - Rows [lower, upper] are written as sense/rhs/rngval: 'E' (lower ==
 *    upper), 'L' (rhs = upper), 'G' (rhs = lower), 'R' (rhs = lower,
 *    rngval = upper - lower > 0, adjusted by an ulp where needed so that
 *    rhs + rngval == upper exactly), and a free row is 'L' with rhs =
 *    +CPX_INFBOUND.  A row with lower > upper has no CPLEX form: CPLEX
 *    holds an equality at the snap value (HiGHS's rule: an integer end,
 *    else the midpoint), the mirror the true bounds; a solve answers
 *    kInfeasible itself while any row or column crosses by at least the
 *    primal feasibility tolerance (CPX_PARAM_EPRHS), and otherwise snaps
 *    the narrow crossings in the mirror too, as HiGHS does.  Crossed
 *    column bounds are handled the same way.
 *  - Row basis status (CPXgetbase rstat): 'L' nonbasic = kUpper; 'G' and
 *    'E' nonbasic = kLower; 'R' CPX_AT_LOWER = kLower, CPX_AT_UPPER =
 *    kUpper; a free row nonbasic = kZero.
 *  - CPLEX's logical in B is +e_i for 'L' and 'E' rows and -e_i for 'G'
 *    and 'R' rows; the neutral logical is +e_i.  B^{-1} rows, tableau rows
 *    and tableau-column entries at a position whose basic variable is a
 *    'G' or 'R' logical are negated on the way out.
 *  - Row activity: rhs - slack ('L', 'G', 'E'), rhs + slack ('R'); a free
 *    row's activity is computed as a_i x.
 *  - Farkas multipliers: w = -y of CPXdualfarkas.
 *
 * Model views (the *Data() arrays) are served from a backend-owned mirror
 * of costs and bounds, updated by the backend's own edits (CPLEX never
 * changes them in a solve), and a column-wise matrix cache rebuilt lazily
 * with CPXgetcols after a structural edit.
 *
 * One CPLEX environment per instance: no state is shared between
 * instances, and clone() opens a new environment.
 */
#ifndef LP_IFACE_CPLEX_LP_BACKEND_H_
#define LP_IFACE_CPLEX_LP_BACKEND_H_

#include <memory>
#include <string>
#include <vector>

#include "lp_iface/LpSolverInterface.h"

// CPLEX's opaque handle types (cpxconst.h: CPXENVptr = cpxenv*, CPXLPptr =
// cpxlp*).
struct cpxenv;
struct cpxlp;

class CplexLpBackend : public LpSolverInterface {
 public:
  // Opens a CPLEX environment and an empty problem.  Check ok(): a missing
  // or invalid licence makes the environment fail to open.
  CplexLpBackend();
  ~CplexLpBackend() override;

  // A new backend, or nullptr (with *error set) when the CPLEX environment
  // cannot be opened.
  static std::unique_ptr<CplexLpBackend> create(std::string* error = nullptr);
  bool ok() const { return env_ != nullptr && lp_ != nullptr; }
  const std::string& constructionError() const { return construction_error_; }

  static CplexLpBackend* from(LpSolverInterface* solver) {
    if (solver != nullptr) solver = solver->standardSolver();
    return solver != nullptr && solver->kind() == LpBackendKind::kCplex
               ? static_cast<CplexLpBackend*>(solver)
               : nullptr;
  }
  static const CplexLpBackend* from(const LpSolverInterface* solver) {
    if (solver != nullptr) solver = solver->standardSolver();
    return solver != nullptr && solver->kind() == LpBackendKind::kCplex
               ? static_cast<const CplexLpBackend*>(solver)
               : nullptr;
  }

  // ---- LpSolverInterface ---------------------------------------------------
  LpBackendKind kind() const override { return LpBackendKind::kCplex; }
  // Farkas ray, tableau, dual edge weights (CPXgetdnorms), basis edge
  // weights (payload), primal simplex, barrier, crossover, primal start.
  // No first-order method; the iterate snapshot is the base emulation.
  uint32_t capabilities() const override;
  // A new environment and problem: the changed CPLEX parameters copied
  // (CPXgetchgparam), the model through getModel/loadModel, the basis and
  // edge weights through getBasis/setBasis.  nullptr if the environment
  // cannot be opened.
  std::unique_ptr<LpSolverInterface> clone() const override;
  LpReturn configure(const LpSettings& settings) override;
  double dualFeasibilityTolerance() const override;
  // Deterministic time covers every CPLEX LP algorithm, barrier and
  // crossover included, and the terminate flag is polled by all of them:
  // every method this backend offers honours both, and counts all its work.
  // countsAllWork here means the limit bounds the whole solve up to a
  // non-interruptible start-up phase: with presolve on, CPLEX checks
  // DETTILIM only after it (greenbea and 80bau3b stop at about 96 work for
  // limits 0, 1 and 3; 25fv47 stops at the limit).  Without presolve the
  // limit is tight.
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
  // CPXgetcols / CPXgetrows: CPLEX's own entry order.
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
  // The matrix cache (CPXgetcols over all columns), rebuilt lazily after a
  // structural edit; the entry order is CPLEX's, as getColumn reports.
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

  // CPXgetbase / CPXcopybase.  The payload (payload_backend = kCplex) holds
  // CPXgetdnorms scattered by variable index (num_col + num_row values, 0
  // for nonbasic variables) and payload_tags = {num_col, num_row};
  // setBasis hands it back with CPXcopydnorms.  setBasis repairs the
  // number of basic variables (CPLEX repairs singularity at the solve).
  LpReturn getBasis(LpBasis& basis) const override;
  LpReturn setBasis(const LpBasis& basis) override;
  // CPLEX keeps its basis across bound, cost and structural edits (new
  // rows' logicals basic).  false after loadModel, clearSolverState and
  // setPrimalStart until the next solve or setBasis.
  bool basisValid() const override;
  LpBasisStatus colBasisStatus(LpIndex col) const override;
  LpBasisStatus rowBasisStatus(LpIndex row) const override;
  // CPLEX has no call that drops its basis: the next solve runs with
  // CPX_PARAM_ADVIND = 0, and basisValid() is false until then.
  LpReturn clearSolverState() override;
  LpReturn currentSolveState(LpSolveResult& state) const override;

  bool primalValuesValid() const override { return primal_valid_; }
  bool dualValuesValid() const override { return dual_valid_; }
  const std::vector<double>& colValues() const override { return col_value_; }
  const std::vector<double>& colDuals() const override { return col_dual_; }
  const std::vector<double>& rowValues() const override { return row_value_; }
  const std::vector<double>& rowDuals() const override { return row_dual_; }
  double objectiveValue() const override { return objective_; }
  // The backend's copies of the last solution; CPLEX never reads them.
  std::vector<double>& mutableColValues() override { return col_value_; }
  std::vector<double>& mutableColDuals() override { return col_dual_; }

  LpReturn getFarkasRay(bool& has_ray, LpSparseVector& multipliers) override;
  // Tableau queries need the factorization CPLEX keeps after a solve
  // (CPXgetbhead succeeds).  It survives column bound, cost, objective
  // sense/offset and nonbasic-coefficient edits and row-bound edits that
  // keep the row's CPLEX sense (only the rhs or range is written); a sense
  // change, a basic coefficient, setBasis, a structural edit or a load
  // drops it until the next solve.
  bool hasFactorization() const override;
  const LpIndex* basicHeader() const override;
  // Nonzeros listed in index order (CPLEX returns dense rows/columns).
  LpReturn basisInverseRow(LpIndex position, LpSparseVector& row) override;
  LpReturn basisInverseRowDense(LpIndex position, double* row) override;
  // CPXbinvarow; a given binv_row is checked for its dimension, not used.
  LpReturn tableauRow(LpIndex position, LpSparseVector& row,
                      const LpSparseVector* binv_row = nullptr) override;
  LpReturn tableauRowDense(LpIndex position, double* row,
                           const double* binv_row = nullptr) override;
  LpReturn tableauColumn(LpIndex col, LpSparseVector& column) override;
  // CPXcopystart with the column values only.  CPLEX uses the start in
  // primal simplex and crossover only (dual simplex ignores it: 25fv47
  // took 1889 iterations from the optimum by dual simplex, 68 by primal),
  // so a kDefault solve with a pending start runs primal simplex unless
  // CPX_PARAM_LPMETHOD is set; an explicit method is kept.
  LpReturn setPrimalStart(LpIndex num, const double* col_values) override;
  // CPXgetdnorms in basis-position order: CPLEX's dual pricing norms in its
  // own (scaled) space, the same kind of quantity as HiGHS's DSE weights.
  const double* dualEdgeWeights() const override;
  // Bounds/costs/structure: the mirror and the matrix cache are re-read
  // from CPLEX (a free row read back as 'L' with rhs >= 1e20); a crossed
  // row or column whose snap-value placeholder CPLEX still holds keeps its
  // true bounds.
  void notifyExternalChange(uint32_t changes) override;

  // ---- CPLEX-only set-up (reached through from()) -------------------------
  // One CPLEX parameter (CPXsetintparam / CPXsetlongparam / CPXsetdblparam),
  // for set-up and performance-only tuning; the return code maps to
  // kOk/kError.  clone() copies every changed parameter.
  LpReturn setCplexIntParam(int which, int value);
  LpReturn setCplexLongParam(int which, long long value);
  LpReturn setCplexDblParam(int which, double value);
  // The design note's status table (CPXgetstat -> LpStatus).
  static LpStatus statusFromCplex(int stat);
  // CPLEX deterministic ticks per LP work unit (one HEkk synthetic tick).
  // Calibrated in stage 5b on 1,356 node and auxiliary LPs dumped from 16
  // bilevel runs and replayed from the same start basis on both backends:
  // the slope of an affine fit (3.16e-6) and the proportional fit over the
  // LPs above 1e5 ticks (3.35e-6) agree; per LP the ratio spreads over
  // 7.4e-7..1.5e-5 (p10..p90) and falls with LP size.  CPLEX also counts
  // start-up work HEkk ticks do not (a warm 0-iteration re-solve after
  // setBasis, presolve, the first factorization; design note, stage 5b).
  static double dettimePerWorkUnit() { return 3.2e-6; }
  // The row form this backend writes for [lower, upper] (bounds with |v| >=
  // kLpInfiniteBound infinite).  false for lower > upper, which has no
  // CPLEX form: the placeholder 'E' at the snap value is written instead.
  static bool rowForm(double lower, double upper, char& sense, double& rhs,
                      double& range);

  // ---- Raw solver (out-of-scope features and tests only) ----------------
  // Mutations made through these are reported with notifyExternalChange().
  cpxenv* env() { return env_; }
  cpxlp* problem() { return lp_; }

  // Called by CPLEX's LP callback during a solve with an interrupt flag
  // (implementation detail; public only for the C callback).
  int pollInterrupt();

 protected:
  LpReturn solveNative(const LpSolveRequest& request, double native_work_stop,
                       LpSolveResult& result) override;
  // Cumulative CPXgetdettime deltas over this instance's solves.
  double nativeEffort() const override { return effort_; }
  double nativeEffortPerUnit() const override { return dettimePerWorkUnit(); }

 private:
  // A mutating call: drop the basis/header/norm caches and the solution's
  // validity; `structural` also drops the matrix cache and the emulated
  // iterate.
  void touched(bool structural);
  void ensureMatrix() const;
  bool ensureBasis() const;
  bool ensureHeader() const;
  LpReturn writeRowBounds(LpIndex num, const LpIndex* rows,
                          const double* lower, const double* upper);
  LpReturn writeColBounds(LpIndex num, const LpIndex* cols,
                          const double* lower, const double* upper);
  LpReturn loadModelInternal(const LpModel& model);
  // Re-read the mirror from CPLEX, keeping the true bounds of crossed
  // entries whose snap-value placeholder CPLEX still holds.
  void refreshMirror();
  void recountCrossed();
  void fillResult(int call_status, LpSolveResult& result,
                  bool fetch_vectors);
  double rowActivity(LpIndex row, const double* x) const;
  // Maximum dual (and, with with_primal, primal) infeasibility of the
  // fetched basic solution, from the vectors and the basis; false when they
  // are unavailable.
  bool infeasibilitiesFromVectors(bool with_primal, double& primal,
                                  double& dual) const;
  // Some row or column bound pair crosses by >= the primal tolerance.
  bool widelyCrossed() const;
  // At a solve with only narrow crossings: hold each at its snap value in
  // the mirror too (CPLEX already does), as HiGHS does; the count drops to 0.
  void snapNarrowCrossings();

  cpxenv* env_ = nullptr;
  cpxlp* lp_ = nullptr;
  std::string construction_error_;
  LpSettings settings_;

  // Model mirror (neutral form: +-kLpInf for infinite bounds).
  LpSense sense_ = LpSense::kMinimize;
  double offset_ = 0.0;
  std::vector<double> col_cost_, col_lower_, col_upper_;
  std::vector<double> row_lower_, row_upper_;
  std::vector<char> row_sense_;
  std::vector<double> row_rhs_;

  // Column-wise matrix cache.
  mutable bool matrix_valid_ = false;
  mutable std::vector<LpIndex> matrix_start_, matrix_index_;
  mutable std::vector<double> matrix_value_;

  // Basis state.  cleared_: clearSolverState (cold next solve);
  // start_pending_: setPrimalStart (basis dropped, start kept).
  bool cleared_ = false;
  // The last solve ran with a requested objective cutoff (fillResult maps
  // an objective-limit stop to kObjectiveCutoff only then).
  bool cutoff_in_force_ = false;
  bool start_pending_ = false;
  mutable int basis_state_ = 0;  // 0 unknown, 1 valid, -1 none
  mutable std::vector<int> cstat_, rstat_;
  mutable int header_state_ = 0;  // 0 unknown, 1 valid, -1 none
  mutable std::vector<int> head_raw_;
  mutable std::vector<LpIndex> header_;
  mutable std::vector<double> head_sign_;
  mutable std::vector<double> dnorms_;
  mutable std::vector<int> dnorm_head_;

  // Solution of the last solve.
  std::vector<double> col_value_, col_dual_, row_value_, row_dual_;
  bool primal_valid_ = false;
  bool dual_valid_ = false;
  double objective_ = kLpInf;

  // Interrupt: CPXsetterminate points at terminate_ for the instance's
  // lifetime; the LP callback mirrors the request's flag into it.
  volatile int terminate_ = 0;
  const std::atomic<bool>* interrupt_ = nullptr;

  // currentSolveState() of the last solve, kept from its fillResult until
  // the next mutating call (touched()), so the scalars are not queried from
  // CPLEX again (CPXgetdblquality recomputes the infeasibilities per call).
  LpSolveResult solve_state_;
  bool solve_state_valid_ = false;

  double effort_ = 0.0;
  // The last solve answered kInfeasible from crossed bounds (no CPLEX
  // solve); dropped by the next mutating call.
  bool crossed_verdict_ = false;
  // Mirror entries (columns and rows) with lower > upper: bound edits
  // update it for the entries they touch, loads, refreshes and deletions
  // while nonzero recount, added entries are checked.  The solve's crossed
  // check is O(1) while it is 0.
  LpIndex num_crossed_ = 0;

  // Scratch.
  mutable std::vector<int> int_scratch_;
  mutable std::vector<double> dbl_scratch_;
};

#endif  // LP_IFACE_CPLEX_LP_BACKEND_H_
