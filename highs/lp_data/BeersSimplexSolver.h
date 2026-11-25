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

#include <cstdint>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "lp_data/HConst.h"
#include "lp_data/HighsStatus.h"
#include "util/HVector.h"
#include "util/HighsInt.h"

class Highs;
class HighsLpSolverObject;
class HighsLp;
class HighsInfo;
class HighsOptions;
class HighsTimer;
struct HighsBasis;
struct HighsCallback;
struct HighsSolution;
struct HighsIndexCollection;
struct HighsRanging;
struct HighsRayRecord;
struct HighsSimplexStats;
class HighsSparseMatrix;
struct HotStart;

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

// Which of the object's solve entries a caller of Highs::resolve
// would otherwise call: run() (file actions, user scaling, then the
// model solve) or optimizeLp() (the model solve alone, the MIP layer's
// LP entry)
enum class BeersSimplexEntry { kRun = 0, kOptimizeLp };

// What travels with one warm re-solve (Highs::resolve). The caller
// fills what it has; Highs::resolve completes the limits to the
// effective ones (the tighter of the caller's value and the object's
// current option) before it hands the request to the implementation,
// which reads its limits from the completed request only.
struct BeersSimplexRequest {
  BeersSimplexEntry entry = BeersSimplexEntry::kRun;
  // The caller's class and context bits, opaque to the object. The
  // upper LP interface's adapter fills them; no implementation reads
  // them yet (they are for an implementation that chooses its start
  // and method by the kind of LP).
  uint32_t hints = 0;
  // Wall seconds left for this solve (kHighsInf: none). Completed with
  // what the time_limit option leaves of the object's run time.
  double time_limit = kHighsInf;
  // Simplex iterations for this solve (kNoIterationLimit: none).
  // Completed with the simplex_iteration_limit option.
  static constexpr int64_t kNoIterationLimit =
      std::numeric_limits<int64_t>::max();
  int64_t iteration_limit = kNoIterationLimit;
  // Objective cutoff in the model's sense (kHighsInf: none). Completed
  // with the objective_bound option.
  double objective_cutoff = kHighsInf;
};

// The parts of an answer an implementation may hold back after a
// direct answer and export only when the object reads them: the
// vectors only, never the validity flags or the basis's other fields
enum BeersSimplexPart : uint8_t {
  kBeersSimplexPartNone = 0,
  // solution_.col_value, solution_.row_value
  kBeersSimplexPartPrimal = 1,
  // solution_.col_dual, solution_.row_dual
  kBeersSimplexPartDual = 2,
  // basis_.col_status, basis_.row_status
  kBeersSimplexPartBasis = 4,
  kBeersSimplexPartSolution = kBeersSimplexPartPrimal | kBeersSimplexPartDual,
  kBeersSimplexPartAll = kBeersSimplexPartSolution | kBeersSimplexPartBasis,
};

// The object's state a per-solve wrapper answers into, built by
// Highs::resolve for each call. highs is the object itself, whose
// run() and optimizeLp() are its full solve skeleton; the references
// are its members of the same names.
struct BeersSimplexResolveState {
  Highs& highs;
  HighsLp& lp;
  const HighsOptions& options;
  HighsTimer& timer;
  HighsCallback& callback;
  HighsModelStatus& model_status;
  HighsInfo& info;
  HighsSolution& solution;
  HighsBasis& basis;
  // BeersSimplexPart bits of the parts the implementation holds back
  uint8_t& pending_parts;
  // The object's decision whether this call may be answered without
  // the skeleton (Highs::resolve, directSimplexPathAdmissible)
  const bool direct_path_admissible;
  // Set by the implementation when it answered without the skeleton
  bool answered_directly;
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
  //
  // Built-in-shaped for now: solve, formBasisAndFactor and ranging take
  // the HighsLpSolverObject, which still carries the built-in's
  // instance (ekk_instance_, read by solveLpSimplex). That field is to
  // be removed when the second implementation arrives.
  virtual HighsStatus solve(HighsLpSolverObject& solver_object,
                            BeersSimplexSolveKind kind) = 0;

  // Whether this implementation can ever answer a warm re-solve
  // without the object's skeleton. The built-in cannot; for it the
  // object does not even evaluate whether the direct path is
  // admissible.
  virtual bool mayAnswerDirectly() const = 0;

  // Warm re-solve of the object's incumbent LP (state.lp, as edited
  // since the last solve), reached through Highs::resolve: the
  // implementation's whole per-solve wrapper. The built-in runs the
  // object's skeleton for request.entry (state.highs.run() or
  // optimizeLp()), so its results, info, logs and clocks are those of
  // that call. Any implementation may do the same for any request, and
  // must when state.direct_path_admissible is false.
  //
  // Direct path. When the object found it admissible (the conditions
  // are listed at Highs::directSimplexPathAdmissible), the skeleton
  // would do nothing but solve the incumbent LP from its useful basis
  // by simplex and check the answer, so an implementation may answer
  // itself; the object sets up no task scheduler and no profiling for
  // it. It then sets state.answered_directly and, before it
  // returns, leaves every field below as the skeleton would for the
  // same answer:
  //  - model_status;
  //  - info: invalidated, then valid = true, objective_function_value,
  //    simplex_iteration_count (this solve's iterations; the other
  //    iteration counts 0), primal_solution_status,
  //    dual_solution_status, basis_validity, and every measure the
  //    object's KKT check (lpKktCheck / getKktFailures) writes for the
  //    unscaled answer: the counts, maxima and sums of primal and dual
  //    infeasibilities, the counts and maxima of relative primal and
  //    dual infeasibilities, of primal and dual residual errors
  //    (absolute and relative), of complementarity violations, and
  //    primal_dual_objective_error. The semi-variable measures and the
  //    MIP fields keep the values info.invalidate() gives them (the
  //    direct path never sees semi-variables or integers);
  //  - the validity flags of solution (value_valid, dual_valid) and of
  //    basis (valid, alien = false, useful, was_alien), and the basis's
  //    debug fields: debug_origin_name non-empty (setBasis and the
  //    built-in assert it when the basis is handed back), debug_id and
  //    debug_update_count free (only dev logs, prints and the built-in's
  //    own debug report read them, and none compares them across
  //    implementations); all written eagerly;
  //  - each part (BeersSimplexPart) either written into solution and
  //    basis at the LP's dimensions or reported in pending_parts, with
  //    no basis status kNonbasic (the skeleton refines those before it
  //    solves). A part the answer does not replace keeps its previous
  //    content: if it was pending, the wrapper exports it first
  //    (exportParts) and clears its bit. pending_parts is written last,
  //    once the answer is complete (see exportParts);
  //  - the run clock of timer (getRunTime) advanced by the wrapper's
  //    wall time, started and stopped as the skeleton does;
  //  - the completed request's limits honoured;
  //  - the object's callback polled at kCallbackSimplexInterrupt at the
  //    built-in's cadence (once per simplex iteration, with
  //    data_out.simplex_iteration_count set), with the work
  //    counters this interface reports (cumulativeSyntheticTick,
  //    cumulativeBuildSyntheticTick, cumulativeScanWork) current at each
  //    poll: a caller's work stop and interrupt flag act through that
  //    callback, as under the built-in; a user interrupt ends the solve
  //    with kInterrupt.
  // The object does the rest of the skeleton's duties on a direct
  // answer, after the call: run data invalidated (valid after the kRun
  // entry), called_return_from_optimize_model set, and returnFromHighs
  // (sizes, consistency and retained-data checks, run clock stopped).
  // Everything else stays the object's, for every implementation: the
  // options, the model and its edits (with the hooks and the
  // invalidations of model status, info and solution they cause),
  // ranging, IIS and presolve data, and the materialisation rules
  // below.
  virtual HighsStatus resolve(BeersSimplexResolveState& state,
                              const BeersSimplexRequest& request) = 0;

  // Lazy export. Only a direct answer may leave parts pending; the
  // skeleton's answers (run, optimizeLp and every solve inside them) are
  // always written, so the built-in never holds a part back and this is
  // never called on it. The object calls exportParts(parts, solution,
  // basis) before any of its code reads, or rewrites in place, a pending
  // part (each getter of the solution or the basis included). It writes
  // exactly the vectors of those parts, at the dimensions of the LP the
  // answer was solved on, with the values an export right after the
  // solve would have written, and touches nothing else.
  //
  // An implementation keeps every part it reported pending, unchanged
  // and exportable, until its next resolve or clear(): no edit hook,
  // onNewBasis or invalidate() releases it. The object does not notify
  // it when it drops a part; at the next resolve, state.pending_parts
  // shows which of the reported parts the object still holds pending
  // (a cleared bit was exported or dropped). The object exports
  // everything pending before calling clear(), so clear() may discard
  // it.
  //
  // Re-entrancy: exportParts may be called while the implementation's
  // own resolve runs (a fallback into the skeleton exports everything
  // at its entry; a user callback may call a getter). The previous
  // answer must stay exportable until the wrapper writes pending_parts
  // for the new one, which is why it writes them last.
  //
  // Threads: the object is not thread-safe, and with parts pending its
  // const getters write (they export through mutable state), so no two
  // threads may read an object's solution or basis at the same time
  // while anything is pending.
  //
  // Reference validity: getSolution() and getBasis() return references
  // to the object's members, valid for the object's life; their content
  // is the current answer only as of the getter call. A holder that
  // keeps the reference across a later solve and reads it without
  // calling the getter again may see an older answer while parts are
  // pending (under the built-in it sees the new one), so it calls the
  // getter again after each solve.
  //
  // (a) Model edits keep what HiGHS keeps: the validity flags fall as
  // before and the vectors stay the last answer's. A part therefore
  // stays pending across an edit that only invalidates it (cost,
  // objective sense and offset, integrality edits, and the solution
  // across bound and coefficient edits). The object exports a part
  // first where the edit reads it or rewrites it in place: the basis
  // before bound, coefficient and scaling edits (the statuses of changed
  // nonbasic entries are rewritten, a basic column is tested, and the
  // bound hooks receive the basis), the primal values when a bound edit
  // without a useful basis tests them for feasibility. Before an edit
  // that changes the LP's dimensions (adding or deleting columns or
  // rows) it exports every pending part, so a pending part always has
  // the LP's dimensions; clearModel and passModel drop them instead, as
  // the vectors are resized to the new model.
  // (b) Setting from outside. setBasis drops a pending basis, which the
  // new basis replaces as a whole (the alien basis of an LP without rows
  // is written in place, so there the basis is exported first), and
  // keeps pending solution parts, because HiGHS keeps the solution
  // across setBasis: the implementation still owes them after
  // onNewBasis, whatever start it takes from the new basis. getIterate
  // drops a pending basis once it has replaced it. readBasis exports
  // the basis first (it starts from the current one); setSolution,
  // readSolution, crossover, postsolve and the other entries that merge
  // into or read what they then replace export everything first.
  virtual void exportParts(uint8_t parts, HighsSolution& solution,
                           HighsBasis& basis) = 0;

  // Discard all retained data (the next LP may have other dimensions)
  virtual void clear() = 0;
  // Keep the retained data allocated but mark it unusable
  virtual void invalidate() = 0;
  // Name of the LP the next solve works on, for logging
  virtual void setLpName(const std::string& name) = 0;
  // The factor pivot threshold the last solve ended with; false when
  // the last solve did not set one
  virtual bool pivotThresholdAfterSolve(double& threshold) const = 0;

  // Model edits. After each edit of its LP that changes columns, rows,
  // bounds, costs, a coefficient or scaling, the object calls one of
  // these, once the LP and the object's basis are edited, so lp has
  // the new dimensions and data. Not notified (the built-in reads them
  // from the LP when it is moved in for the next solve): objective sense
  // and offset changes and integrality changes; passHessian clears the
  // solver through clear(). An implementation keeping an incremental
  // edit log needs hooks for those first (see simplex_interface.md).
  //
  // Index collections name the edited entries. For deletions they are
  // in the index space before the edit, with dimension_ the old size;
  // a mask is the deletion mask during the call only (the object
  // rewrites mask_ to new indices right after it), so copy it, do not
  // keep a pointer. Added data is the tail of lp; the new matrix entries
  // are also passed on their own (column-wise for columns, row-wise for
  // rows), scaled by lp.scale_ when lp.scale_.has_scaling.
  virtual void onAddCols(const HighsLp& lp, const HighsBasis& basis,
                         const HighsSparseMatrix& new_cols) = 0;
  virtual void onAddRows(const HighsLp& lp, const HighsBasis& basis,
                         const HighsSparseMatrix& new_rows) = 0;
  virtual void onDeleteCols(const HighsLp& lp,
                            const HighsIndexCollection& deleted) = 0;
  virtual void onDeleteRows(const HighsLp& lp,
                            const HighsIndexCollection& deleted) = 0;
  virtual void onChangeCosts(const HighsLp& lp,
                             const HighsIndexCollection& changed) = 0;
  // Bound changes. When the object's basis is valid, its nonbasic
  // entries in changed already have their status for the new bounds;
  // otherwise basis is passed unchanged.
  virtual void onChangeColBounds(const HighsLp& lp, const HighsBasis& basis,
                                 const HighsIndexCollection& changed) = 0;
  virtual void onChangeRowBounds(const HighsLp& lp, const HighsBasis& basis,
                                 const HighsIndexCollection& changed) = 0;
  // value is the coefficient as stored in lp (unscaled, unlike the add
  // hooks' entries; 0 when it was dropped as small). No basis is
  // passed: when col is basic the object has already marked its basis
  // alien (basis_.alien, basis_.was_alien), since the basis matrix
  // changed.
  virtual void onChangeCoefficient(const HighsLp& lp, HighsInt row,
                                   HighsInt col, double value) = 0;
  // A column or row multiplied by scale_value (nonzero; a negative
  // value swaps the bounds and the basis status at a bound)
  virtual void onScaleCol(const HighsLp& lp, HighsInt col,
                          double scale_value) = 0;
  virtual void onScaleRow(const HighsLp& lp, HighsInt row,
                          double scale_value) = 0;
  // The object's basis was replaced (set, read or invalidated)
  virtual void onNewBasis() = 0;
  // The object rewrote its LP in place outside the edit hooks above: any
  // of the bounds, costs, matrix values, objective sense and offset may
  // differ from what the implementation saw (user objective and bound
  // scaling and unscaling, infinite-cost handling and its restore, the
  // repair of crossed bounds, semi-variable modifications, the fixed
  // discrete columns of a solution's completion and their restore, a
  // multi-objective blend, the dual-ray re-solve's costs restored, a sense
  // or offset change). An implementation keeping a copy of the LP treats
  // it as stale; the built-in reads the LP at every solve.
  virtual void onLpRewritten() = 0;

  // Basis and factor. formBasisAndFactor takes the object's basis
  // (solver_object.basis_). When that basis is alien, or not valid but
  // useful, it only repairs it (rank deficiency and missing basics
  // completed by logicals, which only_from_known_basis = false allows)
  // and returns ok without leaving a factor; otherwise it installs the
  // basis and factors it, and a basis that cannot be factored is an
  // error. The basic variables are in the order of the factor: j <
  // num_col a column, num_col + i the logical of row i. The pointer
  // basicIndex() returns, like that of dualEdgeWeights(), stays valid
  // until the next solve, factor, edit or clear. The solves use the
  // factor of the last solve or install, for the LP lp.
  virtual HighsStatus formBasisAndFactor(HighsLpSolverObject& solver_object,
                                         bool only_from_known_basis) = 0;
  virtual bool hasInvert() const = 0;
  virtual const HighsInt* basicIndex() const = 0;
  // Whether variable var (column, or num_col + row for a logical) is
  // nonbasic in the factored basis
  virtual bool isNonbasic(HighsInt var) const = 0;
  // vector := B^-1 vector, or B^-T vector when transpose
  virtual void basisSolve(const HighsLp& lp, HVector& vector,
                          bool transpose) = 0;
  // row_ep := value times row `row` of B^-1 (a BTRAN of value * e_row)
  virtual void basisInverseRow(const HighsLp& lp, HighsInt row, double value,
                               HVector& row_ep) = 0;
  // row_ep := the dual ray of the record (dualRayRecord), sparse; only
  // called when the record holds a ray. The built-in computes it as
  // basisInverseRow(lp, index, sign, row_ep); an implementation whose ray
  // is not a row of B^-1 answers its own ray.
  virtual void dualRaySparse(const HighsLp& lp, HVector& row_ep) = 0;
  // An estimate of the condition of B (exact: computed with B^-1)
  virtual double basisCondition(const HighsLp& lp, bool exact,
                                bool report) const = 0;

  // Ray records of the last solve: index (kNoRayIndex: none), sign and,
  // once computed by the object, the ray's values. They are returned as
  // mutable references the object writes into (the computed values;
  // around the cost change of its dual ray re-solve it saves and
  // restores the primal ray record, because the built-in clears its ray
  // records on new costs). HighsRayRecord is the built-in's structure.
  virtual HighsRayRecord& dualRayRecord() = 0;
  virtual HighsRayRecord& primalRayRecord() = 0;
  virtual void clearRayRecords() = 0;

  // The saved iterate (basis, factor and edge weights) of the
  // implementation: putIterate saves the current one, getIterate makes
  // the saved one current and sets basis to it. hasIterateToGet() means
  // "initialised for a new LP" (the built-in's condition for trying
  // getIterate), not "an iterate was put"; getIterate reports an error
  // when there is none.
  virtual bool hasIterateToGet() const = 0;
  virtual void putIterate() = 0;
  virtual HighsStatus getIterate(HighsLp& lp, HighsBasis& basis) = 0;
  // Warm data of the last solve: dual edge weights in the order of the
  // basic variables (nullptr when there are none), the primal phase 1
  // duals, the hot start record (HotStart is the built-in's structure)
  virtual const double* dualEdgeWeights() const = 0;
  virtual const std::vector<double>& primalPhase1Dual() const = 0;
  virtual const HotStart& hotStart() const = 0;

  // Ranging of the optimal solution of the last solve of
  // solver_object.lp_
  virtual HighsStatus ranging(HighsLpSolverObject& solver_object,
                              HighsRanging& ranging) = 0;

  // Work clocks (cumulative over the object's life) and statistics
  // (HighsSimplexStats is the built-in's structure)
  virtual double cumulativeSyntheticTick() const = 0;
  virtual double cumulativeBuildSyntheticTick() const = 0;
  virtual double cumulativeScanWork() const = 0;
  virtual const HighsSimplexStats& stats() const = 0;
  virtual void reportStats(FILE* file) const = 0;

  // Consistency checks of the retained data against the object's LP
  virtual bool retainedDataOk(const HighsLp& lp) const = 0;
  // false when a retained factor has another number of rows
  virtual bool factorRowCompatible(HighsInt num_row) const = 0;
};

// The factory of the engine implementation (BeersSimplex), which the
// Beers LP layer registers when the library is loaded
// (beers/lp_iface/LpSolverFactory.cpp), so that highs/ names no engine
// header: highs/ depends on this hook only, and the engine layer on the
// interface. A Highs object builds its simplex solver from its
// bilevel_simplex_solver option (Highs::selectSimplexSolver): the built-in
// HighsSimplex for "highs", the registered factory for "beers-lp". Without
// a registered factory "beers-lp" builds no simplex at all: every solve
// fails with an error (never a silent built-in solve), and an object built
// before the registration takes the engine at its next solve.
using BeersSimplexFactory = BeersSimplexSolver* (*)();
void setBeersSimplexFactory(BeersSimplexFactory factory);
BeersSimplexFactory beersSimplexFactory();

#endif  // LP_DATA_BEERS_SIMPLEX_SOLVER_H_
