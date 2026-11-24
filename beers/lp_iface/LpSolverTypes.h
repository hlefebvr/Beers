/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_iface/LpSolverTypes.h
 * @brief Value types of the solver-neutral LP interface.
 *
 * Design, conventions and the per-backend mappings:
 * beers/docs/lp_solver_interface.md.
 *
 * This header depends on the standard library only.
 *
 * Index space.  A "variable index" is j in [0, num_col) for column j and
 * num_col + i for the logical of row i.  Basic headers, scattered edge
 * weights and tableau positions use it.
 *
 * Signs.  Duals satisfy reduced_cost = c - A^T y in the model's sense.  Row
 * values are row ACTIVITIES (a_i x), never slacks.
 */
#ifndef LP_IFACE_LP_SOLVER_TYPES_H_
#define LP_IFACE_LP_SOLVER_TYPES_H_

#include <atomic>
#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <vector>

// Row/column index and count.  32-bit; a backend whose own index type is
// wider converts at its boundary (design note, "Neutral types").
typedef int LpIndex;

// Iteration counts and limits.
typedef int64_t LpCount;

// Infinite bound / no limit.  kLpInf is the canonical value and the one
// backends report.  On input, every bound with |v| >= kLpInfiniteBound is
// treated as infinite (the common solver convention; design note).
const double kLpInf = std::numeric_limits<double>::infinity();
const double kLpInfiniteBound = 1e20;
// Matrix coefficients with |a| >= kLpLargeMatrixValue (or not finite) are
// refused by every add, before the backend's solver sees them.
const double kLpLargeMatrixValue = 1e15;
// No iteration limit.
const LpCount kLpCountInf = std::numeric_limits<LpCount>::max();

// Outcome of a call.  Ordered by severity: kOk < kWarning < kError.
enum class LpReturn { kOk = 0, kWarning, kError };

// The worse of two call outcomes.
LpReturn lpWorseReturn(LpReturn a, LpReturn b);

// A bound pair is invalid when lower is +infinity or upper is -infinity
// (|v| >= kLpInfiniteBound counts as infinite): no point satisfies it, and
// loads and edits refuse it (kError, model unchanged).  Crossed finite
// bounds are valid input (LpSolverInterface, "Crossed bounds").
bool lpBoundsValid(double lower, double upper);
// Every pair of the two arrays (num entries) is valid.
bool lpBoundsValid(LpIndex num, const double* lower, const double* upper);

// Objective sense.
enum class LpSense { kMinimize = 0, kMaximize };

// Which implementation sits behind an LpSolverInterface, for identity and
// basis payloads.  The enumerators name the implementations; nothing else
// in the neutral layer does.  kNone names none (an LpBasis without
// payload); kDefault is the default backend; kBeersLp is the node-engine
// composite (BeersLpBackend) over it.
enum class LpBackendKind { kNone = 0, kDefault, kBeersLp };

// Outcome of one solve.  The mapping from each backend's native statuses is
// in the design note (status mapping table) and in each backend.
//
//  kNotSolved              no solve yet
//  kOptimal                optimal (an LP without columns is optimal iff
//                          every row admits 0, else infeasible; its
//                          objective is the offset)
//  kInfeasible             primal infeasible
//  kUnbounded              primal unbounded
//  kUnboundedOrInfeasible  one of the two, not told apart
//  kObjectiveCutoff        dual bound passed LpSolveRequest::objective_cutoff
//  kIterationLimit         iteration limit
//  kTimeLimit              wall-clock limit
//  kWorkLimit              work_limit / work_deadline reached
//  kInterrupted            the request's interrupt flag, or a backend-side
//                          interrupt
//  kUnknown                finished without a clean certificate
//  kError                  failed or refused
//
// kUnknown: the caller decides from LpSolveResult::basis_valid and the max
// infeasibilities.  LpSolveResult::native_status keeps the backend's raw
// code for any caller that must tell merged cases apart.
enum class LpStatus {
  kNotSolved = 0,
  kOptimal,
  kInfeasible,
  kUnbounded,
  kUnboundedOrInfeasible,
  kObjectiveCutoff,
  kIterationLimit,
  kTimeLimit,
  kWorkLimit,
  kInterrupted,
  kUnknown,
  kError,
};

// Algorithm for a solve.  kDefault = the backend's configured choice.
enum class LpMethod {
  kDefault = 0,
  kDualSimplex,
  kPrimalSimplex,
  kBarrier,
  kFirstOrder,
};

// Tri-state switch.  kDefault leaves the backend's configured value alone.
enum class LpToggle { kDefault = 0, kOff, kOn };

// Start of a solve.  kWarm uses whatever basis the instance holds (none ->
// cold); kCold drops basis and factorization first.
enum class LpStart { kWarm = 0, kCold };

// Thread policy, applied at solve time (an instance may be built on one
// thread and solved on another).
//  kInherit  the instance's own setting: the default backend touches
//            nothing (it runs on the calling thread's fork scheduler);
//            backends that cannot reach that scheduler never start their
//            automatic count
//  kSerial   one thread, on the calling thread
//  kFixed    LpSettings::num_threads threads
enum class LpThreads { kInherit = 0, kSerial, kFixed };

enum class LpSolutionStatus { kNone = 0, kInfeasible, kFeasible };

// Nonbasic/basic status of one variable.
//
// Row statuses describe the row ACTIVITY a_i x:
//   kLower  activity at row_lower      kUpper  activity at row_upper
//   kBasic  logical basic              kZero   free row/col, nonbasic at 0
//   kNonbasic  nonbasic, bound left to the backend (input only)
// On an equality row or a fixed column (lower == upper) a nonbasic kLower
// and kUpper are equivalent: a backend may report either, and setBasis
// accepts either.
enum class LpBasisStatus : uint8_t {
  kLower = 0,
  kBasic,
  kUpper,
  kZero,
  kNonbasic,
};

// An LP: min/max c^T x + offset  s.t.  row_lower <= A x <= row_upper,
// col_lower <= x <= col_upper.  A is column-wise (CSC): column j holds
// a_index / a_value [a_start[j], a_start[j + 1]); a_start has num_col + 1
// entries.  Infinite bounds are +-kLpInf.  Continuous variables only.
struct LpModel {
  LpIndex num_col = 0;
  LpIndex num_row = 0;
  LpSense sense = LpSense::kMinimize;
  double offset = 0.0;
  std::vector<double> col_cost;
  std::vector<double> col_lower;
  std::vector<double> col_upper;
  std::vector<double> row_lower;
  std::vector<double> row_upper;
  std::vector<LpIndex> a_start;
  std::vector<LpIndex> a_index;
  std::vector<double> a_value;

  // Sizes agree with num_col / num_row, a_start is monotone from 0 and
  // indices are in range.  Does not check values.
  bool consistent() const;
  void clear();
};

// A basis in neutral form, plus an optional backend payload.
//
// The payload exists so that migrating a resident LP stays bitwise neutral:
// a backend may carry solver state with the basis (edge weights, say), and
// dropping it on a backtrack would change the trajectory.  The payload is
// opaque: its layout and meaning are defined by the backend that
// payload_backend names (design note), which alone reads it; every other
// backend ignores it.  Callers copy it, never interpret it.
struct LpBasis {
  // The statuses describe a basis at all.
  bool valid = false;
  // Exactly num_row basic variables and consistent statuses, as returned by
  // getBasis().  false = may be incomplete or singular; the backend repairs
  // it.
  bool exact = false;
  std::vector<LpBasisStatus> col_status;
  std::vector<LpBasisStatus> row_status;

  // Opaque backend payload.  kNone = none.
  LpBackendKind payload_backend = LpBackendKind::kNone;
  std::vector<double> payload_values;
  // Fixed size on purpose: bases are copied per search node, and a vector
  // here would add a heap allocation to every copy.  A backend that needs
  // more integers stores them in payload_values.
  int64_t payload_tags[2] = {-1, -1};

  void clear();
};

// The state a basis was handed out from, as its backend tagged it: the
// payload kind and tags of that basis and nothing else (no statuses), so a
// search can remember it per queued node for a few bytes.  Opaque like the
// payload; a backend that does not tag states never matches one.
struct LpStartTag {
  LpBackendKind backend = LpBackendKind::kNone;
  int64_t tags[2] = {-1, -1};
  // Set by a backend's keepStart: the backend keeps the named state
  // at most while some copy of this tag (an open node, a node on the
  // search stack) still exists.  Empty when nothing was kept.
  std::shared_ptr<void> holder;

  LpStartTag() = default;
  explicit LpStartTag(const LpBasis& basis)
      : backend(basis.payload_backend),
        tags{basis.payload_tags[0], basis.payload_tags[1]} {}
};

// Sparse vector with a dense value array.  index[0..count) lists the
// nonzeros in the order the backend produced them (preserved, so downstream
// aggregation sums in the same order).  array has size dim and is zero
// outside the listed positions.
struct LpSparseVector {
  LpIndex dim = 0;
  LpIndex count = 0;
  std::vector<LpIndex> index;
  std::vector<double> array;

  void setup(LpIndex dimension);
  // Zero the listed positions, count = 0 (O(count)).
  void clear();
};

// Optional capabilities, declared by the backend (LpSolverInterface::
// capabilities()).  Everything not listed here is required core.
enum LpCapability : uint32_t {
  // getFarkasRay(): proof multipliers for an infeasible LP.
  kLpCapabilityFarkasRay = 1u << 0,
  // basicHeader(), basisInverseRow(), tableauRow(), tableauColumn().
  kLpCapabilityTableau = 1u << 1,
  // saveIterate()/restoreIterate() keep basis AND factorization AND edge
  // weights.  Without it the base class emulates them with
  // getBasis()/setBasis().
  kLpCapabilityIterateSnapshot = 1u << 2,
  // dualEdgeWeights() returns weights in basis-position order.
  kLpCapabilityDualEdgeWeights = 1u << 3,
  // 1u << 4 is unused.
  // Methods beyond dual simplex (which is core).
  kLpCapabilityPrimalSimplex = 1u << 5,
  kLpCapabilityBarrier = 1u << 6,
  kLpCapabilityCrossover = 1u << 7,
  kLpCapabilityFirstOrder = 1u << 8,
  // setPrimalStart(): column values the next solve starts from.
  kLpCapabilityPrimalStart = 1u << 9,
  // reduceModel() / expandReduced(): the backend's LP presolve and
  // postsolve as a service, without a solve.
  kLpCapabilityReduction = 1u << 10,
};

// Performance hints on a request.  A hint never changes the result
// contract; a backend that does not know one ignores it.
enum LpHint : uint32_t {
  kLpHintNone = 0,
  // Actual main-tree node of a continuous complementarity model, with no
  // integer branching: probe, heuristic, sub-MIP and side-worker solves do
  // not set it; that model's root re-solves set it together with
  // kLpHintBilevelRoot.
  kLpHintBilevelPairTree = 1u << 1,
  // A persistent auxiliary LP of pair branching re-solved after sparse
  // cost, column-bound and row-side edits: the lambda-cleanup LP and the
  // face LP of the face-canonical branching point.  A backend may answer it
  // with a specialised solver of its own.
  kLpHintBilevelCleanup = 1u << 2,
  // Bits 0 and 3 to 6 are unused (retired hints).
  // A warm re-solve of the complementarity probe's private LP copy after
  // its first solve: one forced pair side (column or row bound edits, plus
  // the release of the previous side and any decided sides), the probe's
  // cutoff and iteration cap.  Same solve contract as the tree hints.  Set
  // together with kLpHintBilevelPairTree on a pure-pair model, alone
  // otherwise; a backend may use the difference for its solver settings.
  kLpHintComplProbe = 1u << 7,
  // The caller does not read max_primal_infeasibility /
  // max_dual_infeasibility of this solve's result; a backend may leave them
  // unknown (+kLpInf) instead of computing them (the lambda-cleanup
  // solves, where the measures cost an O(n + m) pass per call).
  kLpHintNoQualityMeasures = 1u << 8,
  // Class marker, with kLpHintBilevelCleanup: the face LP of the
  // face-canonical branching point, as opposed to the lambda-cleanup LP.  A
  // backend may tell the two apart by it (class tallies, solve settings).
  kLpHintFaceLp = 1u << 9,
  // A warm re-solve of a root LP after its first solve since the model
  // was loaded: a separation round's re-solve after cut rows were appended,
  // a cut-aging re-solve after cut rows were deleted, or a re-solve after
  // the root's propagation or reduced-cost fixing tightened column bounds.
  // Set together with the hint of the tree the same LP serves next:
  // kLpHintBilevelPairTree (the main MIP of a pure-pair model) or
  // kLpHintMipTree (a model with integer columns or without pairs, a
  // sub-MIP); the same solve contract as the tree hints.  A backend may
  // tell root re-solves from tree nodes by it.
  kLpHintBilevelRoot = 1u << 10,
  // A tree node LP the pair-tree hint does not cover: a node of a tree
  // that branches on integer columns, of a model without complementarity
  // pairs, or of a sub-MIP's own tree, and that node's separation, aging
  // and conflict re-solves; with kLpHintBilevelRoot, the root re-solves of
  // such a model.  Bound edits (branching, propagation) and row events
  // (cuts) since the last solve; the same solve contract as the pair-tree
  // hint.
  kLpHintMipTree = 1u << 11,
  // Class marker, with kLpHintMipTree: a strong-branching trial on the
  // node's LP (a child's bounds from the node's saved iterate) or the
  // re-solve that restores the node after its trials.
  kLpHintTrial = 1u << 12,
  // Class marker, with kLpHintBilevelPairTree or kLpHintMipTree (the hint
  // the model's tree nodes carry): a node LP of a heuristic search on a
  // private copy of the relaxation's LP (a dive of a root or node
  // heuristic, a neighbourhood search), and that node's conflict
  // re-solve.  Bound edits since the copy's last solve; the request may
  // carry a work limit or deadline, and the solve then ends with
  // kWorkLimit as for any backend.
  kLpHintDive = 1u << 13,
  // The first solve of an LP that holds no basis: the main MIP's root LP
  // after a model load, or an auxiliary LP's first solve.  The request may
  // run with LP presolve (the configured or the requested one).  A backend
  // may answer it with a specialised solver of its own: behind the LP
  // presolve (LpSolverInterface::reduceModel) when presolve is on, from
  // the slack basis otherwise.  Set together with the hint the model's
  // tree nodes carry (kLpHintBilevelPairTree or kLpHintMipTree), which
  // selects that solver's settings, or alone on an auxiliary LP.
  kLpHintColdStart = 1u << 14,
  // A persistent auxiliary LP of a primal heuristic (the dual LP and the
  // pinned LPs of the dual vertex search, the completion's follower and
  // selection LPs, the polish LP): re-solved after cost, column-bound and
  // row-side edits or from a basis the caller installed, with basis and
  // tableau reads between the solves.  Its first solve holds no basis and
  // may run with LP presolve; a request with a basis is a warm solve
  // whatever its presolve field says.  The request may carry a work limit
  // or deadline, and the solve then ends with kWorkLimit as for any
  // backend.  A backend may answer it with a specialised solver of its
  // own.  Set alone.
  kLpHintAuxiliary = 1u << 15,
};

// Sticky configuration, applied by configure().  Every field has a "leave
// alone" value, so a backend wrapped around an already-configured solver
// keeps its configuration bit for bit.
struct LpSettings {
  // < 0: leave alone.
  double primal_feasibility_tolerance = -1.0;
  double dual_feasibility_tolerance = -1.0;
  // < 0: leave alone.
  int random_seed = -1;
  // Solver log output.
  LpToggle output = LpToggle::kDefault;
  LpToggle presolve = LpToggle::kDefault;
  LpMethod method = LpMethod::kDefault;
  LpThreads threads = LpThreads::kInherit;
  // Used by LpThreads::kFixed only; 0 = the backend's automatic count.
  int num_threads = 0;
  // Parallelism inside one solve.  kDefault: leave alone.  The thread
  // policy takes precedence: kSerial implies no intra-solve parallelism
  // whatever this says; with kInherit or kFixed this toggle decides.
  LpToggle parallel = LpToggle::kDefault;
  // Simplex iteration limit of every solve that does not set its own.  < 0:
  // leave alone; kLpCountInf: no limit.
  LpCount iteration_limit = -1;
};

// One solve.  Every limit is PER SOLVE: the backend converts it to whatever
// its clock needs and restores its configured value after the solve.  The
// defaults impose nothing and leave the configured values in force.
struct LpSolveRequest {
  LpStart start = LpStart::kWarm;
  LpMethod method = LpMethod::kDefault;     // overrides LpSettings::method
  LpToggle presolve = LpToggle::kDefault;   // overrides LpSettings::presolve
  LpToggle crossover = LpToggle::kDefault;  // barrier/first-order only
  // Barrier with crossover only.  kOff: the backend returns the crossover
  // basis of the model as it stands (after its LP presolve's postsolve)
  // and leaves the solve's finish to the caller's own simplex: status
  // kUnknown with a valid basis unless the backend confirmed optimality
  // (or the barrier solve decided the LP) without a simplex.  A backend may
  // ignore it and finish the solve as usual.
  LpToggle crossover_cleanup = LpToggle::kDefault;

  // Wall seconds for this solve.  kLpInf = none; <= 0 = stop at once (the
  // backend never passes its solver a negative limit, which some methods
  // read as "none").
  double time_limit = kLpInf;
  // Work for this solve, in LP work units (see LpSolverInterface::effort()).
  // kLpInf = none.  May bound only the counted part of the method's work;
  // see LpSolverInterface::honoursWorkLimit() and countsAllWork().
  double work_limit = kLpInf;
  // Absolute stop on LpSolverInterface::effort() of THIS instance; the
  // tighter of work_limit and work_deadline applies.  Lets a migrated work
  // clamp keep its cumulative stop value without a subtract/add round trip.
  double work_deadline = kLpInf;
  // Simplex iterations for this solve.  kLpCountInf = none.
  LpCount iteration_limit = kLpCountInf;
  // Barrier iterations for this solve.  kLpCountInf = none.
  LpCount ipm_iteration_limit = kLpCountInf;
  // Objective cutoff in the model's sense, ADVISORY: for minimisation the
  // backend MAY stop with kObjectiveCutoff once its dual bound exceeds it;
  // it may also ignore it (for example while solving a presolved model) and
  // finish with another status.  kLpInf = none.  Stage 1 refuses a finite
  // cutoff on a maximisation model.
  double objective_cutoff = kLpInf;

  // Polled by the backend during the solve; true -> stop with kInterrupted.
  // Not owned.  nullptr = none.
  const std::atomic<bool>* interrupt = nullptr;

  uint32_t hints = kLpHintNone;  // LpHint bits
};

// Which of a backend's solvers produced a result.  A backend may answer
// requests whose hints select a specialised route with a solver of its own
// and fall back to its standard solver; the result contract is the same
// either way.  For diagnostics and for callers' route policies (warm-start
// bookkeeping, measured route comparisons), never for correctness.
enum class LpSolveRoute {
  kStandard = 0,         // the backend's standard solver (also: no route)
  kSpecialised,          // the specialised solver the hints selected
  kStandardAfterDecline  // that solver declined; the standard one answered
};

// What a solve produced.  Vectors are not copied here; read them through
// the interface accessors.
struct LpSolveResult {
  LpStatus status = LpStatus::kNotSolved;
  // Outcome of the backend call.
  LpReturn call_status = LpReturn::kOk;
  // Backend's raw status code, for diagnostics and for the rare caller that
  // must tell merged statuses apart.  -1 = none (refused before a solve).
  int native_status = -1;
  double objective = kLpInf;
  LpSolutionStatus primal_status = LpSolutionStatus::kNone;
  LpSolutionStatus dual_status = LpSolutionStatus::kNone;
  bool basis_valid = false;
  // Unscaled maximum infeasibilities, >= 0.  Unknown is +kLpInf, so "is it
  // within tolerance" is a single comparison.
  double max_primal_infeasibility = kLpInf;
  double max_dual_infeasibility = kLpInf;
  // Iterations of THIS solve: 0 for a method that did not run in it, -1
  // when the call failed (status kError: refused, or the backend call
  // returned an error).  On kError the other scalars are "unknown" too
  // (objective kLpInf, solution status kNone, infeasibilities kLpInf);
  // native_status may still carry the backend's raw code.
  LpCount simplex_iterations = -1;
  LpCount ipm_iterations = -1;
  LpCount crossover_iterations = -1;
  // Work of this solve in LP work units, and wall seconds.  Both include
  // every route the backend tried (a declined specialised attempt and its
  // fallback alike).
  double work = 0.0;
  double seconds = 0.0;
  // The largest work (LP work units) one iteration of this solve was
  // charged, where the backend measures it (0 = not measured).  A
  // work-limited solve stops at the first iteration that starts with its
  // limit spent, so it can pass the limit by up to this much.
  double max_step_work = 0.0;
  LpSolveRoute route = LpSolveRoute::kStandard;
};

// Mutations made directly on a backend's native solver (outside this
// interface) that the interface did not see.  Bit mask.
enum LpExternalChange : uint32_t {
  kLpExternalChangeNone = 0,
  kLpExternalChangeBounds = 1u << 0,
  kLpExternalChangeCosts = 1u << 1,
  kLpExternalChangeStructure = 1u << 2,  // rows/cols/coefficients/model
  kLpExternalChangeBasis = 1u << 3,      // basis set or solver state cleared
  kLpExternalChangeOptions = 1u << 4,
};

// The node engine over the standard backend: kBeersLp wraps it in the
// Beers LP composite (BeersLpBackend), kNone builds it alone.
enum class LpNodeEngine { kNone = 0, kBeersLp };
// "none" / "beers-lp".
const char* lpNodeEngineName(LpNodeEngine engine);
bool lpNodeEngineFromString(const std::string& name, LpNodeEngine& engine);

// The values a solve uses where a request sets none (the backend's
// configuration as it stands, however it was set).  A negative tolerance
// or drop threshold means unknown.
struct LpSolveDefaults {
  double primal_feasibility_tolerance = -1.0;
  double dual_feasibility_tolerance = -1.0;
  // Simplex iteration limit; kLpCountInf: none.
  LpCount iteration_limit = kLpCountInf;
  // Wall seconds a solve without its own time limit may take; kLpInf: none.
  double time_limit = kLpInf;
  // Magnitude at or below which addRows / addCols drop a matrix entry.
  double small_matrix_value = -1.0;
  // LP presolve of a solve whose request leaves it alone: kOn / kOff;
  // kDefault: the backend cannot tell.
  LpToggle presolve = LpToggle::kDefault;
  // The random seed configure() set (LpSettings::random_seed); 0: the
  // backend's default sequence.
  int random_seed = 0;
};

// The outcome of LpSolverInterface::reduceModel.
//  decided  kNotSolved: `model` is the reduced LP (a minimisation, also
//           for a maximisation model: its objective value is then the
//           negated one), possibly without rows or columns.
//           kInfeasible / kUnboundedOrInfeasible: the reduction decided
//           the LP; no model.  kTimeLimit: the time limit ended it; no
//           model.
//  changed  the reduction removed something (false: `model` is the LP as
//           loaded, in minimisation form).
//  work     deterministic work of the reduction, in the backend's native
//           effort (0: not counted).
struct LpReduction {
  LpStatus decided = LpStatus::kNotSolved;
  bool changed = false;
  LpModel model;
  double work = 0.0;
};

// What a backend that serves as another backend's standard (delegate)
// solver tells its owner when it is changed or handed out outside the
// owner's calls (LpSolverInterface::setDelegateOwner).
enum class LpDelegateEvent {
  kOptions = 0,  // backend-specific configuration changed
  kModel,        // model replaced through a backend-specific load
  kRawRead,      // the native solver is handed out read-only
  kRawWrite      // the native solver is handed out mutable
};

const char* lpStatusToString(LpStatus status);
const char* lpBackendName(LpBackendKind kind);

#endif  // LP_IFACE_LP_SOLVER_TYPES_H_
