/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_iface/LpSolverTypes.h
 * @brief Neutral value types of the LPs on their solver objects
 * (BeersObjectLp), the engine's routes and the request dump.
 *
 * Design and conventions: beers/docs/simplex_interface.md.
 *
 * This header depends on the standard library and beers/lp/LpTypes.h only.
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

#include "beers/lp/LpTypes.h"

// Matrix coefficients with |a| >= kLpLargeMatrixValue (or not finite) are
// refused by every add, before the solver object sees them.
const double kLpLargeMatrixValue = 1e15;

// Outcome of a call.  Ordered by severity: kOk < kWarning < kError.
enum class LpReturn { kOk = 0, kWarning, kError };

// A bound pair is invalid when lower is +infinity or upper is -infinity
// (|v| >= kLpInfiniteBound counts as infinite): no point satisfies it, and
// loads and edits refuse it (kError, model unchanged).  Crossed finite
// bounds are valid input (the solve reports the LP infeasible).
bool lpBoundsValid(double lower, double upper);
// Every pair of the two arrays (num entries) is valid.
bool lpBoundsValid(LpIndex num, const double* lower, const double* upper);

// Outcome of one solve.  The mapping from the solver object's model status
// is BeersObjectLp::mapResult (beers/docs/simplex_interface.md).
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
//  kInterrupted            the request's interrupt flag, or the solver
//                          object's own interrupt
//  kUnknown                finished without a clean certificate
//  kError                  failed or refused
//
// kUnknown: the caller decides from LpSolveResult::basis_valid and the max
// infeasibilities.  LpSolveResult::native_status keeps the model status's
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

// Algorithm for a solve.  kDefault = the LP's configured choice.
enum class LpMethod {
  kDefault = 0,
  kDualSimplex,
  kPrimalSimplex,
  kBarrier,
};

// Tri-state switch.  kDefault leaves the LP's configured value alone.
enum class LpToggle { kDefault = 0, kOff, kOn };

// Start of a solve.  kWarm uses whatever basis the instance holds (none ->
// cold); kCold drops basis and factorization first.
enum class LpStart { kWarm = 0, kCold };

// Thread policy, applied at solve time (an instance may be built on one
// thread and solved on another).
//  kInherit  the instance's own setting: nothing is touched (the solve
//            runs on the calling thread's fork scheduler)
//  kSerial   one thread, on the calling thread
//  kFixed    LpSettings::num_threads threads
enum class LpThreads { kInherit = 0, kSerial, kFixed };

enum class LpSolutionStatus { kNone = 0, kInfeasible, kFeasible };

// The state a basis was handed out from, as its simplex solver tagged it:
// the payload kind and tags of that basis and nothing else (no statuses),
// so a search can remember it per queued node for a few bytes.  Opaque like
// the payload; a simplex solver that does not tag states never matches one.
struct LpStartTag {
  BeersLpSource source = BeersLpSource::kNone;
  int64_t tags[2] = {-1, -1};
  // Set by the simplex solver's keepStart: it keeps the named state
  // at most while some copy of this tag (an open node, a node on the
  // search stack) still exists.  Empty when nothing was kept.
  std::shared_ptr<void> holder;

  LpStartTag() = default;
  explicit LpStartTag(const LpBasis& basis)
      : source(basis.payload_source),
        tags{basis.payload_tags[0], basis.payload_tags[1]} {}
};

// Optional capabilities of an LP, as the request dump records them
// (BeersObjectLp::kCapabilities).  Everything not listed here is core.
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
  // 1u << 8 is unused.
  // setPrimalStart(): column values the next solve starts from.
  kLpCapabilityPrimalStart = 1u << 9,
  // 1u << 10 is unused.
};

// Performance hints on a request.  A hint never changes the result
// contract; a simplex solver that does not know one ignores it.
enum LpHint : uint32_t {
  kLpHintNone = 0,
  // Actual main-tree node of a continuous complementarity model, with no
  // integer branching: probe, heuristic, sub-MIP and side-worker solves do
  // not set it; that model's root re-solves set it together with
  // kLpHintBilevelRoot.
  kLpHintBilevelPairTree = 1u << 1,
  // A persistent auxiliary LP of pair branching re-solved after sparse
  // cost, column-bound and row-side edits: the lambda-cleanup LP and the
  // face LP of the face-canonical branching point.  The engine's routes may answer it
  // with a solver of their own.
  kLpHintBilevelCleanup = 1u << 2,
  // Bits 0 and 3 to 6 are unused (retired hints).
  // A warm re-solve of the complementarity probe's private LP copy after
  // its first solve: one forced pair side (column or row bound edits, plus
  // the release of the previous side and any decided sides), the probe's
  // cutoff and iteration cap.  Same solve contract as the tree hints.  Set
  // together with kLpHintBilevelPairTree on a pure-pair model, alone
  // otherwise; the engine's routes may use the difference for its solver settings.
  kLpHintComplProbe = 1u << 7,
  // The caller does not read max_primal_infeasibility /
  // max_dual_infeasibility of this solve's result; the engine's routes may leave them
  // unknown (+kLpInf) instead of computing them (the lambda-cleanup
  // solves, where the measures cost an O(n + m) pass per call).
  kLpHintNoQualityMeasures = 1u << 8,
  // Class marker, with kLpHintBilevelCleanup: the face LP of the
  // face-canonical branching point, as opposed to the lambda-cleanup LP.  The
  // engine's routes may tell the two apart by it (class tallies, solve settings).
  kLpHintFaceLp = 1u << 9,
  // A warm re-solve of a root LP after its first solve since the model
  // was loaded: a separation round's re-solve after cut rows were appended,
  // a cut-aging re-solve after cut rows were deleted, or a re-solve after
  // the root's propagation or reduced-cost fixing tightened column bounds.
  // Set together with the hint of the tree the same LP serves next:
  // kLpHintBilevelPairTree (the main MIP of a pure-pair model) or
  // kLpHintMipTree (a model with integer columns or without pairs, a
  // sub-MIP); the same solve contract as the tree hints.  The engine's routes may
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
  // kWorkLimit as for any LP.
  kLpHintDive = 1u << 13,
  // The first solve of an LP that holds no basis: the main MIP's root LP
  // after a model load, or an auxiliary LP's first solve.  The request may
  // run with LP presolve (the configured or the requested one).  The engine's
  // routes may answer it with a solver of their own: behind the LP
  // presolve (the routes' host reduces the model) when presolve is on, from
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
  // LP.  The engine's routes may answer it with a solver of their
  // own.  Set alone.
  kLpHintAuxiliary = 1u << 15,
};

// Sticky configuration, applied by configure().  Every field has a "leave
// alone" value, so an LP built over an already-configured solver object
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
  // Used by LpThreads::kFixed only; 0 = the LP's automatic count.
  int num_threads = 0;
  // Parallelism inside one solve.  kDefault: leave alone.  The thread
  // policy takes precedence: kSerial implies no intra-solve parallelism
  // whatever this says; with kInherit or kFixed this toggle decides.
  LpToggle parallel = LpToggle::kDefault;
  // Simplex iteration limit of every solve that does not set its own.  < 0:
  // leave alone; kLpCountInf: no limit.
  LpCount iteration_limit = -1;
};

// One solve.  Every limit is PER SOLVE: the LP converts it to whatever
// its clock needs and restores its configured value after the solve.  The
// defaults impose nothing and leave the configured values in force.
struct LpSolveRequest {
  LpStart start = LpStart::kWarm;
  LpMethod method = LpMethod::kDefault;     // overrides LpSettings::method
  LpToggle presolve = LpToggle::kDefault;   // overrides LpSettings::presolve
  LpToggle crossover = LpToggle::kDefault;  // barrier only
  // Barrier with crossover only.  kOff: the LP returns the crossover
  // basis of the model as it stands (after its LP presolve's postsolve)
  // and leaves the solve's finish to the caller's own simplex: status
  // kUnknown with a valid basis unless the LP confirmed optimality
  // (or the barrier solve decided the LP) without a simplex.  An LP may
  // ignore it and finish the solve as usual.
  LpToggle crossover_cleanup = LpToggle::kDefault;

  // Wall seconds for this solve.  kLpInf = none; <= 0 = stop at once (the
  // LP never passes its solver a negative limit, which some methods
  // read as "none").
  double time_limit = kLpInf;
  // Work for this solve, in LP work units (see BeersObjectLp::effort()).
  // kLpInf = none.  May bound only the counted part of the method's work;
  // see BeersObjectLp::honoursWorkLimit().
  double work_limit = kLpInf;
  // Absolute stop on BeersObjectLp::effort() of THIS LP; the
  // tighter of work_limit and work_deadline applies.  Lets a migrated work
  // clamp keep its cumulative stop value without a subtract/add round trip.
  double work_deadline = kLpInf;
  // Simplex iterations for this solve.  kLpCountInf = none.
  LpCount iteration_limit = kLpCountInf;
  // Barrier iterations for this solve.  kLpCountInf = none.
  LpCount ipm_iteration_limit = kLpCountInf;
  // Objective cutoff in the model's sense, ADVISORY: for minimisation the
  // LP MAY stop with kObjectiveCutoff once its dual bound exceeds it;
  // it may also ignore it (for example while solving a presolved model) and
  // finish with another status.  kLpInf = none.  Stage 1 refuses a finite
  // cutoff on a maximisation model.
  double objective_cutoff = kLpInf;

  // Polled by the LP during the solve; true -> stop with kInterrupted.
  // Not owned.  nullptr = none.
  const std::atomic<bool>* interrupt = nullptr;

  uint32_t hints = kLpHintNone;  // LpHint bits
};

// Who answered a request.  An LP with the engine's routes may answer a
// hinted request by them; what they do not take goes to the solver
// object's own solve, and a request the routes decline is returned
// unanswered.  The result contract is the same either way.
enum class LpSolveRoute {
  kObject = 0,  // the solver object's own solve (also: no route)
  kSpecialised,  // the engine's routes answered
  kUnanswered    // the routes declined; the request is unanswered
};

// What a solve produced.  Vectors are not copied here; read them through
// the object LP's answer views.
struct LpSolveResult {
  LpStatus status = LpStatus::kNotSolved;
  // Outcome of the LP call.
  LpReturn call_status = LpReturn::kOk;
  // The solver object's raw status code, for diagnostics and for the rare caller that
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
  // when the call failed (status kError: refused, or the LP call
  // returned an error).  On kError the other scalars are "unknown" too
  // (objective kLpInf, solution status kNone, infeasibilities kLpInf);
  // native_status may still carry the LP's raw code.
  LpCount simplex_iterations = -1;
  LpCount ipm_iterations = -1;
  LpCount crossover_iterations = -1;
  // Work of this solve in LP work units, and wall seconds.  Both include
  // every route the LP tried (a declined specialised attempt and its
  // fallback alike).
  double work = 0.0;
  double seconds = 0.0;
  // The largest work (LP work units) one iteration of this solve was
  // charged, where the LP measures it (0 = not measured).  A
  // work-limited solve stops at the first iteration that starts with its
  // limit spent, so it can pass the limit by up to this much.
  double max_step_work = 0.0;
  LpSolveRoute route = LpSolveRoute::kObject;
};

// The values a solve uses where a request sets none (the LP's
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
  // kDefault: the LP cannot tell.
  LpToggle presolve = LpToggle::kDefault;
  // The random seed configure() set (LpSettings::random_seed); 0: the
  // LP's default sequence.
  int random_seed = 0;
};

// The outcome of an LP presolve run as a service without a solve
// (BeersLpRouteHost::reduceModel).
//  decided  kNotSolved: `model` is the reduced LP (a minimisation, also
//           for a maximisation model: its objective value is then the
//           negated one), possibly without rows or columns.
//           kInfeasible / kUnboundedOrInfeasible: the reduction decided
//           the LP; no model.  kTimeLimit: the time limit ended it; no
//           model.
//  changed  the reduction removed something (false: `model` is the LP as
//           loaded, in minimisation form).
//  work     deterministic work of the reduction, in the LP's native
//           effort (0: not counted).
struct LpReduction {
  LpStatus decided = LpStatus::kNotSolved;
  bool changed = false;
  LpModel model;
  double work = 0.0;
  // The host booked `work` on its clock itself (the caller only reports
  // it, it does not charge it again).
  bool booked = false;
};

const char* lpStatusToString(LpStatus status);
const char* beersLpSourceName(BeersLpSource kind);

#endif  // LP_IFACE_LP_SOLVER_TYPES_H_
