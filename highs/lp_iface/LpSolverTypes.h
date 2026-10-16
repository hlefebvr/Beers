/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/LpSolverTypes.h
 * @brief Value types of the solver-neutral LP interface.
 *
 * Design and conventions: highs/bilevel/docs/lp_solver_interface.md.  This
 * header names no solver object.  The only HiGHS types it uses are the plain
 * lp_data containers every caller already builds (HighsLp for models, the
 * kHighsInf / kHighsIInf sentinels, HighsStatus for call outcomes); they
 * carry no solver behaviour.
 *
 * Index space.  A "variable index" is j in [0, num_col) for column j and
 * num_col + i for the logical of row i.  Basic headers, scattered edge
 * weights and tableau positions use it.
 *
 * Signs.  Duals satisfy reduced_cost = c - A^T y in the model's sense, the
 * convention HiGHS and CPLEX (CPXgetpi / CPXgetdj) share.  Row values are
 * row ACTIVITIES (a_i x), never slacks.
 */
#ifndef LP_IFACE_LP_SOLVER_TYPES_H_
#define LP_IFACE_LP_SOLVER_TYPES_H_

#include <atomic>
#include <cstdint>
#include <string>
#include <vector>

#include "lp_data/HConst.h"
#include "lp_data/HighsStatus.h"
#include "util/HighsInt.h"

// Which implementation sits behind an LpSolverInterface.
enum class LpBackendKind { kHighs = 0, kCplex };

// Outcome of one solve.  Mapping (full table in the design note):
//
//  LpStatus                 HighsModelStatus            CPLEX CPXgetstat
//  kNotSolved               kNotset                     (no solve yet)
//  kOptimal                 kOptimal, kModelEmpty       CPX_STAT_OPTIMAL
//  kInfeasible              kInfeasible                 CPX_STAT_INFEASIBLE
//  kUnbounded               kUnbounded                  CPX_STAT_UNBOUNDED
//  kUnboundedOrInfeasible   kUnboundedOrInfeasible      CPX_STAT_INForUNBD
//  kObjectiveCutoff         kObjectiveBound             CPX_STAT_ABORT_OBJ_LIM,
//                                                       CPX_STAT_ABORT_DUAL_OBJ_LIM
//  kIterationLimit          kIterationLimit             CPX_STAT_ABORT_IT_LIM
//  kTimeLimit               kTimeLimit                  CPX_STAT_ABORT_TIME_LIM
//  kWorkLimit               kInterrupt, fired by the    CPX_STAT_ABORT_DETTIME_LIM
//                           backend's own work clamp
//  kInterrupted             kInterrupt (caller flag or  CPX_STAT_ABORT_USER
//                           chained callback),
//                           kHighsInterrupt
//  kUnknown                 kUnknown, kObjectiveTarget  CPX_STAT_OPTIMAL_INFEAS,
//                                                       CPX_STAT_NUM_BEST,
//                                                       CPX_STAT_FEASIBLE
//  kError                   every *Error, kMemoryLimit, any other / failed call
//                           kSolutionLimit
//
// kUnknown means "finished without a clean certificate"; the caller decides
// from LpSolveResult::basis_valid and the max infeasibilities, exactly as
// HighsLpRelaxation::run does today.  LpSolveResult::native_status keeps the
// backend's raw code for any caller that must tell merged cases apart.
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

// Algorithm for a solve.  kDefault = the backend's configured choice (for the
// HiGHS backend: whatever its Highs options currently say).
enum class LpMethod {
  kDefault = 0,
  kDualSimplex,
  kPrimalSimplex,
  kBarrier,     // HiGHS: IPX or HiPO (backend configuration picks); CPLEX:
                // CPX_ALG_BARRIER
  kFirstOrder,  // HiGHS: PDLP; CPLEX: none (refused)
};

// Tri-state switch.  kDefault leaves the backend's configured value alone.
enum class LpToggle { kDefault = 0, kOff, kOn };

// Start of a solve.  kWarm uses whatever basis the instance holds (none ->
// cold); kCold drops basis and factor first (Highs::clearSolver,
// CPXcopybase of an all-slack basis / CPX_PARAM_ADVIND=0).
enum class LpStart { kWarm = 0, kCold };

// Thread policy, applied at solve time (an instance may be built on one
// thread and solved on another).
//  kInherit  touch nothing (HiGHS: threads/parallel options as configured)
//  kSerial   one thread on the CALLING thread; for HiGHS this is
//            mip/HighsAuxiliarySolve.h semantics (threads = attached
//            scheduler size, parallel = off); CPLEX CPX_PARAM_THREADS = 1
//  kFixed    LpSettings::num_threads threads; never valid on a thread that
//            belongs to a HiGHS scheduler of a different size
enum class LpThreads { kInherit = 0, kSerial, kFixed };

enum class LpSolutionStatus { kNone = 0, kInfeasible, kFeasible };

// Nonbasic/basic status of one variable.  Numerically identical to
// HighsBasisStatus (asserted below), so the HiGHS backend converts by copy.
//
// Row statuses describe the row ACTIVITY a_i x:
//   kLower  activity at row_lower      kUpper  activity at row_upper
//   kBasic  logical basic              kZero   free row/col, nonbasic at 0
//   kNonbasic  nonbasic, bound left to the backend (input only)
// Equality rows (lower == upper) use kLower.
//
// CPLEX reports the status of the row's slack/surplus/range variable
// instead (CPXgetbase rstat).  The CPLEX backend always loads ranged rows as
// sense 'R' with rhs = row_lower and rngval = row_upper - row_lower >= 0, so
// the translation is fixed:
//   sense 'L' (row_lower = -inf):  CPX_AT_LOWER <-> kUpper
//   sense 'G' (row_upper = +inf):  CPX_AT_LOWER <-> kLower
//   sense 'E':                     CPX_AT_LOWER <-> kLower
//   sense 'R':  CPX_AT_LOWER <-> kLower,  CPX_AT_UPPER <-> kUpper
//   free row (both infinite): loaded as 'L' with rhs = CPX_INFBOUND, basic
// Columns: CPX_AT_LOWER/CPX_BASIC/CPX_AT_UPPER/CPX_FREE_SUPER <->
// kLower/kBasic/kUpper/kZero.  The 'R' direction is verified by a stage-5
// fixture test before any caller relies on it (design note, open question).
enum class LpBasisStatus : uint8_t {
  kLower = 0,
  kBasic,
  kUpper,
  kZero,
  kNonbasic,
};

static_assert(static_cast<int>(LpBasisStatus::kLower) ==
                      static_cast<int>(HighsBasisStatus::kLower) &&
                  static_cast<int>(LpBasisStatus::kBasic) ==
                      static_cast<int>(HighsBasisStatus::kBasic) &&
                  static_cast<int>(LpBasisStatus::kUpper) ==
                      static_cast<int>(HighsBasisStatus::kUpper) &&
                  static_cast<int>(LpBasisStatus::kZero) ==
                      static_cast<int>(HighsBasisStatus::kZero) &&
                  static_cast<int>(LpBasisStatus::kNonbasic) ==
                      static_cast<int>(HighsBasisStatus::kNonbasic),
              "LpBasisStatus must mirror HighsBasisStatus");

// A basis in neutral form, plus an optional backend payload.
//
// The payload exists so that migrating the node LP stays bitwise neutral:
// the fork's HighsBasis carries scattered DSE weights stamped with the HEkk
// matrix generation (lp_data/HStruct.h), and dropping them on a MIP backtrack
// would change the trajectory.  A backend uses the payload only when
// payload_backend names it; any other backend ignores it.
struct LpBasis {
  // The statuses describe a basis at all.
  bool valid = false;
  // Exactly num_row basic variables and consistent statuses, as returned by
  // getBasis().  false = may be incomplete or singular; the backend repairs
  // it (HiGHS: alien basis; CPLEX: CPXcopybase does its own repair).
  bool exact = false;
  std::vector<LpBasisStatus> col_status;
  std::vector<LpBasisStatus> row_status;

  // Backend payload.
  LpBackendKind payload_backend = LpBackendKind::kHighs;
  // Dual edge weights scattered by variable index (size num_col + num_row,
  // only basic positions meaningful) or empty.
  std::vector<double> scattered_dual_edge_weight;
  // Opaque validity stamp for the weights (HiGHS: dse_generation,
  // dse_num_col).  -1 = no stamp.
  int64_t payload_stamp = -1;
  HighsInt payload_stamp_cols = -1;

  void clear();
};

// Sparse vector with a dense value array, the shape of HVector and of
// CPLEX's dense outputs.  index[0..count) lists the nonzeros in the order
// the backend produced them (the HiGHS backend preserves HVector order, so
// downstream aggregation sums in the same order as today).  array has size
// dim and is zero outside the listed positions.
struct LpSparseVector {
  HighsInt dim = 0;
  HighsInt count = 0;
  std::vector<HighsInt> index;
  std::vector<double> array;

  void setup(HighsInt dimension);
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
  // saveIterate()/restoreIterate() keep basis AND factor AND edge weights.
  // Without it the base class emulates them with getBasis()/setBasis().
  kLpCapabilityIterateSnapshot = 1u << 2,
  // dualEdgeWeights() returns weights in basis-position order.
  kLpCapabilityDualEdgeWeights = 1u << 3,
  // LpBasis payload round-trips edge weights through getBasis()/setBasis().
  kLpCapabilityBasisEdgeWeights = 1u << 4,
  // Methods beyond dual simplex (which is core).
  kLpCapabilityPrimalSimplex = 1u << 5,
  kLpCapabilityBarrier = 1u << 6,
  kLpCapabilityCrossover = 1u << 7,
  kLpCapabilityFirstOrder = 1u << 8,
};

// Performance hints on a request.  A hint never changes the result
// contract; a backend that does not know one ignores it.
enum LpHint : uint32_t {
  kLpHintNone = 0,
  // A warm re-solve after bound edits only.  HiGHS backend:
  // Highs::optimizeLpNodeResolve (self-guarding fast lane) when its entry is
  // kOptimizeLp; CPLEX: CPXdualopt without re-checking the problem.
  kLpHintNodeResolve = 1u << 0,
};

// Sticky configuration, applied by configure().  Every field has a "leave
// alone" value, so a backend wrapped around an already-configured solver
// keeps its configuration bit for bit.
struct LpSettings {
  // < 0: leave alone.  HiGHS primal/dual_feasibility_tolerance; CPLEX
  // CPX_PARAM_EPRHS / CPX_PARAM_EPOPT.
  double primal_feasibility_tolerance = -1.0;
  double dual_feasibility_tolerance = -1.0;
  // < 0: leave alone.  HiGHS random_seed; CPLEX CPX_PARAM_RANDOMSEED.
  HighsInt random_seed = -1;
  // HiGHS output_flag; CPLEX CPX_PARAM_SCRIND.
  LpToggle output = LpToggle::kDefault;
  // HiGHS presolve on/off; CPLEX CPX_PARAM_PREIND.
  LpToggle presolve = LpToggle::kDefault;
  // HiGHS solver/simplex_strategy; CPLEX CPX_PARAM_LPMETHOD.
  LpMethod method = LpMethod::kDefault;
  LpThreads threads = LpThreads::kInherit;
  HighsInt num_threads = 0;  // used by LpThreads::kFixed only
};

// One solve.  Every limit is PER SOLVE: the backend converts to whatever its
// clock needs (HiGHS: time_limit = getRunTime() + limit, because its run
// clock accumulates across runs) and restores its configured value after
// the solve.  The defaults impose nothing and leave the configured values in
// force.
struct LpSolveRequest {
  LpStart start = LpStart::kWarm;
  LpMethod method = LpMethod::kDefault;     // overrides LpSettings::method
  LpToggle presolve = LpToggle::kDefault;   // overrides LpSettings::presolve
  LpToggle crossover = LpToggle::kDefault;  // barrier/first-order only

  // Wall seconds for this solve.  kHighsInf = none.
  double time_limit = kHighsInf;
  // Work for this solve, in LP work units (see LpSolverInterface::effort()).
  // kHighsInf = none.
  double work_limit = kHighsInf;
  // Absolute stop on LpSolverInterface::effort() of THIS instance; the
  // tighter of work_limit and work_deadline applies.  Lets a migrated tick
  // clamp keep its cumulative stop value without a subtract/add round trip.
  double work_deadline = kHighsInf;
  // Simplex iterations for this solve.  kHighsIInf = none.
  HighsInt iteration_limit = kHighsIInf;
  // Barrier iterations for this solve.  kHighsIInf = none.
  HighsInt ipm_iteration_limit = kHighsIInf;
  // Objective cutoff in the model's sense: for minimisation, stop with
  // kObjectiveCutoff once the dual bound exceeds it (HiGHS objective_bound;
  // CPLEX CPX_PARAM_OBJULIM).  kHighsInf = none.  Stage 1 refuses a finite
  // cutoff on a maximisation model (no caller needs it).
  double objective_cutoff = kHighsInf;

  // Polled by the backend during the solve; true -> stop with kInterrupted.
  // Not owned.  nullptr = none.
  const std::atomic<bool>* interrupt = nullptr;

  uint32_t hints = kLpHintNone;  // LpHint bits
};

// What a solve produced.  Vectors are not copied here; read them through
// the interface accessors (zero-copy for HiGHS, cached per solve otherwise).
struct LpSolveResult {
  LpStatus status = LpStatus::kNotSolved;
  // HighsStatus of the backend call (HiGHS: the optimizeLp/run return).
  HighsStatus call_status = HighsStatus::kOk;
  // Backend's raw status (HighsModelStatus or CPX_STAT_*), for diagnostics
  // and for the rare caller that must tell merged statuses apart.
  HighsInt native_status = -1;
  double objective = kHighsInf;
  LpSolutionStatus primal_status = LpSolutionStatus::kNone;
  LpSolutionStatus dual_status = LpSolutionStatus::kNone;
  bool basis_valid = false;
  // Unscaled maximum infeasibilities, < 0 if unknown.  HiGHS
  // info.max_primal/dual_infeasibility; CPLEX CPXgetdblquality
  // CPX_MAX_PRIMAL_INFEAS / CPX_MAX_DUAL_INFEAS.
  double max_primal_infeasibility = -1.0;
  double max_dual_infeasibility = -1.0;
  // Iterations of THIS solve, -1 if the method did not run.
  HighsInt simplex_iterations = -1;
  HighsInt ipm_iterations = -1;
  HighsInt crossover_iterations = -1;
  // Work of this solve in LP work units, and wall seconds.
  double work = 0.0;
  double seconds = 0.0;
};

// Mutations made through a raw escape hatch (LpSolverInterface::
// highsOrNull) that the interface did not see.  Bit mask.
enum LpExternalChange : uint32_t {
  kLpExternalChangeNone = 0,
  kLpExternalChangeBounds = 1u << 0,
  kLpExternalChangeCosts = 1u << 1,
  kLpExternalChangeStructure = 1u << 2,  // rows/cols/coefficients/model
  kLpExternalChangeBasis = 1u << 3,      // setBasis / clearSolver
  kLpExternalChangeOptions = 1u << 4,
};

LpStatus lpStatusFromHighs(HighsModelStatus model_status);
const char* lpStatusToString(LpStatus status);
const char* lpBackendName(LpBackendKind kind);
// Accepts "highs" and "cplex"; false (kind untouched) otherwise.
bool lpBackendFromString(const std::string& name, LpBackendKind& kind);

#endif  // LP_IFACE_LP_SOLVER_TYPES_H_
