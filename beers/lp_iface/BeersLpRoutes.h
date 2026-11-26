/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/BeersLpRoutes.h
 * @brief The engine's routes for one LP: which hinted solves the engine
 * answers with which of its states, over the LP's owner (the host).
 *
 * BeersLpRoutes owns Beers LP's two routes of one LP:
 *
 *  - the node route (BeersLpRoute.h): pair-tree and integer-tree node
 *    LPs, their separation re-solves, root re-solves, the complementarity
 *    probe re-solves, heuristic dives, the cold first solve (behind the LP
 *    presolve) and the auxiliary LPs of the primal heuristics;
 *  - the cleanup lane (BeersLpCleanupLane.h): the lambda-cleanup and face
 *    LPs (kLpHintBilevelCleanup, with kLpHintFaceLp for the face LP).
 *
 * It owns the routing, the engine checkpoints and kept starts, the edit
 * log, the unanswered contract (a declined request is returned without an
 * answer, never handed to another solver) and the bookkeeping of the
 * engine's work.  The host owns the LP itself (its model, settings and the
 * basis the engine starts from when it holds no state), the LP presolve
 * service and the clock; the routes read the model through the host's
 * views (no copy per solve).  A request the routes do not take is the
 * host's to solve (BeersLpRoutes::solve returns kNotTaken, the host
 * solves, then calls afterHostSolve).
 *
 * The routes are told of every edit around the host's own edit: before
 * (beforeX: the model still has its old dimensions) and after (afterX: the
 * host applied it).  A host that only learns of an edit once it is applied
 * calls both after it, with the old dimensions passed explicitly, and its
 * setBasis refuses a basis of the old dimensions (what an abandoned
 * engine state hands over at that point).
 *
 * Contract, routes and mechanics: beers/docs/beers_lp.md.  This header
 * names no engine type; the routes are private units.
 */
#ifndef LP_IFACE_BEERS_LP_ROUTES_H_
#define LP_IFACE_BEERS_LP_ROUTES_H_

#include <chrono>
#include <cstdint>
#include <memory>
#include <vector>

#include "beers/lp_iface/LpRouteTally.h"
#include "beers/lp_iface/LpSolverTypes.h"

class BeersLpCleanupLane;
struct BeersLpCleanupStats;
struct BeersLpNodeStats;
namespace beers { namespace lp {
class DualSimplex;
}}

// What the routes read from and write to the LP's owner.  The views are
// valid until the host's next edit.
class BeersLpRouteHost {
 public:
  virtual ~BeersLpRouteHost() = default;
  // ---- The model ----
  virtual LpIndex numCols() const = 0;
  virtual LpIndex numRows() const = 0;
  virtual LpSense objectiveSense() const = 0;
  virtual LpCount numNonzeros() const = 0;
  virtual const double* colCostData() const = 0;
  virtual const double* colLowerData() const = 0;
  virtual const double* colUpperData() const = 0;
  virtual const double* rowLowerData() const = 0;
  virtual const double* rowUpperData() const = 0;
  virtual LpReturn getModel(LpModel& model) const = 0;
  // ---- Settings ----
  virtual LpSolveDefaults solveDefaults() const = 0;
  // The method a request runs (its own, or the one the settings select).
  virtual LpMethod resolvedMethod(LpMethod method) const = 0;
  // The host must solve every request itself (a crossed bound, a callback
  // chain armed): no route takes a request.
  virtual bool nativeSolveRequired() const = 0;
  // The raw status code the host reports for an outcome (LpSolveResult::
  // native_status).
  virtual int nativeStatusCode(LpStatus status) const = 0;
  // The payload kind the host's own bases carry (kNone: none); a basis of
  // that kind handed back with the routes' tags is the routes' own.
  virtual BeersLpSource kind() const = 0;
  // ---- The basis store between engine states ----
  // The basis the engine starts from when it holds no state, and where an
  // engine state it gives up goes (abandon).  setBasis may refuse a basis
  // whose dimensions are not the model's (kError).
  virtual bool basisValid() const = 0;
  virtual LpReturn getBasis(LpBasis& basis) const = 0;
  virtual LpReturn setBasis(const LpBasis& basis) = 0;
  // ---- LP presolve as a service (the cold route) ----
  virtual bool reducesModels() const = 0;
  virtual LpReturn reduceModel(double time_limit, LpReduction& reduction) = 0;
  virtual LpReturn expandReduced(const LpBasis& reduced_basis,
                                 const std::vector<double>& col_value_reduced,
                                 const std::vector<double>& col_dual_reduced,
                                 const std::vector<double>& row_dual_reduced,
                                 LpBasis& basis,
                                 std::vector<double>& col_value) = 0;
  virtual void releaseReduction() = 0;
  // ---- Solver state ----
  // The host's basis and solver state go (a request to start cold).
  virtual void clearSolverState() = 0;
  // ---- Work ----
  // The clock a request's work limit is measured on (the charges of
  // chargeEngine included).
  virtual double effort() const = 0;
  // Book work of the engine (the routes, the cleanup lane, the cold
  // route's reduction) in the units of effort().
  virtual void chargeEngine(double effort) = 0;
};

class BeersLpRoutes {
 public:
  // Both routes start on; the report and cache settings come from the
  // environment (BeersLpAdapterConfig).
  explicit BeersLpRoutes(BeersLpRouteHost& host);
  ~BeersLpRoutes();
  BeersLpRoutes(const BeersLpRoutes&) = delete;
  BeersLpRoutes& operator=(const BeersLpRoutes&) = delete;

  BeersLpRouteHost& host() { return host_; }
  const BeersLpRouteHost& host() const { return host_; }

  // ---- Switches (the LP's class) ----
  // The node route and the cleanup lane switched on or off.
  void enableNodeLp(bool on);
  bool nodeLpEnabled() const;
  void enableCleanup(bool on);
  bool cleanupEnabled() const;
  // The tally class of this LP's auxiliary requests (kLpHintAuxiliary):
  // the heuristic or model-build step that owns the LP (LpRouteClass::kDvs
  // .. kRounding; any other class is ignored).
  void setAuxiliaryClass(LpRouteClass cls);
  LpRouteClass auxiliaryClass() const;
  // Label of the BEERS_LP_NODE_* report lines: the owning MIP's sub-MIP
  // level (0 = main MIP), -1 when not set.
  void setReportLevel(int level);
  int reportLevel() const;
  // Whether a request with these hints is one the routes take when its
  // shape fits.
  bool routesHints(uint32_t hints) const;
  // The copy of this LP (a clone of the host) takes the switches and joins
  // the engine's table slot of this LP.
  void copySwitchesTo(BeersLpRoutes& copy);
  // Whether the copy's basis store should start from this LP's current
  // basis (the routes hold the state the last answer came from).
  bool ownsState() const;

  // ---- Settings and drops ----
  // The host's feasibility tolerances change from old to new (configure):
  // the engine state they make stale is dropped before the next solve,
  // edit, basis change or checkpoint (applyPendingDrop), so the answer of
  // the last solve stays readable.
  void noteTolerances(double primal_old, double primal_new, double dual_old,
                      double dual_new);
  void applyPendingDrop();
  // Every engine state goes (model loads, objective sense and offset,
  // option changes, a cleared solver).
  void dropEngineState();

  // ---- Solves ----
  enum class Outcome { kNotTaken = 0, kAnswered, kDeclined };
  // What solve() leaves for afterHostSolve when it did not take the request.
  struct HostSolve {
    bool clean_unshaped = false;
    LpRouteClass clean_class = LpRouteClass::kCleanup;
    bool aux = false, mip = false, dive = false;
    LpRouteClass route_class = LpRouteClass::kTree;
    bool probe = false;
    std::chrono::steady_clock::time_point whole_start;
  };
  // The request with its effective iteration limit (the request's, else
  // the host's default) and its work stop on the host's clock (kLpInf:
  // none).  kAnswered / kDeclined: `result` is the routes' outcome (a
  // decline is returned unanswered: kUnknown, call status kError).
  // kNotTaken: the host solves the request (as it stands, with the wall
  // the routes spent off its time limit: hostTimeLimit), then calls
  // afterHostSolve.
  Outcome solve(const LpSolveRequest& request, double work_stop,
                LpSolveResult& result, HostSolve& host_solve);
  // The time limit the host solve has left (request.time_limit minus the
  // wall the routes spent since the solve began).
  static double hostTimeLimit(const LpSolveRequest& request,
                              const HostSolve& host_solve);
  void afterHostSolve(const HostSolve& host_solve, const LpSolveResult& result,
                      double seconds);

  // ---- Edits (before / after the host's own edit) ----
  void noteCostEdits(LpIndex num, const LpIndex* cols);
  void noteCostEditRange(LpIndex from, LpIndex to);
  void noteBoundEdits(bool cols, LpIndex num, const LpIndex* set);
  void noteBoundEditRange(bool cols, LpIndex from, LpIndex to);
  // Rows added to an LP of num_row rows (valid: the host accepts them):
  // true when the loaded engine takes them in place (afterRowAdd with
  // ok = the host added them; the rows row-wise, small values dropped as
  // the host drops them).
  bool beforeRowAdd(bool valid, LpIndex num_row, LpIndex num_col);
  void afterRowAdd(bool engine, bool ok, LpIndex num, const double* lower,
                   const double* upper, LpIndex num_nz, const LpIndex* start,
                   const LpIndex* index, const double* value);
  // Rows of an LP of num_row rows deleted (del[i] != 0, num_row entries).
  bool beforeRowDelete(LpIndex num_row, LpIndex num_col,
                       const std::vector<uint8_t>& del);
  void afterRowDelete(bool engine, bool ok);
  // Columns added (valid: the host accepts them): the loaded engine's basis
  // is carried across the edit, the new columns nonbasic at a bound.
  // The before-calls of column and coefficient events take the model's
  // dimensions as of before the edit (num_row rows, num_col columns).
  bool beforeColAdd(bool valid, LpIndex num_row, LpIndex num_col,
                    LpBasis& carried);
  void afterColAdd(bool engine, bool ok, LpBasis& carried, LpIndex num,
                   const double* lower, const double* upper);
  // Columns of an LP of num_col columns deleted (del[j] != 0).
  bool beforeColDelete(LpIndex num_row, const std::vector<uint8_t>& del,
                       LpBasis& carried);
  void afterColDelete(bool engine, bool ok, LpBasis& carried,
                      LpIndex deleted);
  // A coefficient changed (in range: row < num_row, col < num_col).
  bool beforeCoefficient(bool in_range, LpIndex num_row, LpIndex num_col,
                         LpIndex col, LpBasis& carried);
  void afterCoefficient(bool engine, bool ok, LpBasis& carried);

  // ---- Basis ----
  // The routes hold the basis of the current answer (the lane's, or the
  // node route's live state): getBasis returns it.  Otherwise the host's
  // basis store is the basis, with the routes' tag stamped back on it
  // while it is the one they handed over (restampHanded).
  bool holdsBasis() const;
  void getBasis(LpBasis& basis) const;
  // getBasis without remembering the live state as handed out (a read of
  // the basis that is not the caller's: the host's own export)
  void exportBasis(LpBasis& basis) const;
  // The payload kind and tags getBasis stamps on the basis the routes hold
  // (none for the lane's), with the live state remembered as handed out,
  // as getBasis does; false: they hold no basis
  bool heldBasisTag(BeersLpSource& kind, int64_t tags[2]) const;
  void restampHanded(LpBasis& basis) const;
  // A basis set from outside: true when the node route takes it (a held
  // state by tag or statuses, or a pending engine); false: the host
  // installs it (beforeHostSetBasis was called; the engine kept its
  // checkpoint and handed its state over).
  bool setBasis(const LpBasis& basis);
  bool basisValid() const;  // the routes' state, or the host's store
  // The node route holds a live engine state (its statuses are the
  // basis's: colBasisStatus / rowBasisStatus).
  bool hasLive() const;
  // `basis` as the host's store takes it: a kBeersLp payload relabelled
  // with the host's kind, any other as it is.
  const LpBasis& forHost(const LpBasis& basis);
  // The live engine state goes to the host's store (a host solve outside
  // the routes).
  void abandonLive();
  // The live node state is what exportBasis() writes (no current cleanup
  // lane state takes precedence).
  bool liveHoldsBasis() const;
  LpBasisStatus colBasisStatus(LpIndex col) const;  // hasLive() only
  LpBasisStatus rowBasisStatus(LpIndex row) const;
  // Whether colBasisStatus / rowBasisStatus is kBasic (hasLive() only)
  bool colIsBasic(LpIndex col) const;
  bool rowIsBasic(LpIndex row) const;
  // Remembers the tag of a tagged basis the host now holds (the routes
  // gave it to the host's store, or a copy's store took it).
  void rememberHanded(const LpBasis& basis);

  // ---- The answer ----
  // Whether the routes answer the reads of the last solve (the lane's or
  // the node route's answer, a declined request, a cold-route answer
  // without a basis): otherwise the host's own answer is the answer.
  bool answersSolveState() const;
  // The routes' answer is no longer current (the node route's live state
  // after an edit, a basis change or a restored iterate): its solve state
  // reads kWarning.
  bool solveStateStale() const;
  // currentSolveState of that answer (kWarning: the node route's state is
  // no longer its last answer); only when answersSolveState().
  LpReturn currentSolveState(LpSolveResult& state) const;
  // Value validity and the vectors: true when the routes answer them
  // (`valid` / `v` set), false when the host's own ones are the answer.
  bool primalValuesValid(bool& valid) const;
  bool dualValuesValid(bool& valid) const;
  // Which vector: 0 column values, 1 column duals, 2 row values, 3 row
  // duals.
  const std::vector<double>* vector(int which) const;
  // Whether vector(which) has an answer, without exporting it (the engine
  // forms its duals and row values only when they are read).
  bool holdsVector(int which) const;
  // holdsVector of each vector, primalValuesValid, dualValuesValid and
  // solveStateStale in one read (the solver object's bookkeeping after
  // every answer and edit)
  struct AnswerFlags {
    bool holds_vector[4] = {false, false, false, false};
    bool primal_answered = false, primal_valid = false;
    bool dual_answered = false, dual_valid = false;
    bool stale = false;
  };
  void answerFlags(AnswerFlags& flags) const;
  bool objectiveValue(double& value) const;
  // Mutable access (copy before mutate on a shared engine state): nullptr
  // when the host's own vector is the answer.
  std::vector<double>* mutableVector(int which);
  // The engine computes the duals of the live state when they are first
  // read; false when no state is live (the host's own switch then).
  bool deferDualExport();

  // ---- Factor, tableau and rays of the live state ----
  // Each returns false when the routes hold no live state (the host
  // answers from its own state).
  bool getFarkasRay(bool& has_ray, LpSparseVector& multipliers);
  bool hasFactorization(bool& has) const;
  const LpIndex* basicHeader() const;  // nullptr: not the routes'
  bool basisInverseRow(LpIndex position, LpSparseVector& row, LpReturn& status);
  bool basisInverseRowDense(LpIndex position, double* row, LpReturn& status);
  bool tableauRow(LpIndex position, LpSparseVector& row,
                  const LpSparseVector* binv_row, LpReturn& status);
  bool tableauRowDense(LpIndex position, double* row, const double* binv_row,
                       LpReturn& status);
  // The dense column (num_row entries, every one written).
  bool tableauColumnDense(LpIndex col, double* column, LpReturn& status);
  // The dual steepest-edge weights of the live state, by basis position
  // (the order of basicHeader()), in the engine's own scaled units; nullptr
  // while the live state is pending.  false: the routes hold no live state.
  bool dualEdgeWeights(const double*& weights) const;

  // ---- Iterates and starts ----
  // saveIterate: the live state is kept (true), else the host saves its
  // own iterate (false; the saved state is dropped).  restoreIterate: the
  // saved state becomes live (true), else the host restores its own
  // (false; the live state was handed over first).
  bool saveIterate();
  bool restoreIterate();
  // The live state as the checkpoint of the probe's re-solves, when the
  // engine answered the last solve on that route (kOk); kWarning: none.
  LpReturn saveIterateForHints(uint32_t hints);
  bool hintedIterateSaved() const;
  void keepStart(LpStartTag& tag);
  void releaseStart(const LpStartTag& tag);
  void preferStart(const LpStartTag& tag);
  size_t retainedBytes() const;

  // ---- Diagnostics ----
  const BeersLpNodeStats& nodeStats() const;
  // The node route's resident engine, null before its first workspace
  // (tests arm its fault hooks and read its counters).
  beers::lp::DualSimplex* nodeEngine();
  int64_t sharedSnapshots() const;
  const BeersLpCleanupStats& cleanupStats() const;
  // The lane's engine (nullptr before its first solve); counters only.
  const beers::lp::DualSimplex* cleanupEngine() const;
  // Test hook (fault injection): the cold route discards the solves of
  // these stages (bit 1 << LpColdStage) as declines.
  void failColdStagesForTesting(int stages);
  // Test hook: `hook` is called by solve after it has taken its start
  // time, before any route sees the request, so a test can make the
  // routes spend wall time before they leave or answer it (nullptr, the
  // default, calls nothing).
  void beforeRoutesForTesting(void (*hook)());
  // With BEERS_LP_NODE_LP_REPORT set: the lanes' report lines
  // (BEERS_LP_CLEANUP*, BEERS_LP_NODE_*; BeersLpRoutesReport.cpp) to
  // stderr, once; the live workspace's counters join the totals.  The
  // destructor reports for an owner that did not call it.
  void reportRoutes();

 private:
  class BeersLpRoute;
  friend class BeersLpRoute;
  // The payload kind the routes stamp on engine bases (kBeersLp).
  BeersLpSource payloadKind() const { return BeersLpSource::kBeersLp; }
  // Payload kinds whose tags they read as their own: kBeersLp, and the
  // host's kind (the tree stores bases in the host's layout).
  bool ownsPayload(BeersLpSource kind) const;
  // forHost for a basis the engine's state produced (the carried basis of a
  // column or coefficient event, a pending engine's statuses, the cold
  // route's postsolved basis), which the next engine solve installs: an
  // inexact one of the current model's size goes over square and marked
  // exact (the first num_row basic variables in column-then-row order stay
  // basic, the others become kNonbasic, and a basis short of basic
  // variables takes the first nonbasic logicals in row order).
  const LpBasis& engineBasisForHost(const LpBasis& basis);
  LpReturn answerDeclined(LpCount pivots,
                          std::chrono::steady_clock::time_point whole_start,
                          LpSolveResult& result);
  const std::vector<double>& unansweredVector(bool cols) const;
  // The model's dimensions as the route reads them: the host's, or those
  // a before-call names (the model as of before an edit the host already
  // applied).
  LpIndex modelCols() const {
    return before_cols_ >= 0 ? before_cols_ : host_.numCols();
  }
  LpIndex modelRows() const {
    return before_rows_ >= 0 ? before_rows_ : host_.numRows();
  }
  struct BeforeScope {
    BeersLpRoutes& r;
    BeforeScope(BeersLpRoutes& routes, LpIndex num_row, LpIndex num_col)
        : r(routes) {
      r.before_rows_ = num_row;
      r.before_cols_ = num_col;
    }
    ~BeforeScope() { r.before_rows_ = r.before_cols_ = -1; }
  };
  LpIndex before_rows_ = -1, before_cols_ = -1;

  BeersLpRouteHost& host_;
  std::unique_ptr<BeersLpRoute> route_;
  std::unique_ptr<BeersLpCleanupLane> clean_;
  bool reported_ = false;
  void (*test_before_routes_)() = nullptr;
  enum class PendingDrop : uint8_t { kNone, kCleanupLane, kEngines };
  PendingDrop pending_drop_ = PendingDrop::kNone;
  // A declined request is returned unanswered (answerDeclined): status
  // kUnknown, call status kError, no solution.  Until the next solve the
  // results read as invalid, sized to the current model (zero vectors).
  bool unanswered_ = false;
  LpSolveResult unanswered_result_;
  mutable std::vector<double> unanswered_cols_, unanswered_rows_;
  LpRouteStandardBuffer route_standard_;
  LpBasis forward_scratch_;
  LpBasis handed_;
};

#endif  // LP_IFACE_BEERS_LP_ROUTES_H_
