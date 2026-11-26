// The Beers LP engine as the simplex solver of a Highs object
// Available under the MIT License; see LICENSE.
//
// BeersSimplex implements BeersSimplexSolver (highs/lp_data/
// BeersSimplexSolver.h) over the engine (beers/lp): a Highs object whose
// bilevel_simplex_solver is beers-lp builds one (Highs::selectSimplexSolver,
// through the factory BeersObjectLp.cpp registers), and every simplex
// solve of the object then goes to the engine. It is the translating
// adapter between the object's types (HighsLp, HighsBasis, HighsSolution,
// HighsInfo, HighsOptions) and the engine's neutral ones; the engine and
// the neutral lp_iface units name none of them.
//
// What it answers (beers/docs/simplex_interface.md, "The engine
// implementation"):
//  - solve(kind) for every kind of the object's skeleton: the incumbent
//    LP (warm from its own state after bound and cost edits, or from the
//    object's basis, or from the slack basis), the presolved LP, the
//    clean-up after postsolve and after an interior point solve (primal
//    phase 2 from a primal feasible start, else the dual path) and the
//    primal settle of presolve's unbounded-or-infeasible verdict (primal
//    phase 1 and 2). A dual path that gives up is tried once more by the
//    primal simplex; what is still not answered comes back unanswered
//    (model status kUnknown), never from another solver.
//  - resolve: a hinted request of an LP object whose class takes it goes
//    to the engine's routes (BeersLpRoutes: the node route with its kept
//    states, start store and edit log, the cleanup lane, the cold route
//    behind the LP presolve), which answer it from their retained states
//    or leave it unanswered; any other request takes the direct path when
//    the object admits it (a lean wrapper that holds every part of the
//    answer back, exported on demand), else the object's skeleton.
//  - basis install and repair (an alien or inexact basis is repaired by
//    the engine's factor), basis solves, rows of B^-1, the basis
//    condition, Farkas and primal rays, the saved iterate, work clocks,
//    ranging of the optimal basis (BeersSimplexServices.cpp).
//  - the statistics record of the last solve (its iterations, factor
//    builds, last fill and basis matrix entries; densities are not
//    measured).
//  - the dual steepest-edge weights of the live factor.
// Unavailable (answered as such, see the doc): primal phase 1 duals, the
// hot start record.
#ifndef LP_IFACE_BEERS_SIMPLEX_H_
#define LP_IFACE_BEERS_SIMPLEX_H_

#include <cstdint>
#include <memory>
#include <vector>

#include "beers/lp_iface/BeersLpEditLog.h"
#include "beers/lp_iface/BeersLpRoutes.h"
#include "beers/lp_iface/LpSolverTypes.h"
#include "lp_data/BeersSimplexSolver.h"
#include "lp_data/HStruct.h"
#include "simplex/SimplexStruct.h"

namespace beers { namespace lp {
class DualSimplex;
struct Checkpoint;
struct Request;
}}

class BeersSimplex : public BeersSimplexSolver {
 public:
  BeersSimplex();
  ~BeersSimplex() override;

  HighsStatus solve(HighsLpSolverObject& solver_object,
                    BeersSimplexSolveKind kind) override;
  bool mayAnswerDirectly() const override { return true; }
  HighsStatus resolve(BeersSimplexResolveState& state,
                      const BeersSimplexRequest& request) override;
  void exportParts(uint8_t parts, HighsSolution& solution,
                   HighsBasis& basis) override;

  void clear() override;
  void invalidate() override;
  void setLpName(const std::string& name) override;
  bool pivotThresholdAfterSolve(double& threshold) const override;

  void onAddCols(const HighsLp& lp, const HighsBasis& basis,
                 const HighsSparseMatrix& new_cols) override;
  void onAddRows(const HighsLp& lp, const HighsBasis& basis,
                 const HighsSparseMatrix& new_rows) override;
  void onDeleteCols(const HighsLp& lp,
                    const HighsIndexCollection& deleted) override;
  void onDeleteRows(const HighsLp& lp,
                    const HighsIndexCollection& deleted) override;
  void onChangeCosts(const HighsLp& lp, const HighsIndexCollection& changed,
                     const HighsInt* order) override;
  void onChangeColBounds(const HighsLp& lp, const HighsBasis& basis,
                         const HighsIndexCollection& changed,
                         const HighsInt* order) override;
  void onChangeRowBounds(const HighsLp& lp, const HighsBasis& basis,
                         const HighsIndexCollection& changed,
                         const HighsInt* order) override;
  void onChangeCoefficient(const HighsLp& lp, HighsInt row, HighsInt col,
                           double value) override;
  void onScaleCol(const HighsLp& lp, HighsInt col,
                  double scale_value) override;
  void onScaleRow(const HighsLp& lp, HighsInt row,
                  double scale_value) override;
  void onNewBasis() override;
  void onLpRewritten() override;

  HighsStatus formBasisAndFactor(HighsLpSolverObject& solver_object,
                                 bool only_from_known_basis) override;
  bool hasInvert() const override;
  const HighsInt* basicIndex() const override;
  bool isNonbasic(HighsInt var) const override;
  void basisSolve(const HighsLp& lp, HVector& vector, bool transpose) override;
  void basisInverseRow(const HighsLp& lp, HighsInt row, double value,
                       HVector& row_ep) override;
  void dualRaySparse(const HighsLp& lp, HVector& row_ep) override;
  double basisCondition(const HighsLp& lp, bool exact,
                        bool report) const override;

  HighsRayRecord& dualRayRecord() override;
  HighsRayRecord& primalRayRecord() override { return primal_ray_; }
  void clearRayRecords() override;

  bool hasIterateToGet() const override;
  void putIterate() override;
  HighsStatus getIterate(HighsLp& lp, HighsBasis& basis) override;
  // The dual steepest-edge weights of the live factor (the routes', else
  // the engine's own), by basis position, in the engine's scaled units
  // (BeersSimplexServices.cpp)
  const double* dualEdgeWeights() const override;
  const std::vector<double>& primalPhase1Dual() const override {
    return no_phase1_dual_;
  }
  const HotStart& hotStart() const override { return no_hot_start_; }

  HighsStatus ranging(HighsLpSolverObject& solver_object,
                      HighsRanging& ranging) override;

  double cumulativeSyntheticTick() const override {
    return ticks_ + route_ticks_;
  }
  double cumulativeBuildSyntheticTick() const override { return build_ticks_; }
  double cumulativeScanWork() const override { return 0; }
  const HighsSimplexStats& stats() const override { return stats_; }
  void reportStats(FILE* file) const override;

  bool retainedDataOk(const HighsLp& lp) const override;
  bool factorRowCompatible(HighsInt num_row) const override;

  void bind(const BeersSimplexObject& object) override;
  void setClass(const BeersSimplexClass& cls) override;
  bool takesHints(uint32_t hints) const override;
  const BeersSimplexAnswerNote& answerNote() const override { return note_; }
  const std::vector<double>* answerVector(int which) const override;
  bool answerObjective(double& value) const override;
  std::vector<double>* mutableAnswerVector(int which) override;
  bool basisTag(BeersSimplexStartTag& tag, bool& held) override;
  void beginBasisOffer(const BeersSimplexStartTag& tag,
                       const HighsBasis& basis) override;
  void endBasisOffer() override;
  // The own basis form is the neutral LpBasis of beers/lp_iface, which
  // the routes keep their states in.
  int ownBasisForm() const override { return kBeersSimplexOwnBasisNeutralLp; }
  bool readOwnBasis(void* basis, bool handed_out) override;
  bool ownBasisStatus(HighsInt var, HighsBasisStatus& status) const override;
  bool ownBasisBasic(HighsInt var, bool& basic) const override;
  bool beginOwnBasisOffer(const void* basis, HighsBasis& converted,
                          bool& consistent) override;
  void keepStart(BeersSimplexStartTag& tag) override;
  void releaseStart(const BeersSimplexStartTag& tag) override;
  void preferStart(const BeersSimplexStartTag& tag) override;
  size_t retainedBytes() const override;
  HighsStatus putRetainedIterate(uint32_t hints) override;
  bool retainedIterateSaved() const override;
  void deferDualExport() override;
  void shareFrom(BeersSimplexSolver& source) override;
  void dropRetainedStates() override;
  bool hasIterateToPut() const override;
  uint8_t partsKeptAcrossEdits() const override { return routes_pending_; }
  bool basisInverseRowDense(const HighsLp& lp, HighsInt row,
                            double* row_vector, HighsStatus& status) override;
  bool reducedRow(const HighsLp& lp, HighsInt row,
                  const double* basis_inverse_row, double* row_vector,
                  HighsInt* num_nz, HighsInt* indices,
                  HighsStatus& status) override;
  bool reducedColumn(const HighsLp& lp, HighsInt col, double* col_vector,
                     HighsInt* num_nz, HighsInt* indices,
                     HighsStatus& status) override;

  // The engine's routes of this LP object (null while its class takes no
  // hinted request); for the adapter's reports, the request dump and
  // tests.
  BeersLpRoutes* routes() { return routes_.get(); }
  const BeersLpRoutes* routes() const { return routes_.get(); }

  // For inspection (tests and the route tally): what this implementation
  // did so far.
  struct Counts {
    int64_t solves = 0;      // solve(kind) calls
    int64_t kinds[5] = {};   // ... by BeersSimplexSolveKind
    int64_t direct = 0;      // resolves answered directly
    int64_t skeleton = 0;    // resolves passed to the object's skeleton
    int64_t unanswered = 0;  // solves and direct answers left unanswered
    int64_t exports = 0;     // exportParts calls
    int64_t loads = 0;       // engine loads of an LP
    int64_t row_appends = 0;  // added rows appended to the loaded LP
    int64_t warm = 0;        // solves from the engine's own state
    int64_t from_basis = 0;  // solves from the object's (or a given) basis
    int64_t from_slack = 0;  // solves from the slack basis
    int64_t primal_retries = 0;  // dual paths retried by the primal simplex
    int64_t repairs = 0;     // bases installed or repaired for the object
    int64_t iterations = 0;
    int64_t routed = 0;      // resolves the routes answered or declined
    int64_t route_passes = 0;  // hinted resolves the routes left to this one
  };
  const Counts& counts() const { return counts_; }

 private:
  // The engine's answer to one solve, in the engine's terms.
  struct Outcome;
  // Context of the per-iteration poll (the object's callback).
  struct PollContext;
  static bool pollCallback(void* data, LpCount iterations);

  // Loads lp into the engine unless it holds it already (same LP object,
  // no structural edit, same sense, offset and tolerances). foreign: lp is
  // not the object's incumbent LP (the presolved LP). false: the engine
  // refused the LP (no state).
  bool prepare(const HighsLp& lp, const HighsOptions& options, bool foreign);
  // One engine solve of the loaded LP from its own state (warm), from
  // start (when valid) or from the slack basis, with the given limits and
  // poll, then once more by the primal simplex when a dual path gave up.
  // direct: a direct answer (Highs::resolve), after which the edit log
  // is complete until the next solve.
  void runEngine(const HighsLp& lp, const HighsBasis* start, bool warm,
                 bool direct, int method, const beers::lp::Request& request,
                 Outcome& outcome);
  // Writes the engine's answer into solution and basis (at lp's
  // dimensions) and the ray records.
  void exportAnswer(const HighsLp& lp, const Outcome& outcome,
                    HighsSolution& solution, HighsBasis& basis);
  // The engine's statuses of the loaded LP as a HighsBasis (the built-in's
  // convention for fixed variables: by the dual's sign).
  void engineBasis(HighsBasis& basis) const;
  // Whether basis has exactly the engine state's statuses.
  bool basisIsEngineState(const HighsBasis& basis) const;
  // The work clock follows the engine's iteration work.
  void chargeWork();
  // The direct path of resolve (a lean wrapper that holds every part of
  // the answer back).
  HighsStatus directResolve(BeersSimplexResolveState& state,
                            const BeersSimplexRequest& request);
  // A basis installed on the engine for the object: an alien or inexact
  // one completed and repaired by the engine's factor (statuses written
  // back), an exact one factored as it is.
  HighsStatus installBasis(const HighsLp& lp, const HighsOptions& options,
                           HighsBasis& basis);
  // The engine's own factor of the object's incumbent LP (not the routes').
  bool ownInvert() const;
  // basisCondition of the routes' live factor: ||B^-1||_1 exactly, from
  // every row of B^-1 (the routes serve rows, not solves with B), times
  // ||B||_1 (BeersSimplexServices.cpp)
  double routesBasisCondition(const HighsLp& lp) const;
  // A basis set from outside offered to the routes (the object installs
  // it when they do not take it).
  bool offerBasisToRoutes(const HighsBasis& basis);
  // The offer itself, of a neutral basis that carries its tag.
  bool offerToRoutes(const LpBasis& offered);
  void noteEdits(int kind, const HighsLp& lp,
                 const HighsIndexCollection& changed);
  void structuralEdit();

  // ---- The routes (BeersLpRoutes) over the object ----
  class Host;
  friend class Host;
  // The routes' tolerance bookkeeping: a change of the object's
  // feasibility tolerances since the last call is a settings change
  // (BeersLpRoutes::noteTolerances), applied before the next routed work.
  void syncTolerances();
  // The object's parts follow the routes' state: the basis the routes
  // hold is pending (the host's store kept apart, store_), the vectors and
  // validity flags they answer are pending; what they let go of is the
  // object's own again (the store written back into the basis).
  void syncObject();
  // The routes answered or declined: the object's model status, info and
  // flags from their result.
  void writeRouteAnswer(BeersLpRoutes::Outcome outcome,
                        const LpSolveResult& result,
                        BeersSimplexResolveState& state);
  // The host's basis store: the object's basis, or store_ while the routes
  // hold the object's basis.
  const HighsBasis& storeBasis() const {
    return routes_hold_basis_ ? store_ : *basis_;
  }
  LpReturn setStoreBasis(const LpBasis& basis);
  // The HiGHS rules an edit applies to a basis, applied to store_ while it
  // is kept apart (the object applies them to its own basis).
  void storeBoundEdit(const HighsIndexCollection& changed, bool cols);
  void heldBoundEdit(const HighsIndexCollection& changed, bool cols);
  // The object's skeleton or direct path for a request the routes did not
  // take (the host's own solve), with its tallies.
  HighsStatus hostSolve(BeersSimplexResolveState& state,
                        const BeersSimplexRequest& request,
                        const BeersLpRoutes::HostSolve& host_solve);
  HighsStatus ownResolve(BeersSimplexResolveState& state,
                         const BeersSimplexRequest& request);
  // The object's members (bind).
  Highs* highs_ = nullptr;
  HighsLp* lp_ = nullptr;
  const HighsOptions* options_ = nullptr;
  HighsModelStatus* model_status_ = nullptr;
  HighsSolution* solution_ = nullptr;
  HighsBasis* basis_ = nullptr;
  uint8_t* pending_ = nullptr;
  double* presolve_work_ = nullptr;
  BeersSimplexClass class_;
  std::unique_ptr<Host> host_;
  std::unique_ptr<BeersLpRoutes> routes_;
  BeersSimplexAnswerNote note_;
  // The completed request of the resolve in progress (its work clock),
  // and whether the last request's caller needs its callback to see every
  // iteration.
  const BeersSimplexRequest* request_ = nullptr;
  bool callback_required_ = false;
  // Export the routes' vectors of the last answer into the object before
  // a drop of their states the object announces.
  void keepRoutedAnswer();
  // A structural edit hook in progress: the dimensions before the edit
  // (-1: none) and a basis the routes handed over meanwhile, which waits
  // for the edit's basis rule (beginEdit / endEdit)
  HighsInt edit_rows_ = -1, edit_cols_ = -1;
  bool handed_in_edit_ = false;
  LpBasis handed_;
  void beginEdit(HighsInt rows, HighsInt cols);
  template <class Rule>
  void endEdit(Rule rule);

 public:
  void onBoundsRepaired(const HighsLp& lp, const HighsBasis& basis,
                        const std::vector<HighsInt>& cols,
                        const std::vector<HighsInt>& rows) override;

 private:
  // The engine's charge for the routes' work (part of the tick clock).
  double route_ticks_ = 0;
  double seen_primal_tolerance_ = -1, seen_dual_tolerance_ = -1;
  // The routes hold the object's basis (it is pending); the host's store
  // is store_ then.
  bool routes_hold_basis_ = false;
  HighsBasis store_;
  // The neutral form of a basis offered to the routes (capacity kept
  // between offers)
  LpBasis offered_;
  // basisInverseRow's row of the live state.
  LpSparseVector inverse_row_scratch_;
  // The routes' basis on its way to the object's (exportParts; capacity
  // kept between exports)
  LpBasis exported_;
  // Parts pending because the routes answer them (the others pending are
  // the direct path's held parts).
  uint8_t routes_pending_ = 0;
  // A setBasis in progress: the tag that came with it, whether the routes
  // were offered the basis already (an alien basis's install), and the
  // store as it was before the object replaced its basis.
  BeersSimplexStartTag offered_tag_;
  bool basis_offered_ = false;
  bool basis_taken_ = false;
  // Basis writes into the host's store are void (they are superseded by
  // the object's own: a basis set from outside, a cleared solver).
  bool store_writes_void_ = false;
  // Retained states are kept through a clear this implementation makes
  // itself (a cold start of the host's own solve).
  bool keep_retained_ = false;
  // The cold route's LP presolve (BeersLpRouteHost::reduceModel).
  struct Reduction;
  std::unique_ptr<Reduction> reduction_;
  // The Farkas multipliers of the routes' answer, read once per ray
  // query (dualRayRecord / dualRaySparse).
  LpSparseVector route_ray_;
  bool route_ray_held_ = false;

  std::unique_ptr<beers::lp::DualSimplex> ds_;
  // The LP the engine holds and what its load depended on.
  const HighsLp* loaded_lp_ = nullptr;
  bool foreign_ = false;   // the loaded LP is not the incumbent
  bool stale_ = true;      // a structural edit since the load
  bool state_ok_ = false;  // the engine's state is its last answer on it
  bool basis_replaced_ = false;  // onNewBasis since that answer
  int loaded_sense_ = 0;
  double loaded_offset_ = 0;
  double loaded_primal_tolerance_ = -1, loaded_dual_tolerance_ = -1;
  HighsInt loaded_seed_ = -1;
  // Bound and cost edits since the last engine solve: columns, rows,
  // costs. Complete (log_complete_) only from a direct answer on: the
  // skeleton's entries may write the LP in place without a hook.
  DirtySet dirty_{3};
  bool log_complete_ = false;
  WorkMeter meter_;
  double ticks_ = 0;
  // Basis installs for the object (formBasisAndFactor), in the units of a
  // factor build: the entries of the basis matrix factored
  double build_ticks_ = 0;
  // Held-back parts of the last direct answer: written here when the
  // answer is complete, exported by exportParts until the next resolve
  // or clear().
  HighsSolution held_solution_;
  HighsBasis held_basis_;
  // The saved iterate (putIterate / getIterate).
  std::unique_ptr<beers::lp::Checkpoint> saved_;
  LpBasis saved_basis_;
  bool has_saved_ = false;
  uint64_t saved_generation_ = 0;
  // Basic variables by position, in the object's index type.
  mutable std::vector<HighsInt> basic_index_;
  HighsRayRecord dual_ray_, primal_ray_;
  std::vector<double> no_phase1_dual_;
  HotStart no_hot_start_;
  // The statistics of the last solve (noteSolveStats): the engine's
  // totals at the last work charge, and at the end of the solve before
  // the current one (its base)
  struct StatsTotals {
    int64_t iterations = 0, builds = 0;
  };
  void noteSolveStats();
  HighsSimplexStats stats_;
  uint64_t stats_engine_ = 0;  // the engine's serial
  int64_t stats_key_ = -1;
  StatsTotals stats_seen_, stats_base_;
  Counts counts_;
};

// A new BeersSimplex: the factory the object builds its simplex solver
// with under bilevel_simplex_solver = beers-lp (registered with the object
// by BeersObjectLp.cpp, see setBeersSimplexFactory).
BeersSimplexSolver* createBeersSimplex();

#endif  // LP_IFACE_BEERS_SIMPLEX_H_
