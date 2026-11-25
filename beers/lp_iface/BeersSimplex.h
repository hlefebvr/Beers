// The Beers LP engine as the simplex solver of a Highs object
// Available under the MIT License; see LICENSE.
//
// BeersSimplex implements BeersSimplexSolver (highs/lp_data/
// BeersSimplexSolver.h) over the engine (beers/lp): a Highs object whose
// bilevel_simplex_solver is beers-lp builds one (Highs::selectSimplexSolver,
// through the factory LpSolverFactory.cpp registers), and every simplex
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
//  - resolve: the direct path when the object admits it (a lean wrapper
//    that holds every part of the answer back, exported on demand), else
//    the object's skeleton.
//  - basis install and repair (an alien or inexact basis is repaired by
//    the engine's factor), basis solves, rows of B^-1, the basis
//    condition, Farkas and primal rays, the saved iterate, work clocks.
// Unavailable (answered as such, see the doc): ranging, primal phase 1
// duals, dual edge weights, the hot start record, simplex statistics.
#ifndef LP_IFACE_BEERS_SIMPLEX_H_
#define LP_IFACE_BEERS_SIMPLEX_H_

#include <cstdint>
#include <memory>
#include <vector>

#include "beers/lp_iface/BeersLpEditLog.h"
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
  void onChangeCosts(const HighsLp& lp,
                     const HighsIndexCollection& changed) override;
  void onChangeColBounds(const HighsLp& lp, const HighsBasis& basis,
                         const HighsIndexCollection& changed) override;
  void onChangeRowBounds(const HighsLp& lp, const HighsBasis& basis,
                         const HighsIndexCollection& changed) override;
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

  HighsRayRecord& dualRayRecord() override { return dual_ray_; }
  HighsRayRecord& primalRayRecord() override { return primal_ray_; }
  void clearRayRecords() override;

  bool hasIterateToGet() const override;
  void putIterate() override;
  HighsStatus getIterate(HighsLp& lp, HighsBasis& basis) override;
  const double* dualEdgeWeights() const override { return nullptr; }
  const std::vector<double>& primalPhase1Dual() const override {
    return no_phase1_dual_;
  }
  const HotStart& hotStart() const override { return no_hot_start_; }

  HighsStatus ranging(HighsLpSolverObject& solver_object,
                      HighsRanging& ranging) override;

  double cumulativeSyntheticTick() const override { return ticks_; }
  double cumulativeBuildSyntheticTick() const override { return build_ticks_; }
  double cumulativeScanWork() const override { return 0; }
  const HighsSimplexStats& stats() const override { return no_stats_; }
  void reportStats(FILE* file) const override;

  bool retainedDataOk(const HighsLp& lp) const override;
  bool factorRowCompatible(HighsInt num_row) const override;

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
  void noteEdits(int kind, const HighsLp& lp,
                 const HighsIndexCollection& changed);
  void structuralEdit();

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
  HighsSimplexStats no_stats_;
  Counts counts_;
};

// A new BeersSimplex: the factory the object builds its simplex solver
// with under bilevel_simplex_solver = beers-lp (registered with the object
// by LpSolverFactory.cpp, see setBeersSimplexFactory).
BeersSimplexSolver* createBeersSimplex();

#endif  // LP_IFACE_BEERS_SIMPLEX_H_
