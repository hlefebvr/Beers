// Private to BeersLpRoutes: the cleanup lane (bilevel_node_lp_cleanup_lane).
// MIT License.
//
// Solves carrying kLpHintBilevelCleanup (the lambda-cleanup auxiliary LP)
// are answered by a resident Beers LP instance of the lane's own (a
// DualSimplex loaded lazily from the solver object's model) when the
// node-LP engine and its cleanup lane are on: warm solves apply the column-bound, row-side and
// cost edits since the previous lane solve (lp::Edits, costs included) and
// run kAuto (primal phase 2 after cost-only edits, else dual); cold
// requests, the first solve and every solve after a decline start from a
// basis (slack for kCold, else the solver object's: after a decline the
// basis the lane reached) with the full bounds and costs; either objective
// sense.  Contract: Optimal (verified), Infeasible
// only with a Farkas ray verified with every bound relaxed by tolP (as on
// the node lane), Unbounded only verified, Cutoff, the caller's iteration
// and time limits and Interrupted; a solve that would end Unreliable runs
// the engine's recovery chain first (Config::recoverDeclines), and what is
// left, Unreliable / NotSolved and the engine's internal cap, is a decline:
// the routes return the request unanswered (BeersLpRoutes::
// answerDeclined).
// A cold or long solve stays on the lane: cold solves, and warm ones from
// the long-solve count on (see solve), run the engine's exact weights.  No entry perturbation below 1000 rows
// (kLanePerturbRows).  The solver object's model is always kept current
// (the lane loads from it), its solution is not.  A request with a work limit or work
// deadline is answered under an engine work limit of what the request may
// still be charged: a limit that binds ends the solve at the work-limit
// status with a valid basis, and the next lane solve continues warm.
#ifndef LP_IFACE_BEERS_LP_CLEANUP_LANE_H_
#define LP_IFACE_BEERS_LP_CLEANUP_LANE_H_

#include <cstdint>
#include <memory>
#include <vector>

#include "beers/lp_iface/LpRouteTally.h"
#include "beers/lp_iface/BeersLpRoutes.h"
#include "beers/lp_iface/BeersLpEditLog.h"
#include "beers/lp/DualSimplex.h"


// Counters of the lane (BEERS_LP_CLEANUP, BEERS_LP_CLEANUP_KERNEL).
struct BeersLpCleanupStats {
  int64_t solves = 0;  // lane-shaped requests
  int64_t warm = 0, cold = 0;
  int64_t answered = 0;                          // returned the engine's result
  int64_t status[beers::lp::kStatusCount] = {};      // by beers::lp::Status
  int64_t unreliable[beers::lp::kDeclineCount] = {};  // by beers::lp::Decline
  int64_t unanswered = 0;  // declines returned unanswered (Unreliable / NotSolved)
  int64_t not_shaped = 0;  // hinted requests the lane refused (shape)
  int64_t full_edits = 0;  // warm solves with a full bound/cost diff
  int64_t edits_col = 0, edits_row = 0, edits_cost = 0;
  int64_t iterations = 0, primal_iterations = 0;
  double seconds = 0, ticks = 0;
  // Long solves: those that reached the lane's long-solve count (warm
  // ones go on with exact weights from there, cold ones run them from the
  // start), the Optimal ones among them, their iterations.
  int64_t long_solves = 0, long_optimal = 0, long_iterations = 0;
  // Work-limited requests: those the limit ended (work-limit status),
  // those that arrived with nothing left, and the work they were allowed
  // and charged (the allowance of a request is what its limit or deadline
  // left at entry).
  int64_t work_limited = 0, work_stops = 0, no_work = 0;
  double work_allowed = 0, work_charged = 0;
  // Cold solves that start from the slack basis (no native basis to
  // seed them), their iterations and seconds.
  int64_t cold_slack = 0, cold_slack_iterations = 0;
  double cold_slack_seconds = 0;
  // Cold primal starts (request method primal after setBasis), their
  // iterations, and those whose installed vertex was primal infeasible.
  int64_t primal_starts = 0, primal_start_iterations = 0,
          primal_start_infeasible = 0;
  // Unproven infeasibilities solved again at the solver object's primal
  // tolerance, and those that solve ended Optimal or Infeasible.
  int64_t tolerance_retries = 0, tolerance_answered = 0;
  // Infeasible answers by the recovery chain's tolerance claim (in those
  // re-solves only; beers_lp.md, section 4.7).
  int64_t tolerance_claims = 0;
  // Answers with a proof by kind (beers::lp::Result::proof): [0]
  // Infeasible with a ray, [1] Unbounded; indexed by beers::lp::ProofKind.
  int64_t proofs[2][beers::lp::kProofKindCount] = {};
  int64_t rounding_skip_proofs = 0;  // of the tolerance ones: by an ignored entry alone
  // The lane engines' rdtsc kernel counters (BEERS_LP_TIMERS=1),
  // accumulated over every lane engine of this LP: dual kernels
  // (DualSimplex::Counters::cycles), primal phase 2 (primalCycles) and the
  // out-of-kernel blocks (extraCycles); printed as BEERS_LP_CLEANUP_KERNEL.
  double cycles[beers::lp::kKernelCycleCount] = {}, primal_cycles[beers::lp::kPrimalCycleCount] = {},
         extra_cycles[beers::lp::kExtraCycleCount] = {};
  int64_t refactors = 0;
};

class BeersLpCleanupLane {
 public:
  // `standard`: the model, its settings and its basis; `clock`: the
  // effort the lane's work limits are measured against (the routes' host's,
  // which books the lane's charge).
  BeersLpCleanupLane(BeersLpRouteHost& standard, const BeersLpRouteHost& clock)
      : lp_(standard), clock_(clock) {}
  BeersLpCleanupLane(const BeersLpCleanupLane&) = delete;
  BeersLpCleanupLane& operator=(const BeersLpCleanupLane&) = delete;

  bool enabled() const { return enabled_; }
  void setEnabled(bool on) { enabled_ = on; }
  // The last answer is the lane's (getBasis, values, objective, ray read it).
  bool current() const { return current_; }
  void setCurrent(bool on) { current_ = on; }
  // The next lane solve starts cold (full bounds and costs from a basis).
  void markCold() { need_cold_ = true; }
  const beers::lp::DualSimplex* engine() const { return ds_.get(); }
  bool hasState() const { return ds_ && ds_->hasState(); }
  void getBasis(LpBasis& basis) const { ds_->getBasis(basis); }
  bool farkasRay(LpSparseVector& ray) const { return ds_->farkasRay(ray); }
  const LpSolveResult& result() const { return result_; }
  const std::vector<double>& colValues() const { return x_; }
  const BeersLpCleanupStats& stats() const { return stats_; }
  BeersLpCleanupStats& stats() { return stats_; }

  // Model changes: the engine and its edit log go (cost edits do not:
  // they are part of the log).
  void drop();
  void clearEditLog() { dirty_.clear(); }
  // Edits since the last lane solve; kind 0 columns, 1 rows, 2 costs.
  void noteEdits(int kind, LpIndex num, const LpIndex* set);
  void noteEditRange(int kind, LpIndex from, LpIndex to);
  // The request is one the lane takes (method: the request's effective
  // method; object_ok: no trace, callback chain or crossed bound); if
  // not, `rule` is the first rule it fails.
  bool shaped(const LpSolveRequest& request, LpCount iteration_limit,
              LpMethod method, bool object_ok, LpRouteRefusal& rule) const;
  // true: `result` is the engine's answer.  false: solve natively (the
  // native basis is then the engine's, when it has one).  The engine's work
  // is added to `effort` (native synthetic ticks).
  bool solve(const LpSolveRequest& request, double native_work_stop,
             LpCount iteration_limit, LpMethod method, LpSolveResult& result,
             double& effort);
  // BEERS_LP_CLEANUP and BEERS_LP_CLEANUP_KERNEL report lines.
  void report() const;

 private:
  void accumulateKernel();

  BeersLpRouteHost& lp_;
  const BeersLpRouteHost& clock_;
  std::unique_ptr<beers::lp::DualSimplex> ds_;
  double it_ewma_ = 0;  // iterations of the short Optimal lane solves
  bool enabled_ = false, current_ = false, refused_ = false;
  bool need_cold_ = true;
  DirtySet dirty_{3};  // columns, rows, costs
  beers::lp::Edits edits_;
  std::vector<double> x_;
  LpSolveResult result_;
  WorkMeter work_;
  BeersLpCleanupStats stats_;
};

#endif
