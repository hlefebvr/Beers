// Private to PinlpBackend: the cleanup lane (HBS_PIN_CLEANUP).
// MIT License.
//
// Solves carrying kLpHintBilevelCleanup (the lambda-cleanup auxiliary LP)
// are answered by a resident pinlp instance of the lane's own (a
// DualSimplex loaded lazily from the standard backend's model) when HBS_PIN_NODE_LP and
// HBS_PIN_CLEANUP are on: warm solves apply the column-bound, row-side and
// cost edits since the previous lane solve (PinEdits, costs included) and
// run kAuto (primal phase 2 after cost-only edits, else dual); cold
// requests, the first solve and every solve after a fallback start from a
// basis (slack for kCold, else the native one) with the full bounds and
// costs.  Contract: Optimal (verified), Infeasible only with a Farkas ray
// verified with every bound relaxed by tolP (as on the node lane), Unbounded
// only verified; Unreliable / NotSolved fall back to ONE native solve warm
// from the engine's basis.  No entry perturbation below
// HBS_PIN_CLEANUP_PERTURB_ROWS rows.  The native model is always kept
// current (the fallback), its solution is not.  Work deadlines are honoured
// through a deterministic iteration cap derived from the engine's charged
// work per iteration.
#ifndef LP_IFACE_PIN_CLEANUP_LANE_H_
#define LP_IFACE_PIN_CLEANUP_LANE_H_

#include <cstdint>
#include <memory>
#include <vector>

#include "lp_iface/LpSolverInterface.h"
#include "lp_iface/PinEditLog.h"
#include "lp_iface/pin/DualSimplex.h"


// Counters of the lane (PIN_CLEANUP, PIN_CLEANUP_KERNEL).
struct PinCleanupStats {
  int64_t solves = 0;  // lane-shaped requests
  int64_t warm = 0, cold = 0;
  int64_t answered = 0;                          // returned the engine's result
  int64_t status[pinlp::kPinStatusCount] = {};      // by pinlp::PinStatus
  int64_t unreliable[pinlp::kPinDeclineCount] = {};  // by pinlp::PinDecline
  int64_t fallbacks = 0;  // native solves after Unreliable / NotSolved
  int64_t fallback_status[kLpStatusCount] = {};  // by LpStatus
  int64_t not_shaped = 0;  // hinted requests the lane refused (shape)
  int64_t full_edits = 0;  // warm solves with a full bound/cost diff
  int64_t edits_col = 0, edits_row = 0, edits_cost = 0;
  int64_t iterations = 0, primal_iterations = 0;
  double seconds = 0, fallback_seconds = 0, ticks = 0;
  // Lane cap: solves stopped by the lane's own iteration cap (then
  // re-solved natively) and clamped requests left to the native solver.
  int64_t cap_declines = 0, cap_iterations = 0, clamp_native = 0;
  // Cold solves that start from the slack basis (no native basis to
  // seed them), their iterations and seconds.
  int64_t cold_slack = 0, cold_slack_iterations = 0;
  double cold_slack_seconds = 0;
  // Cold primal starts (request method primal after setBasis), their
  // iterations, and those whose installed vertex was primal infeasible.
  int64_t primal_starts = 0, primal_start_iterations = 0,
          primal_start_infeasible = 0;
  // The lane engines' rdtsc kernel counters (HBS_PIN_TIMERS=1),
  // accumulated over every lane engine of this backend: dual kernels
  // (DualSimplex::Counters::cycles), primal phase 2 (primalCycles) and the
  // out-of-kernel blocks (extraCycles); printed as PIN_CLEANUP_KERNEL.
  double cycles[pinlp::kKernelCycleCount] = {}, primal_cycles[pinlp::kPrimalCycleCount] = {},
         extra_cycles[pinlp::kExtraCycleCount] = {};
  int64_t refactors = 0;
};

class PinCleanupLane {
 public:
  // HBS_PIN_CLEANUP_CAP (x the recent Optimal iterations, 0 = off),
  // HBS_PIN_CLEANUP_CAP_MIN, HBS_PIN_CLEANUP_PERTURB_ROWS.
  struct Config {
    double cap_mult = 3;
    double cap_min = 1000;
    int perturb_rows = 1000;
  };
  // `standard`: the composite's standard backend (model views, basis,
  // fallback).
  explicit PinCleanupLane(LpSolverInterface& standard) : lp_(standard) {}
  PinCleanupLane(const PinCleanupLane&) = delete;
  PinCleanupLane& operator=(const PinCleanupLane&) = delete;
  void configure(const Config& config) { config_ = config; }

  bool enabled() const { return enabled_; }
  void setEnabled(bool on) { enabled_ = on; }
  // The last answer is the lane's (getBasis, values, objective, ray read it).
  bool current() const { return current_; }
  void setCurrent(bool on) { current_ = on; }
  // The next lane solve starts cold (full bounds and costs from a basis).
  void markCold() { need_cold_ = true; }
  const pinlp::DualSimplex* engine() const { return ds_.get(); }
  bool hasState() const { return ds_ && ds_->hasState(); }
  void getBasis(LpBasis& basis) const { ds_->getBasis(basis); }
  bool farkasRay(LpSparseVector& ray) const { return ds_->farkasRay(ray); }
  const LpSolveResult& result() const { return result_; }
  const std::vector<double>& colValues() const { return x_; }
  const PinCleanupStats& stats() const { return stats_; }
  PinCleanupStats& stats() { return stats_; }

  // Model changes: the engine and its edit log go (cost edits do not:
  // they are part of the log).
  void drop();
  void clearEditLog() { dirty_.clear(); }
  // Edits since the last lane solve; kind 0 columns, 1 rows, 2 costs.
  void noteEdits(int kind, LpIndex num, const LpIndex* set);
  void noteEditRange(int kind, LpIndex from, LpIndex to);
  // The request is one the lane takes (method: the request's effective
  // method; backend_ok: no trace, callback chain or crossed bound).
  bool shaped(const LpSolveRequest& request, LpCount iteration_limit,
              LpMethod method, bool backend_ok) const;
  // true: `result` is the engine's answer.  false: solve natively (the
  // native basis is then the engine's, when it has one).  The engine's work
  // is added to `effort` (native synthetic ticks).
  bool solve(const LpSolveRequest& request, double native_work_stop,
             LpCount iteration_limit, LpMethod method, LpSolveResult& result,
             double& effort);
  // PIN_CLEANUP and PIN_CLEANUP_KERNEL report lines.
  void report() const;

 private:
  void accumulateKernel();

  LpSolverInterface& lp_;
  Config config_;
  std::unique_ptr<pinlp::DualSimplex> ds_;
  // The floor for warm lambda-cleanup solves (cold starts and the face LP
  // keep config_.cap_min); see solve.
  double cap_min_warm_ = 5000;
  double it_ewma_ = 0;  // iterations of Optimal lane solves
  bool enabled_ = false, current_ = false, refused_ = false;
  bool need_cold_ = true;
  DirtySet dirty_{3};  // columns, rows, costs
  pinlp::PinEdits edits_;
  std::vector<double> x_;
  LpSolveResult result_;
  WorkMeter work_;
  PinCleanupStats stats_;
};

#endif
