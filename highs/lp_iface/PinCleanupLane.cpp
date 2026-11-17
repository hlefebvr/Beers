// Adapter-private (HighsLpBackend): the cleanup lane (see PinCleanupLane.h).
// MIT License.
#include "lp_iface/PinCleanupLane.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

#include "Highs.h"
#include "lp_iface/HighsLpBackend.h"
#include "lp_iface/LpRouteTally.h"

void PinCleanupLane::accumulateKernel() {
  if (!ds_) return;
  const auto& c = ds_->counters();
  for (int k = 0; k < pinlp::kKernelCycleCount; ++k) stats_.cycles[k] += double(c.cycles[k]);
  for (int k = 0; k < pinlp::kPrimalCycleCount; ++k)
    stats_.primal_cycles[k] += double(c.primalCycles[k]);
  for (int k = 0; k < pinlp::kExtraCycleCount; ++k)
    stats_.extra_cycles[k] += double(c.extraCycles[k]);
  stats_.refactors += c.refactors;
}

void PinCleanupLane::drop() {
  accumulateKernel();
  ds_.reset();
  current_ = false;
  need_cold_ = true;
  refused_ = false;
  work_.seen = 0;
  clearEditLog();
}

void PinCleanupLane::noteEdits(int kind, LpIndex num, const LpIndex* set) {
  if (!enabled_) return;
  current_ = false;
  if (!ds_ || need_cold_ || dirty_.overflow() || !set) return;
  const HighsLp& lp = highs_.getLp();
  const LpIndex n = LpIndex(lp.num_col_), m = LpIndex(lp.num_row_);
  dirty_.note(kind, num, set, kind == 1 ? m : n, size_t(n + m));
}

void PinCleanupLane::noteEditRange(int kind, LpIndex from, LpIndex to) {
  if (!enabled_) return;
  current_ = false;
  if (!ds_ || need_cold_ || dirty_.overflow()) return;
  const HighsLp& lp = highs_.getLp();
  const LpIndex n = LpIndex(lp.num_col_), m = LpIndex(lp.num_row_);
  dirty_.noteRange(kind, from, to, kind == 1 ? m : n, size_t(n + m));
}

bool PinCleanupLane::shaped(const LpSolveRequest& request,
                            LpCount iteration_limit, LpMethod method,
                            bool backend_ok) const {
  if (refused_ || !backend_ok) return false;
  // a primal request is the lane's cold primal start from the basis
  // the caller just set (setBasis marks the lane cold); any other primal
  // request stays native.
  if (method != LpMethod::kDualSimplex &&
      !(method == LpMethod::kPrimalSimplex && ds_ && need_cold_ &&
        request.start != LpStart::kCold && highs_.getBasis().valid))
    return false;
  if (request.presolve == LpToggle::kOn || iteration_limit <= 0 ||
      request.time_limit <= 0)
    return false;
  if (request.interrupt && request.interrupt->load(std::memory_order_relaxed))
    return false;
  const HighsLp& lp = highs_.getLp();
  return lp.num_col_ > 0 && lp.num_row_ > 0 &&
         lp.sense_ == ObjSense::kMinimize &&
         lp.num_col_ + lp.num_row_ < (1 << 30);
}

bool PinCleanupLane::solve(const LpSolveRequest& request,
                           double native_work_stop, LpCount iteration_limit,
                           LpMethod method, LpSolveResult& result,
                           double& effort) {
  const auto start = std::chrono::steady_clock::now();
  const HighsLp& lp = highs_.getLp();
  if (!ds_) {
    std::unique_ptr<pinlp::DualSimplex> ds(new pinlp::DualSimplex);
    const HighsOptions& options = highs_.getOptions();
    ds->tolerances().primal = options.primal_feasibility_tolerance;
    ds->tolerances().dual = options.dual_feasibility_tolerance;
    // The lane keeps the certified infeasibility rule (the node LPs use the
    // native solver's absolute rule, R127): an Infeasible answer here is
    // not a node-LP status but a subtree prune (kInfeasiblePrune, on the
    // feastol-widened rows of the correctness contract), so it must survive
    // the tolP relaxation; and the lane's unproven declines are rare (R127
    // panel: 8 / 19 per 5 enigma-0.9 runs, none elsewhere), so the certified
    // rule costs nothing.
    ds->config().certifiedInfeasible = true;
    // A zero-cost perturbation would act on the unweighted lambdas, i.e.
    // change which point of the optimal face is returned.
    ds->config().entryPerturb = false;
    // Primal tolerance 1e-9: at 1e-7 the engine's optimum leaves basic
    // logicals up to tolP outside their (feastol-widened) rows, and these
    // LPs are badly conditioned (huge row duals), so the objective could
    // fall visibly below the true optimum.  Infeasible claims keep the
    // rounding margin plus the (now 1e-9) relaxation.  DSE weights by the
    // approximate update (no tau FTRAN), which is cheaper per call.
    ds->tolerances().primal =
        std::min(options.primal_feasibility_tolerance, 1e-9);
    ds->config().weightUpdate = 2;
    // Entry perturbation: on warm and cold solves and with free
    // structurals, on cleanup LPs with >= HBS_PIN_CLEANUP_PERTURB_ROWS
    // (default 1000) rows.  The large cleanup LPs (thousands of
    // near-equality rows, mostly zero-cost lambdas) are dual degenerate in
    // nearly every ratio test; unperturbed, the dual path crawls.
    if (lp.num_row_ >= config_.perturb_rows) {
      ds->config().entryPerturb = true;
      ds->config().perturbColdSolves = true;
      ds->config().perturbFreeAbort = 0;
    }
    LpModel model;
    HighsLpBackend::fromHighsLp(lp, model);
    // As the node route's workspace: the engine's infinity is kLpInfiniteBound.
    if (highs_.getOptions().infinite_bound != kLpInfiniteBound ||
        !ds->load(model)) {
      refused_ = true;
      return false;
    }
    ds_ = std::move(ds);
    lpRouteTallyState(LpRouteStateEvent::kWorkspaceLoad);
    work_.seen = 0;
    need_cold_ = true;
    clearEditLog();
  }
  pinlp::DualSimplex& ds = *ds_;
  pinlp::PinRequest req;
  req.cutoff = request.objective_cutoff;
  req.iterationLimit = iteration_limit;
  req.timeLimit = request.time_limit;
  req.interrupt = request.interrupt;
  req.measureDual = !(request.hints & kLpHintNoQualityMeasures);
  req.method = pinlp::PinMethod::kAuto;
  if (native_work_stop < kLpInf) {
    // Clamped requests (root overlay, deterministic workers) stay on
    // the native solver; the lane restarts cold afterwards.  Under a derived
    // iteration cap the engine (charged less native work per iteration)
    // ran out of iterations short of Optimal on most clamped calls.
    ++stats_.clamp_native;
    need_cold_ = true;
    return false;
  }
  // Lane cap: a solve that runs past cap_mult x the iterations of the
  // lane's recent Optimal solves (at least cap_min) is handed to the native
  // solver warm from the engine's basis.  Without it one hard call on a
  // large, dual-degenerate cleanup LP leaves the engine at a far,
  // half-repaired state, the next warm solves inherit it and run to the
  // iteration limit, and run()'s cold retry restarts from the slack basis.
  //
  // A warm lambda-cleanup solve gets the floor cap_min_warm_ (5000)
  // instead of 1000: past 1000 iterations those solves are the node-to-node
  // re-solves of big LPs, which the lane finishes cheaper than the native
  // solver, while a lower cap hands them over and makes the next call
  // restart the lane cold.  Cold starts keep 1000: on the huge LPs the
  // native finish is the better solver after a cold start.  The face LP
  // keeps 1000 (its decline switch counts caps).
  LpCount lane_cap = kLpCountInf;
  const bool cold =
      need_cold_ || request.start == LpStart::kCold || !ds.hasState();
  if (config_.cap_mult > 0) {
    const double floor = !cold && !(request.hints & kLpHintFaceLp)
                             ? std::max(config_.cap_min, cap_min_warm_)
                             : config_.cap_min;
    const double cap = std::max(floor, config_.cap_mult * it_ewma_);
    if (cap < double(req.iterationLimit)) {
      lane_cap = LpCount(std::ceil(cap));
      req.iterationLimit = lane_cap;
    }
  }
  edits_.clear();
  edits_.colLower = lp.col_lower_.data();
  edits_.colUpper = lp.col_upper_.data();
  edits_.rowLower = lp.row_lower_.data();
  edits_.rowUpper = lp.row_upper_.data();
  const int64_t primal0 = ds.counters().primalPhase2Iterations;
  pinlp::PinResult res;
  if (cold) {
    edits_.full = true;
    edits_.colCost = lp.col_cost_.data();
    LpBasis basis;  // invalid: slack basis
    if (request.start != LpStart::kCold && highs_.getBasis().valid)
      HighsLpBackend::fromHighsBasis(highs_.getBasis(), basis);
    const auto slack_start = std::chrono::steady_clock::now();
    // Cold primal start (shaped admitted it): primal phase 2 from the
    // given basis, DSE weights carried from the live state.
    const bool primal_start = method == LpMethod::kPrimalSimplex && basis.valid;
    pinlp::PinRequest creq = req;
    if (primal_start) creq.method = pinlp::PinMethod::kPrimal;
    const int64_t infeas0 = ds.counters().primalColdInfeasible;
    res = ds.solveFromBasis(basis, creq,
                            primal_start ? pinlp::WeightMode::kCarry
                                         : pinlp::WeightMode::kExactIfSmall,
                            &edits_);
    if (primal_start) {
      ++stats_.primal_starts;
      stats_.primal_start_iterations += res.iterations;
      stats_.primal_start_infeasible +=
          ds.counters().primalColdInfeasible - infeas0;
    }
    ++stats_.cold;
    if (!basis.valid) {
      ++stats_.cold_slack;
      stats_.cold_slack_iterations += res.iterations;
      stats_.cold_slack_seconds +=
          std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                        slack_start)
              .count();
    }
  } else {
    if (dirty_.overflow()) {
      edits_.full = true;
      edits_.colCost = lp.col_cost_.data();
      ++stats_.full_edits;
    } else {
      for (LpIndex j : dirty_.list(0))
        edits_.cols.push_back(
            {j, lp.col_lower_[size_t(j)], lp.col_upper_[size_t(j)]});
      for (LpIndex i : dirty_.list(1))
        edits_.rows.push_back(
            {i, lp.row_lower_[size_t(i)], lp.row_upper_[size_t(i)]});
      for (LpIndex j : dirty_.list(2))
        edits_.costs.push_back({j, lp.col_cost_[size_t(j)]});
      stats_.edits_col += LpCount(edits_.cols.size());
      stats_.edits_row += LpCount(edits_.rows.size());
      stats_.edits_cost += LpCount(edits_.costs.size());
    }
    res = ds.solve(edits_, req);
    ++stats_.warm;
  }
  need_cold_ = false;
  clearEditLog();
  // Charge the engine's work to the deterministic effort clock, unscaled:
  // the lane's charge already runs at native's ticks per wall second on
  // the median cleanup tree (kPinTickScale, PinEditLog.h; R125).
  const double ticks = work_.charge(ds.factor().iterationWork());
  effort += ticks;
  stats_.ticks += ticks;
  stats_.iterations += res.iterations;
  stats_.primal_iterations += ds.counters().primalPhase2Iterations - primal0;
  ++stats_.status[int(res.status)];
  stats_.seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();

  result = LpSolveResult();
  result.call_status = LpReturn::kOk;
  result.objective = res.objective;
  result.basis_valid = ds.hasState();
  result.simplex_iterations = res.iterations;
  result.ipm_iterations = 0;
  result.crossover_iterations = 0;
  result.primal_status = LpSolutionStatus::kNone;
  result.dual_status = LpSolutionStatus::kNone;
  result.max_primal_infeasibility = kLpInf;
  result.max_dual_infeasibility = kLpInf;
  bool answered = true;
  switch (res.status) {
    case pinlp::PinStatus::kOptimal: {
      result.status = LpStatus::kOptimal;
      result.native_status = static_cast<int>(HighsModelStatus::kOptimal);
      result.primal_status = LpSolutionStatus::kFeasible;
      result.dual_status = LpSolutionStatus::kFeasible;
      if (!(request.hints & kLpHintNoQualityMeasures))
        ds.infeasibilitiesAfter(res, result.max_primal_infeasibility,
                                result.max_dual_infeasibility);
      break;
    }
    case pinlp::PinStatus::kInfeasible:
      // Only with a verified ray (tolP-relaxed Farkas test): anything else is a
      // decline.
      answered = res.hasRay;
      result.status = LpStatus::kInfeasible;
      result.native_status = static_cast<int>(HighsModelStatus::kInfeasible);
      result.primal_status = LpSolutionStatus::kInfeasible;
      break;
    case pinlp::PinStatus::kUnbounded:
      result.status = LpStatus::kUnbounded;
      result.native_status = static_cast<int>(HighsModelStatus::kUnbounded);
      result.primal_status = LpSolutionStatus::kFeasible;
      result.dual_status = LpSolutionStatus::kInfeasible;
      break;
    case pinlp::PinStatus::kCutoff:
      result.status = LpStatus::kObjectiveCutoff;
      result.native_status =
          static_cast<int>(HighsModelStatus::kObjectiveBound);
      result.dual_status = LpSolutionStatus::kFeasible;
      break;
    case pinlp::PinStatus::kIterationLimit:
      if (lane_cap < kLpCountInf && res.iterations >= lane_cap) {
        // The lane's own cap, not the caller's limit: native finishes.
        ++stats_.cap_declines;
        stats_.cap_iterations += res.iterations;
        answered = false;
        break;
      }
      result.status = LpStatus::kIterationLimit;
      result.native_status =
          static_cast<int>(HighsModelStatus::kIterationLimit);
      break;
    case pinlp::PinStatus::kTimeLimit:
      result.status = LpStatus::kTimeLimit;
      result.native_status = static_cast<int>(HighsModelStatus::kTimeLimit);
      break;
    default:
      answered = false;
      break;
  }
  if (!res.objectiveIsBound && res.status != pinlp::PinStatus::kOptimal &&
      res.status != pinlp::PinStatus::kUnbounded)
    result.objective = -kLpInf;
  if (res.status == pinlp::PinStatus::kOptimal && res.iterations >= 0)
    it_ewma_ = it_ewma_ > 0 ? 0.875 * it_ewma_ + 0.125 * double(res.iterations)
                            : double(res.iterations);
  if (!answered) {
    // One native solve, warm from the engine's basis; the lane restarts
    // from the native basis afterwards (solveNative clears clean state).
    if (res.status != pinlp::PinStatus::kIterationLimit)
      ++stats_.unreliable[int(res.reason)];
    need_cold_ = true;
    if (ds.hasState()) {
      LpBasis basis;
      ds.getBasis(basis);
      HighsBasis hb;
      HighsLpBackend::toHighsBasis(basis, hb);
      highs_.setBasis(hb);
    }
    return false;
  }
  ++stats_.answered;
  if (ds.hasState()) ds.getColValues(x_);
  result_ = result;
  current_ = true;
  return true;
}

void PinCleanupLane::report() const {
  const PinCleanupStats& s = stats_;
  std::fprintf(
      stderr,
      "PIN_CLEANUP solves=%lld warm=%lld cold=%lld answered=%lld "
      "not_shaped=%lld "
      "fallbacks=%lld "
      "status=opt:%lld,cutoff:%lld,infeas:%lld,iterlim:%lld,timelim:%lld,"
      "unreliable:%lld,unbounded:%lld full_edits=%lld "
      "edits=col:%lld,row:%lld,cost:%lld iters=%lld primal_iters=%lld "
      "seconds=%.6f "
      "fallback_seconds=%.6f ticks=%.0f unreliable=",
      (long long)s.solves, (long long)s.warm, (long long)s.cold,
      (long long)s.answered, (long long)s.not_shaped, (long long)s.fallbacks,
      (long long)s.status[1], (long long)s.status[2], (long long)s.status[3],
      (long long)s.status[4], (long long)s.status[5], (long long)s.status[6],
      (long long)s.status[7], (long long)s.full_edits, (long long)s.edits_col,
      (long long)s.edits_row, (long long)s.edits_cost, (long long)s.iterations,
      (long long)s.primal_iterations, s.seconds, s.fallback_seconds, s.ticks);
  for (int i = 1; i < pinlp::kPinDeclineCount; ++i)
    std::fprintf(stderr, "%s%s:%lld", i > 1 ? "," : "",
                 pinlp::pinDeclineName(pinlp::PinDecline(i)),
                 (long long)s.unreliable[i]);
  std::fprintf(stderr, " fallback_status=");
  for (int i = 0; i < kLpStatusCount; ++i)
    std::fprintf(stderr, "%s%lld", i ? "," : "",
                 (long long)s.fallback_status[i]);
  if (s.cap_declines || s.clamp_native)
    std::fprintf(stderr, " lane_cap=declines:%lld,iters:%lld clamp_native=%lld",
                 (long long)s.cap_declines, (long long)s.cap_iterations,
                 (long long)s.clamp_native);
  if (s.cold_slack)
    std::fprintf(
        stderr,
        " cold_slack=%lld cold_slack_iters=%lld cold_slack_seconds=%.6f",
        (long long)s.cold_slack, (long long)s.cold_slack_iterations,
        s.cold_slack_seconds);
  if (s.primal_starts)
    std::fprintf(stderr,
                 " primal_starts=%lld primal_start_iters=%lld "
                 "primal_start_infeasible=%lld",
                 (long long)s.primal_starts,
                 (long long)s.primal_start_iterations,
                 (long long)s.primal_start_infeasible);
  std::fprintf(stderr, "\n");
  {
    // Kernel cycles of the lane engines (zero unless HBS_PIN_TIMERS=1).
    PinCleanupStats k = stats_;
    if (ds_) {
      const auto& c = ds_->counters();
      for (int i = 0; i < pinlp::kKernelCycleCount; ++i) k.cycles[i] += double(c.cycles[i]);
      for (int i = 0; i < pinlp::kPrimalCycleCount; ++i)
        k.primal_cycles[i] += double(c.primalCycles[i]);
      for (int i = 0; i < pinlp::kExtraCycleCount; ++i)
        k.extra_cycles[i] += double(c.extraCycles[i]);
      k.refactors += c.refactors;
    }
    std::fprintf(stderr, "PIN_CLEANUP_KERNEL refactors=%lld gcycles=",
                 (long long)k.refactors);
    for (int i = 0; i < pinlp::kKernelCycleCount; ++i)
      std::fprintf(stderr, "%s%.3f", i ? "," : "", k.cycles[i] / 1e9);
    std::fprintf(stderr, " primal_gcycles=");
    for (int i = 0; i < pinlp::kPrimalCycleCount; ++i)
      std::fprintf(stderr, "%s%.3f", i ? "," : "", k.primal_cycles[i] / 1e9);
    std::fprintf(stderr, " extra_gcycles=");
    for (int i = 0; i < pinlp::kExtraCycleCount; ++i)
      std::fprintf(stderr, "%s%.3f", i ? "," : "", k.extra_cycles[i] / 1e9);
    std::fprintf(stderr, "\n");
  }
}
