// Private to BeersLpRoutes: the cleanup lane (see BeersLpCleanupLane.h).
// MIT License.
#include "beers/lp_iface/BeersLpCleanupLane.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

#include "beers/lp_iface/LpRouteTally.h"

namespace {
// A lane solve counts as long (see solve) from kLongSolveMult x the
// iterations of the lane's recent short Optimal solves on, at least
// kLongSolveMin, and at least kLongSolveMinWarm on a warm lambda-cleanup
// solve.
constexpr double kLongSolveMult = 3;
constexpr double kLongSolveMin = 1000;
constexpr double kLongSolveMinWarm = 5000;
// The lane's entry perturbation applies on cleanup LPs with at least this
// many rows.
constexpr int kLanePerturbRows = 1000;
}  // namespace

void BeersLpCleanupLane::accumulateKernel() {
  if (!ds_) return;
  const auto& c = ds_->counters();
  for (int k = 0; k < beers::lp::kKernelCycleCount; ++k) stats_.cycles[k] += double(c.cycles[k]);
  for (int k = 0; k < beers::lp::kPrimalCycleCount; ++k)
    stats_.primal_cycles[k] += double(c.primalCycles[k]);
  for (int k = 0; k < beers::lp::kExtraCycleCount; ++k)
    stats_.extra_cycles[k] += double(c.extraCycles[k]);
  stats_.refactors += c.refactors;
}

void BeersLpCleanupLane::drop() {
  accumulateKernel();
  ds_.reset();
  current_ = false;
  need_cold_ = true;
  refused_ = false;
  work_.seen = 0;
  clearEditLog();
}

void BeersLpCleanupLane::noteEdits(int kind, LpIndex num, const LpIndex* set) {
  if (!enabled_) return;
  current_ = false;
  if (!ds_ || need_cold_ || dirty_.overflow() || !set) return;
  const LpIndex n = lp_.numCols(), m = lp_.numRows();
  dirty_.note(kind, num, set, kind == 1 ? m : n, size_t(n + m));
}

void BeersLpCleanupLane::noteEditRange(int kind, LpIndex from, LpIndex to) {
  if (!enabled_) return;
  current_ = false;
  if (!ds_ || need_cold_ || dirty_.overflow()) return;
  const LpIndex n = lp_.numCols(), m = lp_.numRows();
  dirty_.noteRange(kind, from, to, kind == 1 ? m : n, size_t(n + m));
}

bool BeersLpCleanupLane::shaped(const LpSolveRequest& request,
                            LpCount iteration_limit, LpMethod method,
                            bool object_ok, LpRouteRefusal& rule) const {
  rule = LpRouteRefusal::kObjectSolve;
  if (refused_ || !object_ok) return false;
  // a primal request is the lane's cold primal start from the basis
  // the caller just set (setBasis marks the lane cold); any other primal
  // request stays native.
  rule = LpRouteRefusal::kMethod;
  if (method != LpMethod::kDualSimplex &&
      !(method == LpMethod::kPrimalSimplex && ds_ && need_cold_ &&
        request.start != LpStart::kCold && lp_.basisValid()))
    return false;
  rule = LpRouteRefusal::kPresolve;
  if (request.presolve == LpToggle::kOn) return false;
  rule = LpRouteRefusal::kIterationLimit;
  if (iteration_limit <= 0) return false;
  rule = LpRouteRefusal::kInterrupt;
  if (request.interrupt && request.interrupt->load(std::memory_order_relaxed))
    return false;
  rule = LpRouteRefusal::kObjectSolve;
  const int64_t num_col = lp_.numCols(), num_row = lp_.numRows();
  return num_col > 0 && num_row > 0 && num_col + num_row < (1 << 30);
}

bool BeersLpCleanupLane::solve(const LpSolveRequest& request,
                           double native_work_stop, LpCount iteration_limit,
                           LpMethod method, LpSolveResult& result,
                           double& effort) {
  const auto start = std::chrono::steady_clock::now();
  const LpIndex num_row = lp_.numRows();
  if (!ds_) {
    std::unique_ptr<beers::lp::DualSimplex> ds(new beers::lp::DualSimplex);
    const LpSolveDefaults options = lp_.solveDefaults();
    if (options.primal_feasibility_tolerance < 0 ||
        options.dual_feasibility_tolerance < 0) {
      refused_ = true;
      return false;
    }
    ds->tolerances().primal = options.primal_feasibility_tolerance;
    ds->tolerances().dual = options.dual_feasibility_tolerance;
    // The lane keeps the certified infeasibility rule (the node LPs use the
    // native solver's absolute rule): an Infeasible answer here is
    // not a node-LP status but a subtree prune (kInfeasiblePrune, on the
    // feastol-widened rows of the correctness contract), so it must survive
    // the tolP relaxation; and the lane's unproven declines are rare
    // (2026-11-15 panel: 8 / 19 per 5 enigma-0.9 runs, none elsewhere), so
    // the certified rule costs nothing.  The rays it refuses are claimed
    // by the recovery chain's tolerance claim only in the re-solve at the
    // standard tolerance (below).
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
    // structurals, on cleanup LPs with >= kLanePerturbRows (1000) rows.
    // The large cleanup LPs (thousands of near-equality rows, mostly
    // zero-cost lambdas) are dual degenerate in nearly every ratio test;
    // unperturbed, the dual path crawls.
    if (num_row >= kLanePerturbRows) {
      ds->config().entryPerturb = true;
      ds->config().perturbColdSolves = true;
      ds->config().perturbFreeAbort = 0;
    }
    // A decline leaves the request unanswered and costs the lane's next
    // cold start: the engine restarts by itself first
    // (DualSimplex::recover).
    ds->config().recoverDeclines = true;
    // No tolerance claim at the lane's own primal tolerance (below the
    // standard one): such an LP is often feasible at the standard
    // tolerance.  The re-solve at the standard tolerance below takes it.
    ds->config().toleranceClaim = false;
    ds->config().seed = uint64_t(uint32_t(options.random_seed));
    // One copy of the standard model per lane engine; solves read the
    // bounds and costs through the views.  The engine's infinity is
    // kLpInfiniteBound, the interface's bound contract.
    LpModel model;
    lp_.getModel(model);
    if (!ds->load(model)) {
      refused_ = true;
      return false;
    }
    ds_ = std::move(ds);
    lpRouteTallyState(LpRouteStateEvent::kWorkspaceLoad);
    work_.seen = 0;
    need_cold_ = true;
    clearEditLog();
  }
  beers::lp::DualSimplex& ds = *ds_;
  const int64_t skip0 = ds.counters().roundingSkipProofs;
  beers::lp::Request req;
  req.cutoff = request.objective_cutoff;
  req.iterationLimit = iteration_limit;
  req.timeLimit = request.time_limit;
  req.interrupt = request.interrupt;
  req.measureDual = !(request.hints & kLpHintNoQualityMeasures);
  req.method = beers::lp::Method::kAuto;
  // A work-limited request (root overlay, the cleanup LPs of a
  // deterministic neighbourhood search): the engine takes what the request
  // may still be charged as a work limit of its own and stops at the first
  // iteration that starts with it spent.  The lane charges the engine's
  // iteration work unscaled, so the limit is in the units of the charge.
  const bool work_limited = native_work_stop < kLpInf;
  const double work_allowed =
      work_limited ? std::max(0.0, native_work_stop - clock_.effort()) : kLpInf;
  if (work_limited) req.workLimit = work_allowed;
  // Weights.  The lane's engine runs the approximate weight update: the
  // cheaper one per iteration, and good over the few hundred pivots of a
  // warm node-to-node re-solve, which starts from weights the previous
  // solve left near the edge norms.  Over a cold start and over a long
  // solve it loses the edge norms and takes a multiple of the exact rule's
  // iterations (a 33000-row cleanup LP from the slack basis: 101777
  // iterations against 33476 with exact weights and 34429 on the standard
  // solver; cold from an optimal basis of the previous node, 11 LPs: 20940
  // against 7764 and 7043).  So
  //  - a cold solve (a start from a basis, whose install seeds exact
  //    weights) runs the exact update from its first iteration;
  //  - a warm solve that turns out long, i.e. reaches kLongSolveMult x the
  //    iterations of the lane's recent short Optimal solves (at least
  //    kLongSolveMin; kLongSolveMinWarm on a warm lambda-cleanup solve:
  //    below that those are the node-to-node re-solves of big LPs), seeds
  //    exact weights there and finishes with the exact update
  // (Request::exactWeightsAfter).  The lane answers every such solve
  // itself, up to the limits its caller set.
  const bool cold =
      need_cold_ || request.start == LpStart::kCold || !ds.hasState();
  const double long_floor = !cold && !(request.hints & kLpHintFaceLp)
                                ? std::max(kLongSolveMin, kLongSolveMinWarm)
                                : kLongSolveMin;
  const LpCount long_at =
      LpCount(std::ceil(std::max(long_floor, kLongSolveMult * it_ewma_)));
  req.exactWeightsAfter = cold ? 0 : long_at;
  const double* col_cost = lp_.colCostData();
  const double* col_lower = lp_.colLowerData();
  const double* col_upper = lp_.colUpperData();
  const double* row_lower = lp_.rowLowerData();
  const double* row_upper = lp_.rowUpperData();
  edits_.clear();
  edits_.colLower = col_lower;
  edits_.colUpper = col_upper;
  edits_.rowLower = row_lower;
  edits_.rowUpper = row_upper;
  const int64_t primal0 = ds.counters().primalPhase2Iterations;
  beers::lp::Result res;
  if (cold) {
    edits_.full = true;
    edits_.colCost = col_cost;
    LpBasis basis;  // invalid: slack basis
    if (request.start != LpStart::kCold && lp_.basisValid())
      lp_.getBasis(basis);
    const auto slack_start = std::chrono::steady_clock::now();
    // Cold primal start (shaped admitted it): primal phase 2 from the
    // given basis, DSE weights carried from the live state; a primal
    // infeasible start vertex takes the dual path (kPrimalIfFeasible), not
    // the engine's primal phase 1.
    const bool primal_start = method == LpMethod::kPrimalSimplex && basis.valid;
    beers::lp::Request creq = req;
    if (primal_start) creq.method = beers::lp::Method::kPrimalIfFeasible;
    const int64_t infeas0 = ds.counters().primalColdInfeasible;
    res = ds.solveFromBasis(basis, creq,
                            primal_start ? beers::lp::WeightMode::kCarry
                                         : beers::lp::WeightMode::kExactIfSmall,
                            &edits_);
    lpRouteTallySmallPivotRestart(res.smallPivotRestart);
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
      edits_.colCost = col_cost;
      ++stats_.full_edits;
    } else {
      for (LpIndex j : dirty_.list(0))
        edits_.cols.push_back({j, col_lower[size_t(j)], col_upper[size_t(j)]});
      for (LpIndex i : dirty_.list(1))
        edits_.rows.push_back({i, row_lower[size_t(i)], row_upper[size_t(i)]});
      for (LpIndex j : dirty_.list(2))
        edits_.costs.push_back({j, col_cost[size_t(j)]});
      stats_.edits_col += LpCount(edits_.cols.size());
      stats_.edits_row += LpCount(edits_.rows.size());
      stats_.edits_cost += LpCount(edits_.costs.size());
    }
    res = ds.solve(edits_, req);
    lpRouteTallySmallPivotRestart(res.smallPivotRestart);
    ++stats_.warm;
  }
  // An infeasibility the lane's primal tolerance (below the standard
  // LP's, see the load above) leaves unproven: the LP is often
  // feasible at the standard tolerance and infeasible only at the lane's
  // (enigma-0.9 under lp-lp: 21 of 21 such declines feasible on the
  // object's own solve, 8 of 8 dumped ones answered Optimal by the engine at
  // the standard tolerance).  Once per solve the engine solves it again
  // at the standard tolerance, from the statuses it reached (a declined
  // solve keeps no valid state: the statuses are installed afresh), with
  // what the request's limits leave; the lane's tolerance is restored
  // after it.
  if (res.status == beers::lp::Status::kUnreliable &&
      res.reason == beers::lp::Decline::kUnprovenInfeasible) {
    const double lane_tolerance = ds.tolerances().primal;
    const double standard_tolerance =
        lp_.solveDefaults().primal_feasibility_tolerance;
    LpBasis reached;
    ds.getBasis(reached);
    reached.valid = reached.col_status.size() == size_t(lp_.numCols()) &&
                    reached.row_status.size() == size_t(lp_.numRows());
    reached.exact = false;
    if (standard_tolerance > lane_tolerance && reached.valid) {
      beers::lp::Request again = req;
      if (again.iterationLimit < kLpCountInf)
        again.iterationLimit =
            std::max<LpCount>(0, again.iterationLimit - res.iterations);
      if (again.timeLimit < kLpInf)
        again.timeLimit = std::max(
            0.0, again.timeLimit - std::chrono::duration<double>(
                                       std::chrono::steady_clock::now() - start)
                                       .count());
      if (work_limited)
        again.workLimit =
            std::max(0.0, work_allowed - std::max(0.0, ds.factor().iterationWork() -
                                                            work_.seen));
      ds.setPrimalTolerance(standard_tolerance);
      // At the standard tolerance the solve may end Infeasible by the
      // tolerance claim of the recovery chain (beers_lp.md, section 4.7):
      // the solver object's own test on the same LP.
      ds.config().toleranceClaim = true;
      const int64_t claims0 = ds.counters().toleranceClaims;
      const LpCount first = res.iterations;
      res = ds.solveFromBasis(reached, again,
                              beers::lp::WeightMode::kExactIfSmall, nullptr);
      lpRouteTallySmallPivotRestart(res.smallPivotRestart);
      ds.config().toleranceClaim = false;
      ds.setPrimalTolerance(lane_tolerance);
      stats_.tolerance_claims += ds.counters().toleranceClaims - claims0;
      res.iterations += first;
      ++stats_.tolerance_retries;
      if (res.status == beers::lp::Status::kOptimal ||
          res.status == beers::lp::Status::kInfeasible)
        ++stats_.tolerance_answered;
    }
  }
  need_cold_ = false;
  clearEditLog();
  // Charge the engine's work to the deterministic effort clock, unscaled:
  // the lane's charge already runs at native's ticks per wall second on
  // the median cleanup tree (kBeersLpTickScale, BeersLpEditLog.h).
  const double ticks = work_.charge(ds.factor().iterationWork());
  effort += ticks;
  stats_.ticks += ticks;
  if (work_limited) {
    ++stats_.work_limited;
    stats_.work_allowed += work_allowed;
    stats_.work_charged += ticks;
    if (work_allowed <= 0) ++stats_.no_work;
  }
  stats_.iterations += res.iterations;
  stats_.primal_iterations += ds.counters().primalPhase2Iterations - primal0;
  // The engine's own iteration cap (not the request's limit) is a decline
  // like a stall: the lane answers only the limits its caller set.
  if (res.status == beers::lp::Status::kIterationLimit && res.internalCap) {
    res.status = beers::lp::Status::kUnreliable;
    res.reason = beers::lp::Decline::kStall;
  }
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
    case beers::lp::Status::kOptimal: {
      result.status = LpStatus::kOptimal;
      result.native_status = lp_.nativeStatusCode(LpStatus::kOptimal);
      result.primal_status = LpSolutionStatus::kFeasible;
      result.dual_status = LpSolutionStatus::kFeasible;
      if (!(request.hints & kLpHintNoQualityMeasures))
        ds.infeasibilitiesAfter(res, result.max_primal_infeasibility,
                                result.max_dual_infeasibility);
      break;
    }
    case beers::lp::Status::kInfeasible:
      // Only with a ray: the certified test at the lane's tolerance or, in
      // the re-solve at the standard tolerance, the recovery chain's
      // tolerance claim (res.proof); anything else is a decline.
      answered = res.hasRay;
      result.status = LpStatus::kInfeasible;
      result.native_status = lp_.nativeStatusCode(LpStatus::kInfeasible);
      result.primal_status = LpSolutionStatus::kInfeasible;
      break;
    case beers::lp::Status::kUnbounded:
      result.status = LpStatus::kUnbounded;
      result.native_status = lp_.nativeStatusCode(LpStatus::kUnbounded);
      result.primal_status = LpSolutionStatus::kFeasible;
      result.dual_status = LpSolutionStatus::kInfeasible;
      break;
    case beers::lp::Status::kCutoff:
      result.status = LpStatus::kObjectiveCutoff;
      result.native_status = lp_.nativeStatusCode(LpStatus::kObjectiveCutoff);
      result.dual_status = LpSolutionStatus::kFeasible;
      break;
    case beers::lp::Status::kIterationLimit:
      if (res.workStop) {
        // The request's work limit ended the solve: the interface's
        // work-limit status, as the solver object reports it.
        ++stats_.work_stops;
        result.status = LpStatus::kWorkLimit;
        result.native_status = lp_.nativeStatusCode(LpStatus::kInterrupted);
        break;
      }
      result.status = LpStatus::kIterationLimit;
      result.native_status = lp_.nativeStatusCode(LpStatus::kIterationLimit);
      break;
    case beers::lp::Status::kTimeLimit:
      result.status = LpStatus::kTimeLimit;
      result.native_status = lp_.nativeStatusCode(LpStatus::kTimeLimit);
      break;
    case beers::lp::Status::kInterrupted:
      result.status = LpStatus::kInterrupted;
      result.native_status = lp_.nativeStatusCode(LpStatus::kInterrupted);
      break;
    default:
      answered = false;
      break;
  }
  // No bound: the trivial one of the model's sense.
  if (!res.objectiveIsBound && res.status != beers::lp::Status::kOptimal &&
      res.status != beers::lp::Status::kUnbounded)
    result.objective = ds.maximize() ? kLpInf : -kLpInf;
  const bool long_solve = res.iterations >= long_at;
  if (long_solve) {
    ++stats_.long_solves;
    stats_.long_iterations += res.iterations;
    if (res.status == beers::lp::Status::kOptimal) ++stats_.long_optimal;
  }
  // The long-solve count follows the short solves only: a long one would
  // move it past the solves it is there for.
  if (res.status == beers::lp::Status::kOptimal && !long_solve)
    it_ewma_ = it_ewma_ > 0 ? 0.875 * it_ewma_ + 0.125 * double(res.iterations)
                            : double(res.iterations);
  if (!answered) {
    // Unanswered (the routes return the request without a solution);
    // the lane restarts cold at its next solve, from the basis it reached
    // when it holds one.
    ++stats_.unreliable[int(res.reason)];
    need_cold_ = true;
    if (ds.hasState()) {
      LpBasis basis;
      ds.getBasis(basis);
      lp_.setBasis(basis);
    }
    return false;
  }
  ++stats_.answered;
  if (res.proof != beers::lp::ProofKind::kNone)
    ++stats_.proofs[int(res.status == beers::lp::Status::kUnbounded)][int(res.proof)];
  stats_.rounding_skip_proofs += ds.counters().roundingSkipProofs - skip0;
  if (ds.hasState()) ds.getColValues(x_);
  result_ = result;
  current_ = true;
  return true;
}

void BeersLpCleanupLane::report() const {
  const BeersLpCleanupStats& s = stats_;
  std::fprintf(
      stderr,
      "BEERS_LP_CLEANUP solves=%lld warm=%lld cold=%lld answered=%lld "
      "not_shaped=%lld "
      "unanswered=%lld "
      "status=opt:%lld,cutoff:%lld,infeas:%lld,iterlim:%lld,timelim:%lld,"
      "unreliable:%lld,unbounded:%lld,interrupted:%lld full_edits=%lld "
      "edits=col:%lld,row:%lld,cost:%lld iters=%lld primal_iters=%lld "
      "seconds=%.6f "
      "ticks=%.0f unreliable=",
      (long long)s.solves, (long long)s.warm, (long long)s.cold,
      (long long)s.answered, (long long)s.not_shaped, (long long)s.unanswered,
      (long long)s.status[1], (long long)s.status[2], (long long)s.status[3],
      (long long)s.status[4], (long long)s.status[5], (long long)s.status[6],
      (long long)s.status[7], (long long)s.status[8], (long long)s.full_edits, (long long)s.edits_col,
      (long long)s.edits_row, (long long)s.edits_cost, (long long)s.iterations,
      (long long)s.primal_iterations, s.seconds, s.ticks);
  for (int i = 1; i < beers::lp::kDeclineCount; ++i)
    std::fprintf(stderr, "%s%s:%lld", i > 1 ? "," : "",
                 beers::lp::declineName(beers::lp::Decline(i)),
                 (long long)s.unreliable[i]);
  if (s.long_solves)
    std::fprintf(stderr, " long=solves:%lld,optimal:%lld,iters:%lld",
                 (long long)s.long_solves, (long long)s.long_optimal,
                 (long long)s.long_iterations);
  if (s.work_limited)
    std::fprintf(stderr,
                 " work_limited=%lld work_stops=%lld no_work=%lld "
                 "work_allowed=%.0f work_charged=%.0f",
                 (long long)s.work_limited, (long long)s.work_stops,
                 (long long)s.no_work, s.work_allowed, s.work_charged);
  if (s.cold_slack)
    std::fprintf(
        stderr,
        " cold_slack=%lld cold_slack_iters=%lld cold_slack_seconds=%.6f",
        (long long)s.cold_slack, (long long)s.cold_slack_iterations,
        s.cold_slack_seconds);
  if (s.tolerance_retries)
    std::fprintf(stderr,
                 " tolerance_retries=%lld tolerance_answered=%lld "
                 "tolerance_claims=%lld",
                 (long long)s.tolerance_retries,
                 (long long)s.tolerance_answered,
                 (long long)s.tolerance_claims);
  for (int u = 0; u < 2; ++u)
    if (s.proofs[u][1] || s.proofs[u][2] || s.proofs[u][3])
      std::fprintf(stderr, " %s=certified:%lld,exact:%lld,tolerance:%lld",
                   u ? "unbounded_proofs" : "infeasible_proofs",
                   (long long)s.proofs[u][1], (long long)s.proofs[u][2],
                   (long long)s.proofs[u][3]);
  if (s.rounding_skip_proofs)
    std::fprintf(stderr, " rounding_skip_proofs=%lld", (long long)s.rounding_skip_proofs);
  if (s.primal_starts)
    std::fprintf(stderr,
                 " primal_starts=%lld primal_start_iters=%lld "
                 "primal_start_infeasible=%lld",
                 (long long)s.primal_starts,
                 (long long)s.primal_start_iterations,
                 (long long)s.primal_start_infeasible);
  std::fprintf(stderr, "\n");
  {
    // Kernel cycles of the lane engines (zero unless BEERS_LP_TIMERS=1).
    BeersLpCleanupStats k = stats_;
    if (ds_) {
      const auto& c = ds_->counters();
      for (int i = 0; i < beers::lp::kKernelCycleCount; ++i) k.cycles[i] += double(c.cycles[i]);
      for (int i = 0; i < beers::lp::kPrimalCycleCount; ++i)
        k.primal_cycles[i] += double(c.primalCycles[i]);
      for (int i = 0; i < beers::lp::kExtraCycleCount; ++i)
        k.extra_cycles[i] += double(c.extraCycles[i]);
      k.refactors += c.refactors;
    }
    std::fprintf(stderr, "BEERS_LP_CLEANUP_KERNEL refactors=%lld gcycles=",
                 (long long)k.refactors);
    for (int i = 0; i < beers::lp::kKernelCycleCount; ++i)
      std::fprintf(stderr, "%s%.3f", i ? "," : "", k.cycles[i] / 1e9);
    std::fprintf(stderr, " primal_gcycles=");
    for (int i = 0; i < beers::lp::kPrimalCycleCount; ++i)
      std::fprintf(stderr, "%s%.3f", i ? "," : "", k.primal_cycles[i] / 1e9);
    std::fprintf(stderr, " extra_gcycles=");
    for (int i = 0; i < beers::lp::kExtraCycleCount; ++i)
      std::fprintf(stderr, "%s%.3f", i ? "," : "", k.extra_cycles[i] / 1e9);
    std::fprintf(stderr, "\n");
  }
}
