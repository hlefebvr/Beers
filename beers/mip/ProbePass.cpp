/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// The complementarity probe pass (ProbePass, see ProbePass.h) and its
// constants.
#include "beers/mip/ProbePass.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <memory>
#include <mutex>
#include <vector>

#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/mip/ComplProbeSettings.h"
#include "beers/mip/ProbeSideThread.h"
#include "beers/util/det_effort.hpp"
#include "mip/HighsDomain.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"

namespace beers {
namespace mip {

namespace {
// Backstop on the propagation sweep's eval count.  Not a knob: the work and
// stall budgets always fire first, so this has never bound in practice.
constexpr int kPropsweepEvals = 50000;
// Pre-sniff length: the top (largest-value) pairs evaluated on a copy before
// the main ascending scan.
constexpr size_t kPresniffLen = 4;
// Per-solve iteration cap of the pre-sniff copy (see its use site).
constexpr HighsInt kPresniffIterLimit = 1000;
// Fixed parameters of the probe pass (their measurements are in
// docs/compl_probe.md).  Per-eval propagation is adaptive (warm-up of 50
// evals, kept only if it refuted something) and the decision cascade
// propagates every 8th decision.  Cost perturbation stays ON for probe LPs:
// it is load-bearing for the objective-bound bailout.  The per-side
// explore-then-commit stall is unconditional; the improving-solution bound
// and the dual proofs are always harvested.
constexpr double kProbeFutilitySecs = 30.0;
constexpr int kProbeDecPropBatch = 8;
constexpr double kProbeTailFrac = 1.0;
constexpr double kProbeCapoutSecs = 2.0;
constexpr int kPropsweepStall = 400;
constexpr double kFallbackFrac = 0.02;
constexpr double kFallbackMinSecs = 5.0;
constexpr double kFallbackEffortFrac = 1.0;
constexpr double kFallbackFutileSecs = 2.0;
// Decision-value gate of the engine route's rebase policy (native passes,
// without rebase, are unchanged): the base re-solve that follows a batch of
// decisions tells whether the batch moved the base LP: a re-solve that ends Optimal after <= value_idle_it
// iterations with the checkpoint's objective found the decided sides
// already satisfied by the base optimum.  Such a batch is IDLE only if it
// is also uninformative to the domain: no LP-free (propagation)
// refutation in it and no bound change from its decisions' propagation
// cascade.  The cascade runs every kProbeDecPropBatch decisions, so the
// verdict waits for the group's propagation (its refutations stay
// pending).  An idle refutation does not revive its side's yield stall:
// it counts as a miss, so a side that only refutes idly stops after
// stall_limit evals.  The gate stands down for the rest of a pass once
// one of its verdicts was moving.  The bit set: stall rule 1,
// informative-batch rule 4; see solver_options.md for the measurements
// and the removed modes.
constexpr int kProbeValueGate = 5;
// Abort a pass once the effort since its last decision exceeds
// max(kProbeTailMin, kProbeTailFrac x effort spent up to that decision)
// (effort-secs).
constexpr double kProbeTailMin = 2.0;
// After this many CONSECUTIVE forced solves that hit the per-solve iteration
// cap (and have burnt at least kProbeCapoutSecs effort-secs), PAUSE the LP
// (propagation-only evals) for 8 evals; a retry that caps again doubles the
// pause, a converging retry resets it.  Probe time -39 %, outcomes unchanged.
constexpr int kProbeCapout = 3;
// Work budget of the propagation-only sweep over ALL pairs that runs before
// any LP work (classic probing), in HighsDomain::getPropWork units,
// deterministic (~2-7 s of sweep at the 70-240 M units/s calibrated
// 2026-09-14).  Its per-eval cost is propagation, which the LP-tick effort
// meter does not see: neos-4722843-widden spent 111 s on 50k evals at 2 ms
// each for 162 fixings.  Work units, not wall-clock seconds, keep the
// sweep's decision set independent of the machine load.  The sweep is also
// bounded by kPropsweepEvals (never binds) and the kPropsweepStall yield
// stall.
constexpr double kPropsweepWork = 5e8;
// Cap on harvested dual proofs per pass (memory bound for the bg queue;
// each proof is one FBBT row on the main thread, so the cap is generous).
constexpr size_t kProbeProofCap = 256;
// Consecutive base re-solves that hit rebase_cap after which a pass stops
// re-solving its base (see ProbePass::rebase_capouts).
constexpr int kRebaseCapoutStop = 2;
// Every pass sweeps and runs reduced-cost fixing from the duals of every new
// base optimum (the decided side's own solve), not only the root's; both are
// part of the measured probe configuration.

// The q-quantile of v (sorts v in place); the [probe-hist] trace line.
long long iterQuantile(std::vector<int64_t>& v, double q) {
  if (v.empty()) return 0;
  std::sort(v.begin(), v.end());
  size_t k = std::min(v.size() - 1, (size_t)(q * v.size()));
  return (long long)v[k];
}
}  // namespace

ProbeValueVerdict probeValueVerdict(const ProbeValueVerdictInput& in) {
  ProbeValueVerdict out;
  const double z = in.objective;
  const bool lp_idle =
      in.optimal && in.iterations <= in.idle_iterations &&
      std::fabs(z - in.base_objective) <= 1e-9 * std::max(1.0, std::fabs(z));
  out.idle = lp_idle;
  out.group_lp_idle = in.group_lp_idle;
  if (in.gate & 4) {
    out.group_lp_idle = in.group_lp_idle && lp_idle;
    out.verdict = in.group_closed;
    if (out.verdict) {
      out.cascade_batch = out.group_lp_idle && in.informative;
      out.idle = out.group_lp_idle && !in.informative;
      // Once a batch of this pass has moved the base, the pass's decisions
      // are not worthless as a whole: the gate stands down.
      if (out.idle && in.moved_before) {
        out.idle = false;
        out.disarmed = true;
      }
      out.group_lp_idle = true;
    }
  }
  return out;
}

ProbePass::ProbePass(HighsMipSolverData& mipdata, HighsDomain& dom,
                     HighsLpRelaxation* lp, double cutoff,
                     const std::vector<size_t>& order, size_t stall_limit,
                     std::atomic<bool>& cancel,
                     std::vector<HighsDomainChange>& out,
                     const ProbePassConfig& config,
                     const ProbePassOutputs& outputs)
    : mipdata(mipdata),
      mipsolver(mipdata.mipsolver),
      dom(dom),
      lp(lp),
      cutoff(cutoff),
      order(order),
      stall_limit(stall_limit),
      cancel(cancel),
      out(out),
      config(config),
      outputs(outputs),
      seed_pseudocost(config.seed_pseudocost),
      do_row_pairs(config.do_row_pairs),
      row_order(config.row_order),
      deadline(config.deadline),
      improving_lb(outputs.improving_lb),
      proofs(outputs.proofs),
      pair_minz(outputs.pair_minz),
      share(outputs.share),
      model(mipsolver.model_),
      pairs(model->bilevel_.pairs),
      row_pairs(model->bilevel_.row_pairs),
      num_col(mipsolver.numCol()),
      use_lp(lp != nullptr),
      futility_secs(kProbeFutilitySecs),
      tail_min(kProbeTailMin),
      tail_frac(kProbeTailFrac),
      capout_k(kProbeCapout),
      capout_secs(kProbeCapoutSecs),
      dec_prop(kProbeDecPropBatch),
      fallback_frac(kFallbackFrac),
      fallback_min_secs(kFallbackMinSecs),
      fallback_effort_frac(kFallbackEffortFrac),
      fallback_futile_secs(kFallbackFutileSecs) {}

bool ProbePass::run() {
  traceEntry();
  if ((pairs.empty() && row_pairs.empty()) || cutoff == kHighsInf) return false;
  dom.propagate();
  if (dom.infeasible()) return true;
  mipdata.applyRootRedcostCaps(dom, cutoff);
  if (dom.infeasible()) return true;
  openCensus();
  if (use_lp) warmBaseLp();
  initPassState();
  GatePassScope gate_pass_scope{share, gate_inv};
  // Loop sequencing (docs/compl_probe.md, "Yield curves and scan order"):
  // the propagation-only sweep, the pre-sniff of the top pairs, ascending
  // columns, rows, then -- if the pass decided fewer than fallback_frac of
  // the column pairs it evaluated -- the unscanned column remainder in
  // descending order with fresh stall counters.
  if (!proved) runPropagationSweep();
  if (redcost_on && !proved && use_lp) redcostFixAtPassBase();
  if (use_lp && !proved) runPreSniff();
  scanColumnPairs();
  scanRowPairs();
  if (descendingFallbackDue()) runDescendingFallback();
  traceReport();
  logCensusPass();
  // Signal closure to the peer workers of a parallel pass (their drains and
  // the shared cancel pick it up).
  if (share && proved) share->proved.store(true, std::memory_order_relaxed);
  return proved;
}

void ProbePass::traceEntry() {
  if (probeEnv().trace)
    fprintf(stderr,
            "[probe-enter] %zu of %zu column pairs, %zu of %zu row pairs%s\n",
            order.size(), mipsolver.model_->bilevel_.pairs.size(),
            row_order ? row_order->size()
                      : mipsolver.model_->bilevel_.row_pairs.size(),
            mipsolver.model_->bilevel_.row_pairs.size(),
            share ? " (parallel worker)" : "");
}

void ProbePass::openCensus() {
  census = probeCensusFile();
  static std::atomic<int> census_pass_seq{0};
  census_pass = census ? ++census_pass_seq : 0;
  census_pass_t0 = census ? mipsolver.timer_.read() : 0.0;
  census_pass_e0 = (census && lp) ? lp->effort() : 0.0;
}

void ProbePass::warmBaseLp() {
  lp->setObjectiveLimit(cutoff);
  const int64_t census_it0 = lp->getNumLpIterations();
  const auto census_t0 = std::chrono::steady_clock::now();
  census_e0 = lp->effort();
  HighsLpRelaxation::Status wst =
      lp->resolveLp(&dom);  // warm the LP against the capped base domain
  warm_status = wst;
  if (census)
    logCensusSolve(lp, "warm", wst, lp->getNumLpIterations() - census_it0,
                   std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - census_t0)
                       .count(),
                   lp->unscaledDualFeasible(wst) ? lp->getObjective() : -kHighsInf,
                   false);
  // The probe route: the pass base becomes the engine checkpoint
  // every forced side starts from.
  lp->beersLpProbeResetCheckpoint();
  if (wst == HighsLpRelaxation::Status::kOptimal) lp->beersLpProbeCheckpoint();
  if (probeEnv().trace)
    fprintf(stderr,
            "[probe] warm: rows=%d st=%d dualfeas=%d obj=%.6g cutoff=%.6g\n",
            (int)lp->numRows(), (int)wst,
            (int)lp->unscaledDualFeasible(wst), lp->getObjective(), cutoff);
}

void ProbePass::initPassState() {
  futility_det = ::beers::core::det_effort();
  futility_effort0 =
      !use_lp ? 0.0
      : futility_det ? lp->effort()
                     : mipsolver.timer_.read();
  trace_time = probeEnv().trace;
  dbg_pass_t0 = trace_time ? mipsolver.timer_.read() : 0.0;
  base_lb = (use_lp && lp->unscaledDualFeasible(warm_status))
                ? lp->getObjective()
                : -kHighsInf;
  cur_base_obj = base_lb > -kHighsInf ? base_lb : mipdata.complrootlpobj;
  redcost_on =
      use_lp && (mipsolver.options_mip_->bilevel_reduced_cost_tightening & 1);
  tail_on = tail_min > 0.0 && use_lp && config.effort_gates;
  rebase_mode = use_lp && lp->beersLpProbeEnabled();
  capout_missrun = rebase_mode;
  rebase_cap = probeEnv().rebase_cap;
  value_gate = rebase_mode ? kProbeValueGate : 0;
  value_base_z = base_lb;
  stash_on = redcost_on;
  allow_row_pins_rc =
      do_row_pairs &&
      (mipdata.num_nodes == mipdata.num_nodes_before_run || config.count_only);
  scanned.assign(order.size(), 0);
  epilogue_pos = order.size();
  phase2_pos = order.size();
}

void ProbePass::runPropagationSweep() {
  // Option 2: classic probing -- propagate every side of every pair with
  // no LP at all, harvesting the free refutations and their cascades
  // before any LP work.  Exempt from the stall (no LP misses), the
  // futility gate and the tail; capped at kPropsweepEvals evals.
  scan_phase = 5;
  force_eval_prop = true;
  sweep_evals = dbg_scanned;
  sweep_last_dec_out = out.size();
  sweep_last_dec_eval = dbg_scanned;
  sweep_t0 = mipsolver.timer_.read();
  sweep_work0 = dom.getPropWork();
  const size_t dec0 = out.size();
  scanColumnPairs();
  if (!proved) scanRowPairs();
  force_eval_prop = false;
  sweep_decisions = out.size() - dec0;
  sweep_evals = dbg_scanned - sweep_evals;
  scan_phase = 1;
  abortA_c = abortB_c = false;
  missA_c = missB_c = 0;
  shA_c = shB_c = IdleShadow();
  if (probeEnv().trace)
    fprintf(stderr,
            "[probe-sweep] propagation-only sweep: %zu evals, %zu decisions, "
            "%lld prop-work, %.2fs\n",
            sweep_evals, sweep_decisions,
            (long long)(dom.getPropWork() - sweep_work0),
            mipsolver.timer_.read() - sweep_t0);
}

// Option 1 at the pass base: the warm solve's duals (the root caps used
// the root's; after the sweep the base may already be tighter).
void ProbePass::redcostFixAtPassBase() {
  if (sweep_decisions > 0 || !lp->solveInfoCurrent()) {
    // Re-solve the base so the duals describe the swept domain.
    const int64_t census_it0 = lp->getNumLpIterations();
    const auto census_t0 = std::chrono::steady_clock::now();
    census_e0 = lp->effort();
    HighsLpRelaxation::Status st = lp->resolveLp(&dom);
    if (census)
      logCensusSolve(lp, "base", st, lp->getNumLpIterations() - census_it0,
                     std::chrono::duration<double>(
                         std::chrono::steady_clock::now() - census_t0)
                         .count(),
                     lp->unscaledDualFeasible(st) ? lp->getObjective()
                                                  : -kHighsInf,
                     false);
    if (st == HighsLpRelaxation::Status::kOptimal) {
      lp->beersLpProbeCheckpoint();
      value_base_z = lp->getObjective();
    }
    last_lp_genuine = lpGenuineOptimal(st);
    lp_dirty = false;
  } else {
    last_lp_genuine = lpGenuineOptimal(warm_status);
  }
  redcostFixFromLp();
}

void ProbePass::runPreSniff() {
  // Pre-sniff: the top pairs with propagation forced, solved on a
  // private COPY so the main LP's warm-start state is untouched; the
  // main LP's column bounds are then re-synced from the domain (the
  // copy's flushDomain consumed the change lists, including the sniff's
  // decisions).
  HighsLpRelaxation* main_lp = lp;
  // Declared before sniff_lp so it outlives the copy that uses it.
  std::unique_ptr<HighsProfiling> sniff_prof;
  std::unique_ptr<HighsLpRelaxation> sniff_lp;
  {
    sniff_lp.reset(new HighsLpRelaxation(*lp));
    // A side worker's copy inherits side-thread mode (copy constructor)
    // and gets a private profiler: binding a profiler to a Highs object
    // re-initializes it against that object's timer, so the worker's own
    // one cannot be shared with a copy that dies first, and the MIP's
    // shared one is main-thread state (issue #125).
    if (sniff_lp->sideThreadMode()) {
      sniff_prof.reset(new HighsProfiling());
      sniff_lp->setSingleThreadedProfiling(sniff_prof.get());
    } else {
      probeSideThreadNote("shared profiler (pre-sniff copy)");
      sniff_lp->setProfiling(mipsolver.profiling_);
    }
    // Parallel pass: the copy's incumbent candidates are buffered.
    sniff_lp->setDeferredSharedWrites(outputs.solutions);
    sniff_lp->setNoRecoveryResolve();
    sniff_lp->setObjectiveLimit(cutoff);
    // The sniff exists to measure the top pairs' two-sided value for
    // the leverage promotion, which needs BOTH sides solved to
    // optimality: run it at a 1000-iteration cap rather than the pass's
    // kProbeIterLimit (200).  At 200 mushroom's aggregate pair capped out on the copy, lost its
    // promotion and the tree went 5 -> 1257 nodes (7.2 -> 11.0 s).
    sniff_lp->setIterationLimit(kPresniffIterLimit);
    lp = sniff_lp.get();
    // The probe route on the copy's own engine.  Its first
    // solve (warm, against the pass base) starts the engine from the
    // basis the copy inherited; its optimum becomes the checkpoint
    // every sniff side starts from.  Without that checkpoint (the
    // solve ended at the copy's iteration cap or declined) the sides
    // stay on the engine and chain warm, as the native sides do.
    if (lp->beersLpProbeEnabled()) {
      const int64_t census_it0 = lp->getNumLpIterations();
      const auto census_t0 = std::chrono::steady_clock::now();
      census_e0 = lp->effort();
      lp->setBeersLpProbeContext(true);
      const HighsLpRelaxation::Status st = lp->resolveLp(&dom);
      if (census)
        logCensusSolve(lp, "sniffwarm", st,
                       lp->getNumLpIterations() - census_it0,
                       std::chrono::duration<double>(
                           std::chrono::steady_clock::now() - census_t0)
                           .count(),
                       lp->unscaledDualFeasible(st) ? lp->getObjective()
                                                    : -kHighsInf,
                       false);
      lp->beersLpProbeResetCheckpoint();
      if (st == HighsLpRelaxation::Status::kOptimal)
        lp->beersLpProbeCheckpoint();
    }
  }
  scan_phase = 4;
  force_eval_prop = true;
  in_presniff = true;
  scanColumnPairs();
  in_presniff = false;
  force_eval_prop = false;
  presniff_decisions = out.size();
  {
    lp = main_lp;
    main_lp->absorbDeferredProofs(*sniff_lp);
    if (!proved) {
      const HighsInt ncol = (HighsInt)dom.col_lower_.size();
      lp->changeColBoundsRange(0, ncol - 1, dom.col_lower_.data(),
                                         dom.col_upper_.data());
      dom.clearChangedCols();
    }
  }
  scan_phase = 1;
  abortA_c = abortB_c = false;
  missA_c = missB_c = 0;
  shA_c = shB_c = IdleShadow();
  if (probeEnv().trace)
    fprintf(stderr, "[probe-order] pre-sniff of the top %zu pairs decided %zu\n",
            kPresniffLen, presniff_decisions);
}

// Gated on THIS pass's own yield, not on peer decisions: the fallback
// answers an instance-level scan-order failure (the refuting pairs sit
// at the large end), and every slice of a parallel pass inherits it.
// Gated on peers, the workers of a 4-way air04 pass all skip it and
// lose the 59 of 69 decisions the serial fallback finds.
bool ProbePass::descendingFallbackDue() const {
  return !proved && scan_phase == 1 &&
         seq_ii < order.size() &&
         (double)(out.size() - presniff_decisions) <
             fallback_frac * (double)phase1_pairs;
}

void ProbePass::runDescendingFallback() {
  scan_phase = 2;
  abortA_c = abortB_c = false;
  missA_c = missB_c = 0;
  shA_c = shB_c = IdleShadow();
  fallback_start = futilityElapsed();
  fallback_dec0 = out.size();
  fallback_budget =
      std::max(fallback_min_secs, fallback_effort_frac * fallback_start);
  if (probeEnv().trace)
    fprintf(stderr,
            "[probe-order] ascending columns + rows decided %zu in %zu "
            "column pairs; descending fallback over %zu pairs\n",
            out.size(), phase1_pairs, order.size() - seq_ii);
  scanColumnPairs();
}

void ProbePass::traceReport() {
  if (probeEnv().trace)
    fprintf(stderr,
            "[probe] pass done: scanned=%zu refuted=%zu (prop=%zu lp=%zu) "
            "decided=%zu stall_limit=%zu forced-obj[min=%.6g max=%.6g] "
            "cutoff=%.6g value-gate=%d idle/moving batches=%zu/%zu "
            "gate-aborts=%zu gate-max-run=%zu cascade=%zu "
            "informative-idle=%zu disarmed=%zu capout-pauses=%zu "
            "miss-repauses=%zu\n",
            dbg_scanned, dbg_prop + dbg_lpref, dbg_prop, dbg_lpref, out.size(),
            stall_limit, dbg_minobj, dbg_maxobj, cutoff, value_gate,
            value_idle_batches, value_eff_batches, value_aborts,
            value_max_run, dec_cascade, value_cascade_batches,
            value_disarmed, capout_pauses, capout_miss_repauses);
  if (probeEnv().trace)
    fprintf(stderr, "[probe-opts] sweep-decisions=%zu redcost-fixes=%zu\n",
            sweep_decisions, redcost_fixes);
  if (trace_time) {
    const double pass_dt = mipsolver.timer_.read() - dbg_pass_t0;
    const double rest =
        pass_dt - dbg_t_lp - dbg_t_prop - dbg_t_chg - dbg_t_back - dbg_t_dec;
    fprintf(stderr,
            "[probe-time] pass=%.2fs lp=%.2fs (%.0f%%) prop=%.2fs (%.0f%%) "
            "chg=%.2fs (%.0f%%) back+flush=%.2fs (%.0f%%) dec=%.2fs (%.0f%%) "
            "rest=%.2fs (%.0f%%)\n",
            pass_dt, dbg_t_lp, 100.0 * dbg_t_lp / std::max(1e-9, pass_dt),
            dbg_t_prop, 100.0 * dbg_t_prop / std::max(1e-9, pass_dt),
            dbg_t_chg, 100.0 * dbg_t_chg / std::max(1e-9, pass_dt),
            dbg_t_back, 100.0 * dbg_t_back / std::max(1e-9, pass_dt),
            dbg_t_dec, 100.0 * dbg_t_dec / std::max(1e-9, pass_dt),
            rest, 100.0 * rest / std::max(1e-9, pass_dt));
    fprintf(stderr,
            "[probe-lp] solves=%zu iters=%lld (%.1f/solve) refuted-iters=%lld\n",
            dbg_lp_solves, (long long)dbg_it_total,
            dbg_lp_solves ? (double)dbg_it_total / dbg_lp_solves : 0.0,
            (long long)dbg_it_ref);
    fprintf(stderr,
            "[probe-hist] refuted n=%zu p50=%lld p90=%lld p99=%lld max=%lld | "
            "open n=%zu p50=%lld p90=%lld p99=%lld max=%lld\n",
            dbg_it_refuted.size(), iterQuantile(dbg_it_refuted, 0.5),
            iterQuantile(dbg_it_refuted, 0.9), iterQuantile(dbg_it_refuted, 0.99),
            iterQuantile(dbg_it_refuted, 1.0), dbg_it_open.size(), iterQuantile(dbg_it_open, 0.5),
            iterQuantile(dbg_it_open, 0.9), iterQuantile(dbg_it_open, 0.99), iterQuantile(dbg_it_open, 1.0));
    fprintf(stderr,
            "[probe-iters] after-drain solves=%lld iters=%lld | other solves=%zu "
            "iters=%lld | capped=%lld | lpwall=%.2fs\n",
            (long long)dbg_n_after_drain, (long long)dbg_it_after_drain,
            dbg_it_refuted.size() + dbg_it_open.size() - (size_t)dbg_n_after_drain,
            (long long)dbg_it_other, (long long)dbg_n_capped, dbg_t_lp);
    fprintf(stderr,
            "[probe-tail] last decision at eval %zu/%zu, lp-wall %.2fs/%.2fs "
            "(dead tail %.0f%% of lp wall)\n",
            dbg_last_dec_eval, dbg_scanned, dbg_last_dec_lpwall, dbg_t_lp,
            dbg_t_lp > 0 ? 100.0 * (dbg_t_lp - dbg_last_dec_lpwall) / dbg_t_lp
                         : 0.0);
    // Downsampled to <= 40 points (every k-th decision plus the last), each
    // as decisions@eval/effort-secs/lp-wall-secs; the pass end is appended
    // as a final point with the same fields so the dead tail is visible.
    {
      const size_t n = dbg_yield.size();
      const size_t step = n <= 40 ? 1 : (n + 39) / 40;
      fprintf(stderr, "[probe-yield] decisions=%zu evals=%zu effort=%.2f "
                      "lpwall=%.2f pts(dec@eval/effort/lpwall):",
              n, dbg_scanned, futilityElapsed(), dbg_t_lp);
      for (size_t k = 0; k < n; ++k) {
        if (k % step != 0 && k + 1 != n) continue;
        fprintf(stderr, " %zu@%zu/%.2f/%.2f", k + 1, dbg_yield[k].eval,
                dbg_yield[k].effort, dbg_yield[k].lpwall);
      }
      fprintf(stderr, " end@%zu/%.2f/%.2f\n", dbg_scanned, futilityElapsed(),
              dbg_t_lp);
    }
  }
}

void ProbePass::logCensusPass() {
  if (census)
    std::fprintf(census,
                 "PROBEPASS pass=%d par=%d evals=%zu lp_solves=%zu iters=%lld "
                 "lp_s=%.6f pass_s=%.6f prop_ref=%zu lp_ref=%zu decisions=%zu "
                 "proved=%d cutoff=%.10g idle_batches=%zu moving_batches=%zu "
                 "cascade=%zu capout_pauses=%zu miss_repauses=%zu "
                 "chained=%zu\n",
                 census_pass, share ? 1 : 0, dbg_scanned, census_solves,
                 (long long)census_iters, census_lp_s,
                 mipsolver.timer_.read() - census_pass_t0, dbg_prop, dbg_lpref,
                 out.size(), int(proved), cutoff, value_idle_batches,
                 value_eff_batches, dec_cascade, capout_pauses,
                 capout_miss_repauses, chained_sides);
}

// Wall-clock stop for the pass (see the header comment): checked at the
// same granularity as `cancel`, i.e. between forced-LP evaluations.  In a
// sub-MIP that the asynchronous tree runs inline (a guessed-cutoff call),
// the tree's stop flag ends the pass as well: the pass is where such a
// call spends its root (on mod010 about 1.8 s of a call), and no limit
// check of the sub-MIP runs inside it.  The main MIP has no stop flag.
bool ProbePass::pastDeadline() {
  return (deadline < kHighsInf && mipsolver.timer_.read() >= deadline) ||
         (mipsolver.tree_stop &&
          mipsolver.tree_stop->load(std::memory_order_relaxed));
}

// One PROBELP line: kind, HighsLpRelaxation status, LP status, iterations,
// wall, the bound it gave (z), refuted, dual proof harvested, engine
// outcome (0 native, 1 engine, -1 declined, 2 routed but not shaped).
void ProbePass::logCensusSolve(HighsLpRelaxation* l, const char* kind,
                               HighsLpRelaxation::Status st, int64_t iters,
                               double secs, double z, bool proof) {
  if (!census) return;
  ++census_solves;
  census_iters += iters;
  census_lp_s += secs;
  std::fprintf(census,
               "PROBELP pass=%d par=%d kind=%s st=%d lpst=%d it=%lld "
               "ms=%.3f z=%.10g ref=%d proof=%d eng=%d dfeas=%d tk=%.0f "
               "ev=%zu ph=%d loop=%d side=%c etot=%.0f chain=%d\n",
               census_pass, share ? 1 : 0, kind, int(st),
               int(l->currentLpStatus()), (long long)iters, 1e3 * secs, z,
               int(z >= cutoff), int(proof), l->lastProbeEngineOutcome(),
               int(l->unscaledDualFeasible(st)), l->effort() - census_e0,
               census_ev, census_ph, census_loop, census_side,
               l->effort() - census_pass_e0, int(l->lastProbeChained()));
}

double ProbePass::futilityElapsed() {
  if (!use_lp) return 0.0;
  return futility_det ? (lp->effort() -
                         futility_effort0) /
                            ::beers::core::det_ticks_per_sec()
                      : mipsolver.timer_.read() - futility_effort0;
}

// Clock of the two effort gates (futility, dead tail): the meter above
// minus the re-optimisation that applying PEER decisions forces on this
// worker's LP.  The gates' thresholds were tuned on the serial pass, which
// re-optimises only after its own decisions; a parallel worker also absorbs
// every peer's, so on the raw meter its futile stretches cost several times
// the serial effort and the gates fired mid-slice (xu1000, 4 workers: three
// workers stopped after one decision each).  The first LP solve after a
// drain that applied a peer decision is charged to the drain, not to the
// gates.  A serial pass never drains, so there this is the meter itself.
double ProbePass::gateElapsed() {
  return futilityElapsed() - gate_excluded_effort;
}

bool ProbePass::lpGenuineOptimal(HighsLpRelaxation::Status st) {
  if (st != HighsLpRelaxation::Status::kOptimal) return false;
  LpSolveResult info;
  return lp->currentSolveState(info) &&
         info.max_primal_infeasibility <= mipdata.feastol &&
         info.max_dual_infeasibility <= mipdata.feastol;
}

// Evaluate one forced side on the base domain and return a VALID lower bound
// on the objective over {improving solutions with this side forced}: +inf if
// the side is refuted (propagation-infeasible, LP-infeasible, or a
// dual-feasible LP bound >= cutoff), the LP objective when dual-feasible and
// below the cutoff, or -inf when no valid bound is available (LP not
// dual-feasible / propagation-only mode). Leaves `dom` unchanged -- the force
// is backtracked. A returned bound >= cutoff means the side is refuted.
double ProbePass::evalSide(const HighsDomainChange& force, bool lp_allowed) {
  ++dbg_scanned;
  if (census) {
    census_ev = dbg_scanned;
  }
  resolveBaseIfDue(lp_allowed);
  // Per-eval propagation of the force is adaptive.  Skipping is VALID: the LP solves a weaker
  // relaxation, so z can only be weaker -- fewer decisions at worst, never
  // a wrong one.  Adaptive propagates for a warm-up window and drops it if
  // it refuted nothing. (measurements: docs/compl_probe.md)
  const bool eval_prop =
      force_eval_prop || dbg_scanned <= 50 || dbg_prop > 0;
  const size_t stack0 = dom.getDomainChangeStack().size();
  {
    const double tc0 = trace_time ? mipsolver.timer_.read() : 0.0;
    dom.changeBound(force, HighsDomain::Reason::branching());
    if (trace_time) dbg_t_chg += mipsolver.timer_.read() - tc0;
  }
  if (!dom.infeasible() && eval_prop) {
    const double t0 = trace_time ? mipsolver.timer_.read() : 0.0;
    dom.propagate();
    if (trace_time) dbg_t_prop += mipsolver.timer_.read() - t0;
  }
  double z;
  bool ran_lp = false;
  const bool lp_ok = lp_allowed;
  // The force is one stack entry; anything beyond it is propagation.
  last_eval_extra_changes = dom.getDomainChangeStack().size() > stack0 + 1;
  if (dom.infeasible()) {
    ++dbg_prop;
    z = kHighsInf;
  } else if (use_lp && lp_ok && lp_off && dbg_scanned < capout_resume_at) {
    z = -kHighsInf;  // LP paused after consecutive cap-outs
  } else if (use_lp && lp_ok) {
    ran_lp = true;
    z = solveForcedSide(force);
  } else {
    // LP skipped: aborted direction, or unavailable.  No valid lower bound
    // either way.
    z = -kHighsInf;
  }
  backtrackForce(lp_allowed);
  last_ran_lp = ran_lp;
  if (!ran_lp) last_lp_iters = 0;
  return z;
}

void ProbePass::resolveBaseIfDue(bool lp_allowed) {
  if (rebase_mode && (dec_since_ckpt > 0 || rebase_open) && lp_allowed &&
      rebase_capouts < kRebaseCapoutStop &&
      !in_presniff && !(lp_off && dbg_scanned < capout_resume_at) &&
      !dom.infeasible() && lp->beersLpProbeHasCheckpoint()) {
    dec_since_ckpt = 0;
    const double e0 = futilityElapsed();
    const int64_t rebase_it0 = lp->getNumLpIterations();
    const int64_t census_it0 = rebase_it0;
    const auto census_t0 = std::chrono::steady_clock::now();
    census_e0 = lp->effort();
    lp->beersLpProbeRestore();
    const HighsInt pass_cap = lp->iterationLimit();
    lp->setIterationLimit(std::max<HighsInt>(rebase_cap, pass_cap));
    const HighsLpRelaxation::Status st = lp->resolveLp(&dom);
    lp->setIterationLimit(pass_cap);
    lp_dirty = false;
    if (census)
      logCensusSolve(lp, "rebase", st, lp->getNumLpIterations() - census_it0,
                     std::chrono::duration<double>(
                         std::chrono::steady_clock::now() - census_t0)
                         .count(),
                     lp->unscaledDualFeasible(st) ? lp->getObjective()
                                                  : -kHighsInf,
                     false);
    gate_excluded_effort += futilityElapsed() - e0;
    rebase_open = false;
    if (value_gate) {
      const double z = lp->getObjective();
      ProbeValueVerdictInput in;
      in.gate = value_gate;
      in.optimal = st == HighsLpRelaxation::Status::kOptimal;
      in.iterations = lp->getNumLpIterations() - rebase_it0;
      in.idle_iterations = (int64_t)probeEnv().value_idle_it;
      in.objective = z;
      in.base_objective = value_base_z;
      in.group_lp_idle = group_lp_idle;
      in.group_closed = dec_since_prop == 0;
      in.informative = batch_cascade > 0 || batch_nonlp;
      in.moved_before = value_eff_batches > 0;
      const ProbeValueVerdict v = probeValueVerdict(in);
      if (value_gate & 4) {
        group_lp_idle = v.group_lp_idle;
        if (v.verdict) {
          if (v.cascade_batch) ++value_cascade_batches;
          if (v.disarmed) ++value_disarmed;
          batch_cascade = 0;
          batch_nonlp = false;
        }
      }
      if (st == HighsLpRelaxation::Status::kOptimal) value_base_z = z;
      if (v.verdict) {
        rebase_verdict = std::max(rebase_verdict, v.idle ? 0 : 1);
        ++(v.idle ? value_idle_batches : value_eff_batches);
      }
    }
    if (st == HighsLpRelaxation::Status::kOptimal) {
      rebase_capouts = 0;
      lp->beersLpProbeCheckpoint();
    } else if (lp->currentLpStatus() == LpStatus::kIterationLimit) {
      ++rebase_capouts;
      // Keep the progress: the capped state becomes the checkpoint (any
      // basis is a valid warm start; bounds come from the domain) and
      // the re-solve resumes from it next time.
      rebase_open = lp->beersLpProbeCheckpoint();
    }
  }
}

double ProbePass::solveForcedSide(const HighsDomainChange& force) {
  double z;
  const double lp_t0 = trace_time ? mipsolver.timer_.read() : 0.0;
  const int64_t dbg_it0 = trace_time ? lp->getNumLpIterations() : 0;
  const double capout_e0 = capout_k > 0 ? futilityElapsed() : 0.0;
  const int64_t it_before = lp->getNumLpIterations();
  const double gate_e0 = gate_drain_pending ? futilityElapsed() : 0.0;
  const auto census_t0 = census ? std::chrono::steady_clock::now()
                                : std::chrono::steady_clock::time_point();
  if (census) census_e0 = lp->effort();
  lp->beersLpProbeRestore(&dom);
  if (lp->lastProbeChained()) ++chained_sides;
  HighsLpRelaxation::Status st = lp->resolveLp(&dom);
  lp->beersLpProbeAfterSolve(st);
  const double census_secs =
      census ? std::chrono::duration<double>(
                   std::chrono::steady_clock::now() - census_t0)
                   .count()
             : 0.0;
  const size_t census_proofs0 = proofs ? proofs->size() : 0;
  if (gate_drain_pending) {
    gate_excluded_effort += futilityElapsed() - gate_e0;
    gate_drain_pending = false;
  }
  last_lp_iters = lp->getNumLpIterations() - it_before;
  last_lp_status = st;
  last_lp_genuine = lpGenuineOptimal(st);
  lp_dirty = true;  // the force is in the LP until the next flush
  updateCapoutPause(st, capout_e0);
  if (trace_time) dbg_t_lp += mipsolver.timer_.read() - lp_t0;
  if (trace_time) {
    const int64_t dit = lp->getNumLpIterations() - dbg_it0;
    ++dbg_lp_solves;
    dbg_it_total += dit;
    const double o_now = lp->getObjective();
    const bool refuted_now =
        st == HighsLpRelaxation::Status::kInfeasible ||
        (lp->unscaledDualFeasible(st) && o_now >= cutoff);
    if (refuted_now) dbg_it_ref += dit;
    (refuted_now ? dbg_it_refuted : dbg_it_open).push_back(dit);
    if (dbg_drain_pending) { dbg_it_after_drain += dit; ++dbg_n_after_drain; dbg_drain_pending = false; }
    else dbg_it_other += dit;
    if (st == HighsLpRelaxation::Status::kError &&
        lp->currentLpStatus() == LpStatus::kIterationLimit)
      ++dbg_n_capped;
  }
  const double o = lp->getObjective();
  const bool dfeas = lp->unscaledDualFeasible(st);
  if (dfeas && o < kHighsInf) {
    dbg_minobj = std::min(dbg_minobj, o);
    dbg_maxobj = std::max(dbg_maxobj, o);
  }
  if (st == HighsLpRelaxation::Status::kInfeasible) {
    z = kHighsInf;
    ++dbg_lpref;
    // Harvest the refutation's dual proof (built by run() for the
    // Farkas-infeasible and objective-bound exits): sum vals*x <= rhs,
    // globalized against a pristine baseline domain, valid for every
    // improving solution. computeDualProof already declined (no
    // hasDualProof) whenever globalization failed -- locally pinned
    // rows, unfoldable infinite bounds, local-origin rows.
    if (proofs && proofs->size() < kProbeProofCap && lp->hasDualProof()) {
      const HighsInt* pinds;
      const double* pvals;
      double prhs;
      HighsInt plen;
      lp->getDualProof(pinds, pvals, prhs, plen);
      if (plen > 0)
        proofs->push_back({std::vector<HighsInt>(pinds, pinds + plen),
                           std::vector<double>(pvals, pvals + plen), prhs});
    }
  } else if (dfeas) {
    z = o;
    if (o >= cutoff)
      ++dbg_lpref;
    else if (seed_pseudocost && !force.isRow && force.column >= 0 &&
             force.column < num_col) {
      mipdata.compl_probe_.force0_degradation[force.column] =
          std::max(0.0, o - mipdata.complrootlpobj);
      // record WHERE the force pinned the column (0 for duals and
      // lower-side members; an upper-side member pins UP at its
      // reference bound), so the seeding computes a signed move
      mipdata.compl_probe_.force0_target[force.column] = force.boundval;
    }
  } else {
    z = -kHighsInf;  // no valid bound
  }
  if (census)
    logCensusSolve(lp,
                   in_presniff ? "sniff"
                   : force.isRow
                       ? (force.boundtype == HighsBoundType::kUpper ? "rowU"
                                                                     : "rowL")
                       : (force.boundtype == HighsBoundType::kUpper ? "colU"
                                                                     : "colL"),
                   st, last_lp_iters, census_secs, z,
                   proofs && proofs->size() > census_proofs0);
  return z;
}

void ProbePass::updateCapoutPause(HighsLpRelaxation::Status st,
                                  double capout_e0) {
  if (capout_k > 0) {
    const bool capped =
        st == HighsLpRelaxation::Status::kError &&
        lp->currentLpStatus() == LpStatus::kIterationLimit;
    const bool lp_refuted =
        st == HighsLpRelaxation::Status::kInfeasible ||
        (lp->unscaledDualFeasible(st) && lp->getObjective() >= cutoff);
    if (capped) {
      // A retry that caps again (lp_off still set) doubles the pause.
      const bool retry_failed = lp_off;
      if (capout_run == 0) capout_run_effort0 = capout_e0;
      ++capout_run;
      const double run_effort = futilityElapsed() - capout_run_effort0;
      if (retry_failed ||
          (capout_run >= capout_k && run_effort >= capout_secs)) {
        if (retry_failed) capout_pause = std::min<size_t>(capout_pause * 2, 1u << 16);
        lp_off = true;
        capout_resume_at = dbg_scanned + capout_pause;
        ++capout_pauses;
        if (probeEnv().trace && capout_pauses <= 8)
          fprintf(stderr,
                  "[probe-capout] LP paused for %zu evals after %s "
                  "(%zu evals, %zu decisions)\n",
                  capout_pause, retry_failed ? "a capping retry" : "consecutive cap-outs",
                  dbg_scanned, out.size());
      }
    } else if (!lp_refuted && last_lp_iters <= 1 &&
               lp->lastProbeEngineOutcome() == 1) {
      // An engine side restored from the pass-base checkpoint
      // that needed no pivot (a no-op force) is neither a cap-out nor a
      // converging solve.  Native's warm chain starts such a side from
      // the previous capped state and caps again; counting the no-op as
      // convergence disarms the pause.  One pivot is the same no-op --
      // the forced basic column leaves and the rest of the checkpoint
      // basis stays optimal.  A side the LP refutes is no no-op, however
      // few pivots it took: the refutation is tested first and resets
      // the run and the pause below (issue #170).
    } else if (capout_missrun && capout_run > 0 && !lp_refuted) {
      // The cap-out miss run (capout_missrun): a converged miss keeps
      // the run (and its effort) going; as a retry it pauses again.
      if (lp_off) {
        capout_resume_at = dbg_scanned + capout_pause;
        ++capout_pauses;
        ++capout_miss_repauses;
        if (probeEnv().trace && capout_miss_repauses <= 4)
          fprintf(stderr,
                  "[probe-capout] LP paused again for %zu evals after a "
                  "converged miss (%zu evals, %zu decisions)\n",
                  capout_pause, dbg_scanned, out.size());
      }
    } else {
      capout_run = 0;
      if (lp_off) {
        lp_off = false;  // retry converged: LP back on, pause reset
        capout_pause = 8;
      }
    }
  }
}

void ProbePass::backtrackForce(bool lp_allowed) {
  const double tb0 = trace_time ? mipsolver.timer_.read() : 0.0;
  dom.backtrack();
  // While the LP is paused (cap-out fallback) its next solve is many
  // evals away, so the per-eval changeColsBounds round trip (measured
  // 48 % of a propagation-only pass on co-100) can be skipped -- but ONLY
  // when the LP is clean, i.e. holds exactly the base bounds.  With
  // un-flushed state (the last solved eval's force, a decision, a peer
  // drain) the lists are either flushed now or kept for the next flush,
  // never dropped: dropping them would make a retry solve a wrongly
  // restricted LP, and a stall-aborted side (lp_allowed == false) could
  // drop a decision's bound for good.
  const bool lp_paused = lp_off && dbg_scanned < capout_resume_at;
  if (use_lp && lp_allowed && (!lp_paused || lp_dirty)) {
    lp->flushDomain(dom);
    lp_dirty = false;
  } else if (use_lp && lp_paused && !lp_dirty) {
    dom.clearChangedCols();
    dom.clearChangedRows();
  }
  if (trace_time) dbg_t_back += mipsolver.timer_.read() - tb0;
}

// Apply a decided side globally (record it + cascade its propagation). Sets
// `proved` if the decision makes the domain infeasible (root closure).
// Decision-cascade propagation runs every kProbeDecPropBatch-th decision
// (8).  Skipping is VALID
// (the LP still gets the fixing itself via flushDomain; a weaker domain
// only weakens later z bounds -- fewer decisions at worst, never wrong
// ones), it only risks thinning the cascade.
// (measurements: docs/compl_probe.md)
void ProbePass::applyDecision(const HighsDomainChange& side) {
  const double td0 = trace_time ? mipsolver.timer_.read() : 0.0;
  // Futility-budget calibration datum: where the first fixing lands.
  if (out.empty() && probeEnv().trace)
    fprintf(stderr,
            "[probe] first decision after %zu evals / %.2f effort-secs\n",
            dbg_scanned, futilityElapsed());
  out.push_back(side);
  ++dec_since_ckpt;
  if (trace_time) {
    dbg_last_dec_eval = dbg_scanned;
    dbg_last_dec_lpwall = dbg_t_lp;
    dbg_yield.push_back({dbg_scanned, futilityElapsed(), dbg_t_lp});
  }
  if (tail_on) {
    tail_seen = true;
    tail_last_dec = gateElapsed();
  }
  // Parallel root pass: publish to the cross-worker bus (peers drain at
  // their pair boundaries; our own push comes back and is skipped by the
  // already-tight guard).
  if (share) {
    std::lock_guard<std::mutex> lk(share->m);
    share->decisions.push_back(side);
  }
  const size_t dec_stack0 = dom.getDomainChangeStack().size();
  dom.changeBound(side, HighsDomain::Reason::unspecified());
  lp_dirty = true;
  if (!dom.infeasible() && dec_prop > 0 && ++dec_since_prop >= dec_prop) {
    dec_since_prop = 0;
    dom.propagate();
  }
  if (dom.infeasible()) proved = true;
  // Bound changes the decisions' cascades added beyond the
  // decisions themselves.
  {
    const size_t grown = dom.getDomainChangeStack().size() - dec_stack0;
    const size_t extra = grown > 0 ? grown - 1 : 0;
    dec_cascade += extra;
    batch_cascade += extra;
  }
  if (trace_time) dbg_t_dec += mipsolver.timer_.read() - td0;
}

// Cross-worker bus drain (parallel root pass): apply the decisions other
// workers found since the last drain to this worker's private domain --
// the cascade coupling across slices. Skips bounds already at least as
// tight (own pushes come back through the bus). An infeasibility here is
// a genuine closure proof: the domain holds only cutoff-valid decisions.
void ProbePass::drainPeerDecisions() {
  if (!share || dom.infeasible()) return;
  share_fresh.clear();
  {
    std::lock_guard<std::mutex> lk(share->m);
    for (size_t k = share_cursor; k < share->decisions.size(); ++k)
      share_fresh.push_back(share->decisions[k]);
    share_cursor = share->decisions.size();
  }
  for (const HighsDomainChange& d : share_fresh) {
    // Any fresh bus item is proof the probe is productive SOMEWHERE, even
    // when this worker's domain already implies it (the tightness filters
    // below skip it) -- the futility gate must see that.
    seen_peer_decision = true;
    if (tail_on) {
      tail_seen = true;
      tail_last_dec = gateElapsed();
    }
    if (dom.infeasible()) break;
    if (!d.isRow) {
      if (d.column < 0 || d.column >= num_col) continue;
      if (d.boundtype == HighsBoundType::kUpper &&
          dom.col_upper_[d.column] <= d.boundval + mipdata.feastol)
        continue;
      if (d.boundtype == HighsBoundType::kLower &&
          dom.col_lower_[d.column] >= d.boundval - mipdata.feastol)
        continue;
    } else {
      if (d.column < 0 || d.column >= (HighsInt)dom.row_upper_.size())
        continue;
      if (d.boundtype == HighsBoundType::kUpper &&
          dom.row_upper_[d.column] <= d.boundval + mipdata.feastol)
        continue;
      if (d.boundtype == HighsBoundType::kLower &&
          dom.row_lower_[d.column] >= d.boundval - mipdata.feastol)
        continue;
    }
    dom.changeBound(d, HighsDomain::Reason::unspecified());
    lp_dirty = true;
    ++dec_since_ckpt;
    dbg_drain_pending = true;
    gate_drain_pending = true;
    if (!dom.infeasible() && dec_prop > 0 && ++dec_since_prop >= dec_prop) {
      dec_since_prop = 0;
      dom.propagate();
    }
  }
  if (dom.infeasible()) {
    proved = true;
    share->proved.store(true, std::memory_order_relaxed);
  }
}

void ProbePass::updateSideStall(bool refuted, bool did_lp, size_t& miss,
                                bool& aborted, IdleShadow& sh) {
  if (refuted) {
    miss = 0;
    aborted = false;
    sh.raw = 0;
    if (value_gate & 1) {
      if (did_lp) ++sh.shadow;
      sh.pend = true;
    }
  } else if (did_lp) {
    ++sh.shadow;
    ++sh.raw;
    if (++miss >= stall_limit) aborted = true;
    if (miss > sh.raw) value_max_run = std::max(value_max_run, miss);
  }
}

void ProbePass::consumeRebaseVerdict(size_t& missA, bool& abortA,
                                     IdleShadow& shA, size_t& missB,
                                     bool& abortB, IdleShadow& shB) {
  if (!(value_gate & 1) || rebase_verdict < 0) return;
  for (int k = 0; k < 2; ++k) {
    size_t& miss = k ? missB : missA;
    bool& aborted = k ? abortB : abortA;
    IdleShadow& sh = k ? shB : shA;
    if (!sh.pend) continue;
    sh.pend = false;
    if (rebase_verdict == 0) {
      miss = sh.shadow;
      if (miss > sh.raw) value_max_run = std::max(value_max_run, miss);
      if (miss >= stall_limit && !aborted) {
        aborted = true;
        ++value_aborts;
      }
    } else {
      sh.shadow = miss;
    }
  }
  rebase_verdict = -1;
}

// Futility gate (kProbeFutilitySecs = 30 effort-seconds): abort a pass
// that has produced NO decision anywhere -- own, peer, or closure -- after
// this much effort; once a pass finds any fixing the gate is off (dry-up
// after productivity is the per-side stall's job).  Like the per-side
// stall aborts above, stopping only ever forgoes potential fixings, never
// emits a wrong one.  WALL-based on purpose: objective-quality signals are
// family-dependent dead ends.
// (dead-end catalog + measurements: docs/compl_probe.md)
bool ProbePass::futileAbort(bool report) {
  if (futility_secs <= 0.0 || !use_lp || !config.effort_gates) return false;
  if (!out.empty() || seen_peer_decision || proved) return false;
  if (gateElapsed() < futility_secs) return false;
  if (report && probeEnv().trace)
    fprintf(stderr,
            "[probe-futility] abort: no decisions after %zu evals / %.1f "
            "effort-secs (%s; max forced obj %.6g, cutoff %.6g)\n",
            dbg_scanned, gateElapsed(),
            futility_det ? "ticks" : "wall", dbg_maxobj, cutoff);
  return true;
}

bool ProbePass::tailAbort(bool report) {
  if (!tail_on || !tail_seen) return false;
  const double e = gateElapsed();
  const double allow =
      std::max(tail_min, tail_frac * (tail_last_dec - tail_loop_start));
  if (e - tail_last_dec < allow) return false;
  if (report && probeEnv().trace)
    fprintf(stderr,
            "[probe-tail] abort: %.2f effort-secs since the last decision "
            "(at %.2f, loop start %.2f), allowance %.2f, %zu evals, "
            "%zu decisions\n",
            e - tail_last_dec, tail_last_dec, tail_loop_start, allow,
            dbg_scanned, out.size());
  return true;
}

int ProbePass::gateSlot() {
  return std::min(gate_inv[gate_kind], ProbeShare::kGateSlots - 1);
}

// The gates as the loops apply them.  Serial pass: stop when this pass's
// gate trips.  Parallel worker: stop once every worker is idle in this loop
// (ProbeShare::gate_idle), latched so a worker moving on to its next loop
// cannot un-trip the count under the others.
bool ProbePass::gatesStopLoop() {
  const bool fut = futileAbort(false);
  const bool tripped = fut || tailAbort(false);
  if (!share || gate_kind < 0) {
    if (tripped) fut ? futileAbort(true) : tailAbort(true);
    return tripped;
  }
  std::atomic<int>& idle = share->gate_idle[gate_kind][gateSlot()];
  std::atomic<bool>& stop = share->gate_stop[gate_kind][gateSlot()];
  if (tripped != gate_idle_self) {
    idle.fetch_add(tripped ? 1 : -1, std::memory_order_acq_rel);
    gate_idle_self = tripped;
  }
  if (tripped && idle.load(std::memory_order_acquire) >= share->num_workers)
    stop.store(true, std::memory_order_release);
  if (!stop.load(std::memory_order_acquire)) return false;
  if (tripped)
    fut ? futileAbort(true) : tailAbort(true);
  else if (probeEnv().trace)
    fprintf(stderr, "[probe-gates] %s loop stopped: every worker idle\n",
            gate_kind == 0 ? "column" : "row");
  return true;
}

// Entry / exit of one loop; a worker past a loop stays idle in it for good.
void ProbePass::gateEnterLoop(int kind) {
  gate_kind = kind;
  ++gate_inv[kind];
  gate_idle_self = false;
}

void ProbePass::gateLeaveLoop() {
  if (gate_kind < 0) return;
  if (share && !gate_idle_self)
    share->gate_idle[gate_kind][gateSlot()].fetch_add(
        1, std::memory_order_acq_rel);
  gate_kind = -1;
}

// Each loop owns its tail window (datum = effort at its entry) so a tail
// abort in one loop cannot pre-empt the other -- on xu / bmilplib_460_5 the
// row pins are the only refutation source.
void ProbePass::openTailWindow() {
  if (!tail_on) return;
  tail_loop_start = gateElapsed();
  tail_last_dec = std::max(tail_last_dec, tail_loop_start);
}

// Witness bookkeeping shared by the column and row loops.  Side A's
// optimal solution is stashed only when side B will actually solve the LP
// (otherwise the LP still holds A's solution when the pair is decided).
void ProbePass::recordSideA(double zA, bool doB) {
  ranA = last_ran_lp;
  itersA = last_lp_iters;
  exactA = !last_eval_extra_changes;
  stashA_genuine = false;
  if (!stash_on || !ranA || !(zA < cutoff) || !doB) return;
  stashA_genuine = last_lp_genuine;
  if (!stashA_genuine) return;
  stashA_obj = lp->getObjective();
  stashA_col = lp->getSolution().col_value;
  stashA_row = lp->getSolution().row_value;
  if (redcost_on) {
    stashA_cdual = lp->getSolution().col_dual;
    stashA_rdual = lp->getSolution().row_dual;
    lp->getBasisStatuses(stashA_cstat, stashA_rstat);
  }
}

void ProbePass::recordSideB() {
  ranB = last_ran_lp;
  itersB = last_lp_iters;
  exactB = !last_eval_extra_changes;
}

// --- Option 1: reduced-cost fixing from a genuine optimum of the current
// base (duals + basis statuses + objective z*).  For an open pair, forcing
// a nonbasic column away from its bound by distance t costs at least
// |d| x t, so z* + |d| x t >= cutoff refutes that side without an LP.
// Valid for any restriction of the LP the duals came from -- the forced
// LPs are restrictions of it.
void ProbePass::redcostFix(const std::vector<LpBasisStatus>& cst,
                           const std::vector<double>& cval,
                           const std::vector<double>& cdual,
                           const std::vector<LpBasisStatus>& rst,
                           const std::vector<double>& rval,
                           const std::vector<double>& rdual, double zstar) {
  if (!redcost_on || proved || dom.infeasible()) return;
  if (!(zstar > -kHighsInf) || (HighsInt)cst.size() < num_col ||
      (HighsInt)cval.size() < num_col || (HighsInt)cdual.size() < num_col)
    return;
  const double need = cutoff - zstar;
  if (!(need > 0)) return;
  const double margin = 1e-9 * std::max(1.0, std::fabs(cutoff));
  for (size_t i = 0; i < pairs.size() && !proved && !dom.infeasible(); ++i) {
    const HighsInt sc = pairs[i].first, lam = pairs[i].second;
    if (sc < 0 || sc >= num_col || lam < 0 || lam >= num_col) continue;
    const double bv = pairs[i].bound_val;
    const bool s_pinned = pairs[i].at_upper ? dom.col_lower_[sc] >= bv - mipdata.feastol
                                            : dom.col_upper_[sc] <= bv + mipdata.feastol;
    if (s_pinned || dom.col_upper_[lam] <= mipdata.feastol) continue;
    const double cA = nonbasicMoveCost(cst, cval, cdual, lam,
                                       /*move_up=*/false, 0.0);  // lambda -> 0
    const double cB = nonbasicMoveCost(cst, cval, cdual, sc,
                                       pairs[i].at_upper, bv);  // s -> bound
    const bool rA = cA >= need + margin, rB = cB >= need + margin;
    if (rA && rB) { proved = true; break; }
    const HighsDomainChange s_pin{bv, sc, pairs[i].at_upper ? HighsBoundType::kLower
                                                            : HighsBoundType::kUpper};
    if (rA) { applyDecision(s_pin); ++redcost_fixes; }
    else if (rB) { applyDecision({0.0, lam, HighsBoundType::kUpper}); ++redcost_fixes; }
  }
  if (!allow_row_pins_rc) return;
  const HighsInt nrow = (HighsInt)dom.row_upper_.size();
  if ((HighsInt)rst.size() < nrow || (HighsInt)rval.size() < nrow ||
      (HighsInt)rdual.size() < nrow)
    return;
  for (size_t i = 0; i < row_pairs.size() && !proved && !dom.infeasible(); ++i) {
    const HighsInt row = row_pairs[i].first, lam = row_pairs[i].second;
    if (lam < 0 || lam >= num_col || row < 0 || row >= nrow) continue;
    if (dom.col_upper_[lam] <= mipdata.feastol) continue;
    const double bv = row_pairs[i].bound_val;
    if (row_pairs[i].at_upper ? dom.row_lower_[row] >= bv - mipdata.feastol
                              : dom.row_upper_[row] <= bv + mipdata.feastol)
      continue;
    const double cA = nonbasicMoveCost(cst, cval, cdual, lam, false, 0.0);
    double cB = 0.0;
    if (row_pairs[i].at_upper && rst[row] == LpBasisStatus::kLower)
      cB = std::fabs(rdual[row]) * std::max(0.0, bv - rval[row]);
    else if (!row_pairs[i].at_upper && rst[row] == LpBasisStatus::kUpper)
      cB = std::fabs(rdual[row]) * std::max(0.0, rval[row] - bv);
    const bool rA = cA >= need + margin, rB = cB >= need + margin;
    if (rA && rB) { proved = true; break; }
    const HighsDomainChange pin =
        row_pairs[i].at_upper ? HighsDomainChange{bv, row, HighsBoundType::kLower, true}
                              : HighsDomainChange{bv, row, HighsBoundType::kUpper, true};
    if (rA) { applyDecision(pin); ++redcost_fixes; }
    else if (rB) { applyDecision({0.0, lam, HighsBoundType::kUpper}); ++redcost_fixes; }
  }
}

double ProbePass::nonbasicMoveCost(const std::vector<LpBasisStatus>& cst,
                                   const std::vector<double>& cval,
                                   const std::vector<double>& cdual,
                                   HighsInt j, bool move_up,
                                   double target) {
  // cost of moving nonbasic column j from its bound to `target`
  if (move_up && cst[j] == LpBasisStatus::kLower)
    return std::fabs(cdual[j]) * std::max(0.0, target - cval[j]);
  if (!move_up && cst[j] == LpBasisStatus::kUpper)
    return std::fabs(cdual[j]) * std::max(0.0, cval[j] - target);
  return 0.0;
}

void ProbePass::redcostFixFromLp() {
  if (!redcost_on || !last_lp_genuine) return;
  const auto sol = lp->getSolution();
  lp->getBasisStatuses(live_cstat, live_rstat);
  redcostFix(live_cstat, sol.col_value, sol.col_dual, live_rstat,
             sol.row_value, sol.row_dual, lp->getObjective());
}

// After the pair's decision was applied: dom ∩ decided-side is the new
// base, and the decided side's own optimal solution is its optimum.  The
// decided side's optimum raises the base objective and seeds reduced-cost
// fixing from its duals.
void ProbePass::harvestPairDecision(bool rA, bool rB) {
  // New base objective from the decided side's genuine optimum.
  if (rA && ranB && last_lp_genuine)
    cur_base_obj = std::max(cur_base_obj, lp->getObjective());
  else if (rB && ranA && stashA_genuine)
    cur_base_obj = std::max(cur_base_obj, stashA_obj);
  // Reduced-cost fixing (option 1) from the decided side's own optimum:
  // B's is the LP's current solution when B ran; A's is the stash.
  if (redcost_on) {
    if (rA && ranB) redcostFixFromLp();
    else if (rB && ranA && stashA_genuine) {
      if (ranB)
        redcostFix(stashA_cstat, stashA_col, stashA_cdual, stashA_rstat,
                   stashA_row, stashA_rdual, stashA_obj);
      else
        redcostFixFromLp();
    }
  }
}

bool ProbePass::pickNextColumnPair(size_t& i) {
  {
    if (scan_phase == 5) {  // propagation-only sweep over every pair
      if (sweep_pos >= order.size()) return false;
      // Largest values first: warm-start locality is irrelevant without
      // an LP, and the propagation refutations sit at the large end
      // (co-100 in ascending order: 1 decision in 53k evals; in default
      // order 17959).  `order` is ascending.
      i = order[order.size() - 1 - sweep_pos];
      ++sweep_pos;
      return true;
    }
    if (scan_phase == 4) {  // top pairs: the pre-sniff
      while (epilogue_pos > 0 && order.size() - epilogue_pos < kPresniffLen) {
        --epilogue_pos;
        if (!scanned[epilogue_pos]) {
          scanned[epilogue_pos] = 1;
          i = order[epilogue_pos];
          return true;
        }
      }
      return false;
    }
    if (scan_phase == 2) {
      if (phase2_pos <= seq_ii) return false;
      scanned[--phase2_pos] = 1;
      i = order[phase2_pos];
      return true;
    }
    while (seq_ii < order.size() && scanned[seq_ii]) ++seq_ii;
    if (seq_ii >= order.size()) return false;
    scanned[seq_ii] = 1;
    i = order[seq_ii++];
    return true;
  }
}

void ProbePass::scanColumnPairs() {
  gateEnterLoop(0);
  GateLoopScope gate_scope{*this};
  openTailWindow();
  while (!proved) {
    if (cancel.load(std::memory_order_relaxed) || pastDeadline()) break;
    drainPeerDecisions();
    if (proved) break;
    // After the drain, so a peer decision published since the last pair
    // disarms the gate before it can fire.
    // The mode-10 epilogue is at most a handful of pairs: exempt from the
    // futility and tail gates (the tail has typically fired already).
    if (scan_phase < 3 && gatesStopLoop()) break;
    if (scan_phase == 5) {
      if (dbg_scanned - sweep_evals >= (size_t)kPropsweepEvals)
        break;
      if ((double)(dom.getPropWork() - sweep_work0) >= kPropsweepWork)
        break;
      // Yield stall of the sweep: evals since its last decision.
      if (out.size() > sweep_last_dec_out) {
        sweep_last_dec_out = out.size();
        sweep_last_dec_eval = dbg_scanned;
      } else if (dbg_scanned - sweep_last_dec_eval >= (size_t)kPropsweepStall) {
        break;
      }
    }
    if (scan_phase == 2) {
      const double spent = futilityElapsed() - fallback_start;
      if (spent >= fallback_budget) {
        if (probeEnv().trace)
          fprintf(stderr,
                  "[probe-order] fallback budget %.2f effort-secs exhausted "
                  "(%zu decisions)\n",
                  fallback_budget, out.size());
        break;
      }
      if (fallback_futile_secs > 0.0 && spent >= fallback_futile_secs &&
          out.size() == fallback_dec0 && !seen_peer_decision) {
        if (probeEnv().trace)
          fprintf(stderr,
                  "[probe-order] fallback futile: no decision after %.2f "
                  "effort-secs\n",
                  spent);
        break;
      }
    }
    size_t i;
    if (!pickNextColumnPair(i)) break;
    if (i >= pairs.size()) continue;
    const HighsInt s = pairs[i].first, lam = pairs[i].second;
    if (s < 0 || s >= num_col || lam < 0 || lam >= num_col) continue;
    // The s-side pin moves the column ONTO the pair's reference bound (see
    // ComplementarityPair); skip when the s side is already pinned
    // there or the dual is already zero.  bound_val == 0 with lower side
    // is the skip "col_upper <= feastol".
    const double bv_i = pairs[i].bound_val;
    const HighsDomainChange s_pin{bv_i, s,
                                  pairs[i].at_upper ? HighsBoundType::kLower
                                                    : HighsBoundType::kUpper};
    const bool s_pinned = pairs[i].at_upper
                              ? dom.col_lower_[s] >= bv_i - mipdata.feastol
                              : dom.col_upper_[s] <= bv_i + mipdata.feastol;
    if (s_pinned || dom.col_upper_[lam] <= mipdata.feastol) continue;
    // Evaluate BOTH sides on the base domain: side A forces lambda=0
    // (opposite: s pinned at its reference bound), side B pins s (opposite
    // lambda=0). Every solution takes one side, so opt >= min(zA, zB); both
    // >= cutoff proves no improving solution (root closure) even when
    // neither fixing propagates to infeasibility -- the case single-sided
    // probing misses. Exactly one side >= cutoff refutes it, so its
    // opposite is decided.
    const bool doA = scan_phase != 5 && !abortA_c;  // LP-probe A unless aborted / sweep
    const bool doB = scan_phase != 5 && !abortB_c;
    census_side = 'A';
    census_ph = scan_phase;
    census_loop = gate_kind;
    const double zA = evalSide({0.0, lam, HighsBoundType::kUpper}, doA);
    recordSideA(zA, doB);
    if (cancel.load(std::memory_order_relaxed) || pastDeadline()) break;
    // Option 5: A refuted -> B is the decision; skip its LP (propagation
    // only, so a propagation closure is still caught).  Not in the sniff.
    census_side = 'B';
    census_ph = scan_phase;
    census_loop = gate_kind;
    const double zB = evalSide(s_pin, doB);
    recordSideB();
    if (scan_phase == 1) ++phase1_pairs;
    const bool rA = zA >= cutoff, rB = zB >= cutoff;
    if ((rA && !ranA) || (rB && !ranB)) batch_nonlp = true;
    // Every improving solution takes one side of this pair, so its
    // objective is >= min(zA, zB); the pass-wide max over pairs is a valid
    // improving-solution lower bound. -inf sides (aborted / no LP bound)
    // contribute nothing; min >= cutoff is the closure case below.
    if (improving_lb) {
      const double pairV = std::min(zA, zB);
      if (pairV > *improving_lb && pairV < cutoff) *improving_lb = pairV;
    }
    // Two-sided branching value of this pair.  Only meaningful when BOTH
    // sides produced a finite bound (an aborted or LP-less side is
    // -inf and says nothing); a refuted side (+inf) means the pair is being
    // DECIDED right below, not branched on, so it is excluded too.
    if (pair_minz && i < pair_minz->size() && zA > -kHighsInf &&
        zB > -kHighsInf && zA < kHighsInf && zB < kHighsInf) {
      // Expressed in the root frame: the pair's gain over the CURRENT base,
      // added to the root objective, so the root-relative threshold in
      // complementarityRootProbe measures leverage, not base drift.
      const double pairV =
          std::min(zA, zB) - (cur_base_obj - mipdata.complrootlpobj);
      if (pairV > (*pair_minz)[i]) (*pair_minz)[i] = pairV;
    }
    if (rA && rB) {
      proved = true;
      break;
    }
    if (rA)
      applyDecision(s_pin);
    else if (rB)
      applyDecision({0.0, lam, HighsBoundType::kUpper});
    if (rA || rB) harvestPairDecision(rA, rB);
    if (proved) break;
    // A side's miss counts whenever its LP was asked (doA / doB).
    consumeRebaseVerdict(missA_c, abortA_c, shA_c, missB_c, abortB_c, shB_c);
    updateSideStall(rA, doA, missA_c, abortA_c, shA_c);
    updateSideStall(rB, doB, missB_c, abortB_c, shB_c);
    if (abortA_c && abortB_c) break;   // both column-loop sides unproductive
  }
}

void ProbePass::scanRowPairs() {
  gateEnterLoop(1);
  GateLoopScope gate_scope{*this};
  openTailWindow();
  // Row-pin decisions change global ROW bounds and are applied directly to
  // the live domain, so they are only made while the tree is empty (every
  // probe pass runs then; the guard states the invariant), or in a
  // count_only pass, whose row pins stay in the caller's copy of the domain.
  const bool allow_row_pins =
      do_row_pairs &&
      (mipdata.num_nodes == mipdata.num_nodes_before_run || config.count_only);
  size_t missA_r = 0, missB_r = 0;      // row-loop per-side consecutive misses
  bool abortA_r = false, abortB_r = false;
  IdleShadow shA_r, shB_r;
  const size_t num_row_iter = row_order ? row_order->size() : row_pairs.size();
  for (size_t k = 0; k < num_row_iter && allow_row_pins && !proved; ++k) {
    const size_t i = row_order ? (*row_order)[k] : k;
    if (i >= row_pairs.size()) continue;
    if (cancel.load(std::memory_order_relaxed) || pastDeadline()) break;
    drainPeerDecisions();
    if (proved) break;
    if (scan_phase < 3 && gatesStopLoop()) break;
    if (scan_phase == 5) {
      // The sweep's caps apply to the row loop too (widden: 107k row pairs,
      // 105 s of an otherwise 5e8-bounded sweep were spent here).
      if (dbg_scanned - sweep_evals >= (size_t)kPropsweepEvals)
        break;
      if ((double)(dom.getPropWork() - sweep_work0) >= kPropsweepWork)
        break;
      if (out.size() > sweep_last_dec_out) {
        sweep_last_dec_out = out.size();
        sweep_last_dec_eval = dbg_scanned;
      } else if (dbg_scanned - sweep_last_dec_eval >= (size_t)kPropsweepStall) {
        break;
      }
    }
    const HighsInt row = row_pairs[i].first;
    const HighsInt lam = row_pairs[i].second;
    if (lam < 0 || lam >= num_col) continue;
    if (row < 0 || row >= (HighsInt)dom.row_upper_.size()) continue;
    if (dom.col_upper_[lam] <= mipdata.feastol) continue;
    // The pin is the pair's stored side/reference bound; resolved when the
    // domain has already pinned the row active there (opposite-side bound at
    // bound_val).
    const double bv = row_pairs[i].bound_val;
    if (row_pairs[i].at_upper ? dom.row_lower_[row] >= bv - mipdata.feastol
                              : dom.row_upper_[row] <= bv + mipdata.feastol)
      continue;
    const HighsDomainChange pin =
        row_pairs[i].at_upper
            ? HighsDomainChange{bv, row, HighsBoundType::kLower, true}
            : HighsDomainChange{bv, row, HighsBoundType::kUpper, true};
    // side A forces lambda=0 (opposite = the row pin), side B forces the pin
    // (opposite lambda=0); closure/decision logic mirrors the column pairs.
    const bool doA = scan_phase != 5 && !abortA_r;
    const bool doB = scan_phase != 5 && !abortB_r;
    census_side = 'A';
    census_ph = scan_phase;
    census_loop = gate_kind;
    const double zA = evalSide({0.0, lam, HighsBoundType::kUpper}, doA);
    recordSideA(zA, doB);
    if (cancel.load(std::memory_order_relaxed) || pastDeadline()) break;
    census_side = 'B';
    census_ph = scan_phase;
    census_loop = gate_kind;
    const double zB = evalSide(pin, doB);
    recordSideB();
    const bool rA = zA >= cutoff, rB = zB >= cutoff;
    if ((rA && !ranA) || (rB && !ranB)) batch_nonlp = true;
    // Same improving-bound harvest as the column loop: residual-0 OR
    // lambda=0 covers every solution of a row pair.
    if (improving_lb) {
      const double pairV = std::min(zA, zB);
      if (pairV > *improving_lb && pairV < cutoff) *improving_lb = pairV;
    }
    if (rA && rB) {
      proved = true;
      break;
    }
    if (rA)
      applyDecision(pin);
    else if (rB)
      applyDecision({0.0, lam, HighsBoundType::kUpper});
    if (rA || rB) harvestPairDecision(rA, rB);
    if (proved) break;
    consumeRebaseVerdict(missA_r, abortA_r, shA_r, missB_r, abortB_r, shB_r);
    updateSideStall(rA, doA, missA_r, abortA_r, shA_r);
    updateSideStall(rB, doB, missB_r, abortB_r, shB_r);
    if (abortA_r && abortB_r) break;   // both row-loop sides unproductive
  }
}

}  // namespace mip
}  // namespace beers
