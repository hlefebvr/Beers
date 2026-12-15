/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/ProbePass.h
 * @brief One complementarity probe pass (ProbePass), with its settings
 * (ProbePassConfig), its by-product sinks (ProbePassOutputs), the dual proofs
 * it harvests (ProbeProof) and the decision bus of the parallel root pass
 * (ProbeShare).
 */
#ifndef BEERS_MIP_PROBE_PASS_H_
#define BEERS_MIP_PROBE_PASS_H_

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <mutex>
#include <vector>

#include "beers/mip/DeferredSolution.h"
#include "lp_data/HConst.h"
#include "lp_data/HighsLp.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsDomainChange.h"
#include "util/HighsInt.h"

class HighsDomain;
class HighsMipSolver;
struct HighsMipSolverData;

namespace beers {
namespace mip {

// --- Probe by-products beyond fixings (root bound, dual proofs) ---
// A dual proof harvested from a refuted probe LP: sum vals*x <= rhs, valid
// for every improving solution (cutoff-conditional, the same class as the
// probe fixings). Globalized by computeDualProof against a PRISTINE
// baseline domain (the live global domain on the serial path; a pass-start
// snapshot for the parallel pass's workers), so the forced side and
// pass-local decisions are folded into the rhs.
struct ProbeProof {
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  double rhs;
};
// Cross-worker decision bus for the parallel root probe pass: each worker
// pushes the decisions it finds and drains the others' at pair boundaries,
// so the refutation cascade couples across slices. All decisions are globally cutoff-valid
// regardless of discovery order (the preserved slice-fan-out validity
// argument), so the bus is the only synchronization. `proved` is set on
// root closure and doubles as the workers' cancel flag.
struct ProbeShare {
  std::mutex m;
  std::vector<HighsDomainChange> decisions;
  std::atomic<bool> proved{false};
  // Pass-level effort gates.  A parallel pass lasts as long as its slowest
  // worker, so one worker stopping alone saves no wall time and only drops
  // the fixings the rest of its slice would find (nw04-0.100000, 4
  // workers, per-worker gates: same probe time, 1788 instead of 2018
  // decisions).  A loop therefore stops only once EVERY worker is idle in
  // it -- its gate tripped, or past the loop -- like the serial pass,
  // whose gates stop the whole pass.  Indexed by loop kind (0 = column,
  // 1 = row pairs) and the loop's invocation number within the pass
  // (every worker runs the same sequence); the stop latches.
  static constexpr int kGateSlots = 8;
  int num_workers = 1;
  std::atomic<int> gate_idle[2][kGateSlots];
  std::atomic<bool> gate_stop[2][kGateSlots];
  ProbeShare() {
    for (int k = 0; k < 2; ++k)
      for (int s = 0; s < kGateSlots; ++s) {
        gate_idle[k][s].store(0, std::memory_order_relaxed);
        gate_stop[k][s].store(false, std::memory_order_relaxed);
      }
  }
};
// Settings of one probe pass; the defaults are those of the serial root
// probe.
struct ProbePassConfig {
  // Harvest one-sided bounds into compl_probe_.force0_degradation/_target
  // (serial only -- member write, not thread-safe).
  bool seed_pseudocost = false;
  // Scan the row-pair loop at all.
  bool do_row_pairs = true;
  // A pass on a copy of the global domain while the tree is open
  // (incumbentCutoffDecides): it makes row pins too, which stay in that
  // copy; the caller applies only the column decisions.
  bool count_only = false;
  // Row-pair indices this pass scans, in this order (nullptr = every row
  // pair in index order).  The parallel root probe hands each worker a
  // round-robin slice: on the xu / interKP / bmilplib families the row
  // pins are the only refutation source, so a slice of the column pairs
  // alone would leave the whole productive loop on worker 0 and the pass
  // structurally serial.
  const std::vector<size_t>* row_order = nullptr;
  // Effort-clock gates (tail abort, futility abort), on for every pass.  A
  // parallel worker runs them on a clock that leaves out the
  // re-optimisation forced by applying peer decisions
  // (ProbePass::gateElapsed): on the raw meter its futile stretches accrued
  // that effort and the gates fired mid-slice (xu1000, 4 workers: three
  // workers stopped after one decision each, 80 fixings lost, tree 4x).
  bool effort_gates = true;
  // Absolute mipsolver.timer_ deadline: stops the pass once timer_.read()
  // reaches it -- the serial root probe passes the global time limit so a
  // single blocking pass cannot overrun -t.
  double deadline = kHighsInf;
};
// Optional by-product sinks of one probe pass; nullptr = do not collect.
struct ProbePassOutputs {
  // Max-over-pairs min(zA, zB): a valid improving-solution lower bound.
  double* improving_lb = nullptr;
  // Globalized dual proofs of refuted evals (built by the LP's run();
  // see ProbeProof).
  std::vector<ProbeProof>* proofs = nullptr;
  // Sized to the column-pair count, caller-initialized to -inf: each pair's
  // TWO-SIDED value min(zA, zB) -- what branching on that pair is actually
  // worth, as opposed to either side's one-sided bound.  Feeds the leverage
  // promotion (compl_probe_.leverage_pairs).
  std::vector<double>* pair_minz = nullptr;
  // Cross-worker decision bus of the parallel root pass (in/out).
  ProbeShare* share = nullptr;
  // Parallel pass only: incumbent candidates the pass's LP copies found
  // (pre-sniff rounding).  Buffered, because no worker may write the
  // incumbent during the pass; the main thread adds them after the join.
  std::vector<DeferredSolution>* solutions = nullptr;
};

// Verdict of the decision-value gate (kProbeValueGate) on one base re-solve
// of a probe pass, as a function of the re-solve and the gate's state.  The
// re-solve left the base LP where it was (it is LP-idle) if it ended Optimal
// after at most `idle_iterations` iterations with the checkpoint's
// objective (`base_objective`, relative tolerance 1e-9 on max(1, |z|)).
// Without the informative-batch bit (4) the verdict is the re-solve's own.
// With it, the re-solve joins the open group of decisions; the verdict waits
// until the group's propagation cascade is known (`group_closed`), and an
// LP-idle group is still moving if its decisions were informative, or if a
// batch of the pass has moved the base before (`moved_before`: the gate
// stands down).  The caller applies the counters and resets the group.
struct ProbeValueVerdictInput {
  int gate = 0;                 // the gate's bit set
  bool optimal = false;         // the re-solve ended Optimal
  int64_t iterations = 0;       // simplex iterations of the re-solve
  int64_t idle_iterations = 0;  // most iterations of an idle re-solve
  double objective = 0.0;       // objective after the re-solve
  double base_objective = 0.0;  // objective of the checkpoint's base
  bool group_lp_idle = true;    // every earlier re-solve of the group idle
  bool group_closed = false;    // the group's cascade is known
  bool informative = false;     // the group added cascade or LP-free proofs
  bool moved_before = false;    // a batch of the pass moved the base
};
struct ProbeValueVerdict {
  bool verdict = true;         // the batch is judged now
  bool idle = false;           // the judged batch is idle
  bool group_lp_idle = true;   // the group's LP-idle state afterwards
  bool cascade_batch = false;  // an LP-idle group judged moving (informative)
  bool disarmed = false;       // an idle group judged moving (moved_before)
};
ProbeValueVerdict probeValueVerdict(const ProbeValueVerdictInput& in);

// The one complementarity probe pass, shared by the serial root probe and the
// parallel pass's workers. On CALLER-OWNED copies under `cutoff`: applies the
// reduced-cost caps, warms the LP against the capped base domain (so forced
// re-solves terminate at the objective bound instead of solving cold to the
// true optimum), then evaluates BOTH sides of each column pair (and row pin) on
// the base domain. Every solution takes one side, so opt >= min(zA, zB): if
// both sides price out at >= cutoff the pass proves root closure (no improving
// solution) -- caught even when neither fixing propagates to infeasibility,
// which single-sided probing misses; if exactly one side is cutoff-dominated,
// its opposite is decided into `out` and cascaded via `dom`. A decided side is
// globally valid against the root domain regardless of order and under any
// tighter cutoff (so a stale `cutoff` only costs aggressiveness). Stops on
// `cancel` or the yield-stall. `seed_pseudocost` harvests one-sided bounds into
// compl_probe_.force0_degradation (serial only -- member write, not
// thread-safe).
//
// One object runs one pass: construct it with the pass's arguments and call
// run() once, which returns true iff root closure was proved.  run() is the
// sequence of the phases; the data members are the state the phases share.
//
// Threads.  The parallel root pass (complementarityRootProbe) runs one
// ProbePass per worker, worker 0 on the main thread and the others on side
// threads, each object with its own domain, LP copy, decision list and sinks;
// every data member below is private to its object's thread.  What the
// workers share is reached through references and pointers, not members:
//  - `*share` (ProbeShare): `decisions` under `share->m` (applyDecision
//    pushes, drainPeerDecisions copies), the atomics `proved`, `gate_idle`
//    and `gate_stop` (gatesStopLoop, gateLeaveLoop, GatePassScope, and the
//    closure store at the end of run());
//  - `cancel`, the atomic share.proved, read between evaluations;
//  - read only: the solver data through `mipdata` (feastol, complrootlpobj,
//    num_nodes, num_nodes_before_run, the root snapshots read by
//    applyRootRedcostCaps) and `mipsolver` (model_, options_mip_, timer_,
//    tree_stop, numCol());
//  - the census file and its pass counter (an atomic function static of
//    openCensus).
// `mipdata.compl_probe_` is written only with seed_pseudocost, which the
// parallel pass never sets, and `mipsolver.profiling_` is touched only by a
// pre-sniff copy that is not in side-thread mode (probeSideThreadNote
// guards it).
class ProbePass {
 public:
  ProbePass(HighsMipSolverData& mipdata, HighsDomain& dom,
            HighsLpRelaxation* lp, double cutoff,
            const std::vector<size_t>& order, size_t stall_limit,
            std::atomic<bool>& cancel, std::vector<HighsDomainChange>& out,
            const ProbePassConfig& config, const ProbePassOutputs& outputs);
  bool run();

 private:
  // One point of the yield curve (see dbg_yield).
  struct YieldPt {
    size_t eval;
    double effort, lpwall;
  };
  // Stall rule (value_gate bit 1): `shadow` counts the side's misses as if its
  // refutations still awaiting a re-solve verdict were misses; an idle
  // verdict makes it the side's miss count, a moving one resets it.
  struct IdleShadow {
    size_t shadow = 0;
    bool pend = false;
    size_t raw = 0;  // trace: the miss count without the gate
  };
  // Leaves the loop's gate (gateLeaveLoop) when the loop returns.
  struct GateLoopScope {
    ProbePass& pass;
    ~GateLoopScope() { pass.gateLeaveLoop(); }
  };
  // A worker that leaves the pass is idle in every loop it has not reached.
  struct GatePassScope {
    ProbeShare* share;
    const int* inv;
    ~GatePassScope() {
      if (!share) return;
      for (int k = 0; k < 2; ++k)
        for (int sl = inv[k] + 1; sl < ProbeShare::kGateSlots; ++sl)
          share->gate_idle[k][sl].fetch_add(1, std::memory_order_acq_rel);
    }
  };

  // --- Phases of run(), in their order.
  void traceEntry();
  void openCensus();
  void warmBaseLp();
  // The state that depends on the warm solve and on the solver at the start
  // of the pass.
  void initPassState();
  void runPropagationSweep();
  void redcostFixAtPassBase();
  void runPreSniff();
  bool descendingFallbackDue() const;
  void runDescendingFallback();
  void traceReport();
  void logCensusPass();

  // --- The scans and the evaluation of one pair's sides.
  bool pickNextColumnPair(size_t& i);
  void scanColumnPairs();
  void scanRowPairs();
  double evalSide(const HighsDomainChange& force, bool lp_allowed = true);
  void resolveBaseIfDue(bool lp_allowed);
  double solveForcedSide(const HighsDomainChange& force);
  void updateCapoutPause(HighsLpRelaxation::Status st, double capout_e0);
  void backtrackForce(bool lp_allowed);
  void recordSideA(double zA, bool doB);
  void recordSideB();

  // --- Decisions: own, from the peers, and by reduced cost.
  void applyDecision(const HighsDomainChange& side);
  void drainPeerDecisions();
  void harvestPairDecision(bool rA, bool rB);
  void redcostFix(const std::vector<LpBasisStatus>& cst,
                  const std::vector<double>& cval,
                  const std::vector<double>& cdual,
                  const std::vector<LpBasisStatus>& rst,
                  const std::vector<double>& rval,
                  const std::vector<double>& rdual, double zstar);
  static double nonbasicMoveCost(const std::vector<LpBasisStatus>& cst,
                                 const std::vector<double>& cval,
                                 const std::vector<double>& cdual, HighsInt j,
                                 bool move_up, double target);
  void redcostFixFromLp();

  // --- Stall, aborts and the loop gates.
  void updateSideStall(bool refuted, bool did_lp, size_t& miss, bool& aborted,
                       IdleShadow& sh);
  void consumeRebaseVerdict(size_t& missA, bool& abortA, IdleShadow& shA,
                            size_t& missB, bool& abortB, IdleShadow& shB);
  bool futileAbort(bool report);
  bool tailAbort(bool report);
  int gateSlot();
  bool gatesStopLoop();
  void gateEnterLoop(int kind);
  void gateLeaveLoop();
  void openTailWindow();

  // --- Clocks, LP checks and the census line.
  bool pastDeadline();
  double futilityElapsed();
  double gateElapsed();
  bool lpGenuineOptimal(HighsLpRelaxation::Status st);
  void logCensusSolve(HighsLpRelaxation* l, const char* kind,
                      HighsLpRelaxation::Status st, int64_t iters, double secs,
                      double z, bool proof);

  // --- The arguments of the pass.
  HighsMipSolverData& mipdata;
  HighsMipSolver& mipsolver;
  HighsDomain& dom;
  // The pass's LP; the pre-sniff points it at its copy while it runs.
  HighsLpRelaxation* lp;
  const double cutoff;
  const std::vector<size_t>& order;
  const size_t stall_limit;
  std::atomic<bool>& cancel;
  std::vector<HighsDomainChange>& out;
  const ProbePassConfig& config;
  const ProbePassOutputs& outputs;

  // Fields of `config` and `outputs` the pass reads, and the model's pairs
  // (meaning documented on the structs above).
  const bool seed_pseudocost;
  const bool do_row_pairs;
  const std::vector<size_t>* const row_order;
  const double deadline;
  double* const improving_lb;
  std::vector<ProbeProof>* const proofs;
  std::vector<double>* const pair_minz;
  ProbeShare* const share;
  const HighsLp* model;
  const std::vector<HighsLp::ComplementarityPair>& pairs;
  const std::vector<HighsLp::ComplementarityRowPair>& row_pairs;
  const HighsInt num_col;
  const bool use_lp;
  HighsLpRelaxation::Status warm_status = HighsLpRelaxation::Status::kNotSet;

  // --- Census (BEERS_LP_PROBE_LOG).
  FILE* census = nullptr;
  int census_pass = 0;
  double census_pass_t0 = 0.0;
  size_t census_solves = 0;
  int64_t census_iters = 0;
  double census_lp_s = 0.0;
  double census_e0 = 0.0;  // effort() at the start of the solve being logged
  // Position of the solve in the pass (eval count, scan phase, loop
  // 0 column / 1 row, side 'A' / 'B') and the pass's LP effort so far.
  size_t census_ev = 0;
  int census_ph = 0, census_loop = -1;
  char census_side = '-';
  double census_pass_e0 = 0.0;
  // Sides continued from the previous capped state (beersLpProbeRestore).
  size_t chained_sides = 0;

  // --- Outcome and eval counts.
  bool proved = false;
  size_t dbg_scanned = 0, dbg_prop = 0, dbg_lpref = 0;
  double dbg_minobj = kHighsInf, dbg_maxobj = -kHighsInf;

  // --- Effort clocks.
  // Futility-gate effort meter (used by futileAbort). Deterministic by
  // default: elapsed effort is denominated in the probe LP's synthetic ticks
  // converted at det_ticks_per_sec(), so the abort point is a fixed amount of
  // WORK (BEERS_DETERMINISTIC=0 restores wall clock).  Default 30
  // effort-seconds, set by calibration 2026-08-06.
  // (calibration + neos futility analysis: docs/compl_probe.md)
  const double futility_secs;
  bool futility_det = false;
  double futility_effort0 = 0.0;
  // Clock of the two effort gates: see gateElapsed.
  double gate_excluded_effort = 0.0;
  bool gate_drain_pending = false;

  // --- Trace accounting (BEERS_PROBE_TRACE).
  // Pass-level wall split: where the probe time actually goes --
  // forced-domain propagation vs LP solves vs everything else.
  bool trace_time = false;
  double dbg_t_prop = 0.0, dbg_t_lp = 0.0;
  // Decomposition of the non-LP pass wall (measured 53% on xu800/xu1000):
  // force changeBound, backtrack+flushDomain, decision cascades.
  double dbg_t_chg = 0.0, dbg_t_back = 0.0, dbg_t_dec = 0.0;
  double dbg_pass_t0 = 0.0;
  size_t dbg_lp_solves = 0;
  int64_t dbg_it_total = 0, dbg_it_ref = 0;
  // Per-solve iteration counts, split by outcome, for the cap analysis; and
  // the pass position (evals, LP wall) of the last decision for the
  // dead-tail analysis.
  std::vector<int64_t> dbg_it_refuted, dbg_it_open;
  // Totals: iterations on the first solve after a drain that applied a peer
  // decision vs all others, and solves that hit the iteration cap.
  int64_t dbg_it_after_drain = 0, dbg_it_other = 0, dbg_n_after_drain = 0,
          dbg_n_capped = 0;
  bool dbg_drain_pending = false;
  size_t dbg_last_dec_eval = 0;
  double dbg_last_dec_lpwall = 0.0;
  // Yield curve: one point per own decision -- (evals so far, effort so far,
  // LP wall so far).  Printed downsampled at pass end ([probe-yield]); the
  // slope is fixings per effort-second, its flattening is where a pass
  // stops paying for itself, and two orderings on the same instance compare
  // as two curves over the same pairs.
  std::vector<YieldPt> dbg_yield;

  // --- Base objective bookkeeping and the per-eval LP-result scratch.
  double base_lb = 0.0;
  bool last_eval_extra_changes = false;  // propagation tightened beyond the force
  double cur_base_obj = 0.0;
  bool last_ran_lp = false;              // the last evalSide actually solved the LP
  bool force_eval_prop = false;          // pre-sniff / prop sweep: propagate every eval
  bool in_presniff = false;              // pre-sniff in progress
  // The probe's own reduced-cost fixing belongs to the root part (bit 1) of
  // bilevel_reduced_cost_tightening: with 0 or 2 neither the root replay
  // nor this fixing runs.
  bool redcost_on = false;
  size_t redcost_fixes = 0, sweep_decisions = 0, sweep_evals = 0;
  int64_t last_lp_iters = 0;             // simplex iterations of that solve (0 if none)
  bool last_lp_genuine = false;          // see lpGenuineOptimal
  HighsLpRelaxation::Status last_lp_status = HighsLpRelaxation::Status::kNotSet;

  // --- Effort-aware dead-tail abort (kProbeTailMin / kProbeTailFrac,
  // experiment 2026-09-11).  The yield-stall counts MISSES and is blind to
  // what a miss costs: on nw04-0.100000 the 4 fixings land in the first ~20
  // evals and the 320-miss floor then burns 29 s of 90 ms solves.  This
  // bounds the effort since the last decision (own or peer) by
  // max(_MIN, _FRAC x effort spent up to that decision) in the same
  // deterministic effort units as the futility gate.
  const double tail_min;
  const double tail_frac;
  bool tail_on = false;
  bool tail_seen = false;
  double tail_last_dec = 0.0;
  // Per-loop datum: the allowance is _FRAC x the effort THIS loop spent up
  // to its last decision (the row loop starts a fresh window at its entry
  // rather than inheriting the column loop's total, dead tail included).
  double tail_loop_start = 0.0;

  // --- Cap-out fallback (kProbeCapout, experiment 2026-09-11).  On
  // co-100_0_100 (26k rows, 3.0M nz) EVERY forced solve ground to the
  // 1000-iteration cap: 51 solves, ~2 s each, 100 s of a 120 s run, z=-inf
  // throughout, while all 50 decisions came from propagation.  A limited-out
  // solve carries no information, so once k consecutive solves cap out the
  // LP is switched off and the pass continues propagation-only.  (A first
  // cut additionally required that no solve in the pass had returned a
  // bound; co-100's no-op sides return the base objective in 0 iterations,
  // which disarmed it.)  Sound: the LP is an information source
  // only; dropping it forgoes bounds, never emits a wrong one.
  // Permanent switch-off was measured too blunt: nw04-0.100000 caps out on
  // its first (largest-value) pairs and then loses its 4 LP refutations, so
  // the LP is PAUSED instead -- k consecutive cap-outs skip the LP for the
  // next `capout_pause` evals, a capping retry doubles the pause, a
  // converging solve resets it.  co-100 keeps ~all of the gain (retries are
  // exponentially sparse).  nw04 still loses its 4 fixings under every
  // variant tried (its refuting pairs sit right behind the capping ones and
  // every retry lands on another capping pair); see the doc.
  const int capout_k;
  int capout_run = 0;
  bool lp_off = false;
  size_t capout_pause = 8, capout_resume_at = 0;
  size_t capout_pauses = 0, capout_miss_repauses = 0;
  const double capout_secs;
  double capout_run_effort0 = 0.0;  // effort at the start of the current run
  // The LP holds un-flushed state (the last eval's force, or a decision's
  // bound change) that must reach it before its next solve; only while this
  // is false may a paused eval drop its change lists instead of flushing.
  bool lp_dirty = false;

  // --- Rebase (the route's restore policy): decided sides since
  // the engine checkpoint of the pass base; the next LP-backed eval first
  // re-solves the base (from the checkpoint) and checkpoints it again, so
  // forced sides do not replay a growing list of decisions.  The re-solve's
  // effort is kept off the gate clock (it is checkpoint upkeep, not a probe).
  bool rebase_mode = false;
  // Cap-out miss run (rebase mode only,
  // native passes unchanged): the cap-out run is a run of MISSES, not of
  // consecutive cap-outs.  A forced side that converges without refuting
  // neither ends the run nor (as a retry) lifts the pause -- it re-pauses at
  // the same length; only an LP refutation resets both.  Native's chained
  // sides start from the previous capped state, so after the first cap-out
  // its retries cap again and the pause doubles to the end of the loop; the
  // engine restores every side from the base checkpoint, its sides
  // alternate converged misses and cap-outs, and the consecutive-cap-out
  // run never reached the effort floor, so the pass ran long without a
  // decision.
  bool capout_missrun = false;
  size_t dec_since_ckpt = 0;
  // a base re-solve that hit its cap; its end state is the checkpoint
  // and the next LP-backed eval continues it (see ProbeEnvConfig::rebase_cap).
  bool rebase_open = false;
  int rebase_cap = 0;
  // Consecutive base re-solves that hit rebase_cap.  At
  // kRebaseCapoutStop the base of this pass is out of the re-solve's reach
  // (native solves no base at all): the re-solves stop for the rest of
  // the pass and the sides restore the last (carried) checkpoint.  A
  // continuation that converges resets the count.
  int rebase_capouts = 0;
  // Decision-value gate (kProbeValueGate): verdict of the
  // base re-solves since the loops last consumed one (-1 none, 0 idle, 1
  // moved the base), and the tail clock's last decision that moved it.
  int value_gate = 0;
  int rebase_verdict = -1;
  // Informative-batch rule (value_gate bit 4): a batch is idle only if,
  // besides leaving the base LP where it was, its decisions added no bound
  // change through propagation (batch_cascade) and every one of them was an
  // LP refutation (batch_nonlp: a propagation refutation is information by
  // itself).  The decision cascade propagates every kProbeDecPropBatch
  // decisions, so the cascade of a decision is known only once that group of
  // decisions has been propagated: the verdict is withheld (its refutations
  // stay pending) until the first base re-solve after the group closes, and
  // judges the whole group (group_lp_idle: every re-solve in it was idle).
  // dec_cascade: the pass total (census).
  const int dec_prop;  // see applyDecision
  int dec_since_prop = 0;
  size_t dec_cascade = 0, batch_cascade = 0, value_cascade_batches = 0;
  size_t value_disarmed = 0;  // idle groups judged moving after a moving one
  bool batch_nonlp = false, group_lp_idle = true;
  size_t value_idle_batches = 0, value_eff_batches = 0;
  // Trace: sides the gate aborted at a verdict, and the largest miss count
  // a side reached only because idle refutations counted as misses (its
  // margin to stall_limit; 0 = the gate never held a count up).
  size_t value_aborts = 0, value_max_run = 0;
  // Objective of the base the checkpoint holds (warm solve, base re-solve,
  // last Optimal re-solve): an idle re-solve must also leave it unchanged.
  double value_base_z = 0.0;

  // --- Decision bus of the parallel pass: drain position and scratch.
  size_t share_cursor = 0;
  std::vector<HighsDomainChange> share_fresh;
  bool seen_peer_decision = false;  // a parallel peer found a fixing

  // --- Per-side explore-then-commit (always on): each
  // forced side -- A (dual lambda=0) and B (primal s=0/row active) -- runs an
  // INDEPENDENT yield-stall armed from the FIRST probe; stall_limit
  // consecutive misses aborts that side (fall back to propagation-only), a
  // refutation revives it, both sides aborted breaks the loop.  Skipping only
  // ever forgoes a valid fixing (larger tree), never emits a wrong one, so
  // correctness holds regardless of stall_limit.  The row loop keeps its
  // counters as locals of scanRowPairs.
  size_t missA_c = 0, missB_c = 0;      // column-loop per-side consecutive misses
  bool abortA_c = false, abortB_c = false;
  IdleShadow shA_c, shB_c;

  // --- Loop gates (see gatesStopLoop).
  int gate_inv[2] = {-1, -1};  // invocation number of each loop kind
  int gate_kind = -1;          // loop kind this worker is in, -1 = none
  bool gate_idle_self = false;

  // --- Witness bookkeeping shared by the column and row loops (see
  // recordSideA).
  std::vector<double> stashA_col, stashA_row, stashA_cdual, stashA_rdual;
  std::vector<LpBasisStatus> stashA_cstat, stashA_rstat;
  double stashA_obj = -kHighsInf;
  bool stashA_genuine = false;
  bool ranA = false, ranB = false, exactA = false, exactB = false;
  int64_t itersA = 0, itersB = 0;
  bool stash_on = false;
  // Row pins of the reduced-cost fixing allowed (see scanRowPairs).
  bool allow_row_pins_rc = false;
  // Basis status buffers of redcostFixFromLp.
  std::vector<LpBasisStatus> live_cstat, live_rstat;

  // --- Scan order.  Ascending scan with a descending fallback and a
  // pre-sniff.  Its one failure mode (eil33,
  // nursesched: the refuting pairs are the large-value ones and the ascending
  // scan stalls with nothing) is detected AT the stall: if the ascending
  // phase decided fewer than kFallbackFrac (0.02) of the pairs it scanned,
  // the unscanned remainder is rescanned from the large end with fresh
  // counters.
  size_t presniff_decisions = 0;
  std::vector<char> scanned;
  // The top pairs (LAST in the ascending `order`) the scan never reached.
  size_t epilogue_pos = 0;
  size_t sweep_pos = 0;
  size_t sweep_last_dec_out = 0, sweep_last_dec_eval = 0;
  double sweep_t0 = 0.0;
  int64_t sweep_work0 = 0;
  // The descending fallback fires when the ascending phase decided fewer
  // than kFallbackFrac of the pairs it evaluated.  Its effort budget is
  // max(kFallbackMinSecs, kFallbackEffortFrac x the effort spent before it):
  // unbounded, the rescan on nursesched kept finding fixings (1943 vs the
  // default's 933) at 3x the pivots (+20 % total wall); bounded, eil33 (whose
  // ascending phase is ~free) keeps the floor.  A fallback that has decided
  // NOTHING after kFallbackFutileSecs stops early: eil33's and nursesched's
  // fallbacks decide within their first pairs, neos-950242's (nothing
  // refutes anywhere) ran its whole floor for zero decisions (+8 % total).
  const double fallback_frac;
  size_t phase1_pairs = 0;  // pairs actually evaluated in the ascending phase
  const double fallback_min_secs;
  const double fallback_effort_frac;
  const double fallback_futile_secs;
  size_t fallback_dec0 = 0;
  double fallback_start = 0.0, fallback_budget = kHighsInf;
  int scan_phase = 1;
  size_t phase2_pos = 0;  // walks down to seq_ii in phase 2
  size_t seq_ii = 0;                 // sequential modes
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_PROBE_PASS_H_
