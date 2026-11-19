/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef MIP_HIGHS_LAMBDA_PROBE_H_
#define MIP_HIGHS_LAMBDA_PROBE_H_

#include <cstdint>
#include <vector>

#include "mip/HighsDomainChange.h"
#include "util/HighsInt.h"

class HighsDomain;
struct HighsMipSolverData;

// HBS_LAMBDA_PROBE -- lambda-side node probing with pins.  DEFAULT ON
// (HBS_LAMBDA_PROBE=0 disables it).  Bilevel models only: it runs where the
// model has complementarity pairs, in tree-node evaluations of the main
// search; plain MIPs, sub-MIPs and heuristic searches never reach it.
//
// At every tree-node evaluation with an optimal node LP, the dual-side child
// of every complementarity pair the LP violates (primal member slack and dual
// member nonzero at the LP point, both sides still open in the node) is
// probed by DOMAIN PROPAGATION alone: lambda_i <= 0, propagate, undo.  When
// the propagation proves that child infeasible, every point of the node that
// the local domain admits (cutoff-conditional bounds included) has
// lambda_i > 0, so complementarity forces the primal side: the pair's primal
// member is pinned node-locally and the node is re-evaluated.  The cascade
// lives in the dual block (stationarity rows over lambda, the dual boxes, the
// SD rows), the part of the KKT model the node LP's degenerate dual vertex
// says least about.
//
// Pins are optional, so skipping a probe or stopping it early is always
// sound.  Every cost control below does only that:
//
// - LP witness: a pair with lambda_i = 0 at the LP point is not probed; that
//   point lies in the node's domain and witnesses the dual-side child.
// - Tier 1: HighsDomain::upperBoundChangeInfeasible reads whether
//   lambda_i <= 0 already crosses a row of lambda_i's own column at the
//   current activities, without making the change (55-99 % of the pins on
//   interKP / OR5x500).
// - Shallow / deep: a probe propagates one round of HighsDomain::propagate's
//   queue loop; a survivor continues to the fixpoint while the deep gate
//   (HighsLambdaProbeWorker) says deep probing pays or is cheap.
// - Incremental skip: a node whose parent was the last node probed in full
//   is skipped when no pair dual column changed since (the dual side is the
//   parent's, so every dual-side cascade repeats).
// - Yield gate: once the probe has stopped pinning and costs a noticeable
//   share of the node LPs' work, only every explore_every-th evaluation is
//   probed, an interval that doubles while those probes pin nothing.
//
// Both gates count deterministic work, not time, so a run with the probe on
// reproduces from its seed.
//
// The pins of a pass are applied after its last probe.  A re-evaluation pass
// after a pin round does not observe the parent's branching inferences again
// (HighsSearch::evaluateNode), so the pseudocosts see each node once.

// False iff HBS_LAMBDA_PROBE is set to an off value (cached; one value per
// process).
bool lambdaProbeEnabled();
// HBS_LAMBDA_PROBE_STATS: whether the stats are on, and one node-LP solve
// of the gates' yardstick (route 0 native, 1 node-LP engine, 2 native after
// an engine decline; first = not a re-solve after a pin round); print-only.
bool lambdaProbeStatsOn();
void lambdaProbeStatsLp(int route, bool first, double ticks, double secs);

// Shared structure (mipdata), rebuilt by runSetup after every (re)presolve.
struct HighsLambdaProbe {
  // model column -> 1 if it is the dual member of some complementarity pair
  std::vector<uint8_t> is_dual;
  int64_t generation = 0;
  void build(const HighsMipSolverData& mipdata);
};

// Per-HighsSearch state: the incremental skip, the yield gate and the deep
// gate, all judged on THIS search's probes and node LPs (fed by
// HighsSearch::evaluateNode).
struct HighsLambdaProbeWorker {
  int64_t generation = -1;
  // stack size and last stack entry when the last probe ended without a
  // pin, a capped gated one included; last_pos = -1 when it pinned (the
  // node is re-evaluated and re-probed)
  HighsInt last_pos = -1;
  HighsDomainChange last_chg;
  int64_t evals = 0;
  // The yield gate and the deep gate both keep measuring on every
  // kExplore-th evaluation while they are closed.
  static constexpr int64_t kExplore = 16;

  // Every gate decision is made in deterministic WORK, never on the clock,
  // so a run reproduces from its seed.  The probe's work is
  // HighsDomain::getScanWork -- the row entries propagation touches (the
  // matrix entries of every bound change's activity update, the probe's own
  // change, the cascade's deductions and their undo, plus the entries of
  // every row and cut propagate() scans) with each complementarity pair the
  // propagation examines weighted as 7 entries -- plus one unit per pair
  // scanned for candidates; a node LP's work is its simplex synthetic ticks
  // (HEkk's cumulative tick count, the unit of HBS_DETERMINISTIC; on the
  // node-LP engine route its charge, scaled by kPinTickScale 0.59
  // (PinEditLog.h) since 2026-11-15 so an engine tick costs native's wall)
  // times kWorkPerTick.  kWorkPerTick = 0.4 is the median over the deep-gate
  // study's 13 probe cells of probe work per wall second over native node-LP
  // ticks per wall second (2026-11-15, metalgearray, seed 0,
  // HBS_PIN_NODE_LP=0: 0.41; per cell 0.22-0.88, OR 0.25-0.45).  The engine
  // route reads 0.40, engine / native 0.95-1.08 on the OR and general30
  // cells; sento1 / pb6 / interKP-500-100-4-1 sit at 1.44-1.82 and lseu-0.9
  // at 0.79, the tick rescale's spread of native ticks per wall.  Until
  // 2026-11-15 the unit was HighsDomain::getPropWork, which books a
  // propagated row as one unit whatever its length and a pair examination as
  // one entry: on OR30x100 it put 35 % of the probe in the first round, 25 %
  // in the deep continuation and 39 % in the undo where the wall has
  // 27 / 56 / 16 % (now 36 / 53 / 10 %), and its wall per unit spread 3.2x
  // over 12 cells (now 2.1x); kWorkPerTick was 0.1 then.
  static constexpr double kWorkPerTick = 0.4;
  double work = 0.0;          // this search's probe work
  double lp_ticks = 0.0;      // the first node-LP solve of each evaluation
  double lp_ticks_all = 0.0;  // every node-LP solve, re-solves included
  int64_t lp_calls = 0;       // first solves
  // mean work of a first node-LP solve (the re-solves after a pin round are
  // cheap and would skew it)
  double meanLpWork() const {
    return lp_calls > 0 ? kWorkPerTick * lp_ticks / (double)lp_calls : 0.0;
  }

  // Yield gate: the decayed probes and pins of the whole probe.  Once
  // kYieldWarmup probes are in, pins per probe are below kYieldMin and the
  // probe's work exceeds kYieldShare of the node LPs' work, only every
  // explore_every-th evaluation is probed.  In the phase-2 sweep every instance
  // with pins/probe < 0.01 had wall >= 1.0; the OR time-limit instances
  // spent 33-54 % of the wall on probes that pinned nothing.  2000 probes
  // of warmup gated interKP-300-2-1 before its first pins (nodes 1.12x);
  // 20000 still bites quickly on the zero-pin OR instances, which make
  // millions of probes.
  double probe_n = 0.0, pin_n = 0.0;
  static constexpr double kYieldDecay = 0.999, kYieldWarmup = 20000,
                          kYieldMin = 0.01, kYieldShare = 0.05;
  bool yieldGated() const {
    return work > kYieldShare * kWorkPerTick * lp_ticks_all &&
           probe_n >= kYieldWarmup && pin_n < kYieldMin * probe_n;
  }
  // Backoff of the gated exploration: explore_every starts at kExplore,
  // doubles after every gated evaluation that pins nothing, up to
  // kExploreCap, and returns to kExplore on any pin.  A power of two, so a
  // gated probe always falls on a kExplore-th evaluation.  On the zero-pin
  // OR time-limit instances the gated exploring evaluations were ~95 % of
  // the probe time (120-250 candidates each, all continued deep under the
  // cheap clause; Mac, lp-lp -t 120): with the backoff the probe time drops
  // 2.5-9x on 5 of 6 such instances (OR30x100-0.25 re-opens the gate and
  // stays at ~5 s) and the dual bound at the limit is equal or better on
  // all 8 OR time-limit instances tried.  Instances the gate never closes
  // on (interKP, mushroom-best, the deep-pin OR, general, 2AP) are
  // unchanged bit for bit.
  static constexpr int64_t kExploreCap = 256;
  int64_t explore_every = kExplore;
  // A gated (explored while the gate is closed) evaluation probes at most
  // kGatedCandCap candidates: the window from the first candidate at or
  // after gated_cursor in pair order, wrapping, and the cursor moves past
  // it, so successive gated evaluations cover the pairs in turn.  Measured
  // 2026-11-15: on h80x6320d each gated evaluation had ~1440 candidates
  // (91-97 % of its probe wall) and its few refutations sit at positions
  // 1024-4096, which a prefix cap would never reach; the OR cells' gated
  // evaluations have 23-38 candidates, OR10x500 / pg5 100-140 (the cap
  // never binds there).  Seeds 0-4, paired against no cap: h80x B&B 0.940
  // under its 33000-node cap (5 / 5; refutations 808 -> 94, gap at the cap
  // 0.914 -> 0.929 %), and at 300 s without the cap the probe drops
  // 22 -> 7 s, nodes +6-7 %, the gap 0.648 -> 0.627 % (5 / 5); every other
  // cell 0.99-1.01.
  static constexpr int kGatedCandCap = 256;
  HighsInt gated_cursor = 0;
  void recordYield(bool gated, HighsInt pins) {
    if (pins > 0)
      explore_every = kExplore;
    else if (gated)
      // not std::min: it binds kExploreCap by reference, an odr-use that
      // needs an out-of-line definition before C++17 (GCC links fail)
      explore_every =
          2 * explore_every < kExploreCap ? 2 * explore_every : kExploreCap;
  }

  // Deep gate, decided per probe: a shallow survivor continues to the
  // fixpoint while
  // - deep probing pays: the decayed deep work per deep refutation is at
  //   most kDeepLpsPerHit mean node LPs (decay kDeepDecay per deep probe), or
  // - it is cheap: all deep work so far is below kDeepShare of the node
  //   LPs' work;
  // an exploring evaluation may also spend kDeepExploreLps node LPs (1.5 since
  // 2026-11-15: the scan unit counts deep work up to 8x getPropWork on OR, all
  // probe work 2-4x, and 1.5 keeps the mean share of exploring decisions it
  // allows on the deep-gate study's 13 probe cells at the old 1.0's, 80 % over
  // both routes).  With no node-LP work yet (a warm root re-solve takes 0
  // ticks) the gate is closed.  A deep refutation costs 0.4-1.5 node LPs on
  // OR / general and is worth it (shallow only: OR nodes 1.87x); on interKP and
  // mushroom-best it costs ~40 (interKP refutes 1 in 19300 deep probes,
  // mushroom-best's ~7000-change cascades refute nothing in thousands).
  // The cheap clause replaces a fixed warmup: a warmup counted in node LPs
  // let mushroom-best (4 nodes, ~2100 candidates per evaluation) spend
  // 3.5 s in 4232 deep probes before the gate had evidence; tied to the
  // LP work actually done it spends 2 per run.  kDeepLpsPerHit = 8 and the
  // 0.9998 decay (window ~5000 deep probes) carry over from the time gate's
  // dev-set tuning (with 4 and 0.999 a refutation-free stretch switched
  // OR5x250 off: nodes 1.14x).  kDeepShare = 0.1 since 2026-11 (raised
  // from 0.05 with the cleanup-weight / backoff / survivor bundle, a
  // constant since, no knob): the eight-seed bisect of that bundle showed
  // no robust effect of the raise alone on any probe-on instance; measured
  // with the PR #49 node-LP engine only.  Earlier, 0.02 instead of 0.05
  // moved OR / general / interKP nodes by under 3 % on the dev set.
  // The deep-gate study (node-LP engine, 2026-11-14): on the OR 0.50 /
  // sento / pb6 / general30 cells a deep refutation still costs 0.1-1.0 mean
  // node LPs of work (OR5x100 2.5; 0.1-1.6 in wall), so the paying clause
  // holds far below 8 and the gate stays open under any calibration; deep
  // work is 23-47 % of the probe's work, refutations 1-11 % of deep probes
  // (OR5x250 28 %).  kDeepLpsPerHit 4 / 2 / 1 cut the probe's wall by up to
  // 20-30 % on OR30x100 / OR5x100 but the dropped refutations come back as
  // nodes (up to 1.10-1.15x): OR B&B 1.009 / 1.005 / 1.009 (seeds 0-1, vs
  // the base build), 2 against the same binary over seeds 0-4 0.996
  // (OR30x100 0.96-0.99, none seed-robust).  These deep-gate study figures
  // are in the getPropWork unit; in the scan unit (2026-11-15, seed 0,
  // native) deep work is 53-72 % of the probe's on the 13 probe cells (wall
  // 53-66 %; interKP 7 / 9 %).
  double deep_work = 0.0, deep_hits = 0.0, deep_spent = 0.0;
  static constexpr double kDeepDecay = 0.9998, kDeepLpsPerHit = 8.0,
                          kDeepShare = 0.1, kDeepExploreLps = 1.5;
  bool deepWanted() const {
    const double lp = meanLpWork();
    if (lp <= 0.0) return false;
    return deep_spent < kDeepShare * kWorkPerTick * lp_ticks_all ||
           deep_hits * kDeepLpsPerHit * lp >= deep_work;
  }
  int64_t deep_n = 0;
  void recordDeep(double w, bool refuted) {
    ++deep_n;
    deep_work = kDeepDecay * deep_work + w;
    deep_hits = kDeepDecay * deep_hits + (refuted ? 1.0 : 0.0);
    deep_spent += w;
  }

  // set by a pin round: the next evaluateNode call is the node's
  // re-evaluation
  bool reeval_pending = false;
  std::vector<HighsInt> open_pairs;
  bool open_pairs_valid = false;
  bool in_reeval = false;
  // Survivor skip: a candidate that survived its shallow probe at an ancestor
  // (mark = generations since, 1..kSurvivorMaxAge) is not probed again in the
  // descendants while deep probing is costly here (mean deep work per deep
  // probe >= kSurvivorMinDeepWork); it keeps its mark, aged by one.  surv_stack
  // is the domain-change stack the marks were set at, and a node is a
  // descendant iff its stack extends it.  Measured as one setting (age 250,
  // work 128), a constant since 2026-11.  A census of the shallow round
  // (2026-11-14): an exact form (skip only while no stack entry since the
  // ancestor touches a row of the recorded cascade, replaying its work into the
  // gates) covers 30 % of the probe wall on OR30x100 and 0-15 % elsewhere; OR
  // B&B 0.992 (seeds 0-1), not kept.  In wall the probe is deep-bound (deep
  // continuation 55-70 %, undo 16-20 %, first round 11-26 %), not shallow-bound
  // as the work units suggest.  Since 2026-11-15: 700 scan units, in the gap of
  // the per-run means (seed 0, both routes: OR5x100 / general30 / pb6 / lseu
  // below 610, OR30x100 / sento1 / h80x6320d above 790).  The unit conversion's
  // 980 (the old 128 getPropWork units: the same mean costly share on the
  // deep-gate study's 13 probe cells) sat on OR30x100's mode (940-1020), as 128
  // did in the old unit, where the skip switched on and off every few
  // evaluations (12-24k flips per run).  Against 980, seeds 0-4, paired:
  // OR30x100 B&B 0.87-0.91 (all four cells, 4-5 / 5 seeds), sento1 0.915
  // (5 / 5), elsewhere 0.99-1.01.
  static constexpr int kSurvivorMaxAge = 250;
  static constexpr double kSurvivorMinDeepWork = 700.0;
  std::vector<HighsDomainChange> surv_stack;
  std::vector<uint8_t> surv_mark;
  std::vector<HighsInt> surv_marked;
  // HBS_LAMBDA_PROBE_STATS deep-gate trace only (no decision reads them)
  bool trace_seen = false, trace_open = false;
};

// Probe the node in `localdom` (LP point `sol`, node start position
// `node_pos` on the domain-change stack).  Returns the number of pins
// applied; the probes' own bound changes are undone.  The caller re-evaluates
// the node on a pin and prunes it when a pin left the domain infeasible.
HighsInt lambdaProbeNode(HighsMipSolverData& mipdata,
                         HighsLambdaProbeWorker& worker, HighsDomain& localdom,
                         const std::vector<double>& sol, HighsInt node_pos);

#endif
