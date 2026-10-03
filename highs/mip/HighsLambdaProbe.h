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
#include "mip/HighsLambdaCleanup.h"  // HighsRelaxedStat
#include "util/HighsInt.h"

class HighsDomain;
struct HighsMipSolverData;

// HBS_LAMBDA_PROBE -- lambda-side node probing with pins.  DEFAULT OFF.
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
//   queue loop; a survivor continues to the fixpoint while the time-based
//   deep gate (HighsLambdaProbeWorker) says deep refutations pay.
// - Incremental skip: a node whose parent was the last node probed in full
//   is skipped when no pair dual column changed since (the dual side is the
//   parent's, so every dual-side cascade repeats).
// - Yield gate: once the probe has stopped pinning and costs a noticeable
//   share of the wall, only every kExplore-th evaluation is probed.
//
// The pins of a pass are applied after its last probe.  A re-evaluation pass
// after a pin round does not observe the parent's branching inferences again
// (HighsSearch::evaluateNode), so the pseudocosts see each node once.
//
// HBS_LAMBDA_PROBE_STATS prints one [lambda-probe] line at the end of solve.
// HBS_LAMBDA_PROBE_SABOTAGE (soundness sentinel for HIGHS_DEBUGSOL builds)
// also pins the first FEASIBLE probe of an evaluation that refuted nothing
// before it; with a live debug solution, HighsDebugSol must fire.

// True iff HBS_LAMBDA_PROBE is set (cached; one value per process).
bool lambdaProbeEnabled();
// True iff HBS_LAMBDA_PROBE_STATS is set as well.
bool lambdaProbeStats();

// Shared structure and statistics (mipdata).  The structure is rebuilt by
// runSetup after every (re)presolve; the counters are cumulative and bumped
// concurrently by the parallel tree's workers.
struct HighsLambdaProbe {
  // model column -> 1 if it is the dual member of some complementarity pair
  std::vector<uint8_t> is_dual;
  int64_t generation = 0;
  void build(const HighsMipSolverData& mipdata);

  HighsRelaxedStat<int64_t> evals_, inc_skipped_, yield_skipped_, probes_,
      infeasible_, tier1_, witnessed_, deep_evals_, deep_, deep_infeasible_,
      pins_, pins_debugsol_active_, prunes_, cascade_;
  HighsRelaxedStat<double> time_;
  void report() const;
};

// Per-HighsSearch state: the incremental skip, the yield gate and the deep
// gate, all judged on THIS search's probes and node LPs.
struct HighsLambdaProbeWorker {
  int64_t generation = -1;
  // stack size and last stack entry when the last complete probe ended;
  // last_pos = -1 when it pinned (the node is re-evaluated and re-probed)
  HighsInt last_pos = -1;
  HighsDomainChange last_chg;
  double time = 0.0;  // this search's probe time
  int64_t evals = 0;
  // The yield gate and the deep gate both keep measuring on every
  // kExplore-th evaluation while they are closed.
  static constexpr int64_t kExplore = 16;

  // Yield gate: the decayed probes and pins of the whole probe.  Once
  // kYieldWarmup probes are in, pins per probe are below kYieldMin and the
  // probe has cost at least kYieldShare of the wall, only the exploring
  // evaluations are probed.  In the phase-2 sweep every instance with
  // pins/probe < 0.01 had wall >= 1.0; the OR time-limit instances spent
  // 33-54 % of the wall on probes that pinned nothing.  The share test
  // leaves a cheap probe alone (ic97_potential: yield 0.0018, probe 1.6 %
  // of the wall, wall 0.78).  2000 probes of warmup gated interKP-300-2-1
  // before its first pins (nodes 1.12x); 20000 still bites within seconds
  // on the zero-pin OR instances, which make millions of probes.
  double probe_n = 0.0, pin_n = 0.0;
  static constexpr double kYieldDecay = 0.999, kYieldWarmup = 20000,
                          kYieldMin = 0.01, kYieldShare = 0.05;
  bool yieldGated(double wall) const {
    return time > kYieldShare * wall && probe_n >= kYieldWarmup &&
           pin_n < kYieldMin * probe_n;
  }

  // Deep gate, decided per probe by TIME: the decayed seconds the deep
  // continuations cost against their refutations, in units of this
  // search's mean node-LP solve (the first solve of each evaluation, fed by
  // HighsSearch; the re-solves after a pin round are left out).  Deep
  // probing stays on while one refutation costs at most kDeepLpsPerHit node
  // LPs, after kDeepWarmupLps node LPs' worth of evidence; an exploring
  // evaluation spends up to kDeepExploreLps node LPs to keep measuring.
  // Neither a probe count nor pushed changes separates the families: a
  // deep refutation costs ~1 node LP on OR10x100 / OR5x250 and is worth it
  // (shallow only: nodes 1.87x), while on interKP the deep tier was 64 % of
  // the probe time and refuted 1 in 19300 probes.  kDeepLpsPerHit = 8 and
  // the 0.9998 decay (window ~5000 deep probes) are the Mac dev-set tuning
  // (12 instances x 3 seeds): with 4 LPs and 0.999, a refutation-free
  // stretch of a few hundred deep probes switched OR5x250 off (deep
  // refutations 1432 -> 1360, nodes 1.14x).
  double deep_time = 0.0, deep_hits = 0.0;
  double lp_time = 0.0;
  int64_t lp_calls = 0;
  static constexpr double kDeepDecay = 0.9998, kDeepWarmupLps = 50.0,
                          kDeepLpsPerHit = 8.0, kDeepExploreLps = 1.0;
  double meanLpTime() const {
    return lp_calls > 0 ? lp_time / (double)lp_calls : 0.0;
  }
  bool deepWanted() const {
    const double lp = meanLpTime();
    if (lp <= 0.0) return true;
    return deep_time < kDeepWarmupLps * lp ||
           deep_hits * kDeepLpsPerHit * lp >= deep_time;
  }
  void recordDeep(double secs, bool refuted) {
    deep_time = kDeepDecay * deep_time + secs;
    deep_hits = kDeepDecay * deep_hits + (refuted ? 1.0 : 0.0);
  }

  // set by a pin round: the next evaluateNode call is the node's
  // re-evaluation
  bool reeval_pending = false;
};

// Probe the node in `localdom` (LP point `sol`, node start position
// `node_pos` on the domain-change stack).  Returns the number of pins
// applied; the probes' own bound changes are undone.  The caller re-evaluates
// the node on a pin and prunes it when a pin left the domain infeasible.
HighsInt lambdaProbeNode(HighsMipSolverData& mipdata,
                         HighsLambdaProbeWorker& worker, HighsDomain& localdom,
                         const std::vector<double>& sol, HighsInt node_pos);

#endif
