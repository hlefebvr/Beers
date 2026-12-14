/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipSolverData written for Beers: the complementarity root
// probe (the probe pass, its order, seed LP and stall limit, the proofs it
// propagates) and the reduced-cost tightening of pair sides, with the probe's
// constants, its side-thread guard and its diagnostics.  The forked
// beers/forked/mip/HighsMipSolverData.cpp keeps the upstream members.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>

#include "../extern/pdqsort/pdqsort.h"
#include "beers/util/det_effort.hpp"
#include "beers/mip/root_primal.hpp"
#include "beers/util/env_flag.hpp"
#include "beers/util/log_layout.hpp"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/mip/ComplementarityBranching.h"
#include "beers/mip/HeuristicCandidate.h"
#include "beers/mip/MipHeuristicHook.h"
#include "beers/mip/SdRootAggregate.h"
#include "beers/util/MemoryProbe.h"
#include "lp_data/HighsModelUtils.h"
#include "mip/CutSafety.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsRedcostFixing.h"
#include "mip/MipTimer.h"
#include "parallel/HighsParallel.h"
#include "presolve/HPresolve.h"
#include "util/HighsIntegers.h"

using namespace beers::mip;

thread_local bool tl_probe_side_thread = false;
static std::atomic<int64_t> g_probe_side_thread_hits{0};

void probeSideThreadHit(const char* what) {
  g_probe_side_thread_hits.fetch_add(1, std::memory_order_relaxed);
  static std::atomic<int> printed{0};
  if (std::getenv("BEERS_PROBE_TRACE") != nullptr &&
      printed.fetch_add(1, std::memory_order_relaxed) < 8)
    fprintf(stderr, "[probe-par] shared state touched on a side thread: %s\n",
            what);
  assert(!"shared MIP state touched from a parallel root-probe side thread");
}

int64_t probeSideThreadHits() {
  return g_probe_side_thread_hits.load(std::memory_order_relaxed);
}

namespace {
// LEVERAGE-PROMOTED BRANCHING (see the promotion block at the end of
// complementarityRootProbe): at most this many pairs are promoted.  The
// option bilevel_leverage_branching=off turns the feature off entirely (and
// with it the per-pair min(zA,zB) harvest).
constexpr size_t kLeverageMax = 8;
double complLeverageFrac() {
  static const double v = [] {
    // 0.3, not 0.1: measured on the full curated sweep (leverage-300).  A pair
    // that only just clears the gate is not a leverage pair, it is noise, and
    // branching on it costs a worse tree.  The separation is wide and was
    // measured per instance -- the harmful lseu-0.900000 pair drops out between
    // 0.1 and 0.2, while both useful pairs (mushroom-best, neos-2978193-inde)
    // survive to 0.5 and only drop between 0.5 and 0.8.  Anything in [0.2, 0.5]
    // keeps every win and sheds the loss; 0.3 is the midpoint.
    return beers::util::beers_env_number("BEERS_BRANCH_LEVERAGE_FRAC",
                                                 0.3);
  }();
  return v;
}
// Backstop on the propagation sweep's eval count.  Not a knob: the work and
// stall budgets always fire first, so this has never bound in practice.
constexpr int kPropsweepEvals = 50000;
// Pre-sniff length: the top (largest-value) pairs evaluated on a copy before
// the main ascending scan.  Formerly an environment setting; only the
// default was used.
constexpr size_t kPresniffLen = 4;
// Per-solve iteration cap of the pre-sniff copy (see its use site).
constexpr HighsInt kPresniffIterLimit = 1000;
// Parameters of the probe pass that were knobs but were never varied in any
// recorded run (2026-09-17 cleanup; each keeps its measurement in
// docs/compl_probe.md).  Per-eval propagation is the adaptive policy (warm-up
// of 50 evals, kept only if it refuted something) and the decision cascade
// propagates every 8th decision -- both were environment settings, whose
// non-default modes measured worse or never ran.  Cost perturbation
// stays ON for probe LPs: it is load-bearing for the objective-bound bailout
// (formerly switchable).  The per-side explore-then-commit stall is
// unconditional (formerly switchable); the improving-solution bound and the
// dual proofs are always harvested (formerly switchable).
// diagnostic (BEERS_LP_PROBE_LOG=<path>): the probe LP census -- one
// PROBELP line per LP solve of a probe pass (warm base solve, forced side,
// base re-solve, pre-sniff copy), one PROBEPASS line per pass and one
// PROBEDEC line with the pass's decided sides.  nullptr when off.
static FILE* probeCensusFile() {
  static FILE* f = [] {
    const char* path = std::getenv("BEERS_LP_PROBE_LOG");
    return path ? std::fopen(path, "w") : nullptr;
  }();
  return f;
}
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
// Per-solve simplex iteration cap of EVERY probe LP (serial, parallel
// workers); the best of five measured values.
constexpr int kProbeIterLimit = 200;
// Work budget of the propagation-only sweep over ALL pairs that runs before
// any LP work (classic probing), in HighsDomain::getPropWork units,
// deterministic (~2-7 s of sweep at the 70-240 M units/s calibrated
// 2026-09-14).  Its per-eval cost is propagation, which the LP-tick effort
// meter does not see: neos-4722843-widden spent 111 s on 50k evals at 2 ms
// each for 162 fixings.  (A first cut used wall-clock seconds; that made the
// sweep's decision set load-dependent and was withdrawn.)  The sweep is also
// bounded by kPropsweepEvals (never binds) and the kPropsweepStall yield
// stall.
constexpr double kPropsweepWork = 5e8;
// Every pass sweeps (formerly switchable) and runs reduced-cost fixing
// from the duals of every new base optimum (the decided side's own solve),
// not only the root's; both are part of the measured probe configuration.
// Snapshot of the probe's remaining environment setting (diagnostics only),
// latched per process on first use.
struct ProbeEnvConfig {
  bool trace;          // BEERS_PROBE_TRACE: probe tracing/time-split diagnostics
  // max(10 x kProbeIterLimit, 1000): the per-solve iteration cap of the
  // engine route's base re-solve (rebase).  A capped-out re-solve keeps
  // its end state as the checkpoint and continues at the next LP-backed
  // eval, so its work accumulates instead of being redone from the old
  // checkpoint (with every re-solve capped the sides start from a state
  // hundreds of decisions behind, cap out too, and the fixings are lost).
  int rebase_cap;
  // Iteration bound of an idle re-solve of the value gate
  // (kProbeValueGate; 0: no pivot).
  int value_idle_it = 0;
};
const ProbeEnvConfig& probeEnv() {
  static const ProbeEnvConfig cfg = [] {
    ProbeEnvConfig c;
    c.trace = std::getenv("BEERS_PROBE_TRACE") != nullptr;
    c.rebase_cap = std::max(10 * kProbeIterLimit, 1000);
    return c;
  }();
  return cfg;
}
}  // namespace

// The option bilevel_reduced_cost_tightening is a bit mask: 1 = at the root
// (the root replay of global bound changes and the root probe's reduced-cost
// fixing), 2 = node-level tightening (local domain).  Default 3; 0 turns the
// feature off.
static bool complRedcostLog() {
  static const bool v = [] {
    const char* p = std::getenv("BEERS_COMPL_REDCOST_LOG");
    return p && std::atoi(p) != 0;
  }();
  return v;
}

HighsInt HighsMipSolverData::complementarityRedcostTighten(
    const std::vector<double>& redcost, const std::vector<double>& value,
    const std::vector<double>& lower, double lpobj, HighsDomain& dom) {
  // For a dual-feasible LP with objective z and reduced costs d, every
  // solution x within the bounds the LP was solved over satisfies
  //   obj(x) >= z + sum_{d_j > 0} d_j (x_j - v_j),
  // so with a cutoff z* any improving solution obeys, per column with
  // d_j > 0,
  //   x_j <= v_j + (z* - z) / d_j.
  // The reference point v_j is the LP value: for nonbasic-at-lower
  // columns it equals lb_j, but computeBasicDegenerateDuals also
  // produces reduced costs for BASIC columns, whose valid bound is
  // anchored at their (possibly large) LP value -- using lb_j there
  // would be an unsound cut.  v_j is clamped from below by lb_j since
  // the LP value can dip below the bound when the solve ended
  // kUnscaledPrimalInfeasible.
  // For complementarity pair members -- continuous, lower bound 0,
  // typically without finite upper bounds -- this creates the finite
  // dual bounds that complementarity propagation needs, and decides
  // pairs outright when the bound collapses to (tolerance) zero.
  // Negative reduced costs would analogously raise lower bounds off a
  // finite upper bound, but pair members rarely have one; left out.
  if (dom.infeasible()) return 0;
  if (upper_limit == kHighsInf) return 0;
  const HighsLp* model = mipsolver.model_;
  if (model->bilevel_.pairs.empty() &&
      model->bilevel_.row_pairs.empty())
    return 0;
  const double gap = upper_limit - lpobj;
  if (!(gap > 0) || gap >= kHighsInf) return 0;
  const double tolerance = std::max(10 * feastol, epsilon * gap);
  const HighsInt num_col = mipsolver.numCol();
  if ((HighsInt)redcost.size() < num_col ||
      (HighsInt)value.size() < num_col || (HighsInt)lower.size() < num_col)
    return 0;
  HighsInt num_changes = 0;
  auto tightenCol = [&](HighsInt col) {
    if (dom.infeasible()) return;
    if (col < 0 || col >= num_col) return;
    const double d = redcost[col];
    if (d <= tolerance) return;
    const double lb = lower[col];
    if (lb == -kHighsInf) return;
    const double base = std::max(value[col], lb);
    if (base >= kHighsInf) return;
    const double oldub = dom.col_upper_[col];
    const double newub = base + gap / d;
    // Strength filter.  Finite bounds are not free: every finite upper
    // bound makes all subsequent domain propagation more expensive
    // (dense row-activity updates), so a weak infinite -> finite flip
    // (newub = lb + gap/d with small d) can cost far more than it
    // prunes.  Accept a tightening only when it does real work:
    //  - it decides the member (newub ~ lb, forcing the column to its
    //    bound and thereby settling the pair), or
    //  - it clearly cuts an already-finite bound.
    // Accepting weak flips too was measured: about 10 ms per node for no
    // pruning.  A newub below dom's current lower bound is applied as-is;
    // the domain flags the infeasibility.
    const bool decides = newub <= lb + feastol;
    const bool tightens =
        oldub >= kHighsInf
            ? decides
            : newub < oldub - feastol * std::max(1.0, std::fabs(oldub));
    if (!tightens) return;
    dom.changeBound(HighsBoundType::kUpper, col, newub,
                    HighsDomain::Reason::unspecified());
    ++num_changes;
  };
  for (const auto& pair : model->bilevel_.pairs) {
    tightenCol(pair.first);
    tightenCol(pair.second);
    if (dom.infeasible()) break;
  }
  if (!dom.infeasible())
    for (const auto& pair : model->bilevel_.row_pairs) {
      tightenCol(pair.second);
      if (dom.infeasible()) break;
    }
  return num_changes;
}

HighsInt HighsMipSolverData::complementarityRedcostTighten(
    HighsLpRelaxation& lprelax, HighsDomain& dom) {
  if (!(mipsolver.options_mip_->bilevel_reduced_cost_tightening & 2))
    return 0;
  if (!lprelax.unscaledDualFeasible(lprelax.getStatus())) return 0;
  const HighsLpRelaxation::Solution sol = lprelax.getSolution();
  if (!sol.dual_valid || !sol.value_valid) return 0;
  HighsInt num_changes = complementarityRedcostTighten(
      sol.col_dual, sol.col_value, dom.col_lower_, lprelax.getObjective(),
      dom);
  if (num_changes && complRedcostLog())
    printf("[compl-redcost] node: %d tightenings (gap=%g%s)\n",
           (int)num_changes, upper_limit - lprelax.getObjective(),
           dom.infeasible() ? ", infeasible" : "");
  return num_changes;
}

void HighsMipSolverData::complementarityAddRootRedcost(
    HighsLpRelaxation& lprelax) {
  const HighsLp* model = mipsolver.model_;
  if (model->bilevel_.pairs.empty() &&
      model->bilevel_.row_pairs.empty())
    return;
  const HighsLpRelaxation::Solution sol = lprelax.getSolution();
  if (!sol.dual_valid || !sol.value_valid) return;
  // Latest root LP wins: each successive root LP carries more cuts,
  // hence the tightest objective and the smallest gap at replay time
  complrootredcost = sol.col_dual;
  complrootvalue = sol.col_value;
  complrootlower = getDomain().col_lower_;
  complrootlpobj = lprelax.getObjective();
  if (complRedcostLog()) {
    double maxd = 0.0;
    const HighsInt num_col = mipsolver.numCol();
    auto upd = [&](HighsInt c) {
      if (c >= 0 && c < num_col) maxd = std::max(maxd, sol.col_dual[c]);
    };
    for (const auto& pair : model->bilevel_.pairs) {
      upd(pair.first);
      upd(pair.second);
    }
    for (const auto& pair : model->bilevel_.row_pairs) upd(pair.second);
    printf("[compl-redcost] root snapshot: obj=%g max pair redcost=%g\n",
           complrootlpobj, maxd);
  }
}

// The root probe (option bilevel_root_probing) probes the column pairs (the
// column loop, its pre-sniff, its fallback and its share of the propagation
// sweep) and the row pins, LP-backed.  Its former bit mask selected subsets
// of these; they were parameterizations of the one feature and are gone.
// Passes run only while the tree is empty (the mid-search bits 3/4 and the
// background side-probe were removed 2026-09-29, measured neutral).
// (measurements: docs/compl_probe.md)

void HighsMipSolverData::complementarityProbeSeedLp(
    HighsLpRelaxation& lprelax) {
  if (!mipsolver.options_mip_->bilevel_root_probing) return;
  const HighsLp* model = mipsolver.model_;
  if (model->bilevel_.pairs.empty() &&
      model->bilevel_.row_pairs.empty())
    return;
  // Refresh the seed on every root LP until the first probe consumed it,
  // so the probe LP carries the latest root cuts; keep it stable after.
  if (compl_probe_.lp && compl_probe_.last_upper_limit != kHighsInf) return;
  compl_probe_.lp =
      std::unique_ptr<HighsLpRelaxation>(new HighsLpRelaxation(lprelax));
  // The copy constructor does not propagate the profiling pointer to the
  // inner LP solver; HiGHS 1.15's solveLp dereferences it unconditionally,
  // so it must be re-attached on every copied relaxation (matches the
  // setProfiling calls upstream makes for feasibilityPump/shifting copies).
  compl_probe_.lp->setProfiling(mipsolver.profiling_);
  // Per-solve simplex iteration cap of the probe LP (a limited-out solve
  // returns no bound: kError -> z=-inf, no decision); kProbeIterLimit
  // replaces the historical 1000.
  compl_probe_.lp->setIterationLimit(kProbeIterLimit);
  if (probeEnv().trace)
    fprintf(stderr, "[probe] per-solve iteration limit %d\n",
            kProbeIterLimit);
  // A probe re-solve that limits out must return "no valid bound" (kError ->
  // z=-inf, no decision), NOT enter run()'s IPM / from-scratch-presolve
  // recovery: that recovery costs orders of magnitude more than the probe LP
  // and replaces the warm basis wholesale.
  compl_probe_.lp->setNoRecoveryResolve();
  // Its solves may run on the engine (the probe route), the first
  // one from the basis the copy inherited.
  compl_probe_.lp->setBeersLpProbeContext(true);
  // Cost perturbation stays ON for probe LPs -- it is LOAD-BEARING, not just
  // anti-cycling: the PERTURBED dual objective crossing the cutoff triggers
  // the objective-bound bailout (confirmed by the exact Lagrangian check).
  // (measurements: docs/compl_probe.md; the perturbation used to have an
  // off switch)
  if (probeEnv().trace)
    fprintf(stderr,
            "[probe] seed complprobelp: lp_rows=%d model_rows=%d cuts_in_pool=%d "
            "cuts_in_lp=%d cuts_available(not-in-lp)=%d\n",
            (int)compl_probe_.lp->numRows(),
            (int)mipsolver.model_->num_row_, (int)getCutPool().getNumCuts(),
            (int)(getCutPool().getNumCuts() - getCutPool().getNumAvailableCuts()),
            (int)getCutPool().getNumAvailableCuts());
}

// Apply the root reduced-cost caps to `dom` under `cutoff`. Shared by the serial
// root probe (complementarityRootProbe) and the parallel pass's workers so they
// cascade identically (the caps are what make refutations appear -- without
// them the probe finds ~nothing). Reads only root snapshots, so it is safe to
// call from a worker thread.
void HighsMipSolverData::applyRootRedcostCaps(HighsDomain& dom, double cutoff) {
  const HighsLp* model = mipsolver.model_;
  const auto& pairs = model->bilevel_.pairs;
  const auto& row_pairs = model->bilevel_.row_pairs;
  const HighsInt num_col = mipsolver.numCol();
  if (dom.infeasible() || (HighsInt)complrootredcost.size() < num_col ||
      (HighsInt)complrootvalue.size() < num_col ||
      (HighsInt)complrootlower.size() < num_col)
    return;
  const double gap = cutoff - complrootlpobj;
  if (!(gap > 0 && gap < kHighsInf)) return;
  const double tolerance = std::max(10 * feastol, epsilon * gap);
  auto capCol = [&](HighsInt col) {
    if (dom.infeasible() || col < 0 || col >= num_col) return;
    const double d = complrootredcost[col];
    if (d <= tolerance) return;
    const double base = std::max(complrootvalue[col], complrootlower[col]);
    if (base >= kHighsInf) return;
    const double newub = base + gap / d;
    const double oldub = dom.col_upper_[col];
    if (newub >= oldub - feastol * std::max(1.0, std::fabs(oldub))) return;
    dom.changeBound({newub, col, HighsBoundType::kUpper},
                    HighsDomain::Reason::unspecified());
  };
  for (const auto& pair : pairs) {
    capCol(pair.first);
    capCol(pair.second);
  }
  for (const auto& pair : row_pairs) capCol(pair.second);
  if (!dom.infeasible()) dom.propagate();
}

// One-shot FBBT of a harvested probe dual proof (sum vals*x <= rhs, valid
// for every improving solution) against the global domain. Standard single-
// row activity argument with the 0/1-infinite-contributor cases; the same
// strength filter as complementarityRedcostTighten (weak infinite->finite
// flips cost more dense propagation than they prune, so accept them only
// when they decide the column). Main thread only. minact stays valid across
// applied changes: a>0 terms tighten uppers but contribute lowers, a<0
// vice versa.
HighsInt HighsMipSolverData::applyProbeProofFBBT(const ProbeProof& proof) {
  HighsDomain& dom = getDomain();
  if (dom.infeasible()) return 0;
  const HighsInt num_col = mipsolver.numCol();
  const size_t len = proof.inds.size();
  HighsCDouble minact = 0.0;
  HighsInt num_inf = 0;
  for (size_t k = 0; k < len; ++k) {
    const HighsInt col = proof.inds[k];
    if (col < 0 || col >= num_col) return 0;  // stale proof: never apply
    const double a = proof.vals[k];
    const double b = a > 0 ? dom.col_lower_[col] : dom.col_upper_[col];
    if (b == -kHighsInf || b == kHighsInf) {
      if (++num_inf > 1) return 0;  // no finite residual for any column
    } else {
      minact += a * b;
    }
  }
  HighsInt num_changes = 0;
  for (size_t k = 0; k < len; ++k) {
    if (dom.infeasible()) break;
    const HighsInt col = proof.inds[k];
    const double a = proof.vals[k];
    const double b = a > 0 ? dom.col_lower_[col] : dom.col_upper_[col];
    const bool contributes_inf = (b == -kHighsInf || b == kHighsInf);
    // With one infinite contributor only that column has a finite residual.
    if (num_inf == 1 && !contributes_inf) continue;
    HighsCDouble residual = HighsCDouble(proof.rhs) - minact;
    if (!contributes_inf) residual += a * b;  // remove own contribution
    const double newb = double(residual) / a;
    if (a > 0) {
      const double oldub = dom.col_upper_[col];
      const bool decides = newb <= dom.col_lower_[col] + feastol;
      const bool tightens =
          oldub >= kHighsInf
              ? decides
              : newb < oldub - feastol * std::max(1.0, std::fabs(oldub));
      if (!tightens) continue;
      dom.changeBound({newb, col, HighsBoundType::kUpper},
                      HighsDomain::Reason::unspecified());
    } else {
      const double oldlb = dom.col_lower_[col];
      const bool decides = newb >= dom.col_upper_[col] - feastol;
      const bool tightens =
          oldlb <= -kHighsInf
              ? decides
              : newb > oldlb + feastol * std::max(1.0, std::fabs(oldlb));
      if (!tightens) continue;
      dom.changeBound({newb, col, HighsBoundType::kLower},
                      HighsDomain::Reason::unspecified());
    }
    ++num_changes;
  }
  return num_changes;
}

// Column-pair scan order: largest |root-LP value| first (stable), falling back
// to index order when the root snapshot is not yet available. See the header.
std::vector<size_t> HighsMipSolverData::complementarityProbeOrder() const {
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const HighsInt num_col = mipsolver.numCol();
  std::vector<size_t> order(pairs.size());
  for (size_t i = 0; i < pairs.size(); ++i) order[i] = i;
  if ((HighsInt)complrootvalue.size() < num_col) return order;
  auto prio = [&](size_t k) -> double {
    auto v = [&](HighsInt c) {
      return (c >= 0 && c < num_col) ? std::fabs(complrootvalue[c]) : 0.0;
    };
    // s side ranked by |residual from its reference bound|, not |value|
    // (they coincide for the historic lower-side-at-zero pairs)
    const HighsInt s = pairs[k].first;
    const double s_res =
        (s >= 0 && s < num_col)
            ? std::fabs(pairs[k].at_upper
                            ? pairs[k].bound_val - complrootvalue[s]
                            : complrootvalue[s] - pairs[k].bound_val)
            : 0.0;
    return std::max(s_res, v(pairs[k].second));
  };
  // Ascending |value| order.  The historical largest-first order put the
  // refuting pairs LAST on the xu / bmilplib / interKP families (half the
  // fixings only after 76-97 % of the pass effort).  Scan-order experiments
  // 1-11 were measured and dropped; their yield curves are in
  // docs/compl_probe.md.
  std::stable_sort(order.begin(), order.end(),
                   [&](size_t a, size_t b) { return prio(a) < prio(b); });
  return order;
}

// THE one complementarity probe pass, shared by the serial root probe and the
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
// Returns true iff root closure was proved.
bool HighsMipSolverData::probePass(HighsDomain& dom, HighsLpRelaxation* lp,
                                   double cutoff,
                                   const std::vector<size_t>& order,
                                   size_t stall_limit, std::atomic<bool>& cancel,
                                   std::vector<HighsDomainChange>& out,
                                   const ProbePassConfig& config,
                                   const ProbePassOutputs& outputs) {
  // Unpack the knob/sink blocks (names preserved from the historical flat
  // parameter list; per-field semantics documented on the structs in the
  // header).
  const bool seed_pseudocost = config.seed_pseudocost;
  const bool do_row_pairs = config.do_row_pairs;
  const std::vector<size_t>* const row_order = config.row_order;
  const double deadline = config.deadline;
  double* const improving_lb = outputs.improving_lb;
  std::vector<ProbeProof>* const proofs = outputs.proofs;
  std::vector<double>* const pair_minz = outputs.pair_minz;
  ProbeShare* const share = outputs.share;
  if (probeEnv().trace)
    fprintf(stderr,
            "[probe-enter] %zu of %zu column pairs, %zu of %zu row pairs%s\n",
            order.size(), mipsolver.model_->bilevel_.pairs.size(),
            row_order ? row_order->size()
                      : mipsolver.model_->bilevel_.row_pairs.size(),
            mipsolver.model_->bilevel_.row_pairs.size(),
            share ? " (parallel worker)" : "");
  // Wall-clock stop for the pass (see the header comment): checked at the
  // same granularity as `cancel`, i.e. between forced-LP evaluations.  In a
  // sub-MIP that the asynchronous tree runs inline (a guessed-cutoff call),
  // the tree's stop flag ends the pass as well: the pass is where such a
  // call spends its root (on mod010 about 1.8 s of a call), and no limit
  // check of the sub-MIP runs inside it.  The main MIP has no stop flag.
  auto pastDeadline = [&]() {
    return (deadline < kHighsInf && mipsolver.timer_.read() >= deadline) ||
           (mipsolver.tree_stop &&
            mipsolver.tree_stop->load(std::memory_order_relaxed));
  };
  // Cap on harvested dual proofs per pass (memory bound for the bg queue;
  // each proof is one FBBT row on the main thread, so the cap is generous).
  constexpr size_t kProbeProofCap = 256;
  const HighsLp* model = mipsolver.model_;
  const auto& pairs = model->bilevel_.pairs;
  const auto& row_pairs = model->bilevel_.row_pairs;
  const HighsInt num_col = mipsolver.numCol();
  if ((pairs.empty() && row_pairs.empty()) || cutoff == kHighsInf) return false;
  dom.propagate();
  if (dom.infeasible()) return true;
  applyRootRedcostCaps(dom, cutoff);
  if (dom.infeasible()) return true;
  const bool use_lp = lp != nullptr;
  HighsLpRelaxation::Status warm_status = HighsLpRelaxation::Status::kNotSet;
  FILE* const census = probeCensusFile();
  static std::atomic<int> census_pass_seq{0};
  const int census_pass = census ? ++census_pass_seq : 0;
  const double census_pass_t0 = census ? mipsolver.timer_.read() : 0.0;
  size_t census_solves = 0;
  int64_t census_iters = 0;
  double census_lp_s = 0.0;
  double census_e0 = 0.0;  // effort() at the start of the solve being logged
  // Position of the solve in the pass (eval count, scan phase, loop
  // 0 column / 1 row, side 'A' / 'B') and the pass's LP effort so far.
  size_t census_ev = 0;
  int census_ph = 0, census_loop = -1;
  char census_side = '-';
  double census_pass_e0 = (census && lp) ? lp->effort() : 0.0;
  // One PROBELP line: kind, HighsLpRelaxation status, LP status, iterations,
  // wall, the bound it gave (z), refuted, dual proof harvested, engine
  // outcome (0 native, 1 engine, -1 declined, 2 routed but not shaped).
  // Sides continued from the previous capped state (beersLpProbeRestore).
  size_t chained_sides = 0;
  auto censusSolve = [&](HighsLpRelaxation* l, const char* kind,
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
  };
  if (use_lp) {
    lp->setObjectiveLimit(cutoff);
    const int64_t census_it0 = lp->getNumLpIterations();
    const auto census_t0 = std::chrono::steady_clock::now();
    census_e0 = lp->effort();
    HighsLpRelaxation::Status wst =
        lp->resolveLp(&dom);  // warm the LP against the capped base domain
    warm_status = wst;
    if (census)
      censusSolve(lp, "warm", wst, lp->getNumLpIterations() - census_it0,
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
  bool proved = false;
  size_t dbg_scanned = 0, dbg_prop = 0, dbg_lpref = 0;
  double dbg_minobj = kHighsInf, dbg_maxobj = -kHighsInf;
  // Futility-gate effort meter (used by futileAbort below). Deterministic by
  // default: elapsed effort is denominated in the probe LP's synthetic ticks
  // converted at det_ticks_per_sec(), so the abort point is a fixed amount of
  // WORK (BEERS_DETERMINISTIC=0 restores wall clock).  Default 30
  // effort-seconds, set by calibration 2026-08-06.
  // (calibration + neos futility analysis: docs/compl_probe.md)
  const double futility_secs = kProbeFutilitySecs;
  const bool futility_det = ::beers::core::det_effort();
  const double futility_effort0 =
      !use_lp ? 0.0
      : futility_det ? lp->effort()
                     : mipsolver.timer_.read();
  auto futilityElapsed = [&]() -> double {
    if (!use_lp) return 0.0;
    return futility_det ? (lp->effort() -
                           futility_effort0) /
                              ::beers::core::det_ticks_per_sec()
                        : mipsolver.timer_.read() - futility_effort0;
  };
  // Clock of the two effort gates (futility, dead tail): the meter above
  // minus the re-optimisation that applying PEER decisions forces on this
  // worker's LP.  The gates' thresholds were tuned on the serial pass, which
  // re-optimises only after its own decisions; a parallel worker also absorbs
  // every peer's, so on the raw meter its futile stretches cost several times
  // the serial effort and the gates fired mid-slice (xu1000, 4 workers: three
  // workers stopped after one decision each).  The first LP solve after a
  // drain that applied a peer decision is charged to the drain, not to the
  // gates.  A serial pass never drains, so there this is the meter itself.
  double gate_excluded_effort = 0.0;
  bool gate_drain_pending = false;
  auto gateElapsed = [&]() -> double {
    return futilityElapsed() - gate_excluded_effort;
  };
  // Pass-level wall split (BEERS_PROBE_TRACE): where the probe time actually
  // goes -- forced-domain propagation vs LP solves vs everything else.
  const bool trace_time = probeEnv().trace;
  double dbg_t_prop = 0.0, dbg_t_lp = 0.0;
  // Decomposition of the non-LP pass wall (measured 53% on xu800/xu1000):
  // force changeBound, backtrack+flushDomain, decision cascades.
  double dbg_t_chg = 0.0, dbg_t_back = 0.0, dbg_t_dec = 0.0;
  const double dbg_pass_t0 = trace_time ? mipsolver.timer_.read() : 0.0;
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
  struct YieldPt {
    size_t eval;
    double effort, lpwall;
  };
  std::vector<YieldPt> dbg_yield;
  // Base objective bookkeeping and the per-eval LP-result scratch.
  double base_lb = (use_lp && lp->unscaledDualFeasible(warm_status))
                       ? lp->getObjective()
                       : -kHighsInf;
  bool last_eval_extra_changes = false;  // propagation tightened beyond the force
  double cur_base_obj = base_lb > -kHighsInf ? base_lb : complrootlpobj;
  bool last_ran_lp = false;              // the last evalSide actually solved the LP
  bool force_eval_prop = false;          // pre-sniff / prop sweep: propagate every eval
  bool in_presniff = false;              // pre-sniff in progress
  // The probe's own reduced-cost fixing belongs to the root part (bit 1) of
  // bilevel_reduced_cost_tightening: with 0 or 2 neither the root replay
  // nor this fixing runs.
  const bool redcost_on =
      use_lp && (mipsolver.options_mip_->bilevel_reduced_cost_tightening & 1);
  size_t redcost_fixes = 0, sweep_decisions = 0, sweep_evals = 0;
  int64_t last_lp_iters = 0;             // simplex iterations of that solve (0 if none)
  bool last_lp_genuine = false;          // see lpGenuineOptimal
  auto lpGenuineOptimal = [&](HighsLpRelaxation::Status st) -> bool {
    if (st != HighsLpRelaxation::Status::kOptimal) return false;
    LpSolveResult info;
    return lp->currentSolveState(info) &&
           info.max_primal_infeasibility <= feastol &&
           info.max_dual_infeasibility <= feastol;
  };
  const bool warm_genuine = use_lp && lpGenuineOptimal(warm_status);
  HighsLpRelaxation::Status last_lp_status = HighsLpRelaxation::Status::kNotSet;
  // --- Effort-aware dead-tail abort (kProbeTailMin / kProbeTailFrac, experiment
  // 2026-09-11).  The yield-stall counts MISSES and is blind to what a miss
  // costs: on nw04-0.100000 the 4 fixings land in the first ~20 evals and
  // the 320-miss floor then burns 29 s of 90 ms solves.  This bounds the
  // effort since the last decision (own or peer) by
  // max(_MIN, _FRAC x effort spent up to that decision) in the same
  // deterministic effort units as the futility gate.
  const double tail_min = kProbeTailMin;
  const double tail_frac = kProbeTailFrac;
  const bool tail_on = tail_min > 0.0 && use_lp && config.effort_gates;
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
  const int capout_k = kProbeCapout;
  int capout_run = 0;
  bool lp_off = false;
  size_t capout_pause = 8, capout_resume_at = 0;
  size_t capout_pauses = 0, capout_miss_repauses = 0;
  const double capout_secs = kProbeCapoutSecs;
  double capout_run_effort0 = 0.0;  // effort at the start of the current run
  // The LP holds un-flushed state (the last eval's force, or a decision's
  // bound change) that must reach it before its next solve; only while this
  // is false may a paused eval drop its change lists instead of flushing.
  bool lp_dirty = false;
  // Evaluate one forced side on the base domain and return a VALID lower bound
  // on the objective over {improving solutions with this side forced}: +inf if
  // the side is refuted (propagation-infeasible, LP-infeasible, or a
  // dual-feasible LP bound >= cutoff), the LP objective when dual-feasible and
  // below the cutoff, or -inf when no valid bound is available (LP not
  // dual-feasible / propagation-only mode). Leaves `dom` unchanged -- the force
  // is backtracked. A returned bound >= cutoff means the side is refuted.
  // Rebase (the route's restore policy): decided sides since
  // the engine checkpoint of the pass base; the next LP-backed eval first
  // re-solves the base (from the checkpoint) and checkpoints it again, so
  // forced sides do not replay a growing list of decisions.  The re-solve's effort is kept off the gate
  // clock (it is checkpoint upkeep, not a probe).
  const bool rebase_mode = use_lp && lp->beersLpProbeEnabled();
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
  const bool capout_missrun = rebase_mode;
  size_t dec_since_ckpt = 0;
  // a base re-solve that hit its cap; its end state is the checkpoint
  // and the next LP-backed eval continues it (see ProbeEnvConfig::rebase_cap).
  bool rebase_open = false;
  const int rebase_cap = probeEnv().rebase_cap;
  // Consecutive base re-solves that hit rebase_cap.  At
  // kRebaseCapoutStop the base of this pass is out of the re-solve's reach
  // (native solves no base at all): the re-solves stop for the rest of
  // the pass and the sides restore the last (carried) checkpoint.  A
  // continuation that converges resets the count.
  int rebase_capouts = 0;
  constexpr int kRebaseCapoutStop = 2;
  // Decision-value gate (kProbeValueGate): verdict of the
  // base re-solves since the loops last consumed one (-1 none, 0 idle, 1
  // moved the base), and the tail clock's last decision that moved it.
  const int value_gate = rebase_mode ? kProbeValueGate : 0;
  int rebase_verdict = -1;
  // Informative-batch rule (value_gate bit 4): a batch is idle only if, besides leaving the
  // base LP where it was, its decisions added no bound change through
  // propagation (batch_cascade) and every one of them was an LP refutation
  // (batch_nonlp: a propagation refutation is information by itself).
  // The decision cascade propagates every kProbeDecPropBatch decisions, so
  // the cascade of a decision is known only once that group of decisions
  // has been propagated: the verdict is withheld (its refutations stay
  // pending) until the first base re-solve after the group closes, and
  // judges the whole group (group_lp_idle: every re-solve in it was idle).
  // dec_cascade: the pass total (census).
  const int dec_prop = kProbeDecPropBatch;  // see applyDecision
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
  double value_base_z = base_lb;
  auto evalSide = [&](const HighsDomainChange& force,
                      bool lp_allowed = true) -> double {
    ++dbg_scanned;
    if (census) {
      census_ev = dbg_scanned;
    }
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
        censusSolve(lp, "rebase", st, lp->getNumLpIterations() - census_it0,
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
        const bool lp_idle =
            st == HighsLpRelaxation::Status::kOptimal &&
            lp->getNumLpIterations() - rebase_it0 <=
                (int64_t)probeEnv().value_idle_it &&
            std::fabs(z - value_base_z) <=
                1e-9 * std::max(1.0, std::fabs(z));
        bool idle = lp_idle, verdict = true;
        if (value_gate & 4) {
          group_lp_idle = group_lp_idle && lp_idle;
          verdict = dec_since_prop == 0;  // the group's cascade is known
          if (verdict) {
            const bool informative = batch_cascade > 0 || batch_nonlp;
            if (group_lp_idle && informative) ++value_cascade_batches;
            idle = group_lp_idle && !informative;
            // Once a batch of this pass has moved the base, the pass's
            // decisions are not worthless as a whole: the gate stands down.
            if (idle && value_eff_batches > 0) {
              idle = false;
              ++value_disarmed;
            }
            group_lp_idle = true;
            batch_cascade = 0;
            batch_nonlp = false;
          }
        }
        if (st == HighsLpRelaxation::Status::kOptimal) value_base_z = z;
        if (verdict) {
          rebase_verdict = std::max(rebase_verdict, idle ? 0 : 1);
          ++(idle ? value_idle_batches : value_eff_batches);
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
    // Per-eval propagation of the force is adaptive (the former always/never
    // settings are gone).  Skipping is VALID: the LP solves a weaker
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
          compl_probe_.force0_degradation[force.column] =
              std::max(0.0, o - complrootlpobj);
          // record WHERE the force pinned the column (0 for duals and
          // lower-side members; an upper-side member pins UP at its
          // reference bound), so the seeding computes a signed move
          compl_probe_.force0_target[force.column] = force.boundval;
        }
      } else {
        z = -kHighsInf;  // no valid bound
      }
      if (census)
        censusSolve(lp,
                    in_presniff ? "sniff"
                    : force.isRow
                        ? (force.boundtype == HighsBoundType::kUpper ? "rowU"
                                                                      : "rowL")
                        : (force.boundtype == HighsBoundType::kUpper ? "colU"
                                                                      : "colL"),
                    st, last_lp_iters, census_secs, z,
                    proofs && proofs->size() > census_proofs0);
    } else {
      // LP skipped: aborted direction, or unavailable.  No valid lower bound
      // either way.
      z = -kHighsInf;
    }
    {
      const double tb0 = trace_time ? mipsolver.timer_.read() : 0.0;
      dom.backtrack();
      // While the LP is paused (cap-out fallback) its next solve is many
      // evals away, so the per-eval changeColsBounds round trip (measured
      // 48 % of a propagation-only pass on co-100) can be skipped -- but ONLY
      // when the LP is clean, i.e. holds exactly the base bounds.  With
      // un-flushed state (the last solved eval's force, a decision, a peer
      // drain) the lists are either flushed now or kept for the next flush,
      // never dropped: the first cut cleared them unconditionally, so every
      // retry solved a wrongly restricted LP, and a stall-aborted side
      // (lp_allowed == false) could drop a decision's bound for good.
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
    last_ran_lp = ran_lp;
    if (!ran_lp) last_lp_iters = 0;
    return z;
  };
  // Apply a decided side globally (record it + cascade its propagation). Sets
  // `proved` if the decision makes the domain infeasible (root closure).
  // Decision-cascade propagation runs every kProbeDecPropBatch-th decision
  // (8).  Skipping is VALID
  // (the LP still gets the fixing itself via flushDomain; a weaker domain
  // only weakens later z bounds -- fewer decisions at worst, never wrong
  // ones), it only risks thinning the cascade.
  // (measurements: docs/compl_probe.md)
  auto applyDecision = [&](const HighsDomainChange& side) {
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
  };
  // Cross-worker bus drain (parallel root pass): apply the decisions other
  // workers found since the last drain to this worker's private domain --
  // the cascade coupling across slices. Skips bounds already at least as
  // tight (own pushes come back through the bus). An infeasibility here is
  // a genuine closure proof: the domain holds only cutoff-valid decisions.
  size_t share_cursor = 0;
  std::vector<HighsDomainChange> share_fresh;
  bool seen_peer_decision = false;  // a parallel peer found a fixing
  auto drainShare = [&]() {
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
            dom.col_upper_[d.column] <= d.boundval + feastol)
          continue;
        if (d.boundtype == HighsBoundType::kLower &&
            dom.col_lower_[d.column] >= d.boundval - feastol)
          continue;
      } else {
        if (d.column < 0 || d.column >= (HighsInt)dom.row_upper_.size())
          continue;
        if (d.boundtype == HighsBoundType::kUpper &&
            dom.row_upper_[d.column] <= d.boundval + feastol)
          continue;
        if (d.boundtype == HighsBoundType::kLower &&
            dom.row_lower_[d.column] >= d.boundval - feastol)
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
  };
  // Per-side explore-then-commit (always on): each
  // forced side -- A (dual lambda=0) and B (primal s=0/row active) -- runs an
  // INDEPENDENT yield-stall armed from the FIRST probe; stall_limit
  // consecutive misses aborts that side (fall back to propagation-only), a
  // refutation revives it, both sides aborted breaks the loop.  Skipping only
  // ever forgoes a valid fixing (larger tree), never emits a wrong one, so
  // correctness holds regardless of stall_limit.
  size_t missA_c = 0, missB_c = 0;      // column-loop per-side consecutive misses
  bool abortA_c = false, abortB_c = false;
  // Stall rule (value_gate bit 1): `shadow` counts the side's misses as if its
  // refutations still awaiting a re-solve verdict were misses; an idle
  // verdict makes it the side's miss count, a moving one resets it.
  struct IdleShadow {
    size_t shadow = 0;
    bool pend = false;
    size_t raw = 0;  // trace: the miss count without the gate
  };
  IdleShadow shA_c, shB_c;
  auto updateSide = [&](bool refuted, bool did_lp, size_t& miss, bool& aborted,
                        IdleShadow& sh) {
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
  };
  auto consumeVerdict = [&](size_t& missA, bool& abortA, IdleShadow& shA,
                            size_t& missB, bool& abortB, IdleShadow& shB) {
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
  };
  // Futility gate (kProbeFutilitySecs = 30 effort-seconds): abort a pass
  // that has produced NO decision anywhere -- own, peer, or closure -- after
  // this much effort; once a pass finds any fixing the gate is off (dry-up
  // after productivity is the per-side stall's job).  Like the per-side
  // stall aborts above, stopping only ever forgoes potential fixings, never
  // emits a wrong one.  WALL-based on purpose: objective-quality signals are
  // family-dependent dead ends.
  // (dead-end catalog + measurements: docs/compl_probe.md)
  auto futileAbort = [&](bool report) -> bool {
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
  };
  auto tailAbort = [&](bool report) -> bool {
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
  };
  // The gates as the loops apply them.  Serial pass: stop when this pass's
  // gate trips.  Parallel worker: stop once every worker is idle in this loop
  // (ProbeShare::gate_idle), latched so a worker moving on to its next loop
  // cannot un-trip the count under the others.
  int gate_inv[2] = {-1, -1};  // invocation number of each loop kind
  int gate_kind = -1;          // loop kind this worker is in, -1 = none
  bool gate_idle_self = false;
  auto gateSlot = [&]() {
    return std::min(gate_inv[gate_kind], ProbeShare::kGateSlots - 1);
  };
  auto gatesStop = [&]() -> bool {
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
  };
  // Entry / exit of one loop; a worker past a loop stays idle in it for good.
  auto gateEnter = [&](int kind) {
    gate_kind = kind;
    ++gate_inv[kind];
    gate_idle_self = false;
  };
  auto gateLeave = [&]() {
    if (gate_kind < 0) return;
    if (share && !gate_idle_self)
      share->gate_idle[gate_kind][gateSlot()].fetch_add(
          1, std::memory_order_acq_rel);
    gate_kind = -1;
  };
  struct GateLoopScope {
    std::function<void()> leave;
    ~GateLoopScope() { leave(); }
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
  } gate_pass_scope{share, gate_inv};
  // Witness bookkeeping shared by the column and row loops.  Side A's
  // optimal solution is stashed only when side B will actually solve the LP
  // (otherwise the LP still holds A's solution when the pair is decided).
  std::vector<double> stashA_col, stashA_row, stashA_cdual, stashA_rdual;
  std::vector<LpBasisStatus> stashA_cstat, stashA_rstat;
  double stashA_obj = -kHighsInf;
  bool stashA_genuine = false;
  bool ranA = false, ranB = false, exactA = false, exactB = false;
  int64_t itersA = 0, itersB = 0;
  const bool stash_on = redcost_on;
  auto afterSideA = [&](double zA, bool doB) {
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
  };
  auto afterSideB = [&]() {
    ranB = last_ran_lp;
    itersB = last_lp_iters;
    exactB = !last_eval_extra_changes;
  };
  // --- Option 1: reduced-cost fixing from a genuine optimum of the current
  // base (duals + basis statuses + objective z*).  For an open pair, forcing
  // a nonbasic column away from its bound by distance t costs at least
  // |d| x t, so z* + |d| x t >= cutoff refutes that side without an LP.
  // Valid for any restriction of the LP the duals came from -- the forced
  // LPs are restrictions of it.
  const bool allow_row_pins_rc =
      do_row_pairs &&
      (num_nodes == num_nodes_before_run || config.count_only);
  auto redcostFix = [&](const std::vector<LpBasisStatus>& cst,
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
    auto sideCost = [&](HighsInt j, bool move_up, double target) -> double {
      // cost of moving nonbasic column j from its bound to `target`
      if (move_up && cst[j] == LpBasisStatus::kLower)
        return std::fabs(cdual[j]) * std::max(0.0, target - cval[j]);
      if (!move_up && cst[j] == LpBasisStatus::kUpper)
        return std::fabs(cdual[j]) * std::max(0.0, cval[j] - target);
      return 0.0;
    };
    for (size_t i = 0; i < pairs.size() && !proved && !dom.infeasible(); ++i) {
      const HighsInt sc = pairs[i].first, lam = pairs[i].second;
      if (sc < 0 || sc >= num_col || lam < 0 || lam >= num_col) continue;
      const double bv = pairs[i].bound_val;
      const bool s_pinned = pairs[i].at_upper ? dom.col_lower_[sc] >= bv - feastol
                                              : dom.col_upper_[sc] <= bv + feastol;
      if (s_pinned || dom.col_upper_[lam] <= feastol) continue;
      const double cA = sideCost(lam, /*move_up=*/false, 0.0);       // lambda -> 0
      const double cB = sideCost(sc, pairs[i].at_upper, bv);          // s -> bound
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
      if (dom.col_upper_[lam] <= feastol) continue;
      const double bv = row_pairs[i].bound_val;
      if (row_pairs[i].at_upper ? dom.row_lower_[row] >= bv - feastol
                                : dom.row_upper_[row] <= bv + feastol)
        continue;
      const double cA = sideCost(lam, false, 0.0);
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
  };
  std::vector<LpBasisStatus> live_cstat, live_rstat;
  auto redcostFixFromLp = [&]() {
    if (!redcost_on || !last_lp_genuine) return;
    const auto sol = lp->getSolution();
    lp->getBasisStatuses(live_cstat, live_rstat);
    redcostFix(live_cstat, sol.col_value, sol.col_dual, live_rstat,
               sol.row_value, sol.row_dual, lp->getObjective());
  };
  // After the pair's decision was applied: dom ∩ decided-side is the new
  // base, and the decided side's own optimal solution is its optimum.  `v0`
  // is the change-stack size before the decision.  A witnessed (skipped)
  // decided side leaves the existing witness in place -- it satisfies the
  // decision already and verifyWitness re-checks the cascade.
  auto harvestPairDecision = [&](bool rA, bool rB, size_t v0) {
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
  };
  // Ascending scan with a descending fallback and a pre-sniff (the former
  // scan mode 12).  Its one failure mode (eil33, nursesched: the refuting
  // pairs are the large-value ones and the ascending scan stalls with
  // nothing) is detected AT the stall: if the ascending phase decided fewer
  // than kFallbackFrac (0.02) of the pairs it
  // scanned, the unscanned remainder is rescanned from the large end with
  // fresh counters.
  size_t presniff_decisions = 0;
  // The top pairs (LAST in the ascending `order`) the scan never reached.
  std::vector<char> scanned(order.size(), 0);
  size_t epilogue_pos = order.size();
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
  const double fallback_frac = kFallbackFrac;
  size_t phase1_pairs = 0;  // pairs actually evaluated in the ascending phase
  const double fallback_min_secs = kFallbackMinSecs;
  const double fallback_effort_frac = kFallbackEffortFrac;
  const double fallback_futile_secs = kFallbackFutileSecs;
  size_t fallback_dec0 = 0;
  double fallback_start = 0.0, fallback_budget = kHighsInf;
  int scan_phase = 1;
  size_t phase2_pos = order.size();  // walks down to seq_ii in phase 2
  size_t seq_ii = 0;                 // sequential modes
  auto pickNext = [&](size_t& i) -> bool {
    {
      if (scan_phase == 5) {  // propagation-only sweep over every pair
        if (sweep_pos >= order.size()) return false;
        // Largest values first: warm-start locality is irrelevant without
        // an LP, and the propagation refutations sit at the large end
        // (co-100 in ascending order: 1 decision in 53k evals; in default
        // order 17959).  `order` is ascending in the mode-7 family.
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
  };
  // Each loop owns its tail window (datum = effort at its entry) so a tail
  // abort in one loop cannot pre-empt the other -- on xu / bmilplib_460_5 the
  // row pins are the only refutation source.
  auto openTailWindow = [&]() {
    if (!tail_on) return;
    tail_loop_start = gateElapsed();
    tail_last_dec = std::max(tail_last_dec, tail_loop_start);
  };
  auto columnLoop = [&]() {
  gateEnter(0);
  GateLoopScope gate_scope{gateLeave};
  openTailWindow();
  while (!proved) {
    if (cancel.load(std::memory_order_relaxed) || pastDeadline()) break;
    drainShare();
    if (proved) break;
    // After the drain, so a peer decision published since the last pair
    // disarms the gate before it can fire.
    // The mode-10 epilogue is at most a handful of pairs: exempt from the
    // futility and tail gates (the tail has typically fired already).
    if (scan_phase < 3 && gatesStop()) break;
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
    if (!pickNext(i)) break;
    if (i >= pairs.size()) continue;
    const HighsInt s = pairs[i].first, lam = pairs[i].second;
    if (s < 0 || s >= num_col || lam < 0 || lam >= num_col) continue;
    // The s-side pin moves the column ONTO the pair's reference bound (see
    // ComplementarityPair); skip when the s side is already pinned
    // there or the dual is already zero.  bound_val == 0 with lower side
    // reproduces the historic "col_upper <= feastol" skip exactly.
    const double bv_i = pairs[i].bound_val;
    const HighsDomainChange s_pin{bv_i, s,
                                  pairs[i].at_upper ? HighsBoundType::kLower
                                                    : HighsBoundType::kUpper};
    const bool s_pinned = pairs[i].at_upper
                              ? dom.col_lower_[s] >= bv_i - feastol
                              : dom.col_upper_[s] <= bv_i + feastol;
    if (s_pinned || dom.col_upper_[lam] <= feastol) continue;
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
    afterSideA(zA, doB);
    if (cancel.load(std::memory_order_relaxed) || pastDeadline()) break;
    // Option 5: A refuted -> B is the decision; skip its LP (propagation
    // only, so a propagation closure is still caught).  Not in the sniff.
    census_side = 'B';
    census_ph = scan_phase;
    census_loop = gate_kind;
    const double zB = evalSide(s_pin, doB);
    afterSideB();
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
    // sides produced a finite bound (an aborted / witness-skipped side is
    // -inf and says nothing); a refuted side (+inf) means the pair is being
    // DECIDED right below, not branched on, so it is excluded too.
    if (pair_minz && i < pair_minz->size() && zA > -kHighsInf &&
        zB > -kHighsInf && zA < kHighsInf && zB < kHighsInf) {
      // Expressed in the root frame: the pair's gain over the CURRENT base,
      // added to the root objective, so the root-relative threshold in
      // complementarityRootProbe measures leverage, not base drift.
      const double pairV =
          std::min(zA, zB) - (cur_base_obj - complrootlpobj);
      if (pairV > (*pair_minz)[i]) (*pair_minz)[i] = pairV;
    }
    if (rA && rB) {
      proved = true;
      break;
    }
    const size_t v0 = dom.getDomainChangeStack().size();
    if (rA)
      applyDecision(s_pin);
    else if (rB)
      applyDecision({0.0, lam, HighsBoundType::kUpper});
    if (rA || rB) harvestPairDecision(rA, rB, v0);
    if (proved) break;
    // A side's miss counts whenever its LP was asked (doA / doB).
    consumeVerdict(missA_c, abortA_c, shA_c, missB_c, abortB_c, shB_c);
    updateSide(rA, doA, missA_c, abortA_c, shA_c);
    updateSide(rB, doB, missB_c, abortB_c, shB_c);
    if (abortA_c && abortB_c) break;   // both column-loop sides unproductive
  }
  };  // columnLoop
  auto rowLoop = [&]() {
  gateEnter(1);
  GateLoopScope gate_scope{gateLeave};
  openTailWindow();
  // Row-pin decisions change global ROW bounds and are applied directly to
  // the live domain, so they are only made while the tree is empty (every
  // probe pass runs then; the guard states the invariant), or in a
  // count_only pass, whose row pins stay in the caller's copy of the domain.
  const bool allow_row_pins =
      do_row_pairs &&
      (num_nodes == num_nodes_before_run || config.count_only);
  size_t missA_r = 0, missB_r = 0;      // row-loop per-side consecutive misses
  bool abortA_r = false, abortB_r = false;
  IdleShadow shA_r, shB_r;
  const size_t num_row_iter = row_order ? row_order->size() : row_pairs.size();
  for (size_t k = 0; k < num_row_iter && allow_row_pins && !proved; ++k) {
    const size_t i = row_order ? (*row_order)[k] : k;
    if (i >= row_pairs.size()) continue;
    if (cancel.load(std::memory_order_relaxed) || pastDeadline()) break;
    drainShare();
    if (proved) break;
    if (scan_phase < 3 && gatesStop()) break;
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
    if (dom.col_upper_[lam] <= feastol) continue;
    // The pin is the pair's stored side/reference bound; resolved when the
    // domain has already pinned the row active there (opposite-side bound at
    // bound_val) -- the per-pair form of the old collapsed-interval test.
    const double bv = row_pairs[i].bound_val;
    if (row_pairs[i].at_upper ? dom.row_lower_[row] >= bv - feastol
                              : dom.row_upper_[row] <= bv + feastol)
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
    afterSideA(zA, doB);
    if (cancel.load(std::memory_order_relaxed) || pastDeadline()) break;
    census_side = 'B';
    census_ph = scan_phase;
    census_loop = gate_kind;
    const double zB = evalSide(pin, doB);
    afterSideB();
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
    const size_t v0 = dom.getDomainChangeStack().size();
    if (rA)
      applyDecision(pin);
    else if (rB)
      applyDecision({0.0, lam, HighsBoundType::kUpper});
    if (rA || rB) harvestPairDecision(rA, rB, v0);
    if (proved) break;
    consumeVerdict(missA_r, abortA_r, shA_r, missB_r, abortB_r, shB_r);
    updateSide(rA, doA, missA_r, abortA_r, shA_r);
    updateSide(rB, doB, missB_r, abortB_r, shB_r);
    if (abortA_r && abortB_r) break;   // both row-loop sides unproductive
  }
  };  // rowLoop
  // Loop sequencing per scan mode (docs/compl_probe.md, "Yield curves and
  // scan order").  Default and modes 1-6: columns then rows.  Mode 8: rows
  // first (on the xu family the column loop is a futile stall run in both
  // orders and every fixing is a row pin).  Mode 7: ascending columns, rows,
  // then -- if the pass as a whole decided fewer than fallback_frac of the
  // column pairs it evaluated -- the unscanned column remainder in
  // descending order with fresh stall counters.
  {
    if (!proved) {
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
      columnLoop();
      if (!proved) rowLoop();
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
    if (redcost_on && !proved && use_lp) {
      if (sweep_decisions > 0 || !lp->solveInfoCurrent()) {
        // Re-solve the base so the duals describe the swept domain.
        const int64_t census_it0 = lp->getNumLpIterations();
        const auto census_t0 = std::chrono::steady_clock::now();
        census_e0 = lp->effort();
        HighsLpRelaxation::Status st = lp->resolveLp(&dom);
        if (census)
          censusSolve(lp, "base", st, lp->getNumLpIterations() - census_it0,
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
    if (use_lp && !proved) {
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
        // optimality: run it at the historical 1000-iteration cap rather
        // than the pass's kProbeIterLimit (200 since 2026-09-16).  At
        // 200 mushroom's aggregate pair capped out on the copy, lost its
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
            censusSolve(lp, "sniffwarm", st,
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
      columnLoop();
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
    columnLoop();
    rowLoop();
    // Gated on THIS pass's own yield, not on peer decisions: the fallback
    // answers an instance-level scan-order failure (the refuting pairs sit
    // at the large end), and every slice of a parallel pass inherits it.
    // Gated on peers, the workers of a 4-way air04 pass all skipped it and
    // lost the 59 of 69 decisions the serial fallback finds.
    if (!proved && scan_phase == 1 &&
        seq_ii < order.size() &&
        (double)(out.size() - presniff_decisions) <
            fallback_frac * (double)phase1_pairs) {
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
      columnLoop();
    }
  }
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
    auto pct = [](std::vector<int64_t>& v, double q) -> long long {
      if (v.empty()) return 0;
      std::sort(v.begin(), v.end());
      size_t k = std::min(v.size() - 1, (size_t)(q * v.size()));
      return (long long)v[k];
    };
    fprintf(stderr,
            "[probe-hist] refuted n=%zu p50=%lld p90=%lld p99=%lld max=%lld | "
            "open n=%zu p50=%lld p90=%lld p99=%lld max=%lld\n",
            dbg_it_refuted.size(), pct(dbg_it_refuted, 0.5),
            pct(dbg_it_refuted, 0.9), pct(dbg_it_refuted, 0.99),
            pct(dbg_it_refuted, 1.0), dbg_it_open.size(), pct(dbg_it_open, 0.5),
            pct(dbg_it_open, 0.9), pct(dbg_it_open, 0.99), pct(dbg_it_open, 1.0));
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
  // Signal closure to the peer workers of a parallel pass (their drains and
  // the shared cancel pick it up).
  if (share && proved) share->proved.store(true, std::memory_order_relaxed);
  return proved;
}

// Yield-stall limit for ONE complementarity probe pass -- the number of
// consecutive probes without a recorded decision that ends the pass. Single
// source of truth for every probe pass.
//
//   stall_limit = max(kStallMin, min(kStallMax, kStallFrac * total_pairs))
//
// The kStallFrac term scales the tolerated dead tail with the model size. That is
// reasonable while the limit stays small, but it degenerates on large-pair
// models: the abort must be REACHABLE inside the wall budget, and the pass
// budget does not grow with the pair count. nw04-0.100000 has 17496 pairs =>
// limit 350, and the pass could only afford 345 consecutive misses in 53.7s
// before the global deadline hit -- so the abort never fired and the pass
// burned the entire budget for nothing. kStallMax bounds the kStallFrac term from
// above so that cannot happen. It only ever bites where kStallFrac*pairs had
// already pushed the limit past it, so it is an EXACT no-op on every model
// whose limit was at the floor. kStallMin stays the authoritative floor and
// would win if kStallMax were set below it.
//
// kStallMax = 160 = 2 x kStallMin is the measured knee, and it is NOT the
// smallest workable value: a flat 80 is cheaper wherever the cap bites, but
// nursesched-sprint02_0_100 (11040 pairs, uncapped limit 215) is SOLVED at
// -t 60 with kStallMax >= 160 (37.4s, faster than the 45.8s uncapped run) and
// TIMES OUT at kStallMax <= 120, losing 90 of its 934 fixings. Both reps, load ~1.
// So the tolerated dead tail cannot simply collapse to the floor.
// (sweeps + the full bite-set A/B: docs/compl_probe.md)
size_t HighsMipSolverData::complProbeStallLimit(size_t total_pairs) {
  constexpr double kStallFrac = 0.02;
  constexpr size_t kStallMin = 80;
  constexpr size_t kStallMax = 160;  // the knee; 120 loses nursesched-sprint02
  const size_t scaled =
      std::min((size_t)(kStallFrac * (double)total_pairs), kStallMax);
  return std::max(kStallMin, scaled);
}

HighsInt HighsMipSolverData::complementarityRootProbe(
    HighsLpRelaxation* rootlp) {
  probeSideThreadNote("complementarityRootProbe");
  // CLNS publishes through addIncumbent, whose improved-incumbent branch
  // re-enters here; that nested pass must be a no-op (see clns_active_).
  // The serial pass adds the candidates its LPs find at once, and an
  // improving one reaches this function through addIncumbent while the pass
  // is inside a re-solve of compl_probe_.lp: a nested pass there would re-solve
  // and checkpoint that LP under the outer one (see
  // compl_probe_.serial_pass_running).
  if (clns_active_ || compl_probe_.serial_pass_running) return 0;
  const bool probe_on = mipsolver.options_mip_->bilevel_root_probing;
  const bool det_budget = ::beers::core::det_effort() &&
                         mipsolver.model_->bilevel_.from_bilevel_driver();
  const double pass_spent =
      det_budget ? compl_probe_.setup_effort : compl_probe_.setup_time;
  const double total_spent =
      det_budget ? compl_probe_.total_effort
                 : compl_probe_.total_time + pair_restart_.check_wall;
  // Cumulative admission budget across probe passes: deterministic LP and
  // propagation work for bilevel Det1, wall seconds otherwise. Probing re-fires on incumbent improvements while the
  // tree is empty (root processing, post-restart), and a single
  // pass is O(pairs) domain propagations plus warm-started LP re-solves.
  // A capping alternative to this entry gate was measured and rejected.
  constexpr double budget = kComplProbeBudget;
  // Per-pass budget: the first pass (numRestarts==0) gets the full limit;
  // each post-restart pass gets what is left of the cumulative limit,
  // floored at a small follow-up (max(1, limit/5)) because the post-restart
  // pass is load-bearing -- it re-drives the complementarity separation to
  // a fixpoint (see runSetup).
  // compl_probe_.total_time - compl_probe_.setup_time = time spent in PRIOR
  // passes.
  double pass_budget = budget;
  if (numRestarts > 0) {
    const double min_followup = std::max(1.0, budget / 5.0);
    const double prior = std::max(0.0, total_spent - pass_spent);
    pass_budget = std::max(budget - prior, min_followup);
  }
  if (!probe_on || pass_spent >= pass_budget) return 0;
  if (upper_limit == kHighsInf || getDomain().infeasible()) return 0;
  // Probe passes run only while the tree is empty (initial root
  // processing, post-restart).
  if (num_nodes != num_nodes_before_run) return 0;
  const HighsLp* model = mipsolver.model_;
  const auto& pairs = model->bilevel_.pairs;
  const auto& row_pairs = model->bilevel_.row_pairs;
  if (pairs.empty() && row_pairs.empty()) return 0;
  // With LP-backed probing requested but no root LP seen yet (incumbent
  // loaded before root processing), wait: evaluateRootLp probes moments
  // later with the LP available.
  if (!compl_probe_.lp && !rootlp) return 0;
  // one probing pass per incumbent improvement
  if (upper_limit >= compl_probe_.last_upper_limit) return 0;
  compl_probe_.last_upper_limit = upper_limit;

  getDomain().propagate();
  if (getDomain().infeasible()) return 0;

  const double probe_t0 = mipsolver.timer_.read();
  // The serial probe blocks root processing, often for seconds: live row on
  // an interactive terminal (see LiveRow), erased when the pass returns.
  std::unique_ptr<beers::util::LiveRow> probe_live;
  if (!mipsolver.submip && mipsolver.model_->bilevel_.from_bilevel_driver() &&
      mipsolver.options_mip_->output_flag &&
      mipsolver.options_mip_->log_to_console &&
      beers::util::live_rows_enabled()) {
    const auto& bl = mipsolver.model_->bilevel_;
    const std::string what = "probing " +
                             std::to_string(bl.pairs.size() +
                                            bl.row_pairs.size()) +
                             " complementarity pairs";
    probe_live.reset(new beers::util::LiveRow(
        "Compl. probe", [what] { return what; }));
  }

  // The serial root probe blocks root processing, so a single pass must not
  // overrun the global time limit: pass it into probePass as an absolute
  // deadline (timer_ value; kHighsInf when no limit is set). Without this a
  // pass on a large pairs model ran to its yield-stall regardless of -t.
  //
  // NOTE this is the GLOBAL limit, deliberately -- `pass_budget` above gates
  // whether a pass STARTS, and does not cap one that has. A started pass runs
  // to its yield-stall, so the 5 s entry budget routinely produces an 8.7s
  // pass. Tightening this to min(time_limit, probe_t0 + remaining) is a
  // one-liner and was measured: xuLarge800-4 -37..-48% and xuLarge600-10
  // -16..-18%, but interKP +16..+22%,
  // because interKP's fixing yield is back-loaded (3 fixings in the first 190
  // evals, 269 in the full 1190) and a truncated pass lands in a middle where
  // node LPs cost 2.2x the iterations per node of either extreme. Do not
  // "fix" this into a per-pass cap; the futile-pass case needs a yield-based
  // abort. See docs/compl_probe.md.
  const double probe_deadline = mipsolver.options_mip_->time_limit;

  // The private LP copy is taken from the root relaxation (with all cuts
  // added so far) the first time it is available and kept for the whole
  // run: later global bound changes reach it only through the probe
  // domain's changed columns, so its remaining bounds can be stale ==
  // looser -- which only weakens probes, never their validity.
  if (!compl_probe_.lp && rootlp) complementarityProbeSeedLp(*rootlp);
  const bool use_lp = compl_probe_.lp != nullptr;
  if (use_lp) compl_probe_.lp->setObjectiveLimit(upper_limit);

  const HighsInt num_col = mipsolver.numCol();

  // Only harvest per-side bounds for pseudocost seeding when the probe-seeded
  // pseudocost branching rule is selected; otherwise the store is never built.
  const bool leverage_on = mipsolver.options_mip_->bilevel_leverage_branching;
  const bool seed_pseudocost =
      complementarityBranchingSeedsPseudocost(*mipsolver.options_mip_);
  compl_probe_.leverage_pairs.clear();
  if (seed_pseudocost) {
    compl_probe_.force0_degradation.assign(num_col, -1.0);
    compl_probe_.force0_target.assign(num_col, 0.0);
  }
  // Two-sided per-pair branching value for the leverage promotion below.
  std::vector<double> pair_minz;
  if (leverage_on) pair_minz.assign(pairs.size(), -kHighsInf);

  // All probing happens on a private copy of the global domain; only the
  // recorded decisions are applied back to the global domain at the end.
  HighsDomain probedom(getDomain());
  const auto probe_prop0 = probedom.getPropWork();
  const double probe_work0 = use_lp ? compl_probe_.lp->effort() : 0.0;
  // Value-ordered scan: finds more decisions on some instances, never fewer
  // -- ordering is aggressiveness, not validity.
  const std::vector<size_t> order = complementarityProbeOrder();
  // Yield-stall limit, see complProbeStallLimit.
  const size_t total_pairs = pairs.size() + row_pairs.size();
  const size_t stall_limit = complProbeStallLimit(total_pairs);
  std::atomic<bool> no_cancel{false};
  std::vector<HighsDomainChange> decisions;
  // By-products, always harvested.
  double improving_lb = -kHighsInf;
  std::vector<ProbeProof> proofs;
  // Incumbent candidates the parallel pass buffered (always empty on the
  // serial path, whose LPs add them at once); added at the end.
  std::vector<DeferredSolution> deferred_sols;
  // Parallel root pass at j>=2: fan the value-ordered scan out round-robin
  // across all j threads (private detached domains + hardened LP copies,
  // coupled through the decision bus).  (measurements: docs/compl_probe.md)
  int num_workers = 1;
  if (mipsolver.options_mip_->bilevel_parallel_root_probe &&
      !seed_pseudocost && use_lp && pairs.size() >= 64)
    num_workers = std::max(1, (int)highs::parallel::num_threads());
  bool proved_no_improvement = false;
  if (num_workers > 1) {
    ProbeShare share;
    share.num_workers = num_workers;
    // Round-robin slices of BOTH pair families.  The row pairs must be
    // sliced too: on the xu / interKP / bmilplib families every refutation
    // is a row pin, so a column-only fan-out leaves the whole productive
    // loop on worker 0 (measured 2026-09-22: kp500 266/0, xu1000 347/0
    // decisions worker 0 / side workers, pass wall unchanged).
    std::vector<std::vector<size_t>> slices(num_workers);
    std::vector<std::vector<size_t>> row_slices(num_workers);
    for (size_t ii = 0; ii < order.size(); ++ii)
      slices[ii % num_workers].push_back(order[ii]);
    for (size_t ii = 0; ii < row_pairs.size(); ++ii)
      row_slices[ii % num_workers].push_back(ii);
    if (probeEnv().trace)
      for (int w = 0; w < num_workers; ++w)
        fprintf(stderr, "[probe-par] slice %d: %zu column pairs, %zu row pairs\n",
                w, slices[w].size(), row_slices[w].size());
    // Pristine proof baseline shared read-only by the side workers (worker 0
    // runs on this thread and globalizes against the live domain as before).
    HighsDomain par_proof_baseline(getDomain());
    par_proof_baseline.detachFromPools();
    struct ParWorker {
      std::unique_ptr<HighsDomain> dom;
      std::unique_ptr<HighsLpRelaxation> lp;
      std::unique_ptr<HighsProfiling> prof;
      std::vector<HighsDomainChange> dec;
      std::vector<ProbeProof> proofs;
      std::vector<DeferredSolution> sols;
      double lb = -kHighsInf;
      bool proved = false;
    };
    std::vector<ParWorker> workers(num_workers);
    // Per-solve iteration cap scaled by the worker count: a worker's LP is
    // re-optimised after every drained peer decision, so its open-side
    // solves need more iterations than the serial pass's (xu1000, 4
    // workers: open p90 200 vs 42 serial); at the serial cap they limit out,
    // return no bound and the decision is lost (238 of 349 found), at 4x
    // the cap all 349 come back in the same wall.  compl_probe_.lp (worker 0)
    // gets the scaled cap for the pass and the serial cap back after it.
    const HighsInt par_iter_limit = kProbeIterLimit * num_workers;
    compl_probe_.lp->setIterationLimit(par_iter_limit);
    for (int w = 1; w < num_workers; ++w) {
      workers[w].dom.reset(new HighsDomain(probedom));
      workers[w].dom->detachFromPools();
      workers[w].lp.reset(new HighsLpRelaxation(*compl_probe_.lp));
      workers[w].lp->setSideThreadMode();
      // Each side worker's copy on its own engine (own LP), as
      // worker 0's compl_probe_.lp; its warm solve in probePass stays native.
      if (compl_probe_.lp->beersLpProbeEnabled())
        workers[w].lp->setBeersLpProbeContext(true);
      workers[w].lp->setNoRecoveryResolve();
      workers[w].prof.reset(new HighsProfiling());
      workers[w].lp->setSingleThreadedProfiling(workers[w].prof.get());
      workers[w].lp->setSideThreadProofContext(&par_proof_baseline,
                                               upper_limit);
    }
    // While the workers run, no LP of the pass writes shared MIP state, the
    // main thread's worker 0 included: the side workers read the clique table
    // (propagation, the pre-sniff's rounding scan) and upper_limit
    // (objective propagation), and an incumbent added mid-pass would
    // propagate the global domain and re-enter this function.  So every
    // pass LP defers: candidates are buffered per worker, proofs skip the
    // clique extraction (issue #125; docs/compl_probe.md).
    compl_probe_.lp->setDeferredSharedWrites(&workers[0].sols);
    const int64_t side_hits0 = probeSideThreadHits();
    {
      std::vector<std::thread> threads;
      for (int w = 1; w < num_workers; ++w) {
        threads.emplace_back([&, w]() {
          ProbeSideThreadScope side_scope;
          highs::parallel::initialize_scheduler(1);
          ProbePassConfig cfg;
          cfg.row_order = &row_slices[w];
          cfg.deadline = probe_deadline;
          ProbePassOutputs sinks;
          sinks.improving_lb = &workers[w].lb;
          sinks.proofs = &workers[w].proofs;
          sinks.share = &share;
          sinks.solutions = &workers[w].sols;
          workers[w].proved =
              probePass(*workers[w].dom, workers[w].lp.get(), upper_limit,
                        slices[w], stall_limit, share.proved, workers[w].dec,
                        cfg, sinks);
        });
      }
      // Worker 0: this thread, on probedom/compl_probe_.lp as in the serial
      // path (live-domain proofs, row pairs allowed).
      ProbePassConfig cfg0;
      cfg0.row_order = &row_slices[0];
      cfg0.deadline = probe_deadline;
      ProbePassOutputs sinks0;
      sinks0.improving_lb = &workers[0].lb;
      sinks0.proofs = &workers[0].proofs;
      sinks0.share = &share;
      sinks0.solutions = &workers[0].sols;
      workers[0].proved =
          probePass(probedom, use_lp ? compl_probe_.lp.get() : nullptr,
                    upper_limit, slices[0], stall_limit, share.proved,
                    workers[0].dec, cfg0, sinks0);
      for (std::thread& t : threads) t.join();
    }
    compl_probe_.lp->setDeferredSharedWrites(nullptr);
    const int64_t side_hits = probeSideThreadHits() - side_hits0;
    compl_probe_.lp->setIterationLimit(kProbeIterLimit);
    // The bus holds every decision exactly once (each pushed by its finder).
    decisions = std::move(share.decisions);
    size_t num_deferred_sols = 0;
    for (ParWorker& w : workers) {
      proved_no_improvement |= w.proved;
      if (w.lb > improving_lb) improving_lb = w.lb;
      for (const ProbeProof& p : w.proofs)
        if (proofs.size() < 256) proofs.push_back(p);
      num_deferred_sols += w.sols.size();
      for (DeferredSolution& sol : w.sols)
        deferred_sols.push_back(std::move(sol));
    }
    // The clique extraction the pass's proofs skipped, now on the main
    // thread, for the harvested ones (globalized, at most 256; the serial
    // pass extracts from every proof as it is built).
    for (const ProbeProof& p : proofs) {
      if (getDomain().infeasible()) break;
      cliquetable.extractCliquesFromCut(mipsolver, p.inds.data(),
                                        p.vals.data(), (HighsInt)p.inds.size(),
                                        p.rhs);
    }
    proved_no_improvement |= share.proved.load(std::memory_order_relaxed);
    if (probeEnv().trace) {
      // Dual proofs the side workers' LPs (pre-sniff copies included)
      // built: each skipped the clique extraction, which writes shared state
      // (issue #125); the ctest reads this count to show that path ran.
      // Side-thread shared accesses: probeSideThreadNote hits on the side
      // threads during the pass; must be 0.
      long long side_proofs = 0;
      for (int w = 1; w < num_workers; ++w)
        side_proofs += workers[w].lp->deferredProofs();
      fprintf(stderr,
              "[probe-par] %d workers, %zu decisions merged, %lld side-worker "
              "proofs, %lld side-thread shared accesses, %zu deferred "
              "solutions\n",
              num_workers, decisions.size(), side_proofs,
              (long long)side_hits, num_deferred_sols);
    }
  } else {
    // THE shared probe pass, serially.  On this path run() builds
    // refutation proofs against the LIVE global domain (main thread), so
    // they are already globalized.
    ProbePassConfig cfg;
    cfg.seed_pseudocost = seed_pseudocost;
    cfg.deadline = probe_deadline;
    ProbePassOutputs sinks;
    sinks.improving_lb = &improving_lb;
    sinks.proofs = &proofs;
    sinks.pair_minz = leverage_on ? &pair_minz : nullptr;
    // Set for the pass and reset on every way out of it, a throw included.
    struct RootProbeRunningScope {
      bool& flag;
      explicit RootProbeRunningScope(bool& f) : flag(f) { flag = true; }
      ~RootProbeRunningScope() { flag = false; }
    } running_scope(compl_probe_.serial_pass_running);
    proved_no_improvement =
        probePass(probedom, use_lp ? compl_probe_.lp.get() : nullptr,
                  upper_limit, order, stall_limit, no_cancel, decisions, cfg,
                  sinks);
  }

  // Census: the decided sides of this root probe (sorted, so two runs
  // compare as sets).
  if (FILE* census = probeCensusFile()) {
    std::vector<std::string> keys;
    keys.reserve(decisions.size());
    for (const HighsDomainChange& d : decisions) {
      char buf[96];
      std::snprintf(buf, sizeof buf, "%c%d%c%.9g", d.isRow ? 'r' : 'c',
                    int(d.column),
                    d.boundtype == HighsBoundType::kUpper ? 'U' : 'L',
                    d.boundval);
      keys.emplace_back(buf);
    }
    std::sort(keys.begin(), keys.end());
    std::fprintf(census, "PROBEDEC t=%.3f cutoff=%.10g proved=%d n=%zu",
                 mipsolver.timer_.read(), upper_limit,
                 int(proved_no_improvement), keys.size());
    for (const std::string& k : keys) std::fprintf(census, " %s", k.c_str());
    std::fprintf(census, "\n");
    std::fflush(census);
  }
  // Seed pseudocosts from the harvested one-sided bounds (rule 2 only): each
  // forced column moved from its root LP value down to 0 with the observed
  // objective degradation -- exactly a down-branch pseudocost observation. Done
  // serially here (after any parallel merge), so the addObservation calls on
  // the shared pseudocost are single-threaded.
  if (seed_pseudocost && (HighsInt)complrootvalue.size() >= num_col) {
    HighsPseudocost& ps = getPseudoCost();
    for (HighsInt col = 0; col < num_col; ++col) {
      const double deg = compl_probe_.force0_degradation[col];
      if (deg < 0.0) continue;              // unprobed / no LP bound
      // signed move from the root LP value to the recorded pin target
      // (target 0 for duals and lower-side members reproduces the historic
      // "down to 0"; an upper-side member seeds an UP observation)
      const double delta =
          compl_probe_.force0_target[col] - complrootvalue[col];
      if (std::fabs(delta) <= feastol) continue;  // need a nonzero move
      ps.addObservation(col, delta, deg);   // delta<0 down, delta>0 up
    }
  }

  // LEVERAGE PROMOTION.  A pair whose TWO-SIDED probe value min(zA, zB)
  // covers a large slice of the root gap is a high-value branching dichotomy
  // -- but such a pair is usually SATISFIED by the node LP (its dual sits at 0
  // there), so HighsSearch's violation filter never offers it as a candidate
  // and the search grinds through the unit-leverage pairs instead.  Publish
  // the top few so selectBranchingCandidate can branch on them anyway.
  //
  // Why min and not the one-sided degradation: zeroing a dual can look
  // spectacular on its own (on mushroom-best 4230 of the error pairs report a
  // 4208 dual-side jump) while the sibling child stays at the root value, so
  // the branch is worth nothing.  min(zA, zB) is what the dichotomy actually
  // guarantees.
  //
  // The gate is deliberately narrow: at least `complLeverageFrac()` of the
  // root gap the probe measured against, and at most `kLeverageMax`
  // pairs.  PRIORITY only, never a correctness input.
  // (mechanism + measurements: docs/compl_probe.md)
  if (leverage_on && upper_limit < kHighsInf && complrootlpobj > -kHighsInf) {
    const double root_gap = upper_limit - complrootlpobj;
    if (root_gap > feastol) {
      const double thresh = complrootlpobj + complLeverageFrac() * root_gap;
      std::vector<std::pair<double, HighsInt>> cand;
      for (size_t i = 0; i < pair_minz.size(); ++i)
        if (pair_minz[i] >= thresh) cand.emplace_back(pair_minz[i], (HighsInt)i);
      std::sort(cand.begin(), cand.end(),
                [](const std::pair<double, HighsInt>& a,
                   const std::pair<double, HighsInt>& b) {
                  return a.first > b.first;
                });
      const size_t keep = std::min<size_t>(cand.size(), kLeverageMax);
      compl_probe_.leverage_pairs.reserve(keep);
      for (size_t k = 0; k < keep; ++k)
        compl_probe_.leverage_pairs.push_back(cand[k].second);
      if (probeEnv().trace && !compl_probe_.leverage_pairs.empty()) {
        fprintf(stderr,
                "[probe-lev] %zu/%zu promoted pair(s), rootlp=%.6g gap=%.6g "
                "thr=%.6g:",
                compl_probe_.leverage_pairs.size(), cand.size(), complrootlpobj,
                root_gap, thresh);
        for (HighsInt p : compl_probe_.leverage_pairs)
          fprintf(stderr, " %d(%.6g)", (int)p, pair_minz[p]);
        fprintf(stderr, "\n");
      }
    }
  }

  {
    const double _probe_dt = mipsolver.timer_.read() - probe_t0;
    if (det_budget) {
      // One propagation work unit is one LP policy work unit here.
      // This is a deterministic admission proxy, not a wall calibration.
      const double work =
          (use_lp ? compl_probe_.lp->effort() - probe_work0 : 0.0) +
          double(probedom.getPropWork() - probe_prop0);
      const double spent = work / ::beers::core::det_ticks_per_sec();
      compl_probe_.setup_effort += spent;
      compl_probe_.total_effort += spent;
    }
    compl_probe_.setup_time += _probe_dt;  // timing tracker (reset per setup)
    compl_probe_.total_time += _probe_dt;  // cumulative timing (never reset)
    if (in_root_lp_eval_ > 0) compl_probe_.total_time_in_root_lp += _probe_dt;
    compl_probe_.root_decisions += (int64_t)decisions.size();
    if (probeEnv().trace)
      fprintf(stderr,
              "[probe-ser] pass #%d found %zu fixings in %.3fs "
              "(cutoff=%.6g, lp=%d)\n",
              (int)numRestarts, decisions.size(), _probe_dt, upper_limit,
              (int)use_lp);
  }
  if (proved_no_improvement) {
    // Valid under the cutoff: no solution below upper_limit exists, so no
    // buffered candidate can improve the incumbent; they are dropped.
    getDomain().markInfeasible();
    if (complRedcostLog())
      printf("[compl-probe] proved no improvement below cutoff\n");
    return (HighsInt)decisions.size();
  }
  for (const auto& d : decisions) {
    if (getDomain().infeasible()) break;
    getDomain().changeBound(d, HighsDomain::Reason::unspecified());
  }
  if (!decisions.empty() && !getDomain().infeasible()) getDomain().propagate();
  // Non-fixing by-products: fold the improving-solution bound into the
  // persistent max (consumed by every updateLowerBound call) and give the
  // harvested dual proofs their one-shot FBBT against the global domain.
  if (improving_lb > -kHighsInf) compl_probe_.updateImprovingLb(improving_lb);
  if (!proofs.empty() && !getDomain().infeasible()) {
    HighsInt proof_changes = 0;
    for (const auto& proof : proofs) {
      if (getDomain().infeasible()) break;
      proof_changes += applyProbeProofFBBT(proof);
    }
    if (proof_changes && !getDomain().infeasible()) getDomain().propagate();
    if (complRedcostLog() || probeEnv().trace)
      fprintf(stderr,
              "[compl-probe] %zu dual proofs harvested, %d global bounds "
              "tightened%s\n",
              proofs.size(), (int)proof_changes,
              getDomain().infeasible() ? " (domain infeasible)" : "");
  }
  if ((complRedcostLog() || probeEnv().trace) &&
      improving_lb > -kHighsInf)
    fprintf(stderr, "[compl-probe] improving-solution LB harvested: %.10g\n",
            improving_lb);
  if (complRedcostLog() && !decisions.empty())
    printf("[compl-probe] %d sides decided (%s%s)\n", (int)decisions.size(),
           use_lp ? "lp-backed" : "propagation-only",
           getDomain().infeasible() ? ", domain infeasible" : "");
  // The parallel pass's buffered candidates, on the main thread, after its
  // decisions: an improving one may start the next pass from addIncumbent.
  // An infeasible domain means no improving solution exists.
  for (const DeferredSolution& sol : deferred_sols) {
    if (getDomain().infeasible()) break;
    if (sol.checked)
      addIncumbent(sol.x, sol.objective, sol.source);
    else
      trySolution(sol.x, sol.source);
  }
  return (HighsInt)decisions.size();
}

HighsInt HighsMipSolverData::complementarityPropagateRootRedcost() {
  if (!(mipsolver.options_mip_->bilevel_reduced_cost_tightening & 1))
    return 0;
  if (complrootredcost.empty()) return 0;
  HighsInt num_changes = complementarityRedcostTighten(
      complrootredcost, complrootvalue, complrootlower, complrootlpobj,
      getDomain());
  if (num_changes && complRedcostLog())
    printf("[compl-redcost] root: %d tightenings (gap=%g%s)\n",
           (int)num_changes, upper_limit - complrootlpobj,
           getDomain().infeasible() ? ", infeasible" : "");
  if (num_changes && !getDomain().infeasible()) getDomain().propagate();
  return num_changes;
}
