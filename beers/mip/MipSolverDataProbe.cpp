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
#include "beers/mip/ComplProbeSettings.h"
#include "beers/mip/ComplementarityBranching.h"
#include "beers/mip/HeuristicCandidate.h"
#include "beers/mip/MipHeuristicHook.h"
#include "beers/mip/ProbePass.h"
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
}  // namespace

namespace beers {
namespace mip {
FILE* probeCensusFile() {
  static FILE* f = [] {
    const char* path = std::getenv("BEERS_LP_PROBE_LOG");
    return path ? std::fopen(path, "w") : nullptr;
  }();
  return f;
}
const ProbeEnvConfig& probeEnv() {
  static const ProbeEnvConfig cfg = [] {
    ProbeEnvConfig c;
    c.trace = std::getenv("BEERS_PROBE_TRACE") != nullptr;
    c.rebase_cap = std::max(10 * kProbeIterLimit, 1000);
    return c;
  }();
  return cfg;
}
}  // namespace mip
}  // namespace beers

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
  compl_root_.redcost = sol.col_dual;
  compl_root_.value = sol.col_value;
  compl_root_.lower = getDomain().col_lower_;
  compl_root_.lpobj = lprelax.getObjective();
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
           compl_root_.lpobj, maxd);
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
  // The probe LPs are the solve's own work (SolveWork.h).
  compl_probe_.lp->setWorkTally(&counters_.solve_work.probe);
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
  if (dom.infeasible() || (HighsInt)compl_root_.redcost.size() < num_col ||
      (HighsInt)compl_root_.value.size() < num_col ||
      (HighsInt)compl_root_.lower.size() < num_col)
    return;
  const double gap = cutoff - compl_root_.lpobj;
  if (!(gap > 0 && gap < kHighsInf)) return;
  const double tolerance = std::max(10 * feastol, epsilon * gap);
  auto capCol = [&](HighsInt col) {
    if (dom.infeasible() || col < 0 || col >= num_col) return;
    const double d = compl_root_.redcost[col];
    if (d <= tolerance) return;
    const double base =
        std::max(compl_root_.value[col], compl_root_.lower[col]);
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
  if ((HighsInt)compl_root_.value.size() < num_col) return order;
  auto prio = [&](size_t k) -> double {
    auto v = [&](HighsInt c) {
      return (c >= 0 && c < num_col) ? std::fabs(compl_root_.value[c]) : 0.0;
    };
    // s side ranked by |residual from its reference bound|, not |value|
    // (they coincide for the historic lower-side-at-zero pairs)
    const HighsInt s = pairs[k].first;
    const double s_res =
        (s >= 0 && s < num_col)
            ? std::fabs(pairs[k].at_upper
                            ? pairs[k].bound_val - compl_root_.value[s]
                            : compl_root_.value[s] - pairs[k].bound_val)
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
// The probe pass is the class ProbePass (ProbePass.h); this runs one.
bool HighsMipSolverData::probePass(HighsDomain& dom, HighsLpRelaxation* lp,
                                   double cutoff,
                                   const std::vector<size_t>& order,
                                   size_t stall_limit, std::atomic<bool>& cancel,
                                   std::vector<HighsDomainChange>& out,
                                   const ProbePassConfig& config,
                                   const ProbePassOutputs& outputs) {
  return ProbePass(*this, dom, lp, cutoff, order, stall_limit, cancel, out,
                   config, outputs)
      .run();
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
  if (root_primal_.clns_active_ || compl_probe_.serial_pass_running) return 0;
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
      // The side worker's LP work, added to W after the join.
      beers::mip::LpWorkTally work;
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
      workers[w].lp->setWorkTally(&workers[w].work);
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
    for (int w = 1; w < num_workers; ++w)
      counters_.solve_work.probe += workers[w].work;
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
  if (seed_pseudocost && (HighsInt)compl_root_.value.size() >= num_col) {
    HighsPseudocost& ps = getPseudoCost();
    for (HighsInt col = 0; col < num_col; ++col) {
      const double deg = compl_probe_.force0_degradation[col];
      if (deg < 0.0) continue;              // unprobed / no LP bound
      // signed move from the root LP value to the recorded pin target
      // (target 0 for duals and lower-side members reproduces the historic
      // "down to 0"; an upper-side member seeds an UP observation)
      const double delta =
          compl_probe_.force0_target[col] - compl_root_.value[col];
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
  if (leverage_on && upper_limit < kHighsInf &&
      compl_root_.lpobj > -kHighsInf) {
    const double root_gap = upper_limit - compl_root_.lpobj;
    if (root_gap > feastol) {
      const double thresh = compl_root_.lpobj + complLeverageFrac() * root_gap;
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
                compl_probe_.leverage_pairs.size(), cand.size(),
                compl_root_.lpobj, root_gap, thresh);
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
  if (compl_root_.redcost.empty()) return 0;
  HighsInt num_changes = complementarityRedcostTighten(
      compl_root_.redcost, compl_root_.value, compl_root_.lower,
      compl_root_.lpobj, getDomain());
  if (num_changes && complRedcostLog())
    printf("[compl-redcost] root: %d tightenings (gap=%g%s)\n",
           (int)num_changes, upper_limit - compl_root_.lpobj,
           getDomain().infeasible() ? ", infeasible" : "");
  if (num_changes && !getDomain().infeasible()) getDomain().propagate();
  return num_changes;
}
