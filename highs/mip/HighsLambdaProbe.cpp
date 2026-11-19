/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsLambdaProbe.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <utility>

#include "bilevel/data/env_flag.hpp"
#include "mip/HighsDomain.h"
#include "mip/HighsMipSolverData.h"

bool lambdaProbeEnabled() {
  static const bool on =
      highs::bilevel::util::hbs_env_on("HBS_LAMBDA_PROBE", true);
  return on;
}

// HBS_LAMBDA_PROBE_STATS: process totals of the probe's decisions, printed
// at exit, with the wall time spent in lambdaProbeNode after the incremental
// skip (diagnostic only; no decision reads a clock).  Print-only; the
// fingerprint hashes every probed evaluation's
// candidate count, refutations and pins in call order (one value per process,
// so it compares runs only at -j 1, where the tree is deterministic).
// gated counts the evaluations probed while the yield gate is closed,
// gated-capped those whose candidates kGatedCandCap cut, and gated-found-max
// / gated-probed-max the largest candidate count of one gated evaluation
// before and after the cap.
namespace {
struct LambdaProbeStats {
  std::atomic<int64_t> evals{0}, probed{0}, cand{0}, tier1{0}, shallow{0},
      deep{0}, refuted{0}, pins{0}, work{0}, nanos{0}, prefiltered{0},
      survivor_skips{0}, gated{0}, gated_capped{0}, gated_found_max{0},
      gated_probed_max{0};
  std::atomic<uint64_t> fingerprint{1469598103934665603ull};
  static void raise(std::atomic<int64_t>& max, int64_t v) {
    int64_t cur = max.load(std::memory_order_relaxed);
    while (v > cur &&
           !max.compare_exchange_weak(cur, v, std::memory_order_relaxed)) {
    }
  }
  void mix(uint64_t v) {
    uint64_t h = fingerprint.load(std::memory_order_relaxed);
    h = (h ^ v) * 1099511628211ull;
    fingerprint.store(h, std::memory_order_relaxed);
  }
  ~LambdaProbeStats() {
    fprintf(stderr,
            "[lambda-probe-stats] evals %lld probed %lld candidates %lld "
            "tier1 %lld shallow %lld deep %lld refuted %lld pins %lld work "
            "%lld fingerprint %016llx time %.3f prefiltered %lld "
            "survivor-skips %lld gated %lld gated-capped %lld "
            "gated-found-max %lld gated-probed-max %lld\n",
            (long long)evals.load(), (long long)probed.load(),
            (long long)cand.load(), (long long)tier1.load(),
            (long long)shallow.load(), (long long)deep.load(),
            (long long)refuted.load(), (long long)pins.load(),
            (long long)work.load(), (unsigned long long)fingerprint.load(),
            1e-9 * (double)nanos.load(), (long long)prefiltered.load(),
            (long long)survivor_skips.load(), (long long)gated.load(),
            (long long)gated_capped.load(), (long long)gated_found_max.load(),
            (long long)gated_probed_max.load());
  }
};
LambdaProbeStats* lambdaProbeStats() {
  static const bool on =
      highs::bilevel::util::hbs_env_on("HBS_LAMBDA_PROBE_STATS", false);
  if (!on) return nullptr;
  static LambdaProbeStats stats;
  return &stats;
}
}  // namespace

void HighsLambdaProbe::build(const HighsMipSolverData& mipdata) {
  const HighsLp& model = *mipdata.mipsolver.model_;
  const HighsInt ncol = model.num_col_;
  is_dual.assign(ncol, 0);
  for (const auto& p : model.bilevel_.pairs)
    if (p.second >= 0 && p.second < ncol) is_dual[p.second] = 1;
  for (const auto& p : model.bilevel_.row_pairs)
    if (p.second >= 0 && p.second < ncol) is_dual[p.second] = 1;
  ++generation;
}

// Dual-side pre-filter: the candidate scan tests the conditions that need no
// row activity first -- the clamped dual value, the dual column's upper bound
// and whether the pair's primal side is still open in the node -- and
// evaluates complementarityPairValue (for a row pair a pass over the row)
// only for pairs that pass them.  Every condition is a skip, so the candidate
// list, its order and the one work unit per pair scanned are those of the
// full scan.
//
// When pair i is certainly not a candidate, judged without its primal
// residual: the same values complementarityPairValue (clamped to localdom)
// would report, for indices that function accepts.  kEvaluate means
// "evaluate"; kRuledOutTight is a rule a tighter domain keeps true (primal
// side at its bound, dual column's upper bound at most feastol),
// kRuledOutDual one on the LP point's dual value.
enum DualSideVerdict { kEvaluate = 0, kRuledOutTight, kRuledOutDual };
static DualSideVerdict dualSideRulesOut(const HighsLp& model, HighsInt i,
                                        const std::vector<double>& sol,
                                        const HighsDomain& localdom,
                                        double feastol) {
  const auto& pairs = model.bilevel_.pairs;
  const HighsInt numcol = (HighsInt)sol.size();
  HighsInt dc;
  if (i < (HighsInt)pairs.size()) {
    const auto& p = pairs[i];
    if (p.first < 0 || p.second < 0 || p.first >= numcol ||
        p.second >= numcol || p.first >= (HighsInt)localdom.col_lower_.size())
      return kEvaluate;
    if (p.at_upper ? localdom.col_lower_[p.first] >= p.bound_val
                   : localdom.col_upper_[p.first] <= p.bound_val)
      return kRuledOutTight;
    dc = p.second;
  } else {
    const auto& p = model.bilevel_.row_pairs[i - pairs.size()];
    if (p.first < 0 || p.second < 0 || p.second >= numcol ||
        p.first >= (HighsInt)localdom.row_lower_.size())
      return kEvaluate;
    if (p.at_upper ? p.bound_val <= localdom.row_lower_[p.first]
                   : p.bound_val >= localdom.row_upper_[p.first])
      return kRuledOutTight;
    dc = p.second;
  }
  if (dc >= (HighsInt)localdom.col_lower_.size()) return kEvaluate;
  if (localdom.col_upper_[dc] <= feastol) return kRuledOutTight;
  const double dual = std::max(localdom.col_lower_[dc],
                               std::min(sol[dc], localdom.col_upper_[dc]));
  return std::fabs(dual) <= feastol ? kRuledOutDual : kEvaluate;
}

// The pin of pair i: its primal member at the reference bound (the
// primal-tight child of pair branching).
static HighsDomainChange primalPin(const HighsLp& model, HighsInt i) {
  const auto& pairs = model.bilevel_.pairs;
  if (i < (HighsInt)pairs.size()) {
    const auto& p = pairs[i];
    return HighsDomainChange(
        p.bound_val, p.first,
        p.at_upper ? HighsBoundType::kLower : HighsBoundType::kUpper);
  }
  const auto& p = model.bilevel_.row_pairs[i - pairs.size()];
  return HighsDomainChange(
      p.bound_val, p.first,
      p.at_upper ? HighsBoundType::kLower : HighsBoundType::kUpper,
      /*isRow=*/true);
}

// Survivor skip (see HighsLambdaProbeWorker::kSurvivorMaxAge).  Keeps the
// marks only when the node with domain-change stack `stack` descends from
// the node that set them (its stack extends theirs) and clears them
// otherwise; returns whether it descends.
static bool survivorPrepare(HighsLambdaProbeWorker& worker, HighsInt np,
                            const std::vector<HighsDomainChange>& stack) {
  if (worker.surv_mark.size() != (size_t)np) {
    worker.surv_mark.assign(np, 0);
    worker.surv_marked.clear();
    worker.surv_stack.clear();
  }
  bool desc = false;
  if (!worker.surv_marked.empty() &&
      stack.size() >= worker.surv_stack.size()) {
    desc = true;
    for (size_t q = 0; q < worker.surv_stack.size(); ++q) {
      const HighsDomainChange& a = worker.surv_stack[q];
      const HighsDomainChange& b = stack[q];
      if (a.column != b.column || a.boundval != b.boundval ||
          a.boundtype != b.boundtype || a.isRow != b.isRow) {
        desc = false;
        break;
      }
    }
  }
  if (!desc) {
    for (HighsInt i : worker.surv_marked) worker.surv_mark[i] = 0;
    worker.surv_marked.clear();
  }
  return desc;
}

// Deep probing is costly here: the mean deep work per deep probe is at
// least kSurvivorMinDeepWork.
static bool survivorsCostly(const HighsLambdaProbeWorker& worker) {
  return worker.deep_n > 0 &&
         worker.deep_spent >= HighsLambdaProbeWorker::kSurvivorMinDeepWork *
                                  double(worker.deep_n);
}

// Replaces the marks by `next` and records the stack they belong to, unless
// the node's probes left the domain infeasible (then no mark survives).
static void survivorCommit(
    HighsLambdaProbeWorker& worker,
    const std::vector<std::pair<HighsInt, uint8_t>>& next,
    const std::vector<HighsDomainChange>& stack, bool infeasible) {
  for (HighsInt i : worker.surv_marked) worker.surv_mark[i] = 0;
  worker.surv_marked.clear();
  if (infeasible) return;
  for (const auto& e : next) {
    worker.surv_mark[e.first] = e.second;
    worker.surv_marked.push_back(e.first);
  }
  worker.surv_stack.assign(stack.begin(), stack.end());
}

HighsInt lambdaProbeNode(HighsMipSolverData& md, HighsLambdaProbeWorker& worker,
                         HighsDomain& localdom, const std::vector<double>& sol,
                         HighsInt node_pos) {
  const HighsLambdaProbe& probe = md.lambda_probe_;
  if (worker.generation != probe.generation) {
    worker = HighsLambdaProbeWorker();
    worker.generation = probe.generation;
  }

  // Incremental skip: this node is a child of the last node whose probe
  // pinned nothing (same stack up to the node's start) and no pair dual
  // column changed.  That node's probe may have been a capped gated
  // evaluation, which probed only kGatedCandCap of its candidates: it sets
  // last_pos too, so the skip also follows a partial probe (a performance
  // matter only; pins are sound either way).
  const auto& stack = localdom.getDomainChangeStack();
  if (worker.last_pos == node_pos && node_pos > 0 &&
      node_pos <= (HighsInt)stack.size()) {
    const HighsDomainChange& c = stack[node_pos - 1];
    if (c.column == worker.last_chg.column &&
        c.boundval == worker.last_chg.boundval &&
        c.boundtype == worker.last_chg.boundtype &&
        c.isRow == worker.last_chg.isRow) {
      bool dual_changed = false;
      for (size_t k = node_pos; k < stack.size() && !dual_changed; ++k)
        dual_changed = !stack[k].isRow && probe.is_dual[stack[k].column];
      if (!dual_changed) return 0;
    }
  }

  LambdaProbeStats* stats = lambdaProbeStats();
  struct StatsClock {
    LambdaProbeStats* stats;
    std::chrono::steady_clock::time_point t0;
    ~StatsClock() {
      if (stats)
        stats->nanos.fetch_add(
            std::chrono::duration_cast<std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - t0)
                .count(),
            std::memory_order_relaxed);
    }
  } stats_clock{stats, stats ? std::chrono::steady_clock::now()
                             : std::chrono::steady_clock::time_point()};
  if (stats) stats->evals.fetch_add(1, std::memory_order_relaxed);
  ++worker.evals;
  const bool exploring = worker.evals % HighsLambdaProbeWorker::kExplore == 0;
  const bool gated = worker.yieldGated();
  if (gated && worker.evals % worker.explore_every != 0) return 0;

  const double feastol = md.feastol;
  const HighsLp& model = *md.mipsolver.model_;
  const HighsInt np = md.numComplementarityPairs();
  std::vector<std::pair<HighsInt, HighsInt>> cand;  // (pair, dual column)
  // A node whose domain is the last scan's plus later (tightening)
  // stack entries skips the pairs that scan ruled out by a tightness rule:
  // they are ruled out here again, so the candidates and their order are
  // those of the full scan.
  const bool scan_open = worker.open_pairs_valid &&
                         localdom.stackWatchIntact();
  const HighsInt nscan =
      scan_open ? (HighsInt)worker.open_pairs.size() : np;
  int64_t prefiltered = np - nscan;
  HighsInt nopen = 0;
  if (!scan_open) worker.open_pairs.clear();
  for (HighsInt k = 0; k < nscan; ++k) {
    const HighsInt i = scan_open ? worker.open_pairs[k] : k;
    const DualSideVerdict v =
        dualSideRulesOut(model, i, sol, localdom, feastol);
    if (v != kRuledOutTight) {
      if (scan_open)
        worker.open_pairs[nopen++] = i;  // compacted in place (nopen <= k)
      else
        worker.open_pairs.push_back(i);
    }
    if (v != kEvaluate) {
      ++prefiltered;
      continue;
    }
    const auto pv = md.complementarityPairValue(i, sol, &localdom);
    if (!pv.valid || pv.dual_col < 0) continue;
    if (std::fabs(pv.primal) <= feastol) continue;
    if (localdom.col_upper_[pv.dual_col] <= feastol) continue;
    // The node LP point lies in the node's domain; with lambda_i = 0 there it
    // witnesses that the dual-side child is feasible, so no propagation can
    // refute it (up to cut-pool rows the LP does not carry): only the pairs
    // the LP violates are worth a probe.
    if (std::fabs(pv.dual) <= feastol) continue;
    if (pv.is_row) {
      if (pv.row_boundtype == HighsBoundType::kLower
              ? pv.row_boundval <= localdom.row_lower_[pv.row]
              : pv.row_boundval >= localdom.row_upper_[pv.row])
        continue;
    } else if (pv.col_boundtype == HighsBoundType::kUpper
                   ? localdom.col_upper_[pv.primal_col] <= pv.col_boundval
                   : localdom.col_lower_[pv.primal_col] >= pv.col_boundval) {
      continue;
    }
    cand.emplace_back(i, pv.dual_col);
  }
  if (scan_open) worker.open_pairs.resize(nopen);
  worker.open_pairs_valid = true;
  // Explored evaluation while the yield gate is closed: at most
  // kGatedCandCap candidates, the window starting at the first candidate
  // at or after the cursor (pair order, wrapping) -- successive explored
  // evaluations cover the pairs in turn.
  if (stats && gated) {
    stats->gated.fetch_add(1, std::memory_order_relaxed);
    LambdaProbeStats::raise(stats->gated_found_max, (int64_t)cand.size());
  }
  if (gated &&
      cand.size() > (size_t)HighsLambdaProbeWorker::kGatedCandCap) {
    size_t s0 = 0;
    while (s0 < cand.size() && cand[s0].first < worker.gated_cursor) ++s0;
    if (s0 == cand.size()) s0 = 0;
    std::rotate(cand.begin(), cand.begin() + s0, cand.end());
    cand.resize(HighsLambdaProbeWorker::kGatedCandCap);
    worker.gated_cursor = cand.back().first + 1;
    if (stats) stats->gated_capped.fetch_add(1, std::memory_order_relaxed);
  }
  if (stats && gated)
    LambdaProbeStats::raise(stats->gated_probed_max, (int64_t)cand.size());
  localdom.watchStack();
  if (stats)
    stats->prefiltered.fetch_add(prefiltered, std::memory_order_relaxed);

  const int64_t w0 = localdom.getScanWork();
  double explore_work = 0.0;
  // A probe propagates one round; a survivor continues to the fixpoint
  // while the deep gate is open, or within the exploring allowance.
  auto deepNow = [&]() {
    return worker.deepWanted() ||
           (exploring &&
            explore_work <
                HighsLambdaProbeWorker::kDeepExploreLps * worker.meanLpWork());
  };
  // Tentatively apply chg, propagate, undo; true when the propagation proved
  // the domain infeasible.
  auto refuted = [&](const HighsDomainChange& chg) {
    localdom.changeBound(chg, HighsDomain::Reason::branching());
    if (!localdom.infeasible()) localdom.propagate();
    if (!localdom.infeasible() && deepNow()) {
      // continue the same propagation to its fixpoint
      const int64_t wd = localdom.getScanWork();
      localdom.setPropagateRoundLimit(-1);
      localdom.propagate();
      localdom.setPropagateRoundLimit(1);
      const double dw = (double)(localdom.getScanWork() - wd);
      explore_work += dw;
      worker.recordDeep(dw, localdom.infeasible());
      if (stats) stats->deep.fetch_add(1, std::memory_order_relaxed);
    } else {
      localdom.clearPropagationQueues();
    }
    const bool inf = localdom.infeasible();
    localdom.backtrack();
    return inf;
  };
  // The probes leave the domain as they found it, so the pins wait until the
  // last probe.  Pinning inside the loop barely changed a later verdict
  // (nodes 0.998 over 36 dev-set runs), and every later probe propagated
  // the pin and backtracked its consequences.
  std::vector<HighsInt> topin;
  localdom.setPropagateRoundLimit(1);
  const bool desc = survivorPrepare(worker, np, stack);
  const bool costly = survivorsCostly(worker);
  // The survivor marks for the descendants of this node.
  std::vector<std::pair<HighsInt, uint8_t>> next;
  for (const auto& c : cand) {
    const double ew0 = explore_work;
    const uint8_t mark = desc ? worker.surv_mark[c.first] : 0;
    if (mark && worker.in_reeval) {
      next.emplace_back(c.first, mark);
      continue;
    }
    if (mark && costly &&
        int(mark) <= HighsLambdaProbeWorker::kSurvivorMaxAge) {
      // a costly survivor: not probed here, aged by one
      if (stats)
        stats->survivor_skips.fetch_add(1, std::memory_order_relaxed);
      next.emplace_back(c.first, uint8_t(mark + 1));
      continue;
    }
    const HighsInt dc = c.second;
    // Tier 1 first: lambda_i <= 0 already crosses a row of lambda_i's own
    // column at the current activities -- the infeasibility the bound change
    // itself would flag, read without making it.
    if (localdom.upperBoundChangeInfeasible(dc, 0.0)) {
      if (stats) stats->tier1.fetch_add(1, std::memory_order_relaxed);
      topin.push_back(c.first);
    } else {
      if (stats) stats->shallow.fetch_add(1, std::memory_order_relaxed);
      const bool ref =
          refuted(HighsDomainChange(0.0, dc, HighsBoundType::kUpper));
      if (ref) {
        if (stats) stats->refuted.fetch_add(1, std::memory_order_relaxed);
        topin.push_back(c.first);
      } else if (explore_work > ew0) {
        // survived a deep probe: a new survivor
        next.emplace_back(c.first, 1);
      }
    }
  }
  localdom.setPropagateRoundLimit(-1);

  HighsInt nfix = 0;
  for (HighsInt i : topin) {
    if (localdom.infeasible()) break;
    // only a pin that tightens the local domain counts
    const HighsDomainChange chg = primalPin(model, i);
    const bool lower = chg.boundtype == HighsBoundType::kLower;
    const double cur = lower ? (chg.isRow ? localdom.row_lower_[chg.column]
                                          : localdom.col_lower_[chg.column])
                             : (chg.isRow ? localdom.row_upper_[chg.column]
                                          : localdom.col_upper_[chg.column]);
    if (lower ? chg.boundval <= cur + feastol : chg.boundval >= cur - feastol)
      continue;
    localdom.changeBound(chg, HighsDomain::Reason::unspecified());
    ++nfix;
  }

  survivorCommit(worker, next, stack, localdom.infeasible());
  worker.recordYield(gated, nfix);
  worker.probe_n = HighsLambdaProbeWorker::kYieldDecay * worker.probe_n +
                   (double)cand.size();
  worker.pin_n =
      HighsLambdaProbeWorker::kYieldDecay * worker.pin_n + (double)nfix;

  if (nfix == 0 && !localdom.infeasible()) {
    worker.last_pos = (HighsInt)stack.size();
    if (!stack.empty()) worker.last_chg = stack.back();
  } else {
    worker.last_pos = -1;
  }
  worker.work += (double)(localdom.getScanWork() - w0) + (double)np;
  if (stats) {
    stats->probed.fetch_add(1, std::memory_order_relaxed);
    stats->cand.fetch_add((int64_t)cand.size(), std::memory_order_relaxed);
    stats->pins.fetch_add(nfix, std::memory_order_relaxed);
    stats->work.fetch_add(localdom.getScanWork() - w0 + np,
                          std::memory_order_relaxed);
    stats->mix((uint64_t)cand.size());
    stats->mix((uint64_t)(localdom.getScanWork() - w0));
    for (HighsInt i : topin) stats->mix((uint64_t)i);
    stats->mix((uint64_t)nfix);
  }
  return nfix;
}
