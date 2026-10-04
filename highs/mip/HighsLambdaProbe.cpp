/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsLambdaProbe.h"

#include <cmath>
#include <iostream>
#include <utility>

#include "bilevel/data/env_flag.hpp"
#include "mip/HighsDomain.h"
#include "mip/HighsMipSolverData.h"

using highs::bilevel::util::hbs_env_on;

bool lambdaProbeEnabled() {
  static const bool on = hbs_env_on("HBS_LAMBDA_PROBE", false);
  return on;
}

bool lambdaProbeStats() {
  static const bool on =
      lambdaProbeEnabled() && hbs_env_on("HBS_LAMBDA_PROBE_STATS", false);
  return on;
}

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

void HighsLambdaProbe::report() const {
  if (!evals_ && !inc_skipped_ && !yield_skipped_) return;
  std::cout << "[lambda-probe] evals=" << evals_
            << " inc-skipped=" << inc_skipped_
            << " yield-skipped=" << yield_skipped_
            << " lp-witnessed=" << witnessed_ << " probes=" << probes_
            << " infeasible=" << infeasible_ << " (tier1 " << tier1_ << ")"
            << " pins=" << pins_ << " (debugsol-active "
            << pins_debugsol_active_ << ")"
            << " prunes=" << prunes_ << " cascade=" << cascade_
            << " deep-evals=" << deep_evals_ << " deep-probes=" << deep_
            << " deep-infeasible=" << deep_infeasible_ << " time=" << time_
            << "s work=" << work_ << " deep-work=" << deep_work_
            << " lp-ticks=" << lp_ticks_ << "\n";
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

HighsInt lambdaProbeNode(HighsMipSolverData& md, HighsLambdaProbeWorker& worker,
                         HighsDomain& localdom, const std::vector<double>& sol,
                         HighsInt node_pos) {
  static const bool sabotage = hbs_env_on("HBS_LAMBDA_PROBE_SABOTAGE", false);
  HighsLambdaProbe& lp = md.lambda_probe_;
  if (worker.generation != lp.generation) {
    worker = HighsLambdaProbeWorker();
    worker.generation = lp.generation;
  }

  // Incremental skip: this node is a child of the last node probed in full
  // (same stack up to the node's start) and no pair dual column changed.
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
        dual_changed = !stack[k].isRow && lp.is_dual[stack[k].column];
      if (!dual_changed) {
        ++lp.inc_skipped_;
        return 0;
      }
    }
  }

  const double t0 = md.mipsolver.timer_.read();
  ++worker.evals;
  const bool exploring = worker.evals % HighsLambdaProbeWorker::kExplore == 0;
  const bool gated = worker.yieldGated();
  if (gated && worker.evals % worker.explore_every != 0) {
    ++lp.yield_skipped_;
    return 0;
  }
  ++lp.evals_;

  const double feastol = md.feastol;
  const HighsLp& model = *md.mipsolver.model_;
  const HighsInt np = md.numComplementarityPairs();
  std::vector<std::pair<HighsInt, HighsInt>> cand;  // (pair, dual column)
  int64_t nwitness = 0;
  for (HighsInt i = 0; i < np; ++i) {
    const auto pv = md.complementarityPairValue(i, sol, &localdom);
    if (!pv.valid || pv.dual_col < 0) continue;
    if (std::fabs(pv.primal) <= feastol) continue;
    if (localdom.col_upper_[pv.dual_col] <= feastol) continue;
    // The node LP point lies in the node's domain; with lambda_i = 0 there it
    // witnesses that the dual-side child is feasible, so no propagation can
    // refute it (up to cut-pool rows the LP does not carry): only the pairs
    // the LP violates are worth a probe.
    if (std::fabs(pv.dual) <= feastol) {
      ++nwitness;
      continue;
    }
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

  const int64_t w0 = localdom.getPropWork();
  int64_t nprobe = 0, ninf = 0, ncascade = 0, ntier1 = 0, ndeep = 0,
          ndeep_inf = 0;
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
    const size_t stack0 = stack.size();
    localdom.changeBound(chg, HighsDomain::Reason::branching());
    if (!localdom.infeasible()) localdom.propagate();
    if (!localdom.infeasible() && deepNow()) {
      // continue the same propagation to its fixpoint
      const int64_t wd = localdom.getPropWork();
      localdom.setPropagateRoundLimit(-1);
      localdom.propagate();
      localdom.setPropagateRoundLimit(1);
      const double dw = (double)(localdom.getPropWork() - wd);
      explore_work += dw;
      lp.deep_work_ += dw;
      worker.recordDeep(dw, localdom.infeasible());
      ++ndeep;
      if (localdom.infeasible()) ++ndeep_inf;
    } else {
      localdom.clearPropagationQueues();
    }
    const bool inf = localdom.infeasible();
    if (!inf) ncascade += (int64_t)(stack.size() - stack0 - 1);
    localdom.backtrack();
    return inf;
  };
  // The probes leave the domain as they found it, so the pins wait until the
  // last probe.  Pinning inside the loop barely changed a later verdict
  // (nodes 0.998 over 36 dev-set runs), and every later probe propagated
  // the pin and backtracked its consequences.
  std::vector<HighsInt> topin;
  localdom.setPropagateRoundLimit(1);
  for (const auto& c : cand) {
    const HighsInt dc = c.second;
    bool inf;
    if (localdom.upperBoundChangeInfeasible(dc, 0.0)) {
      // tier 1: lambda_i <= 0 crosses a row of lambda_i's own column at
      // the current activities -- the infeasibility the bound change itself
      // would flag, read without making it
      inf = true;
      ++ntier1;
    } else {
      const HighsDomainChange lam_zero(0.0, dc, HighsBoundType::kUpper);
      inf = refuted(lam_zero);
    }
    ++nprobe;
    if (inf) ++ninf;
    if (inf || (sabotage && topin.empty())) topin.push_back(c.first);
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
#ifdef HIGHS_DEBUGSOL
    // coverage of the DebugSol check: pins made while it is live
    if (md.debugSolution.debugSolActive) ++lp.pins_debugsol_active_;
#endif
  }

  lp.tier1_ += ntier1;
  lp.deep_ += ndeep;
  lp.deep_infeasible_ += ndeep_inf;
  if (ndeep > 0) ++lp.deep_evals_;
  lp.witnessed_ += nwitness;
  lp.probes_ += nprobe;
  lp.infeasible_ += ninf;
  lp.cascade_ += ncascade;
  lp.pins_ += nfix;
  worker.recordYield(gated, nfix);
  worker.probe_n =
      HighsLambdaProbeWorker::kYieldDecay * worker.probe_n + (double)nprobe;
  worker.pin_n =
      HighsLambdaProbeWorker::kYieldDecay * worker.pin_n + (double)nfix;

  if (nfix == 0 && !localdom.infeasible()) {
    worker.last_pos = (HighsInt)stack.size();
    if (!stack.empty()) worker.last_chg = stack.back();
  } else {
    worker.last_pos = -1;
  }
  const double w = (double)(localdom.getPropWork() - w0) + (double)np;
  worker.work += w;
  lp.work_ += w;
  lp.time_ += md.mipsolver.timer_.read() - t0;
  return nfix;
}
