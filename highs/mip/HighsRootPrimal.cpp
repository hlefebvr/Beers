/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Root primal stack, MIP side (HBS_ROOT_PRIMAL: bilevel/core/root_primal.hpp,
// bilevel/docs/heuristics.md "Root primal stack"): complementarity RINS
// (HBS_CLNS) and the lambda overlay on the root LP point (HBS_ROOT_OVERLAY).
// Kept out of the stock HighsMipSolverData / HighsPrimalHeuristics
// translation units, which only carry the call sites.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iomanip>
#include <sstream>
#include <vector>

#include "bilevel/core/det_effort.hpp"
#include "bilevel/core/root_primal.hpp"
#include "bilevel/data/log_layout.hpp"
#include "mip/HighsLambdaCleanup.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsPrimalHeuristics.h"
#include "mip/HighsSearch.h"

bool HighsMipSolverData::runComplementarityLnsLadder(HighsMipWorker& worker) {
  // COMPLEMENTARITY RINS (HBS_CLNS, default on): pin the pairs on which
  // the incumbent and the root LP agree and search the restricted pair tree
  // (HighsPrimalHeuristics::complementarityLns).  Root only, before the
  // first node.  Relaxation ladder (HBS_CLNS_LADDER, unpin fractions): a
  // neighbourhood searched EXHAUSTIVELY is retried with the least confident
  // pins dropped; a run that hits its node/effort cap ends the ladder.  One
  // budget (HBS_CLNS_TIME, budget seconds: effort seconds under
  // HBS_DETERMINISTIC, see complementarityLns) over the whole ladder.
  const auto& rpc = highs::bilevel::core::root_primal_config();
  // Options::builtin_root_heuristics(false) reaches here as the HiGHS option
  // mip_bilevel_root_heuristics (AND with the env knob).
  if (!rpc.clns || !mipsolver.options_mip_->mip_bilevel_root_heuristics ||
      mipsolver.submip || numComplementarityPairs() == 0 ||
      num_nodes != num_nodes_before_run)
    return false;
  const double effort0 = clns_effort_;
  clns_ladder_budget_ = rpc.clns_time;
  clns_ladder_t0_ = mipsolver.timer_.read();
  // One Heuristics-table row for the whole ladder, printed below.  The ladder
  // runs AFTER the root chain's table (KktHeuristics::print_heuristics_table)
  // and BEFORE the complementarity probe, so its row goes between them: the
  // log reports the order things actually ran in.
  const double clns_ub_before = upper_bound;
  const double clns_t0 = mipsolver.timer_.read();
  bool clns_ran = false;
  bool clns_limit = false;
  for (double f : rpc.clns_ladder) {
    if (upper_limit == kHighsInf ||
        (HighsInt)incumbent.size() != mipsolver.numCol())
      break;
    const double left = rpc.clns_time - (clns_effort_ - effort0);
    if (left <= 0) break;
    // Universal early exit: the incumbent already closes the root gap
    // by the solver's own criterion (evaluateRootLp's prune test).
    if (lower_bound > optimality_limit) {
      if (rpc.log)
        printf("[clns] lane=rins result=skip-at-bound unpin=%.2f "
               "ub_before=%.10g lb=%.10g time=0.000\n",
               f, upper_bound, lower_bound);
      break;
    }
    const std::vector<double> inc = incumbent;
    clns_ran = true;
    const int res = heuristics.complementarityLns(
        worker, inc, rootlpsol, rpc.clns_nodes, left, f);
    heuristics.flushStatistics(mipsolver, worker);
    if (checkLimits()) {
      clns_limit = true;
      break;
    }
    if (!(res & 2)) break;
  }
  if (clns_ran)
    printComplementarityLnsRow(clns_ub_before,
                               mipsolver.timer_.read() - clns_t0);
  return clns_limit;
}

// The ladder's Heuristics-table row.  Geometry is
// KktHeuristics::print_heuristics_table's row loop: two spaces, the
// injection marker, the 17-wide name, the objective at ten significant
// digits (a root incumbent that IS the reported optimum must read as equal
// to it) and the seconds at four decimals.  CLNS publishes straight to
// upper_bound rather than through the chain's candidate injection, so the
// star means "this row moved the incumbent" -- which is the same thing the
// chain's star reports.
void HighsMipSolverData::printComplementarityLnsRow(double ub_before,
                                                    double secs) const {
  if (!mipsolver.options_mip_->output_flag) return;
  namespace lg = ::highs::bilevel::util;
  const bool improved = upper_bound < ub_before;
  std::ostringstream obj;
  // upper_bound is internal: minimization sense, model offset excluded.
  // Report it the way the display lines do (limitsToGap, printDisplayLine).
  if (improved)
    obj << std::setprecision(10)
        << (int)mipsolver.orig_model_->sense_ *
               (upper_bound + mipsolver.model_->offset_);
  else
    obj << "--";
  std::ostringstream t;
  t << std::fixed << std::setprecision(4) << secs;
  std::ostringstream row;
  row << "  " << (improved ? lg::log_accent("*") : std::string(" ")) << " "
      << std::left << std::setw(17) << "CLNS" << std::right << std::setw(16)
      << obj.str() << std::setw(10) << t.str() << "\n";
  highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo, "%s",
               row.str().c_str());
}

void HighsMipSolverData::rootLambdaOverlayAtHook(
    const ExternalMipSolutionQueryOrigin origin) {
  if (!highs::bilevel::core::root_primal_config().root_overlay ||
      !mipsolver.options_mip_->mip_bilevel_root_heuristics)
    return;
  // At the first root LP only after an expensive root LP (min_root effort
  // seconds) -- the regime where the root portfolio / lane / fallback cost
  // tens of seconds too (ex9_50_50: root LP 35 effort s, ex10_50_50 ~130).
  // Below it the portfolio finds such a point cheaply itself and the
  // overlay was pure cost on easy.txt / rest60 (root LP 1-17 effort s:
  // neos-2746589-doon_0_100 +1.1 s, sing326/sing44_0_100 +0.8/+1.0 s for
  // nothing).  The end-of-root call (no incumbent yet) is not gated: it
  // then preempts the no-point fallback (with a point the tree's node 0
  // repeats it anyway).
  const double min_root = 20.0;
  const size_t n = static_cast<size_t>(mipsolver.numCol());
  // Only a point of an LP that finished: one that did not (time limit,
  // iteration limit, error) leaves an interrupted simplex iterate in
  // firstlpsol / rootlpsol, which violates the presolved rows and bounds
  // outright (s100_0_100, supportcase19_0_100: row violations up to 1.4e5
  // after postsolve).
  if (origin == kExternalMipSolutionQueryOriginRootFirstLp &&
      firstlpsol.size() == n && firstlp_solved_ &&
      firstlp_ticks_ >= min_root * highs::bilevel::core::det_ticks_per_sec())
    rootLambdaOverlay(firstlpsol, "first");
  else if (origin == kExternalMipSolutionQueryOriginEvaluateRootNode4 &&
           upper_bound == kHighsInf && rootlpsol.size() == n &&
           rootlp_solved_)
    rootLambdaOverlay(rootlpsol, "done");
}

void HighsMipSolverData::rootLambdaOverlay(const std::vector<double>& sol,
                                           const char* origin) {
  if (mipsolver.submip || !lambdaCleanupEnabled() || !lambda_cleanup_.built)
    return;
  if (numComplementarityPairs() == 0 || getDomain().infeasible()) return;
  // Universal early exit: the incumbent already closes the root gap.
  if (upper_bound < kHighsInf && lower_bound > optimality_limit) return;
  const double t0 = mipsolver.timer_.read();
  const double feastol = mipsolver.options_mip_->mip_feasibility_tolerance;
  for (HighsInt c : integer_cols)
    if (std::fabs(sol[c] - std::round(sol[c])) > feastol) return;
  const double ub0 = upper_bound;
  const char* res = "no-cleanup";
  std::vector<double> overlay(sol);
  // Budget: the cleanup LP may spend clamp_factor = 0.02 x the root LP's
  // own simplex ticks, floored at 2e6 ticks (~0.01 effort
  // seconds), enforced as a tick clamp on its simplex (a clamped solve
  // falls back like an iteration-limit out); the certification repair LP
  // gets 5x that (presolved, ticks exclude the presolve).  Measured
  // unclamped: the cleanup LP of sing326_0_100 / sing44_0_100 ran 11 s
  // (root LP 3.8 s) for nothing.  The cleanups that produced an incumbent
  // on easy.txt + rest60 + miss99 used 0.005% (ex9/ex10_50_50) to 5% of
  // the root LP's ticks (ns1830653_0_100: 39%, dropped), their presolved
  // repairs 4-10% (neos-2746589-doon_0_100: 157%, dropped -- its root
  // closes anyway).  At 0.1 the clamped cleanups on noprim24's huge models
  // (neos-848589_0_100, neos-5114902-kasavu_50_50: 25-27 s each) summed to
  // 95 s for nothing.
  const double clamp_factor = 0.02;
  HighsLambdaCleanupWorker& w = root_overlay_worker_;
  const double ticks0 = w.ticks();
  const double rticks0 = repair_ticks_;
  if (clamp_factor > 0.0) {
    w.clamp = true;  // installed when the worker LP is (re)built
    w.tick_budget = std::max(2e6, clamp_factor * firstlp_ticks_);
    w.stop_tick =
        (w.lp ? w.lp->cumulativeSyntheticTick() : 0.0) + w.tick_budget;
  }
  if (complementarityFeasible(overlay)) {
    res = "lp-point";
  } else {
    std::vector<double> lc_dual, lc_float;
    const HighsLambdaCleanup::Result r = lambda_cleanup_.run(
        *this, getDomain(), sol, root_overlay_worker_, lc_dual, lc_float);
    if (r == HighsLambdaCleanup::Result::kCleaned) {
      const HighsLambdaCleanup& lc = lambda_cleanup_;
      for (size_t c = 0; c < lc.float_cols.size(); ++c) {
        const HighsInt mc = lc.float_cols[c];
        if (mc >= 0 && mc < (HighsInt)overlay.size() && c < lc_float.size())
          overlay[mc] = lc_float[c];
      }
      res = complementarityFeasible(overlay) ? "overlay" : "gap";
    } else if (r == HighsLambdaCleanup::Result::kInfeasiblePrune) {
      res = "infeasible";
    }
  }
  if (std::strcmp(res, "overlay") == 0 || std::strcmp(res, "lp-point") == 0) {
    // presolved-space objective; addIncumbent re-reads the transformed one
    double obj = 0.0;
    const std::vector<double>& cost = mipsolver.model_->col_cost_;
    for (size_t c = 0; c < cost.size() && c < overlay.size(); ++c)
      obj += cost[c] * overlay[c];
    // the certification repair LP (the overlay satisfies rows only to
    // feastol, so it always needs one) is clamped too: its first cold
    // solve cost 7 s on neos-2746589-doon_0_100 (root LP 1.1 s)
    if (clamp_factor > 0.0)
      repair_tick_cap_ = std::max(2e6, 5.0 * clamp_factor * firstlp_ticks_);
    addIncumbent(overlay, obj, kSolutionSourceBilevelLambdaOverlay);
    repair_tick_cap_ = kHighsInf;
    if (upper_bound >= ub0) res = std::strcmp(res, "overlay") == 0
                                      ? "overlay-rejected"
                                      : "lp-point-rejected";
  }
  if (highs::bilevel::core::root_primal_config().log)
    printf("[root-overlay] origin=%s result=%s ub_before=%.10g "
         "ub_after=%.10g lb=%.10g closed=%d ticks=%.4g rticks=%.4g "
         "root_ticks=%.4g time=%.3f\n",
         origin, res, ub0, upper_bound, lower_bound,
         int(upper_bound < kHighsInf && lower_bound > optimality_limit),
         w.ticks() - ticks0, repair_ticks_ - rticks0, firstlp_ticks_,
         mipsolver.timer_.read() - t0);
}

int HighsPrimalHeuristics::complementarityLns(
    HighsMipWorker& worker, const std::vector<double>& inc,
    const std::vector<double>& rootlp, int64_t node_limit, double time_budget,
    double unpin_frac) {
  HighsMipSolverData& md = *mipsolver.mipdata_;
  if (worker.getGlobalDomain().infeasible()) return 0;
  const HighsInt num_col = mipsolver.numCol();
  if ((HighsInt)inc.size() != num_col || (HighsInt)rootlp.size() != num_col)
    return 0;
  const HighsInt npairs = md.numComplementarityPairs();
  if (npairs == 0) return 0;
  const double tol = 1e-6;
  // Pin only when BOTH points decide the pair the same way (exactly one
  // zero side each); a doubly-zero pair in either point is degenerate there
  // and its pin is the usual wrong one (pinning the common zero side there
  // too measured 20/40 vs 35/52 on miss99 at 200 nodes).
  const double t0 = mipsolver.timer_.read();
  const double ub_before = md.upper_bound;
  const double addinc_t0 = md.addinc_time_, transform_t0 = md.transform_time_;
  const int64_t addinc_calls0 = md.addinc_calls_,
                addinc_impr0 = md.addinc_improving_;

  HighsPseudocost pscost(worker.getPseudocost());
  HighsSearch heur(worker, pscost);
  HighsDomain& localdom = heur.getLocalDomain();
  heur.setHeuristic(true);
  // Publish under CLNS's own letter instead of the generic "H": this dive is
  // a named bilevel lane, and "H" is also every stock HiGHS heuristic.
  heur.setHeuristicSource(kSolutionSourceBilevelComplRins);

  // zero-side mask of a pair value: bit 0 = dual side zero, bit 1 = primal
  auto zmask = [&](const HighsMipSolverData::ComplementarityPairValue& v) {
    int m = 0;
    if (std::fabs(v.dual) <= tol) m |= 1;
    if (std::fabs(v.primal) <= tol) m |= 2;
    return m;
  };
  auto tightens = [&](const HighsDomainChange& c) {
    if (c.isRow)
      return c.boundtype == HighsBoundType::kUpper
                 ? localdom.row_upper_[c.column] > c.boundval + tol
                 : localdom.row_lower_[c.column] < c.boundval - tol;
    return c.boundtype == HighsBoundType::kUpper
               ? localdom.col_upper_[c.column] > c.boundval
               : localdom.col_lower_[c.column] < c.boundval;
  };
  // Candidate pins with a confidence score: the smallest magnitude of the
  // OPPOSITE (nonzero) side over the two points.  A pair whose other side
  // is barely off zero is the likeliest wrong pin.
  struct Pin {
    double score;
    HighsDomainChange chg;
  };
  std::vector<Pin> cand;
  int n_free = 0;
  for (HighsInt i = 0; i < npairs; ++i) {
    const auto va = md.complementarityPairValue(i, inc);
    const auto vb = md.complementarityPairValue(i, rootlp);
    if (!va.valid || !vb.valid) continue;
    int m = zmask(va);
    const int mb = zmask(vb);
    if (m == 3 || mb == 3) m = 0;
    m &= mb;
    if (m == 0) {
      ++n_free;
      continue;
    }
    const double score = std::min(std::fabs(m == 1 ? vb.primal : vb.dual),
                                  std::fabs(m == 1 ? va.primal : va.dual));
    const HighsDomainChange pin =
        m == 1 ? HighsDomainChange{0.0, va.dual_col, HighsBoundType::kUpper}
        : va.is_row
            ? HighsDomainChange{va.row_boundval, va.row, va.row_boundtype,
                                true}
            : HighsDomainChange{va.col_boundval, va.primal_col,
                                va.col_boundtype};
    cand.push_back({score, pin});
  }
  // most confident first; drop the least confident unpin_frac
  std::stable_sort(cand.begin(), cand.end(), [](const Pin& x, const Pin& y) {
    return x.score > y.score;
  });
  const size_t n_unpin =
      std::min(cand.size(), (size_t)std::ceil(unpin_frac * cand.size()));
  cand.resize(cand.size() - n_unpin);
  n_free += (int)n_unpin;
  int n_pinned = 0, n_skipped = 0;
  for (const Pin& p : cand) {
    if (!tightens(p.chg)) {
      ++n_pinned;
      continue;
    }
    localdom.changeBound(p.chg, HighsDomain::Reason::branching());
    if (!localdom.infeasible()) localdom.propagate();
    if (localdom.infeasible()) {
      localdom.backtrack();
      ++n_skipped;
      continue;
    }
    ++n_pinned;
  }

  HighsLpRelaxation heurlp(worker.getLpRelaxation());
  heurlp.setMipWorker(worker);
  heurlp.setProfiling(mipsolver.profiling_);
  heurlp.setObjectiveLimit(worker.upper_limit);
  heurlp.setAdjustSymmetricBranchingCol(false);
  heur.setLpRelaxation(&heurlp);
  heurlp.getLpSolver().changeColsBounds(0, num_col - 1,
                                        localdom.col_lower_.data(),
                                        localdom.col_upper_.data());
  heurlp.flushDomain(localdom);
  localdom.clearChangedCols();
  heur.createNewNode();
  heur.setMinReliable(0);

  // BUDGET.  Under HBS_DETERMINISTIC (default on) time_budget is in EFFORT
  // seconds: deterministic work -- the search LP's simplex ticks, the
  // certification repair LPs' ticks, and a per-node and per-publish charge
  // scaled by the LP size -- at the calibrated tick rate, so the search (and
  // the point it publishes) is independent of machine load.  The -t deadline
  // is only a wall safety net there.  Otherwise time_budget is wall seconds.
  // Checked between dives, as the wall budget always was.
  //
  // Work model in tick-equivalents (one effort second = det_ticks_per_sec()
  // of them): k_tick * search-LP ticks + k_rtick * repair-LP ticks
  // + k_node * nodes * sqrt(sz) + k_publish * addIncumbent calls * sz, with
  // sz = nnz + rows + cols of the search LP.  Fit of the call wall on the M2
  // laptop (2026-09-25, ~150 CLNS calls over 50 instances, least squares on
  // log(predicted/actual)); rms log error 0.75, i.e. within the ~3x
  // tolerance det_effort.hpp documents.  Per family the median
  // predicted/actual is 0.8 on xuLarge -- the family where the budget binds
  // and CLNS earns its root optima -- 1.3 on interKP (futile searches that
  // run to the budget) and 1.7 on 2AP05 (searches that end exhausted, well
  // inside the budget).  A per-node charge linear in sz fits the whole set
  // slightly better but overcharges xuLarge ~1.5-2x.
  //
  // The search LP and this search's node lambda-cleanup LPs get a tick clamp
  // for what is left, so a single dive cannot overrun the budget: in wall
  // mode, where only the between-dive check exists, one 9-node dive on
  // sing326_50_50 spent 86-90 s (almost all in lambda-cleanup LPs) against
  // a 0.5 s budget.
  const bool det = ::highs::bilevel::core::det_effort();
  const double tps = ::highs::bilevel::core::det_ticks_per_sec();
  const double k_tick = 0.77, k_rtick = 0.38, k_node = 825.0, k_publish = 38.0;
  const HighsLp& slp = heurlp.getLpSolver().getLp();
  const double lp_size =
      double(slp.a_matrix_.numNz() + slp.num_row_ + slp.num_col_);
  // The node lambda-cleanup LPs of this search (its own
  // HighsLambdaCleanupWorker) are clamped like the node LPs; their usual
  // cost is small and inside the per-node charge, so their ticks are not
  // charged separately -- the clamp is what bounds the pathological case
  // (sing326_50_50: 90 s of cleanup LPs inside one 9-node dive).
  HighsLambdaCleanupWorker& lcw = heur.getLambdaCleanupWorker();
  lcw.clamp = det;
  const double ticks0 = heurlp.getLpSolver().cumulativeSyntheticTick();
  const double rticks0 = md.repair_ticks_;
  auto search_ticks = [&]() {
    return heurlp.getLpSolver().cumulativeSyntheticTick() - ticks0;
  };
  auto effort = [&]() {
    if (!det) return mipsolver.timer_.read() - t0;
    const double work =
        k_tick * search_ticks() + k_rtick * (md.repair_ticks_ - rticks0) +
        k_node * std::sqrt(lp_size) * double(heur.getLocalNodes()) +
        k_publish * lp_size * double(md.addinc_calls_ - addinc_calls0);
    return work / tps;
  };
  // Hard wall safety clamp relative to the budget (kHeurWallFactor; det
  // only -- in wall mode the budget IS wall), floored at 1 s like DVS's:
  // a small budget (heur_budget shrank it, or a tiny HBS_CLNS_TIME) must
  // not turn the safety net into a load-dependent stop of normal work.
  const double wall_factor = ::highs::bilevel::core::kHeurWallFactor;
  // Against the whole ladder when one is running (its budget and start),
  // else against this call.
  const double wall_budget =
      md.clns_ladder_budget_ > 0.0 ? md.clns_ladder_budget_ : time_budget;
  const double wall_t0 =
      md.clns_ladder_budget_ > 0.0 ? md.clns_ladder_t0_ : t0;
  auto out_of_budget = [&]() {
    return effort() >= time_budget ||
           mipsolver.timer_.read() >= mipsolver.options_mip_->time_limit ||
           (det && mipsolver.timer_.read() - wall_t0 >=
                std::max(1.0, wall_factor * wall_budget) + 0.05);
  };
  double stop_tick = kHighsInf;
  if (det) {
    Highs& hl = heurlp.getLpSolver();
    Highs* hp = &hl;
    hl.setCallback(
        [hp, &stop_tick](int, const std::string&, const HighsCallbackOutput*,
                         HighsCallbackInput* data_in, void*) {
          // assign both ways: the callback input persists across runs
          data_in->user_interrupt = hp->cumulativeSyntheticTick() > stop_tick;
        },
        nullptr);
    hl.startCallback(kCallbackSimplexInterrupt);
  }

  const char* death = "exhausted";
  bool exhausted = false;
  int dives = 0;
  // node count / effort at the last improving publish (-1: none)
  int64_t nodes_pub = -1;
  double eff_pub = -1.0;
  double ub_seen = md.upper_bound;
  int64_t max_dry_nodes = 0;  // most nodes between two improving publishes
  // Dry-node stop: end the rung once this many nodes passed since its
  // start or its last improving publish (a capped run: it ends the ladder).
  // 2AP05 rungs run to the 2000-node limit and publish late (1190-1828
  // nodes) or not at all.
  const int64_t dry_nodes = 100;
  // Publishes go through addIncumbent; clns_active_ suppresses the nested
  // probe pass and the node-cadence user-solution query for the duration.
  const bool active_before = md.clns_active_;
  md.clns_active_ = true;
  while (true) {
    if (out_of_budget()) {
      death = "deadline";
      break;
    }
    int64_t left = node_limit - heur.getLocalNodes();
    if (left <= 0) {
      death = "nodes";
      break;
    }
    {
      const int64_t dry_left =
          std::max<int64_t>(0, nodes_pub) + dry_nodes - heur.getLocalNodes();
      if (dry_left <= 0) {
        death = "dry";
        break;
      }
      left = std::min(left, dry_left);
    }
    ++dives;
    if (det) {  // the dive's LPs may spend what is left, and no more
      const double left_ticks =
          std::max(1.0, (time_budget - effort()) * tps / k_tick);
      stop_tick = heurlp.getLpSolver().cumulativeSyntheticTick() + left_ticks;
      lcw.tick_budget = left_ticks;
      lcw.stop_tick =
          (lcw.lp ? lcw.ticks() - lcw.ticks_retired : 0.0) + left_ticks;
    }
    // dive() takes an ABSOLUTE cumulative node limit (it tests
    // `nnodes >= nodeLim` against the search's running count), not a
    // remaining budget -- HighsTreeSearchDriver converts the same way.
    // Passing the remainder made the limit already true on entry after the
    // first dive, so each call processed a node or two and returned
    // kBranched: the rung's work was unchanged but it was split into ~n/2
    // dive() invocations, each repeating the per-dive setup.
    const HighsSearch::NodeResult r = heur.dive(heur.getLocalNodes() + left);
    if (md.upper_bound < ub_seen) {
      ub_seen = md.upper_bound;
      max_dry_nodes = std::max(max_dry_nodes,
                               heur.getLocalNodes() - std::max<int64_t>(0, nodes_pub));
      nodes_pub = heur.getLocalNodes();
      eff_pub = effort();
    }
    // Universal early exit: the incumbent now closes the root gap by the
    // solver's own criterion (the prune test of evaluateRootLp) -- nothing
    // this search can publish would be taken.
    if (md.lower_bound > md.optimality_limit) {
      death = "at-bound";
      break;
    }
    if (r == HighsSearch::NodeResult::kOpen) {
      death = "limit";
      break;
    }
    if (r == HighsSearch::NodeResult::kBranched) continue;  // node cap
    if (worker.getGlobalDomain().infeasible()) {
      death = "global-infeasible";
      break;
    }
    if (!heur.backtrack()) {
      exhausted = true;
      break;
    }
  }
  md.clns_active_ = active_before;
  const int64_t nodes = heur.getLocalNodes();
  const int64_t iters = heur.getLocalLpIterations();
  worker.getHeurLpIterations() += iters;
  const double dt = mipsolver.timer_.read() - t0;
  const double eff = effort();
  md.clns_time_ += dt;
  md.clns_effort_ += eff;
  const bool improved = md.upper_bound < ub_before;
  // The probe runs once per incumbent improvement while no node has been
  // processed; the nested pass was suppressed above, and the improvement
  // must not arm a fresh probe pass either -- consume the gate.
  if (improved && ub_before < kHighsInf)
    md.complprobeupperlimit = md.upper_limit;
  // one line per call with the heuristic's own cost
  if (::highs::bilevel::core::root_primal_config().log)
    printf(
      "[clns] lane=rins result=%s end=%s unpin=%.2f ub_before=%.10g "
      "ub_after=%.10g pairs=%d pinned=%d skipped=%d free=%d nodes=%lld "
      "dives=%d iters=%lld addinc=%lld/%lld t_addinc=%.3f t_cert=%.3f "
      "ticks=%.4g rticks=%.4g size=%.0f eff=%.3f time=%.3f nodes_pub=%lld "
      "eff_pub=%.3f max_dry_nodes=%lld root_eff=%.3f\n",
      improved ? "published" : death, death, unpin_frac, ub_before,
      md.upper_bound, (int)npairs, n_pinned, n_skipped, n_free,
      (long long)nodes, dives, (long long)iters,
      (long long)(md.addinc_improving_ - addinc_impr0),
      (long long)(md.addinc_calls_ - addinc_calls0),
      md.addinc_time_ - addinc_t0, md.transform_time_ - transform_t0,
      search_ticks(), md.repair_ticks_ - rticks0, lp_size, eff, dt,
      (long long)nodes_pub, eff_pub, (long long)max_dry_nodes,
      md.firstlp_ticks_ / tps);
  return (improved ? 1 : 0) | (exhausted ? 2 : 0);
}

