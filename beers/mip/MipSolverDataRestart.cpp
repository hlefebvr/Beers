/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipSolverData written for Beers: the restart policy of
// pair models (the incumbent trigger, the guessed-cutoff request, the stock
// trigger gate) and the incumbent cutoff check that decides whether a
// restart can bring anything.  Their state is pair_restart_
// (beers/mip/PairRestartState.h).  The forked
// beers/forked/mip/HighsMipSolverData.cpp keeps the upstream members.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <vector>

#include "beers/mip/ProbePass.h"
#include "beers/util/det_effort.hpp"
#include "mip/HighsMipSolverData.h"

using beers::mip::CutoffCheckInput;
using beers::mip::CutoffCheckVerdict;
using beers::mip::IncumbentTriggerInput;
using beers::mip::PairRestartState;

bool HighsMipSolverData::isPurePairModel() const {
  return numintegercols == 0 &&
         (!mipsolver.model_->bilevel_.pairs.empty() ||
          !mipsolver.model_->bilevel_.row_pairs.empty());
}

bool HighsMipSolverData::mixedPairRestartsApply() const {
  return mipsolver.options_mip_->bilevel_mixed_pair_restarts &&
         !mipsolver.submip && numintegercols > 0 &&
         (!mipsolver.model_->bilevel_.pairs.empty() ||
          !mipsolver.model_->bilevel_.row_pairs.empty());
}

// A tree of a model with integer columns holds more than a pair tree does
// (integer fixings, pseudocosts).  Issue #87: the 0.5-cap losses on
// interdiction45-3 fired at 0.20-0.24 of the tree weight pruned; with 0.1 it
// solves 11 of 18 seeds against 8 (both-parts arm), and its remaining losses
// fire as early as the wins (0.006-0.055 against up to 0.097).  Chosen
// in-sample.
static constexpr double kMaxTreeWeightMixedRestart = 0.1;

// Pure-pair models never take the stock restart triggers (restartAllowed);
// their one restart path is this incumbent trigger.  We usually find the
// optimum at the root, so a ROOT restart has nothing new to work with; a
// large improvement found in the TREE gives presolve and the cutoff-driven
// root probe a new cutoff.  bilevel_pair_restarts=off turns it off.
// Pair models with integer columns take it too under
// mixedPairRestartsApply (bilevel_mixed_pair_restarts).
// (measurements: docs/restart_policy.md)
bool beers::mip::incumbentTriggerDue(const IncumbentTriggerInput& in) {
  const bool mixed = in.mixed;
  if (in.submip) return false;
  if (!(mixed || (in.pair_restarts && in.pure_pair))) return false;
  // The stall flag (a byte-identical rebuild) guards the level-based stock
  // triggers, which would re-fire on the unchanged state.  On a model with
  // integer columns the stock rebuild can come back unchanged while the tree
  // later finds a far better incumbent: the new cutoff is new material for
  // the root probe (it runs on any strictly better cutoff), and the cap
  // below bounds the restarts, so the mixed policy passes the flag here
  // (interKP-400-100-4-4 -r mip-lp, issue #87); the tree driver then
  // restarts only if the cutoff decides something (incumbentCutoffDecides,
  // issue #271).
  if (!in.allow_restart || (in.rebuild_stalled && !mixed)) return false;
  if (in.presolve_off) return false;
  // kIncumbentRestartGapShare: share of the gap at tree start, ref_ub -
  // ref_lb, the incumbent must have closed since then (a primal-only test
  // against a fixed yardstick); max_restarts: cap on
  // incumbent-triggered restarts per solve; max_treewt: skip once this much
  // tree weight is pruned (the tree is nearly done and a rebuild would throw
  // it away).
  constexpr HighsInt max_restarts = 2;
  constexpr double max_treewt = 0.5;
  if (in.incumbent_restarts >= max_restarts) return false;
  if (in.ref_ub == kHighsInf || !(in.upper_bound < in.ref_ub)) return false;
  if (in.pruned_treeweight >=
      (mixed ? kMaxTreeWeightMixedRestart : max_treewt))
    return false;
  const double gap = in.ref_ub - in.ref_lb;
  if (!(gap > 0) || gap == kHighsInf) return false;
  return in.ref_ub - in.upper_bound >=
         HighsMipSolverData::kIncumbentRestartGapShare * gap;
}

bool HighsMipSolverData::pairIncumbentRestartDue(double ref_ub,
                                                 double ref_lb) const {
  IncumbentTriggerInput in;
  in.submip = mipsolver.submip;
  in.mixed = mixedPairRestartsApply();
  in.pair_restarts = mipsolver.options_mip_->bilevel_pair_restarts;
  in.pure_pair = isPurePairModel();
  in.allow_restart = mipsolver.options_mip_->mip_allow_restart;
  in.presolve_off = mipsolver.options_mip_->presolve == kHighsOffString;
  in.rebuild_stalled = pair_restart_.rebuild_stalled;
  in.incumbent_restarts = pair_restart_.incumbent_restarts;
  in.ref_ub = ref_ub;
  in.ref_lb = ref_lb;
  in.upper_bound = upper_bound;
  in.pruned_treeweight = double(pruned_treeweight);
  return beers::mip::incumbentTriggerDue(in);
}

// Whether pair p (the flat index space of numComplementarityPairs: column
// pairs first, then row pairs) is resolved under the given bounds: its
// primal member pinned at the reference bound, or its dual at zero.  The
// same tests the probe uses to skip a pair.
static bool pairResolvedUnder(const HighsLp& model, size_t p,
                              const std::vector<double>& col_lower,
                              const std::vector<double>& col_upper,
                              const std::vector<double>& row_lower,
                              const std::vector<double>& row_upper,
                              double feastol) {
  const auto& pairs = model.bilevel_.pairs;
  if (p < pairs.size()) {
    const auto& pr = pairs[p];
    if (col_upper[pr.second] <= feastol) return true;
    return pr.at_upper ? col_lower[pr.first] >= pr.bound_val - feastol
                       : col_upper[pr.first] <= pr.bound_val + feastol;
  }
  const auto& rp = model.bilevel_.row_pairs[p - pairs.size()];
  if (col_upper[rp.second] <= feastol) return true;
  return rp.at_upper ? row_lower[rp.first] >= rp.bound_val - feastol
                     : row_upper[rp.first] <= rp.bound_val + feastol;
}

bool beers::mip::cutoffCheckIntegersDecide(double inactive_integer_percent) {
  return inactive_integer_percent >= PairRestartState::kDecidedPercent;
}

bool beers::mip::cutoffCheckPairsDecide(HighsInt resolved_pairs,
                                        HighsInt open_pairs) {
  const double needed =
      0.01 * PairRestartState::kDecidedPercent * double(open_pairs);
  return resolved_pairs >= needed;
}

CutoffCheckVerdict beers::mip::cutoffCheckVerdict(const CutoffCheckInput& in) {
  if (cutoffCheckPairsDecide(in.resolved_pairs, in.open_pairs))
    return CutoffCheckVerdict::kDecides;
  // The restarted root probes only under bilevel_root_probing; without it
  // the rebuild sees the global domain alone.
  if (!in.root_probing || in.upper_limit == kHighsInf)
    return CutoffCheckVerdict::kUndecided;
  if (in.probe_spent >= HighsMipSolverData::kComplProbeBudget)
    return CutoffCheckVerdict::kDecides;
  return CutoffCheckVerdict::kProbe;
}

// Issue #271.  The incumbent trigger fires on a share of the gap; whether
// the better incumbent's cutoff changes the model is a separate question.
// Once a rebuild has come back byte-identical and the global domain has not
// moved past the model's bounds since (cutoffCheckApplies), what a restart
// can bring is what the incumbent's cutoff resolves: the root probe under
// it, and the pairs the global domain has resolved.  The probe pass below is the one the
// restarted root would run, on the global domain instead of the rebuilt
// model (restart_policy.md has the measured agreement).  It is a probe pass
// like the root's: admitted while the probes' cumulative budget
// (kComplProbeBudget) lasts and booked to it, so a solve's check passes cost
// at most that budget plus one pass.  Without the budget the check cannot
// look, and the restart goes ahead as without the check.
bool HighsMipSolverData::incumbentCutoffDecides() {
  pair_restart_.clearCheck();
  if (beers::mip::cutoffCheckIntegersDecide(percentageInactiveIntegers())) {
    pair_restart_.check_open_pairs = -1;
    return true;
  }
  const HighsLp& model = *mipsolver.model_;
  const size_t num_pairs =
      model.bilevel_.pairs.size() + model.bilevel_.row_pairs.size();
  std::vector<size_t> open;
  open.reserve(num_pairs);
  for (size_t p = 0; p < num_pairs; ++p)
    if (!pairResolvedUnder(model, p, model.col_lower_, model.col_upper_,
                           model.row_lower_, model.row_upper_, feastol))
      open.push_back(p);
  pair_restart_.check_open_pairs = (HighsInt)open.size();
  if (open.empty()) return false;
  HighsDomain dom(getDomain());
  auto countResolved = [&]() {
    HighsInt n = 0;
    for (size_t p : open)
      if (pairResolvedUnder(model, p, dom.col_lower_, dom.col_upper_,
                            dom.row_lower_, dom.row_upper_, feastol))
        ++n;
    return n;
  };
  const HighsInt resolved_globally = countResolved();
  pair_restart_.check_decided_pairs = resolved_globally;
  const bool det_budget = ::beers::core::det_effort() &&
                          mipsolver.model_->bilevel_.from_bilevel_driver();
  CutoffCheckInput in;
  in.open_pairs = pair_restart_.check_open_pairs;
  in.resolved_pairs = pair_restart_.check_decided_pairs;
  in.root_probing = mipsolver.options_mip_->bilevel_root_probing;
  in.upper_limit = upper_limit;
  in.probe_spent = det_budget
                       ? compl_probe_.total_effort
                       : compl_probe_.total_time + pair_restart_.check_wall;
  const CutoffCheckVerdict verdict = beers::mip::cutoffCheckVerdict(in);
  if (verdict != CutoffCheckVerdict::kProbe)
    return verdict == CutoffCheckVerdict::kDecides;
  const double t0 = mipsolver.timer_.read();
  const double lp_work0 = compl_probe_.lp ? compl_probe_.lp->effort() : 0.0;
  const auto prop_work0 = dom.getPropWork();
  if (compl_probe_.lp) compl_probe_.lp->setObjectiveLimit(upper_limit);
  const std::vector<size_t> order = complementarityProbeOrder();
  std::atomic<bool> no_cancel{false};
  beers::mip::ProbePassConfig cfg;
  cfg.count_only = true;
  cfg.deadline = mipsolver.options_mip_->time_limit;
  const bool proved =
      probePass(dom, compl_probe_.lp.get(), upper_limit, order,
                complProbeStallLimit(num_pairs), no_cancel,
                pair_restart_.check_decisions, cfg,
                beers::mip::ProbePassOutputs());
  if (det_budget)
    compl_probe_.total_effort +=
        ((compl_probe_.lp ? compl_probe_.lp->effort() - lp_work0 : 0.0) +
         double(dom.getPropWork() - prop_work0)) /
        ::beers::core::det_ticks_per_sec();
  // The wall time stays out of compl_probe_.total_time (the report's root
  // line): the pass runs in the tree.  It counts against the wall budget through
  // pair_restart_.check_wall.
  pair_restart_.check_time = mipsolver.timer_.read() - t0;
  pair_restart_.check_wall += pair_restart_.check_time;
  if (!proved && !dom.infeasible() && !pair_restart_.check_decisions.empty())
    dom.propagate();
  if (proved || dom.infeasible()) {
    pair_restart_.check_proved = true;
    pair_restart_.check_decided_pairs = pair_restart_.check_open_pairs;
    pair_restart_.check_probe_pairs =
        pair_restart_.check_open_pairs - resolved_globally;
    return true;
  }
  pair_restart_.check_decided_pairs = countResolved();
  pair_restart_.check_probe_pairs =
      pair_restart_.check_decided_pairs - resolved_globally;
  return beers::mip::cutoffCheckPairsDecide(
      pair_restart_.check_decided_pairs, pair_restart_.check_open_pairs);
}

bool HighsMipSolverData::guessedCutoffApplies() const {
  return mipsolver.options_mip_->bilevel_guessed_cutoff_submip &&
         !mipsolver.submip && numintegercols > 0 &&
         (!mipsolver.model_->bilevel_.pairs.empty() ||
          !mipsolver.model_->bilevel_.row_pairs.empty());
}

// The guessed-cutoff sub-MIP's point asks for one restart of its own
// (runGuessedCutoffSubMip): the cutoff it brings is the one the
// cutoff-driven reductions need, and the incumbent trigger above may not
// see it -- its tree started without an incumbent (no reference), or its
// cap went to earlier tree points above the threshold.  The other
// conditions of the trigger apply.  The request is served once the synced
// incumbent has reached the point's objective: at -j >= 2 the point waits
// in its worker's buffer until a sync, and a point the serial acceptance
// rejects never restarts the tree.  Returns true and drops the request when
// it is served.
bool HighsMipSolverData::consumeGuessedCutoffRestart() {
  const double target = pair_restart_.guessedCutoffRequest();
  if (target == kHighsInf ||
      !(upper_bound <= target + feastol * std::max(1.0, std::fabs(target))) ||
      !guessedCutoffApplies() ||
      !mipsolver.options_mip_->mip_allow_restart ||
      mipsolver.options_mip_->presolve == kHighsOffString ||
      !(double(pruned_treeweight) < kMaxTreeWeightMixedRestart))
    return false;
  pair_restart_.dropGuessedCutoffRequest();
  return true;
}

bool HighsMipSolverData::restartAllowed() const {
  if (!mipsolver.options_mip_->mip_allow_restart) return false;
  // A previous restart's rebuild came back byte-identical (pair-carrying
  // models only): further level-triggered rebuilds from this state are dry
  // and the level-based trigger would re-fire them forever.  See
  // PairRestartState::rebuild_stalled.
  if (pair_restart_.rebuild_stalled) return false;
  // Pure complementarity model: no stock restart triggers (root fixing-rate
  // or tree huge-tree / vote).  Measured on the current code they almost
  // only fire at the root, where we usually already hold the optimum, and
  // do not pay; the one restart path for these models is the incumbent
  // trigger, pairIncumbentRestartDue.  MIP-LP models (numintegercols > 0)
  // keep stock behavior.  (measurements: docs/restart_policy.md)
  if (isPurePairModel()) return false;
  // The former bound-pair soundness quarantine (no restarts while bound-aware
  // column pairs are present) is retired: its trigger was root-caused to
  // implication RECORDING (row-bound stack entries harvested as column
  // bounds, now filtered in computeImplications), not the restart machinery.
  // (incident history: docs/restart_policy.md)
  return true;
}
