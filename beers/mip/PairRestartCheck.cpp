/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/PairRestartCheck.cpp
 * @brief The incumbent restart check of one tree search of a model with
 * complementarity pairs.
 */
#include "beers/mip/PairRestartCheck.h"

#include <cstdio>

#include "lp_data/HConst.h"
#include "lp_data/HighsOptions.h"
#include "mip/HighsDomain.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"

namespace beers {
namespace mip {

PairRestartCheck::PairRestartCheck(HighsMipSolver& mipsolver)
    : mip_(mipsolver),
      mipdata_(mipsolver.mipdata_.get()),
      options_mip_(mipsolver.options_mip_),
      log_sgn(mipsolver.orig_model_->sense_ == ObjSense::kMaximize ? -1.0
                                                                   : 1.0),
      pair_restart_ref_ub(kHighsInf),
      pair_restart_ref_lb(-kHighsInf),
      undecided_ub(kHighsInf) {}

void PairRestartCheck::start() {
  pair_restart_ref_ub = mipdata_->upper_bound;
  pair_restart_ref_lb = mipdata_->lower_bound;
}

bool PairRestartCheck::cutoffDecides(const char* trigger) {
  decided.clear();
  check_touched_domain = false;
  check_closed_tree = false;
  if (mipdata_->isPurePairModel() ||
      !mipdata_->pair_restart_.rebuild_stalled)
    return true;
  char buf[200];
  if (!mipdata_->pair_restart_.cutoffCheckApplies(
          *mip_.model_, mipdata_->getDomain(), mipdata_->feastol)) {
    std::snprintf(buf, sizeof buf,
                  ", no check: %d of %d columns tightened since the "
                  "unchanged rebuild",
                  (int)mipdata_->pair_restart_.check_tightened_cols,
                  (int)mip_.model_->num_col_);
    decided = buf;
    return true;
  }
  // The check's probe LP can accept a better incumbent during its pass;
  // that one has not been checked.
  const double checked_ub = mipdata_->upper_bound;
  const bool decides = mipdata_->incumbentCutoffDecides();
  const bool ran_pass = mipdata_->pair_restart_.check_time >= 0.0;
  check_touched_domain = ran_pass;
  if (mipdata_->pair_restart_.check_open_pairs < 0)
    std::snprintf(buf, sizeof buf, ", %.1f%% of the integer columns fixed",
                  mipdata_->percentageInactiveIntegers());
  else if (mipdata_->pair_restart_.check_open_pairs == 0)
    std::snprintf(buf, sizeof buf,
                  ", no open pairs, %.1f%% of the integer columns fixed",
                  mipdata_->percentageInactiveIntegers());
  else if (ran_pass)
    std::snprintf(buf, sizeof buf,
                  ", %d of %d open pairs resolved, %d of them by the "
                  "probe pass under the cutoff (%.2fs)",
                  (int)mipdata_->pair_restart_.check_decided_pairs,
                  (int)mipdata_->pair_restart_.check_open_pairs,
                  (int)mipdata_->pair_restart_.check_probe_pairs,
                  mipdata_->pair_restart_.check_time);
  else
    std::snprintf(buf, sizeof buf,
                  ", %d of %d open pairs resolved in the global domain, "
                  "no probe pass",
                  (int)mipdata_->pair_restart_.check_decided_pairs,
                  (int)mipdata_->pair_restart_.check_open_pairs);
  decided = buf;
  std::snprintf(buf, sizeof buf, ", %d of %d columns tightened",
                (int)mipdata_->pair_restart_.check_tightened_cols,
                (int)mip_.model_->num_col_);
  decided += buf;
  auto closeTree = [&]() {
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "[pair-restart] %s check at node %lld%s: incumbent %.10g, "
                 "the probe proves no better solution; tree closed\n",
                 trigger, (long long)mipdata_->num_nodes, check_site,
                 log_sgn * (checked_ub + mip_.model_->offset_));
    mipdata_->getDomain().markInfeasible();
    check_closed_tree = true;
  };
  // The pass proved that no solution beats the incumbent: the tree is
  // done, and a restart would only re-prove it at the rebuilt root.
  if (decides && mipdata_->pair_restart_.check_proved) {
    closeTree();
    return false;
  }
  if (decides) return true;
  highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
               "[pair-restart] %s check at node %lld%s: incumbent %.10g, "
               "pruned tree weight %.3f%s; no restart\n",
               trigger, (long long)mipdata_->num_nodes, check_site,
               log_sgn * (checked_ub + mip_.model_->offset_),
               double(mipdata_->pruned_treeweight), decided.c_str());
  // The pass's column decisions hold for every solution better than the
  // incumbent (each refutes one side under the cutoff, given the global
  // domain and the decisions before it), so the tree keeps them.  Its row
  // pins stay out: the global domain takes row bounds only at the root.
  // (measurements: restart_policy.md)
  HighsDomain& gdom = mipdata_->getDomain();
  for (const HighsDomainChange& d :
       mipdata_->pair_restart_.check_decisions) {
    if (gdom.infeasible()) break;
    if (!d.isRow) gdom.changeBound(d, HighsDomain::Reason::unspecified());
  }
  if (!gdom.infeasible()) gdom.propagate();
  // Decisions that propagate to an empty domain prove it as well.
  if (gdom.infeasible()) closeTree();
  undecided_ub = checked_ub;
  return false;
}

bool PairRestartCheck::due() {
  if (mipdata_->consumeGuessedCutoffRestart()) {
    if (!cutoffDecides("guessed-cutoff")) return false;
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "[pair-restart] guessed-cutoff trigger at node %lld: "
                 "incumbent %.10g, pruned tree weight %.3f%s\n",
                 (long long)mipdata_->num_nodes,
                 log_sgn * (mipdata_->upper_bound + mip_.model_->offset_),
                 double(mipdata_->pruned_treeweight), decided.c_str());
    return true;
  }
  if (!mipdata_->pairIncumbentRestartDue(pair_restart_ref_ub,
                                         pair_restart_ref_lb) ||
      !(mipdata_->upper_bound < undecided_ub))
    return false;
  if (!cutoffDecides("incumbent")) return false;
  const double off = mip_.model_->offset_;
  highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
               "[pair-restart] incumbent trigger at node %lld: %.10g -> "
               "%.10g (%.1f%% of the tree-start gap to %.10g), pruned "
               "tree weight %.3f%s\n",
               (long long)mipdata_->num_nodes,
               log_sgn * (pair_restart_ref_ub + off),
               log_sgn * (mipdata_->upper_bound + off),
               100.0 * (pair_restart_ref_ub - mipdata_->upper_bound) /
                   (pair_restart_ref_ub - pair_restart_ref_lb),
               log_sgn * (pair_restart_ref_lb + off),
               double(mipdata_->pruned_treeweight), decided.c_str());
  ++mipdata_->pair_restart_.incumbent_restarts;
  return true;
}

}  // namespace mip
}  // namespace beers
