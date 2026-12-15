/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Root primal stack, MIP side (beers/mip/root_primal.hpp,
// beers/docs/heuristics.md "Root primal stack"): complementarity RINS
// (bilevel_clns) and the lambda overlay on the root LP point (bilevel_root_dual_overlay).
// Kept out of the stock HighsMipSolverData / HighsPrimalHeuristics
// translation units, which only carry the call sites.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iomanip>
#include <sstream>
#include <vector>

#include "beers/util/det_effort.hpp"
#include "beers/mip/root_primal.hpp"
#include "beers/util/log_layout.hpp"
#include "beers/mip/LambdaCleanup.h"
#include "beers/node/default_node_relaxation.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsPrimalHeuristics.h"
#include "mip/HighsSearch.h"

using namespace beers::mip;

bool HighsMipSolverData::runComplementarityLnsLadder(HighsMipWorker& worker) {
  // COMPLEMENTARITY RINS (bilevel_clns, default on): pin the pairs on which
  // the incumbent and the cut-free root LP agree and search the restricted
  // pair tree (HighsPrimalHeuristics::complementarityLns).  Root only, before
  // the first node.  Relaxation ladder (clns_ladder, unpin fractions): a
  // neighbourhood searched EXHAUSTIVELY is retried with the least confident
  // pins dropped; a run that hits its node/effort cap ends the ladder.  One
  // budget (clns_time, budget seconds: effort seconds under
  // BEERS_DETERMINISTIC, see complementarityLns) over the whole ladder.
  const auto& rpc = beers::core::root_primal_config();
  // The umbrella bilevel_root_heuristics=off switches it off too.
  if (!mipsolver.options_mip_->bilevel_clns ||
      !mipsolver.options_mip_->bilevel_root_heuristics ||
      mipsolver.submip || numComplementarityPairs() == 0 ||
      num_nodes != num_nodes_before_run)
    return false;
  // The LP point is the root LP optimum before any cut (firstlpsol), not the
  // cut-strengthened rootlpsol.  Complementarity intersection cuts cut off
  // the root vertex, and the re-solve lands on a point that decides fewer
  // pairs the way the incumbent does (general30-20-20-20-20-4 under -r
  // mip-lp: 42 instead of 50 pins); the larger neighbourhood ends at the
  // dry-node stop where the cut-free one is searched exhaustively and
  // publishes the near-optimal point.  The point only chooses the pins: the
  // search LP still carries the cuts.  An LP that did not finish leaves no
  // relaxation point to agree with.
  if (!firstlp_solved_ || firstlpsol.size() != (size_t)mipsolver.numCol())
    return false;
  const double effort0 = root_primal_.clns_effort_;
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
    const double left = rpc.clns_time - (root_primal_.clns_effort_ - effort0);
    if (left <= 0) break;
    // Universal early exit: the incumbent already closes the root gap
    // by the solver's own criterion (evaluateRootLp's prune test).
    if (lower_bound > optimality_limit) {
      if (::beers::core::root_primal_log())
        printf("[clns] lane=rins result=skip-at-bound unpin=%.2f "
               "ub_before=%.10g lb=%.10g time=0.000\n",
               f, upper_bound, lower_bound);
      break;
    }
    const std::vector<double> inc = incumbent;
    clns_ran = true;
    const int res = heuristics.complementarityLns(
        worker, inc, firstlpsol, rpc.clns_nodes, left, f);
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

void HighsMipSolverData::runGuessedCutoffSubMip(
    HighsMipWorker& worker, const std::atomic<bool>* tree_stop) {
  // GUESSED-CUTOFF SUB-MIP.  On a pair model with integer columns a good
  // enough cutoff makes the cutoff-driven reductions (presolve, the
  // complementarity probe) collapse the model: interKP-400-100-4-4 -r mip-lp
  // solves in about 2 300 nodes under any cutoff up to 6 500 and in millions
  // above 7 000 (optimum 4 755).  The tree reaches such a cutoff only when an
  // incumbent below it turns up, after 5k to 2M nodes depending on the seed.
  // This heuristic solves the whole model as a work-limited sub-MIP under a
  // GUESSED objective bound halfway between the dual bound and the cutoff,
  // so the collapse happens inside the sub-MIP.  A sub-MIP that ends
  // Infeasible refutes its guess: the next call guesses halfway between that
  // guess and the cutoff instead (guessed_cutoff_refuted_), as long as the
  // refuted guess lies between the dual bound and the cutoff.  A point that
  // closes a quarter of the gap at the call asks for a restart
  // (consumeGuessedCutoffRestart, checked where the incumbent trigger is),
  // which hands the new cutoff to the restarted root's reductions.
  //
  // Soundness: the guess is not a valid cutoff.  Everything the sub-MIP
  // learns under it (bounds, cuts, conflicts, its infeasibility) stays in its
  // own HighsMipSolverData; only a feasible point leaves it, through
  // trySolution and the bilevel feasibility check every sub-MIP point passes
  // (solveSubMip).  An Infeasible sub-MIP only moves the next guess, which
  // steers the heuristic and bounds nothing.  It is not used as a dual
  // bound: on a pair model the status is not always a complete search (a
  // sub-MIP whose stored point fails the original-space check can end
  // Infeasible, HighsMipSolver::run), and a guess stays more than the
  // optimality tolerance below the incumbent (kMinRelGap), so a bound at it
  // would not close a tree on its own.
  //
  // Schedule, in LP iterations outside heuristics (the solve's work): a call
  // runs when the work reaches 50 000, then four times the work at the
  // previous call.  A call may spend a tenth of the work so far, divided by
  // four for each call in a row before it that found no better point, so
  // under a standing incumbent every call after a miss gets the allowance of
  // the call before it while the work quadruples.  A call that finds a point
  // resets the share, and so does a tree incumbent that has closed a quarter
  // of the gap the last call ended with (the incumbent trigger's share).  A
  // solve that ends before 50 000 iterations never pays, and the calls up to
  // a hit take at most 2/15 of the work.
  //
  // The calls that find nothing are where the cost goes: on the
  // assignment-interdiction instances the incumbent is optimal from the
  // first call, the gap is all in the dual bound, and each call searches its
  // whole allowance below an optimal incumbent.  Nothing the sub-MIP sees
  // early tells such a call from the weish11.dat-50 and mod010 calls that
  // find their point late in a full allowance, so the schedule bounds the
  // loss, and it reads the tree: a miss under an incumbent that stays near
  // suggests the incumbent is optimal, while a large tree improvement says
  // it was not.  Every hit measured after a miss but one came after the tree
  // had closed 0.42 to 0.75 of the gap of the call before (mod010,
  // K5050W15.KNP, plusBCPIns_15_9_4); the improvements between misses on the
  // assignment instances close 0.03 to 0.36 of it, mostly under 0.3.  The
  // exception, general20-20-20-20-20-8 at seed 1, needs 322 734 iterations
  // in its fourth call after a 0.0008 improvement and is given up.  The
  // collapse wins need little (K5050W15.KNP's third call finds 4 610 in 32
  // sub-MIP LP iterations), the others a full allowance.
  //
  // The tree checks the schedule once per plunge, outside the stock
  // heuristic budget, and the sub-MIP's iterations go to their own counter
  // (guessed_cutoff_lp_iterations_): a call that finds nothing leaves the
  // solve's LP and heuristic counts, and so the stock heuristics' budget, as
  // they are.  The allowance is charged first with an estimate of the
  // sub-MIP's presolve and root, which LP iterations do not see, and the
  // call is skipped when that estimate alone exhausts it (a skipped call is
  // not a miss).  The rest is the sub-MIP's LP iteration limit: checked at
  // its limit checks and capping each of its simplex solves and nested
  // sub-MIPs at what is left (the last solve may finish a few iterations
  // past it: at most 19, 0.4 %, over 37 measured calls).  The sub-MIP does
  // not restart: a restart would repeat its presolve on a model already
  // presolved under the guess.  The work is deterministic at -j 1.
  //
  // At -j >= 2 only worker 0 calls it, inline in its plunge.  Worker 0 is
  // the one that runs the pauses, so the other workers keep plunging while
  // a call runs; a call on any other worker would park them all at the
  // next pause (the pause waits for every worker to leave its plunge) and
  // leave the tree on one thread until the call ends.  One caller also
  // keeps the schedule, the miss state and the refuted guess single-writer.
  // The tree's stop flag (tree_stop) is set when the other workers end the
  // tree (an infeasible global domain, or a node, leaf, time, memory or
  // objective-target limit): a call does not start once it is set, and a
  // running call ends at the sub-MIP's next limit check, or inside its
  // presolve or complementarity root probe, which poll the flag too, and
  // offers what point it has like any other.  The point waits in
  // worker 0's bound until the pause right after the plunge syncs it, and
  // the restart it asks for is served there.  The asynchronous tree's order
  // is not deterministic.
  //
  // Scope (guessedCutoffApplies): bilevel_guessed_cutoff_submip on, a main
  // MIP with integer columns and pairs, so a pair model without integer
  // columns (lp-lp without exact strong-duality rows) never runs it; the
  // literature preset turns the option off.  The restart its point
  // asks for is checked where the incumbent trigger is, independently of
  // bilevel_mixed_pair_restarts.
  constexpr int64_t kFirstWork = 50000;
  constexpr int64_t kGrowth = 4;
  constexpr int64_t kWorkShare = 10;
  // Setup charge: the sub-MIP's presolve and root on the model, in LP
  // iteration equivalents per nonzero (xuLarge600-7: about 4.5 s for 261 036
  // nonzeros at 3 800 main LP iterations per second; bmilplib_460_1: 3.0 s
  // for 207 623 at 4 900).
  constexpr double kSetupItersPerNonzero = 0.07;
  // No call while the incumbent is within this relative gap of the lower
  // end of the guess interval, the dual bound or a refuted guess (relative
  // to max(1, |incumbent|)): the guess would sit almost on the incumbent and
  // the cutoff-driven reductions have little left to gain.  1e-3 is ten
  // times the default mip_rel_gap.
  constexpr double kMinRelGap = 1e-3;
  constexpr double kGuessFraction = 0.5;
  if (!guessedCutoffApplies()) return;
  const int64_t work = int64_t(total_lp_iterations) -
                       int64_t(heuristic_lp_iterations);
  // The incumbent and bounds kept across calls are compared with the model
  // offset added: a restart moves the offset of the presolved objective.
  const double offset = mipsolver.model_->offset_;
  int64_t next = root_primal_.guessed_cutoff_next_work_.load(std::memory_order_relaxed);
  if (work < (next < 0 ? kFirstWork : next)) return;
  // At -j >= 2 this worker's own incumbent can be ahead of the synced one.
  const double ub = std::min(double(upper_bound), worker.upper_bound);
  const double lb = lower_bound;
  const double limit = std::min(double(upper_limit), worker.upper_limit);
  // The lower end of the guess interval: the dual bound, or the guess of the
  // last call whose sub-MIP ended Infeasible when that lies between the dual
  // bound and the cutoff, so a refuted guess is not tried again.
  const double refuted_stored = root_primal_.guessed_cutoff_refuted_.load();
  const double refuted = refuted_stored - offset;
  const double lo = refuted > lb && refuted < limit ? refuted : lb;
  if (limit == kHighsInf || lb == -kHighsInf || !(lb < limit) ||
      ub - lo < kMinRelGap * std::max(1.0, std::fabs(ub)))
    return;
  root_primal_.guessed_cutoff_next_work_.store(work * kGrowth, std::memory_order_relaxed);
  // A tenth of the work so far, divided by four for each call in a row that
  // found no better point (at most 4^10), unless the tree has since closed
  // the incumbent trigger's share of the gap the last call ended with.
  {
    const double last_ub = root_primal_.guessed_cutoff_last_ub_.load() - offset;
    const double last_lb = root_primal_.guessed_cutoff_last_lb_.load() - offset;
    if (last_ub == kHighsInf ||
        last_ub - ub >= kIncumbentRestartGapShare * (last_ub - last_lb))
      root_primal_.guessed_cutoff_misses_ = 0;
  }
  const int misses = std::min(root_primal_.guessed_cutoff_misses_.load(), 10);
  const int64_t allowance = work / (kWorkShare << (2 * misses));
  const int64_t setup =
      int64_t(kSetupItersPerNonzero * double(mipsolver.model_->a_matrix_.numNz()));
  if (setup >= allowance) {
    counters_.bookHeuristicSkip("Guessed cutoff", 'L', false,  // report
                                MipHeuristicTally::kOwnAccount);
    if (::beers::core::root_primal_log())
      printf("[guessed-cutoff] at work %lld: skipped, setup %lld >= allowance "
             "%lld\n", (long long)work, (long long)setup, (long long)allowance);
    return;
  }
  // A tree that has stopped since the plunge began does not pay the
  // sub-MIP's build, presolve and root (tree_stop is null at -j 1).
  if (tree_stop && tree_stop->load(std::memory_order_relaxed)) return;
  const double guess = lo + kGuessFraction * (limit - lo);
  // The line is flushed, so a reader of the log sees the call while it runs.
  if (::beers::core::root_primal_log()) {
    printf("[guessed-cutoff] start at work %lld node %lld: allowance %lld "
           "setup %lld guess %.10g\n",
           (long long)work, (long long)num_nodes, (long long)allowance,
           (long long)setup, guess);
    fflush(stdout);
  }
  const double t0 = mipsolver.timer_.read();
  const int64_t iters0 = counters_.guessed_cutoff_lp_iterations_;
  HighsDomain& dom = worker.getGlobalDomain();
  heuristics.solveSubMip(worker, *mipsolver.model_, firstrootbasis, 0.0,
                         dom.col_lower_, dom.col_upper_, kHighsIInf,
                         kHighsIInf, kHighsIInf, guess, allowance - setup,
                         tree_stop);

  // The point, if any: at -j 1 it is the synced incumbent already, at
  // -j >= 2 it is in this worker's bound until the next sync.
  const double ub_after = std::min(double(upper_bound), worker.upper_bound);
  if (ub_after < ub)
    root_primal_.guessed_cutoff_misses_ = 0;
  else
    ++root_primal_.guessed_cutoff_misses_;
  root_primal_.guessed_cutoff_last_ub_ = ub_after + offset;
  root_primal_.guessed_cutoff_last_lb_ = lb + offset;
  if (ub - ub_after >= kIncumbentRestartGapShare * (ub - lb))
    pair_restart_.requestGuessedCutoffRestart(ub_after);
  // Heuristics report: its unit is LP iterations; a sub-MIP that used its
  // whole allowance stopped on that cap.
  {
    const int64_t used = counters_.guessed_cutoff_lp_iterations_ - iters0;
    counters_.bookHeuristicRun(
        "Guessed cutoff", 'L', false, 0.0, mipsolver.timer_.read() - t0,
        ub_after < ub, ub_after < ub, ub_after + offset,
        used >= allowance - setup ? MipHeuristicTally::kCap
                                  : MipHeuristicTally::kOwn,
        heuristicPointInHand(ub, lb), MipHeuristicTally::kOwnAccount, used);
  }
  if (::beers::core::root_primal_log())
    printf("[guessed-cutoff] at work %lld node %lld: allowance %lld setup "
           "%lld sub-MIP LP iterations %lld guess %.10g lb %.10g ub_before "
           "%.10g ub_after %.10g time %.3f%s\n",
           (long long)work, (long long)num_nodes, (long long)allowance,
           (long long)setup,
           (long long)(counters_.guessed_cutoff_lp_iterations_ - iters0), guess, lb, ub,
           ub_after, mipsolver.timer_.read() - t0,
           root_primal_.guessed_cutoff_refuted_.load() != refuted_stored ? " infeasible"
                                                            : "");
}

void HighsMipSolverData::setupCandidateOneOpt() {
  // CANDIDATE ONE-OPT (bilevel_candidate_one_opt).  Before a candidate point
  // is offered, every integer column with an objective cost that no
  // complementarity pair holds and that is in no row of a row pair moves
  // towards its cheaper bound as far as its rows and bounds allow.  Such a
  // column is outside the follower's problem: moving it changes no pair and
  // no follower row, so the moved point stays feasible for the single-level
  // model whenever its rows hold.  It is offered through the ordinary
  // acceptance (addIncumbent), which re-checks it in the original space, and
  // the point as given follows when it is not taken.  Nothing else leaves
  // this step.
  //
  // Why: on the generalized-interdiction family each leader row has its own
  // binary that relaxes it (coefficient -1e5 in the row, objective cost
  // 1e5), so the objective counts relaxed leader rows in units of 1e5.  The
  // tree reaches a point that relaxes one row fewer only deep in the tree,
  // and the leaves it reaches on the way often hold a relaxing binary at 1
  // that their row does not need, because a branching fixed it there.  Such
  // a point costs a whole unit too much and is discarded when it does not
  // beat the incumbent, although the same point without that unit would.
  //
  // Scope: main MIP of a pair model with the option on.  A sub-MIP's points
  // are moved where the main solve receives them, so the step runs once per
  // point; a model without such columns (every lp-lp model) gets an empty
  // list and is not touched.
  root_primal_.one_opt_cols_.clear();
  root_primal_.one_opt_pair_row_.clear();
  const HighsLp& model = *mipsolver.model_;
  const auto& bl = model.bilevel_;
  if (!mipsolver.options_mip_->bilevel_candidate_one_opt || mipsolver.submip ||
      (bl.pairs.empty() && bl.row_pairs.empty()))
    return;
  const HighsInt ncol = model.num_col_;
  const HighsInt nrow = model.num_row_;
  std::vector<uint8_t> member(ncol, 0);
  for (const auto& p : bl.pairs) {
    if (p.first >= 0 && p.first < ncol) member[p.first] = 1;
    if (p.second >= 0 && p.second < ncol) member[p.second] = 1;
  }
  root_primal_.one_opt_pair_row_.assign(nrow, 0);
  for (const auto& p : bl.row_pairs) {
    if (p.first >= 0 && p.first < nrow) root_primal_.one_opt_pair_row_[p.first] = 1;
    if (p.second >= 0 && p.second < ncol) member[p.second] = 1;
  }
  const auto& A = model.a_matrix_;
  if (!A.isColwise() || model.integrality_.empty()) return;
  for (HighsInt j = 0; j < ncol; ++j) {
    if (member[j] || model.col_cost_[j] == 0.0 ||
        model.integrality_[j] != HighsVarType::kInteger)
      continue;
    bool free_of_pairs = true;
    for (HighsInt k = A.start_[j]; k < A.start_[j + 1]; ++k)
      if (root_primal_.one_opt_pair_row_[A.index_[k]]) {
        free_of_pairs = false;
        break;
      }
    if (free_of_pairs) root_primal_.one_opt_cols_.push_back(j);
  }
  if (root_primal_.one_opt_cols_.empty()) root_primal_.one_opt_pair_row_.clear();
}

bool HighsMipSolverData::candidateOneOpt(const std::vector<double>& sol,
                                         double solobj, double upper,
                                         std::vector<double>& moved,
                                         double& moved_obj) const {
  if (root_primal_.one_opt_cols_.empty()) return false;
  const HighsLp& model = *mipsolver.model_;
  const HighsInt nrow = model.num_row_;
  if ((HighsInt)sol.size() != model.num_col_ ||
      (HighsInt)ARstart_.size() != nrow + 1)
    return false;
  // Rows and bounds get only a rounding slack: a move that uses the
  // feasibility tolerance leaves the point on the tolerance in the presolved
  // model, which the original-space check of the acceptance rejects.
  constexpr double kRoundingSlack = 1e-9;
  // A column's value within the feasibility tolerance of an integer counts
  // as that integer; how far its bound lets it move towards cheaper.
  auto rounded = [&](HighsInt j, double& xr) {
    xr = std::round(sol[j]);
    return std::fabs(sol[j] - xr) <= feastol;
  };
  auto bound_room = [&](HighsInt j, double xr) {
    return model.col_cost_[j] > 0 ? xr - model.col_lower_[j]
                                  : model.col_upper_[j] - xr;
  };
  // The bounds alone limit the gain: when even the full move cannot bring
  // the point below the caller's upper bound, there is nothing to offer.
  double reach = solobj;
  for (HighsInt j : root_primal_.one_opt_cols_) {
    double xr;
    if (!rounded(j, xr)) continue;
    const double room = std::floor(bound_room(j, xr) + kRoundingSlack);
    if (room >= 1.0) reach -= std::fabs(model.col_cost_[j]) * room;
  }
  if (!(reach < upper)) return false;
  const auto& A = model.a_matrix_;
  std::vector<double> act(nrow, 0.0);
  std::vector<uint8_t> have(nrow, 0);
  auto activity = [&](HighsInt r) {
    if (!have[r]) {
      double a = 0.0;
      for (HighsInt k = ARstart_[r]; k < ARstart_[r + 1]; ++k)
        a += ARvalue_[k] * sol[ARindex_[k]];
      act[r] = a;
      have[r] = 1;
    }
    return act[r];
  };
  moved = sol;
  double delta = 0.0;
  for (HighsInt j : root_primal_.one_opt_cols_) {
    double xr;
    if (!rounded(j, xr)) continue;
    const double x0 = sol[j];
    const double dir = model.col_cost_[j] > 0 ? -1.0 : 1.0;
    double room = bound_room(j, xr) + kRoundingSlack;
    if (room < 1.0) continue;
    for (HighsInt k = A.start_[j]; k < A.start_[j + 1] && room >= 1.0; ++k) {
      const HighsInt r = A.index_[k];
      const double a = dir * A.value_[k];
      // The row's activity with this column at its rounded value.
      const double x = activity(r) + A.value_[k] * (xr - x0);
      if (a > 0 && model.row_upper_[r] < kHighsInf)
        room = std::min(room, (model.row_upper_[r] - x + kRoundingSlack) / a);
      else if (a < 0 && model.row_lower_[r] > -kHighsInf)
        room = std::min(room, (x - model.row_lower_[r] + kRoundingSlack) / -a);
    }
    // An infinite cheaper bound with no row to stop the move: no point.
    if (!std::isfinite(room)) continue;
    const double step = std::floor(room);
    if (step < 1.0) continue;
    moved[j] = xr + dir * step;
    for (HighsInt k = A.start_[j]; k < A.start_[j + 1]; ++k)
      act[A.index_[k]] = activity(A.index_[k]) + A.value_[k] * (moved[j] - x0);
    delta += model.col_cost_[j] * (moved[j] - x0);
  }
  if (!(delta < 0) || !(solobj + delta < upper)) return false;
  moved_obj = solobj + delta;
  return true;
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
  namespace lg = ::beers::util;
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
  if (!mipsolver.options_mip_->bilevel_root_dual_overlay ||
      !mipsolver.options_mip_->bilevel_root_heuristics)
    return;
  // At the first root LP only after a root LP of at least min_root effort
  // seconds.  The end-of-root call (no incumbent yet) is not gated: it
  // then preempts the no-point fallback (with a point the tree's node 0
  // repeats it anyway).
  //
  // min_root is the root LP above which the root heuristic pass, where its
  // root-LP DVS lane can run (no completion, bilevel_dvs_root_lp on), skips
  // that lane and, with no point in hand, runs the no-point fallback (up
  // to 30 s) early:
  // RootHeuristicPass::run_dvs_lane, 4 x the lane's default 1 s cap.  The
  // two numbers are separate literals and agree at the default only, and
  // at the first root LP the lane reads the root LP's effort without the
  // seed solve's ticks that firstlp_ticks_ includes.  The overlay is
  // limited to 2 % of the root LP's ticks in simplex ticks (its repair
  // 10 %) and runs before the pass: a point it finds is in hand when the
  // lane decides, so the fallback does not run.
  //
  // Where the completion runs, the pass does not change at min_root and
  // the overlay is cost when the completion closes the root anyway.  The
  // gate was 20 effort s for that reason (roots of 1-17 effort s:
  // neos-2746589-doon_0_100 +1.1 s, sing326/sing44_0_100 +0.8/+1.0 s).
  // At 4, the 434 set under -r lp-lp (2026-11-24) keeps every solved tree
  // and moves the root heuristic time both ways: +1 to +2 s on bab2,
  // sing326, sing44_0_100 and neos-934278_0_100, -6 to -10 s on
  // neos-957323_0_100 and neos-631710, -40 s summed over the set.  A root
  // LP that is answered faster (ex9: 37.5 -> 15 effort s with another LP
  // solver) falls below a gate of 20 and then pays the fallback or the
  // completion (12 to 24 s) for a root the overlay closes at once.
  const double min_root = 4.0;
  const size_t n = static_cast<size_t>(mipsolver.numCol());
  // Only a point of an LP that finished: one that did not (time limit,
  // iteration limit, error) leaves an interrupted simplex iterate in
  // firstlpsol / rootlpsol, which violates the presolved rows and bounds
  // outright (s100_0_100, supportcase19_0_100: row violations up to 1.4e5
  // after postsolve).
  if (origin == kExternalMipSolutionQueryOriginRootFirstLp &&
      firstlpsol.size() == n && firstlp_solved_ &&
      firstlp_ticks_ >= min_root * beers::core::det_ticks_per_sec())
    rootLambdaOverlay(firstlpsol, "first");
  else if (origin == kExternalMipSolutionQueryOriginEvaluateRootNode4 &&
           upper_bound == kHighsInf && rootlpsol.size() == n &&
           rootlp_solved_)
    rootLambdaOverlay(rootlpsol, "done");
}

void HighsMipSolverData::rootLambdaOverlay(const std::vector<double>& sol,
                                           const char* origin) {
  if (mipsolver.submip || !lambda_cleanup_.built)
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
  LambdaCleanupWorker& w = root_overlay_worker_;
  const double ticks0 = w.ticks();
  const double rticks0 = repair_ticks_;
  if (clamp_factor > 0.0) {
    w.clamp = true;  // every cleanup solve carries stop_tick as its deadline
    w.tick_budget = std::max(2e6, clamp_factor * firstlp_ticks_);
    w.stop_tick = w.lpEffort() + w.tick_budget;
  }
  if (complementarityFeasible(overlay)) {
    res = "lp-point";
  } else {
    std::vector<double> lc_dual, lc_float;
    const LambdaCleanup::Result r = lambda_cleanup_.run(
        *this, getDomain(), sol, root_overlay_worker_, lc_dual, &lc_float);
    if (r == LambdaCleanup::Result::kCleaned) {
      const LambdaCleanup& lc = lambda_cleanup_;
      for (size_t c = 0; c < lc.float_cols.size(); ++c) {
        const HighsInt mc = lc.float_cols[c];
        if (mc >= 0 && mc < (HighsInt)overlay.size() && c < lc_float.size())
          overlay[mc] = lc_float[c];
      }
      res = complementarityFeasible(overlay) ? "overlay" : "gap";
    } else if (r == LambdaCleanup::Result::kInfeasiblePrune) {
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
  // Heuristics report: the overlay books its LP work nowhere; the row
  // shows it (clean-up and repair ticks) with the clamp as its stop.
  {
    const double ticks = w.ticks() - ticks0 + repair_ticks_ - rticks0;
    const bool found = std::strncmp(res, "overlay", 7) == 0 ||
                       std::strncmp(res, "lp-point", 8) == 0;
    const bool accepted = upper_bound < ub0;
    counters_.bookHeuristicRun(
        "Root lambda overlay", 'D', false,
        ticks / beers::core::det_ticks_per_sec(),
        mipsolver.timer_.read() - t0, found, accepted,
        upper_bound + mipsolver.model_->offset_,
        clamp_factor > 0.0 && w.ticks() - ticks0 >= w.tick_budget
            ? MipHeuristicTally::kClamp
            : MipHeuristicTally::kOwn,
        heuristicPointInHand(ub0, lower_bound), MipHeuristicTally::kNoAccount);
  }
  if (beers::core::root_primal_log())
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
  const double addinc_t0 = md.counters_.addinc_time_, transform_t0 = md.counters_.transform_time_;
  const int64_t addinc_calls0 = md.root_primal_.addinc_calls_,
                addinc_impr0 = md.counters_.addinc_improving_;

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
  beers::DefaultNodeRelaxation* heurRelaxation =
      new beers::DefaultNodeRelaxation(heurlp);
  heur.setRelaxation(std::unique_ptr<beers::NodeRelaxation>(heurRelaxation));
  heurlp.changeColBoundsRange(0, num_col - 1, localdom.col_lower_.data(),
                              localdom.col_upper_.data());
  heurlp.flushDomain(localdom);
  localdom.clearChangedCols();
  heur.createNewNode();
  heur.setMinReliable(0);

  // BUDGET.  Under BEERS_DETERMINISTIC (default on) time_budget is in EFFORT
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
  const bool det = ::beers::core::det_effort();
  const double tps = ::beers::core::det_ticks_per_sec();
  const double k_tick = 0.77, k_rtick = 0.38, k_node = 825.0, k_publish = 38.0;
  const double lp_size = double(heurlp.numNonzeros() + heurlp.numRows() +
                                heurlp.numCols());
  // The node lambda-cleanup LPs of this search (its relaxation's own
  // LambdaCleanupWorker) are clamped like the node LPs; their usual
  // cost is small and inside the per-node charge, so their ticks are not
  // charged separately -- the clamp is what bounds the pathological case
  // (sing326_50_50: 90 s of cleanup LPs inside one 9-node dive).
  LambdaCleanupWorker& lcw = heurRelaxation->cleanupWorker();
  lcw.clamp = det;
  const double ticks0 = heurlp.effort();
  const double rticks0 = md.repair_ticks_;
  auto search_ticks = [&]() {
    return heurlp.effort() - ticks0;
  };
  auto effort = [&]() {
    if (!det) return mipsolver.timer_.read() - t0;
    const double work =
        k_tick * search_ticks() + k_rtick * (md.repair_ticks_ - rticks0) +
        k_node * std::sqrt(lp_size) * double(heur.getLocalNodes()) +
        k_publish * lp_size * double(md.root_primal_.addinc_calls_ - addinc_calls0);
    return work / tps;
  };
  // Only the global wall deadline may truncate deterministic work.
  auto out_of_budget = [&]() {
    return effort() >= time_budget ||
           mipsolver.timer_.read() >= mipsolver.options_mip_->time_limit;
  };
  // In det mode each dive's LPs get a work deadline (set per dive below):
  // a simplex solve stops once heurlp.effort() passes it (kWorkLimit).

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
  const bool active_before = md.root_primal_.clns_active_;
  md.root_primal_.clns_active_ = true;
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
      heurlp.setWorkDeadline(heurlp.effort() + left_ticks);
      lcw.tick_budget = left_ticks;
      lcw.stop_tick =
          (lcw.lp ? lcw.ticks() - lcw.ticks_retired : 0.0) + left_ticks;
    }
    // dive() takes an ABSOLUTE cumulative node limit (it tests
    // `nnodes >= nodeLim` against the search's running count), not a
    // remaining budget -- TreeSearchDriver converts the same way.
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
  md.root_primal_.clns_active_ = active_before;
  const int64_t nodes = heur.getLocalNodes();
  const int64_t iters = heur.getLocalLpIterations();
  worker.getHeurLpIterations() += iters;
  const double dt = mipsolver.timer_.read() - t0;
  const double eff = effort();
  md.root_primal_.clns_effort_ += eff;
  const bool improved = md.upper_bound < ub_before;
  // Heuristics report: a deadline stop with the budget spent is the
  // ladder's per-call cap, the node limit is its cap too; the dry window,
  // the bound and exhaustion are its own ends.
  {
    MipHeuristicTally::Stop stop = MipHeuristicTally::kOwn;
    if (std::strcmp(death, "deadline") == 0)
      stop = eff >= time_budget ? MipHeuristicTally::kCap
                                : MipHeuristicTally::kDeadline;
    else if (std::strcmp(death, "nodes") == 0)
      stop = MipHeuristicTally::kCap;
    md.counters_.bookHeuristicRun(
        "CLNS", 'N', true, eff, dt, improved, improved,
        md.upper_bound + mipsolver.model_->offset_, stop,
        heuristicPointInHand(ub_before, md.lower_bound),
        MipHeuristicTally::kOwnAccount);
  }
  // The probe runs once per incumbent improvement while no node has been
  // processed; the nested pass was suppressed above, and the improvement
  // must not arm a fresh probe pass either -- consume the gate.
  if (improved && ub_before < kHighsInf)
    md.compl_probe_.last_upper_limit = md.upper_limit;
  // one line per call with the heuristic's own cost
  if (::beers::core::root_primal_log())
    printf(
      "[clns] lane=rins result=%s end=%s unpin=%.2f ub_before=%.10g "
      "ub_after=%.10g pairs=%d pinned=%d skipped=%d free=%d nodes=%lld "
      "dives=%d iters=%lld addinc=%lld/%lld t_addinc=%.3f t_cert=%.3f "
      "ticks=%.4g rticks=%.4g size=%.0f eff=%.3f time=%.3f nodes_pub=%lld "
      "eff_pub=%.3f max_dry_nodes=%lld root_eff=%.3f\n",
      improved ? "published" : death, death, unpin_frac, ub_before,
      md.upper_bound, (int)npairs, n_pinned, n_skipped, n_free,
      (long long)nodes, dives, (long long)iters,
      (long long)(md.counters_.addinc_improving_ - addinc_impr0),
      (long long)(md.root_primal_.addinc_calls_ - addinc_calls0),
      md.counters_.addinc_time_ - addinc_t0, md.counters_.transform_time_ - transform_t0,
      search_ticks(), md.repair_ticks_ - rticks0, lp_size, eff, dt,
      (long long)nodes_pub, eff_pub, (long long)max_dry_nodes,
      md.firstlp_ticks_ / tps);
  return (improved ? 1 : 0) | (exhausted ? 2 : 0);
}

