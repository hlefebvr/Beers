/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/RootPrimalState.h
 * @brief The state of the Beers primal heuristics that HighsMipSolverData
 * holds across calls: the guessed-cutoff sub-MIP's schedule and memory,
 * the candidate one-opt's columns, and the complementarity LNS ladder's
 * effort meter, its count of offered points and its flag.  The heuristics'
 * report-only tallies are in MipCounters.
 *
 * The heuristics themselves are members of HighsMipSolverData and
 * HighsPrimalHeuristics in RootPrimal.cpp (runComplementarityLnsLadder,
 * complementarityLns, runGuessedCutoffSubMip, setupCandidateOneOpt,
 * candidateOneOpt); they read the solver's options, model, bounds and LP.
 * The restart request of the guessed-cutoff sub-MIP belongs to the restart
 * policy (PairRestartState).
 */
#ifndef BEERS_MIP_ROOT_PRIMAL_STATE_H_
#define BEERS_MIP_ROOT_PRIMAL_STATE_H_

#include <atomic>
#include <cstdint>
#include <vector>

#include "lp_data/HConst.h"
#include "util/HighsInt.h"

namespace beers {
namespace mip {

// Held once per HighsMipSolverData (its root_primal_); a sub-MIP constructs
// its own at the initial values below.  No member is reset during a solve
// except the candidate one-opt's columns, which setupCandidateOneOpt
// rebuilds at every runSetup.  Threads are stated per member.
struct RootPrimalState {
  // The guessed-cutoff sub-MIP (runGuessedCutoffSubMip, called by the tree
  // search: by the serial tree's worker, and in the asynchronous tree by
  // worker 0 only, whose loop runs on the solving thread).  That call and
  // the sub-MIP it starts (HighsPrimalHeuristics::solveSubMip) write these
  // members (its LP iterations are a tally in MipCounters).  They come
  // first and clns_active_ comes last: worker 0
  // writes them in the tree, while every tree worker reads clns_active_ at
  // every node when a heuristic hook is installed, and the members between
  // keep the two more than a cache line apart.  No tree worker writes the
  // members around root_primal_ in HighsMipSolverData (the root LP
  // snapshot before it, the probe state after it).
  //
  // The call runs when the solve's LP work (iterations outside
  // heuristics) has reached guessed_cutoff_next_work_, which each call
  // moves on (-1: the first milestone).
  std::atomic<int64_t> guessed_cutoff_next_work_{-1};
  // Guessed-cutoff calls in a row that found no better point: each divides
  // the share of the next call by four.  A call that finds one resets it,
  // and so does a tree incumbent that has closed
  // HighsMipSolverData::kIncumbentRestartGapShare of the gap the last call
  // ended with (guessed_cutoff_last_ub_ and guessed_cutoff_last_lb_, with
  // the model offset added).
  std::atomic<int> guessed_cutoff_misses_{0};
  std::atomic<double> guessed_cutoff_last_ub_{kHighsInf};
  std::atomic<double> guessed_cutoff_last_lb_{-kHighsInf};
  // The guess of the last guessed-cutoff call whose sub-MIP ended
  // Infeasible (no point below the guess), with the model offset added
  // (set in solveSubMip).  The next guess is formed above it while it lies
  // between the dual bound and the cutoff.
  std::atomic<double> guessed_cutoff_refuted_{-kHighsInf};

  // Candidate one-opt (bilevel_candidate_one_opt, RootPrimal.cpp): before a
  // candidate point is offered, every integer column with an objective cost
  // that no complementarity pair holds and that is in no row of a row pair
  // moves towards its cheaper bound as far as its rows allow.
  // one_opt_cols_ lists those columns of the current presolved model (empty
  // in sub-MIPs and with the option off) and one_opt_pair_row_ marks the
  // rows of row pairs; setupCandidateOneOpt rebuilds both at every runSetup,
  // on the solving thread before any tree worker runs.  Tree workers read
  // one_opt_cols_ when they offer a point (HighsMipWorker::addIncumbent).
  // in_one_opt_ marks the offer of a moved point to addIncumbent, which
  // clears it on entry: that offer is not moved again or counted twice, and
  // the points published inside it are offered as usual (solving thread
  // only).
  std::vector<HighsInt> one_opt_cols_;
  std::vector<uint8_t> one_opt_pair_row_;
  bool in_one_opt_ = false;

  // Complementarity LNS (bilevel_clns, HighsPrimalHeuristics::
  // complementarityLns, run by runComplementarityLnsLadder at the root
  // before the tree, on the solving thread).  Cumulative budget units of
  // complementarityLns: the ladder's budget
  // (root_primal_config().clns_time) is charged with it.
  double clns_effort_ = 0.0;
  // Calls of HighsMipSolverData::addIncumbent (a moved one-opt offer is
  // not counted): complementarityLns charges the calls its search makes to
  // its effort meter, and the [clns] line prints them.  The reader takes
  // before/after deltas, so the count stays cumulative: runSetup, which an
  // internal restart calls in the middle of the root evaluation, does not
  // reset it.  addIncumbent runs on the solving thread only (tree workers
  // buffer their points while the parallel lock is on).
  int64_t addinc_calls_ = 0;
  // Set while the heuristic HighsSearch of complementarityLns runs: that
  // search publishes through addIncumbent, whose improved-incumbent branch
  // would re-enter complementarityRootProbe (nested probe pass), and its
  // nodes are not tree nodes, so they must neither fire the node-cadence
  // user-solution query (the bilevel node heuristics and their dry-streak
  // switch-off) nor consume its cadence counter.  Both are skipped while
  // the flag is set.  Tree workers read it
  // (possiblyQueryExternalSolutionAtNode) while it is false and unwritten.
  bool clns_active_ = false;
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_ROOT_PRIMAL_STATE_H_
