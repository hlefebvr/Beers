/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_MIP_TREE_SEARCH_DRIVER_H_
#define BEERS_MIP_TREE_SEARCH_DRIVER_H_

#include <cstdint>
#include <vector>

#include "beers/mip/PairRestartCheck.h"
#include "lp_data/HighsOptions.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"
#include "parallel/HighsParallel.h"

namespace beers {
namespace mip {

// The branch-and-bound tree search after a completed root evaluation:
// worker management, the per-node steps (evaluate, prune, separate, dive,
// backtrack, heuristics), the cross-worker synchronisation primitives, the
// restart vote, and the two search loops that compose them --
//
//   * the barrier loop (upstream HiGHS's fork-join rounds; every model), and
//   * the asynchronous loop for models with complementarity pairs
//     (bilevel_parallel_tree; docs/parallel_tree_search.md), the class
//     AsyncTreeSearch, to which run() hands the tree after its serial
//     pre-phase,
//
// extracted from HighsMipSolver::run() so that the upstream-volatile run()
// body stays thin and the fork's loop lives in a file upstream never edits.
// Every method below is the former lambda of the same name; the captured
// locals are the members of the same name.  One driver instance serves one
// root evaluation: run() returns true when the search restarted and the
// caller must re-evaluate the root and construct a fresh driver.
class TreeSearchDriver {
 public:
  TreeSearchDriver(HighsMipSolver& mipsolver, HighsMipWorker& master_worker);
  // Runs the tree search to completion or to a restart (returns true).
  // The caller runs cleanupSolve() on false.
  bool run();

 private:
  // The asynchronous tree runs the per-node, synchronisation and restart
  // steps below on the driver's workers.
  friend class AsyncTreeSearch;

  enum class RestartVote { kNoCheck, kNoHugeTree, kHugeTree, kWouldRestart };

  HighsMipSolver& mip_;
  // Same names as the HighsMipSolver members the moved code reads, so the
  // moved statements are byte-for-byte the old ones.
  HighsMipSolverData* mipdata_;
  const HighsOptions* options_mip_;
  const HighsLp* model_;
  HighsTimer& timer_;
  HighsProfiling* profiling_;
  HighsModelStatus& modelstatus_;
  double& solution_objective_;
  const bool submip;
  HighsMipWorker& master_worker;
  // The incumbent restart check of this tree search (the serial round loop
  // and the asynchronous tree's pauses).
  PairRestartCheck restart_check_;

  highs::parallel::TaskGroup tg;
  HighsInt max_num_workers = 1;
  HighsInt num_workers = 1;
  bool async_tree = false;
  bool async_started = false;
  // Barrier-loop bookkeeping (the former locals of run()).
  int64_t numStallNodes = 0;
  int64_t lastLbLeave = 0;
  int64_t numQueueLeaves = 0;
  HighsInt numHugeTreeEstim = 0;
  int64_t numNodesLastCheck = 0;
  int64_t nextCheck = 0;
  double treeweightLastCheck = 0.0;
  double upperLimLastCheck = 0.0;
  double lowerBoundLastCheck = 0.0;
  // Ramp-up / frontier gate.
  bool parallel_armed = false;
  HighsInt async_min_open = 2;
  int64_t async_armed_at_node = -1;

  template <class F>
  void runTask(F&& f, highs::parallel::TaskGroup& tg, bool parallel_lock,
               bool force_serial,
               const std::vector<HighsInt>& indices = std::vector<HighsInt>(1, 0));
  // One dive of worker i, bounded by nodeLim (kHighsIInf = unbounded);
  // true = stop this worker's plunge loop.
  bool diveWorker(HighsInt i, HighsInt nodeLim);
  // Worker copies and lock-free atomics <- mipdata's accepted limits.
  void rebaseWorkerLimits();

  void destroyOldWorkers();
  void createNewWorkers(HighsInt num_new_workers);
  void constructAdditionalWorkerData(HighsMipWorker& worker);
  void syncSolutions();
  void syncPools(std::vector<HighsInt>& indices);
  void syncGlobalDomain(std::vector<HighsInt>& indices);
  void doResetWorkerDomain(HighsInt i);
  void resetGlobalDomain(bool force, bool resetWorkers);
  void syncGlobalPseudoCost();
  void resetWorkerPseudoCosts(std::vector<HighsInt>& indices);
  bool nodesInstalled();
  RestartVote checkRestart(const HighsMipWorker& worker,
                          HighsInt numWorkerVotes,
                          double cachedFixingRate = -1.0);
  void performRestart();
  bool checkWorkerRestartVotes(const std::vector<RestartVote>& votes);
  // The vote state after a verdict other than kWouldRestart (huge-tree
  // count, next check, last-check references); numVotes weighs a kHugeTree.
  void recordRestartVote(RestartVote vote, HighsInt numVotes);
  void getSearchIndicesWithNoNodes(std::vector<HighsInt>& indices,
                                         std::vector<RestartVote>& restarts);
  void installNodes(std::vector<HighsInt>& indices,
                          bool& limit_reached);
  bool evaluateNode(HighsInt i);
  bool pruneNode(HighsInt i);
  bool separateAndStoreBasis(HighsInt i);
  bool backtrackPlunge(HighsInt i);
  bool runHeuristics(HighsInt i);
  void processNodes(const std::vector<HighsInt>& indices,
                          std::vector<RestartVote>& restarts,
                          const bool skip_separation, const HighsInt nodeLim,
                          const HighsInt plungeLimit, double avgiter);
  // pending_queries non-null (the asynchronous tree): the worker's clique
  // neighbourhood queries are added there instead of to the clique table,
  // whose count other workers read for their clique-separation budget; the
  // pause adds them while every worker is parked.
  void syncSepaStats(HighsMipWorker& worker,
                     int64_t* pending_queries = nullptr);
  bool parallelArmed();
};

}  // namespace mip
}  // namespace beers

#endif
