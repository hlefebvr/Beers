/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/LambdaCleanupTrace.h
 * @brief BEERS_LAMBDA_CLEANUP_TRACE=<path>: open-loop capture of the
 * branching cleanup LP stream for beers-lp-cleanup-replay
 * (beers/tools/BeersLpCleanupReplay.cpp).
 *
 * Text, one line per item, doubles in C99 hex (%a, exact round trip):
 *   M wid gen ncol nrow nnz iterlimit selfcontained feastol   (one per build)
 *   c/l/u <ncol doubles>  L/U <nrow doubles>  s <ncol+1>  i <nnz>  v <nnz>
 *   x k rows...       the mixed rows the infeasibility probe frees
 *   C wid call parent depth basishash    (one per run() that solves)
 *   K k (pair col primal rawdual)*      raw-violated pairs, col = cleanup col
 *   b k (j lo up)*    o k (j cost)*    r k (i lo up)*   (sparse edits)
 * S kind status objective iterations ns   kind w warm, c cold, p
 * probe P                 the probe freed the x rows (before its S p) E result
 * k cleaned...                result 0 fallback, 1 cleaned, 2 prune N nodeiters
 * weighted                 node LP iterations of the served evaluation (-1
 * unknown), cleanup columns with w != 0 Q wid call changed ncand   after E,
 * written by the caller: the cleaned duals changed the pick (0/1), branching
 * candidates Every call's edits are relative to the previous call of the same
 * worker (wid), so a replay that applies them in order holds the captured LP at
 * every solve whatever the solver did.  parent = trace call id of the
 * nearest ancestor call by depth (-1 none).  Elastic repair LPs are not
 * traced.  Off unless the variable
 * names a file; LambdaCleanup::run calls in here only then.
 */
#ifndef BEERS_MIP_LAMBDA_CLEANUP_TRACE_H_
#define BEERS_MIP_LAMBDA_CLEANUP_TRACE_H_

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "beers/lp_iface/LpSolverTypes.h"
#include "util/HighsInt.h"

class BeersObjectLp;
namespace beers {
namespace mip {

struct ComplementarityPairValue;
struct LambdaCleanupWorker;

namespace lambda_cleanup_trace {

// The trace file is open (BEERS_LAMBDA_CLEANUP_TRACE named one).
bool enabled();
// The M record of a worker's (non-elastic) cleanup LP build; assigns the
// worker its trace id on its first build.
void model(LambdaCleanupWorker& worker, int64_t generation,
           const LpModel& model, LpCount iteration_limit,
           bool rows_self_contained, double feastol,
           const std::vector<HighsInt>& mixed_rows);
// The Q record: the caller's outcome of the worker's last traced run().
void outcome(LambdaCleanupWorker& worker, bool changed,
             int64_t num_candidates);

// One traced run(): the C and K records at begin(), the edit, solve and
// node records as they happen, and the E record when it goes out of scope
// (every return of run()).
class Call {
 public:
  Call() = default;
  Call(const Call&) = delete;
  Call& operator=(const Call&) = delete;
  ~Call();
  // Starts the record (on is set): call id, parent by depth, the LP's
  // basis hash, the raw-violated pairs.
  void begin(
      LambdaCleanupWorker& worker, BeersObjectLp& lp,
      const std::vector<ComplementarityPairValue>& pv,
      HighsInt numpairs, const std::vector<HighsInt>& pair_dual_col,
      double feastol);
  // b / o / r: the sparse edits sent (two values per entry for bounds).
  void edits(const char* tag, const std::vector<LpIndex>& idx,
             const std::vector<double>& v1, const std::vector<double>& v2,
             bool two);
  // S: one solve (status -1 for an interface error), its wall in ns.
  void solve(char kind, LpReturn status, const LpSolveResult& out,
             long long nanoseconds);
  // N: the served node evaluation's iterations, weighted cleanup columns.
  void node(int64_t node_iters, int64_t weighted);
  // P: the probe freed the mixed rows.
  void probeFreed() { text_ += "P\n"; }

  bool on = false;
  int result = 0;  // E: 0 fallback, 1 cleaned, 2 prune
  // E: the cleaned duals, a copy taken when they are known (the LP's
  // vector is current only as of its getter call: a later solve may hold
  // its answer back)
  std::vector<double> cleaned;
  bool has_cleaned = false;

 private:
  std::string text_;
  std::vector<std::pair<HighsInt, HighsInt>> cand_;  // (pair, cleanup col)
};

}  // namespace lambda_cleanup_trace

}  // namespace mip
}  // namespace beers

#endif
